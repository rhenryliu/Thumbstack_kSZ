"""
tsz_compare.py
Decision-test observables for pairs of stacks on the same objects (docs/tsz_decision_tests.md,
"How a test is read"; NOTES/tsz/design_phase1.md, component K).

For a default X and an alternative X' stacked on the same objects (two maps in one stack, or two
nested selections of one map), from the joint covariance written by tsz_stack.py:
  - d_i = <Delta>_i(X') - <Delta>_i(X) per bin, with C_d = C_XX + C_X'X' - C_XX' - C_X'X from the
    joint jackknife (the reference) and the joint bootstrap (alongside); chi2_d with the Hartlap
    factor and its PTE ("detectable": PTE < 0.01);
  - s, the amplitude of X' relative to X: s = x^T A x' / x^T A x with A = C_XX^-1 (one scale
    factor across the bins); its error by linear propagation through the joint covariance (and,
    for two maps of one stack, also the spread of s over the bootstrap samples);
  - the "matters" criteria: 1. |s - 1| > 0.05; 2. any |d_i| > sigma_i(X), the stack's own error;
    3. the fitted beta moves by more than its 1 sigma, or the level 1 y in any bin by more than
    its 1 sigma (both of the default variant); 4. the random-position null's PTE crosses 0.01
    (only where random positions were stacked).
Variants (a trio f090/f150/f220) get the level 0 and level 1 fits of tsz_sed.py each. The y
difference between two variants and its error: each variant's y at its own best-fit beta is a
linear map of its band profiles (level 1 at fixed beta is a GLS, level 0 a fixed combination),
y_v = G_v d_v, so Delta y = G_v' d_v' - G_v d_v and its covariance follow from the joint covariance
of (d_v, d_v') by linear propagation (beta held at each variant's best fit; the beta uncertainty
is reported separately as Delta beta against sigma_beta).
For T7 (map against map_srcfree) the per-object files are read: the fraction of stacked objects
whose filtered value differs between the two maps beyond a tolerance (in units of the per-aperture
scatter, several tolerances listed so that float rounding separates from a real subtraction) and
the share of the means and of the mean difference those objects carry.

Writes {name}.md, {name}.csv, {name}_sed.csv and {name}.png/.pdf per test under compare.out_dir
(default $TSZ/tests/{name}/), refusing anything outside output.root.

Usage (from desi/spec_Y3, after tsz_stack.py on the same config):
    python tsz_compare.py -p configs/tsz/stack_tests_T7T8T9_LRG_z1.yaml [--dry-run]
    python tsz_compare.py --identical A.npz B.npz      # every array but meta bit for bit equal?
"""
import argparse
import json
import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import yaml
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tsz_sed  # noqa: E402
import tsz_stack  # noqa: E402
from tsz_maps import check_inside  # noqa: E402

S_TOL = 0.05
PTE_DETECT = 0.01


##################################################################################
# Joint vectors

def joint_from_stack(path: str) -> Dict:
    """Joint vector of all maps of one tsz_stack output (entries keyed by map tag)."""
    with np.load(path, allow_pickle=False) as f:
        z = {k: f[k] for k in f.files}
    meta = json.loads(str(z['meta']))
    tags = [str(t) for t in z['map_tags']]
    out = {'vec': z['profile'], 'cov': {'boot': z['cov_boot']}, 'n': {'boot': meta.get('n_boot'),
                                                                     'jk': meta.get('n_patch')},
           'index': {t: k for k, t in enumerate(tags)}, 'radii': z['RApArcmin'], 'tags': tags,
           'units': dict(zip(tags, [str(u) for u in z['map_units']])), 'path': path,
           'boot_samples': z.get('boot_samples'), 'counts': dict(zip(tags, z['counts']))}
    if 'cov_jk' in z:
        out['cov']['jk'] = z['cov_jk']
    return out


def joint_from_sel_difference(path: str, sel_a: Optional[str], sel_b: Optional[str]) -> Dict:
    """Joint vector (a, b) of a nested-selection difference file (entries keyed (selection, tag))."""
    with np.load(path, allow_pickle=False) as f:
        z = {k: f[k] for k in f.files}
    meta = json.loads(str(z['meta']))
    tags = [str(t) for t in z['map_tags']]
    K = len(tags)
    index = {(sel_a, t): k for k, t in enumerate(tags)}
    index.update({(sel_b, t): K + k for k, t in enumerate(tags)})
    out = {'vec': np.concatenate([z['profile_a'], z['profile_b']]), 'cov': {'boot': z['cov_boot_joint']},
           'n': {'boot': meta.get('n_boot'), 'jk': meta.get('n_patch')}, 'index': index,
           'radii': z['RApArcmin'], 'tags': tags,
           'units': {k: str(u) for k, u in zip(index, list(z['map_units']) * 2)},
           'path': path, 'boot_samples': None,
           'counts': {**{(sel_a, t): c for t, c in zip(tags, z['counts_a'])},
                      **{(sel_b, t): c for t, c in zip(tags, z['counts_b'])}}}
    if 'cov_jk_joint' in z:
        out['cov']['jk'] = z['cov_jk_joint']
    return out


def _blocks(jv: Dict, entries: Sequence, cov_key: str) -> Tuple[np.ndarray, np.ndarray]:
    n = jv['vec'].shape[1]
    idx = np.concatenate([np.arange(jv['index'][e] * n, (jv['index'][e] + 1) * n) for e in entries])
    return np.concatenate([jv['vec'][jv['index'][e]] for e in entries]), jv['cov'][cov_key][np.ix_(idx, idx)]


##################################################################################
# Pair statistics

def amplitude_ratio(x0: np.ndarray, x1: np.ndarray, C: np.ndarray) -> Tuple[float, float]:
    """s = x0^T A x1 / x0^T A x0 (A = C_00^-1) and its linearly propagated error.

    Args:
        x0, x1: (n,) default and alternative profiles.
        C: (2 n, 2 n) joint covariance of (x0, x1).
    """
    n = len(x0)
    ok, why = tsz_stack.covariance_ok(C)
    if not ok:
        print(f"[tsz_compare] amplitude ratio: joint covariance {why}: s set to nan")
        return np.nan, np.nan
    C00, C11, C01 = C[:n, :n], C[n:, n:], C[:n, n:]
    Ax0 = np.linalg.solve(C00, x0)
    den = x0 @ Ax0
    s = float(Ax0 @ x1 / den)
    g1 = Ax0 / den
    g0 = (np.linalg.solve(C00, x1) - 2. * s * Ax0) / den
    var = g0 @ C00 @ g0 + g1 @ C11 @ g1 + 2. * g0 @ C01 @ g1
    return s, float(np.sqrt(max(var, 0.)))


def pair_stats(jv: Dict, e0, e1) -> Dict:
    """d, its covariance, chi2, PTE, s and criteria 1-2 for a pair of entries, per covariance."""
    out = {}
    n = jv['vec'].shape[1]
    for ck in jv['cov']:
        x, C = _blocks(jv, [e0, e1], ck)
        x0, x1 = x[:n], x[n:]
        Cd = C[:n, :n] + C[n:, n:] - C[:n, n:] - C[n:, :n]
        d = x1 - x0
        sig = tsz_stack.significance(d, Cd, jv['n'].get(ck))
        s, s_err = amplitude_ratio(x0, x1, C)
        own = np.sqrt(np.diag(C[:n, :n]))
        out[ck] = {'x0': x0, 'x1': x1, 'd': d, 'd_err': np.sqrt(np.diag(Cd)), 'cov_d': Cd,
                   'chi2': sig['chi2'], 'dof': n, 'pte': sig['pte'], 'detectable': sig['pte'] < PTE_DETECT,
                   's': s, 's_err': s_err, 'own_err': own,
                   'crit1': abs(s - 1.) > S_TOL, 'crit2': bool(np.any(np.abs(d) > own)),
                   'max_d_over_own': float(np.max(np.abs(d) / own)), 'message': sig['message']}
    if jv.get('boot_samples') is not None:
        b = jv['boot_samples']
        k0, k1 = jv['index'][e0], jv['index'][e1]
        C = jv['cov']['boot']
        A0 = np.linalg.inv(C[k0 * n:(k0 + 1) * n, k0 * n:(k0 + 1) * n])
        s_b = np.einsum('bi,ij,bj->b', b[:, k0], A0, b[:, k1]) / np.einsum('bi,ij,bj->b', b[:, k0], A0, b[:, k0])
        out['boot']['s_err_samples'] = float(np.std(s_b, ddof=1))
    return out


##################################################################################
# SED fits per variant

def variant_fits(jv: Dict, variants: Dict[str, Dict[str, object]], sed: Dict, cov_key: str) -> Dict:
    """Level 0 and level 1 per variant and coefficient set / T_d, and the variant differences.

    Args:
        jv: Joint vector.
        variants: name -> {f090: entry, f150: entry, f220: entry}; the first is the default.
        sed: The config's sed section.
        cov_key: 'jk' or 'boot'.

    Returns:
        Dict keyed (coefficient set, T_d) -> {'fits': {variant: {'L0': ..., 'L1': ...}},
        'diffs': {variant: {...}}} for every non-default variant.
    """
    radii = jv['radii']
    n = len(radii)
    const = tsz_sed.get_constants(sed.get('constants', 'codata'))
    conv, nu_ref = sed.get('dust_convention', 'eq13'), float(sed.get('nu_ref_ghz', 220.)) * 1e9
    l0, l1 = sed.get('level0', {}), sed.get('level1', {})
    grid = lambda g, default: (np.arange(g['start'], g['stop'] + 0.5 * g['step'], g['step']) if g else default)
    sel0 = radii >= l0.get('r_min', 3.)
    sel1 = radii >= l1.get('r_min', 0.)
    nsamp = jv['n'].get(cov_key)
    h0 = tsz_stack.hartlap(nsamp, int(sel0.sum())) if sed.get('hartlap', True) else 1.
    h1 = tsz_stack.hartlap(nsamp, 3 * int(sel1.sum())) if sed.get('hartlap', True) else 1.
    names = list(variants)
    out = {}
    for cset in sed.get('coefficient_sets', ['nominal']):
        bands = tsz_sed.make_bands(cset, sed)
        for T_d in sed.get('T_d_grid', [10.7]):
            fits, ops = {}, {}
            for v in names:
                entries = [variants[v][b] for b in tsz_sed.BANDS]
                x, C = _blocks(jv, entries, cov_key)
                ok, why = tsz_stack.covariance_ok(C)
                if not ok:
                    raise ValueError(f"[tsz_compare] {cov_key} covariance of variant {v} {why}: no SED fit")
                dv = x.reshape(3, n)
                f0 = tsz_sed.level0_fit(dv, C, radii, bands, const, T_d=T_d, r_min=l0.get('r_min', 3.),
                                        covariance='joint', beta_grid=grid(l0.get('beta_grid'), None),
                                        dust_convention=conv, nu_ref=nu_ref, hartlap=h0)
                f1 = tsz_sed.level1_fit(dv, C, bands, const, T_d, beta_grid=grid(l1.get('beta_grid'), None),
                                        sel=sel1, dust_convention=conv, nu_ref=nu_ref, hartlap=h1)
                fits[v] = {'L0': f0, 'L1': f1}
                G1, idx1 = tsz_sed.level1_operator(C, bands, const, T_d, f1['beta'], sel1, conv, nu_ref)
                L0 = tsz_sed.level0_operator(f0['beta'], bands, const, T_d, n, conv, nu_ref)
                ops[v] = (entries, G1[:int(sel1.sum())], idx1, L0)
            diffs = {}
            e_def, G_def, idx_def, L_def = ops[names[0]]
            for v in names[1:]:
                e_v, G_v, idx_v, L_v = ops[v]
                _, Cj = _blocks(jv, e_def + e_v, cov_key)
                m = 3 * n
                # level 1: Delta y = G_v d_v - G_def d_def at each variant's best-fit beta
                T1 = np.zeros((G_v.shape[0], 2 * m))
                T1[:, idx_def] = -G_def
                T1[:, m + idx_v] = G_v
                cov1 = T1 @ Cj @ T1.T / h1   # the level 1 fit's cov_y carries the same 1/h (Hartlap)
                dy1 = fits[v]['L1']['y'] - fits[names[0]]['L1']['y']
                T0 = np.hstack([-L_def, L_v])
                cov0 = T0 @ Cj @ T0.T
                dy0 = (fits[v]['L0']['y'] - fits[names[0]]['L0']['y']).ravel()
                f_def = fits[names[0]]
                sb = {lev: _beta_sigma(f_def[lev]) for lev in ('L0', 'L1')}
                sy1 = np.sqrt(np.diag(f_def['L1']['cov_y']))
                diffs[v] = {'dy1': dy1, 'dy1_err': np.sqrt(np.clip(np.diag(cov1), 0., None)), 'cov_dy1': cov1,
                            'dy0': dy0, 'dy0_err': np.sqrt(np.clip(np.diag(cov0), 0., None)), 'cov_dy0': cov0,
                            'dbeta0': fits[v]['L0']['beta'] - f_def['L0']['beta'],
                            'dbeta1': fits[v]['L1']['beta'] - f_def['L1']['beta'],
                            'sigma_beta0': sb['L0'], 'sigma_beta1': sb['L1'],
                            'max_dy1_over_sigma_y': float(np.max(np.abs(dy1) / sy1)),
                            'crit3': bool(abs(fits[v]['L1']['beta'] - f_def['L1']['beta']) > sb['L1']
                                          or abs(fits[v]['L0']['beta'] - f_def['L0']['beta']) > sb['L0']
                                          or np.any(np.abs(dy1) > sy1))}
            out[(cset, T_d)] = {'fits': fits, 'diffs': diffs}
    return out


def _beta_sigma(fit: Dict) -> float:
    """Half the delta chi2 = 1 interval; one side if the other is not reached; nan if neither."""
    lo, hi = fit['beta_lo'] - fit['beta'], fit['beta_hi'] - fit['beta']
    sides = [abs(v) for v in (lo, hi) if np.isfinite(v)]
    return float(np.mean(sides)) if sides else np.nan


##################################################################################
# T7: per-object differences

def per_object_stats(path0: str, path1: str, tols: Sequence[float], tol_default: float,
                     outlier: str = 'none', multi_map: str = 'per_map', keep: Optional[np.ndarray] = None,
                     cuts: Optional[Dict] = None, drop_nonfinite: bool = True,
                     own_err: Optional[np.ndarray] = None) -> Dict:
    """Objects whose filtered value differs between two maps (e.g. map_srcfree and map).

    The objects are those kept in both maps by tsz_stack.map_masks with the stack's settings
    (outlier label, multi_map, the test's selection keep, the catalogue cuts, drop_nonfinite),
    applied to these two maps; for multi_map 'union' the union of rejections is over the pair, not
    over all maps of the stack. A value differs when |x1 - x0| > tol x sigma_i in any aperture
    (sigma_i: the per-aperture standard deviation of x0 over those objects); tol = 0 counts any
    non-zero difference.

    Returns:
        n_obj, the fraction affected per tolerance, and at tol_default per bin: the contribution of
        the affected objects to the mean difference, c_i = sum_A (x1 - x0)_i / n_obj (map units),
        c_i / own_err_i (the default stack's error) when given, and the mean difference d_i over
        the same objects.
    """
    f0, f1 = tsz_stack.load_filtering(path0), tsz_stack.load_filtering(path1)
    if f0['N'] != f1['N']:
        raise ValueError(f"[tsz_compare] {path0} and {path1} are not row aligned")
    ps = np.stack([f0['filtmask'][:, -1], f1['filtmask'][:, -1]]).astype(np.float64)
    fm = np.stack([f0['filtmap'], f1['filtmap']])
    masks = tsz_stack.map_masks(ps, fm, outlier, multi_map, drop_nonfinite=drop_nonfinite, keep=keep,
                                **(cuts or {}))
    both = masks[0] & masks[1]
    x0, x1 = f0['filtmap'][both], f1['filtmap'][both]
    diff = np.abs(x1 - x0)
    sig = np.std(x0, axis=0)
    frac = {float(t): float(np.mean(np.any(diff > t * sig, axis=1))) for t in tols}
    aff = np.any(diff > tol_default * sig, axis=1)
    n = int(both.sum())
    contrib = (x1 - x0)[aff].sum(axis=0) / n
    return {'n_obj': n, 'fraction': frac, 'tol_default': tol_default, 'n_affected': int(aff.sum()),
            'contrib': contrib, 'contrib_over_err': None if own_err is None else contrib / own_err,
            'd_same_objects': (x1 - x0).mean(axis=0),
            'max_abs_diff_unaffected_over_sigma': float(np.max(diff[~aff] / sig)) if np.any(~aff) else np.nan}


##################################################################################
# Driver

def _tests(cfg: Dict) -> List[Dict]:
    return (cfg.get('compare') or {}).get('tests') or []


def resolve_compare(cfg: Dict) -> Dict:
    """Input stack files and output paths of every configured test (no file is read)."""
    res = tsz_stack.resolve(cfg)
    cc = cfg.get('compare') or {}
    cat = cc.get('cat_name', cfg['data']['cat_names'][0])
    pos = cc.get('positions', cfg['data']['positions'][0])
    labels = cc.get('outlier_labels', res['outlier_labels'])
    out = {}
    for t in _tests(cfg):
        odir = tsz_stack._fmt(cc.get('out_dir', '{tsz_root}/tests/{test_name}'),
                              tsz_root=cfg['paths']['tsz_root'], test_name=t['name'])
        ins = {}
        for lab in labels:
            if t['kind'] == 'maps':
                ins[lab] = res['outputs'][(cat, pos, t.get('selection'), lab)]['npz']
            elif t['kind'] == 'selections':
                a, b = t['pair']
                ins[lab] = res['sel_differences'][(cat, pos, a, b, lab)]['npz']
            else:
                raise ValueError(f"[tsz_compare] unknown test kind {t['kind']!r}")
        nulls = {}
        npos = t.get('null_positions')
        if npos:
            for lab in labels:
                if t['kind'] == 'selections':
                    nulls[lab] = {s: res['outputs'][(cat, npos, s, lab)]['npz'] for s in t['pair']}
                else:
                    nulls[lab] = {None: res['outputs'][(cat, npos, t.get('selection'), lab)]['npz']}
        po = {}
        if t.get('per_object'):
            s_ = t.get('selection')
            out_po_extra = {'catalogue': res['catalogues'][(cat, pos)],
                            'selection_file': None if s_ is None else res['selection_files'][(cat, pos, s_)]}
            tags = res['tags']
            for e0, e1 in t['pairs']:
                po[(e0, e1)] = (res['inputs'][(cat, pos)][tags.index(e0)], res['inputs'][(cat, pos)][tags.index(e1)])
        stem = os.path.join(odir, t['name'])
        out[t['name']] = {'test': t, 'inputs': ins, 'nulls': nulls, 'per_object': po, 'stem': stem,
                          'per_object_sources': out_po_extra if po else None,
                          'outputs': [stem + x for x in ('.md', '.csv', '_sed.csv', '.png', '.pdf')]}
    return out


def _pairs(t: Dict, tags: List[str]) -> List[Tuple]:
    if t['kind'] == 'maps':
        return [tuple(p) for p in t['pairs']]
    a, b = t['pair']
    maps = tags if t.get('maps', 'all') == 'all' else t['maps']
    return [((a, m), (b, m)) for m in maps]


def _variants(t: Dict) -> Dict[str, Dict]:
    if t['kind'] == 'maps':
        return t.get('variants') or {}
    a, b = t['pair']
    trio = t.get('trio')
    if not trio:
        return {}
    return {tsz_stack.sel_label(a): {k: (a, v) for k, v in trio.items()},
            tsz_stack.sel_label(b): {k: (b, v) for k, v in trio.items()}}


def _null_pte(path: str, tag: str) -> Dict[str, float]:
    with np.load(path, allow_pickle=False) as f:
        k = [str(x) for x in f['map_tags']].index(tag)
        return {ck: float(f[f'pte_{ck}'][k]) for ck in ('jk', 'boot') if f'pte_{ck}' in f.files}


def _ename(e) -> str:
    return e if isinstance(e, str) else f"{tsz_stack.sel_label(e[0])}:{e[1]}"


def run_test(spec: Dict, cfg: Dict, root: str) -> str:
    """Evaluate one test for every outlier label and write its tables and figure."""
    t = spec['test']
    ref = (cfg.get('compare') or {}).get('covariance', 'jk')
    md = [f"# {t['name']}: {t.get('description', '')}\n",
          f"Reference covariance: {ref} (the other is shown alongside). d = alternative - default; "
          f"s = amplitude of the alternative relative to the default (linear propagation; for two "
          f"maps of one stack also the bootstrap-sample spread); criteria of docs/tsz_decision_tests.md: "
          f"1 |s - 1| > {S_TOL}, 2 any |d_i| > the default's own 1 sigma, 3 beta or level 1 y moves by more "
          f"than its 1 sigma, 4 the random null's PTE crosses {PTE_DETECT}. Variant y differences: "
          f"linear propagation at each variant's best-fit beta through the joint covariance. Hartlap: "
          f"chi2 values carry h = (n - p - 2) / (n - 1); the level 1 sigma_y and the Delta y errors both "
          f"carry 1/h (level 1 inverts the covariance), the level 0 errors neither (no inversion). A "
          f"singular or ill-conditioned covariance (condition number > {tsz_stack.COND_MAX:g}, or n <= p + 2) "
          f"gives nan with a message.\n"]
    rows, sed_rows = [], []
    figdata = []
    for lab, path in spec['inputs'].items():
        if t['kind'] == 'maps':
            jv = joint_from_stack(path)
        else:
            jv = joint_from_sel_difference(path, *t['pair'])
        tags = jv['tags']
        if ref not in jv['cov']:
            ref_l = 'boot'
            md.append(f"\n(no jackknife covariance in {path}: bootstrap used as reference)\n")
        else:
            ref_l = ref
        radii = jv['radii']
        md.append(f"\n## Outlier selection: {lab}\n\nInput: `{path}`\n")
        md.append("| default | alternative | unit | chi2_d | dof | PTE | detectable | s | s err | abs(s-1) > 5% | "
                  "max abs(d)/own sigma | any bin > own 1 sigma | null PTE default / alt | null crosses 0.01 |"
                  "\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for e0, e1 in _pairs(t, tags):
            ps = pair_stats(jv, e0, e1)
            r = ps[ref_l]
            other = 'boot' if ref_l == 'jk' else 'jk'
            null_txt, cross = 'n/a', 'n/a'
            if spec['nulls'].get(lab):
                nf = spec['nulls'][lab]
                if t['kind'] == 'selections':
                    pa = _null_pte(nf[e0[0]], e0[1])
                    pb = _null_pte(nf[e1[0]], e1[1])
                else:
                    pa, pb = _null_pte(nf[None], e0), _null_pte(nf[None], e1)
                ka = ref_l if ref_l in pa else 'boot'
                null_txt = f"{pa[ka]:.3g} / {pb[ka]:.3g}"
                cross = 'YES' if (pa[ka] < PTE_DETECT) != (pb[ka] < PTE_DETECT) else 'no'
            unit = jv['units'].get(e0, '')
            md.append(f"| {_ename(e0)} | {_ename(e1)} | {unit} | {r['chi2']:.2f} | {r['dof']} | {r['pte']:.3g} | "
                      f"{'YES' if r['detectable'] else 'no'} | {r['s']:.4f} | {r['s_err']:.4f} | "
                      f"{'YES' if r['crit1'] else 'no'} | {r['max_d_over_own']:.2f} | {'YES' if r['crit2'] else 'no'} | "
                      f"{null_txt} | {cross} |")
            for i, R in enumerate(radii):
                row = {'outlier_label': lab, 'default': _ename(e0), 'alternative': _ename(e1), 'unit': unit,
                       'R0': float(R), 'x_default': float(r['x0'][i]), 'x_alt': float(r['x1'][i]),
                       'd': float(r['d'][i]), f'd_err_{ref_l}': float(r['d_err'][i]),
                       f'own_err_{ref_l}': float(r['own_err'][i]), f'chi2_d_{ref_l}': r['chi2'],
                       f'pte_{ref_l}': r['pte'], f's_{ref_l}': r['s'], f's_err_{ref_l}': r['s_err']}
                if other in ps:
                    o = ps[other]
                    row.update({f'd_err_{other}': float(o['d_err'][i]), f'own_err_{other}': float(o['own_err'][i]),
                                f'chi2_d_{other}': o['chi2'], f'pte_{other}': o['pte'], f's_{other}': o['s'],
                                f's_err_{other}': o['s_err']})
                if 's_err_samples' in ps.get('boot', {}):
                    row['s_err_boot_samples'] = ps['boot']['s_err_samples']
                rows.append(row)
            if r.get('message'):
                md.append(f"\n{_ename(e0)} -> {_ename(e1)}: {r['message']}\n")
            figdata.append((lab, _ename(e0), _ename(e1), r['d'] / r['d_err']))
        # SED per variant
        variants = _variants(t)
        vf = None
        if variants and cfg.get('sed'):
            try:
                vf = variant_fits(jv, variants, cfg['sed'], ref_l)
            except ValueError as e:
                print(e)
                md.append(f"\n{e}\n")
        if vf:
            names = list(variants)
            md.append(f"\n### SED fits per variant ({lab}); default variant: {names[0]}\n")
            md.append("| set | T_d | variant | L0 beta | L0 chi2/dof | L1 beta | L1 chi2/dof | Delta beta L0 / sigma | "
                      "Delta beta L1 / sigma | max abs(Delta y_L1) / joint err | max abs(Delta y_L1) / sigma_y | criterion 3 |"
                      "\n|---|---|---|---|---|---|---|---|---|---|---|---|")
            for (cset, T_d), blk in vf.items():
                for v in names:
                    f = blk['fits'][v]
                    dd = blk['diffs'].get(v)
                    md.append(f"| {cset} | {T_d} | {v} | {f['L0']['beta']:.3f} | {f['L0']['chi2']:.2f}/{f['L0']['dof']} | "
                              f"{f['L1']['beta']:.3f} | {f['L1']['chi2']:.2f}/{f['L1']['dof']} | "
                              + ('' if dd is None else
                                 f"{dd['dbeta0']:+.3f} / {dd['sigma_beta0']:.3f} | {dd['dbeta1']:+.3f} / {dd['sigma_beta1']:.3f} | "
                                 f"{np.max(np.abs(dd['dy1']) / dd['dy1_err']):.2f} | {dd['max_dy1_over_sigma_y']:.2f} | "
                                 f"{'YES' if dd['crit3'] else 'no'}")
                              + (' | | | | |' if dd is None else ' |'))
                    sel1 = f['L1']['sel']
                    for j, R in enumerate(radii[sel1]):
                        sr = {'outlier_label': lab, 'set': cset, 'T_d': T_d, 'variant': v, 'R0': float(R),
                              'L1_beta': f['L1']['beta'], 'L1_y': float(f['L1']['y'][j]),
                              'L1_y_err': float(np.sqrt(f['L1']['cov_y'][j, j])), 'L0_beta': f['L0']['beta']}
                        if dd is not None:
                            sr.update(L1_dy=float(dd['dy1'][j]), L1_dy_err_joint=float(dd['dy1_err'][j]))
                        sed_rows.append(sr)
    # T7 per-object statistic, per outlier label with the stack's mask settings
    if spec['per_object']:
        tols = t.get('per_object_tols', [0., 1e-9, 1e-6, 1e-4, 1e-2])
        tol_d = float(t.get('per_object_tol', 1e-6))
        src = spec['per_object_sources']
        sel_cfg = cfg.get('selection', {})
        cuts = {}
        f_meta = tsz_stack.load_filtering(next(iter(spec['per_object'].values()))[0])
        cat_path = src['catalogue'] or f_meta['meta'].get('catalogue_file')
        if cat_path and (sel_cfg.get('mvir_range') is not None or sel_cfg.get('z_range') is not None):
            catd = tsz_stack.read_catalogue(cat_path, cfg['data'].get('catalogue_columns'))
            cuts = dict(mvir=catd.get('mvir'), mvir_range=sel_cfg.get('mvir_range'),
                        z=catd.get('z'), z_range=sel_cfg.get('z_range'))
        keep = None
        if src['selection_file']:
            keep, _ = tsz_stack.load_selection(src['selection_file'], f_meta['N'], f_meta['meta'])
        md.append(f"\n## Per-object differences\n\nObjects: kept in both maps by tsz_stack.map_masks with the "
                  f"stack's settings for each outlier label (selection {tsz_stack.sel_label(t.get('selection'))}, "
                  f"catalogue cuts {sorted(k for k, v in cuts.items() if v is not None)}, drop_nonfinite "
                  f"{sel_cfg.get('drop_nonfinite', True)}; for 'union' the union is over the two maps of the pair). "
                  f"Fraction with abs(x' - x) > tol x sigma_i in any aperture; at tol = {tol_d:g}, the affected "
                  f"objects' contribution to the mean difference, c_i = sum_A (x' - x)_i / N, in map units and in "
                  f"units of the default stack's own error (reference covariance), next to the mean difference d_i over the "
                  f"same objects.\n")
        md.append("| outlier label | default | alternative | N | " + ' | '.join(f"tol {x:g}" for x in tols)
                  + " | N affected | max abs(x'-x)/sigma, unaffected |\n|---|---|---|---|" + '---|' * (len(tols) + 2))
        po_rows = []
        for lab, path in spec['inputs'].items():
            outlier, multi = tsz_stack._parse_label(lab)
            jv = joint_from_stack(path) if t['kind'] == 'maps' else None
            for (e0, e1), (p0, p1) in spec['per_object'].items():
                own = None
                if jv is not None:
                    ck = ref if ref in jv['cov'] else 'boot'
                    own = pair_stats(jv, e0, e1)[ck]['own_err']
                po = per_object_stats(p0, p1, tols, tol_d, outlier, multi, keep, cuts,
                                      bool(sel_cfg.get('drop_nonfinite', True)), own)
                md.append(f"| {lab} | {e0} | {e1} | {po['n_obj']} | "
                          + ' | '.join(f"{po['fraction'][float(x)]:.4f}" for x in tols)
                          + f" | {po['n_affected']} | {po['max_abs_diff_unaffected_over_sigma']:.2e} |")
                po_rows.append((lab, e0, e1, po))
        radii_po = f_meta['RApArcmin']
        md.append(f"\nPer bin, at tol = {tol_d:g}:\n")
        md.append("| outlier label | default | alternative | quantity | " + ' | '.join(f"{r:.3g}'" for r in radii_po)
                  + " |\n|---|---|---|---|" + '---|' * len(radii_po))
        for lab, e0, e1, po in po_rows:
            qs = [('c_i [map units]', po['contrib'], '.4g'), ('d_i, same objects [map units]', po['d_same_objects'], '.4g')]
            if po['contrib_over_err'] is not None:
                qs.insert(1, ('c_i / own error', po['contrib_over_err'], '.3f'))
            for qn, v, fm_ in qs:
                md.append(f"| {lab} | {e0} | {e1} | {qn} | " + ' | '.join(format(x, fm_) for x in v) + ' |')
    write_outputs(spec, md, rows, sed_rows, figdata, root)
    return spec['stem']


def write_outputs(spec, md, rows, sed_rows, figdata, root):
    stem = spec['stem']
    for p in spec['outputs']:
        check_inside(p, root)
    tsz_stack.save_text_atomic(stem + '.md', root, '\n'.join(md) + '\n')
    for name, rr in (('.csv', rows), ('_sed.csv', sed_rows)):
        if rr:
            keys = list(dict.fromkeys(k for r in rr for k in r))
            fmt = lambda v: '' if v is None else (v if isinstance(v, str) else f"{v:.8g}")
            tsz_stack.save_text_atomic(stem + name, root, ','.join(keys) + '\n'
                                       + ''.join(','.join(fmt(r.get(k)) for k in keys) + '\n' for r in rr))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 4))
    for lab, a, b, z in figdata:
        ax.plot(np.arange(len(z)) + 1, z, 'o-', ms=3, label=f"{b} - {a} ({lab})")
    ax.axhline(0, c='k', lw=0.5)
    ax.set_xlabel('bin')
    ax.set_ylabel(r'$d_i / \sigma(d_i)$')
    ax.legend(fontsize=5)
    ax.set_title(spec['test']['name'])
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    for ext in ('png', 'pdf'):
        tmp = f"{stem}.tmp{os.getpid()}.{ext}"
        fig.savefig(tmp, format=ext, bbox_inches='tight', dpi=120)
        os.replace(tmp, f"{stem}.{ext}")
    plt.close(fig)


def identical(path_a: str, path_b: str, skip: Sequence[str] = ('meta',)) -> List[str]:
    """Names of the arrays that differ (or exist in only one file) between two .npz files."""
    with np.load(path_a, allow_pickle=False) as fa, np.load(path_b, allow_pickle=False) as fb:
        keys = set(fa.files) | set(fb.files)
        bad = []
        for k in sorted(keys - set(skip)):
            if k not in fa.files or k not in fb.files:
                bad.append(k)
            elif fa[k].shape != fb[k].shape or fa[k].dtype != fb[k].dtype or \
                    fa[k].tobytes() != fb[k].tobytes():
                bad.append(k)
    return bad


def run(cfg: Dict, dry_run: bool = False) -> Dict:
    """Evaluate every test of compare.tests."""
    specs = resolve_compare(cfg)
    root = tsz_stack.output_root(cfg)
    for spec in specs.values():
        for p in spec['outputs']:
            check_inside(p, root)
    if dry_run:
        for name, spec in specs.items():
            print(f"[tsz_compare] {name} ({spec['test']['kind']}):")
            for lab, p in spec['inputs'].items():
                print(f"    input {lab}: {p}{'' if os.path.exists(p) else '   (missing)'}")
            for lab, nf in spec['nulls'].items():
                for s, p in nf.items():
                    print(f"    null {lab} {tsz_stack.sel_label(s)}: {p}{'' if os.path.exists(p) else '   (missing)'}")
            for pr, (p0, p1) in spec['per_object'].items():
                print(f"    per-object {pr[0]} vs {pr[1]}:\n        {p0}\n        {p1}")
            for p in spec['outputs']:
                print(f"    output {p}")
        return specs
    for name, spec in specs.items():
        missing = [p for p in spec['inputs'].values() if not os.path.exists(p)]
        if missing:
            print(f"[tsz_compare] {name}: inputs missing, skipped: {missing}")
            continue
        print(f"[tsz_compare] wrote {run_test(spec, cfg, root)}.md")
    return specs


def main(argv: Optional[List[str]] = None) -> None:
    ap = argparse.ArgumentParser(description='Decision-test comparisons of tSZ stacks')
    ap.add_argument('-p', '--config', help='stack YAML with a compare section')
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--identical', nargs=2, metavar=('A', 'B'), help='compare two .npz array by array')
    args = ap.parse_args(argv)
    if args.identical:
        bad = identical(*args.identical)
        print('identical (all arrays but meta)' if not bad else f"DIFFERENT arrays: {bad}")
        sys.exit(1 if bad else 0)
    with open(args.config) as f:
        run(yaml.safe_load(f), args.dry_run)


if __name__ == '__main__':
    main()
