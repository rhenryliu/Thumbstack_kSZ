"""
tsz_phase1_summary.py
Compact tables (markdown + CSV) and a few figures of tSZ Phase 1, per sample and across samples,
from the outputs of the stack_phase1_{sample}.yaml and stack_phase1_sel_{sample}.yaml stacks
(tsz_stack.py), for pasting into a results document. Written under $TSZ/phase1/summary/.

The measurement. phase1.measurement in each stack config: 'difference' (data minus random-s1, the
default: T15 showed that a selection biases the stack unless the same cut is applied to random
positions and the difference is taken) or 'data'. Every table below uses it, with the jackknife
covariance as the reference error (Hartlap factor (n - p - 2)/(n - 1) wherever a covariance is
inverted for a chi2) and the bootstrap only where noted.

Tables (CSV + markdown, one header note each):
  (i)    profiles_{sample}: every map, data, random and the measurement per bin with jackknife
         errors; nulls: chi2 / PTE against zero of every random-position stack (all bins);
  (ii)   significance: chi2 against zero over R0 >= r_min (phase1.r_min_significance, six bins),
         jackknife + Hartlap, S/N = sqrt(chi2), per map and sample;
  (iii)  route_n_spread: across the route-N y maps per bin: mean, standard deviation, min, max, and
         (max - min) over the jackknife error of nilc-fid;
  (iv)   route_s: per variant (phase1.variants: a trio f090/f150/f220) and coefficient set (the
         reference phase1.sed_reference, the bracket phase1.sed_bracket): level 0 (beta from
         R0 >= 3'), level 0 on all nine bins, level 1 on all nine bins and on R0 >= r_min, and
         level 2 (all bins; phase1.level2); beta and its delta chi2 = 1 interval, chi2, dof, PTE;
         route_s_y: the level 1 y profile (all bins); route_s_amplitude: the amplitude of the level 1
         y relative to each phase1.y_references map over R0 >= r_min, s = x^T A x' / x^T A x
         (A = C_xx^-1), its error by linear propagation through the joint covariance of the y map
         and the level 1 y (y = G d at the variant's best-fit beta held fixed: a lower bound), and
         a systematic column, half the range of s over the T_d grid and the coefficient sets;
         route_s_commonbeam: each common-beam variant against its native
         counterpart (delta beta, chi2 on all nine bins);
  (v)    nulled: the point-source nulled profile x_i - (p_i/p_k) x_k (k = the 1' bin) and the
         marginalised version, per map, with jackknife errors and chi2/PTE;
  (vi)   sel_radio: the data-minus-random profiles of the full sample and of the radio cut, and
         their double difference with its joint jackknife error and chi2/PTE; sel_consistency:
         NGC against SGC and des against nondes, chi2/PTE per map on data minus random where the
         random selections exist (data only otherwise; the table says which); sel_mass: the data
         profiles of the stellar-mass bins, the same minus the full sample's random stack, and each
         bin's amplitude relative to the full sample over R0 >= r_min on random-corrected vectors
         and on raw data (joint jackknife covariances);
  (vii)  redshift_trend: per sample (mean catalogue redshift of the stacked objects) and quantity
         (route N reference maps; level 1 y of every route S variant), over R0 >= r_min: the
         amplitude of a fixed template (that quantity's profile in summary template_sample, default
         LRG_z1; jackknife C with the Hartlap factor) and the plain six-bin mean with its jackknife
         error;
  (viii) random_sets, random_sets_errors (only with phase1.random_sets: the random sets and the
         reference set, e.g. random-s1 + random-s2 against random-s1): per map, each random set's
         null, data minus it over R0 >= r_min, and its errors relative to data minus the reference.
Figures (PNG + PDF): profiles_routes (route N maps and route S level 1 y per sample),
variants (level 1 y of every variant per sample), selections (radio double difference and mass
bins on nilc-fid per sample).

A sample whose stack outputs are missing is skipped with a note. Run from desi/spec_Y3/ in
rhliu_tSZ after the stacks:
    python tsz_phase1_summary.py -p configs/tsz/stack_phase1_summary.yaml
"""
import argparse
import json
import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import stats  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tsz_compare  # noqa: E402
import tsz_sed  # noqa: E402
import tsz_stack  # noqa: E402
from tsz_maps import check_inside  # noqa: E402
from tsz_pilot_summary import save_figure, write_table  # noqa: E402

BANDS = tsz_sed.BANDS


##################################################################################
# Inputs

def load(path: Optional[str]) -> Optional[Dict]:
    """A tsz_stack output as a dict (None if missing)."""
    if path is None or not os.path.exists(path):
        return None
    with np.load(path, allow_pickle=False) as f:
        out = {k: f[k] for k in f.files}
    out['meta'] = json.loads(str(out['meta'])) if 'meta' in out else {}
    out['tags'] = [str(t) for t in out['map_tags']]
    return out


def _cfg(path: str, base: str) -> Dict:
    with open(path if os.path.isabs(path) else os.path.join(base, path)) as f:
        return yaml.safe_load(f)


class Sample:
    """The stack outputs of one sample (full-sample and selection configs)."""

    def __init__(self, name: str, spec: Dict, base: str):
        self.name = name
        self.cfg = _cfg(spec['stack'], base)
        self.res = tsz_stack.resolve(self.cfg)
        self.cfg_sel = _cfg(spec['sel'], base) if spec.get('sel') else None
        self.res_sel = tsz_stack.resolve(self.cfg_sel) if self.cfg_sel else None
        self.p1 = self.cfg.get('phase1') or {}
        # phase1.selection: summarise that selection.extra entry instead of the full sample (None)
        self.sel = self.p1.get('selection')
        self.cat = self.cfg['data']['cat_names'][0]
        self.lab = self.res['outlier_labels'][0]
        pos = self.cfg['data']['positions']
        self.data_pos = pos[0]
        self.rand_pos = pos[1] if len(pos) > 1 else None
        self.data = load(self.res['outputs'].get((self.cat, self.data_pos, self.sel, self.lab), {}).get('npz'))
        self.rand = load(self.res['outputs'].get((self.cat, self.rand_pos, self.sel, self.lab), {}).get('npz')) \
            if self.rand_pos else None
        dkey = (self.cat, self.data_pos, self.rand_pos, self.sel, self.lab)
        self.diff = load(self.res['differences'].get(dkey, {}).get('npz'))
        self.meas_kind = self.p1.get('measurement', 'difference')
        self.meas = self.diff if self.meas_kind == 'difference' else self.data
        group = 'differences' if self.meas_kind == 'difference' else 'outputs'
        nkey = (group,) + (dkey if self.meas_kind == 'difference' else (self.cat, self.data_pos, self.sel, self.lab))
        self.null = load(self.res['nulling'].get(nkey))
        self.ok = self.meas is not None and self.data is not None
        # phase1.random_sets (more random positions): every listed random set's stack and data minus it
        self.rsets = {rp: (load(self.res['outputs'].get((self.cat, rp, self.sel, self.lab), {}).get('npz')),
                           load(self.res['differences'].get((self.cat, self.data_pos, rp, self.sel, self.lab),
                                                            {}).get('npz')))
                      for rp in (self.p1.get('random_sets') or {}).get('sets', [])}

    @property
    def radii(self) -> np.ndarray:
        return self.data['RApArcmin']

    def n_patch(self, st: Dict) -> Optional[int]:
        return st['meta'].get('n_patch')

    def block(self, st: Dict, tags: Sequence[str], key: str = 'cov_jk') -> Tuple[np.ndarray, np.ndarray]:
        """Profiles of the given maps, concatenated, and their joint covariance block."""
        n = len(self.radii)
        ks = [st['tags'].index(t) for t in tags]
        idx = np.concatenate([np.arange(k * n, (k + 1) * n) for k in ks])
        return np.concatenate([st['profile'][k] for k in ks]), st[key][np.ix_(idx, idx)]


def _err(st: Dict, k: int, key: str = 'cov_jk') -> np.ndarray:
    n = st['profile'].shape[1]
    return np.sqrt(np.diag(st[key])[k * n:(k + 1) * n])


def _f(v, fmt='.4g') -> str:
    return '' if v is None or (isinstance(v, float) and not np.isfinite(v)) else format(v, fmt)


def ivw_mean(x: np.ndarray, C: np.ndarray) -> Tuple[float, float]:
    """Inverse-variance weighted mean 1^T C^-1 x / 1^T C^-1 1 and its error."""
    ok, why = tsz_stack.covariance_ok(C)
    if not ok:
        print(f"[phase1] weighted mean: covariance {why}: nan")
        return np.nan, np.nan
    ci1 = np.linalg.solve(C, np.ones(len(x)))
    w = ci1.sum()
    return float(ci1 @ x / w), float(1. / np.sqrt(w))


##################################################################################
# SED fits on the measurement

def sed_variant(s: Sample, variant: Dict[str, str], cset: str, T_d: float, levels: Sequence[str]) -> Dict:
    """Fits of one variant on the measurement (jackknife covariance, Hartlap)."""
    sed = s.cfg['sed']
    const = tsz_sed.get_constants(sed.get('constants', 'codata'))
    conv, nu_ref = sed.get('dust_convention', 'eq13'), float(sed.get('nu_ref_ghz', 220.)) * 1e9
    bands = tsz_sed.make_bands(cset, sed)
    radii = s.radii
    n = len(radii)
    tags = [variant[b] for b in BANDS]
    x, C = s.block(s.meas, tags)
    d = x.reshape(3, n)
    nsamp = s.n_patch(s.meas)
    rmin = float(s.p1.get('r_min_significance', 2.875))
    g0 = (sed.get('level0') or {}).get('beta_grid')
    g1 = (sed.get('level1') or {}).get('beta_grid')
    grid = lambda g: None if not g else np.arange(g['start'], g['stop'] + 0.5 * g['step'], g['step'])
    out = {'tags': tags}
    for lev in levels:
        try:
            out[lev] = _fit_level(lev, d, C, radii, bands, const, T_d, conv, nu_ref, nsamp, rmin, grid(g0), grid(g1), s,
                                  tags)
        except (ValueError, np.linalg.LinAlgError) as e:
            print(f"[phase1] {s.name} {tags} {lev}: {e}")
            out[lev] = {'message': str(e)}
    return out


def _fit_level(lev, d, C, radii, bands, const, T_d, conv, nu_ref, nsamp, rmin, grid0, grid1, s, tags):
    """One fit level of sed_variant (raises ValueError on too few jackknife patches)."""
    n = len(radii)
    if lev in ('L0', 'L0_all'):
        r0 = 3. if lev == 'L0' else 0.
        sel = radii >= r0
        h = tsz_stack.hartlap(nsamp, int(sel.sum()))
        return tsz_sed.level0_fit(d, C, radii, bands, const, T_d=T_d, r_min=r0, covariance='joint',
                                  beta_grid=grid0, dust_convention=conv, nu_ref=nu_ref, hartlap=h)
    if lev in ('L1_all', 'L1_rmin'):
        sel = radii >= (0. if lev == 'L1_all' else rmin)
        h = tsz_stack.hartlap(nsamp, 3 * int(sel.sum()))
        r = tsz_sed.level1_fit(d, C, bands, const, T_d, beta_grid=grid1, sel=sel,
                               dust_convention=conv, nu_ref=nu_ref, hartlap=h)
        G, idx = tsz_sed.level1_operator(C, bands, const, T_d, r['beta'], sel, conv, nu_ref)
        r['G'], r['idx'] = G[:int(sel.sum())], idx
        return r
    if lev == 'L2':
        if s.null is None:
            return {'message': 'no point-source responses (no _psnull file)'}
        p_bands = np.stack([s.null['p'][s.null['tags'].index(t)] for t in tags])
        l2 = s.p1.get('level2') or {}
        q = tsz_stack.point_source_response({'source': 'gaussian', 'fwhm': float(l2.get('extended_fwhm_arcmin', 4.)),
                                             'sampling': 'continuous'}, radii, s.data.get('RApEdgesArcmin'))
        h = tsz_stack.hartlap(nsamp, 3 * n)
        return tsz_sed.level2_fit(d, C, bands, const, T_d, p_bands, q, beta_grid=grid1,
                                  dust_convention=conv, nu_ref=nu_ref, hartlap=h)
    raise ValueError(f"unknown level {lev}")


def _corr_ab(r: Dict) -> Optional[float]:
    c = r.get('cov_AB')
    if c is None or not np.all(np.isfinite(c)):
        return None
    return float(c[0, 1] / np.sqrt(c[0, 0] * c[1, 1]))


def amplitude_vs_map(s: 'Sample', yref: str, trio: Sequence[str], r1: Dict, outer: np.ndarray) -> Tuple[float, float]:
    """Amplitude of a level 1 y (fit r1 on all bins, its G at the best-fit beta) relative to map yref
    over the bins `outer`, with the joint jackknife covariance of yref and y = G d (beta held fixed)."""
    n = len(s.radii)
    xall, Call = s.block(s.meas, [yref] + list(trio))
    no = int(outer.sum())
    Tm = np.zeros((2 * no, 4 * n))
    Tm[:no, np.flatnonzero(outer)] = np.eye(no)
    Tm[no:, n + r1['idx']] = r1['G'][outer]
    v = Tm @ xall
    return tsz_compare.amplitude_ratio(v[:no], v[no:], Tm @ Call @ Tm.T)


def _beta_txt(r: Dict) -> str:
    return f"{_f(r['beta'], '.3f')} [{_f(r['beta_lo'], '.2f')}, {_f(r['beta_hi'], '.2f')}]"


##################################################################################
# Tables per sample

def tables_sample(s: Sample) -> Dict[str, List[Dict]]:
    """Rows of every per-sample table."""
    T = {k: [] for k in ('profiles', 'nulls', 'significance', 'route_n_spread', 'route_s', 'route_s_y',
                         'route_s_amplitude', 'route_s_commonbeam', 'nulled', 'redshift_trend')}
    radii = s.radii
    n = len(radii)
    rmin = float(s.p1.get('r_min_significance', 2.875))
    outer = radii >= rmin
    meas = s.meas
    for k, t in enumerate(meas['tags']):
        kd = s.data['tags'].index(t)
        for i, R in enumerate(radii):
            row = {'sample': s.name, 'map': t, 'R0': R, 'data': s.data['profile'][kd, i],
                   'data_err_jk': _err(s.data, kd)[i]}
            if s.rand is not None:
                kr = s.rand['tags'].index(t)
                row.update(random=s.rand['profile'][kr, i], random_err_jk=_err(s.rand, kr)[i])
            if s.diff is not None:
                kk = s.diff['tags'].index(t)
                row.update(diff=s.diff['profile'][kk, i], diff_err_jk=_err(s.diff, kk)[i])
            T['profiles'].append(row)
        if s.rand is not None:
            kr = s.rand['tags'].index(t)
            T['nulls'].append({'sample': s.name, 'map': t, 'chi2_jk': float(s.rand['chi2_jk'][kr]), 'dof': n,
                               'pte_jk': float(s.rand['pte_jk'][kr])})
        x, C = s.block(meas, [t])
        for which, st in ((s.meas_kind, meas), ('data', s.data)):
            xx, CC = s.block(st, [t])
            sg = tsz_stack.significance(xx[outer], CC[np.ix_(outer, outer)], s.n_patch(st))
            T['significance'].append({'sample': s.name, 'map': t, 'vector': which, 'chi2_jk': sg['chi2'],
                                      'dof': int(outer.sum()), 'pte_jk': sg['pte'], 'snr': sg['snr_total']})
    # (iii) route N spread
    rn = [t for t in s.p1.get('route_n', []) if t in meas['tags']]
    if len(rn) < 2:
        print(f"[phase1] {s.name}: fewer than two route-N maps, no spread table")
    else:
        prof = np.stack([meas['profile'][meas['tags'].index(t)] for t in rn])
        efid = _err(meas, meas['tags'].index('nilc-fid')) if 'nilc-fid' in meas['tags'] else np.full(n, np.nan)
        for i, R in enumerate(radii):
            T['route_n_spread'].append({'sample': s.name, 'R0': R, 'n_maps': len(rn), 'mean': prof[:, i].mean(),
                                        'std': prof[:, i].std(ddof=1), 'min': prof[:, i].min(), 'max': prof[:, i].max(),
                                        'range_over_err_fid': (prof[:, i].max() - prof[:, i].min()) / efid[i]})
    # (iv) route S
    variants = s.p1.get('variants') or {}
    cb = set(s.p1.get('common_beam_variants') or [])
    sets = [s.p1.get('sed_reference', {'coefficients': 'passband', 'T_d': 20.})]
    if s.p1.get('sed_bracket'):
        sets.append(s.p1['sed_bracket'])
    fits = {}
    for vname, var in variants.items():
        if not all(t in meas['tags'] for t in var.values()):
            continue
        for j, st_ in enumerate(sets):
            levels = ['L0', 'L1_all', 'L1_rmin'] + (['L0_all'] if vname in cb else [])
            if j == 0 and (s.p1.get('level2') or {}).get('enabled'):
                levels.append('L2')
            fv = sed_variant(s, var, st_['coefficients'], float(st_['T_d']), levels)
            fits[(vname, st_['coefficients'])] = fv
            for lev in levels:
                r = fv[lev]
                if 'beta' not in r:
                    T['route_s'].append({'sample': s.name, 'variant': vname, 'set': st_['coefficients'],
                                         'T_d': st_['T_d'], 'level': lev, 'note': r.get('message', '')})
                    continue
                T['route_s'].append({'sample': s.name, 'variant': vname, 'set': st_['coefficients'], 'T_d': st_['T_d'],
                                     'level': lev, 'beta': r['beta'], 'beta_lo': r['beta_lo'], 'beta_hi': r['beta_hi'],
                                     'chi2': r['chi2'], 'dof': r['dof'],
                                     'pte': float(stats.chi2.sf(r['chi2'], r['dof'])) if r['dof'] > 0 and np.isfinite(r['chi2']) else None,
                                     'A_point': r.get('A'), 'A_point_err': r.get('A_err'),
                                     'B_ext': r.get('B'), 'B_ext_err': r.get('B_err'), 'corr_AB': _corr_ab(r),
                                     'note': (r.get('message', '') + (' |corr(A, B)| > 0.95: A and B nearly degenerate'
                                                                      if abs(_corr_ab(r) or 0.) > 0.95 else '')).strip()})
        ref = fits.get((vname, sets[0]['coefficients']))
        if ref is None or 'y' not in ref['L1_all']:
            continue
        r1 = ref['L1_all']
        for i, R in enumerate(radii):
            T['route_s_y'].append({'sample': s.name, 'variant': vname, 'R0': R, 'y_L1': r1['y'][i],
                                   'y_L1_err': float(np.sqrt(r1['cov_y'][i, i]))})
        # amplitude of the level 1 y against the y maps, joint jackknife covariance; systematic
        # spread over the T_d grid and the coefficient sets (beta refitted for each)
        sys_fits = []
        for cset in [st_['coefficients'] for st_ in sets]:
            for T_d in (s.cfg.get('sed') or {}).get('T_d_grid', [sets[0]['T_d']]):
                f_ = fits.get((vname, cset)) if float(T_d) == float(sets[0]['T_d']) else None
                if f_ is None or 'y' not in f_.get('L1_all', {}):
                    f_ = sed_variant(s, var, cset, float(T_d), ['L1_all'])
                if 'y' in f_['L1_all']:
                    sys_fits.append(f_['L1_all'])
        for yref in s.p1.get('y_references', []):
            if yref not in meas['tags']:
                continue
            sr, se = amplitude_vs_map(s, yref, ref['tags'], r1, outer)
            s_sys = [amplitude_vs_map(s, yref, ref['tags'], f_, outer)[0] for f_ in sys_fits]
            T['route_s_amplitude'].append({'sample': s.name, 'variant': vname, 'reference_map': yref,
                                           'bins': f"R0 >= {rmin:g}'", 's': sr, 's_err_stat_beta_fixed': se,
                                           's_sys_halfrange': 0.5 * (max(s_sys) - min(s_sys)) if s_sys else None,
                                           'n_sys_fits': len(s_sys)})
    for vname in cb:
        native = vname.split('-cb')[0]
        a, b = fits.get((vname, sets[0]['coefficients'])), fits.get((native, sets[0]['coefficients']))
        if a is None or b is None or 'beta' not in a['L1_all'] or 'beta' not in b['L1_all']:
            continue
        T['route_s_commonbeam'].append({
            'sample': s.name, 'common_beam_variant': vname, 'native': native,
            'L1_all_beta_cb': a['L1_all']['beta'], 'L1_all_beta_native': b['L1_all']['beta'],
            'L1_all_chi2_cb': a['L1_all']['chi2'], 'L1_all_chi2_native': b['L1_all']['chi2'], 'dof': a['L1_all']['dof'],
            'L0_all_beta_cb': a.get('L0_all', {}).get('beta'), 'L0_all_chi2_cb': a.get('L0_all', {}).get('chi2'),
            'L0_beta_cb': a['L0']['beta'], 'L0_beta_native': b['L0']['beta']})
    # (v) nulled
    if s.null is not None:
        for k, t in enumerate(s.null['tags']):
            if not np.all(np.isfinite(s.null['p'][k])):
                continue
            rows = s.null['null_bins']
            ck = 'jk' if 'null_cov_jk' in s.null else 'boot'
            en = np.sqrt(np.diag(s.null[f'null_cov_{ck}'][k]))
            em = np.sqrt(np.clip(np.diag(s.null[f'marg_cov_{ck}'][k]), 0, None))
            for j, i in enumerate(rows):
                T['nulled'].append({'sample': s.name, 'map': t, 'R0': radii[i], 'nulled': s.null['null_x'][k, j],
                                    'nulled_err': en[j], 'marg': s.null['marg_x'][k, i], 'marg_err': em[i],
                                    'marg_amp': s.null['marg_amp'][k], 'marg_amp_err': s.null['marg_amp_err'][k],
                                    'null_chi2': s.null[f'null_chi2_{ck}'][k], 'null_pte': s.null[f'null_pte_{ck}'][k],
                                    'ref_bin_R0': radii[int(s.null['ref_bin'])]})
    # (vii) redshift trend: the vectors over R0 >= r_min and their jackknife covariance; the template
    # fit needs every sample, so it is done in run()
    trend = {}
    for t in s.p1.get('y_references', []):
        if t in meas['tags']:
            x, C = s.block(meas, [t])
            trend[('N', t)] = (x[outer], C[np.ix_(outer, outer)])
    for vname in variants:
        ref = fits.get((vname, sets[0]['coefficients']))
        if ref is None or 'y' not in ref['L1_all']:
            continue
        r1 = ref['L1_all']
        Cy = r1['G'] @ s.block(meas, ref['tags'])[1][np.ix_(r1['idx'], r1['idx'])] @ r1['G'].T
        trend[('S', f'L1 y {vname}')] = (r1['y'][outer], Cy[np.ix_(outer, outer)])
    T['_trend'] = trend
    T['_fits'] = fits
    return T


def tables_selections(s: Sample) -> Dict[str, List[Dict]]:
    """Radio, consistency and mass-bin tables from the selection stacks."""
    T = {'sel_radio': [], 'sel_consistency': [], 'sel_mass': []}
    if s.res_sel is None:
        return T
    r, cat, lab = s.res_sel, s.cat, s.res_sel['outlier_labels'][0]
    dpos, rpos = s.data_pos, s.rand_pos
    rmin = float(s.p1.get('r_min_significance', 2.875))
    radio = next((x for x in r['selections'] if x and x.startswith('radio-clean')), None)
    if radio:
        dd = load(r['dd_differences'].get((cat, dpos, rpos, None, radio, lab), {}).get('npz'))
        if dd is not None:
            n, m = dd['profile'].shape[1], dd['profile'].size
            for k, t in enumerate(dd['tags']):
                ea = np.sqrt(np.diag(dd['cov_jk_joint'])[k * n:(k + 1) * n])
                eb = np.sqrt(np.diag(dd['cov_jk_joint'])[m + k * n:m + (k + 1) * n])
                ed = _err(dd, k)
                for i, R in enumerate(dd['RApArcmin']):
                    T['sel_radio'].append({'sample': s.name, 'map': t, 'selection': radio, 'R0': R,
                                           'full_dmr': dd['profile_a'][k, i], 'full_err': ea[i],
                                           'cut_dmr': dd['profile_b'][k, i], 'cut_err': eb[i],
                                           'cut_minus_full': dd['profile'][k, i], 'diff_err_jk': ed[i],
                                           'chi2_jk': float(dd['chi2_jk'][k]), 'pte_jk': float(dd['pte_jk'][k])})
    for a, b in (('field-NGC', 'field-SGC'), ('des', 'nondes')):
        f = load(r['dd_differences'].get((cat, dpos, rpos, a, b, lab), {}).get('npz'))
        vec = 'data minus random'
        if f is None:
            f = load(r['sel_differences'].get((cat, dpos, a, b, lab), {}).get('npz'))
            vec = 'data'
        if f is None:
            continue
        for k, t in enumerate(f['tags']):
            T['sel_consistency'].append({'sample': s.name, 'pair': f'{b} - {a}', 'vector': vec, 'map': t,
                                         'chi2_jk': float(f['chi2_jk'][k]), 'dof': f['profile'].shape[1],
                                         'pte_jk': float(f['pte_jk'][k])})
    for msel in [x for x in r['selections'] if x and x.startswith('mstar-bin')]:
        f = load(r['sel_differences'].get((cat, dpos, None, msel, lab), {}).get('npz'))
        if f is None:
            continue
        rc = load(r['rc_differences'].get((cat, dpos, rpos, None, msel, lab), {}).get('npz'))
        radii = f['RApArcmin']
        n = len(radii)
        outer = radii >= rmin
        K = len(f['tags'])

        def amp(g, k):
            ia = np.arange(k * n, (k + 1) * n)
            ib = K * n + ia
            C = g['cov_jk_joint'][np.ix_(np.r_[ia[outer], ib[outer]], np.r_[ia[outer], ib[outer]])]
            return tsz_compare.amplitude_ratio(g['profile_a'][k][outer], g['profile_b'][k][outer], C)

        for k, t in enumerate(f['tags']):
            s_raw, e_raw = amp(f, k)
            s_rc, e_rc = amp(rc, k) if rc is not None else (None, None)
            eb = np.sqrt(np.diag(f['cov_jk_joint'])[K * n + np.arange(k * n, (k + 1) * n)])
            erc = np.sqrt(np.diag(rc['cov_jk_joint'])[K * n + np.arange(k * n, (k + 1) * n)]) if rc is not None else None
            for i, R in enumerate(radii):
                T['sel_mass'].append({'sample': s.name, 'map': t, 'selection': msel, 'R0': R,
                                      'data': f['profile_b'][k, i], 'data_err_jk': eb[i],
                                      'data_minus_full_random': None if rc is None else rc['profile_b'][k, i],
                                      'data_minus_full_random_err_jk': None if rc is None else erc[i],
                                      'amplitude_vs_full_random_corrected': s_rc, 'amplitude_rc_err': e_rc,
                                      'amplitude_vs_full_raw_data': s_raw, 'amplitude_raw_err': e_raw,
                                      'amplitude_bins': f"R0 >= {rmin:g}'"})
    return T


def tables_random_sets(s: Sample) -> Dict[str, List[Dict]]:
    """Comparison of random position sets (phase1.random_sets: sets, reference), per map: the null of
    each random stack (all bins), data minus it over R0 >= r_min, and its errors relative to data minus
    the reference set (jackknife and bootstrap), with the ratio expected for independent errors."""
    T = {'random_sets': [], 'random_sets_errors': []}
    rs = s.p1.get('random_sets') or {}
    ref = rs.get('reference')
    if not s.rsets:
        return T
    if ref not in s.rsets:
        print(f"[phase1] warning: {s.name}: phase1.random_sets.reference {ref!r} is not in its sets "
              f"{list(s.rsets)}; no error ratios")
    rmin = float(s.p1.get('r_min_significance', 2.875))
    radii = s.radii
    outer = radii >= rmin
    ref_rand, ref_diff = s.rsets.get(ref, (None, None))
    if ref_rand is None:
        ref_diff = None   # no error ratios without the reference set's stacks
    for t in s.data['tags']:
        kd = s.data['tags'].index(t)
        n_d = float(s.data['counts'][kd])
        for rp, (rand, diff) in s.rsets.items():
            row = {'sample': s.name, 'selection': tsz_stack.sel_label(s.sel), 'map': t, 'positions': rp,
                   'reference': ref}
            if rand is None or diff is None:
                T['random_sets'].append(dict(row, note='stack outputs missing'))
                continue
            kr, kk = rand['tags'].index(t), diff['tags'].index(t)
            row.update(n_random=int(rand['counts'][kr]), null_chi2_jk=float(rand['chi2_jk'][kr]),
                       null_dof=len(radii), null_pte_jk=float(rand['pte_jk'][kr]))
            x, C = s.block(diff, [t])
            sg = tsz_stack.significance(x[outer], C[np.ix_(outer, outer)], s.n_patch(diff))
            row.update(dmr_chi2_jk=sg['chi2'], dmr_dof=int(outer.sum()), dmr_pte_jk=sg['pte'], dmr_snr=sg['snr_total'])
            ej, eb = _err(diff, kk), _err(diff, kk, 'cov_boot')
            if ref_diff is not None:
                kf = ref_diff['tags'].index(t)
                rj, rb = ej / _err(ref_diff, kf), eb / _err(ref_diff, kf, 'cov_boot')
                n_ref = float(ref_rand['counts'][ref_rand['tags'].index(t)])
                expect = float(np.sqrt((1. / n_d + 1. / row['n_random']) / (1. / n_d + 1. / n_ref)))
                row.update(err_ratio_jk_outer_mean=float(np.mean(rj[outer])),
                           err_ratio_boot_outer_mean=float(np.mean(rb[outer])), err_ratio_expected_independent=expect)
                for i, R in enumerate(radii):
                    T['random_sets_errors'].append({'sample': s.name, 'selection': row['selection'], 'map': t,
                                                    'positions': rp, 'reference': ref, 'R0': R,
                                                    'dmr': diff['profile'][kk, i], 'dmr_err_jk': ej[i],
                                                    'dmr_err_boot': eb[i], 'err_ratio_jk': rj[i],
                                                    'err_ratio_boot': rb[i], 'expected_independent': expect})
            T['random_sets'].append(row)
    return T


##################################################################################
# Figures

def figures(samples: List[Sample], per: Dict[str, Dict], out_dir: str, root: str) -> None:
    ok = [s for s in samples if s.ok]
    if not ok:
        return
    ns = len(ok)
    # route N maps and route S level 1 y, per sample
    fig, axes = plt.subplots(2, ns, figsize=(4 * ns, 6.5), squeeze=False)
    for j, s in enumerate(ok):
        r = s.radii
        for t in s.p1.get('route_n', []):
            if t in s.meas['tags']:
                k = s.meas['tags'].index(t)
                axes[0, j].errorbar(r, s.meas['profile'][k], _err(s.meas, k), fmt='o-', ms=2, lw=0.8, label=t)
        for (vname, cset), fv in per[s.name]['_fits'].items():
            if cset != (s.p1.get('sed_reference') or {}).get('coefficients', 'passband'):
                continue
            r1 = fv['L1_all']
            if 'y' not in r1:
                continue
            axes[1, j].errorbar(r * (1 + 0.01 * len(axes[1, j].lines)), r1['y'], np.sqrt(np.diag(r1['cov_y'])),
                                fmt='s-', ms=2, lw=0.8, label=vname)
        for ax in axes[:, j]:
            ax.axhline(0, c='k', lw=0.5)
            ax.set_xlabel(r'$R_0$ [arcmin]')
        axes[0, j].set_title(f"{s.name}: route N ({s.meas_kind})", fontsize=8)
        axes[1, j].set_title(f"{s.name}: route S, level 1 y", fontsize=8)
    axes[0, 0].set_ylabel(r'$\langle\Delta y\rangle$')
    axes[1, 0].set_ylabel(r'$\langle\Delta y\rangle$')
    axes[0, 0].legend(fontsize=4)
    axes[1, 0].legend(fontsize=4)
    save_figure(fig, os.path.join(out_dir, 'profiles_routes'), root)
    # variants: beta and chi2 per variant and sample (level 1, all bins, reference set)
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    for s in ok:
        rows = [r for r in per[s.name]['route_s'] if r['level'] == 'L1_all' and 'beta' in r
                and r['set'] == (s.p1.get('sed_reference') or {}).get('coefficients', 'passband')]
        names = [r['variant'] for r in rows]
        axes[0].plot(range(len(rows)), [r['beta'] for r in rows], 'o-', label=s.name)
        axes[1].plot(range(len(rows)), [r['chi2'] / r['dof'] for r in rows], 'o-', label=s.name)
        for ax in axes:
            ax.set_xticks(range(len(rows)))
            ax.set_xticklabels(names, rotation=45, ha='right', fontsize=6)
    axes[0].set_ylabel(r'level 1 $\beta$')
    axes[1].set_ylabel(r'level 1 $\chi^2$/dof')
    axes[0].legend(fontsize=6)
    save_figure(fig, os.path.join(out_dir, 'variants'), root)
    # selections on nilc-fid
    fig, axes = plt.subplots(1, ns, figsize=(4 * ns, 3.5), squeeze=False)
    for j, s in enumerate(ok):
        ax = axes[0, j]
        rows = [r for r in per[s.name]['sel_radio'] if r['map'] == 'nilc-fid']
        if rows:
            R = np.array([r['R0'] for r in rows])
            ax.errorbar(R, [r['full_dmr'] for r in rows], [r['full_err'] for r in rows], fmt='o-', ms=2, label='full (d-r)')
            ax.errorbar(R * 1.01, [r['cut_dmr'] for r in rows], [r['cut_err'] for r in rows], fmt='s-', ms=2,
                        label=f"{rows[0]['selection']} (d-r)")
        for msel in sorted({r['selection'] for r in per[s.name]['sel_mass'] if r['map'] == 'nilc-fid'}):
            rows = [r for r in per[s.name]['sel_mass'] if r['map'] == 'nilc-fid' and r['selection'] == msel]
            R = np.array([r['R0'] for r in rows])
            ax.errorbar(R * 1.02, [r['data'] for r in rows], [r['data_err_jk'] for r in rows], fmt='^--', ms=2,
                        lw=0.7, label=f"{msel} (data)")
        ax.axhline(0, c='k', lw=0.5)
        ax.set_title(f"{s.name}: nilc-fid selections", fontsize=8)
        ax.set_xlabel(r'$R_0$ [arcmin]')
        ax.legend(fontsize=4)
    save_figure(fig, os.path.join(out_dir, 'selections'), root)


##################################################################################
# Driver

NOTES = {
    'profiles': "Profiles per map and bin: data, random-s1 and data minus random, with jackknife errors (map units: y or uK).",
    'nulls': "Random-position stacks: chi2 against zero over all nine bins, jackknife + Hartlap.",
    'significance': "chi2 against zero over R0 >= r_min (six bins), jackknife + Hartlap; S/N = sqrt(chi2). 'vector': the measurement (data minus random by default) and data.",
    'route_n_spread': "Spread of the route-N y maps per bin (the measurement): mean, std (ddof 1), min, max, (max - min) / jackknife error of nilc-fid.",
    'route_s': "Route S fits per variant on the measurement, jackknife covariance + Hartlap. L0: beta from R0 >= 3' (f220 as dust tracer); L0_all: all nine bins; L1_all / L1_rmin: level 1 on all bins / R0 >= r_min; L2: level 1 with the dust tied to the point-source response (A, each band's own response) plus an extended part of fixed shape (B, a Gaussian of phase1.level2.extended_fwhm_arcmin, not convolved with the band beams). beta interval: delta chi2 = 1.",
    'route_s_y': "Level 1 y profile (all bins, reference coefficient set) per variant; errors include 1/h (Hartlap).",
    'route_s_amplitude': "Amplitude of the level 1 y relative to a route-N map over R0 >= r_min: s = x^T A x' / x^T A x (A = C_xx^-1). s_err_stat_beta_fixed: linear propagation through the joint jackknife covariance of the map and of y = G d with beta held at its best fit, a lower bound on the error. s_sys_halfrange: half the range of s over the sed T_d grid and the coefficient sets (reference and bracket), beta refitted for each: a systematic column.",
    'route_s_commonbeam': "Common-beam variants against their native counterpart (reference set): level 1 beta and chi2 on all nine bins; level 0 beta (R0 >= 3') and, for the common beam, level 0 on all nine bins.",
    'nulled': "Point-source nulled profile x_i - (p_i / p_k) x_k (k: ref_bin_R0) and the GLS-marginalised profile with the fitted amplitude, jackknife errors; chi2/PTE of the nulled vector.",
    'redshift_trend': "Per sample, over R0 >= r_min (six bins), for the route N reference maps and the level 1 y of every route S variant: (a) template_amplitude: the amplitude of a FIXED template, the same quantity's profile in the template sample (template_sample), s = t^T C^-1 x / t^T C^-1 t with C the sample's jackknife covariance and C^-1 scaled by the Hartlap factor h(n_patch, 6), error (h t^T C^-1 t)^-1/2 (the template's own noise is ignored, so the template sample has s = 1 exactly); (b) mean6: the plain mean over the six bins, error sqrt(1^T C 1) / 6 (no inversion, no Hartlap). z_mean: mean catalogue redshift of the objects kept for z_mask_map (the measurement's outlier label and cuts).",
    'sel_radio': "Radio cut: data minus random of the full sample and of the cut sample, and their double difference with its jackknife error from the four stacks' joint leave-one-patch-out samples; chi2/PTE of the double difference (all bins).",
    'sel_consistency': "Disjoint sub-samples: (b - a) chi2/PTE over all bins against zero, joint jackknife (shared map noise), on data minus random where the random selections exist, else on data ('vector').",
    'sel_mass': "Stellar-mass bins (no random counterpart of their own): data profiles; data minus the FULL sample's random stack; and each bin's amplitude relative to the full sample over R0 >= r_min, on random-corrected vectors (bin - r_full against full - r_full; joint jackknife of the three stacks) and on raw data vectors (joint jackknife of the nested data samples).",
    'random_sets': "Random position sets (phase1.random_sets), per map: null of the random stack (chi2 against zero over all bins, jackknife + Hartlap); data minus that set over R0 >= r_min (chi2, PTE, S/N = sqrt(chi2), jackknife + Hartlap); and the mean over R0 >= r_min of the per-bin error ratio of data minus that set to data minus the reference set, jackknife (shared map noise included) and bootstrap (C_data + C_random), with sqrt((1/N_d + 1/N_r) / (1/N_d + 1/N_ref)) from the stacked counts, the ratio if every object's error were independent. The null rows of random-s1, random-s2 and their union are not independent tests: the union contains both sets, and all three share the map.",
    'random_sets_errors': "Per bin: data minus each random set, its jackknife and bootstrap errors, and their ratios to those of data minus the reference set (random_sets).",
}


def mean_redshift(s: 'Sample') -> Tuple[Optional[float], Optional[str]]:
    """Mean catalogue redshift over the objects kept for one map (the measurement's outlier label,
    drop_nonfinite, catalogue cuts and phase1.selection): nilc-fid if stacked, else the first map.
    Columns from data.catalogue_columns."""
    cfg = s.cfg
    tags = [m['tag'] for m in cfg['maps']]
    ref = 'nilc-fid' if 'nilc-fid' in tags else tags[0]
    fpath = s.res['inputs'][(s.cat, s.data_pos)][tags.index(ref)]
    if not os.path.exists(fpath):
        return None, None
    fl = tsz_stack.load_filtering(fpath)
    path = s.res['catalogues'].get((s.cat, s.data_pos)) or fl['meta'].get('catalogue_file')
    if not path or not os.path.exists(path):
        return None, None
    cols = dict(cfg['data'].get('catalogue_columns') or tsz_stack.CATALOGUE_COLUMNS)
    cat = tsz_stack.read_catalogue(path, cols)
    sel = cfg.get('selection', {})
    outlier, multi = tsz_stack._parse_label(s.lab)
    cuts = dict(mvir=cat.get('mvir'), mvir_range=sel.get('mvir_range'), z=cat.get('z'), z_range=sel.get('z_range'))
    keep = None
    if s.sel is not None:
        keep = tsz_stack.load_selection(s.res['selection_files'][(s.cat, s.data_pos, s.sel)], len(cat['z']),
                                        fl['meta'])[0]
    mask = tsz_stack.map_masks(fl['filtmask'][:, -1][None].astype(float), fl['filtmap'][None], outlier, multi,
                               drop_nonfinite=bool(sel.get('drop_nonfinite', True)), keep=keep, **cuts)[0]
    return float(np.mean(cat['z'][mask])), ref


def trend_rows(samples: List['Sample'], per: Dict, template_sample: Optional[str]) -> List[Dict]:
    """Redshift-trend rows: template amplitude and six-bin mean per sample and quantity."""
    rows = []
    names = [s.name for s in samples]
    tname = template_sample if template_sample in names else (names[0] if names else None)
    if tname is None:
        return rows
    tmpl = per[tname]['_trend']
    for s in samples:
        for key, (x, C) in per[s.name]['_trend'].items():
            row = {'sample': s.name, 'z_mean': s.z_mean, 'z_mask_map': s.z_ref, 'route': key[0], 'quantity': key[1],
                   'template_sample': tname}
            nsamp = s.n_patch(s.meas)
            m6 = float(np.mean(x))
            e6 = float(np.sqrt(np.ones(len(x)) @ C @ np.ones(len(x)))) / len(x)
            row.update(mean6=m6, mean6_err=e6)
            ok, why = tsz_stack.covariance_ok(C)
            if key in tmpl and ok:
                t = tmpl[key][0]
                h = tsz_stack.hartlap(nsamp, len(x))
                cit = np.linalg.solve(C, t)
                F = h * (t @ cit)
                row.update(template_amplitude=float(h * (cit @ x) / F), template_amplitude_err=float(1. / np.sqrt(F)))
            else:
                row.update(template_amplitude=None, template_amplitude_err=None,
                           note='' if key in tmpl else f'no template for {key[1]} in {tname}')
                if not ok:
                    row['note'] = f'covariance {why}'
            rows.append(row)
    return rows


def run(cfg: Dict, base: Optional[str] = None) -> str:
    """Tables and figures for every sample of the summary config."""
    base = base or os.path.dirname(os.path.abspath(__file__))
    root = os.path.expandvars(cfg['output']['root'])
    out_dir = tsz_stack._fmt(cfg.get('out_dir', '{tsz_root}/phase1/summary'), tsz_root=cfg['tsz_root'])
    check_inside(out_dir, root)
    samples, per, notes = [], {}, []
    for name, spec in cfg['samples'].items():
        s = Sample(name, spec, base)
        if not s.ok:
            notes.append(f"{name}: stack outputs missing, skipped")
            print(f"[phase1] {name}: stack outputs missing, skipped")
            continue
        s.z_mean, s.z_ref = mean_redshift(s) if cfg.get('redshift_from_catalogue', False) else (None, None)
        T = tables_sample(s)
        T.update(tables_selections(s))
        T.update(tables_random_sets(s))
        per[name] = T
        samples.append(s)
        for key, rows in T.items():
            if key.startswith('_') or not rows:
                continue
            if key in ('profiles', 'route_s_y', 'nulled', 'sel_radio', 'sel_mass'):
                write_table(rows, os.path.join(out_dir, name, key), root, note=NOTES.get(key))
    trows = trend_rows(samples, per, cfg.get('template_sample', 'LRG_z1'))
    for T in per.values():
        T['redshift_trend'] = []
    if samples:
        per[samples[0].name]['redshift_trend'] = trows
    for key in NOTES:
        rows = [r for T in per.values() for r in T.get(key, [])]
        if rows and key not in ('profiles', 'route_s_y', 'nulled', 'sel_radio', 'sel_mass'):
            write_table(rows, os.path.join(out_dir, key), root, note=NOTES[key])
    figures(samples, per, out_dir, root)
    tsz_stack.save_text_atomic(os.path.join(out_dir, 'README.md'), root,
                               "# Phase 1 summary\n\n" + __doc__.split('\n\n', 1)[1] + "\n\n"
                               + ('\n'.join(f"- {x}" for x in notes) + '\n' if notes else ''))
    print(f"[phase1] wrote {out_dir}")
    return out_dir


def main(argv: Optional[List[str]] = None) -> None:
    ap = argparse.ArgumentParser(description='Phase 1 summary tables and figures')
    ap.add_argument('-p', '--config', required=True, help='configs/tsz/stack_phase1_summary.yaml')
    args = ap.parse_args(argv)
    with open(args.config) as f:
        run(yaml.safe_load(f), base=os.getcwd())


if __name__ == '__main__':
    main()
