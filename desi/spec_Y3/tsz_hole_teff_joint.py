"""
tsz_hole_teff_joint.py
The gas temperature k_B T_eff = m_e c^2 <Delta y> / <Delta tau> of the tSZ and kSZ stacks of the same galaxies with the
same filter (the v2 filter (`DSigma_lensing`) and the central-hole v2 filter (`DSigma_lensing_hole1.96`,
`DSigma_lensing_hole2.59`)), over the six bins R0 >= 2.875' (r_min, valid for every filter), with a JOINT y-tau
delete-one jackknife on common sky patches. Provisional.

Inputs (read only):
- tSZ: the joint jackknife of tsz_hole_compare.py --joint-jk, $TSZ/hole/compare/joint_jk/{sample}.npz: per filter i the
  full sample's data-minus-random profile profile_{i}_full (maps, bins) and its leave-one-patch-out samples
  samples_{i}_full (100 patches, maps, bins) on the k-means patches of `centres` (patch id = row), ne_{i}_full the
  non-empty patches. Re-verified with tsz_hole_compare.load_joint (stack files unchanged, profiles reproduced).
- kSZ: tsz_hole_ksz.py run with jackknife.centres_file = that joint_jk file (configs/tsz/hole_ksz_*_tszpatches.yaml,
  $TSZ/hole/ksz_tszpatches/), so that kSZ patch id i is tSZ patch id i; its jk_samples_uK rows are mapped to patch ids
  with tsz_hole_compare.ksz_patch_rows. The production kSZ ($TSZ/hole/ksz/, its own k-means patches) is read for the
  reference errors (a) and the profile check. tau = tau_per_uK x kSZ (tau = T_kSZ / (r_V T_CMB v_los / c), the
  factor stored in the kSZ files).

Alignment (ENFORCED, non-zero exit): the kSZ file's jk_centres equal the joint_jk centres bit for bit (and its meta
names that file); the outer radii of the tSZ and kSZ agree; the common patches are those non-empty and finite on the
tSZ side and used and finite on the kSZ side for EVERY filter (reported: n_tsz, n_ksz, n_common). Every joint quantity
uses the common patches only; its jackknife covariance is (n - 1) / n sum d d^T with n = n_common. A patch left out
on one side would bias every joint variance low by about n_common / n_patch (its leave-one-out samples still contain
it on the other side), so n_common == n_patch is ENFORCED (check common_patches_all; the run still writes its tables).
Each kSZ file's meta.jackknife_centres.file_sha256 must equal the sha256 of the joint_jk file as it is now.

Per sample, y map (nilc-fid, nilc-cib_b1.6_T24.0) and part (each filter, and the inner part = v2-filter sum minus
central-hole sum per bin, for each hole in inner_holes):
- plain ratio of sums T = m_e c^2 Y / Tau (Y, Tau the six-bin sums) with four errors:
  a_old: y and tau independent, each with its own published jackknife (tSZ: all its non-empty patches; kSZ: the
         production $TSZ/hole/ksz/ jackknife on its own patches) = |T| hypot(sY / Y, sTau / Tau): reproduces the
         existing derived numbers (checks.mode_a);
  a_new: the same formula with the variances of the joint samples (common patches): a_new - a_old is the effect of
         the patch change alone only when n_common = n_patch (enforced);
  b:     the delete-one jackknife of the ratio itself, T_p = m_e c^2 Y_p / Tau_p over the common patches;
  c:     linear propagation with the measured covariance, |T| sqrt(sY^2/Y^2 + sTau^2/Tau^2 - 2 cov / (Y Tau));
  and rho, the correlation of Y and Tau over the joint samples; low_tau_snr where |Tau| / sTau < low_snr (the ratio
  and its errors are then not Gaussian: (b) can be dominated by patches where Tau_p nears zero).
- profile likelihood (tsz_ksz_ratio.fit_ratio, theta = y / tau profiled over the true tau profile, Delta chi2 = 1
  interval, fit guard tsz_ksz_ratio.fit_usable: theta > 0 and a closed interval) with
  joint:      the full joint covariance of the 12 numbers (6 y bins, 6 tau bins) from the common-patch samples;
  nocross:    the same samples with the y-tau cross block set to zero;
  own:        the published covariances, each on its own patches (tSZ all non-empty patches, kSZ production jackknife)
              and no cross block (the existing independent treatment).
  HARTLAP: fit_ratio divides the y, tau and cross blocks by h = (n - p - 2) / (n - 1) with p = 6, i.e. the joint
  12 x 12 covariance by h(n, 6). The inverse actually taken is that of the 6 x 6 residual covariance
  R(theta) = C_y + theta^2 C_tau - theta (C_ytau + C_ytau^T), a linear projection of the jackknife covariance whose
  sample estimate is Wishart in 6 dimensions with the same n, so p = 6 is the debiasing factor of that inverse.
  h(n, 12) = (n - 14) / (n - 1) (about 0.87 at n = 100 against 0.93) would be the factor of the 12 x 12 inverse,
  which the profiled chi2 never takes; it is recorded (hartlap_p12) for reference, not applied.
- the difference T(hole) - T(v2 filter) for each hole: b, the jackknife of T_h,p - T_v,p over the common patches;
  c, linear propagation with the 4 x 4 covariance of (Y_v, Tau_v, Y_h, Tau_h); a_old / a_new, the two filters'
  errors of that kind in quadrature (every correlation ignored), for reference.

Enforced checks (checks table; any FAIL makes the exit status non-zero after everything is written): the joint_jk
file passes tsz_hole_compare.load_joint (stack files unchanged, profiles reproduced); our six-bin y sums and their
jackknife errors (all non-empty tSZ patches) against $TSZ/hole/compare/data_sums.csv (sum_outer, err_jk; csv_rtol,
the table has 6 significant figures); the production kSZ tau sums and errors against data_tau.csv (catalogue_mean,
full); the new kSZ profile against the production one (ksz_profile_rtol, every valid bin); the alignment above; mode
(a_old) against the quoted derived numbers (checks.mode_a, to half a unit of the last quoted digit).

Outputs (new files only; every writer refuses an existing path, and --tag TAG appends _TAG to every stem): in
output.out_dir ($TSZ/hole/teff_joint/): teff_sums, teff_fits, teff_diff, checks, alignment (csv + md), joint_samples.npz
(the per-patch vectors), run.json; in output.figure_dir: {figure_prefix}teff (png, pdf) and {figure_prefix}summary.md.

    python desi/spec_Y3/tsz_hole_teff_joint.py -p desi/spec_Y3/configs/tsz/hole_teff_joint.yaml [--samples ...] [--tag T]
(rhliu_tSZ, from the worktree root; seconds on a login node.)
"""
import argparse
import csv
import datetime
import hashlib
import json
import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsz_ksz_ratio as R  # noqa: E402
import tsz_hole_compare as HC  # noqa: E402

FULL = 'full'


##################################################################################
# Small helpers

def fmt(template: str, **kw) -> str:
    """Environment variables expanded, then str.format."""
    return os.path.expandvars(str(template)).format(**kw)


def jk_cov(X: np.ndarray) -> np.ndarray:
    """(n - 1) / n sum (x_i - mean)(x_i - mean)^T of leave-one-out samples X (n, p)."""
    X = np.asarray(X, float).reshape(len(X), -1)
    d = X - X.mean(axis=0)
    return (len(X) - 1.) / len(X) * d.T @ d


def outer_idx(radii: np.ndarray, r_min: float, n_outer: int) -> np.ndarray:
    """Indices of the bins R0 >= r_min (tsz_hole_compare.outer_bins' rule); exactly n_outer of them."""
    io = HC.outer_bins(radii, r_min)
    if len(io) != n_outer:
        raise ValueError(f"{len(io)} bins with R0 >= {r_min} in {np.round(radii, 4).tolist()}, expected {n_outer}")
    return io


def quoted(s: str) -> Tuple[float, float]:
    """A quoted number and half a unit of its last digit (tsz_hole_compare.quoted)."""
    return HC.quoted(s)


def file_sha256(path: str) -> str:
    """sha256 of a file (as tsz_hole_ksz.sha256, which recorded meta.jackknife_centres.file_sha256)."""
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 24), b''):
            h.update(block)
    return h.hexdigest()


def safe_ratio(a: float, b: float) -> float:
    """a / b, NaN when b is zero or either is not finite."""
    return float(a / b) if np.isfinite(a) and np.isfinite(b) and b != 0 else np.nan


def common_ids(id_sets: Sequence[np.ndarray]) -> np.ndarray:
    """Sorted patch ids present in every set."""
    out = np.asarray(id_sets[0])
    for s in id_sets[1:]:
        out = np.intersect1d(out, s)
    return np.unique(out)


def rows_at(ids: np.ndarray, rows: np.ndarray, want: np.ndarray) -> np.ndarray:
    """The rows of patch ids `want` from (ids, rows) (ids sorted, unique; every wanted id present)."""
    ids = np.asarray(ids)
    pos = np.searchsorted(ids, want)
    if np.any(pos >= len(ids)) or not np.array_equal(ids[np.minimum(pos, len(ids) - 1)], want):
        raise ValueError("patch ids missing from a sample set")
    return np.asarray(rows)[pos]


##################################################################################
# Statistics (pure functions; tests/test_tsz_hole_teff_joint.py)

def ratio_stats(Yp: np.ndarray, Tp: np.ndarray, Y: float, Tau: float, mec2: float,
                sY_old: Optional[float] = None, sT_old: Optional[float] = None) -> Dict:
    """T = mec2 Y / Tau and its errors a_old, a_new, b, c (module docstring) from the joint leave-one-out sums.

    Args:
        Yp, Tp: (n,) leave-one-patch-out sums of y and tau on the common patches.
        Y, Tau: The full sums. mec2: m_e c^2 [keV].
        sY_old, sT_old: The published (independent) errors of Y and Tau for a_old (None: NaN).

    Returns:
        Dict with T, sY, sTau (joint-sample jackknife errors), cov_YTau, rho, err_a_old, err_a_new, err_b, err_c,
        tau_snr (Tau / sTau), n.
    """
    Yp, Tp = np.asarray(Yp, float), np.asarray(Tp, float)
    n = len(Yp)
    C = jk_cov(np.column_stack([Yp, Tp]))
    sY, sT, cYT = float(np.sqrt(C[0, 0])), float(np.sqrt(C[1, 1])), float(C[0, 1])
    T = mec2 * Y / Tau
    with np.errstate(divide='ignore', invalid='ignore'):
        rho = cYT / (sY * sT)
        a_new = abs(T) * np.hypot(sY / Y, sT / Tau)
        var_c = (sY / Y) ** 2 + (sT / Tau) ** 2 - 2. * cYT / (Y * Tau)
        a_old = abs(T) * np.hypot(sY_old / Y, sT_old / Tau) if sY_old is not None and sT_old is not None else np.nan
    err_b = float(np.sqrt(jk_cov(mec2 * Yp / Tp)[0, 0]))
    return {'T': float(T), 'Y': float(Y), 'Tau': float(Tau), 'sY': sY, 'sTau': sT, 'cov_YTau': cYT,
            'rho': float(rho), 'err_a_old': float(a_old), 'err_a_new': float(a_new), 'err_b': err_b,
            'err_c': float(abs(T) * np.sqrt(max(var_c, 0.))), 'var_c_rel_negative': bool(var_c < 0),
            'tau_snr': float(Tau / sT), 'n': n}


def diff_stats(Yv: np.ndarray, Tv: np.ndarray, Yh: np.ndarray, Th: np.ndarray, sums: Tuple[float, float, float, float],
               mec2: float) -> Dict:
    """D = T_h - T_v with errors b (jackknife of T_h,p - T_v,p) and c (linear, 4 x 4 joint covariance).

    Args:
        Yv, Tv, Yh, Th: (n,) leave-one-out sums of the v2 filter (v) and the hole filter (h) on common patches.
        sums: (Y_v, Tau_v, Y_h, Tau_h). mec2: m_e c^2 [keV].
    """
    Y_v, T_v, Y_h, T_h = sums
    Dp = mec2 * (np.asarray(Yh) / np.asarray(Th) - np.asarray(Yv) / np.asarray(Tv))
    C = jk_cov(np.column_stack([Yv, Tv, Yh, Th]))
    g = mec2 * np.array([-1. / T_v, Y_v / T_v ** 2, 1. / T_h, -Y_h / T_h ** 2])
    return {'T_v2': mec2 * Y_v / T_v, 'T_hole': mec2 * Y_h / T_h, 'diff': mec2 * (Y_h / T_h - Y_v / T_v),
            'err_b': float(np.sqrt(jk_cov(Dp)[0, 0])), 'err_c': float(np.sqrt(max(g @ C @ g, 0.))), 'n': len(Dp)}


def fit_rows(y: np.ndarray, tau: np.ndarray, Cy: np.ndarray, Ct: np.ndarray, Cyt: Optional[np.ndarray], n_y: int,
             n_tau: int, mec2: float) -> Dict:
    """tsz_ksz_ratio.fit_ratio and fit_usable, with the temperatures in keV."""
    r = R.fit_ratio(y, Cy, tau, Ct, n_y=n_y, n_tau=n_tau, cov_yt=Cyt)
    ok, why = R.fit_usable(r)
    p = len(y)
    return {'theta': r['theta'], 'T_keV': r['theta'] * mec2, 'T_lo1_keV': r['lo_1'] * mec2,
            'T_hi1_keV': r['hi_1'] * mec2, 'status_1': r['status_1'], 'chi2_min': r['chi2_min'], 'dof': r['dof'],
            'pte': r['pte'], 'usable': ok, 'why_not': why, 'n_y': n_y, 'n_tau': n_tau,
            'hartlap_y': r['hartlap_y'], 'hartlap_tau': r['hartlap_tau'],
            'hartlap_p12': (min(n_y, n_tau) - 2 * p - 2.) / (min(n_y, n_tau) - 1.) if Cyt is not None else np.nan,
            'snr_y': r['snr_y'], 'snr_tau': r['snr_tau'], 'chi2_inf': r['chi2_inf']}


def three_fits(y: np.ndarray, tau: np.ndarray, X: np.ndarray, p: int, own: Tuple[np.ndarray, int, np.ndarray, int],
               mec2: float) -> Dict[str, Dict]:
    """joint / nocross / own fits (module docstring). X: (n, 2 p) joint samples [y (p), tau (p)]; own: (C_y, n_y,
    C_tau, n_tau) published covariances on their own patches."""
    C = jk_cov(X)
    n = len(X)
    Cy, Ct, Cyt = C[:p, :p], C[p:, p:], C[:p, p:]
    return {'joint': fit_rows(y, tau, Cy, Ct, Cyt, n, n, mec2),
            'nocross': fit_rows(y, tau, Cy, Ct, None, n, n, mec2),
            'own': fit_rows(y, tau, own[0], own[2], None, own[1], own[3], mec2)}


##################################################################################
# Inputs

def load_tsz_joint(path: str, filters: Sequence[str], maps: Sequence[str]) -> Dict:
    """The full sample of a joint_jk file: centres, maps, and per filter radii, profile (maps x bins), samples
    (100, maps, bins) and ne, restricted to `maps` in that order."""
    with np.load(path, allow_pickle=False) as f:
        a = {k: f[k] for k in f.files if k == 'meta' or k == 'centres' or k.startswith('radii_') or k.endswith('_full')}
    meta = json.loads(str(a['meta']))
    if list(meta['filters']) != list(filters):
        raise ValueError(f"{path}: filters {meta['filters']}, config {list(filters)}")
    absent = [m for m in maps if m not in meta['maps']]
    if absent:
        raise ValueError(f"{path}: maps {absent} not in {meta['maps']}")
    km = [meta['maps'].index(m) for m in maps]
    out = {'path': os.path.realpath(path), 'centres': a['centres'], 'maps': list(maps), 'filters': {}}
    for i, fn in enumerate(filters):
        out['filters'][fn] = {'radii': np.asarray(a[f'radii_{i}'], float), 'profile': a[f'profile_{i}_full'][km],
                              'samples': a[f'samples_{i}_full'][:, km], 'ne': np.asarray(a[f'ne_{i}_full'], bool)}
    return out


def load_ksz_file(path: str) -> Dict:
    """A tsz_hole_ksz.py ksz_hole.npz (the keys tsz_hole_compare.load_ksz reads, plus jk_centres and meta)."""
    with np.load(path, allow_pickle=False) as f:
        keys = ('R0', 'set_labels', 'profile_uK', 'cov_jk_uK2', 'tau_per_uK', 'jk_samples_uK', 'jk_patches_used',
                'jk_centres', 'valid_bins')
        a = {k: f[k] for k in keys if k in f.files}
        a['meta'] = json.loads(str(f['meta']))
    a['set_labels'] = [str(s) for s in a['set_labels']]
    a['tau_per_uK'] = float(a['tau_per_uK'])
    a['path'] = os.path.realpath(path)
    return a


def ksz_full(k: Dict, r_min: float, n_outer: int) -> Dict:
    """The full sample of a kSZ file on the outer bins, in tau: profile (n_outer,), patch ids and their leave-one-out
    rows (n_used, n_outer) (tsz_hole_compare.ksz_patch_rows), radii."""
    i = HC.ksz_set(k, None, 'catalogue_mean')
    if i is None:
        raise ValueError(f"{k['path']}: no full|catalogue_mean set")
    io = outer_idx(k['R0'], r_min, n_outer)
    ids, rows = HC.ksz_patch_rows(k, i)
    f = k['tau_per_uK']
    return {'profile': k['profile_uK'][i][io] * f, 'profile_all_uK': k['profile_uK'][i], 'ids': ids,
            'rows': rows[:, io] * f, 'radii': np.asarray(k['R0'], float)[io], 'factor': f}


def read_table(path: str) -> List[Dict[str, str]]:
    """A CSV whose first lines may be '#' comments."""
    with open(path) as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith('#')))


##################################################################################
# One sample

def run_sample(cfg: Dict, sample: str, checks: List[Dict], log=print) -> Dict:
    """Every quantity of one sample (module docstring). Appends to checks; returns rows and the joint samples."""
    root = fmt(cfg['paths']['tsz_root'])
    filters, maps = list(cfg['filters']), list(cfg['ymaps'])
    v2 = cfg['v2']
    r_min, n_out, mec2 = float(cfg['r_min']), int(cfg['n_outer']), float(cfg['m_e_c2_keV'])
    tol = cfg['tolerances']

    def check(name: str, item: str, value, ref, tolv, ok: Optional[bool], note: str = '') -> bool:
        checks.append({'sample': sample, 'check': name, 'item': item, 'value': value, 'reference': ref,
                       'tol': tolv, 'status': 'SKIPPED' if ok is None else ('ok' if ok else 'FAIL'), 'note': note})
        return bool(ok) if ok is not None else True

    jpath = fmt(cfg['inputs']['joint_jk'], tsz_root=root, sample=sample)
    tj = load_tsz_joint(jpath, filters, maps)
    # re-verification of the joint file (stack files unchanged, profiles reproduced)
    hc_path = cfg['inputs'].get('hole_compare_config')
    if hc_path:
        hc = HC.load_config(hc_path if os.path.isabs(hc_path) else os.path.join(HERE, hc_path))
        hc['joint_jk']['file'] = jpath
        miss, fails = [], []
        lj = HC.load_joint(hc, sample, miss, fails)
        ok = lj is not None and not fails
        check('joint_jk_load_joint', jpath, 'ok' if ok else '; '.join(fails + miss), 'ok', '', ok)
        if lj is not None:
            for i, fn in enumerate(filters):
                kk = [lj['maps'].index(m) for m in maps]
                nb = len(tj['filters'][fn]['radii'])
                mine = tj['filters'][fn]['profile']
                theirs = lj['sels'][FULL]['profiles'][i].reshape(len(lj['maps']), nb)[kk]
                check('tsz_profile_vs_load_joint', fn, float(np.max(np.abs(mine - theirs))), 0., 0.,
                      bool(np.array_equal(mine, theirs)))
    else:
        check('joint_jk_load_joint', jpath, None, None, None, None, 'no inputs.hole_compare_config')

    kn = {fn: load_ksz_file(fmt(cfg['inputs']['ksz_new'], tsz_root=root, sample=sample, filter=fn)) for fn in filters}
    ko = {fn: load_ksz_file(fmt(cfg['inputs']['ksz_old'], tsz_root=root, sample=sample, filter=fn)) for fn in filters}
    KN = {fn: ksz_full(kn[fn], r_min, n_out) for fn in filters}
    KO = {fn: ksz_full(ko[fn], r_min, n_out) for fn in filters}

    # alignment
    j_sha = file_sha256(jpath)
    for fn in filters:
        c = kn[fn].get('jk_centres')
        ok = c is not None and np.array_equal(c, tj['centres'])
        check('ksz_centres_equal_tsz', fn, 'equal' if ok else 'DIFFERENT or absent', tj['path'], 'bit-identical', ok)
        rec = kn[fn]['meta'].get('jackknife_centres') or {}
        check('ksz_centres_file', fn, rec.get('path'), tj['path'], '', rec.get('path') == tj['path'])
        check('ksz_centres_file_sha256', fn, rec.get('file_sha256'), j_sha, 'equal', rec.get('file_sha256') == j_sha,
              'the joint_jk file the kSZ patches were assigned with is the one read now')
        check('ksz_n_patch', fn, len(kn[fn]['jk_patches_used']), len(tj['centres']), 0,
              len(kn[fn]['jk_patches_used']) == len(tj['centres']))
        prof_n, prof_o = KN[fn]['profile_all_uK'], KO[fn]['profile_all_uK']
        dev = float(np.max(np.abs(prof_n / prof_o - 1.))) if prof_n.shape == prof_o.shape else np.inf
        check('ksz_profile_new_vs_production', fn, dev, 0., tol['ksz_profile_rtol'], dev <= tol['ksz_profile_rtol'])
        io = outer_idx(tj['filters'][fn]['radii'], r_min, n_out)
        okr = np.allclose(tj['filters'][fn]['radii'][io], KN[fn]['radii'], rtol=1e-9, atol=0)
        check('outer_radii_tsz_vs_ksz', fn, np.round(KN[fn]['radii'], 4).tolist(),
              np.round(tj['filters'][fn]['radii'][io], 4).tolist(), 1e-9, okr)

    # the tSZ outer bins and patch sets
    T = {}
    for fn in filters:
        t = tj['filters'][fn]
        io = outer_idx(t['radii'], r_min, n_out)
        S = t['samples'][:, :, io]
        fin = np.all(np.isfinite(S.reshape(len(S), -1)), axis=1)
        T[fn] = {'profile': t['profile'][:, io], 'samples': S, 'ids': np.flatnonzero(t['ne'] & fin)}
    id_sets = [T[fn]['ids'] for fn in filters] + [KN[fn]['ids'] for fn in filters]
    common = common_ids(id_sets)
    align = {'sample': sample, 'n_patch': len(tj['centres']), 'n_common': len(common),
             **{f'n_tsz_{fn}': len(T[fn]['ids']) for fn in filters},
             **{f'n_ksz_new_{fn}': len(KN[fn]['ids']) for fn in filters},
             **{f'n_ksz_old_{fn}': len(KO[fn]['ids']) for fn in filters},
             'patches_dropped': ' '.join(str(int(i)) for i in np.setdiff1d(np.arange(len(tj['centres'])), common))}
    log(f"[teff-joint] {sample}: {len(common)} common patches of {len(tj['centres'])} "
        f"(tSZ {[len(T[fn]['ids']) for fn in filters]}, kSZ {[len(KN[fn]['ids']) for fn in filters]})")
    check('common_patches_all', f"{len(common)} of {len(tj['centres'])}", len(common), len(tj['centres']), 0,
          len(common) == len(tj['centres']), 'a patch left out on one side biases every joint variance low by about '
          f"n_common / n_patch (dropped: {align['patches_dropped'] or 'none'})")
    if len(common) < 3 * n_out:
        raise ValueError(f"{sample}: only {len(common)} common patches")
    for h in cfg.get('inner_holes', []):   # the inner part subtracts per bin: the same outer radii (tSZ and kSZ)
        rt = [tj['filters'][fn]['radii'][outer_idx(tj['filters'][fn]['radii'], r_min, n_out)] for fn in (v2, h)]
        ok = np.allclose(rt[0], rt[1], rtol=1e-9, atol=0) and np.allclose(KN[v2]['radii'], KN[h]['radii'], rtol=1e-9,
                                                                        atol=0)
        check('inner_outer_radii_equal', f'{v2} vs {h}', np.round(rt[1], 4).tolist(), np.round(rt[0], 4).tolist(),
              1e-9, ok, 'tSZ and kSZ outer radii of the hole filter equal the v2 filter\'s')

    # the published (own-patch) sums and errors, and the checks against the compare tables
    sums_rows = read_table(fmt(cfg['inputs']['data_sums'], tsz_root=root)) if cfg['inputs'].get('data_sums') else None
    tau_rows = read_table(fmt(cfg['inputs']['data_tau'], tsz_root=root)) if cfg['inputs'].get('data_tau') else None
    own = {}
    for fn in filters:
        own[fn] = {'tau': KO[fn]['profile'], 'tau_ids': KO[fn]['ids'], 'tau_rows': KO[fn]['rows'],
                   'C_tau': jk_cov(KO[fn]['rows']), 'n_tau': len(KO[fn]['ids'])}
        sT_old = float(np.sqrt(jk_cov(KO[fn]['rows'].sum(axis=1))[0, 0]))
        own[fn]['sT'] = sT_old
        if tau_rows is not None:
            r = [x for x in tau_rows if x['sample'] == sample and x['selection'] == FULL and x['filter'] == fn
                 and x['convention'] == 'catalogue_mean']
            ok = len(r) == 1
            for col, val in (('tau_sum_outer', float(KO[fn]['profile'].sum())), ('err_jk', sT_old)):
                ref = float(r[0][col]) if ok else np.nan
                dev = abs(val / ref - 1.) if ok else np.inf
                check(f'data_tau_{col}', fn, val, ref, tol['csv_rtol'], dev <= tol['csv_rtol'])
        for m_i, mp in enumerate(maps):
            S = T[fn]['samples'][T[fn]['ids'], m_i]
            sY_old = float(np.sqrt(jk_cov(S.sum(axis=1))[0, 0]))
            own[fn][mp] = {'C_y': jk_cov(S), 'n_y': len(T[fn]['ids']), 'sY': sY_old, 'rows': S,
                           'ids': T[fn]['ids']}
            if sums_rows is not None:
                r = [x for x in sums_rows if x['sample'] == sample and x['selection'] == FULL and x['filter'] == fn
                     and x['route'] == f'y:{mp}']
                ok = len(r) == 1
                for col, val in (('sum_outer', float(T[fn]['profile'][m_i].sum())), ('err_jk', sY_old)):
                    ref = float(r[0][col]) if ok else np.nan
                    dev = abs(val / ref - 1.) if ok else np.inf
                    check(f'data_sums_{col}', f'{fn} y:{mp}', val, ref, tol['csv_rtol'], dev <= tol['csv_rtol'])

    # the new/old kSZ jackknife errors of the six-bin tau sum
    err_ratio = {}
    for fn in filters:
        s_new_all = float(np.sqrt(jk_cov(KN[fn]['rows'].sum(axis=1))[0, 0]))
        err_ratio[fn] = {'sTau_new_all_patches': s_new_all, 'sTau_old': own[fn]['sT'],
                         'sTau_new_over_old': safe_ratio(s_new_all, own[fn]['sT'])}

    # joint samples per map: [y_f (n_out) for f] + [tau_f (n_out) for f] on the common patches
    tau_c = {fn: rows_at(KN[fn]['ids'], KN[fn]['rows'], common) for fn in filters}
    sums_out, fits_out, diff_out, X_save = [], [], [], {}
    for m_i, mp in enumerate(maps):
        y_c = {fn: rows_at(T[fn]['ids'], T[fn]['samples'][T[fn]['ids'], m_i], common) for fn in filters}
        X = np.concatenate([y_c[fn] for fn in filters] + [tau_c[fn] for fn in filters], axis=1)
        X_save[mp] = X
        y_full = {fn: T[fn]['profile'][m_i] for fn in filters}
        tau_full = {fn: KN[fn]['profile'] for fn in filters}
        parts = [(fn, y_full[fn], tau_full[fn], y_c[fn], tau_c[fn],
                  (own[fn][mp]['C_y'], own[fn][mp]['n_y'], own[fn]['C_tau'], own[fn]['n_tau']),
                  own[fn][mp]['sY'], own[fn]['sT']) for fn in filters]
        for h in cfg.get('inner_holes', []):
            # the inner part: own-patch errors from each probe's own joint jackknife across the two filters
            ids_y = np.intersect1d(own[v2][mp]['ids'], own[h][mp]['ids'])
            Sy = rows_at(own[v2][mp]['ids'], own[v2][mp]['rows'], ids_y) - rows_at(own[h][mp]['ids'],
                                                                                    own[h][mp]['rows'], ids_y)
            ids_t = np.intersect1d(own[v2]['tau_ids'], own[h]['tau_ids'])
            St = rows_at(own[v2]['tau_ids'], own[v2]['tau_rows'], ids_t) - rows_at(own[h]['tau_ids'],
                                                                                   own[h]['tau_rows'], ids_t)
            parts.append((f'inner_{v2}-minus-{h}', y_full[v2] - y_full[h], tau_full[v2] - tau_full[h],
                          y_c[v2] - y_c[h], tau_c[v2] - tau_c[h], (jk_cov(Sy), len(ids_y), jk_cov(St), len(ids_t)),
                          float(np.sqrt(jk_cov(Sy.sum(axis=1))[0, 0])), float(np.sqrt(jk_cov(St.sum(axis=1))[0, 0]))))
        for name, y, tau, yc, tc, own_c, sY_old, sT_old in parts:
            st = ratio_stats(yc.sum(axis=1), tc.sum(axis=1), float(y.sum()), float(tau.sum()), mec2, sY_old, sT_old)
            row = {'sample': sample, 'ymap': mp, 'part': name, 'n_common': st['n'], 'Y': st['Y'], 'sY_old': sY_old,
                   'sY_joint': st['sY'], 'Tau': st['Tau'], 'sTau_old': sT_old, 'sTau_joint': st['sTau'],
                   'rho_Y_Tau': st['rho'], 'tau_snr_joint': st['tau_snr'],
                   'low_tau_snr': bool(abs(st['tau_snr']) < float(cfg['low_snr'])), 'T_keV': st['T'],
                   'err_a_old': st['err_a_old'], 'err_a_new': st['err_a_new'], 'err_b': st['err_b'],
                   'err_c': st['err_c'], 'var_c_rel_negative': st['var_c_rel_negative'],
                   'err_b_over_a_old': safe_ratio(st['err_b'], st['err_a_old']),
                   'err_c_over_a_old': safe_ratio(st['err_c'], st['err_a_old'])}
            if name in err_ratio:
                row.update(err_ratio[name])
            sums_out.append(row)
            fr = three_fits(y, tau, np.concatenate([yc, tc], axis=1), n_out, own_c, mec2)
            for kind, f in fr.items():
                fits_out.append({'sample': sample, 'ymap': mp, 'part': name, 'cov': kind, **f})
        for h in [fn for fn in filters if fn != v2]:
            d = diff_stats(y_c[v2].sum(axis=1), tau_c[v2].sum(axis=1), y_c[h].sum(axis=1), tau_c[h].sum(axis=1),
                           (float(y_full[v2].sum()), float(tau_full[v2].sum()), float(y_full[h].sum()),
                            float(tau_full[h].sum())), mec2)
            rv = next(r for r in sums_out if r['ymap'] == mp and r['part'] == v2)
            rh = next(r for r in sums_out if r['ymap'] == mp and r['part'] == h)
            diff_out.append({'sample': sample, 'ymap': mp, 'hole': h, 'T_hole_keV': d['T_hole'], 'T_v2_keV': d['T_v2'],
                             'diff_keV': d['diff'], 'err_a_old': float(np.hypot(rv['err_a_old'], rh['err_a_old'])),
                             'err_a_new': float(np.hypot(rv['err_a_new'], rh['err_a_new'])), 'err_b': d['err_b'],
                             'err_c': d['err_c'], 'n_common': d['n']})
    return {'sums': sums_out, 'fits': fits_out, 'diff': diff_out, 'align': align, 'X': X_save, 'common': common,
            'labels': [f'y|{fn}|{r:g}' for fn in filters for r in KN[fn]['radii']]
            + [f'tau|{fn}|{r:g}' for fn in filters for r in KN[fn]['radii']],
            'inputs': {'joint_jk': tj['path'], **{f'ksz_new|{fn}': kn[fn]['path'] for fn in filters},
                       **{f'ksz_old|{fn}': ko[fn]['path'] for fn in filters}}}


def check_mode_a(cfg: Dict, sums: List[Dict], checks: List[Dict]) -> None:
    """Mode a_old against the quoted derived numbers (checks.mode_a: {sample: {filter: [T, err]}}, ymap mode_a_map)."""
    mp = cfg['checks']['mode_a_map']
    for sample, per in (cfg['checks'].get('mode_a') or {}).items():
        for fn, (qv, qe) in per.items():
            r = [x for x in sums if x['sample'] == sample and x['ymap'] == mp and x['part'] == fn]
            for what, q, key in (('T', qv, 'T_keV'), ('err', qe, 'err_a_old')):
                ref, half = quoted(q)
                val = r[0][key] if r else np.nan
                ok = bool(r) and abs(val - ref) <= half * (1 + 1e-9)
                checks.append({'sample': sample, 'check': f'mode_a_{what}', 'item': f'{fn} {mp}', 'value': val,
                               'reference': q, 'tol': half, 'status': 'ok' if ok else 'FAIL',
                               'note': 'derived_numbers.py (independent errors)'})


##################################################################################
# Outputs (every writer refuses an existing file)

def refuse_existing(path: str) -> None:
    if os.path.exists(path):
        raise FileExistsError(f'{path} exists: refusing to overwrite (choose another --tag)')


def write_text_new(path: str, text: str) -> None:
    """Write a NEW file (temporary file, then rename); refuse if the path exists."""
    refuse_existing(path)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = f'{path}.tmp{os.getpid()}'
    refuse_existing(tmp)
    with open(tmp, 'x') as f:
        f.write(text)
    refuse_existing(path)
    os.rename(tmp, path)


def _cell(v, prec: int) -> str:
    if v is None:
        return ''
    if isinstance(v, (bool, np.bool_)):
        return str(bool(v))
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        return f'{float(v):.{prec}g}'
    s = str(v)
    return f'"{s}"' if any(c in s for c in ',"\n') else s


def table_texts(rows: List[Dict], header: Sequence[str]) -> Tuple[str, str]:
    """(csv, md) texts: '# ' header lines then the table (csv, 10 significant figures); md with 4."""
    keys = list(dict.fromkeys(k for r in rows for k in r)) or ['none']
    c = [f'# {h}' for h in header] + [','.join(keys)] + [','.join(_cell(r.get(k), 10) for k in keys) for r in rows]
    md = [f'- {h}' for h in header] + ['', '| ' + ' | '.join(keys) + ' |', '|' + '---|' * len(keys)]
    md += ['| ' + ' | '.join(_cell(r.get(k), 4).replace('|', '/').strip('"') for k in keys) + ' |' for r in rows]
    return '\n'.join(c) + '\n', '\n'.join(md) + '\n'


def _git_commit() -> str:
    return R._git_commit()


def figure(cfg: Dict, sums: List[Dict], stem: str) -> List[str]:
    """T_eff per sample and filter: old independent errors (a_old) against the joint ones (b, c), per y map."""
    maps, filters = list(cfg['ymaps']), list(cfg['filters'])
    samples = list(dict.fromkeys(r['sample'] for r in sums))
    lo, hi = cfg.get('figure_ylim', [-1.0, 3.0])
    fig, axes = plt.subplots(1, len(maps), figsize=(6.5 * len(maps), 4.6), sharey=True)
    axes = np.atleast_1d(axes)
    cols = {fn: c for fn, c in zip(filters, ('C0', 'C1', 'C2'))}
    for ax, mp in zip(axes, maps):
        for i, s in enumerate(samples):
            for j, fn in enumerate(filters):
                r = next((x for x in sums if x['sample'] == s and x['ymap'] == mp and x['part'] == fn), None)
                if r is None:
                    continue
                x0 = i + (j - 1) * 0.25
                T = r['T_keV']
                for dx, err, kw in ((-0.06, r['err_a_old'], dict(color='0.6', lw=3, alpha=0.7)),
                                    (0.0, r['err_b'], dict(color=cols[fn], lw=1.6)),
                                    (0.06, r['err_c'], dict(color=cols[fn], lw=1.0, ls='--'))):
                    ax.plot([x0 + dx] * 2, [T - err, T + err], **kw)
                mk = 'o' if not r['low_tau_snr'] else 'x'
                if lo <= T <= hi:
                    ax.plot(x0, T, mk, color=cols[fn], ms=5)
                else:   # off scale: the value, staggered by filter so that the labels of one sample do not overlap
                    up = T > hi
                    ax.annotate(f'{T:.1f}', (x0, hi if up else lo), xytext=(0, -(3 + 9 * j) if up else 3 + 9 * j),
                                textcoords='offset points', fontsize=6, ha='center', va='top' if up else 'bottom',
                                color=cols[fn])
        ax.axhline(0, color='k', lw=0.5)
        ax.set_xticks(range(len(samples)))
        ax.set_xticklabels(samples)
        ax.set_ylim(lo, hi)
        ax.set_title(f'y map {mp}', fontsize=9)
        ax.set_ylabel(r'$k_B T_{\rm eff} = m_e c^2\,\Sigma y / \Sigma\tau$ [keV]')
    for fn in filters:
        axes[0].plot([], [], 'o', color=cols[fn], ms=5, label=fn)
    axes[0].plot([], [], color='0.6', lw=3, label='a_old: independent (published)')
    axes[0].plot([], [], color='k', lw=1.6, label='b: joint jackknife of the ratio')
    axes[0].plot([], [], color='k', lw=1.0, ls='--', label='c: linear, measured y-tau cov.')
    axes[0].plot([], [], 'x', color='k', label=f"x marker: |tau| S/N < {cfg['low_snr']}")
    axes[0].plot([], [], ' ', label='numbers at the frame: off-scale T [keV]')
    axes[0].legend(fontsize=7, loc='upper left')
    fig.suptitle("Ratio of sums over the six bins R0 >= 2.875' (data minus random); v2 filter (DSigma_lensing) and "
                 "central-hole v2 filters. Provisional.", fontsize=8)
    out = []
    for ext in ('png', 'pdf'):
        p = f'{stem}.{ext}'
        refuse_existing(p)
        tmp = f'{stem}.tmp{os.getpid()}.{ext}'
        fig.savefig(tmp, format=ext, bbox_inches='tight', dpi=130)
        refuse_existing(p)
        os.rename(tmp, p)
        out.append(p)
    plt.close(fig)
    return out


def summary_md(cfg: Dict, res: Dict, checks: List[Dict], paths: Dict[str, str], args: Dict) -> str:
    """The short run summary (figure folder)."""
    n_fail = sum(c['status'] == 'FAIL' for c in checks)
    L = [f"# Joint y-tau jackknife temperature (tsz_hole_teff_joint.py), {datetime.date.today().isoformat()}", '',
         'Provisional. k_B T_eff = m_e c^2 sum(y) / sum(tau), six bins R0 >= 2.875\', full sample, data minus random; '
         'the v2 filter (`DSigma_lensing`) and the central-hole v2 filter (`DSigma_lensing_hole1.96`, `_hole2.59`). '
         'Errors: a_old independent (published, own patches), a_new independent (joint samples), b joint jackknife of '
         'the ratio, c linear with the measured y-tau covariance.', '',
         f"Checks: {len(checks)} rows, {n_fail} FAIL ({paths['checks']}.csv).", '',
         f"Command: `{args['command']}`; git {args['git']}.", '', '## Common patches', '',
         '| sample | n_common | dropped |', '|---|---|---|']
    for a in res['align']:
        L.append(f"| {a['sample']} | {a['n_common']} / {a['n_patch']} | {a['patches_dropped'] or '-'} |")
    for mp in cfg['ymaps']:
        L += ['', f'## T_eff [keV], y map {mp}', '',
              '| sample | part | T | a_old | a_new | b | c | rho | tau S/N | fit joint T [lo, hi] (usable) | '
              'fit nocross T | chi2/dof, PTE (joint) |', '|---|---|---|---|---|---|---|---|---|---|---|---|']
        for r in [x for x in res['sums'] if x['ymap'] == mp]:
            fj = next(f for f in res['fits'] if f['sample'] == r['sample'] and f['ymap'] == mp
                      and f['part'] == r['part'] and f['cov'] == 'joint')
            fn = next(f for f in res['fits'] if f['sample'] == r['sample'] and f['ymap'] == mp
                      and f['part'] == r['part'] and f['cov'] == 'nocross')
            L.append(f"| {r['sample']} | {r['part']} | {r['T_keV']:.3g} | {r['err_a_old']:.2g} | {r['err_a_new']:.2g} "
                     f"| {r['err_b']:.2g} | {r['err_c']:.2g} | {r['rho_Y_Tau']:.2f} | {r['tau_snr_joint']:.1f} | "
                     f"{fj['T_keV']:.3g} [{fj['T_lo1_keV']:.3g}, {fj['T_hi1_keV']:.3g}] ({fj['usable']}) | "
                     f"{fn['T_keV']:.3g} [{fn['T_lo1_keV']:.3g}, {fn['T_hi1_keV']:.3g}] | "
                     f"{fj['chi2_min']:.1f}/{fj['dof']}, {fj['pte']:.2f} |")
        L += ['', f'## T(hole) - T(v2 filter) [keV], y map {mp}', '', '| sample | hole | diff | a_old | b | c |',
              '|---|---|---|---|---|---|']
        for d in [x for x in res['diff'] if x['ymap'] == mp]:
            L.append(f"| {d['sample']} | {d['hole']} | {d['diff_keV']:.3g} | {d['err_a_old']:.2g} | {d['err_b']:.2g} | "
                     f"{d['err_c']:.2g} |")
    L += ['', '## Files', ''] + [f'- {k}: {v}' for k, v in paths.items()]
    L += ['', 'Hartlap: the fits divide the joint covariance by (n - 8) / (n - 1) (p = 6, the dimension of the '
          'residual covariance inverted by the profiled chi2); hartlap_p12 in teff_fits is the 12-dim factor, recorded '
          'only. b can be dominated by patches where the leave-one-out tau sum nears zero when |tau| S/N is low.']
    return '\n'.join(L) + '\n'


def output_paths(cfg: Dict, tag: str) -> Dict[str, str]:
    root = fmt(cfg['paths']['tsz_root'])
    od = fmt(cfg['output']['out_dir'], tsz_root=root)
    sfx = f'_{tag}' if tag else ''
    fd, pre = cfg['output']['figure_dir'], cfg['output']['figure_prefix']
    p = {k: os.path.join(od, k + sfx) for k in ('teff_sums', 'teff_fits', 'teff_diff', 'checks', 'alignment')}
    p.update(samples=os.path.join(od, f'joint_samples{sfx}.npz'), run=os.path.join(od, f'run{sfx}.json'),
             figure=os.path.join(fd, f'{pre}teff{sfx}'), summary=os.path.join(fd, f'{pre}summary{sfx}.md'))
    return p


def all_files(paths: Dict[str, str]) -> List[str]:
    out = []
    for k, p in paths.items():
        if k in ('teff_sums', 'teff_fits', 'teff_diff', 'checks', 'alignment'):
            out += [p + '.csv', p + '.md']
        elif k == 'figure':
            out += [p + '.png', p + '.pdf']
        else:
            out.append(p)
    return out


##################################################################################
# Run

def run(cfg: Dict, samples: Optional[Sequence[str]] = None, tag: str = '', command: str = '', log=print) -> int:
    """Every sample; writes the outputs (new files only); returns the exit status (1 if any check failed)."""
    paths = output_paths(cfg, tag)
    for p in all_files(paths):        # refuse before computing or writing anything
        refuse_existing(p)
    samples = list(samples or cfg['samples'])
    checks: List[Dict] = []
    res = {'sums': [], 'fits': [], 'diff': [], 'align': [], 'inputs': {}}
    arrays = {}
    for s in samples:
        r = run_sample(cfg, s, checks, log)
        for k in ('sums', 'fits', 'diff'):
            res[k] += r[k]
        res['align'].append(r['align'])
        res['inputs'][s] = r['inputs']
        arrays[f'patch_ids_{s}'] = r['common']
        arrays[f'labels_{s}'] = np.array(r['labels'])
        for mp, X in r['X'].items():
            arrays[f'X_{s}_{mp}'] = X
    if cfg.get('checks', {}).get('mode_a'):
        check_mode_a(cfg, res['sums'], checks)
    n_fail = sum(c['status'] == 'FAIL' for c in checks)
    git = _git_commit()
    hdr = [f"tsz_hole_teff_joint.py, {datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')}, "
           f"git {git}; config {cfg.get('_config_path')}; provisional",
           "k_B T_eff = m_e c^2 sum(y) / sum(tau) over the six bins R0 >= 2.875'; full sample; data minus random (y); "
           "tau = tau_per_uK x kSZ (catalogue mean velocity removed)",
           "a_old: independent, published own-patch jackknives; a_new: independent, joint-sample variances; b: "
           "jackknife of the ratio over the common patches; c: linear with the measured y-tau covariance"]
    os.makedirs(os.path.dirname(paths['samples']), exist_ok=True)
    texts = {'teff_sums': (res['sums'], hdr + ['sY_old / sTau_old: the published errors; sTau_new_all_patches: the '
                                               'tszpatches kSZ jackknife over all its patches']),
             'teff_fits': (res['fits'], hdr + ['cov joint: 12 x 12 joint covariance / h(n, p = 6); nocross: cross '
                                               'block zero; own: published covariances on their own patches, no '
                                               'cross; T_lo1/T_hi1: Delta chi2 = 1; usable = fit_usable']),
             'teff_diff': (res['diff'], hdr + ['diff = T(hole) - T(v2 filter); b jackknife of the per-patch '
                                               'difference; c linear (4 x 4); a_old / a_new the two errors in '
                                               'quadrature (correlations ignored)']),
             'checks': (checks, hdr + [f'{n_fail} FAIL']),
             'alignment': (res['align'], hdr + ['patch counts: tSZ non-empty and finite, kSZ used and finite; common '
                                                '= all filters, both probes'])}
    written = []
    for k, (rows, h) in texts.items():
        c, m = table_texts(rows, h)
        write_text_new(paths[k] + '.csv', c)
        write_text_new(paths[k] + '.md', m)
        written += [paths[k] + '.csv', paths[k] + '.md']
    refuse_existing(paths['samples'])
    tmp = paths['samples'][:-4] + f'.tmp{os.getpid()}.npz'
    np.savez(tmp, meta=np.array(json.dumps({'git': git, 'inputs': res['inputs'], 'maps': cfg['ymaps'],
                                            'filters': cfg['filters'], 'what': 'X_{sample}_{map}: leave-one-patch-'
                                            'out [y_f (6 bins) for f] + [tau_f (6 bins) for f] on patch_ids_{sample}; '
                                            'labels_{sample} name the columns'})), **arrays)
    refuse_existing(paths['samples'])
    os.rename(tmp, paths['samples'])
    written.append(paths['samples'])
    os.makedirs(cfg['output']['figure_dir'], exist_ok=True)
    written += figure(cfg, res['sums'], paths['figure'])
    args = {'command': command, 'git': git}
    write_text_new(paths['summary'], summary_md(cfg, res, checks, paths, args))
    written.append(paths['summary'])
    write_text_new(paths['run'], json.dumps({'config': cfg, 'samples': samples, 'tag': tag, 'command': command,
                                             'git': git, 'inputs': res['inputs'], 'n_fail': n_fail,
                                             'written': written}, indent=1, default=str))
    for p in written + [paths['run']]:
        log(f"[teff-joint] wrote {p}")
    if n_fail:
        for c in checks:
            if c['status'] == 'FAIL':
                log(f"[teff-joint] CHECK FAILED: {c}")
        return 1
    log(f"[teff-joint] all {len(checks)} checks ok")
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('-p', '--path2config', required=True)
    ap.add_argument('--samples', nargs='+', default=None)
    ap.add_argument('--tag', default='', help='suffix of every output stem (outputs are never overwritten)')
    a = ap.parse_args(argv)
    with open(a.path2config) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(a.path2config)
    return run(cfg, a.samples, a.tag, command=' '.join([os.path.basename(sys.argv[0])] + list(argv or sys.argv[1:])))


if __name__ == '__main__':
    raise SystemExit(main())
