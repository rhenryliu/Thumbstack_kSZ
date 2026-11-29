"""
tsz_ymap_diff_wide.py
The CIB-deprojected y map (`nilc-cib_b1.6_T24.0`) minus the fiducial y map (`nilc-fid`) at R = 5-15' under the CAP
(`diskring`) and the central-hole CAP (`diskring_hole1.96`, `diskring_hole2.59`), with paired errors, at three sets of
positions: (a) galaxies minus `random-s1`, (b) `random-s1` alone, (c) galaxies alone. One-off check kept as a record
(docs/tsz_wide_hole_results.md, sections 5.5 and 7.5); login node, reads existing stack outputs only.

Recorded run (2026-11-29, login node, rhliu_tSZ, from desi/spec_Y3/ of the `tsz` worktree):
    python checks/tsz_ymap_diff_wide.py \\
        --out-dir /pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/wide_hole/ymap_diff \\
        --fig-dir /global/u2/r/rhliu/projects/repos/ThumbStack_kSZ/desi/figures/2026-11/11-29
Outputs: the tables in --out-dir (checks.csv, diff_profiles.csv, chi2.csv, scale.csv, first_3sigma.csv,
redshift.csv, boot_check.csv); the figures and summary.md in --fig-dir, every name prefixed tsz_ymap_diff_wide_.

What is computed, for samples LRG_z1..z4 and BGS, the three filters, and the selections full and mstar-bin{0,1,2}of3
(stellar-mass thirds; their galaxy-minus-random term is the third minus the FULL sample's random stack, the `rc`
outputs), per aperture and for the sum of the six apertures, d = y(cib) - y(fid):
  (a) galaxies minus random: profiles and leave-one-patch-out samples of the joint jackknife file
      $TSZ/wide_hole/compare/joint_jk/{sample}.npz, read with tsz_hole_compare.load_joint (which re-verifies that the
      stack files are unchanged and reproduced); the samples are leave-one-patch-out values of the data-minus-random
      profile on 200 k-means patches shared by data and random, so the error is the jackknife of the difference,
      (P - 1)/P sum (d_i - mean)^2 (tsz_stack.jackknife_covariance), no Hartlap factor on errors.
  (b) random-s1 alone: profile and cov_jk of DESIY3_{sample}_random-s1_none.npz; Var(c - f) = C_cc + C_ff - 2 C_cf
      from that file's cross-map blocks (same jackknife convention), with the map-to-map correlation coefficient.
      The random term is the same for every selection (one random set, the full sample's).
  (c) galaxies alone: the same from DESIY3_{sample}_data[_{sel}]_none.npz.
  chi2 against zero over the six apertures for (a), (b) and (c): d^T C^-1 d times the Hartlap factor
  (P - p - 2)/(P - 1) with P = 200 patches, p = 6 (tsz_stack.significance), C the 6x6 jackknife covariance of the
  difference vector (for (a) from the joint samples, for (b), (c) D cov_jk D^T from the file); its condition number is
  reported.
  (a) against R in arcmin and in physical (D_A theta) and comoving ((1 + z) D_A theta) Mpc at each selection's mean
  redshift, and the first R at which (a) exceeds 3 sigma (the apertures are nested, hence correlated).

Mean redshift: the mean of column 2 (Z) of the catalogue named in the data stack's meta, over the objects the stack
kept on `nilc-fid` (the rule of tsz_stack.map_masks with the stack config's cuts, |filtmask[:, -1]| < 1, finite rows,
and the selection file's keep for a third), checked against the stack file's `counts`.
Cosmology: flat LambdaCDM, H0 = 70, Om0 = 0.29 (tsz_cluster_model.make_cosmology, no radiation), the background of
ThumbStack's UnivMariana (h = 0.7, Omega_b + Omega_cdm = 0.29), which the filtering ran under; the ratio of D_A
for Om0 = 0.3 (tsz_cluster_model's default) is written next to it so the scales can be rescaled.

Checks (printed and in checks.csv), of two kinds. 'computation' (a FAIL exits with code 1 and writes nothing): (a)
from the joint samples against the paired error from the data-minus-random (or rc) stack file's covariance; data -
random = data-minus-random in value; the Hartlap factor against the stored hartlap_jk; the bootstrap samples of the
random file against its cov_boot; the counts behind the mean redshift. 'documented' (a FAIL is kept as FAIL with a
computed note, listed first in the summary, and does not block): the numbers and prose ranges of the results document
(sections 5.1, 5.5, 7.5) at their quoted rounding. Reported, not pass/fail: the section 5.5 sums recomputed as the
mean of the bootstrap samples; the bootstrap paired error of (b) against the jackknife one (boot_check.csv).

Units: the CAP output is an aperture flux of y in sr (docs/tsz_wide_hole_results.md, "Conventions"); csv values in sr,
the printed tables in 1e-13 sr per aperture and 1e-12 sr for sums.

    python checks/tsz_ymap_diff_wide.py --out-dir DIR --fig-dir DIR
"""
import argparse
import csv
import datetime
import io
import json
import os
import subprocess
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = os.path.dirname(HERE)
if SPEC not in sys.path:
    sys.path.insert(0, SPEC)

import tsz_hole_compare as HC  # noqa: E402
import tsz_stack as TS  # noqa: E402
from tsz_joint_io import jackknife_covariance, scaled_dev  # noqa: E402
from tsz_cluster_model import make_cosmology  # noqa: E402

TSZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI'
COMPARE_CONFIG = os.path.join(SPEC, 'configs', 'tsz', 'wide_hole_compare.yaml')
SAMPLES = ('LRG_z1', 'LRG_z2', 'LRG_z3', 'LRG_z4', 'BGS')
LABEL = {'LRG_z1': 'LRG 1', 'LRG_z2': 'LRG 2', 'LRG_z3': 'LRG 3', 'LRG_z4': 'LRG 4', 'BGS': 'BGS'}
FILTERS = ('diskring', 'diskring_hole1.96', 'diskring_hole2.59')
FLABEL = {'diskring': 'CAP', 'diskring_hole1.96': 'hole 1.96\'', 'diskring_hole2.59': 'hole 2.59\''}
SELECTIONS = ('full', 'mstar-bin0of3', 'mstar-bin1of3', 'mstar-bin2of3')
FID, CIB = 'nilc-fid', 'nilc-cib_b1.6_T24.0'
QUANT = {'a': 'galaxy_minus_random', 'b': 'random', 'c': 'galaxy'}
COSMO = {'H0': 70., 'Om0': 0.29}
COSMO_ALT = {'H0': 70., 'Om0': 0.3}
PREFIX = 'tsz_ymap_diff_wide_'
TABLES = ('checks', 'diff_profiles', 'chi2', 'scale', 'first_3sigma', 'redshift', 'boot_check')
FIGURES = ('vs_R', 'vs_mpc', 'mstar', 'filters')
RTOL_ID = 1e-10      # identities between files built from the same sums

# Documented numbers (docs/tsz_wide_hole_results.md). Section 7.5: (a), CAP, sum [1e-12 sr] and R = 5, 7, 15' [1e-13 sr].
DOC_75_SUM = {'LRG_z1': ('0.98', '0.23'), 'LRG_z2': ('0.90', '0.21'), 'LRG_z3': ('1.08', '0.22'),
              'LRG_z4': ('1.60', '0.32'), 'BGS': ('0.40', '0.14')}
DOC_75_AP = {'LRG_z1': [('0.09', '0.09'), ('0.93', '0.17'), ('2.51', '0.87')],
             'LRG_z2': [('-0.13', '0.08'), ('0.93', '0.15'), ('2.70', '0.76')],
             'LRG_z3': [('0.01', '0.09'), ('1.02', '0.16'), ('3.14', '0.83')],
             'LRG_z4': [('0.10', '0.14'), ('1.42', '0.23'), ('4.62', '1.24')],
             'BGS': [('-0.13', '0.05'), ('0.59', '0.10'), ('1.01', '0.55')]}
# Section 5.5: random-s1 CAP sums [1e-12 sr], (fid, cib).
DOC_55 = {'LRG_z1': (('-0.59', '0.63'), ('-0.52', '0.67')), 'LRG_z2': (('1.09', '0.58'), ('1.22', '0.63')),
          'LRG_z3': (('0.76', '0.61'), ('0.73', '0.64')), 'LRG_z4': (('1.43', '0.80'), ('1.16', '0.85')),
          'BGS': (('0.74', '0.46'), ('0.68', '0.54'))}
# Section 5.1: data minus random sums [1e-12 sr], per filter (fid, cib).
DOC_51 = {
    'LRG_z1': {'diskring': (('3.64', '0.68'), ('4.62', '0.72')), 'diskring_hole1.96': (('3.06', '0.64'), ('3.91', '0.68')),
               'diskring_hole2.59': (('2.71', '0.61'), ('3.55', '0.64'))},
    'LRG_z2': {'diskring': (('1.38', '0.54'), ('2.29', '0.56')), 'diskring_hole1.96': (('0.99', '0.51'), ('1.78', '0.53')),
               'diskring_hole2.59': (('0.79', '0.49'), ('1.55', '0.51'))},
    'LRG_z3': {'diskring': (('1.69', '0.63'), ('2.78', '0.66')), 'diskring_hole1.96': (('1.31', '0.58'), ('2.25', '0.61')),
               'diskring_hole2.59': (('1.12', '0.56'), ('2.05', '0.58'))},
    'LRG_z4': {'diskring': (('0.55', '0.93'), ('2.15', '0.98')), 'diskring_hole1.96': (('0.13', '0.88'), ('1.56', '0.93')),
               'diskring_hole2.59': (('-0.08', '0.84'), ('1.29', '0.89'))},
    'BGS': {'diskring': (('2.02', '0.34'), ('2.43', '0.37')), 'diskring_hole1.96': (('1.85', '0.32'), ('2.18', '0.34')),
            'diskring_hole2.59': (('1.65', '0.31'), ('1.99', '0.32'))}}


##################################################################################
# inputs

INPUTS: Dict[str, Dict] = {}


def record(path: str) -> str:
    """Record an input's realpath, size and modification time (for the csv headers); returns the realpath."""
    rp = os.path.realpath(path)
    st = os.stat(rp)
    INPUTS[rp] = {'size': int(st.st_size),
                  'mtime': datetime.datetime.fromtimestamp(st.st_mtime).strftime('%Y-%m-%d %H:%M:%S')}
    return rp


def stack_path(tsz: str, sample: str, filt: str, pos: str) -> str:
    return os.path.join(tsz, 'stacks', f'wide_hole_{sample}_{filt}_r5-15-n6', f'DESIY3_{sample}_{pos}_none.npz')


def load_npz(path: str) -> Dict:
    """Every array of a stack output (meta parsed), the input recorded."""
    record(path)
    with np.load(path, allow_pickle=False) as f:
        a = {k: f[k] for k in f.files}
    a['meta'] = json.loads(str(a['meta']))
    return a


def tag_index(a: Dict, tag: str) -> int:
    return [str(t) for t in a['map_tags']].index(tag)


##################################################################################
# paired statistics

def operators(n: int, k_fid: int, k_cib: int, n_maps: int) -> np.ndarray:
    """(n + 1, n_maps n) rows: cib - fid per aperture, then the sum over the apertures (map-major vectors)."""
    M = np.zeros((n + 1, n_maps * n))
    for j in range(n):
        M[j, k_cib * n + j] = 1.
        M[j, k_fid * n + j] = -1.
    M[n] = M[:n].sum(axis=0)
    return M


def single(n: int, k: int, n_maps: int) -> np.ndarray:
    """(n + 1, n_maps n) rows: one map per aperture, then its sum."""
    M = np.zeros((n + 1, n_maps * n))
    for j in range(n):
        M[j, k * n + j] = 1.
    M[n] = M[:n].sum(axis=0)
    return M


def paired(x: np.ndarray, C: np.ndarray, k_fid: int, k_cib: int, n: int, n_maps: int) -> Dict[str, np.ndarray]:
    """Difference cib - fid, the two maps and their correlation, per aperture and for the sum (n + 1 entries),
    from a map-major vector x and its covariance C; cov6 is the (n, n) covariance of the per-aperture difference."""
    D, F, B = operators(n, k_fid, k_cib, n_maps), single(n, k_fid, n_maps), single(n, k_cib, n_maps)
    Cd, Cf, Cc = D @ C @ D.T, F @ C @ F.T, B @ C @ B.T
    cfc = np.diag(F @ C @ B.T)
    ef, ec = np.sqrt(np.diag(Cf)), np.sqrt(np.diag(Cc))
    return {'d': D @ x, 'err': np.sqrt(np.diag(Cd)), 'f': F @ x, 'ef': ef, 'c': B @ x, 'ec': ec,
            'rho': cfc / (ef * ec), 'cov6': Cd[:n, :n]}


def chi2_row(d6: np.ndarray, cov6: np.ndarray, n_patch: int) -> Dict:
    """tsz_stack.significance (Hartlap factor for n_patch samples) plus the condition number of cov6."""
    s = TS.significance(d6, cov6, n_patch)
    w = np.linalg.eigvalsh(0.5 * (cov6 + cov6.T))
    return {'chi2': s['chi2'], 'dof': s['dof'], 'pte': s['pte'], 'hartlap': s['hartlap'],
            'cond': float(w[-1] / w[0]) if w[0] > 0 else np.inf, 'message': s['message']}


##################################################################################
# mean redshift

def mean_redshift(sample: str, data: Dict, thirds: Dict[str, Dict], k_fid: int) -> List[Dict]:
    """Mean Z over the objects each stack kept on nilc-fid (module docstring), checked against the files' counts."""
    m = data['meta']
    cat_path = m['catalogue']
    fpath = [p for p in m['inputs'] if f'/{FID}/' in p]
    if len(fpath) != 1:
        raise ValueError(f"{sample}: no unique {FID} filtering among {m['inputs']}")
    filt = TS.load_filtering(fpath[0])
    record(fpath[0])
    TS.check_catalogue_identity(cat_path, filt['meta'], f'{sample} catalogue')
    cat = TS.read_catalogue(cat_path, {'z': 2, 'mvir': 20})
    record(cat_path)
    N = len(cat['z'])
    if N != filt['filtmap'].shape[0]:
        raise ValueError(f"{sample}: {N} catalogue rows, {filt['filtmap'].shape[0]} filtered")
    sel_cfg = m['config']['selection']
    cuts = dict(mvir=cat['mvir'], mvir_range=sel_cfg.get('mvir_range'), z=cat['z'], z_range=sel_cfg.get('z_range'))
    out = []
    for sel in SELECTIONS:
        if sel == 'full':
            keep, src, a = None, '', data
        else:
            if sel not in thirds:
                continue
            a = thirds[sel]
            src = a['meta']['selection_file']
            keep, _ = TS.load_selection(src, N, filt['meta'])
            record(src)
        mask = TS.map_masks(filt['filtmask'][None, :, -1], filt['filtmap'][None], 'none', 'per_map',
                            drop_nonfinite=bool(sel_cfg.get('drop_nonfinite', True)), keep=keep, **cuts)[0]
        n_keep, n_file = int(mask.sum()), int(a['counts'][k_fid])
        out.append({'sample': sample, 'selection': sel, 'z_mean': float(np.mean(cat['z'][mask])),
                    'z_median': float(np.median(cat['z'][mask])), 'n_kept': n_keep, 'n_stack_file': n_file,
                    'count_match': n_keep == n_file, 'catalogue': os.path.realpath(cat_path),
                    'filtering': os.path.realpath(fpath[0]), 'selection_file': src})
    return out


def distances(z: float) -> Dict[str, float]:
    """D_A [Mpc] in the adopted cosmology and the ratio D_A(Om0 = 0.3) / D_A(adopted)."""
    from astropy import units as u
    da = make_cosmology(**COSMO).angular_diameter_distance(z).to(u.Mpc).value
    da_alt = make_cosmology(**COSMO_ALT).angular_diameter_distance(z).to(u.Mpc).value
    return {'D_A_mpc': float(da), 'D_A_ratio_Om0.3': float(da_alt / da)}


##################################################################################
# checks

def quoted_ok(value: float, doc: str) -> bool:
    """value rounds to the documented string (HC.quoted: half a unit of the last quoted digit)."""
    v, tol = HC.quoted(doc)
    return bool(abs(value - v) <= tol * (1. + 1e-9))


def doc_check(rows: List[Dict], label: str, val: float, err: float, doc: Tuple[str, str], scale: float) -> None:
    v, e = val / scale, err / scale
    ok = quoted_ok(v, doc[0]) and quoted_ok(e, doc[1])
    rows.append({'check': label, 'value': f'{v:+.4f} +- {e:.4f}', 'documented': f'{doc[0]} +- {doc[1]}',
                 'unit': f'{scale:.0e} sr', 'kind': 'documented', 'result': 'pass' if ok else 'FAIL', 'note': ''})


def range_check(rows: List[Dict], label: str, vals: Sequence[float], doc_lo: str, doc_hi: str, unit: str,
                note: str = '') -> None:
    lo, hi = float(np.min(vals)), float(np.max(vals))
    ok = quoted_ok(lo, doc_lo) and quoted_ok(hi, doc_hi)
    rows.append({'check': label, 'value': f'{lo:+.4f} to {hi:+.4f}', 'documented': f'{doc_lo} to {doc_hi}',
                 'unit': unit, 'kind': 'documented', 'result': 'pass' if ok else 'FAIL', 'note': '' if ok else note})


def tol_check(rows: List[Dict], label: str, dev: float, tol: float) -> None:
    rows.append({'check': label, 'value': f'{dev:.3g}', 'documented': f'<= {tol:g}', 'unit': 'relative',
                 'kind': 'computation', 'result': 'pass' if dev <= tol else 'FAIL', 'note': ''})


##################################################################################
# output

def git_state() -> str:
    try:
        h = subprocess.run(['git', '-C', SPEC, 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout
        s = subprocess.run(['git', '-C', SPEC, 'status', '--porcelain', '--', os.path.abspath(__file__)],
                           capture_output=True, text=True).stdout
        return f"HEAD {h.strip()}; this file {'uncommitted (' + s.strip()[:2] + ')' if s.strip() else 'committed'}"
    except OSError:
        return 'git unavailable'


def header(what: str, argv: Sequence[str]) -> List[str]:
    lines = [f'# {what}', f'# code: {os.path.abspath(__file__)} ({git_state()})',
             f'# command: python {" ".join(argv)}',
             f'# written: {datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")} (local time)',
             '# d = y(nilc-cib_b1.6_T24.0) - y(nilc-fid), the CIB-deprojected minus the fiducial y map; values in sr '
             '(aperture flux of y); errors jackknife on 200 k-means patches, (P - 1)/P, no Hartlap factor on errors',
             f'# cosmology for Mpc: flat LambdaCDM H0 = {COSMO["H0"]}, Om0 = {COSMO["Om0"]} (UnivMariana background, '
             'tsz_cluster_model.make_cosmology)', '# inputs (realpath, size in bytes, mtime local):']
    lines += [f'#   {p}  {r["size"]}  {r["mtime"]}' for p, r in sorted(INPUTS.items())]
    return lines


def write_csv(path: str, rows: List[Dict], what: str, argv: Sequence[str]) -> None:
    if not rows:
        return
    cols = list(rows[0].keys())
    with open(path, 'x', newline='') as f:   # 'x': never overwrite
        f.write('\n'.join(header(what, argv)) + '\n')
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f'{v:.10g}' if isinstance(v, float) else v) for k, v in r.items()})


def save_fig(fig, path: str) -> None:
    with open(path, 'xb') as f:   # never overwrite
        fig.savefig(f, format='png', dpi=130, bbox_inches='tight')


def out_paths(out_dir: str, fig_dir: str) -> Dict[str, str]:
    p = {t: os.path.join(out_dir, f'{t}.csv') for t in TABLES}
    p.update({f'fig_{t}': os.path.join(fig_dir, f'{PREFIX}{t}.png') for t in FIGURES})
    p['summary'] = os.path.join(fig_dir, f'{PREFIX}summary.md')
    return p


##################################################################################
# main computation

def compute(tsz: str) -> Dict:
    cfg = HC.load_config(COMPARE_CONFIG)
    cfg['paths']['tsz_root'] = tsz
    checks, prof_rows, chi_rows, boot_rows, z_rows = [], [], [], [], []
    res = {}   # (sample, filter, selection, q) -> paired dict
    for sample in SAMPLES:
        missing, fails = [], []
        J = HC.load_joint(cfg, sample, missing, fails)
        if J is None:
            raise RuntimeError(f"{sample}: joint jackknife not usable: {missing} {fails}")
        record(J['path'])
        maps = list(J['maps'])
        jf, jc, nm = maps.index(FID), maps.index(CIB), len(maps)
        if list(J['filters']) != list(FILTERS):
            raise RuntimeError(f"{sample}: joint filters {J['filters']}")
        for i, filt in enumerate(FILTERS):
            radii = np.asarray(J['radii'][i], float)
            n = len(radii)
            rnd = load_npz(stack_path(tsz, sample, filt, 'random-s1'))
            dat = load_npz(stack_path(tsz, sample, filt, 'data'))
            dmr = load_npz(stack_path(tsz, sample, filt, 'data-minus-random-s1'))
            kf, kc, km = tag_index(rnd, FID), tag_index(rnd, CIB), len(rnd['map_tags'])
            for a in (dat, dmr):
                if [str(t) for t in a['map_tags']] != [str(t) for t in rnd['map_tags']] or \
                        not np.array_equal(a['RApArcmin'], radii):
                    raise RuntimeError(f"{sample}/{filt}: map tags or radii differ between the stack files")
            # the mean redshift below is taken on the CAP's objects and used for every filter
            if i == 0:
                counts_cap = np.array(dat['counts'])
            elif not np.array_equal(dat['counts'], counts_cap):
                raise RuntimeError(f"{sample}/{filt}: counts differ from the CAP's; the mean redshift is not shared")
            P_rnd = int(rnd['meta']['n_patch'])
            # Hartlap factor against the stored one
            h = TS.hartlap(P_rnd, n)
            tol_check(checks, f'{sample}/{filt}: Hartlap(P={P_rnd}, p={n}) vs stored hartlap_jk',
                      abs(h - float(rnd['hartlap_jk'])) / float(rnd['hartlap_jk']), RTOL_ID)
            # (b) random alone
            b = paired(rnd['profile'].ravel(), rnd['cov_jk'], kf, kc, n, km)
            # bootstrap: samples against cov_boot, then the paired error from the samples
            bs = rnd['boot_samples'].reshape(len(rnd['boot_samples']), -1)
            cb = np.cov(bs, rowvar=False)
            sl = np.r_[kf * n:(kf + 1) * n, kc * n:(kc + 1) * n]
            dev_cb = scaled_dev(cb[np.ix_(sl, sl)], rnd['cov_boot'][np.ix_(sl, sl)])
            tol_check(checks, f'{sample}/{filt}: random-s1 boot_samples covariance vs cov_boot (fid, cib blocks; '
                      'max |diff| / sqrt(C_ii C_jj))', dev_cb, 1e-6)
            Dop = operators(n, kf, kc, km)
            eb_boot = np.std(bs @ Dop.T, axis=0, ddof=1)
            bpair = paired(rnd['profile'].ravel(), rnd['cov_boot'], kf, kc, n, km)
            for j in range(n + 1):
                boot_rows.append({'sample': sample, 'filter': filt, 'aperture': f'{radii[j]:g}' if j < n else 'sum',
                                  'diff_sr': float(b['d'][j]), 'err_jk_sr': float(b['err'][j]),
                                  'err_boot_samples_sr': float(eb_boot[j]), 'err_boot_cov_sr': float(bpair['err'][j]),
                                  'ratio_jk_over_boot': float(b['err'][j] / eb_boot[j]),
                                  'rho_jk': float(b['rho'][j]), 'rho_boot': float(bpair['rho'][j])})
            tol_check(checks, f'{sample}/{filt}: random-s1 paired bootstrap error, samples vs cov_boot',
                      float(np.max(np.abs(eb_boot / bpair['err'] - 1.))), 1e-6)
            # value identity data - random = data-minus-random
            dv = max(float(np.max(np.abs(dat['profile'][k] - rnd['profile'][k] - dmr['profile'][k])))
                     / float(np.max(np.abs(dmr['profile'][k]))) for k in (kf, kc))
            tol_check(checks, f'{sample}/{filt}/full: data - random-s1 = data-minus-random-s1 (value)', dv, 1e-12)
            for sel in SELECTIONS:
                if sel not in J['sels']:
                    continue
                js = J['sels'][sel]
                off = int(np.sum(js['sizes'][:i]))
                blk = js['X'][:, off:off + js['sizes'][i]]
                xa = np.asarray(js['profiles'][i], float)
                if blk.shape[1] != nm * n:
                    raise RuntimeError(f"{sample}/{filt}/{sel}: joint block {blk.shape} vs {nm} maps x {n}")
                Ca = jackknife_covariance(blk)
                a = paired(xa, Ca, jf, jc, n, nm)
                P_a = int(js['n_patch'])
                # (a) from the joint samples against the stack file's covariance
                if sel == 'full':
                    ref = paired(dmr['profile'].ravel(), dmr['cov_jk'], kf, kc, n, km)
                    dsel = dat
                else:
                    rc = load_npz(stack_path(tsz, sample, filt, f'data-rc-random-s1_{sel}-minus-all'))
                    m = rc['profile_b'].size
                    ref = paired(rc['profile_b'].ravel(), rc['cov_jk_joint'][m:, m:], kf, kc, n, km)
                    dsel = load_npz(stack_path(tsz, sample, filt, f'data_{sel}'))
                    if dsel['meta'].get('sel_name') not in (sel, None):
                        raise RuntimeError(f"{dsel['meta'].get('sel_name')} != {sel}")
                    dv = max(float(np.max(np.abs(dsel['profile'][k] - rnd['profile'][k] - rc['profile_b'][k])))
                             / float(np.max(np.abs(rc['profile_b'][k]))) for k in (kf, kc))
                    tol_check(checks, f'{sample}/{filt}/{sel}: data third - random-s1 = rc profile_b (value)', dv, 1e-12)
                tol_check(checks, f'{sample}/{filt}/{sel}: (a) joint samples vs stack-file cov_jk, paired error',
                          float(np.max(np.abs(a['err'] / ref['err'] - 1.))), RTOL_ID)
                tol_check(checks, f'{sample}/{filt}/{sel}: (a) joint profile vs stack-file profile, difference',
                          float(np.max(np.abs(a['d'] - ref['d'])) / np.max(np.abs(ref['d']))), RTOL_ID)
                c = paired(dsel['profile'].ravel(), dsel['cov_jk'], kf, kc, n, km)
                P_c = int(dsel['meta']['n_patch'])
                for q, st, P, src in (('a', a, P_a, J['path']), ('b', b, P_rnd, stack_path(tsz, sample, filt, 'random-s1')),
                                      ('c', c, P_c, stack_path(tsz, sample, filt, f'data_{sel}' if sel != 'full' else 'data'))):
                    res[(sample, filt, sel, q)] = dict(st, radii=radii)
                    for j in range(n + 1):
                        prof_rows.append({
                            'sample': sample, 'filter': filt, 'selection': sel, 'quantity': f'({q}) {QUANT[q]}',
                            'aperture': f'{radii[j]:g}' if j < n else 'sum', 'value_sr': float(st['d'][j]),
                            'err_sr': float(st['err'][j]), 'snr': float(st['d'][j] / st['err'][j]),
                            'fid_sr': float(st['f'][j]), 'fid_err_sr': float(st['ef'][j]),
                            'cib_sr': float(st['c'][j]), 'cib_err_sr': float(st['ec'][j]),
                            'rho_fid_cib': float(st['rho'][j]), 'n_patch': P,
                            'error_source': ('jackknife of the difference, joint samples' if q == 'a' else
                                             'C_cc + C_ff - 2 C_cf of cov_jk'),
                            'file': os.path.basename(src)})
                    cr = chi2_row(st['d'][:n], st['cov6'], P)
                    chi_rows.append({'sample': sample, 'filter': filt, 'selection': sel,
                                     'quantity': f'({q}) {QUANT[q]}', 'chi2': cr['chi2'], 'dof': cr['dof'],
                                     'pte': cr['pte'], 'hartlap': cr['hartlap'], 'cond_cov6': cr['cond'],
                                     'n_patch': P, 'covariance': ('6x6 jackknife covariance of the per-aperture '
                                                                  'difference' + (' (joint samples)' if q == 'a' else
                                                                                  ' (D cov_jk D^T)')),
                                     'message': cr['message']})
            # documented numbers: 5.1 (data minus random sums per map), 5.5 (random sums), 7.5 (difference)
            ref = paired(dmr['profile'].ravel(), dmr['cov_jk'], kf, kc, n, km)
            for name, val, err, doc in (('fid', ref['f'][n], ref['ef'][n], DOC_51[sample][filt][0]),
                                        ('cib', ref['c'][n], ref['ec'][n], DOC_51[sample][filt][1])):
                doc_check(checks, f'5.1 {sample} {FLABEL[filt]} data-minus-random sum, {name}', val, err, doc, 1e-12)
            if filt == 'diskring':
                doc_check(checks, f'5.5 {sample} CAP random-s1 sum, fid', b['f'][n], b['ef'][n], DOC_55[sample][0], 1e-12)
                doc_check(checks, f'5.5 {sample} CAP random-s1 sum, cib', b['c'][n], b['ec'][n], DOC_55[sample][1], 1e-12)
                for name, k, doc in (('fid', kf, DOC_55[sample][0]), ('cib', kc, DOC_55[sample][1])):
                    bm = float(np.mean(rnd['boot_samples'][:, k, :].sum(axis=1))) / 1e-12
                    checks.append({'check': f'5.5 {sample} CAP random-s1 sum, {name}: mean of the bootstrap samples',
                                   'value': f'{bm:+.4f}', 'documented': doc[0], 'unit': '1e-12 sr',
                                   'kind': 'reported', 'result': 'matches at rounding' if quoted_ok(bm, doc[0])
                                   else 'differs', 'note': 'diagnostic of the section 5.5 table, not a check'})
                a = res[(sample, filt, 'full', 'a')]
                doc_check(checks, f'7.5 {sample} CAP (a) sum', a['d'][n], a['err'][n], DOC_75_SUM[sample], 1e-12)
                for j, r in enumerate((5., 7., 15.)):
                    k = int(np.flatnonzero(np.isclose(radii, r))[0])
                    doc_check(checks, f"7.5 {sample} CAP (a) R = {r:g}'", a['d'][k], a['err'][k],
                              DOC_75_AP[sample][j], 1e-13)
        # mean redshift on the CAP files (the objects are the same for the three filters)
        dat0 = load_npz(stack_path(tsz, sample, 'diskring', 'data'))
        thirds = {s: load_npz(stack_path(tsz, sample, 'diskring', f'data_{s}')) for s in SELECTIONS[1:]
                  if os.path.isfile(stack_path(tsz, sample, 'diskring', f'data_{s}'))}
        zr = mean_redshift(sample, dat0, thirds, tag_index(dat0, FID))
        for r in zr:
            r.update(distances(r['z_mean']))
            checks.append({'check': f"{sample}/{r['selection']}: objects kept for the mean redshift = stack counts",
                           'value': str(r['n_kept']), 'documented': str(r['n_stack_file']), 'unit': 'objects',
                           'kind': 'computation', 'result': 'pass' if r['count_match'] else 'FAIL', 'note': ''})
        z_rows += zr
    # range statements of section 7.5 and 5.5
    lrg = SAMPLES[:4]
    rounded = [HC.quoted(DOC_75_AP[s][1][0])[0] / HC.quoted(DOC_75_AP[s][1][1])[0] for s in lrg]
    r_cap = np.asarray(res[(lrg[0], 'diskring', 'full', 'a')]['radii'], float)
    i5, i7 = (int(np.flatnonzero(np.isclose(r_cap, r))[0]) for r in (5., 7.))
    range_check(checks, "7.5 (a) CAP S/N at R = 7', LRG 1-4 (5.5-6.4 sigma)",
                [res[(s, 'diskring', 'full', 'a')]['d'][i7] / res[(s, 'diskring', 'full', 'a')]['err'][i7] for s in lrg],
                '5.5', '6.4', 'sigma', note=f"the document's rounded 7' entries (value / error) give {min(rounded):.3f} "
                f"to {max(rounded):.3f}")
    rows5 = [abs(res[(s, 'diskring', 'full', 'a')]['d'][i5] / res[(s, 'diskring', 'full', 'a')]['err'][i5]) for s in lrg]
    checks.append({'check': "7.5 (a) CAP max |S/N| at R = 5', LRG 1-4 (within 1.6 sigma)", 'value': f'{max(rows5):.4f}',
                   'documented': '<= 1.6', 'unit': 'sigma', 'kind': 'documented',
                   'result': 'pass' if max(rows5) < 1.65 else 'FAIL', 'note': ''})
    hr = [res[(s, f, 'full', 'a')]['d'][-1] / res[(s, 'diskring', 'full', 'a')]['d'][-1]
          for s in SAMPLES[:3] for f in FILTERS[1:]]
    range_check(checks, '7.5 (a) sum, hole / CAP, LRG 1-3 (0.85-0.87)', hr, '0.85', '0.87', 'ratio')
    hs = [res[(s, f, 'full', 'a')]['d'][-1] / res[(s, f, 'full', 'a')]['err'][-1] for s in SAMPLES[:3] for f in FILTERS[1:]]
    range_check(checks, '7.5 (a) sum S/N under the holes, LRG 1-3 (3.9-4.8 sigma)', hs, '3.9', '4.8', 'sigma')
    fmc = [-res[(s, 'diskring', 'full', 'b')]['d'][-1] / 1e-12 for s in SAMPLES]
    cmf = [HC.quoted(DOC_55[s][1][0])[0] - HC.quoted(DOC_55[s][0][0])[0] for s in SAMPLES]
    range_check(checks, '5.5 random-s1 CAP sum fid - cib (= -(b)), all samples (-0.27 to +0.13)', fmc, '-0.27', '0.13',
                '1e-12 sr', note=f"cib - fid of the document's rounded 5.5 entries gives {min(cmf):+.2f} to "
                f"{max(cmf):+.2f}; unrounded cib - fid = (b) gives {-max(fmc):+.4f} to {-min(fmc):+.4f}")
    # a documented 5.5 entry that fails: say what the bootstrap-sample mean gives
    for c in checks:
        if c['result'] == 'FAIL' and c['check'].startswith('5.5 ') and 'random-s1 sum,' in c['check']:
            bm = [d for d in checks if d['check'] == c['check'] + ': mean of the bootstrap samples']
            if bm:
                c['note'] = (f"the stack file's profile (= the csv 'mean' column) gives {c['value'].split()[0]}; the "
                             f"mean of its bootstrap samples gives {bm[0]['value']} ({bm[0]['result']})")
    return {'checks': checks, 'prof': prof_rows, 'chi2': chi_rows, 'boot': boot_rows, 'z': z_rows, 'res': res}


def scale_tables(out: Dict) -> Tuple[List[Dict], List[Dict]]:
    """(a) against R in arcmin, physical and comoving Mpc; the first R above 3 sigma."""
    zmap = {(r['sample'], r['selection']): r for r in out['z']}
    rows, first = [], []
    arcmin = np.pi / 180. / 60.
    for (sample, filt, sel, q), st in out['res'].items():
        if q != 'a':
            continue
        zr = zmap[(sample, sel)]
        radii = st['radii']
        snr = st['d'][:len(radii)] / st['err'][:len(radii)]
        for j, r in enumerate(radii):
            rp = zr['D_A_mpc'] * r * arcmin
            rows.append({'sample': sample, 'filter': filt, 'selection': sel, 'z_mean': zr['z_mean'],
                         'D_A_mpc': zr['D_A_mpc'], 'D_A_ratio_Om0.3': zr['D_A_ratio_Om0.3'], 'R_arcmin': float(r),
                         'R_phys_mpc': rp, 'R_com_mpc': rp * (1. + zr['z_mean']), 'value_sr': float(st['d'][j]),
                         'err_sr': float(st['err'][j]), 'snr': float(snr[j])})
        above = np.flatnonzero(snr > 3.)
        k = int(above[0]) if above.size else None
        first.append({'sample': sample, 'filter': filt, 'selection': sel,
                      'first_R_above_3sigma_arcmin': float(radii[k]) if k is not None else np.nan,
                      'R_phys_mpc': zr['D_A_mpc'] * radii[k] * arcmin if k is not None else np.nan,
                      'R_com_mpc': zr['D_A_mpc'] * radii[k] * arcmin * (1. + zr['z_mean']) if k is not None else np.nan,
                      'snr_at_first': float(snr[k]) if k is not None else np.nan,
                      'snr_previous_R': float(snr[k - 1]) if k else np.nan,
                      'snr_by_R': ' '.join(f'{x:+.2f}' for x in snr), 'z_mean': zr['z_mean'],
                      'note': 'apertures nested (correlated)'})
    return rows, first


##################################################################################
# figures and summary

def figures(out: Dict, scale: List[Dict], paths: Dict[str, str]) -> None:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    res = out['res']
    U = 1e-13
    style = {'a': ('C0', 'o', '(a) galaxies minus random-s1'), 'b': ('C3', 's', '(b) random-s1 alone'),
             'c': ('C2', '^', '(c) galaxies alone')}
    # 1. vs R, CAP full
    fig, ax = plt.subplots(1, 5, figsize=(19, 3.8), sharey=True)
    for i, s in enumerate(SAMPLES):
        for k, q in enumerate('abc'):
            st = res[(s, 'diskring', 'full', q)]
            r = st['radii'] + (k - 1) * 0.25
            ax[i].errorbar(r, st['d'][:-1] / U, st['err'][:-1] / U, color=style[q][0], marker=style[q][1], ls='-',
                           capsize=2, label=style[q][2])
        ax[i].axhline(0, color='k', lw=0.7)
        ax[i].set_title(f'{LABEL[s]}, the CAP (diskring)')
        ax[i].set_xlabel('R [arcmin]')
    ax[0].set_ylabel(r'$y_{\rm cib} - y_{\rm fid}$ CAP [$10^{-13}$ sr]')
    ax[0].legend(fontsize=8)
    fig.suptitle('CIB-deprojected y map (nilc-cib_b1.6_T24.0) minus fiducial y map (nilc-fid); paired jackknife errors, '
                 'apertures nested (correlated)', fontsize=10)
    save_fig(fig, paths['fig_vs_R'])
    plt.close(fig)
    # 2. vs Mpc, (a) and (b), CAP full
    zmap = {(r['sample'], r['selection']): r for r in out['z']}
    arcmin = np.pi / 180. / 60.
    fig, ax = plt.subplots(2, 2, figsize=(11, 8), sharey='row')
    fig.subplots_adjust(hspace=0.35)
    for row, q in enumerate('ab'):
        for col, kind in enumerate(('phys', 'com')):
            for s in SAMPLES:
                st = res[(s, 'diskring', 'full', q)]
                zr = zmap[(s, 'full')]
                x = zr['D_A_mpc'] * st['radii'] * arcmin * (1. if kind == 'phys' else 1. + zr['z_mean'])
                ax[row, col].errorbar(x, st['d'][:-1] / U, st['err'][:-1] / U, marker='o', capsize=2,
                                      label=f"{LABEL[s]} (z = {zr['z_mean']:.3f})")
            ax[row, col].axhline(0, color='k', lw=0.7)
            ax[row, col].set_xlabel(f"R [{'physical' if kind == 'phys' else 'comoving'} Mpc]")
            ax[row, col].set_title(f"{style[q][2]}, the CAP (diskring)", fontsize=10)
        ax[row, 0].set_ylabel(r'$y_{\rm cib} - y_{\rm fid}$ [$10^{-13}$ sr]')
    ax[0, 0].legend(fontsize=8)
    fig.suptitle(f'R = 5-15\' at each sample\'s mean redshift; flat LCDM H0 = {COSMO["H0"]:g}, Om0 = {COSMO["Om0"]}',
                 fontsize=10)
    save_fig(fig, paths['fig_vs_mpc'])
    plt.close(fig)
    # 3. stellar-mass thirds, (a), CAP
    fig, ax = plt.subplots(1, 5, figsize=(19, 3.8), sharey=True)
    for i, s in enumerate(SAMPLES):
        for k, sel in enumerate(SELECTIONS):
            if (s, 'diskring', sel, 'a') not in res:
                continue
            st = res[(s, 'diskring', sel, 'a')]
            ax[i].errorbar(st['radii'] + (k - 1.5) * 0.2, st['d'][:-1] / U, st['err'][:-1] / U, marker='o',
                           capsize=2, color='k' if sel == 'full' else f'C{k}', label=sel)
        ax[i].axhline(0, color='k', lw=0.7)
        ax[i].set_title(f'{LABEL[s]}, the CAP (diskring)')
        ax[i].set_xlabel('R [arcmin]')
    ax[0].set_ylabel(r'(a) $y_{\rm cib} - y_{\rm fid}$ [$10^{-13}$ sr]')
    ax[0].legend(fontsize=8)
    fig.suptitle('(a) galaxies minus random-s1 by stellar-mass third (each third minus the full sample\'s random stack)',
                 fontsize=10)
    save_fig(fig, paths['fig_mstar'])
    plt.close(fig)
    # 4. filters, (a), full
    fig, ax = plt.subplots(1, 5, figsize=(19, 3.8), sharey=True)
    for i, s in enumerate(SAMPLES):
        for k, f in enumerate(FILTERS):
            st = res[(s, f, 'full', 'a')]
            ax[i].errorbar(st['radii'] + (k - 1) * 0.25, st['d'][:-1] / U, st['err'][:-1] / U, marker='o', capsize=2,
                           label={'diskring': 'the CAP (diskring)', 'diskring_hole1.96': 'central-hole CAP, 1.96\'',
                                  'diskring_hole2.59': 'central-hole CAP, 2.59\''}[f])
        ax[i].axhline(0, color='k', lw=0.7)
        ax[i].set_title(LABEL[s])
        ax[i].set_xlabel('R [arcmin]')
    ax[0].set_ylabel(r'(a) $y_{\rm cib} - y_{\rm fid}$ [$10^{-13}$ sr]')
    ax[0].legend(fontsize=8)
    fig.suptitle('(a) galaxies minus random-s1, the CAP (diskring) and the central-hole CAP (diskring_hole)', fontsize=10)
    save_fig(fig, paths['fig_filters'])
    plt.close(fig)


def fmt_ve(v: float, e: float, scale: float) -> str:
    return f'{v / scale:+.2f} ± {e / scale:.2f} ({v / e:+.1f}σ)'


def summary(out: Dict, scale: List[Dict], first: List[Dict], paths: Dict[str, str], argv: Sequence[str]) -> str:
    res = out['res']
    L = ['# CIB-deprojected minus fiducial y map at 5–15′ (the CAP and the central-hole CAP), with paired errors', '',
         f'Written by `{os.path.abspath(__file__)}` ({git_state()}) on '
         f'{datetime.datetime.now().strftime("%Y-%m-%d %H:%M")}; command `python {" ".join(argv)}`.',
         f'Tables (every number below is in one of them): `{os.path.dirname(paths["checks"])}/` '
         '(`checks.csv`, `diff_profiles.csv`, `chi2.csv`, `scale.csv`, `first_3sigma.csv`, `redshift.csv`, '
         '`boot_check.csv`).', '',
         '## What was computed', '',
         'd = y on the CIB-deprojected y map (`nilc-cib_b1.6_T24.0`) minus y on the fiducial y map (`nilc-fid`), per '
         'aperture R = 5, 7, 9, 11, 13, 15′ and for the six-aperture sum, for the CAP (`diskring`) and the central-hole '
         'CAP (`diskring_hole1.96`, `diskring_hole2.59`):',
         '- (a) galaxies minus `random-s1`: error = jackknife of the difference from the joint leave-one-patch-out '
         'samples (`$TSZ/wide_hole/compare/joint_jk/{sample}.npz`, 200 patches);',
         '- (b) `random-s1` positions alone: error from that file\'s `cov_jk`, Var(c − f) = C_cc + C_ff − 2 C_cf; ρ = '
         'correlation of the two maps;', '- (c) galaxy positions alone: the same from the data file\'s `cov_jk`.',
         'χ² against zero over the six apertures with the 6×6 jackknife covariance of the difference and the Hartlap '
         'factor (200 − 6 − 2)/(200 − 1). Errors carry no Hartlap factor. Apertures are nested, so neighbouring '
         'apertures are correlated. Units: aperture flux of y in sr; below 1e-13 sr per aperture, 1e-12 sr for sums.', '',
         '## Checks', '']
    fails = [c for c in out['checks'] if c['result'] == 'FAIL']
    for kind in ('computation', 'documented'):
        cs = [c for c in out['checks'] if c['kind'] == kind]
        L.append(f"- {kind}: {sum(c['result'] == 'pass' for c in cs)} pass, {sum(c['result'] == 'FAIL' for c in cs)} "
                 'fail' + (' (identities against the stack files, Hartlap factor, bootstrap samples, counts)'
                           if kind == 'computation' else ' (numbers and prose ranges of docs/tsz_wide_hole_results.md '
                           'at their quoted rounding)'))
    if fails:
        L += ['', 'Failed checks (first):', '', '| Check | Kind | Value | Documented | Unit | Note |',
              '|---|---|---|---|---|---|']
        L += [f"| {c['check']} | {c['kind']} | {c['value']} | {c['documented']} | {c['unit']} | {c['note']} |"
              for c in fails]
    L += ['', 'Documented numbers and diagnostics (the computation checks are all in `checks.csv`):', '',
          '| Check | Kind | Value | Documented | Unit | Result |', '|---|---|---|---|---|---|']
    for c in out['checks']:
        if c['kind'] != 'computation':
            L.append(f"| {c['check']} | {c['kind']} | {c['value']} | {c['documented']} | {c['unit']} | {c['result']} |")
    L += ['', 'Source: `checks.csv`.', '',
          '## Sums of the six apertures, the CAP (`diskring`), full sample [1e-12 sr]', '',
          '| Sample | (a) galaxies − random | (b) random-s1 | ρ(fid, cib), (b) | (c) galaxies | ρ(fid, cib), (c) |',
          '|---|---|---|---|---|---|']
    for s in SAMPLES:
        a, b, c = (res[(s, 'diskring', 'full', q)] for q in 'abc')
        L.append(f"| {LABEL[s]} | {fmt_ve(a['d'][-1], a['err'][-1], 1e-12)} | {fmt_ve(b['d'][-1], b['err'][-1], 1e-12)} "
                 f"| {b['rho'][-1]:.4f} | {fmt_ve(c['d'][-1], c['err'][-1], 1e-12)} | {c['rho'][-1]:.4f} |")
    L += ['', 'Source: `diff_profiles.csv` (`filter = diskring`, `selection = full`, `aperture = sum`).', '',
          '## Per aperture, the CAP (`diskring`), full sample [1e-13 sr]', '']
    for q in 'abc':
        L += [f'### ({q}) {QUANT[q].replace("_", " ")}', '', '| Sample | ' + ' | '.join(
            f"R = {r:g}′" for r in res[(SAMPLES[0], 'diskring', 'full', q)]['radii']) + ' |',
              '|---' * 7 + '|']
        for s in SAMPLES:
            st = res[(s, 'diskring', 'full', q)]
            L.append(f'| {LABEL[s]} | ' + ' | '.join(fmt_ve(st['d'][j], st['err'][j], 1e-13)
                                                   for j in range(len(st['radii']))) + ' |')
        L.append('')
    L += ['Source: `diff_profiles.csv`.', '', '## χ² against zero over the six apertures (Hartlap factor applied)', '',
          '| Sample | Filter | (a) χ² / 6, PTE | (b) χ² / 6, PTE | (c) χ² / 6, PTE | cond(C) of (b) |',
          '|---|---|---|---|---|---|']
    chi = {(r['sample'], r['filter'], r['selection'], r['quantity'][1]): r for r in out['chi2']}
    for s in SAMPLES:
        for f in FILTERS:
            cells = [f"{chi[(s, f, 'full', q)]['chi2']:.2f}, {chi[(s, f, 'full', q)]['pte']:.3g}" for q in 'abc']
            L.append(f"| {LABEL[s]} | {FLABEL[f]} | " + ' | '.join(cells) +
                     f" | {chi[(s, f, 'full', 'b')]['cond_cov6']:.3g} |")
    L += ['', 'Source: `chi2.csv` (`selection = full`).', '',
          '## (a) against physical scale; first aperture above 3σ (full sample)', '',
          '| Sample | z̄ | Filter | first R > 3σ [arcmin] | [physical Mpc] | [comoving Mpc] | S/N by R = 5…15′ |',
          '|---|---|---|---|---|---|---|']
    for r in first:
        if r['selection'] != 'full':
            continue
        L.append(f"| {LABEL[r['sample']]} | {r['z_mean']:.4f} | {FLABEL[r['filter']]} | "
                 f"{r['first_R_above_3sigma_arcmin']:g} | {r['R_phys_mpc']:.3f} | {r['R_com_mpc']:.3f} | "
                 f"{r['snr_by_R']} |")
    L += ['', 'Source: `first_3sigma.csv`; R in Mpc per aperture in `scale.csv` (D_A for Om0 = 0.3 over the adopted '
          'D_A in its `D_A_ratio_Om0.3` column).', '',
          '| Sample | R = 5′ | 7′ | 9′ | 11′ | 13′ | 15′ |', '|---|---|---|---|---|---|---|']
    for s in SAMPLES:
        rr = [r for r in scale if r['sample'] == s and r['filter'] == 'diskring' and r['selection'] == 'full']
        L.append(f'| {LABEL[s]} physical Mpc | ' + ' | '.join(f"{r['R_phys_mpc']:.3f}" for r in rr) + ' |')
        L.append(f'| {LABEL[s]} comoving Mpc | ' + ' | '.join(f"{r['R_com_mpc']:.3f}" for r in rr) + ' |')
    L += ['', 'Source: `scale.csv`.', '', '## Stellar-mass thirds, the CAP (`diskring`), sums [1e-12 sr]', '',
          '| Sample | Selection | z̄ | (a) | (c) | (a) χ² / 6, PTE |', '|---|---|---|---|---|---|']
    zmap = {(r['sample'], r['selection']): r for r in out['z']}
    for s in SAMPLES:
        for sel in SELECTIONS:
            if (s, 'diskring', sel, 'a') not in res:
                continue
            a, c = res[(s, 'diskring', sel, 'a')], res[(s, 'diskring', sel, 'c')]
            ch = chi[(s, 'diskring', sel, 'a')]
            L.append(f"| {LABEL[s]} | {sel} | {zmap[(s, sel)]['z_mean']:.4f} | {fmt_ve(a['d'][-1], a['err'][-1], 1e-12)} "
                     f"| {fmt_ve(c['d'][-1], c['err'][-1], 1e-12)} | {ch['chi2']:.2f}, {ch['pte']:.3g} |")
    L += ['', 'Source: `diff_profiles.csv`, `chi2.csv`, `redshift.csv`. The third\'s (a) subtracts the full sample\'s '
          'random stack.', '', '## Bootstrap against jackknife paired error of (b), the CAP (`diskring`) [1e-13 sr]', '',
          '| Sample | Aperture | jackknife | bootstrap (10,000 samples) | ratio | ρ jackknife | ρ bootstrap |',
          '|---|---|---|---|---|---|---|']
    for r in out['boot']:
        if r['filter'] != 'diskring':
            continue
        sc = 1e-12 if r['aperture'] == 'sum' else 1e-13
        L.append(f"| {LABEL[r['sample']]} | {r['aperture']} | {r['err_jk_sr'] / sc:.3f} | "
                 f"{r['err_boot_samples_sr'] / sc:.3f} | {r['ratio_jk_over_boot']:.3f} | {r['rho_jk']:.4f} | "
                 f"{r['rho_boot']:.4f} |")
    L += ['', 'Source: `boot_check.csv` (sums in 1e-12 sr). Mean redshifts: `redshift.csv` (catalogue Z over the '
          'objects each stack kept on `nilc-fid`; counts equal the stack files\').', '',
          'Figures: ' + ', '.join(f'`{os.path.basename(paths["fig_" + t])}`' for t in FIGURES) + '.', '']
    return '\n'.join(L)


def print_checks(checks: List[Dict]) -> None:
    w = max(len(c['check']) for c in checks)
    print(f"{'check':<{w}}  {'value':<28} {'documented/tol':<20} {'unit':<10} {'kind':<12} result")
    for c in checks:
        print(f"{c['check']:<{w}}  {c['value']:<28} {c['documented']:<20} {c['unit']:<10} {c['kind']:<12} {c['result']}")


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('--out-dir', required=True, help='folder of the csv tables (created; files never overwritten)')
    ap.add_argument('--fig-dir', required=True, help='folder of the figures and summary.md (created; never overwritten)')
    ap.add_argument('--tsz-root', default=TSZ)
    args = ap.parse_args(argv)
    cmd = [os.path.relpath(os.path.abspath(__file__), os.getcwd())] + list(argv if argv is not None else sys.argv[1:])
    paths = out_paths(args.out_dir, args.fig_dir)
    exist = [p for p in paths.values() if os.path.exists(p)]
    if exist:
        print('refusing to overwrite existing outputs:\n  ' + '\n  '.join(exist))
        return 2
    out = compute(args.tsz_root)
    print_checks(out['checks'])
    for kind in ('computation', 'documented'):
        cs = [c for c in out['checks'] if c['kind'] == kind]
        print(f"{kind}: {sum(c['result'] == 'pass' for c in cs)} pass, {sum(c['result'] == 'FAIL' for c in cs)} FAIL")
    for c in out['checks']:
        if c['result'] == 'FAIL':
            print(f"FAIL ({c['kind']}): {c['check']}: {c['value']} vs {c['documented']}; {c['note']}")
    if any(c['result'] == 'FAIL' for c in out['checks'] if c['kind'] == 'computation'):
        print('computation checks failed: nothing written')
        return 1
    scale, first = scale_tables(out)
    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(args.fig_dir, exist_ok=True)
    exist = [p for p in paths.values() if os.path.exists(p)]
    if exist:
        print('refusing to overwrite existing outputs:\n  ' + '\n  '.join(exist))
        return 2
    write_csv(paths['checks'], out['checks'], 'checks of tsz_ymap_diff_wide.py (pass/fail and reported)', cmd)
    write_csv(paths['diff_profiles'], out['prof'], 'cib - fid per aperture and sum: (a) galaxies minus random-s1, '
              '(b) random-s1, (c) galaxies; rho_fid_cib = correlation of the two maps', cmd)
    write_csv(paths['chi2'], out['chi2'], 'chi2 of cib - fid against zero over the six apertures, Hartlap factor applied',
              cmd)
    write_csv(paths['scale'], scale, '(a) against R in arcmin, physical and comoving Mpc at each selection\'s mean z', cmd)
    write_csv(paths['first_3sigma'], first, 'first aperture where (a) exceeds 3 sigma (nested apertures)', cmd)
    write_csv(paths['redshift'], out['z'], 'mean redshift over the objects each stack kept on nilc-fid', cmd)
    write_csv(paths['boot_check'], out['boot'], 'paired error of (b): jackknife (cov_jk) against bootstrap '
              '(boot_samples of the random-s1 file, and its cov_boot)', cmd)
    figures(out, scale, paths)
    with open(paths['summary'], 'x') as f:
        f.write(summary(out, scale, first, paths, cmd))
    print('\nwritten:\n  ' + '\n  '.join(paths.values()))
    return 0


if __name__ == '__main__':
    sys.exit(main())
