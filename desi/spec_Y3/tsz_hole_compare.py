"""
tsz_hole_compare.py
Data against simulations with the central-hole v2 filter (`DSigma_lensing_hole`, hole at lensing bin edge 2 = 1.96',
primary, and edge 3 = 2.59', strict) next to the v2 filter (`DSigma_lensing`), with the centre excluded on BOTH sides:
data over simulation in y and in tau, per filter, and the change between filters. Lensing stays lensing v2.1 (the
simulated samples are calibrated on it). Every sum is over the six bins R0 >= 2.875' (data.r_min), valid for all three
filters; the bins of a hole filter whose inner edge is inside the hole do not exist and are never used.

    python tsz_hole_compare.py -p configs/tsz/hole_compare.yaml --joint-jk [--samples LRG_z1] [--maps nilc-fid]
    python tsz_hole_compare.py -p configs/tsz/hole_compare.yaml [--samples ...] [--sim-summary DIR] [--no-figures]
    (from desi/spec_Y3/, rhliu_tSZ; the --joint-jk step reads the per-object filtering: see "Cost" below)

DATA (inputs read only; the stack files of tsz_stack.py, located with tsz_stack.resolve on each filter's stack config):
  1. Per sample, selection (full, radio-clean_nvss_r1.0, stellar-mass thirds) and filter, a data vector x = the
     data-minus-random profiles of the analysis maps (the two y maps, then the night tapered 90/150/220 GHz trio),
     map-major over the filter's valid bins, and its jackknife covariance block (cov_jk). Full sample and radio-clean:
     the difference files (data minus random-s1+s2 of the same selection). Thirds: the 'rc' files (data third minus
     the FULL sample's random stack, profile_b and the b block of cov_jk_joint), as tsz_ksz_ratio.load_tsz; NOT the
     *_data_mstar-bin{k}of3-minus-all files, which hold the nested data difference third minus full.
  2. Routes: every quantity is a linear map of x, a matrix M (outer bins x len(x)), so that its per-bin values are
     M x, its sum over the outer bins 1^T M x and every error a covariance block M C M^T: 'y:<map>' (the two y maps),
     'T:f090/f150/f220' (micro-K) and the three-band fits 'L1free' (beta free at T_d = 20 K, each filter on its own
     valid bins, 9 / 7 / 6, so beta differs between filters), 'L1free_outer6' (beta free at 20 K on the six bins
     R0 >= r_min for every filter, its own Hartlap factor) and 'L1six' ((beta, T_d) fixed to the sample's six-band
     best fit, planck_dust/fit_summary.csv variant six: the clean comparison between filters). The fits are
     tsz_sed.level1_fit as tsz_planck_dust.act_refit (passband coefficients, rj, eq13, 220 GHz, codata, Hartlap with
     the jackknife patches on the 3n-dimensional inverse, beta grid 0.5-3.5 / 0.01) on the filter's valid bins; M is
     tsz_sed.level1_operator at the fitted beta (y conditional on beta), checked to reproduce level1_fit's y. Two
     errors of the fitted y sum are given: err (linear propagation of the jackknife covariance, as every other route
     and as act_refit's sum_ratio_err) and err_fisher = err / sqrt(hartlap) (level1_fit's cov_y; not independent).
  3. tau (kSZ, tsz_hole_ksz.py outputs): per filter, selection and mean-velocity convention (catalogue_mean,
     subset_mean; the full sample has the catalogue mean), tau = tau_per_uK x kSZ over the outer bins; errors from
     the jackknife block (primary) and the bootstrap block.
  4. Retained fractions (central-hole v2 filter over the v2 filter) and their differences per route, with the JOINT jackknife covariance of the three
     filters (the stack files of different filters share no covariance; the same objects on the same map make them
     highly correlated): tSZ from --joint-jk (below); tau from the kSZ files' own jackknife samples, which share one
     set of patches across filters (aligned on patch id; checked against joint_filters_full.npz). Fraction errors by
     linear propagation (delta method) and by a direct jackknife of the ratio, with the error that ignores the
     correlation beside it for reference; low_snr_flag where the v2-filter sum has |S/N| < 3. Also the inner part,
     the v2 filter's sum minus the central-hole v2 filter's (inside the hole radius), data and simulations, and data
     over simulation of it in the headline. The joint file records its stack files' realpath, size and mtime; they
     and its profiles are re-verified when it is read (a mismatch: joint errors NaN, run fails).

JOINT JACKKNIFE (--joint-jk; per sample, writes joint_jk.file, $TSZ/hole/compare/joint_jk/{sample}.npz): from the per-object filtering of the
three filters at the data, random-s1 and random-s2 positions, with tsz_stack's own functions and exactly its object
selection (load_maps / load_union checks, catalogues and selection files, map_masks with outlier 'none', per_map,
non-finite rows dropped, the Mvir and z ranges of the stack config), k-means patches fitted per filter on the data
objects kept by any of the config's maps and selections (kmeans_patches with the config's seed, n_iter, n_sample; the
random positions assigned to the data's centres), delete-one-patch means, data minus random on shared patches (a
patch empty in both is left out), the thirds as data third minus the full random. ENFORCED before anything is
written: the k-means centres of the three filters are identical (common patches), and for every filter, selection and
analysis map our profile equals the stack file's to profile_rtol and our jackknife errors (and the covariance block,
relative to its largest diagonal) to err_rtol. Cost (LRG bin 1, 0.6M objects, 3M random positions): about 0.4 GB
read per filter and map; every map of each stack config is read (the patches depend on the objects kept by any map).

SIMULATIONS (SimulationStacker scripts/tsz/hole_restack.py --summary, read only): summary_{target}.npz (y, tau and
their 1000 shared halo-bootstrap samples per (sim, variant, group, filter), sums over R0 >= 2.875') and the
calibrated flag from summary_{target}_sums.csv (or the older hole_summary.csv). Pairing: data LRG_z3 and LRG_z4 use
target LRG_z34 with the variants '<name>_<sample>' (tsz_mass_tail_summary.fit_key's suffix rule); the paper-density
variant has no suffix. Groups: full and the stellar-mass thirds (data third against the simulated third of the same
variant). Simulated maps are at a 1.6' beam: the tapered trio (effective 1.88') and so the three-band y are not at
the simulations' beam.

DATA OVER SIMULATION: per sample, selection, filter, route (two y maps and two three-band versions for y; tau) and
simulation variant, the ratio of sums with the data error (jackknife) and the simulation error (the std of D / S_b over
the bootstrap) in quadrature (tsz_planck_dust_sims.sum_ratio), and per radial bin (per_aperture). Headline: the three
filters side by side for the headline simulations and variants (calibrated rows only by default), and the difference
of ratios (central-hole v2 filter minus v2 filter): data part from the joint jackknife, w = (+M_h^T 1 / S_h, -M_v^T 1 / S_v), simulation part the std
over the shared bootstrap of D_h / S_h,b - D_v / S_v,b.

ENFORCED CHECKS (checks.csv; with strict, a FAIL makes the exit non-zero after the tables are written): the v2-filter
and hole-filter data sums of LRG bin 1 against the quoted pilot numbers (to their quoted precision); the three-band y
of the v2 filter against planck_dust/act_refit_{sample}.csv; the kSZ joint jackknife against joint_filters_full.npz;
the simulations' v2-filter sums against the tail stacks behind the existing comparison ($TSZ/sims/tail/stacks); the
v2-filter data-over-simulation ratios against $TSZ/mass_tail/summary/rows.csv to 1e-3 for every (sample, sim, variant)
present in both, ONLY when the summary folder is the production one (otherwise SKIPPED, printed loudly).

POINT SOURCE (point_source table): the response of each filter to a unit-flux Gaussian (FWHM 1.6, 1.88, 2.07') on a
0.5' CAR map sampled at the pixel centres, through ThumbStack's own stamp path (thumbstack.ThumbStack.extractStamp:
bilinear interpolation to the 0.25' CEA cutout; aperturePhotometryFilter with the loadDSigmaLensing[Hole]Weights
weights), averaged over a regular n_sub x n_sub grid of sub-pixel source positions, per bin, times pi R0^2; next to the
exact Gaussian answer (dsigma_lensing[_hole].gaussian_lensing[_hole]_bin_profile) at the beam width and at the width
broadened by a tent of variance pix^2 / 6 per axis; and the comparison with the simulation side's reported ratios.

Missing inputs (other samples, the production simulation summary, a kSZ file) are reported in missing.md, never fatal.
Outputs in output.out_dir: csv + md tables (tsz_pilot_summary.write_table), joint_cov.npz, README.md, missing.md,
checks.csv, run.json, figures/ (copied to figure_copy_root/YYYY-MM/MM-DD with the figure_prefix). Provisional.
"""
import argparse
import copy
import csv
import datetime
import json
import os
import re
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import sparse  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(1, REPO)
import tsz_stack as TS  # noqa: E402
import tsz_sed  # noqa: E402
import tsz_ksz_ratio as R  # noqa: E402
import tsz_ksz_ratio_sims as RS  # noqa: E402
import tsz_planck_dust_sims as PD  # noqa: E402
from tsz_pilot_summary import write_table  # noqa: E402
from tsz_maps import check_inside  # noqa: E402

FULL = 'full'
THIRD_RE = re.compile(r'mstar-bin(\d)of3$')


##################################################################################
# small helpers

def fmt(template: str, **kw) -> str:
    """Environment variables expanded, then str.format."""
    return os.path.expandvars(str(template)).format(**kw)


def sel_label(sel: Optional[str]) -> str:
    """'full' for the full sample (null), else the selection name."""
    return FULL if sel in (None, FULL) else str(sel)


def sel_key(sel: Optional[str]) -> Optional[str]:
    """None for the full sample, else the selection name (tsz_stack's convention)."""
    return None if sel in (None, FULL) else str(sel)


def outer_bins(radii: np.ndarray, r_min: float) -> np.ndarray:
    """Indices of the bins with R0 >= r_min (the rule of tsz_ksz_ratio_sims.range_bins)."""
    return np.flatnonzero(np.asarray(radii, float) >= r_min - 1e-6)


def quoted(s: str) -> Tuple[float, float]:
    """A quoted number and half a unit of its last quoted digit ('1.04e-8' -> (1.04e-8, 5e-11))."""
    s = str(s).strip().lower()
    mant, _, ex = s.partition('e')
    dec = len(mant.split('.')[1]) if '.' in mant else 0
    return float(s), 0.5 * 10.0 ** ((int(ex) if ex else 0) - dec)


def std_finite(x: np.ndarray) -> float:
    """Standard deviation (ddof 1) of the finite entries (tsz_ksz_ratio_sims.std_finite)."""
    return RS.std_finite(np.asarray(x, float))


def sum_ratio(D: float, varD: float, S: float, Sb: np.ndarray) -> Dict:
    """D / S with the data error sqrt(varD) / |S| and the simulation error std(D / S_b) over the resamples, in
    quadrature: tsz_planck_dust_sims.sum_ratio on scalar sums (tested equal)."""
    with np.errstate(divide='ignore', invalid='ignore'):
        r = D / S
        e_d = float(np.sqrt(max(varD, 0.))) / abs(S)
        e_s = std_finite(D / np.asarray(Sb, float))
    return {'value': float(r), 'err_data': e_d, 'err_sim': e_s, 'err': float(np.hypot(e_d, e_s))}


def lin_ratio(wa: np.ndarray, wb: np.ndarray, x: np.ndarray, C: np.ndarray) -> Dict:
    """F = (wa x) / (wb x) and its delta-method error with the joint covariance C; Delta = wa x - wb x and its error."""
    A, B = float(wa @ x), float(wb @ x)
    F = A / B
    g = (wa - F * wb) / B
    d = wa - wb
    return {'A': A, 'B': B, 'F': F, 'F_err': float(np.sqrt(max(g @ C @ g, 0.))),
            'diff': A - B, 'diff_err': float(np.sqrt(max(d @ C @ d, 0.)))}


##################################################################################
# config and inputs

def load_config(path: str) -> Dict:
    with open(path) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(path)
    return cfg


def tsz_root(cfg: Dict) -> str:
    return os.path.expandvars(cfg['paths']['tsz_root'])


def out_dir(cfg: Dict) -> str:
    return os.path.expandvars(cfg['output']['out_dir'])


def analysis_maps(cfg: Dict) -> List[str]:
    """The y maps, then the f090/f150/f220 maps (the order of every data vector)."""
    return list(cfg['data']['ymaps']) + [cfg['data']['bands'][b] for b in tsz_sed.BANDS]


def filter_names(cfg: Dict) -> List[str]:
    return [f['name'] for f in cfg['filters']]


def v2_name(cfg: Dict) -> str:
    """The v2 filter (`DSigma_lensing`): the first of cfg['filters'] (checked)."""
    n = cfg['filters'][0]['name']
    if TS.is_hole_filter(n):
        raise ValueError(f"the first filter must be the v2 filter (DSigma_lensing), not {n}")
    return n


def stack_config(cfg: Dict, filt: Dict, sample: str) -> Optional[Dict]:
    """The filter's tsz_stack config for a sample (None if the file does not exist)."""
    p = fmt(filt['stack_config'], sample=sample)
    p = p if os.path.isabs(p) else os.path.join(HERE, p)
    if not os.path.isfile(p):
        return None
    with open(p) as f:
        c = yaml.safe_load(f)
    c['_path'] = os.path.realpath(p)
    return c


def stack_file(cfg: Dict, scfg: Dict, sel: Optional[str]) -> Tuple[Optional[str], str]:
    """(path, kind) of the data-minus-random output of a selection: kind 'difference' (the selection at both ends) or
    'rc' (data third minus the full random); (None, reason) if the stack config has no such output."""
    res = TS.resolve(scfg)
    cat = scfg['data']['cat_names'][0]
    pa, pb = cfg['data']['difference']
    lab = cfg['data'].get('outlier_label', 'none')
    s = sel_key(sel)
    k = (cat, pa, pb, s, lab)
    if k in res['differences']:
        return res['differences'][k]['npz'], 'difference'
    k = (cat, pa, pb, None, s, lab)
    if k in res['rc_differences']:
        return res['rc_differences'][k]['npz'], 'rc'
    return None, f"no {pa} - {pb} output for selection {sel_label(sel)} in {scfg.get('_path')}"


def load_stack(cfg: Dict, sample: str, filt: Dict, sel: Optional[str], missing: List[str],
               maps: Optional[Sequence[str]] = None) -> Optional[Dict]:
    """The data vector of a (sample, filter, selection) over the analysis maps (module docstring, DATA 1).

    Returns:
        None (with a note in missing) if the config, the file or a map is absent; else a dict with x (K n,), C, maps,
        radii (valid bins), n, n_patch, path, kind, valid_bins (full grid), r_hole.
    """
    maps = list(maps or analysis_maps(cfg))
    scfg = stack_config(cfg, filt, sample)
    what = f"{sample}/{filt['name']}/{sel_label(sel)}"
    if scfg is None:
        missing.append(f"{what}: stack config {fmt(filt['stack_config'], sample=sample)} missing")
        return None
    path, kind = stack_file(cfg, scfg, sel)
    if path is None:
        missing.append(f"{what}: {kind}")
        return None
    if not os.path.isfile(path):
        missing.append(f"{what}: {path} missing")
        return None
    key = cfg['data'].get('cov', 'cov_jk')
    with np.load(path, allow_pickle=False) as f:
        a = {k: f[k] for k in f.files if not k.endswith('samples')}
    meta = json.loads(str(a['meta']))
    tags = [str(t) for t in a['map_tags']]
    if kind == 'difference':
        prof, C = a['profile'], a[key]
    else:
        prof = a['profile_b']
        Cj = a['cov_jk_joint' if key == 'cov_jk' else 'cov_boot_joint']
        m = prof.size
        C = Cj[m:, m:]
    if prof.ndim != 2 or C.shape != (prof.size, prof.size):
        raise ValueError(f"{path}: profile {prof.shape} and covariance {C.shape} do not match")
    absent = [t for t in maps if t not in tags]
    if absent:
        missing.append(f"{what}: maps {absent} not in {path}")
        return None
    n = prof.shape[1]
    ks = [tags.index(t) for t in maps]
    idx = np.concatenate([np.arange(k * n, (k + 1) * n) for k in ks])
    radii = np.asarray(a['RApArcmin'], float)
    valid = np.asarray(a['valid_bins'], bool) if 'valid_bins' in a else np.ones(n, bool)
    if TS.is_hole_filter(filt['name']) and 'valid_bins' not in a:
        raise ValueError(f"{path}: a central-hole v2 filter stack without valid_bins")
    if int(valid.sum()) != n:
        raise ValueError(f"{path}: {n} bins but {int(valid.sum())} valid")
    n_patch = meta.get('n_patch') if key == 'cov_jk' else meta.get('n_boot')
    return {'x': np.concatenate([prof[k] for k in ks]), 'C': C[np.ix_(idx, idx)], 'maps': maps, 'radii': radii,
            'n': n, 'n_patch': None if n_patch is None else int(n_patch), 'path': os.path.realpath(path),
            'kind': kind, 'valid_bins': valid, 'r_hole': float(a['r_hole_arcmin']) if 'r_hole_arcmin' in a else 0.,
            'cov_key': key}


def six_band_params(cfg: Dict, sample: str) -> Optional[Tuple[float, float]]:
    """(beta, T_d observer frame) of the sample's six-band best fit (fit_summary.csv, variant sed.six_variant)."""
    p = fmt(cfg['sed']['fit_summary'], tsz_root=tsz_root(cfg))
    if not os.path.isfile(p):
        return None
    for r in read_csv(p):
        if r['sample'] == sample and r['variant'] == cfg['sed'].get('six_variant', 'six'):
            b, t = float(r['beta']), float(r['T_d_obs'])
            return (b, t) if np.isfinite(b) and np.isfinite(t) else None
    return None


def read_csv(path: str) -> List[Dict[str, str]]:
    with open(path) as f:
        return list(csv.DictReader(ln for ln in f if not ln.startswith('#')))


##################################################################################
# routes: linear maps of the data vector

def sed_context(cfg: Dict) -> Dict:
    """Band descriptions and constants of the three-band fit (tsz_planck_dust.act_refit's)."""
    sed = cfg['sed']
    const = tsz_sed.get_constants(sed.get('constants', 'codata'))
    bands = tsz_sed.make_bands('passband', sed)
    g = sed['beta_grid']
    return {'const': const, 'bands': {b: bands[b] for b in tsz_sed.BANDS},
            'conv': sed.get('dust_convention', 'eq13'), 'nu_ref': float(sed.get('nu_ref_ghz', 220.)) * 1e9,
            'grid': np.arange(g['start'], g['stop'] + 0.5 * g['step'], g['step']), 'free_td': float(sed['free_td'])}


def level1_route(st: Dict, cfg: Dict, ctx: Dict, beta: Optional[float], T_d: float, outer_only: bool = False) -> Dict:
    """The three-band fit of a data vector: level1_fit and its linear operator, on the filter's valid bins (9 / 7 / 6
    for the three filters) or, with outer_only, on the six bins R0 >= r_min only (the same bins for every filter),
    with the Hartlap factor of the bins fitted.

    Returns:
        dict with M (outer bins x len(x)): y per outer bin = M x (conditional on beta), the fit's beta, interval,
        beta_interval ('two-sided', 'one-sided', 'none'), free_at_grid_edge, chi2, dof, hartlap, n_bins_fit, y (the
        fitted bins), cov_y (Fisher: the propagated jackknife covariance times 1/Hartlap) and the outer bins' indices
        into y (outer_in_fit).

    Raises:
        ValueError: If the number of jackknife patches is unknown, or M x differs from level1_fit's y.
    """
    n, maps = st['n'], st['maps']
    bmaps = [cfg['data']['bands'][b] for b in tsz_sed.BANDS]
    bidx = np.concatenate([np.arange(maps.index(t) * n, (maps.index(t) + 1) * n) for t in bmaps])
    d = st['x'][bidx].reshape(3, n)
    Cb = st['C'][np.ix_(bidx, bidx)]
    if st['n_patch'] is None:
        raise ValueError(f"{st['path']}: no number of jackknife patches: no Hartlap factor")
    io = outer_bins(st['radii'], cfg['data']['r_min'])
    sel = None
    if outer_only:
        sel = np.zeros(n, bool)
        sel[io] = True
    ns = n if sel is None else int(sel.sum())
    h = TS.hartlap(st['n_patch'], 3 * ns)
    r1 = tsz_sed.level1_fit(d, Cb, ctx['bands'], ctx['const'], T_d, beta_grid=ctx['grid'], sel=sel,
                            dust_convention=ctx['conv'], nu_ref=ctx['nu_ref'], hartlap=h, beta_fixed=beta)
    G, gi = tsz_sed.level1_operator(Cb, ctx['bands'], ctx['const'], T_d, r1['beta'], sel, ctx['conv'], ctx['nu_ref'])
    o_fit = io if sel is None else np.arange(ns)
    M = np.zeros((len(io), len(st['x'])))
    M[:, bidx[gi]] = G[:ns][o_fit]
    y_lin = M @ st['x']
    if not np.allclose(y_lin, r1['y'][o_fit], rtol=1e-8, atol=1e-8 * np.max(np.abs(r1['y']))):
        raise ValueError(f"{st['path']}: level1_operator y {y_lin} != level1_fit y {r1['y'][o_fit]}")
    g = ctx['grid']
    edge = bool(beta is None and min(r1['beta'] - g[0], g[-1] - r1['beta']) < 1e-3 * (g[-1] - g[0]))
    lo_ok, hi_ok = np.isfinite(r1['beta_lo']), np.isfinite(r1['beta_hi'])
    interval = '' if beta is not None else ('two-sided' if lo_ok and hi_ok else
                                            ('one-sided' if lo_ok or hi_ok else 'none'))
    return {'M': M, 'beta': float(r1['beta']), 'beta_lo': r1['beta_lo'], 'beta_hi': r1['beta_hi'], 'T_d': T_d,
            'beta_interval': interval, 'free_at_grid_edge': edge if beta is None else '',
            'chi2': float(r1['chi2']), 'dof': int(r1['dof']), 'hartlap': h, 'n_bins_fit': ns, 'y': r1['y'],
            'cov_y': r1['cov_y'], 'outer_in_fit': o_fit}


def routes(st: Dict, cfg: Dict, ctx: Optional[Dict], six: Optional[Tuple[float, float]],
           missing: List[str], what: str) -> Dict[str, Dict]:
    """Every route of a data vector: {'y:<map>', 'T:<band>', 'L1free', 'L1free_outer6', 'L1six'} -> {'M', 'unit',
    'fit'}. L1free fits each filter on its own valid bins (9 / 7 / 6), so its beta differs between filters;
    L1free_outer6 fits the same six bins R0 >= r_min for every filter; L1six fixes the spectrum."""
    n, maps = st['n'], st['maps']
    io = outer_bins(st['radii'], cfg['data']['r_min'])
    out = {}
    for tag in maps:
        k = maps.index(tag)
        M = np.zeros((len(io), len(st['x'])))
        M[np.arange(len(io)), k * n + io] = 1.
        if tag in cfg['data']['ymaps']:
            out[f'y:{tag}'] = {'M': M, 'unit': 'y', 'fit': None}
        else:
            b = next(b for b, t in cfg['data']['bands'].items() if t == tag)
            out[f'T:{b}'] = {'M': M, 'unit': 'uK', 'fit': None}
    if ctx is not None:
        out['L1free'] = {'unit': 'y', 'fit': level1_route(st, cfg, ctx, None, ctx['free_td'])}
        out['L1free_outer6'] = {'unit': 'y', 'fit': level1_route(st, cfg, ctx, None, ctx['free_td'], outer_only=True)}
        if six is None:
            missing.append(f"{what}: no six-band (beta, T_d) in {cfg['sed']['fit_summary']}: L1six skipped")
        else:
            out['L1six'] = {'unit': 'y', 'fit': level1_route(st, cfg, ctx, six[0], six[1])}
        for k in ('L1free', 'L1free_outer6', 'L1six'):
            if k in out:
                out[k]['M'] = out[k]['fit']['M']
    return out


##################################################################################
# kSZ (tau)

def load_ksz(cfg: Dict, sample: str, filt: Dict, missing: List[str]) -> Optional[Dict]:
    p = fmt(cfg['ksz']['file'], tsz_root=tsz_root(cfg), sample=sample, filter=filt['name'])
    if not os.path.isfile(p):
        missing.append(f"{sample}/{filt['name']}: kSZ {p} missing")
        return None
    with np.load(p, allow_pickle=False) as f:
        keys = ('R0', 'set_labels', 'profile_uK', 'cov_boot_uK2', 'cov_jk_uK2', 'tau_per_uK', 'jk_samples_uK',
                'jk_patches_used', 'n_stacked', 'valid_bins', 'outer6_bins')
        a = {k: f[k] for k in keys if k in f.files}
    a['set_labels'] = [str(s) for s in a['set_labels']]
    a['path'] = os.path.realpath(p)
    a['tau_per_uK'] = float(a['tau_per_uK'])
    return a


def ksz_set(k: Dict, sel: Optional[str], conv: str) -> Optional[int]:
    """Index of the set (selection, convention); the full sample exists with catalogue_mean only."""
    s = sel_label(sel)
    lab = f"{s}|{'catalogue_mean' if s == FULL else conv}"
    return k['set_labels'].index(lab) if lab in k['set_labels'] else None


def ksz_vector(k: Dict, iset: int, r_min: float) -> Dict:
    """kSZ profile (uK) of a set over the filter's valid bins, its bootstrap and jackknife blocks, and M (tau over the
    outer bins = M x)."""
    n = len(k['R0'])
    sl = slice(iset * n, (iset + 1) * n)
    io = outer_bins(k['R0'], r_min)
    M = np.zeros((len(io), n))
    M[np.arange(len(io)), io] = k['tau_per_uK']
    return {'x': k['profile_uK'][iset], 'C': k['cov_jk_uK2'][sl, sl], 'C_boot': k['cov_boot_uK2'][sl, sl],
            'M': M, 'radii': np.asarray(k['R0'], float), 'n': n}


def ksz_patch_rows(k: Dict, iset: int) -> Tuple[np.ndarray, np.ndarray]:
    """(patch ids, samples) of one kSZ set: the rows of jk_samples_uK mapped to patch ids through jk_patches_used
    (one row per patch, or one row per USED patch in patch order); rows with a non-finite value dropped.

    Raises:
        ValueError: If the number of rows matches neither layout.
    """
    used = np.asarray(k['jk_patches_used'], bool)
    s = np.asarray(k['jk_samples_uK'])[:, iset, :]
    if len(s) == len(used):
        ids, rows = np.flatnonzero(used), s[used]
    elif len(s) == int(used.sum()):
        ids, rows = np.flatnonzero(used), s
    else:
        raise ValueError(f"{k.get('path')}: {len(s)} jackknife rows, {len(used)} patches of which "
                         f"{int(used.sum())} used")
    ok = np.all(np.isfinite(rows), axis=1)
    return ids[ok], rows[ok]


def ksz_joint(ks: Dict[str, Dict], names: Sequence[str], sel: Optional[str], conv: str,
              missing: Optional[List[str]] = None, what: str = '') -> Optional[Dict]:
    """Joint jackknife of the filters' kSZ profiles (uK) of one set: each filter's samples mapped to PATCH ID
    (ksz_patch_rows; tsz_hole_ksz.py fits the patches once per sample), restricted to the patches common to all
    filters. Where the filters' patches differ, a note goes to missing and the common patches are used. None if a
    filter lacks the set or fewer than 3 patches are common. Returns C (uK^2), X (common patches x joint vector,
    leave-one-out profiles), n_patch, sizes, x (the profiles, filter order)."""
    per, xs = [], []
    for nm in names:
        k = ks.get(nm)
        if k is None or 'jk_samples_uK' not in k:
            return None
        i = ksz_set(k, sel, conv)
        if i is None:
            return None
        try:
            per.append(ksz_patch_rows(k, i))
        except ValueError as e:
            if missing is not None:
                missing.append(f"{what}: {e}: no joint kSZ jackknife")
            return None
        xs.append(np.asarray(k['profile_uK'][i], float))
    common = per[0][0]
    for ids, _ in per[1:]:
        common = np.intersect1d(common, ids)
    if any(len(ids) != len(common) for ids, _ in per) and missing is not None:
        missing.append(f"{what}: the filters' kSZ jackknife patches differ (per filter {[len(ids) for ids, _ in per]});"
                       f" the {len(common)} common patches are used")
    if len(common) < 3:
        if missing is not None:
            missing.append(f"{what}: {len(common)} common kSZ jackknife patches: no joint kSZ jackknife")
        return None
    X = np.concatenate([rows[np.searchsorted(ids, common)] for ids, rows in per], axis=1)
    return {'C': TS.jackknife_covariance(X), 'X': X, 'n_patch': int(len(common)),
            'sizes': [rows.shape[1] for _, rows in per], 'x': np.concatenate(xs)}


##################################################################################
# the joint jackknife of the three filters (heavy; --joint-jk)

def _member_inputs(res: Dict, key: Tuple[str, str]) -> Tuple[List[str], Dict[str, List[str]], Dict[str, Optional[str]]]:
    """(members, {member: map paths}, {member: catalogue}) of a positions entry (one member unless a union)."""
    if key in res['union_inputs']:
        members = list(res['union_inputs'][key])
        return members, res['union_inputs'][key], res['union_catalogues'][key]
    return [key[1]], {key[1]: res['inputs'][key]}, {key[1]: res['catalogues'][key]}


class _Cache:
    """Catalogues and selection files read once per sample (shared by the filters)."""

    def __init__(self, cols):
        self.cols, self.cats, self.keeps = cols, {}, {}

    def catalogue(self, path: str, meta: Dict, what: str) -> Dict:
        TS.check_catalogue_identity(path, meta, what)
        rp = os.path.realpath(path)
        if rp not in self.cats:
            self.cats[rp] = TS.read_catalogue(path, self.cols)
        return self.cats[rp]

    def keep(self, path: str, n: int, meta: Dict) -> np.ndarray:
        rp = os.path.realpath(path)
        if rp not in self.keeps:
            self.keeps[rp] = TS.load_selection(path, n, meta)[0]
        return self.keeps[rp]


def _patch_sums(labels: np.ndarray, mask: np.ndarray, x: Optional[np.ndarray], n_patch: int):
    """Per-patch counts of the masked objects and, with x (N, n), their per-patch sums."""
    oh = sparse.csr_matrix((np.ones(len(labels)), (labels, np.arange(len(labels)))), shape=(n_patch, len(labels)))
    m = mask.astype(np.float64)
    cnt = np.asarray(oh @ m).ravel()
    if x is None:
        return cnt, None
    return cnt, np.asarray(oh @ np.where(mask[:, None], x, 0.))


def positions_sums(scfg: Dict, res: Dict, pos: str, cache: _Cache, maps: Sequence[str], centres: Optional[np.ndarray],
                   log=print) -> Dict:
    """Per-patch sums of one positions entry of one filter's stack config, over the analysis maps, per selection.

    With centres None (the data positions) the k-means centres are fitted on the objects kept by any of the config's
    maps and selections (tsz_stack.run's idx), with the config's jackknife settings; else the objects are assigned to
    the given centres. Returns {'centres', 'labels_n', 'sels', 'num' {sel: (K, n_patch, n)}, 'den' {sel: (K,
    n_patch)}, 'tot_num', 'tot_den', 'counts_all' {sel: (n_patch,)} (over every config map: tsz_stack's nonempty),
    'radii', 'edges', 'N'}."""
    d, sel_cfg = scfg['data'], scfg.get('selection') or {}
    cat = d['cat_names'][0]
    key = (cat, pos)
    jk = scfg['errors']['jackknife']
    if jk.get('method', 'kmeans') != 'kmeans':
        raise ValueError(f"{scfg['_path']}: only k-means patches are supported")
    n_patch = int(jk['n_patch'])
    tags = res['tags']
    maps_cfg = scfg['maps']
    filterType = d['filterType']
    drop = bool(sel_cfg.get('drop_nonfinite', True))
    sels = res['selections_at'][pos]
    members, paths, cats = _member_inputs(res, key)
    absent = [t for t in maps if t not in tags]
    if absent:
        raise ValueError(f"{scfg['_path']}: analysis maps {absent} not in the stack config")
    ana = [tags.index(t) for t in maps]
    out = {'sels': sels, 'num': {s: [] for s in sels}, 'den': {s: [] for s in sels},
           'counts_all': {s: np.zeros(n_patch) for s in sels}}
    if centres is None and len(members) > 1:
        raise ValueError("the data positions must not be a union")
    n_total = 0
    for mb in members:
        ra = dec = None
        masks, values = {}, {}
        n_obj = None
        for k, (path, mcfg) in enumerate(zip(paths[mb], maps_cfg)):
            t0 = time.time()
            m = TS.load_maps([path], [mcfg], filterType)
            if n_obj is None:
                n_obj = m['N']
                cpath = cats[mb] or m['metas'][0].get('catalogue_file')
                c = cache.catalogue(cpath, m['metas'][0], f"{cat}/{mb}")
                if len(c['ra']) != n_obj:
                    raise ValueError(f"{cpath}: {len(c['ra'])} rows, the filtering {n_obj}")
                ra, dec = c['ra'], c['dec']
                cuts = dict(mvir=c.get('mvir'), mvir_range=sel_cfg.get('mvir_range'), z=c.get('z'),
                            z_range=sel_cfg.get('z_range'))
                keeps = {}
                for s in sels:
                    if s is not None:
                        sp = res['selection_files'][key + (s,)]
                        sp = sp[members.index(mb)] if isinstance(sp, list) else sp
                        keeps[s] = cache.keep(sp, n_obj, m['metas'][0])
                radii, edges = m['RApArcmin'], m['RApEdgesArcmin']
            elif m['N'] != n_obj:
                raise ValueError(f"{path}: {m['N']} rows, the first map {n_obj}")
            for s in sels:
                masks[(s, k)] = TS.map_masks(m['ps'], m['filtmap'], 'none', 'per_map', drop_nonfinite=drop,
                                             keep=keeps.get(s), **cuts)[0]
            if k in ana:
                values[k] = m['filtmap'][0]
            del m
            log(f"[hole_compare] {cat}/{mb} map {tags[k]}: read and masked in {time.time() - t0:.1f} s")
        if centres is None:   # tsz_stack.run: centres fitted on the data objects kept by any map and selection
            any_kept = np.zeros(n_obj, bool)
            for v in masks.values():
                any_kept |= v
            idx = np.flatnonzero(any_kept)
            _, centres = TS.kmeans_patches(ra[idx], dec[idx], n_patch, seed=int(jk.get('seed', 0)),
                                           n_iter=int(jk.get('n_iter', 50)), n_sample=int(jk.get('n_sample', 200000)))
        labels, _ = TS.kmeans_patches(ra, dec, n_patch, centres=centres)
        for s in sels:
            num_k, den_k = {}, {}
            for k in range(len(tags)):
                cnt, sm = _patch_sums(labels, masks[(s, k)], values.get(k), n_patch)
                out['counts_all'][s] += cnt
                if k in ana:
                    num_k[k], den_k[k] = sm, cnt
            out['num'][s].append(np.stack([num_k[k] for k in ana]))
            out['den'][s].append(np.stack([den_k[k] for k in ana]))
        n_total += n_obj
        del masks, values
    for s in sels:   # add the members of a union
        out['num'][s] = np.sum(out['num'][s], axis=0)
        out['den'][s] = np.sum(out['den'][s], axis=0)
    out.update(centres=centres, radii=radii, edges=edges, n_patch=n_patch, N=n_total)
    return out


def jk_from_sums(num: np.ndarray, den: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Profiles (K, n) and leave-one-patch-out samples (n_patch, K, n) from per-patch sums num (K, n_patch, n), den
    (K, n_patch)."""
    tn, td = num.sum(axis=1), den.sum(axis=1)
    prof = tn / td[:, None]
    with np.errstate(invalid='ignore', divide='ignore'):
        samp = (tn[:, None, :] - num) / (td[:, None] - den)[:, :, None]
    return prof, samp.transpose(1, 0, 2)


def joint_jackknife(cfg: Dict, sample: str, maps: Optional[Sequence[str]] = None, log=print) -> Dict:
    """The joint jackknife of the filters for one sample (module docstring, JOINT JACKKNIFE): per filter and selection
    the data-minus-random profile and leave-one-patch-out samples over the analysis maps, checked against the stack
    files (enforced) and with the patch centres identical across filters (enforced).

    Raises:
        ValueError: On a reproduction failure, differing centres, or a missing input.
    """
    maps = list(maps or analysis_maps(cfg))
    pa, pb = cfg['data']['difference']
    sels_want = [sel_key(s) for s in cfg['data']['selections']]
    cache = None
    res_f, rec = {}, {'sample': sample, 'maps': maps, 'filters': filter_names(cfg), 'checks': []}
    centres0 = None
    out = {}
    for filt in cfg['filters']:
        scfg = stack_config(cfg, filt, sample)
        if scfg is None:
            raise ValueError(f"{sample}/{filt['name']}: no stack config")
        res = TS.resolve(scfg)
        if cache is None:
            cache = _Cache(scfg['data'].get('catalogue_columns', TS.CATALOGUE_COLUMNS))
        t0 = time.time()
        sd = positions_sums(scfg, res, pa, cache, maps, None, log)
        if centres0 is None:
            centres0 = sd['centres']
        elif not np.array_equal(sd['centres'], centres0):
            raise ValueError(f"{sample}/{filt['name']}: its k-means centres differ from the v2 filter's: the patches "
                             "are not common, no joint jackknife")
        sr = positions_sums(scfg, res, pb, cache, maps, sd['centres'], log)
        log(f"[hole_compare] {sample}/{filt['name']}: sums in {time.time() - t0:.1f} s")
        fo = {'radii': sd['radii'], 'sels': {}}
        for s in sels_want:
            if s not in sd['sels']:
                continue
            pd_, jd = jk_from_sums(sd['num'][s], sd['den'][s])
            nd = sd['counts_all'][s] > 0
            if s in sr['sels']:
                pr, jr = jk_from_sums(sr['num'][s], sr['den'][s])
                ne = nd | (sr['counts_all'][s] > 0)
                kind = 'difference'
            else:   # a third: data third minus the full random
                pr, jr = jk_from_sums(sr['num'][None], sr['den'][None])
                ne = nd | (sd['counts_all'][None] > 0) | (sr['counts_all'][None] > 0)
                kind = 'rc'
            prof, samp = pd_ - pr, jd - jr
            fo['sels'][sel_label(s)] = {'profile': prof, 'samples': samp, 'ne': ne, 'kind': kind}
            # reproduction of the stack file (enforced)
            miss = []
            st = load_stack(cfg, sample, filt, s, miss, maps)
            if st is None:
                raise ValueError(f"{sample}/{filt['name']}/{sel_label(s)}: stack file missing for the check: {miss}")
            mine_x = prof.ravel()
            C = TS.jackknife_covariance(samp[ne])
            dp = np.max(np.abs(mine_x - st['x'])) / np.max(np.abs(st['x']))
            n = st['n']
            dp_map = max(float(np.max(np.abs(prof[k] - st['x'][k * n:(k + 1) * n])) /
                             max(float(np.max(np.abs(st['x'][k * n:(k + 1) * n]))), 1e-300)) for k in range(len(maps)))
            e_mine, e_ref = np.sqrt(np.diag(C)), np.sqrt(np.diag(st['C']))
            de = float(np.max(np.abs(e_mine / e_ref - 1)))
            dc = float(np.max(np.abs(C - st['C'])) / np.max(np.diag(st['C'])))
            ok = dp_map <= cfg['joint_jk']['profile_rtol'] and de <= cfg['joint_jk']['err_rtol'] and \
                dc <= cfg['joint_jk']['err_rtol'] and int(ne.sum()) == st['n_patch']
            rec['checks'].append({'filter': filt['name'], 'selection': sel_label(s), 'profile_max_rel': dp_map,
                                  'profile_max_rel_all': float(dp), 'err_max_rel': de, 'cov_max_rel_to_diag': dc,
                                  'n_patch': int(ne.sum()), 'n_patch_file': st['n_patch'], 'ok': bool(ok),
                                  'stack_file': st['path'], **stack_record(st['path'])})
            log(f"[hole_compare] {sample}/{filt['name']}/{sel_label(s)}: profile max rel {dp_map:.2e}, "
                f"jackknife error max rel {de:.2e}, cov {dc:.2e}, patches {int(ne.sum())}/{st['n_patch']} -> "
                f"{'ok' if ok else 'FAIL'}")
            if not ok:
                raise ValueError(f"{sample}/{filt['name']}/{sel_label(s)}: the joint jackknife does not reproduce "
                                 f"{st['path']} (profile {dp_map:.2e}, error {de:.2e}, cov {dc:.2e})")
        out[filt['name']] = fo
        res_f[filt['name']] = res
    # joint across filters: common non-empty patches
    for s in [sel_label(x) for x in sels_want]:
        nes = [out[f]['sels'][s]['ne'] for f in out if s in out[f]['sels']]
        if nes and not all(np.array_equal(nes[0], x) for x in nes):
            raise ValueError(f"{sample}/{s}: the non-empty patches differ between filters")
    rec['centres_identical'] = True
    return {'filters': out, 'record': rec, 'centres': centres0}


def joint_path(cfg: Dict, sample: str) -> str:
    """The joint jackknife file of a sample (joint_jk.file with {tsz_root}, {out_dir}, {sample})."""
    return fmt(cfg['joint_jk']['file'], tsz_root=tsz_root(cfg), out_dir=out_dir(cfg), sample=sample)


def write_joint(cfg: Dict, sample: str, jj: Dict) -> str:
    """joint_path(): per filter i and selection, profile_{i}_{sel} (K, n), samples_{i}_{sel}
    (n_patch, K, n), ne_{i}_{sel}; radii_{i}; meta (json: filters, maps, selections, the reproduction record)."""
    path = joint_path(cfg, sample)
    root = os.path.dirname(os.path.dirname(path))
    arrays, sels = {}, []
    names = list(jj['filters'])
    for i, f in enumerate(names):
        arrays[f'radii_{i}'] = jj['filters'][f]['radii']
        for s, v in jj['filters'][f]['sels'].items():
            arrays[f'profile_{i}_{s}'] = v['profile']
            arrays[f'samples_{i}_{s}'] = v['samples']
            arrays[f'ne_{i}_{s}'] = v['ne']
            if s not in sels:
                sels.append(s)
    meta = dict(jj['record'], filters=names, selections=sels, git_commit=R._git_commit(),
                timestamp=datetime.datetime.now(datetime.timezone.utc).isoformat())
    TS.save_npz_atomic(path, root, meta=np.array(json.dumps(meta, default=str)), centres=jj['centres'], **arrays)
    return path


def stack_record(path: str) -> Dict:
    """realpath, size and mtime of a stack file (recorded in the joint file, re-verified when it is read)."""
    st = os.stat(path)
    return {'stack_realpath': os.path.realpath(path), 'stack_size': int(st.st_size), 'stack_mtime': float(st.st_mtime)}


def load_joint(cfg: Dict, sample: str, missing: List[str], failures: Optional[List[str]] = None) -> Optional[Dict]:
    """The joint jackknife file of a sample, re-verified: {'maps', 'filters', 'path', 'sels': {sel: {'C', 'X',
    'n_patch', 'sizes', 'profiles'}}} with C the joint covariance over [filter][map][valid bin] (map order of the file)
    and X its leave-one-out samples. Absent: None with a note. A file that records a failed reproduction, whose
    stack files have changed (realpath, size, mtime recorded at --joint-jk time) or whose profiles differ from the
    stack files' (joint_jk.profile_rtol, per map relative to its largest |value|): None, noted, and appended to
    failures (the run's exit code)."""
    failures = [] if failures is None else failures
    path = joint_path(cfg, sample)
    if not os.path.isfile(path):
        missing.append(f"{sample}: joint jackknife {path} missing (run --joint-jk): no joint errors of the retained "
                       "fractions or of the differences between filters for the tSZ routes")
        return None
    with np.load(path, allow_pickle=False) as f:
        a = {k: f[k] for k in f.files}
    meta = json.loads(str(a['meta']))

    def fail(msg: str) -> None:
        missing.append(f"{sample}: {path}: {msg}: not used (joint errors NaN)")
        failures.append(f"{sample}: joint jackknife {path}: {msg}")

    if not all(c['ok'] for c in meta['checks']):
        fail('it records a failed reproduction')
        return None
    if meta['filters'] != filter_names(cfg):
        fail(f"its filters {meta['filters']} differ from the config's {filter_names(cfg)}")
        return None
    for c in meta['checks']:
        if 'stack_size' not in c:
            fail('written without the stack files\' size and mtime (an earlier version): rerun --joint-jk')
            return None
        sp = c['stack_realpath']
        if not os.path.isfile(sp):
            fail(f"its stack file {sp} is gone")
            return None
        now = stack_record(sp)
        if now != {k: c[k] for k in now}:
            fail(f"the stack file {sp} has changed since --joint-jk (recorded {c['stack_size']} B, mtime "
                 f"{c['stack_mtime']}; now {now['stack_size']} B, {now['stack_mtime']})")
            return None
    tol = float(cfg['joint_jk']['profile_rtol'])
    out = {'maps': meta['maps'], 'filters': meta['filters'], 'path': os.path.realpath(path), 'sels': {},
           'radii': [a[f'radii_{i}'] for i in range(len(meta['filters']))]}
    for s in meta['selections']:
        keys = [f'samples_{i}_{s}' for i in range(len(meta['filters']))]
        if not all(k in a for k in keys):
            continue
        for i, filt in enumerate(cfg['filters']):
            st = load_stack(cfg, sample, filt, sel_key(s), [], meta['maps'])
            prof = a[f'profile_{i}_{s}']
            if st is None or st['x'].size != prof.size:
                fail(f"no matching stack vector for {filt['name']}/{s}")
                return None
            n = st['n']
            dev = max(float(np.max(np.abs(prof[k] - st['x'][k * n:(k + 1) * n]))) /
                      max(float(np.max(np.abs(st['x'][k * n:(k + 1) * n]))), 1e-300) for k in range(len(meta['maps'])))
            if not dev <= tol:
                fail(f"its {filt['name']}/{s} profiles differ from the stack file's by {dev:.2e} (relative)")
                return None
        ne = np.logical_or.reduce([a[f'ne_{i}_{s}'] for i in range(len(meta['filters']))])
        X = np.concatenate([a[k][ne].reshape(int(ne.sum()), -1) for k in keys], axis=1)
        out['sels'][s] = {'C': TS.jackknife_covariance(X), 'X': X, 'n_patch': int(ne.sum()),
                          'sizes': [a[k][0].size for k in keys],
                          'profiles': [a[f'profile_{i}_{s}'].ravel() for i in range(len(meta['filters']))]}
    return out


def embed(M: np.ndarray, st_maps: Sequence[str], n: int, joint_maps: Sequence[str]) -> Optional[np.ndarray]:
    """A route matrix over a stack vector (st_maps, n bins) re-indexed onto a joint segment (joint_maps, n bins); None
    if a map the route uses is not in the joint file."""
    out = np.zeros((M.shape[0], len(joint_maps) * n))
    for k, t in enumerate(st_maps):
        blk = M[:, k * n:(k + 1) * n]
        if not np.any(blk):
            continue
        if t not in joint_maps:
            return None
        j = list(joint_maps).index(t)
        out[:, j * n:(j + 1) * n] = blk
    return out


##################################################################################
# simulations

def sim_summary_dir(cfg: Dict, override: Optional[str] = None) -> str:
    return os.path.realpath(override or fmt(cfg['sims']['summary_dir'], tsz_root=tsz_root(cfg)))


def is_production_summary(cfg: Dict, sdir: str) -> bool:
    return os.path.realpath(sdir) == os.path.realpath(fmt(cfg['sims']['summary_dir'], tsz_root=tsz_root(cfg)))


SIM_KEYS = ('y', 'tau', 'y_boot', 'tau_boot', 'y_sum', 'y_sum_boot', 'tau_sum', 'tau_sum_boot', 'n', 'sims',
            'variants', 'groups', 'filters', 'R_arcmin', 'sum_mask_R0_min')


def load_sim_summary(cfg: Dict, target: str, sdir: str, missing: List[str]) -> Optional[Dict]:
    """A target's summary npz and its per-(sim, variant) flags (calibrated, status, sample) from the sums csv."""
    p = os.path.join(sdir, f'summary_{target}.npz')
    if not os.path.isfile(p):
        missing.append(f"simulations {target}: {p} missing")
        return None
    with np.load(p, allow_pickle=False) as f:
        a = {k: f[k] for k in SIM_KEYS if k in f.files}
    for k in ('sims', 'variants', 'groups', 'filters'):
        a[k] = [str(x) for x in a[k]]
    flags = {}
    for c in (os.path.join(sdir, f'summary_{target}_sums.csv'), os.path.join(sdir, 'hole_summary.csv')):
        if os.path.isfile(c):
            for r in read_csv(c):
                if r.get('target') == target:
                    flags[(r['sim'], r['variant'])] = {'calibrated': r.get('calibrated', ''),
                                                       'status': r.get('status', ''), 'sample': r.get('sample', '')}
            a['flags_file'] = os.path.realpath(c)
            break
    else:
        missing.append(f"simulations {target}: no sums csv next to {p}: calibrated flags unknown")
    a['flags'] = flags
    a['path'] = os.path.realpath(p)
    return a


def target_samples(cfg: Dict, target: str) -> List[str]:
    return [s for s, t in cfg['sims']['sample_target'].items() if t == target]


def sample_variants(sim: Dict, sample: str, samples_of_target: Sequence[str]) -> List[Tuple[str, str]]:
    """(variant name in the summary, short name) of the variants that belong to a data sample: on a target with several
    samples the '<name>_<sample>' ones (the csv's sample column where present) and those without a sample (paper)."""
    out = []
    several = len(samples_of_target) > 1
    for v in sim['variants']:
        recs = [r for (s_, v_), r in sim['flags'].items() if v_ == v]
        smp = recs[0]['sample'] if recs else None
        if several:
            sfx = [s for s in samples_of_target if v.endswith(f'_{s}')]
            if smp not in (None, ''):
                if smp != sample:
                    continue
            elif sfx and sfx[0] != sample:
                continue
            short = v[:-len(f'_{sample}')] if v.endswith(f'_{sample}') else v
        else:
            short = v
        out.append((v, short))
    return out


def calibrated_flag(sim: Dict, label: str, variant: str) -> str:
    r = sim['flags'].get((label, variant))
    return '' if r is None else str(r.get('calibrated', ''))


def sim_slices(sim: Dict, i: int, iv: int, ig: int, jf: int, q: str, r_min: float) -> Optional[Dict]:
    """A simulated sum, its bootstrap, and the per-bin profile over R0 >= r_min with its bootstrap."""
    if int(sim['n'][i, iv, ig]) < 2:
        return None
    if not np.isclose(float(sim['sum_mask_R0_min']), r_min):
        raise ValueError(f"{sim['path']}: sums start at {float(sim['sum_mask_R0_min'])}', the comparison at {r_min}'")
    io = outer_bins(sim['R_arcmin'], r_min)
    S = float(sim[f'{q}_sum'][i, iv, ig, jf])
    if not np.isfinite(S):
        return None
    return {'S': S, 'Sb': np.asarray(sim[f'{q}_sum_boot'][i, iv, ig, :, jf], float),
            's': np.asarray(sim[q][i, iv, ig, jf, io], float),
            'sb': np.asarray(sim[f'{q}_boot'][i, iv, ig, :, jf][:, io], float), 'radii': sim['R_arcmin'][io],
            'n': int(sim['n'][i, iv, ig])}


##################################################################################
# tables

def data_tables(cfg: Dict, samples: Sequence[str], missing: List[str], ctx: Optional[Dict]) -> Dict:
    """Item 1: every (sample, selection, filter, route) of the data, with its matrix M and the stack vector; tau."""
    r_min = cfg['data']['r_min']
    D = {}          # (sample, sel, filter) -> {'st', 'routes'}
    rows, prof_rows, fit_rows, tau_rows = [], [], [], []
    Kd = {}         # (sample, filter) -> kSZ
    for s in samples:
        six = six_band_params(cfg, s)
        for filt in cfg['filters']:
            k = load_ksz(cfg, s, filt, missing)
            if k is not None:
                Kd[(s, filt['name'])] = k
            for sel in cfg['data']['selections']:
                st = load_stack(cfg, s, filt, sel, missing)
                if st is None:
                    continue
                what = f"{s}/{filt['name']}/{sel_label(sel)}"
                rt = routes(st, cfg, ctx, six, missing, what)
                D[(s, sel_label(sel), filt['name'])] = {'st': st, 'routes': rt}
                io = outer_bins(st['radii'], r_min)
                for name, r in rt.items():
                    M = r['M']
                    w = M.sum(axis=0)
                    val, err = float(w @ st['x']), float(np.sqrt(w @ st['C'] @ w))
                    row = {'sample': s, 'selection': sel_label(sel), 'filter': filt['name'], 'label': filt['label'],
                           'route': name, 'unit': r['unit'], 'r_hole_arcmin': st['r_hole'], 'n_valid_bins': st['n'],
                           'sum_outer': val, 'err_jk': err, 'snr': val / err if err > 0 else np.nan,
                           'beam_flag': beam_flag(cfg, filt['name'], name)}
                    if r['fit'] is not None:
                        f = r['fit']
                        o = f['outer_in_fit']
                        ef = float(np.sqrt(np.sum(f['cov_y'][np.ix_(o, o)])))
                        fit = {'beta': f['beta'], 'beta_lo': f['beta_lo'], 'beta_hi': f['beta_hi'],
                               'beta_interval': f['beta_interval'], 'free_at_grid_edge': f['free_at_grid_edge'],
                               'T_d': f['T_d'], 'n_bins_fit': f['n_bins_fit'], 'chi2': f['chi2'], 'dof': f['dof'],
                               'hartlap': f['hartlap']}
                        row.update(err_fisher=ef, **fit)
                        fit_rows.append({'sample': s, 'selection': sel_label(sel), 'filter': filt['name'],
                                         'route': name, **fit, 'n_patch': st['n_patch'], 'y_sum_outer': val,
                                         'err_jk': err, 'err_fisher': ef})
                    row.update(n_patch=st['n_patch'], stack_file=st['path'])
                    rows.append(row)
                    per = M @ st['x']
                    pe = np.sqrt(np.diag(M @ st['C'] @ M.T))
                    for i, R0 in enumerate(st['radii'][io]):
                        prof_rows.append({'sample': s, 'selection': sel_label(sel), 'filter': filt['name'],
                                          'route': name, 'R0_arcmin': R0, 'value': per[i], 'err_jk': pe[i]})
            # tau
            if k is not None:
                for sel in cfg['data']['selections']:
                    for conv in (cfg['ksz']['conventions'] if sel_label(sel) != FULL else ['catalogue_mean']):
                        i = ksz_set(k, sel, conv)
                        if i is None:
                            missing.append(f"{s}/{sel_label(sel)}: no kSZ set in tsz_hole_ksz.py's outputs (it "
                                           "stacks the full sample and the thirds): no tau for this selection")
                            continue
                        kv = ksz_vector(k, i, r_min)
                        w = kv['M'].sum(axis=0)
                        val = float(w @ kv['x'])
                        ej, eb = float(np.sqrt(w @ kv['C'] @ w)), float(np.sqrt(w @ kv['C_boot'] @ w))
                        tau_rows.append({'sample': s, 'selection': sel_label(sel), 'filter': filt['name'],
                                         'label': filt['label'], 'convention': conv, 'tau_sum_outer': val,
                                         'err_jk': ej, 'err_boot': eb, 'snr_jk': val / ej,
                                         'n_stacked': int(k['n_stacked'][i]), 'ksz_file': k['path']})
                        io = outer_bins(kv['radii'], r_min)
                        per = kv['M'] @ kv['x']
                        pe = np.sqrt(np.diag(kv['M'] @ kv['C'] @ kv['M'].T))
                        for j, R0 in enumerate(kv['radii'][io]):
                            prof_rows.append({'sample': s, 'selection': sel_label(sel), 'filter': filt['name'],
                                              'route': f'tau|{conv}', 'R0_arcmin': R0, 'value': per[j],
                                              'err_jk': pe[j]})
    return {'D': D, 'K': Kd, 'rows': rows, 'profiles': prof_rows, 'fits': fit_rows, 'tau': tau_rows}


def data_quantities(cfg: Dict, s: str, sl: str, dt: Dict) -> Dict[Tuple[str, str], Dict[str, Dict]]:
    """The data quantities of a (sample, selection): {(route, convention): {filter: {'x', 'C', 'M', 'st', 'q'}}} with q
    'y' (y maps and three-band fits), 'uK' (single bands) or 'tau' (C the jackknife block; C_boot the bootstrap's)."""
    r_min = cfg['data']['r_min']
    dq = {}
    for f in filter_names(cfg):
        d = dt['D'].get((s, sl, f))
        if d is not None:
            for rname, r in d['routes'].items():
                dq.setdefault((rname, ''), {})[f] = {'x': d['st']['x'], 'C': d['st']['C'], 'M': r['M'], 'st': d['st'],
                                                    'q': r['unit']}
        k = dt['K'].get((s, f))
        if k is not None:
            for conv in (cfg['ksz']['conventions'] if sl != FULL else ['catalogue_mean']):
                i = ksz_set(k, sel_key(sl), conv)
                if i is not None:
                    kv = ksz_vector(k, i, r_min)
                    dq.setdefault(('tau', conv), {})[f] = {'x': kv['x'], 'C': kv['C'], 'M': kv['M'],
                                                           'C_boot': kv['C_boot'], 'st': kv, 'q': 'tau'}
    return dq


def joint_context(cfg: Dict, s: str, sl: str, rname: str, conv: str, dt: Dict, joints: Dict,
                  missing: Optional[List[str]] = None) -> Optional[Dict]:
    """The joint jackknife of the three filters for one route: C, X (leave-one-out samples of the joint vector), x
    (the joint vector), n_patch, source, and wmat(filter, d) -> the route matrix of that filter on the joint vector
    (None if the joint vector lacks a map the route uses). tSZ: the --joint-jk file; tau: the kSZ files' samples
    aligned on patch id (ksz_joint). None if unavailable."""
    names = filter_names(cfg)
    if rname == 'tau':
        ks = {f: dt['K'].get((s, f)) for f in names}
        kj = ksz_joint(ks, names, sel_key(sl), conv, missing, f"{s}/{sl}/{conv}")
        if kj is None:
            return None
        sizes, C, X, x, n_patch, src = kj['sizes'], kj['C'], kj['X'], kj['x'], kj['n_patch'], \
            'kSZ jackknife samples aligned on patch id'

        def place(f, d):
            return d['M'] if d['M'].shape[1] == sizes[names.index(f)] else None
    else:
        J = joints.get(s)
        jj = None if J is None else J['sels'].get(sl)
        if jj is None:
            return None
        sizes, C, X, x, n_patch, src = jj['sizes'], jj['C'], jj['X'], np.concatenate(jj['profiles']), \
            jj['n_patch'], os.path.basename(J['path'])

        def place(f, d):
            e = embed(d['M'], d['st']['maps'], d['st']['n'], J['maps'])
            return e if e is not None and e.shape[1] == sizes[names.index(f)] else None
    off = np.concatenate([[0], np.cumsum(sizes)])

    def wmat(f: str, d: Dict) -> Optional[np.ndarray]:
        e = place(f, d)
        if e is None:
            return None
        i = names.index(f)
        W = np.zeros((e.shape[0], off[-1]))
        W[:, off[i]:off[i + 1]] = e
        return W
    return {'C': C, 'X': X, 'x': x, 'n_patch': n_patch, 'source': src, 'wmat': wmat, 'off': off}


def jk_ratio_error(X: np.ndarray, wa: np.ndarray, wb: np.ndarray) -> float:
    """Jackknife error of (wa x) / (wb x) computed directly from the leave-one-out samples X (rows)."""
    with np.errstate(divide='ignore', invalid='ignore'):
        Fi = (X @ wa) / (X @ wb)
    n = len(Fi)
    return float(np.sqrt((n - 1.) / n * np.sum((Fi - Fi.mean())**2))) if n > 1 else np.nan


def retained_tables(cfg: Dict, samples: Sequence[str], dt: Dict, joints: Dict, missing: List[str]) -> Dict:
    """Item 2: per route, the fraction (the central-hole v2 filter's sum over the v2 filter's) and the inner part (the
    v2 filter's sum minus the central-hole v2 filter's: what comes from inside the hole radius), sums and per bin,
    with the joint-jackknife errors (linearised and, for the fraction, a direct jackknife of the ratio). A
    disagreement between the joint vector and the stack files' sums is a failure (errors NaN, run fails)."""
    names = filter_names(cfg)
    v2 = v2_name(cfg)
    rows, bins, covs, failures = [], [], {}, []
    for s in samples:
        J = joints.get(s)
        for sel in cfg['data']['selections']:
            sl = sel_label(sel)
            if J is not None and sl in J['sels']:
                covs[f'tsz|{s}|{sl}'] = J['sels'][sl]['C']
            dq = data_quantities(cfg, s, sl, dt)
            if not any(v2 in per and any(h in per for h in names[1:]) for per in dq.values()):
                continue
            for (rname, conv), per in dq.items():
                if v2 not in per:
                    continue
                jc = joint_context(cfg, s, sl, rname, conv, dt, joints, missing)
                if rname == 'tau':
                    if jc is None:
                        missing.append(f"{s}/{sl}/{conv}: no joint kSZ jackknife: tau fraction errors 'if independent' "
                                       "only")
                    else:
                        covs[f'ksz_uK2|{s}|{sl}|{conv}'] = jc['C']
                for h in names[1:]:
                    if h in per:
                        rows.append(retained_row(cfg, s, sl, h, rname, conv, per[v2], per[h], jc, bins, failures))
    return {'rows': rows, 'bins': bins, 'covs': covs, 'failures': failures}


def retained_row(cfg: Dict, s: str, sl: str, h: str, rname: str, conv: str, dv: Dict, dh: Dict, jc: Optional[Dict],
                 bins: List[Dict], failures: List[str]) -> Dict:
    """One retained-fraction row and its per-bin rows (appended to bins). Errors 'if independent' from each filter's
    own covariance; joint errors (linearised; direct jackknife of the ratio) where the joint jackknife covers the
    route and its sums equal the stack files' to joint_jk.profile_rtol (else a failure)."""
    r_min = cfg['data']['r_min']
    tol = float(cfg['joint_jk']['profile_rtol'])
    v2 = v2_name(cfg)
    wv, wh = dv['M'].sum(axis=0), dh['M'].sum(axis=0)
    A, B = float(wh @ dh['x']), float(wv @ dv['x'])
    vA, vB = float(wh @ dh['C'] @ wh), float(wv @ dv['C'] @ wv)
    F = A / B
    snr_B = B / np.sqrt(vB) if vB > 0 else np.nan
    row = {'sample': s, 'selection': sl, 'filter': h, 'route': rname, 'convention': conv,
           'sum_hole': A, 'sum_hole_err': float(np.sqrt(vA)), 'sum_v2': B, 'sum_v2_err': float(np.sqrt(vB)),
           'snr_sum_v2': snr_B,
           'low_snr_flag': 'v2-filter sum |S/N| < 3: fraction not meaningful' if not abs(snr_B) >= 3 else '',
           'fraction': F, 'fraction_err_joint': np.nan, 'fraction_err_jk_direct': np.nan,
           'fraction_err_if_independent': float(np.sqrt(vA / B**2 + F**2 * vB / B**2)),
           'inner_v2_minus_hole': B - A, 'inner_err_joint': np.nan,
           'inner_err_if_independent': float(np.sqrt(vA + vB)), 'n_patch_joint': None, 'joint_source': '',
           'check_sum_joint_vs_stack': np.nan, 'beam_flag': beam_flag(cfg, h, rname)}
    Wv = Wh = None
    if jc is not None:
        Wv, Wh = jc['wmat'](v2, dv), jc['wmat'](h, dh)
    ok = Wv is not None and Wh is not None
    if ok:
        wvj, whj = Wv.sum(axis=0), Wh.sum(axis=0)
        dev = max(abs(float(whj @ jc['x']) - A) / max(abs(A), np.sqrt(vA)),
                  abs(float(wvj @ jc['x']) - B) / max(abs(B), np.sqrt(vB)))
        row['check_sum_joint_vs_stack'] = dev
        if not dev <= tol:
            failures.append(f"{s}/{sl}/{h}/{rname} {conv}: the joint jackknife's sums differ from the stack files' by "
                            f"{dev:.2e} (relative): joint errors set to NaN")
            row['joint_source'] = 'MISMATCH: not used'
            ok = False
    if ok:
        C = jc['C']
        g = (whj - F * wvj) / B
        dd = wvj - whj
        row.update(fraction_err_joint=float(np.sqrt(max(g @ C @ g, 0.))),
                   fraction_err_jk_direct=jk_ratio_error(jc['X'], whj, wvj),
                   inner_err_joint=float(np.sqrt(max(dd @ C @ dd, 0.))), n_patch_joint=jc['n_patch'],
                   joint_source=jc['source'])
    pv, ph = dv['M'] @ dv['x'], dh['M'] @ dh['x']
    ev = np.sqrt(np.diag(dv['M'] @ dv['C'] @ dv['M'].T))
    r0v = dv['st']['radii'][outer_bins(dv['st']['radii'], r_min)]
    r0h = dh['st']['radii'][outer_bins(dh['st']['radii'], r_min)]
    if len(r0v) != len(r0h) or not np.allclose(r0v, r0h, rtol=1e-9):
        raise ValueError(f"{s}/{sl}/{h}: outer radii {r0h} differ from the v2 filter's {r0v}")
    for b in range(len(pv)):
        e = ei = np.nan
        if ok:
            g = (Wh[b] - (ph[b] / pv[b]) * Wv[b]) / pv[b]
            e = float(np.sqrt(max(g @ jc['C'] @ g, 0.)))
            dd = Wv[b] - Wh[b]
            ei = float(np.sqrt(max(dd @ jc['C'] @ dd, 0.)))
        bins.append({'sample': s, 'selection': sl, 'filter': h, 'route': rname, 'convention': conv,
                     'R0_arcmin': r0v[b], 'fraction': ph[b] / pv[b], 'fraction_err_joint': e,
                     'inner_v2_minus_hole': pv[b] - ph[b], 'inner_err_joint': ei,
                     'low_snr_flag': 'v2-filter bin |S/N| < 3' if not abs(pv[b] / ev[b]) >= 3 else ''})
    return row


def block_diag_of(C: np.ndarray, off: np.ndarray) -> np.ndarray:
    """C with the blocks between filters set to zero."""
    out = np.zeros_like(C)
    for a, b in zip(off[:-1], off[1:]):
        out[a:b, a:b] = C[a:b, a:b]
    return out


def sim_tables(cfg: Dict, samples: Sequence[str], sdir: str, missing: List[str]) -> Dict:
    """Item 3: per target, sim, variant, group and filter the y and tau sums with bootstrap errors, the fraction (the
    central-hole v2 filter over the v2 filter) and the inner part (v2 filter minus central-hole v2 filter) from the
    shared bootstrap, at any S/N (the summary's NaN-gated ratios are not read), and the calibrated flag."""
    r_min = cfg['data']['r_min']
    sims, rows, bins = {}, [], []
    for s in samples:
        if s not in cfg['sims']['sample_target']:
            missing.append(f"{s}: no sims.sample_target entry: no simulation comparison")
    targets = sorted({cfg['sims']['sample_target'][s] for s in samples if s in cfg['sims']['sample_target']})
    fl = cfg['filters']
    for t in targets:
        sim = load_sim_summary(cfg, t, sdir, missing)
        if sim is None:
            continue
        sims[t] = sim
        jf = {f['name']: sim['filters'].index(f['sim']) for f in fl if f['sim'] in sim['filters']}
        if len(jf) != len(fl):
            missing.append(f"simulations {t}: filters {[f['sim'] for f in fl]} not all in {sim['filters']}")
        iv2 = jf.get(v2_name(cfg))
        io = outer_bins(sim['R_arcmin'], r_min)
        for i, lab in enumerate(sim['sims']):
            for iv, v in enumerate(sim['variants']):
                cal = calibrated_flag(sim, lab, v)
                for ig, g in enumerate(sim['groups']):
                    if int(sim['n'][i, iv, ig]) < 2:
                        continue
                    for f in fl:
                        if f['name'] not in jf:
                            continue
                        j = jf[f['name']]
                        row = {'target': t, 'sim': lab, 'variant': v, 'group': g, 'filter': f['name'],
                               'calibrated': cal, 'n': int(sim['n'][i, iv, ig])}
                        for q in ('y', 'tau'):
                            S = float(sim[f'{q}_sum'][i, iv, ig, j])
                            Sb = np.asarray(sim[f'{q}_sum_boot'][i, iv, ig, :, j], float)
                            row[f'{q}_sum'] = S
                            row[f'{q}_sum_err'] = std_finite(Sb)
                            if iv2 is not None and j != iv2:
                                S2 = float(sim[f'{q}_sum'][i, iv, ig, iv2])
                                S2b = np.asarray(sim[f'{q}_sum_boot'][i, iv, ig, :, iv2], float)
                                with np.errstate(divide='ignore', invalid='ignore'):
                                    row[f'{q}_fraction'] = S / S2
                                    row[f'{q}_fraction_err'] = std_finite(Sb / S2b)
                                    row[f'{q}_snr_sum_v2'] = S2 / std_finite(S2b)
                                row[f'{q}_inner_v2_minus_hole'] = S2 - S
                                row[f'{q}_inner_err'] = std_finite(S2b - Sb)
                        rows.append(row)
                        if iv2 is None or j == iv2:
                            continue
                        for q in ('y', 'tau'):
                            p = np.asarray(sim[q][i, iv, ig, j, io], float)
                            p2 = np.asarray(sim[q][i, iv, ig, iv2, io], float)
                            pb = np.asarray(sim[f'{q}_boot'][i, iv, ig, :, j][:, io], float)
                            p2b = np.asarray(sim[f'{q}_boot'][i, iv, ig, :, iv2][:, io], float)
                            with np.errstate(divide='ignore', invalid='ignore'):
                                fr, fb = p / p2, pb / p2b
                            for b, R0 in enumerate(sim['R_arcmin'][io]):
                                bins.append({'target': t, 'sim': lab, 'variant': v, 'group': g, 'filter': f['name'],
                                             'quantity': q, 'R0_arcmin': R0, 'fraction': fr[b],
                                             'fraction_err': std_finite(fb[:, b]),
                                             'inner_v2_minus_hole': p2[b] - p[b],
                                             'inner_err': std_finite(p2b[:, b] - pb[:, b]), 'calibrated': cal})
    return {'sims': sims, 'rows': rows, 'bins': bins}


def beam_flag(cfg: Dict, filt: Optional[str], route: str) -> str:
    """The beam caveat (config beam_caveat) on a three-band (L1*) route of a central-hole v2 filter (filt None: a row
    holding every filter, flagged for any L1* route)."""
    if not str(route).startswith('L1') or (filt is not None and not TS.is_hole_filter(filt)):
        return ''
    return str(cfg.get('beam_caveat', '')).strip()


def parse_flag(v) -> object:
    """'1'/'True' -> True, '0'/'False' -> False, anything else -> ''."""
    v = str(v).strip()
    return True if v in ('1', 'True', 'true') else (False if v in ('0', 'False', 'false') else '')


class LensingFlags:
    """The lensing verdict of a (sample, simulation, variant): lensing_consistent from the existing comparison's
    rows.csv ('consistent', decision S61; map lensing.rows_map, the variant's tail pair), empty for variants without a
    tail pair; for HOD variants the fitted offset, its PTE and calibrated flag from the hod_fit records, and for the
    unfitted HOD variants the lensing chi2 of the summary's hod_check table."""

    def __init__(self, cfg: Dict, sdir: str):
        self.cfg, self.sdir = cfg, sdir
        self.rows, self.hod, self.check = {}, {}, {}
        p = fmt(cfg['mass_tail']['rows'], tsz_root=tsz_root(cfg))
        if os.path.isfile(p):
            for r in read_csv(p):
                self.rows[(r['sample'], r['map'], r['sim'], r['variant'], r['fit'])] = r

    def _hod_fit(self, s: str, lab: str) -> Dict:
        if (s, lab) not in self.hod:
            p = fmt((self.cfg.get('lensing') or {}).get('hod_fit', ''), tsz_root=tsz_root(self.cfg), sample=s, sim=lab)
            d = {}
            if p and os.path.isfile(p):
                with open(p) as f:
                    d = json.load(f).get('fits', {})
            self.hod[(s, lab)] = d
        return self.hod[(s, lab)]

    def _hod_check(self, t: str) -> Dict:
        if t not in self.check:
            p = os.path.join(self.sdir, f'summary_{t}_hod_check.csv')
            self.check[t] = {(r['sample'], r['sim'], r['variant']): r for r in read_csv(p)} if os.path.isfile(p) else {}
        return self.check[t]

    def get(self, s: str, t: str, lab: str, short: str) -> Dict:
        out = {'lensing_consistent': '', 'hod_offset_dex': '', 'hod_lensing_pte': '', 'hod_calibrated': '',
               'hod_chi2_lensing': ''}
        pair = self.cfg['sims']['tail_pairs'].get(short)
        if pair:
            r = self.rows.get((s, (self.cfg.get('lensing') or {}).get('rows_map', 'nilc-fid'), lab, pair[0], pair[1]))
            if r is not None:
                out['lensing_consistent'] = parse_flag(r.get('consistent', ''))
        elif short.startswith('hod'):
            fr = self._hod_fit(s, lab).get(short)
            if fr:
                out.update(hod_offset_dex=fr.get('delta_used', fr.get('delta_best')), hod_lensing_pte=fr.get('pte'),
                           hod_calibrated=fr.get('calibrated'))
            hc = self._hod_check(t).get((s, lab, short))
            if hc:
                out['hod_chi2_lensing'] = hc.get('chi2_lensing', '')
        return out


def ratio_tables(cfg: Dict, samples: Sequence[str], dt: Dict, sims: Dict, joints: Dict, missing: List[str],
                 flags: Optional['LensingFlags'] = None) -> Dict:
    """Item 4: data over simulation per sample, selection, filter, route and variant (sums and per bin), and the
    headline: the three filters side by side, the differences of the ratios (central-hole v2 filter minus v2 filter)
    and data over simulation of the inner part (v2 filter minus central-hole v2 filter)."""
    r_min = cfg['data']['r_min']
    names = filter_names(cfg)
    v2 = v2_name(cfg)
    hc = cfg['headline']
    rows, brows, head = [], [], []
    left_out = []
    for s in samples:
        t = cfg['sims']['sample_target'].get(s)
        sim = sims.get(t)
        if sim is None:
            continue
        sot = target_samples(cfg, t)
        jf = {f['name']: sim['filters'].index(f['sim']) for f in cfg['filters'] if f['sim'] in sim['filters']}
        for sel in cfg['data']['selections']:
            sl = sel_label(sel)
            if sl not in sim['groups']:
                missing.append(f"{s}/{sl}: no simulated group of that name in {sim['path']}: data only")
                continue
            ig = sim['groups'].index(sl)
            dq = {k: v for k, v in data_quantities(cfg, s, sl, dt).items()
                  if next(iter(v.values()))['q'] in ('y', 'tau')}
            for i, lab in enumerate(sim['sims']):
                for v, short in sample_variants(sim, s, sot):
                    iv = sim['variants'].index(v)
                    cal = calibrated_flag(sim, lab, v)
                    lf = flags.get(s, t, lab, short) if flags is not None else {'lensing_consistent': ''}
                    for (rname, conv), per in dq.items():
                        res = {}
                        for f, d in per.items():
                            if f not in jf:
                                continue
                            ss = sim_slices(sim, i, iv, ig, jf[f], d['q'], r_min)
                            if ss is None:
                                continue
                            dr = d['st']['radii'][outer_bins(d['st']['radii'], r_min)]
                            if len(dr) != len(ss['radii']) or not np.allclose(dr, ss['radii'], rtol=1e-6):
                                raise ValueError(f"{s}/{f}: data radii {dr} != simulated {ss['radii']}")
                            w = d['M'].sum(axis=0)
                            Dv, varD = float(w @ d['x']), float(w @ d['C'] @ w)
                            rr = sum_ratio(Dv, varD, ss['S'], ss['Sb'])
                            row = {'sample': s, 'selection': sl, 'filter': f, 'route': rname, 'convention': conv,
                                   'sim': lab, 'variant': short, 'variant_full': v, 'calibrated': cal,
                                   'data_sum': Dv, 'data_err': float(np.sqrt(varD)), 'sim_sum': ss['S'],
                                   'sim_err': std_finite(ss['Sb']), 'ratio': rr['value'], 'err_data': rr['err_data'],
                                   'err_sim': rr['err_sim'], 'err': rr['err'], 'n_halo': ss['n'], **lf,
                                   'beam_flag': beam_flag(cfg, f, rname)}
                            if d['q'] == 'tau':
                                eb = float(np.sqrt(w @ d['C_boot'] @ w)) / abs(ss['S'])
                                row.update(err_data_boot=eb, err_with_data_boot=float(np.hypot(eb, rr['err_sim'])))
                            low = not abs(Dv) / np.sqrt(varD) >= 3 if varD > 0 else True
                            low_s = not abs(ss['S']) / row['sim_err'] >= 3 if row['sim_err'] > 0 else True
                            row['low_snr_flag'] = '; '.join(x for x, c in (('data |sum|/sigma < 3', low),
                                                                           ('simulation |sum|/sigma < 3', low_s)) if c)
                            rows.append(row)
                            res[f] = (Dv, ss, d)
                            pa_ = PD.per_aperture(d['M'] @ d['x'], d['M'] @ d['C'] @ d['M'].T, ss['s'], ss['sb'])
                            for b, R0 in enumerate(dr):
                                brows.append({'sample': s, 'selection': sl, 'filter': f, 'route': rname,
                                              'convention': conv, 'sim': lab, 'variant': short, 'calibrated': cal,
                                              'R0_arcmin': R0, 'ratio': pa_['ratio'][b], 'err_data': pa_['err_data'][b],
                                              'err_sim': pa_['err_sim'][b],
                                              'err': float(np.hypot(pa_['err_data'][b], pa_['err_sim'][b]))})
                        # headline
                        hv = hc.get('variants', 'all')
                        if not (any(lab.startswith(p + '_') for p in hc['sims']) and
                                (hv in (None, 'all') or short in hv)):
                            continue
                        if v2 not in res:
                            continue
                        if hc.get('require_calibrated', False) and cal != 'True':
                            left_out.append(f"{s} {sl} {lab} {short}: calibrated = {cal!r}, left out of the headline")
                            continue
                        h = {'sample': s, 'selection': sl, 'route': rname, 'convention': conv, 'sim': lab,
                             'variant': short, 'calibrated': cal, **lf, 'beam_flag': beam_flag(cfg, None, rname)}
                        jc = joint_context(cfg, s, sl, rname, conv, dt, joints)
                        for f in names:
                            tag = 'v2' if f == v2 else f.replace('DSigma_lensing_', '')
                            if f not in res:
                                h[f'ratio_{tag}'] = None
                                continue
                            Df, ssf, df = res[f]
                            rr = sum_ratio(Df, float(df['M'].sum(0) @ df['C'] @ df['M'].sum(0)), ssf['S'], ssf['Sb'])
                            h[f'ratio_{tag}'], h[f'err_{tag}'] = rr['value'], rr['err']
                            if f != v2:
                                h.update(headline_terms(tag, res[v2], res[f], v2, f, jc))
                        head.append(h)
    missing += sorted(set(left_out))
    return {'rows': rows, 'bins': brows, 'headline': head}


def headline_variants_table(cfg: Dict, head: List[Dict]) -> List[Dict]:
    """The compact per-sample table: rows = (sample, simulation, variant), columns = data over simulation of the three
    filters (with errors) for one route per block (headline.compact_routes; tau in headline.compact_convention), the
    headline selection (headline.compact_selection) only."""
    hc = cfg['headline']
    routes_ = hc.get('compact_routes', ['y:nilc-fid', 'tau'])
    conv_t = hc.get('compact_convention', 'catalogue_mean')
    sel = hc.get('compact_selection', FULL)
    tags = ['v2'] + [f['name'].replace('DSigma_lensing_', '') for f in cfg['filters'][1:]]
    out = {}
    for h in head:
        if h['selection'] != sel or h['route'] not in routes_ or (h['route'] == 'tau' and h['convention'] != conv_t):
            continue
        k = (h['sample'], h['sim'], h['variant'])
        row = out.setdefault(k, {'sample': k[0], 'sim': k[1], 'variant': k[2], 'calibrated': h['calibrated'],
                                 'lensing_consistent': h.get('lensing_consistent', ''),
                                 'hod_offset_dex': h.get('hod_offset_dex', ''),
                                 'hod_lensing_pte': h.get('hod_lensing_pte', '')})
        for tg in tags:
            row[f"{h['route']} {tg}"] = h.get(f'ratio_{tg}')
            row[f"{h['route']} {tg} err"] = h.get(f'err_{tg}')
    rows = list(out.values())
    for r in rows:   # every column in every row (the blocks of absent routes left empty)
        for rt_ in routes_:
            for tg in tags:
                r.setdefault(f"{rt_} {tg}", None)
                r.setdefault(f"{rt_} {tg} err", None)
    return rows


def retained_vs_sims_table(cfg: Dict, ret: Dict, st: Dict, flags: Optional['LensingFlags'] = None) -> List[Dict]:
    """retained_data_vs_sims: per sample, selection, route and central-hole v2 filter, the data's fraction (its sum over
    the v2 filter's) with the joint-jackknife error next to each simulated variant's fraction with its bootstrap error,
    and the difference in sigma (the two errors in quadrature). y routes are compared with the simulated y, tau with
    the simulated tau; the single bands have no simulated counterpart."""
    out = []
    for d in ret['rows']:
        q = 'tau' if d['route'] == 'tau' else ('y' if d['route'].startswith(('y:', 'L1')) else None)
        t = cfg['sims']['sample_target'].get(d['sample'])
        sim = st['sims'].get(t)
        if q is None or sim is None:
            continue
        own = {v: sh for v, sh in sample_variants(sim, d['sample'], target_samples(cfg, t))}
        for r in st['rows']:
            if r['target'] != t or r['group'] != d['selection'] or r['filter'] != d['filter'] or r['variant'] not in own:
                continue
            fs, es = r.get(f'{q}_fraction'), r.get(f'{q}_fraction_err')
            if fs is None:
                continue
            ed = d['fraction_err_joint']
            with np.errstate(invalid='ignore', divide='ignore'):
                nsig = (d['fraction'] - fs) / np.hypot(ed, es)
            lf = flags.get(d['sample'], t, r['sim'], own[r['variant']]) if flags is not None else {}
            out.append({'sample': d['sample'], 'selection': d['selection'], 'filter': d['filter'], 'route': d['route'],
                        'convention': d['convention'], 'data_fraction': d['fraction'], 'data_fraction_err_joint': ed,
                        'data_low_snr_flag': d['low_snr_flag'], 'sim': r['sim'], 'variant': own[r['variant']],
                        'calibrated': r['calibrated'], 'lensing_consistent': lf.get('lensing_consistent', ''),
                        'sim_fraction': fs, 'sim_fraction_err': es, 'diff_sigma': float(nsig),
                        'beam_flag': d.get('beam_flag', '')})
    return out


def headline_terms(tag: str, rv: Tuple, rh: Tuple, v2: str, f: str, jc: Optional[Dict]) -> Dict:
    """For a central-hole v2 filter f against the v2 filter: the difference of the ratios (D_f / S_f - D_v / S_v) and
    data over simulation of the inner part ((D_v - D_f) / (S_v - S_f)); data errors from the joint jackknife (NaN
    without it), simulation errors from the shared bootstrap (paired draws)."""
    D2, ss2, d2 = rv
    Df, ssf, df = rh
    S2, Sf, S2b, Sfb = ss2['S'], ssf['S'], ss2['Sb'], ssf['Sb']
    with np.errstate(divide='ignore', invalid='ignore'):
        diff = Df / Sf - D2 / S2
        e_sim = std_finite(Df / Sfb - D2 / S2b)
        inner = (D2 - Df) / (S2 - Sf)
        e_sim_in = std_finite((D2 - Df) / (S2b - Sfb))
    e_dat = e_dat_in = np.nan
    if jc is not None:
        Wv, Wh = jc['wmat'](v2, d2), jc['wmat'](f, df)
        if Wv is not None and Wh is not None:
            w = Wh.sum(0) / Sf - Wv.sum(0) / S2
            e_dat = float(np.sqrt(max(w @ jc['C'] @ w, 0.)))
            w = (Wv.sum(0) - Wh.sum(0)) / (S2 - Sf)
            e_dat_in = float(np.sqrt(max(w @ jc['C'] @ w, 0.)))
    return {f'diff_{tag}_minus_v2': float(diff), f'diff_{tag}_err': float(np.hypot(e_dat, e_sim)),
            f'diff_{tag}_err_data': e_dat, f'diff_{tag}_err_sim': e_sim,
            f'inner_{tag}_data': D2 - Df, f'inner_{tag}_sim': S2 - Sf, f'inner_{tag}_ratio': float(inner),
            f'inner_{tag}_err': float(np.hypot(e_dat_in, e_sim_in)), f'inner_{tag}_err_data': e_dat_in,
            f'inner_{tag}_err_sim': e_sim_in}


##################################################################################
# checks

def check_row(name: str, sample: str, item: str, value, reference, tol, ok: Optional[bool], note: str = '',
              status: Optional[str] = None) -> Dict:
    """A checks-table row: status pass / FAIL (enforced), SKIPPED (input absent) or the given status (e.g. REPORTED
    for a comparison that is reported, not enforced)."""
    return {'check': name, 'sample': sample, 'item': item, 'value': value, 'reference': reference, 'tolerance': tol,
            'status': status or ('SKIPPED' if ok is None else ('pass' if ok else 'FAIL')), 'note': note}


def check_pilot(cfg: Dict, dt: Dict) -> List[Dict]:
    """The quoted LRG bin 1 sums (sum, error) to their quoted precision."""
    out = []
    for s, per in (cfg['checks'].get('pilot') or {}).items():
        for f, items in per.items():
            for what, (qv, qe) in items.items():
                rname = f'y:{what}' if what in cfg['data']['ymaps'] else f'T:{what}'
                r = next((x for x in dt['rows'] if x['sample'] == s and x['selection'] == FULL and x['filter'] == f
                          and x['route'] == rname), None)
                for lab, got, q in (('sum', None if r is None else r['sum_outer'], qv),
                                    ('err', None if r is None else r['err_jk'], qe)):
                    v, tol = quoted(q)
                    if got is None:
                        out.append(check_row('pilot', s, f'{f} {what} {lab}', None, v, tol, None, 'data missing'))
                        continue
                    out.append(check_row('pilot', s, f'{f} {what} {lab}', got, v, tol,
                                         abs(got - v) <= tol * (1 + 1e-9)))
    return out


def check_act_refit(cfg: Dict, dt: Dict, samples: Sequence[str]) -> List[Dict]:
    """The v2 filter's three-band y per bin (full sample) against planck_dust/act_refit_{sample}.csv (6 digits)."""
    out = []
    v2 = v2_name(cfg)
    cases = {'L1free': f"free beta, T_d = {cfg['sed']['free_td']:g} K", 'L1six': 'fixed best (six-band)'}
    for s in samples:
        p = fmt(cfg['sed']['act_refit'], tsz_root=tsz_root(cfg), sample=s)
        d = dt['D'].get((s, FULL, v2))
        if d is None or not os.path.isfile(p):
            out.append(check_row('act_refit', s, 'v2 three-band y', None, p, None, None, 'input missing'))
            continue
        ref = read_csv(p)
        for k, case in cases.items():
            if k not in d['routes']:
                continue
            f = d['routes'][k]['fit']
            rr = [r for r in ref if r['case'] == case]
            if len(rr) != len(f['y']):
                out.append(check_row('act_refit', s, k, None, case, None, None, 'case not in the reference'))
                continue
            yref = np.array([float(r['y']) for r in rr])
            dev = float(np.max(np.abs(f['y'] - yref)) / np.max(np.abs(yref)))
            db = abs(f['beta'] - float(rr[0]['beta']))
            out.append(check_row('act_refit', s, f'{k} y per bin', dev, case, 2e-5, dev <= 2e-5,
                                 'max |diff| / max |y|, the reference has 6 digits'))
            out.append(check_row('act_refit', s, f'{k} beta', f['beta'], float(rr[0]['beta']), 1e-4, db <= 1e-4))
    return out


def check_ksz_joint(cfg: Dict, dt: Dict, samples: Sequence[str]) -> List[Dict]:
    """Our joint kSZ jackknife of the full sample against joint_filters_full.npz."""
    out = []
    names = filter_names(cfg)
    for s in samples:
        p = fmt(cfg['ksz']['joint'], tsz_root=tsz_root(cfg), sample=s)
        ks = {f: dt['K'].get((s, f)) for f in names}
        kj = ksz_joint(ks, names, None, 'catalogue_mean')
        if kj is None or not os.path.isfile(p):
            out.append(check_row('ksz_joint', s, 'full', None, p, None, None, 'input missing'))
            continue
        with np.load(p) as f:
            ref = f['cov_jk_uK2']
        if ref.shape != kj['C'].shape:
            out.append(check_row('ksz_joint', s, 'full', str(kj['C'].shape), str(ref.shape), None, False, 'shape'))
            continue
        dev = float(np.max(np.abs(kj['C'] - ref)) / np.max(np.diag(ref)))
        out.append(check_row('ksz_joint', s, 'full cov_jk', dev, os.path.realpath(p), 1e-10, dev <= 1e-10))
    return out


def check_sim_vs_tail(cfg: Dict, sims: Dict) -> List[Dict]:
    """The hole summary's v2-filter y and tau sums against the tail stacks (full sample and thirds)."""
    out = []
    v2 = next(f['sim'] for f in cfg['filters'] if f['name'] == v2_name(cfg))
    rtol = float(cfg['sims']['tail_rtol'])
    pairs = cfg['sims']['tail_pairs']
    r_min = cfg['data']['r_min']
    for t, sim in sims.items():
        sot = target_samples(cfg, t)
        if v2 not in sim['filters']:
            continue
        j = sim['filters'].index(v2)
        for i, lab in enumerate(sim['sims']):
            p = fmt(cfg['sims']['tail_stacks'], tsz_root=tsz_root(cfg), target=t, sim=lab)
            if not os.path.isfile(p):
                out.append(check_row('sim_vs_tail', t, lab, None, p, rtol, None, 'tail stack missing'))
                continue
            with np.load(p, allow_pickle=False) as f:
                T = {k: f[k] for k in ('variants', 'fits', 'selections', 'y', 'tau', 'R_arcmin')}
            tv, tf, tsel = ([str(x) for x in T[k]] for k in ('variants', 'fits', 'selections'))
            ib = outer_bins(T['R_arcmin'], r_min)
            n_ok = n_bad = 0
            worst = 0.
            bad = []
            for v in sim['variants']:
                smp = next((x for x in sot if len(sot) > 1 and v.endswith(f'_{x}')), None)
                short = v[:-len(f'_{smp}')] if smp else v
                if short not in pairs:
                    continue
                vv, ff = pairs[short]
                if ff != 'paper' and smp:
                    ff = f'{ff}_{smp}'
                if vv not in tv or ff not in tf:
                    continue
                iv, jv, ivt = sim['variants'].index(v), tf.index(ff), tv.index(vv)
                for ig, g in enumerate(sim['groups']):
                    if g not in tsel or int(sim['n'][i, iv, ig]) < 2:
                        continue
                    ks = tsel.index(g)
                    for q in ('y', 'tau'):
                        a = float(sim[f'{q}_sum'][i, iv, ig, j])
                        b = float(T[q][ivt, jv, ks, ib].sum())
                        if not (np.isfinite(a) and np.isfinite(b)):
                            continue
                        dev = abs(a / b - 1)
                        worst = max(worst, dev)
                        if dev <= rtol:
                            n_ok += 1
                        else:
                            n_bad += 1
                            bad.append(f"{v}/{g}/{q}: {dev:.2e}")
            out.append(check_row('sim_vs_tail', t, lab, worst, os.path.realpath(p), rtol,
                                 (n_bad == 0) if n_ok + n_bad else None,
                                 f"{n_ok} equal, {n_bad} differ" + (f" ({'; '.join(bad[:6])})" if bad else '')))
    return out


def check_mass_tail(cfg: Dict, ratios: Dict, production: bool, sims: Optional[Dict] = None,
                    samples: Optional[Sequence[str]] = None, dt: Optional[Dict] = None,
                    missing: Optional[List[str]] = None) -> List[Dict]:
    """The v2-filter data-over-simulation y and tau ratios (full sample) against mass_tail/summary/rows.csv.

    Expected comparisons: y and tau of each rows.csv row of the samples run, the y maps, the simulations loaded and
    the summary variants with a tail counterpart (sims.tail_pairs). A comparison whose counterpart cannot be formed
    because a DATA input is missing (the v2-filter tSZ stack or the kSZ output of the sample) is MISSING: listed in
    missing (with the reason) and counted in the coverage row, not a FAIL. FAIL: a value mismatch beyond
    mass_tail.rtol, a comparison missing without a missing data input, or zero matched on a production summary."""
    p = fmt(cfg['mass_tail']['rows'], tsz_root=tsz_root(cfg))
    if not production:
        msg = ("SKIPPED: no production simulation summary (its index.json is missing, or the folder is a smoke/override "
               "one); the reproduction of "
               f"{p} runs only on {fmt(cfg['sims']['summary_dir'], tsz_root=tsz_root(cfg))}")
        print('\n' + '!' * 100 + f"\n[hole_compare] {msg}\n" + '!' * 100 + '\n')
        return [check_row('mass_tail', '', 'all', None, p, cfg['mass_tail']['rtol'], None, msg)]
    if not os.path.isfile(p):
        return [check_row('mass_tail', '', 'all', None, p, None, False, 'rows.csv missing on a production run')]
    pairs = cfg['sims']['tail_pairs']
    inv = {tuple(v): k for k, v in pairs.items()}
    v2 = v2_name(cfg)
    rtol = float(cfg['mass_tail']['rtol'])
    samples = list(samples or cfg['samples'])
    sims = sims or {}
    missing = [] if missing is None else missing
    by = {}
    for r in ratios['rows']:
        if r['filter'] == v2 and r['selection'] == FULL:
            by[(r['sample'], r['route'], r['convention'], r['sim'], r['variant'])] = r

    def data_reason(s: str, q: str) -> str:
        if dt is None:
            return ''
        if q == 'y' and (s, FULL, v2) not in dt['D']:
            return f"{s}: no v2-filter tSZ stack (full sample)"
        if q == 'tau' and (s, v2) not in dt['K']:
            return f"{s}: no kSZ output of the v2 filter (tsz_hole_ksz.py)"
        return ''
    expected = []
    for rr in read_csv(p):
        s, m, lab = rr['sample'], rr['map'], rr['sim']
        short = inv.get((rr['variant'], rr['fit']))
        t = cfg['sims']['sample_target'].get(s)
        if s not in samples or m not in cfg['data']['ymaps'] or short is None or t not in sims:
            continue
        sim = sims[t]
        names = {sh for _, sh in sample_variants(sim, s, target_samples(cfg, t))}
        if lab in sim['sims'] and short in names:
            expected.append((s, m, lab, short, rr))
    out, n_match, n_miss, n_exp = [], 0, {}, 0
    for s, m, lab, short, rr in expected:
        for q, key, refv in (('y', (s, f'y:{m}', '', lab, short), rr['y_ratio']),
                             ('tau', (s, 'tau', 'catalogue_mean', lab, short), rr['tau_ratio'])):
            n_exp += 1
            r = by.get(key)
            if r is None:
                why = data_reason(s, q)
                if why:
                    n_miss[why] = n_miss.get(why, 0) + 1
                else:
                    out.append(check_row('mass_tail', s, f"y:{m} {lab} {short} {q}", None, refv, rtol, False,
                                         'no ratio of ours, and no missing data input explains it'))
                continue
            n_match += 1
            out.append(check_row('mass_tail', s, f"y:{m} {lab} {short} {q}", r['ratio'], float(refv), rtol,
                                 abs(r['ratio'] / float(refv) - 1) <= rtol))
    for why, k in n_miss.items():
        missing.append(f"mass_tail reproduction: {k} comparisons not formable ({why}); MISSING, not FAIL")
    n_m = sum(n_miss.values())
    out.insert(0, check_row('mass_tail', '', 'coverage: matched of expected comparisons (y and tau)', n_match, n_exp,
                            None, n_match > 0 and n_match + n_m == n_exp and not any(c['status'] == 'FAIL' and
                                                                                   'no ratio' in c['note'] for c in out),
                            f"{n_match} matched, {n_m} MISSING for a missing data input (missing.md), "
                            f"{n_exp - n_match - n_m} unexplained"))
    return out


##################################################################################
# point source

def point_source_table(cfg: Dict, log=print) -> Tuple[List[Dict], List[Dict]]:
    """Item 6 (module docstring, POINT SOURCE). Returns (rows per dec, fwhm and bin; agreement rows)."""
    import thumbstack as THS
    from pixell import enmap, utils as putils
    from dsigma_lensing import gaussian_lensing_bin_profile
    from dsigma_lensing_hole import gaussian_lensing_hole_bin_profile
    pc = cfg['point_source']
    names = filter_names(cfg)
    ts = THS.ThumbStack.__new__(THS.ThumbStack)
    ts.resCutoutArcmin, ts.projCutout, ts.rApMaxArcmin = 0.25, 'cea', 6.
    ts.RApArcmin = np.linspace(1., 6., 9)
    ts.filterTypes = names
    ts.cmbHit = None
    ts.loadDSigmaLensingWeights()
    ts.loadDSigmaLensingHoleWeights()
    edges = np.asarray(ts.RApEdgesArcmin)
    R0 = ts.RApArcmin
    res = float(pc['map_res_arcmin'])
    ns = int(pc['n_sub'])
    off = (np.arange(ns) + 0.5) / ns - 0.5
    rows = []
    for dec0 in pc['decs_deg']:
        ra0 = float(pc['ra_deg'])
        half = 0.6
        cd = np.cos(np.radians(dec0))
        shape, wcs = enmap.geometry(np.array([[dec0 - half, ra0 - half / cd], [dec0 + half, ra0 + half / cd]])
                                    * putils.degree, res=res * putils.arcmin, proj='car')
        base = enmap.zeros(shape, wcs)
        cy, cx = shape[0] // 2, shape[1] // 2
        dec_c, ra_c = base.pix2sky([cy, cx])
        ts.cmbMask = enmap.ones(shape, wcs)
        for fwhm in pc['fwhm_arcmin']:
            sig = fwhm / np.sqrt(8 * np.log(2))
            resp = {f: [] for f in names}
            t0 = time.time()
            for u in off:
                for v in off:
                    dec_s, ra_s = dec_c + u * res * putils.arcmin, ra_c + v * res * putils.arcmin / 1.0
                    r = base.modrmap(ref=[dec_s, ra_s]) / putils.arcmin
                    m = enmap.enmap(np.exp(-0.5 * (r / sig)**2) / (2 * np.pi * sig**2), wcs)
                    ts.cmbMap = m
                    opos, stampMap, stampMask, stampHit = ts.extractStamp(np.degrees(ra_s), np.degrees(dec_s))
                    for f in names:
                        vals = np.full(len(R0), np.nan)
                        for b in range(len(R0)):
                            if f == names[0]:
                                W = ts.DSigmaLensingWeights[b]
                            elif ts.DSigmaLensingHoleValid[f][b]:
                                W = ts.DSigmaLensingHoleWeights[f][b]
                            else:
                                continue
                            fm = ts.aperturePhotometryFilter(opos, stampMap, stampMask, stampHit,
                                                             edges[b] * putils.arcmin, edges[b + 1] * putils.arcmin,
                                                             filterType=f, weights=W)[0]
                            vals[b] = fm * np.pi * R0[b]**2
                        resp[f].append(vals)
            log(f"[hole_compare] point source dec {dec0:g}, FWHM {fwhm:g}': {ns * ns} positions in "
                f"{time.time() - t0:.1f} s")
            A = {f: np.array(resp[f]) for f in names}
            sig_b = np.sqrt(sig**2 + res**2 / 6.)   # tent of a SQUARE 0.5' pixel per axis (at dec 0; CAR RA pixels
            #                                         are 0.5' cos(dec) wide on the sky, not modelled here)
            ex = {('v2', w): gaussian_lensing_bin_profile(edges, R0, sg) for w, sg in (('beam', sig), ('broad', sig_b))}
            for f in names[1:]:
                rh = ts.DSigmaLensingHoleRadius[f]
                for w, sg in (('beam', sig), ('broad', sig_b)):
                    ex[(f, w)] = gaussian_lensing_hole_bin_profile(edges, R0, sg, rh)
            for b in range(len(R0)):
                row = {'dec_deg': dec0, 'fwhm_arcmin': fwhm, 'R0_arcmin': R0[b], 'v2_stamp': A[names[0]][:, b].mean(),
                       'v2_exact_beam': ex[('v2', 'beam')][b], 'v2_exact_broadened_square_pix': ex[('v2', 'broad')][b]}
                for f in names[1:]:
                    tag = f.replace('DSigma_lensing_', '')
                    with np.errstate(invalid='ignore', divide='ignore'):
                        rat = A[f][:, b] / A[names[0]][:, b]
                    row[f'{tag}_stamp'] = A[f][:, b].mean()
                    row[f'{tag}_over_v2_stamp'] = A[f][:, b].mean() / A[names[0]][:, b].mean()
                    row[f'{tag}_over_v2_stamp_sem'] = (np.nanstd(rat, ddof=1) / np.sqrt(np.sum(np.isfinite(rat)))
                                                      if np.isfinite(rat).sum() > 1 else np.nan)
                    row[f'{tag}_over_v2_exact_beam'] = ex[(f, 'beam')][b] / ex[('v2', 'beam')][b]
                    row[f'{tag}_over_v2_exact_broadened_square_pix'] = ex[(f, 'broad')][b] / ex[('v2', 'broad')][b]
                rows.append(row)
    ref = pc.get('sim_reference') or {}
    agree = []
    if ref.get('fwhm') is None or ref.get('R0') is None:
        return rows, agree
    for f in names[1:]:
        tag = f.replace('DSigma_lensing_', '')
        r = next((x for x in rows if x['dec_deg'] == pc['decs_deg'][0] and np.isclose(x['fwhm_arcmin'], ref.get('fwhm'))
                  and np.isclose(x['R0_arcmin'], ref.get('R0'))), None)
        if r is None or f not in ref:
            continue
        mine, theirs = r[f'{tag}_over_v2_stamp'], float(ref[f])
        dev = mine / theirs - 1
        agree.append({'filter': f, 'R0_arcmin': ref['R0'], 'fwhm_arcmin': ref['fwhm'], 'dec_deg': r['dec_deg'],
                      'data_stamp_path': mine, 'data_stamp_sem': r[f'{tag}_over_v2_stamp_sem'],
                      'simulation_stamp_path': theirs, 'rel_diff': dev,
                      'exact_beam': r[f'{tag}_over_v2_exact_beam'],
                      'exact_broadened_square_pix': r[f'{tag}_over_v2_exact_broadened_square_pix'],
                      'agree': bool(abs(dev) <= float(pc.get('agree_rtol', 0.03)))})
    return rows, agree


##################################################################################
# figures

def save_figure(fig, stem: str, root: str, copy_dir: Optional[str]) -> List[str]:
    """PNG + PDF inside root and, if given, copied to copy_dir; every write to a temporary file, then os.replace."""
    import shutil
    check_inside(stem, root)
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    written = []
    for ext in ('png', 'pdf'):
        tmp = f"{stem}.tmp{os.getpid()}.{ext}"
        fig.savefig(tmp, format=ext, bbox_inches='tight', dpi=120)
        os.replace(tmp, f"{stem}.{ext}")
        written.append(f"{stem}.{ext}")
        if copy_dir:
            os.makedirs(copy_dir, exist_ok=True)
            dst = os.path.join(copy_dir, os.path.basename(stem) + '.' + ext)
            tmpc = f"{dst}.tmp{os.getpid()}"
            shutil.copy2(f"{stem}.{ext}", tmpc)
            os.replace(tmpc, dst)
    return written


def make_figures(cfg: Dict, samples: Sequence[str], dt: Dict, rt: Dict, ret: Dict, st: Dict) -> List[str]:
    root = out_dir(cfg)
    day = datetime.date.today()
    copy_dir = os.path.join(cfg['output']['figure_copy_root'], day.strftime('%Y-%m'), day.strftime('%m-%d')) \
        if cfg['output'].get('figure_copy_root') else None
    pre = cfg['output'].get('figure_prefix', 'hole_compare_')
    names = filter_names(cfg)
    written = []
    for s in samples:
        # (i) data profiles per map, three filters
        pr = [r for r in dt['profiles'] if r['sample'] == s and r['selection'] == FULL]
        if pr:
            panels = [f'y:{t}' for t in cfg['data']['ymaps']] + [f'T:{b}' for b in tsz_sed.BANDS] + ['L1six', 'tau|catalogue_mean']
            fig, axes = plt.subplots(2, 4, figsize=(18, 7.5))
            for ax, p in zip(axes.ravel(), panels):
                for j, f in enumerate(names):
                    rr = [r for r in pr if r['filter'] == f and r['route'] == p]
                    if rr:
                        ax.errorbar(np.array([r['R0_arcmin'] for r in rr]) + 0.04 * (j - 1), [r['value'] for r in rr],
                                    yerr=[r['err_jk'] for r in rr], marker='o', ms=4, capsize=2, lw=1,
                                    label=f)
                ax.axhline(0, color='k', lw=0.5)
                ax.set_title(p, fontsize=8)
                ax.set_xlabel(r"$R_0$ [arcmin]")
            axes.ravel()[0].legend(fontsize=7)
            axes.ravel()[-1].set_axis_off() if len(panels) < 8 else None
            fig.suptitle(f"{s}: data minus random, full sample, R0 >= {cfg['data']['r_min']}'; the v2 filter "
                         "(DSigma_lensing) and the central-hole v2 filter (DSigma_lensing_hole) at 1.96' and 2.59'; "
                         "jackknife errors; provisional", fontsize=9)
            fig.tight_layout()
            written += save_figure(fig, os.path.join(root, 'figures', f'{pre}profiles_{s}'), root, copy_dir)
            plt.close(fig)
        # (ii) data over simulation per filter
        rows = [r for r in rt['rows'] if r['sample'] == s and r['selection'] == FULL
                and r['variant'] in cfg['headline']['figure_variants']
                and any(r['sim'].startswith(p + '_') for p in cfg['headline']['sims'])]
        if rows:
            rts = [f'y:{t}' for t in cfg['data']['ymaps']] + ['L1free', 'L1free_outer6', 'L1six', 'tau']
            fv = cfg['headline']['figure_variants']
            fig, axes = plt.subplots(1, len(fv), figsize=(7 * len(fv), 4.5), squeeze=False)
            for ax, v in zip(axes[0], fv):
                for js, p in enumerate(cfg['headline']['sims']):
                    for jf, f in enumerate(names):
                        xs, ys, es = [], [], []
                        for ir, rn in enumerate(rts):
                            r = next((x for x in rows if x['variant'] == v and x['sim'].startswith(p + '_')
                                      and x['filter'] == f and x['route'] == rn), None)
                            if r is not None:
                                xs.append(ir + 0.25 * (jf - 1) + 0.06 * (js - 1))
                                ys.append(r['ratio'])
                                es.append(r['err'])
                        if xs:
                            ax.errorbar(xs, ys, yerr=es, color=f'C{js}', marker='osD'[jf], ms=4, ls='none', capsize=2,
                                        label=f"{p}, {f}")
                ax.axhline(1, color='k', lw=0.5)
                ax.set_xticks(range(len(rts)))
                ax.set_xticklabels(rts, rotation=30, fontsize=7, ha='right')
                ax.set_ylabel('data / simulation (sum over R0 >= 2.875 arcmin)')
                ax.set_title(f"variant {v}", fontsize=9)
            axes[0][0].legend(fontsize=6, ncol=2)
            fig.suptitle(f"{s}: data over simulation; the v2 filter (DSigma_lensing, o), the central-hole v2 filter "
                         "(DSigma_lensing_hole) at 1.96' (s) and 2.59' (D); lensing v2.1 calibration; provisional",
                         fontsize=9)
            fig.tight_layout()
            written += save_figure(fig, os.path.join(root, 'figures', f'{pre}ratio_{s}'), root, copy_dir)
            plt.close(fig)
        # (iii) retained fraction against R0, data and simulations
        db = [r for r in ret['bins'] if r['sample'] == s and r['selection'] == FULL]
        if db:
            fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
            t = cfg['sims']['sample_target'].get(s)
            for ax, (rn, q) in zip(axes, ((f"y:{cfg['data']['ymaps'][0]}", 'y'), ('tau|catalogue_mean', 'tau'))):
                for jf, f in enumerate(names[1:]):
                    rr = [r for r in db if r['filter'] == f and r['route'] == rn]
                    if rr:
                        ax.errorbar(np.array([r['R0_arcmin'] for r in rr]) + 0.05 * jf, [r['fraction'] for r in rr],
                                    yerr=[r['fraction_err_joint'] for r in rr], color='k', marker='os'[jf], ms=5,
                                    capsize=2, ls='none', label=f"data, {f}")
                    v0 = cfg['headline']['figure_variants'][0]
                    for js, p in enumerate(cfg['headline']['sims']):
                        sb = [r for r in st['bins'] if r['target'] == t and r['sim'].startswith(p + '_')
                              and r['variant'] in (v0, f'{v0}_{s}') and r['group'] == FULL
                              and r['filter'] == f and r['quantity'] == q]
                        if sb:
                            ax.plot([r['R0_arcmin'] for r in sb], [r['fraction'] for r in sb], color=f'C{js}',
                                    ls='-' if jf == 0 else '--', label=f"{p}, {f}")
                ax.set_xlabel(r"$R_0$ [arcmin]")
                ax.set_ylabel(f'{q}: central-hole v2 filter / v2 filter')
                ax.set_title(rn, fontsize=8)
                ax.legend(fontsize=6)
            fig.suptitle(f"{s}: retained fraction, the central-hole v2 filter (DSigma_lensing_hole) over the v2 filter "
                         "(DSigma_lensing); data errors from the joint jackknife; provisional", fontsize=9)
            fig.tight_layout()
            written += save_figure(fig, os.path.join(root, 'figures', f'{pre}retained_{s}'), root, copy_dir)
            plt.close(fig)
        written += variant_figure(cfg, s, rt, root, copy_dir, pre)
    return written

def variant_figure(cfg: Dict, s: str, rt: Dict, root: str, copy_dir: Optional[str], pre: str) -> List[str]:
    """(iv) Data over simulation against sample variant: rows = routes (headline.compact_routes), columns = the three
    filters; colours = the headline simulations; filled = lensing-consistent (S61), open = not, or no verdict."""
    from matplotlib.lines import Line2D
    hc = cfg['headline']
    routes_ = hc.get('compact_routes', ['y:nilc-fid', 'tau'])
    conv_t = hc.get('compact_convention', 'catalogue_mean')
    names = filter_names(cfg)
    rows = [r for r in rt['rows'] if r['sample'] == s and r['selection'] == FULL
            and any(r['sim'].startswith(p + '_') for p in hc['sims'])
            and (r['route'] != 'tau' or r['convention'] == conv_t)]
    if not rows:
        return []
    vs = list(dict.fromkeys(r['variant'] for r in rows))
    fig, axes = plt.subplots(len(routes_), len(names), figsize=(6 * len(names), 3.2 * len(routes_)), squeeze=False,
                             sharex=True)
    for ir, rn in enumerate(routes_):
        for jf, f in enumerate(names):
            ax = axes[ir][jf]
            for js, p in enumerate(hc['sims']):
                for r in rows:
                    if r['route'] != rn or r['filter'] != f or not r['sim'].startswith(p + '_'):
                        continue
                    x = vs.index(r['variant']) + 0.15 * (js - 1)
                    ax.errorbar([x], [r['ratio']], yerr=[r['err']], color=f'C{js}', marker='o', ms=4, capsize=2,
                                mfc=f'C{js}' if r.get('lensing_consistent') is True else 'none', lw=1)
            ax.axhline(1, color='k', lw=0.5)
            ax.set_title(f"{rn}, {f}", fontsize=8)
            if jf == 0:
                ax.set_ylabel('data / simulation')
    for ax in axes[-1]:
        ax.set_xticks(range(len(vs)))
        ax.set_xticklabels(vs, rotation=60, fontsize=7, ha='right')
    handles = [Line2D([], [], color=f'C{j}', marker='o', ls='none', label=p) for j, p in enumerate(hc['sims'])]
    handles += [Line2D([], [], color='0.4', marker='o', ls='none', label='lensing-consistent (S61)'),
                Line2D([], [], color='0.4', marker='o', mfc='none', ls='none', label='not consistent, or no verdict')]
    axes[0][0].legend(handles=handles, fontsize=6)
    fig.suptitle(f"{s}: data over simulation by sample variant, full sample, sums over R0 >= {cfg['data']['r_min']}'; "
                 "the v2 filter (DSigma_lensing) and the central-hole v2 filter (DSigma_lensing_hole1.96, "
                 "DSigma_lensing_hole2.59); the L1six hole-filter panels carry a beam mismatch (1.88' maps, 1.6' "
                 "simulations); provisional", fontsize=9)
    fig.tight_layout()
    out = save_figure(fig, os.path.join(root, 'figures', f'{pre}variants_{s}'), root, copy_dir)
    plt.close(fig)
    return out



##################################################################################
# outputs and driver

README = """# Data against simulations with the central-hole v2 filter

Written by `desi/spec_Y3/tsz_hole_compare.py` (config `{config}`) on {date}. Provisional.

Filters: the v2 filter (`DSigma_lensing`) and the central-hole v2 filter (`DSigma_lensing_hole`) with the hole at
lensing bin edge 2 (1.96', `DSigma_lensing_hole1.96`) and edge 3 (2.59', `DSigma_lensing_hole2.59`). Bins whose inner
edge is inside the hole do not exist; every sum is over the six bins R0 >= {r_min}' (valid for all three filters). The
simulated samples are calibrated on lensing v2.1 (the lensing keeps the v2 filter).

## Definitions
- Identifiers: `v2`, `hole1.96`, `hole2.59` in column names, route keys and labels stand for the v2 filter
  (`DSigma_lensing`) and the central-hole v2 filter (`DSigma_lensing_hole1.96`, `DSigma_lensing_hole2.59`); `hole2`,
  `hole3` are the simulation summary's names of the latter two. Lensing: lensing v2.1.
- Data: data minus the union random-s1+s2 (tsz_stack.py); full sample, radio-clean_nvss_r1.0, the stellar-mass thirds
  as data third minus the FULL sample's random stack (the `data-rc-random-s1+s2_mstar-bin{{k}}of3-minus-all` files,
  `profile_b`, b block of `cov_jk_joint`), as the earlier comparisons. Errors: jackknife (100 k-means patches).
- Routes: `y:<map>` the two y maps (1.6' beam, the simulations' beam); `T:<band>` the night tapered trio (micro-K,
  effective FWHM 1.88'); three-band tSZ + one modified blackbody per bin fits (tsz_sed level 1 as
  tsz_planck_dust.act_refit): `L1free` beta free at T_d = {free_td:g} K on each filter's own valid bins (9 / 7 / 6), so
  beta differs between filters and its fraction of the central-hole v2 filter over the v2 filter mixes in a change of
  beta; `L1free_outer6` beta free at {free_td:g} K on the six bins R0 >= {r_min}' for every filter (the same bins, like
  for like; its own Hartlap factor); `L1six` (beta, T_d) fixed to the sample's six-band values
  (planck_dust/fit_summary.csv, variant six): the clean comparison between filters. y is conditional on beta in all
  three; `err_jk` is the linear propagation of the jackknife covariance and `err_fisher` = err_jk / sqrt(hartlap)
  (the fit's own error with the Hartlap factor, not an independent estimate). `free_at_grid_edge` and
  `beta_interval` (two-sided, one-sided, none: where the Delta chi2 = 1 crossing is not reached inside the grid) flag
  the free fits. The three-band y is at the trio's 1.88' beam, not the simulations' 1.6'.
- tau: tsz_hole_ksz.py (kSZ, hILC), tau = tau_per_uK x kSZ; conventions catalogue_mean / subset_mean (S34, open);
  errors from its jackknife (primary) and bootstrap blocks (both carried in the data-over-simulation rows).
- Retained fraction: the sum of the central-hole v2 filter (`DSigma_lensing_hole`) over that of the v2 filter
  (`DSigma_lensing`), data (delta method with the JOINT jackknife covariance of the three filters:
  joint_jk/{{sample}}.npz for tSZ, the kSZ files' jackknife samples aligned on patch id for tau; beside it
  `fraction_err_jk_direct`, the jackknife of the ratio itself) and simulations (the 1000 shared halo-bootstrap
  samples, at ANY S/N: the summary's NaN-gated ratios are not read). `low_snr_flag`: the v2-filter sum (the
  denominator) has |S/N| < 3 and the fraction is not meaningful (e.g. f150; the tau denominators of LRG bin 1 have
  S/N about 2.9). `*_if_independent` ignores the correlation (for reference only). Inner part: the v2 filter's sum
  minus the central-hole v2 filter's (`inner_v2_minus_hole`, what comes from inside the hole radius), with its joint
  error, data and simulations.
- Joint file: written by --joint-jk only if it reproduces every stack file; it records each stack file's realpath,
  size and mtime, re-verified (with the profiles) when read; a mismatch makes its errors NaN and the run fail.
- Data over simulation: ratio of sums, error = data (jackknife) and simulation (bootstrap) in quadrature; per bin
  likewise. Headline: the three filters side by side; the differences of the ratios, central-hole v2 filter minus
  v2 filter; and data over simulation of the inner part (v2 filter minus central-hole v2 filter); data errors from
  the joint jackknife, simulation errors from the shared (paired) bootstrap. The calibrated flag is carried from the
  simulation summary; the headline keeps calibrated rows only.
- BEAM CAVEAT: the y maps and the simulations are at 1.6', the three-band route's maps (the night tapered trio) at
  an effective 1.88'. For the central-hole v2 filter the response to compact structure depends on the beam
  (point-source leak past the 1.96' hole 0.040 at 1.6' against 0.095 at 1.88', R0 = 2.875'; point_source table), so
  the three-band (`L1*`) hole-filter ratios against the 1.6' simulations carry a beam mismatch that the y-map routes
  do not: those rows carry `beam_flag`.
- Lensing verdicts: `calibrated` from the simulation summary; `lensing_consistent` (decision S61: calibrated, within
  Delta chi2 = 1 of the best lensing fit of every family the variant is in, and a simulated tau sum within the
  data's 1 sigma) is the `consistent` column of `$TSZ/mass_tail/summary/rows.csv` (map nilc-fid, the variant's tail
  pair); empty for the HOD variants, which carry the fitted offset (`hod_offset_dex`), its PTE and calibrated flag
  from `$TSZ/sims/hole/hod_fit/{{sample}}/{{sim}}.json`, or the lensing chi2 of the hod_check table if unfitted.
- Headline: every variant (headline.variants: all) with both flags; headline_variants is its compact form;
  retained_data_vs_sims sets the data's fraction against each variant's.
- Mass-tail reproduction: a comparison that cannot be formed because a data input is missing (a sample's kSZ
  output or tSZ stack) is MISSING (missing.md, counted in the coverage row), not FAIL.
- Point source: `*_exact_broadened_square_pix` broadens the beam by the tent of a square 0.5' pixel (variance
  0.5^2 / 6 per axis); at dec -30 the CAR RA pixel is 0.5' cos(dec) wide on the sky, which this column ignores.
- Checks: pass / FAIL (enforced), SKIPPED (input absent), REPORTED (shown, not enforced: the point-source agreement).
- A table with no rows in a run is replaced by an "empty in this run" marker (no earlier table is left in place).

## Tables
data_sums, data_profiles, data_fits, data_tau, retained_data, retained_data_bins, sims, sims_bins, ratio_sums,
ratio_bins, headline, headline_variants, retained_data_vs_sims, point_source, point_source_agreement, checks
(csv + md); figures/hole_compare_{{profiles,ratio,retained,variants}}_{{sample}}; joint_cov.npz (joint covariances:
`tsz|sample|selection` over [filter][map][valid bin] in the joint file's map order {maps}; `ksz_uK2|sample|selection|
convention` over [filter][valid bin]); missing.md; run.json.

## Inputs
- Stack files: {stacks}
- kSZ: {ksz}
- Simulation summary: {sims} ({prod})
- Joint jackknife: {joint}

## Missing
See missing.md ({n_missing} entries).
"""


def retained_note(rows: List[Dict]) -> str:
    """The retained_data table note, with the low-S/N rows counted."""
    low = [r for r in rows if r.get('low_snr_flag')]
    tau = [abs(r['snr_sum_v2']) for r in rows if r['route'] == 'tau' and np.isfinite(r.get('snr_sum_v2', np.nan))]
    return ("The fraction: the central-hole v2 filter (DSigma_lensing_hole) sum over the v2 filter (DSigma_lensing) sum; "
            "the inner part: the v2 filter's sum minus the central-hole v2 filter's (inside the hole radius). Errors: "
            "joint jackknife of the three filters, linearised (fraction_err_joint) and a direct jackknife of the ratio "
            "(fraction_err_jk_direct); *_if_independent ignores the correlation. low_snr_flag: the v2-filter sum has "
            f"|S/N| < 3, the fraction is not meaningful ({len(low)} of {len(rows)} rows" +
            (f"; the tau denominators have |S/N| {min(tau):.2g}-{max(tau):.2g}" if tau else '') + ").")


def write_outputs(cfg, dt, ret, st, rt, ps, agree, checks, missing, inputs, sdir, production) -> List[str]:
    root = out_dir(cfg)
    os.makedirs(root, exist_ok=True)
    w = []
    tabs = (('data_sums', dt['rows'], 'Data sums over R0 >= 2.875 arcmin per route; err_jk from the jackknife block (linear '
                                      'propagation). L1*: the three-band fits, y conditional on beta; err_fisher = '
                                      'err_jk / sqrt(hartlap), not an independent estimate. L1free fits each filter on its '
                                      'own bins (9/7/6: beta differs between filters), L1free_outer6 on the six bins '
                                      'R0 >= 2.875 arcmin for all filters, L1six fixes the spectrum (the clean comparison).'),
            ('data_profiles', dt['profiles'], 'Per-bin values of every route over the outer bins.'),
            ('data_fits', dt['fits'], 'Three-band fits (level 1): beta free at 20 K on each filter\'s bins (L1free) and on the six outer bins '
                              '(L1free_outer6), and the six-band spectrum (L1six); beta_interval one-sided or none and '
                              'free_at_grid_edge flag an unconstrained beta; err_fisher = err_jk / sqrt(hartlap).'),
            ('data_tau', dt['tau'], 'tau summed over R0 >= 2.875 arcmin (tau_sum_outer6), jackknife and bootstrap.'),
            ('retained_data', ret['rows'], retained_note(ret['rows'])),
            ('retained_data_bins', ret['bins'], 'Per bin: the fraction, the central-hole v2 filter (DSigma_lensing_hole) over the v2 filter (DSigma_lensing), and the inner part (v2 filter minus central-hole v2 filter), joint jackknife errors; low_snr_flag where the v2-filter bin has |S/N| < 3.'),
            ('sims', st['rows'], 'Simulated sums (bootstrap errors); the fraction, the central-hole v2 filter (DSigma_lensing_hole) over the v2 filter (DSigma_lensing), and the inner part (v2 filter minus central-hole v2 filter) from the shared bootstrap, at any S/N (the summary\'s NaN-gated ratios are not read).'),
            ('sims_bins', st['bins'], 'Simulated per bin: the fraction, the central-hole v2 filter (DSigma_lensing_hole) over the v2 filter (DSigma_lensing), and the inner part, at any S/N.'),
            ('ratio_sums', rt['rows'], 'Data over simulation, sums over R0 >= 2.875 arcmin; err_data from the jackknife; for tau also err_data_boot and err_with_data_boot (the kSZ bootstrap).'),
            ('ratio_bins', rt['bins'], 'Data over simulation per radial bin.'),
            ('headline', rt['headline'], 'Data over simulation for the v2 filter (DSigma_lensing) and the central-hole v2 filter (DSigma_lensing_hole) at 1.96 and 2.59 arcmin side by side; diff_*: the difference of the ratios (central-hole v2 filter minus v2 filter); inner_*: data over simulation of the inner part (v2 filter minus central-hole v2 filter); data errors from the joint jackknife, simulation errors from the paired bootstrap.'),
            ('point_source', ps, 'Central point-source response x pi R0^2 through ThumbStack\'s stamp path, and exact.'),
            ('point_source_agreement', agree, 'Data-side stamp path against the simulation side\'s reported ratios.'),
            ('headline_variants', rt['headline_variants'], 'Compact headline: data over simulation per sample variant for the v2 filter (DSigma_lensing) and the central-hole v2 filter (DSigma_lensing_hole1.96, DSigma_lensing_hole2.59), one route per block, full sample; calibrated and lensing_consistent (S61, from mass_tail/summary/rows.csv; empty for HOD variants, whose fitted offset and PTE are given). L1six hole-filter columns: ' + str(cfg.get('beam_caveat', '')).strip() + '.'),
            ('retained_data_vs_sims', ret['vs_sims'], 'The fraction, central-hole v2 filter (DSigma_lensing_hole) sum over the v2 filter (DSigma_lensing) sum: data (joint-jackknife error) against each simulated variant (shared-bootstrap error), difference in sigma. beam_flag on the L1* rows (three-band maps at 1.88 arcmin, simulations at 1.6 arcmin).'),
            ('checks', checks, 'Checks: pass / FAIL are enforced (a FAIL makes the exit code non-zero), SKIPPED: input absent, REPORTED: shown, not enforced.'))
    stamp = datetime.datetime.now(datetime.timezone.utc).isoformat()
    for name, rows, note in tabs:
        if rows:
            write_table(rows, os.path.join(root, name), root, note=note)
        else:   # never leave an earlier run's table in place
            R.write_text(os.path.join(root, f'{name}.csv'), root, f'# empty in this run ({stamp}): see missing.md\n')
            R.write_text(os.path.join(root, f'{name}.md'), root, f'Empty in this run ({stamp}): see missing.md.\n')
        w += [os.path.join(root, f'{name}.{e}') for e in ('csv', 'md')]
    covs = {k.replace('|', '__'): v for k, v in ret['covs'].items()}
    if not covs:
        covs = {'empty_in_this_run': np.zeros(0)}
    if covs:
        TS.save_npz_atomic(os.path.join(root, 'joint_cov.npz'), root, keys=np.array(list(ret['covs'])), **covs)
        w.append(os.path.join(root, 'joint_cov.npz'))
    R.write_text(os.path.join(root, 'missing.md'), root,
                 '# Missing or skipped inputs\n\n' + (''.join(f'- {m}\n' for m in missing) or 'None.\n'))
    R.write_text(os.path.join(root, 'README.md'), root, README.format(
        config=cfg.get('_config_path'), date=datetime.date.today().isoformat(), r_min=cfg['data']['r_min'],
        free_td=float(cfg['sed']['free_td']), maps=analysis_maps(cfg), stacks='; '.join(inputs['stacks']) or 'none',
        ksz='; '.join(inputs['ksz']) or 'none', sims=sdir, prod='production' if production else
        'NOT the production summary: the reproduction of mass_tail/summary was skipped', joint='; '.join(
            inputs['joint']) or 'none', n_missing=len(missing)))
    side = {'config': {k: v for k, v in cfg.items() if not k.startswith('_')}, 'inputs': inputs,
            'sim_summary_dir': sdir, 'production_summary': production, 'git_commit': R._git_commit(),
            'timestamp': datetime.datetime.now(datetime.timezone.utc).isoformat()}
    R.write_text(os.path.join(root, 'run.json'), root, json.dumps(side, indent=1, default=str))
    return w + [os.path.join(root, x) for x in ('missing.md', 'README.md', 'run.json')]


def run(cfg: Dict, samples: Optional[Sequence[str]] = None, sim_summary: Optional[str] = None,
        figures: bool = True, strict: bool = True, point_source: bool = True, fits: bool = True) -> Dict:
    """Every table of the module docstring. Returns the tables, the checks and 'failed' (a list of FAIL checks); with
    strict, raises SystemExit(1) after writing if any check failed."""
    samples = list(samples or cfg['samples'])
    missing: List[str] = []
    ctx = sed_context(cfg) if fits else None
    dt = data_tables(cfg, samples, missing, ctx)
    joints, jfail, jchecks = {}, [], []
    for s in samples:
        if any(k[0] == s for k in dt['D']):
            nf = len(jfail)
            J = load_joint(cfg, s, missing, jfail)
            if J is not None:
                joints[s] = J
                jchecks.append(check_row('joint_file', s, 'stack files and profiles re-verified', J['path'], '',
                                         cfg['joint_jk']['profile_rtol'], True))
            for m in jfail[nf:]:
                jchecks.append(check_row('joint_file', s, 'joint jackknife file', None, '', None, False, m))
    ret = retained_tables(cfg, samples, dt, joints, missing)
    for m in ret['failures']:
        jchecks.append(check_row('joint_sums', m.split('/')[0], 'joint sums against the stack files', None, '',
                                 cfg['joint_jk']['profile_rtol'], False, m))
        missing.append(m)
    sdir = sim_summary_dir(cfg, sim_summary)
    production = is_production_summary(cfg, sdir) and os.path.isfile(os.path.join(sdir, 'index.json'))
    st = sim_tables(cfg, samples, sdir, missing)
    flags = LensingFlags(cfg, sdir)
    rt = ratio_tables(cfg, samples, dt, st['sims'], joints, missing, flags)
    rt['headline_variants'] = headline_variants_table(cfg, rt['headline'])
    ret['vs_sims'] = retained_vs_sims_table(cfg, ret, st, flags)
    checks = jchecks + check_pilot(cfg, dt) + (check_act_refit(cfg, dt, samples) if fits else []) + \
        check_ksz_joint(cfg, dt, samples) + check_sim_vs_tail(cfg, st['sims']) + \
        check_mass_tail(cfg, rt, production, st['sims'], samples, dt, missing)
    ps, agree = point_source_table(cfg) if point_source else ([], [])
    for a in agree:
        checks.append(check_row('point_source', '', f"{a['filter']} R0 {a['R0_arcmin']}", a['data_stamp_path'],
                                a['simulation_stamp_path'], cfg['point_source'].get('agree_rtol', 0.03), None,
                                f"reported, not enforced: {'agree' if a['agree'] else 'DISAGREE'} "
                                f"(rel. diff {a['rel_diff']:+.3f})", status='REPORTED'))
    missing[:] = list(dict.fromkeys(missing))
    inputs = {'stacks': sorted({d['st']['path'] for d in dt['D'].values()}),
              'ksz': sorted({k['path'] for k in dt['K'].values()}),
              'joint': sorted(J['path'] for J in joints.values()),
              'sims': {t: s['path'] for t, s in st['sims'].items()}}
    written = write_outputs(cfg, dt, ret, st, rt, ps, agree, checks, missing, inputs, sdir, production)
    if figures:
        written += make_figures(cfg, samples, dt, rt, ret, st)
    failed = [c for c in checks if c['status'] == 'FAIL']
    print(f"[hole_compare] {len(dt['rows'])} data rows, {len(ret['rows'])} retained, {len(st['rows'])} simulation "
          f"rows, {len(rt['rows'])} ratios, {len(rt['headline'])} headline; checks: "
          f"{sum(c['status'] == 'pass' for c in checks)} pass, {len(failed)} FAIL, "
          f"{sum(c['status'] == 'SKIPPED' for c in checks)} skipped, "
          f"{sum(c['status'] == 'REPORTED' for c in checks)} reported; {len(missing)} missing; "
          f"{len(written)} files under {out_dir(cfg)}")
    for c in failed:
        print(f"[hole_compare] FAIL {c['check']} {c['sample']} {c['item']}: {c['value']} vs {c['reference']} "
              f"({c['note']})")
    out = {'data': dt, 'retained': ret, 'sims': st, 'ratios': rt, 'point_source': ps, 'agree': agree,
           'checks': checks, 'failed': failed, 'missing': missing, 'written': written, 'production': production}
    if failed and strict:
        raise SystemExit(1)
    return out


def run_joint(cfg: Dict, samples: Sequence[str], maps: Optional[Sequence[str]] = None) -> List[str]:
    """--joint-jk: the joint jackknife of each sample, written only if every reproduction check passes."""
    written = []
    for s in samples:
        t0 = time.time()
        jj = joint_jackknife(cfg, s, maps)
        p = write_joint(cfg, s, jj)
        print(f"[hole_compare] {s}: joint jackknife written to {p} in {time.time() - t0:.0f} s")
        written.append(p)
    return written


def main(argv: Optional[List[str]] = None) -> None:
    p = argparse.ArgumentParser(description='Data against simulations with the central-hole v2 filter')
    p.add_argument('-p', '--config', required=True)
    p.add_argument('--samples', nargs='+', default=None)
    p.add_argument('--joint-jk', action='store_true', help='compute and write the joint jackknife (heavy), then stop')
    p.add_argument('--maps', nargs='+', default=None, help='with --joint-jk: the analysis maps (default all five)')
    p.add_argument('--sim-summary', default=None, help='simulation summary folder (default: the production one)')
    p.add_argument('--out-dir', default=None, help='output folder; also moves the joint file to OUT_DIR/joint_jk/')
    p.add_argument('--joint-file', default=None, help="joint-jackknife file template (e.g. to read the production "
                   "one in a run with --out-dir), with {sample}, {tsz_root}, {out_dir}")
    p.add_argument('--no-figures', action='store_true')
    p.add_argument('--no-strict', action='store_true', help='exit 0 even if a check fails')
    p.add_argument('--no-point-source', action='store_true')
    a = p.parse_args(argv)
    cfg = load_config(a.config)
    if a.out_dir:
        cfg['output']['out_dir'] = os.path.realpath(a.out_dir)
        cfg['joint_jk']['file'] = '{out_dir}/joint_jk/{sample}.npz'
    if a.joint_file:
        cfg['joint_jk']['file'] = a.joint_file
    check_inside(os.path.join(out_dir(cfg), 'x'), out_dir(cfg))
    samples = a.samples or cfg['samples']
    if a.joint_jk:
        run_joint(cfg, samples, a.maps)
        return
    run(cfg, samples, a.sim_summary, figures=not a.no_figures, strict=not a.no_strict,
        point_source=not a.no_point_source)


if __name__ == '__main__':
    main()
