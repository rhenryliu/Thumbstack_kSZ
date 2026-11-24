"""
tsz_dust_split.py
The dust / star-formation split of the tSZ stacks at matched stellar mass and redshift: does the stacked y change
with a per-galaxy dust proxy the way the stacked 220 GHz signal (the dust tracer; the tSZ is null there) does?

Each LRG sample is split into groups of equal size by ranking a proxy inside 40 stellar-mass cells x 5 redshift slices
(make_tsz_extra_selections.py: ``dust-{proxy}-m40-q{k}of{n}``, q0 = lowest proxy): Dn4000 measured (``dn4000``) and
model (``dn4000model``), quartiles and halves (lower = younger stellar population); W3/W1 (``w3w1``) halves only (its
quartile extremes select on WISE depth and sky position). If the proxy separates the 220 GHz signal between groups,
the slope s of y against T220 across the groups at fixed mass measures how much dust leaks into y (negative s = dust
biases y low) with no assumption about the dust spectrum; tau (kSZ) should not change between groups if the matching
worked.

INPUTS (read only; missing ones are listed in missing.md, never fatal):
  - tSZ joint groups (tsz_stack.py ``selection.joint_groups``, read with tsz_joint_io): per sample and filter (the v2
    filter (`DSigma_lensing`) and the central-hole v2 filters (`DSigma_lensing_hole1.96`, `DSigma_lensing_hole2.59`)),
    one file per split, ``{output_dir}/{cat}_data-rc-random-s1+s2_joint-{group}_none.npz``, located through the
    filter's stack config (configs/tsz/massdiff_stack_{sample}_{v2,hole1.96,hole2.59}.yaml). Each member's profile is
    the data sub-sample minus the FULL sample's random stack; the file carries the members' leave-one-patch-out samples
    on shared k-means patches (the joint jackknife across groups: they share the random term and the map noise), the
    bootstrap covariance and the full sample (``full_*``, same patches, bootstrap cross-covariance).
  - kSZ (tsz_hole_ksz.py, massdiff_ksz_LRG.yaml): ``{tsz_root}/massdiff/ksz/{sample}/{filter}/ksz_hole.npz``, tau per
    group for both mean-velocity conventions (catalogue_mean, subset_mean; S34 open), with its own jackknife (other
    patches than the tSZ: tau is never combined with y here).
  - Group descriptions: selections/summary/extra/dust_groups_extra_selections_LRG.csv (per group: n, median proxy,
    mean / median log M*, mean z, W3 S/N, sigma_W3, |b|, |ecliptic latitude|, NGC fraction; over every member of the
    group, not only the stacked ones) and dust_matching_extra_selections_LRG.csv (the largest residual mean-mass and
    mean-z differences between groups); the selection files as a fallback for the median proxy.
  - Six-band dust spectrum (planck_dust/fit_summary.csv, variant ``six``) for the fixed-spectrum three-band fit.
  - The six stellar-mass bins (joint group ``mstar_pct``) and their mean log M* (mass_pct_{cat}.json) for the
    residual-mass systematic.

ROUTES (per group, per radial bin, then summed over a region): 'y:<map>' (the two y maps), 'T:f090/f150/f220'
(micro-K), the three-band fits of tsz_hole_compare.level1_route (passband coefficients, rj, eq13, 220 GHz, Hartlap):
'L1six' (beta, T_d fixed to the sample's six-band best fit, on the filter's valid bins; y and the dust amplitude
'D:L1six' [micro-K_CMB at 220 GHz]) and 'L1free_outer6' (beta free at T_d = 20 K on the six outer bins; beta is
fitted ONCE on the full sample of the file and applied to every group, so the groups share one spectrum and the
route stays linear across groups; the per-group free beta is listed in fit_diagnostics as a check; y and
'D:L1free_outer6'). Every route is a fixed linear map of the file's vector (each group's GLS weights from its own
jackknife covariance block), applied to the value, to every jackknife sample and to the bootstrap covariance; the
three-band routes are therefore conditional on beta. 'tau|<convention>' from the kSZ file. Regions: 'outer' (bins R0
>= 2.875', six bins for all three filters) and 'inner' (R0 < 2.875', the v2 filter only; L1free_outer6 undefined).

STATISTICS (all errors from the joint jackknife: the delete-one-patch samples of every group on the same patches):
  - Per group: the value, err_jk, err_boot (linear maps of cov_boot), and the full sample.
  - Differences: highest minus lowest group; linear trend against the group's median proxy (unweighted least squares,
    a fixed linear map); chi2 of constancy across groups (G - 1 contrasts, jackknife covariance, Hartlap factor).
  - proxy_works: the 220 GHz (and D) difference between the extreme groups and its significance; ``separated`` if
    |difference| / error >= regression.separation_snr_min.
  - Leakage regression (ASSUMPTION: the true y does not depend on the proxy at fixed M* and z; a real dependence, e.g.
    quiescent galaxies in more massive haloes, enters s like leakage): y_g = y_0 + s (x_g - mean x) across the G groups
    of one split, x = T220 (or D of a three-band fit), by unweighted least squares (equal-size groups; for halves s = Delta y / Delta x exactly). Errors in both
    variables: s is refitted on each delete-one-patch sample (y_g and x_g of that sample together), and its error is
    the jackknife spread (P - 1) / P sum (s_i - mean)^2, no errors-in-variables approximation. Implied dust bias of the
    full sample's y: s x_full, and as a fraction of y_full (jackknife of s_i x_full,i / y_full,i). Where the proxy does
    not separate x (not ``separated``), s is unconstrained (its delete-one samples are a ratio of noise): flagged.
    Fieller sets (68%, 95%) of Delta y / Delta x between the extreme groups (the slope for halves); quoted as usable
    only at |dx|/err >= regression.usable_snr_min. Correlated noise in x and y biases s: the simulated null expectation
    and the bias-corrected s_bc (README) next to the moment formulas.
  - Routes that separate leakage from a real y dependence: the map difference ydiff:fid-cib (the tSZ cancels), y map
    minus the three-band y, y / tau per group, the group difference per radial bin, the retained fraction
    (central-hole v2 filter over the v2 filter) per group.
  - Residual-mass systematic (reported, not applied): d(tracer) / d log M* from an unweighted least-squares line
    through the six stellar-mass bins of the same sample and filter (jackknife errors), times each group's mean log M*
    minus the lowest group's (the groups table), next to the measured difference; d ln y / d log M* = slope / y_full.

OUTPUTS (output.out_dir; figures copied to figure_copy_root/YYYY-MM/MM-DD with figure_prefix): groups, profiles (per
radial bin), differences, proxy_works, leakage, mass_slope, fit_diagnostics (csv + md, tsz_pilot_summary.write_table), README.md, missing.md,
run.json, figures/{prefix}{sample}_groups and _y_vs_T220 (png + pdf). Provisional.

    python desi/spec_Y3/tsz_dust_split.py -p desi/spec_Y3/configs/tsz/dust_split.yaml [--samples LRG_z1 ...]
        [--stack-config SAMPLE FILTER PATH] [--ksz-file TEMPLATE] [--out-dir DIR] [--no-figure-copy] [--no-figures]
    (rhliu_tSZ; login node: a few seconds per file)
"""
import argparse
import csv
import datetime
import json
import os
import re
import subprocess
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import stats as sstats  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(1, REPO)
import tsz_joint_io as tj  # noqa: E402
import tsz_stack as TS  # noqa: E402
import tsz_sed  # noqa: E402
import tsz_hole_compare as HC  # noqa: E402
from tsz_pilot_summary import write_table  # noqa: E402

GROUP_RE = re.compile(r'-q(\d+)of(\d+)$')
FULL = 'full'
FILTER_COLOURS = ('#2a78d6', '#eb6834', '#1baf7a')    # categorical slots 1-3 (dataviz reference palette)
FILTER_MARKERS = ('o', 's', '^')
GROUP_META_COLS = ('n', 'proxy_median', 'proxy_mean', 'logmstar_mean', 'logmstar_median', 'z_mean', 'w3_snr_median',
                   'sigma_w3_median', 'abs_b_median', 'frac_abs_b_lt30', 'abs_ecl_lat_median', 'frac_ngc_b_gt0')
MATCH_COLS = ('max_dmean_logmstar', 'max_dmedian_logmstar', 'max_dmean_z', 'max_dmean_logmstar_without_lowest_mass_slice',
              'max_dmean_logmstar_in_lowest_mass_slice', 'w3_snr_p50')


##################################################################################
# config and small helpers

def load_config(path: str) -> Dict:
    with open(path) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(path)
    return cfg


def tsz_root(cfg: Dict) -> str:
    return os.path.expandvars(cfg['paths']['tsz_root'])


def fmt(template: str, cfg: Dict, **kw) -> str:
    return HC.fmt(template, tsz_root=tsz_root(cfg), **kw)


def out_dir(cfg: Dict) -> str:
    return fmt(cfg['output']['out_dir'], cfg)


def cat_name(cfg: Dict, sample: str) -> str:
    return cfg.get('cat_names', {}).get(sample, f"DESIY3_{sample}")


def read_csv(path: str) -> List[Dict[str, str]]:
    with open(path) as f:
        return list(csv.DictReader(ln for ln in f if not ln.startswith('#')))


def jk_var(samples: np.ndarray) -> np.ndarray:
    """(P - 1) / P sum (s_i - mean)^2 along axis 0 (NaN-free samples assumed)."""
    s = np.asarray(samples, float)
    P = s.shape[0]
    return (P - 1.) / P * np.sum((s - s.mean(axis=0)) ** 2, axis=0)


def group_order(selections: Sequence[str], n_groups: Optional[int] = None) -> List[int]:
    """Indices of the members sorted by their q index (q0 = lowest proxy first).

    Raises:
        ValueError: If a member has no ``-q{k}of{n}`` suffix, the n differ (or differ from n_groups), or the k are not
            0..n-1 exactly once.
    """
    parsed = []
    for s in selections:
        m = GROUP_RE.search(s)
        if not m:
            raise ValueError(f"selection {s!r} has no -q<k>of<n> suffix")
        parsed.append((int(m.group(1)), int(m.group(2))))
    ns = {n for _, n in parsed}
    if len(ns) != 1 or (n_groups is not None and ns != {int(n_groups)}):
        raise ValueError(f"group counts {sorted(ns)} in {list(selections)} (expected {n_groups})")
    ks = sorted(k for k, _ in parsed)
    if ks != list(range(len(selections))) or len(selections) != ns.pop():
        raise ValueError(f"group indices {ks} of {list(selections)} are not 0..n-1")
    return sorted(range(len(selections)), key=lambda i: parsed[i][0])


def lsq_weights(x: np.ndarray) -> np.ndarray:
    """w with w . t = the unweighted least-squares slope of t against x."""
    xc = np.asarray(x, float) - np.mean(x)
    den = float(xc @ xc)
    if den <= 0:
        return np.full(len(xc), np.nan)
    return xc / den


def ols_slope(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Unweighted least-squares slope of y against x along the last axis (vectorised over leading axes)."""
    xc = x - x.mean(axis=-1, keepdims=True)
    yc = y - y.mean(axis=-1, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.sum(xc * yc, axis=-1) / np.sum(xc * xc, axis=-1)


def chi2_const(vals: np.ndarray, samples: np.ndarray) -> Tuple[float, int, float]:
    """chi2 of constancy across G groups: the G - 1 contrasts against group 0, their jackknife covariance, Hartlap."""
    G = len(vals)
    if G < 2:
        return np.nan, 0, np.nan
    c = vals[1:] - vals[0]
    cs = samples[:, 1:] - samples[:, :1]
    C = tj.jackknife_covariance(cs)
    try:
        h = TS.hartlap(len(samples), G - 1)
        chi2 = float(c @ np.linalg.solve(C, c)) * h
    except (np.linalg.LinAlgError, ValueError):
        return np.nan, G - 1, np.nan
    return chi2, G - 1, float(sstats.chi2.sf(chi2, G - 1))


##################################################################################
# leakage regression (the core; tested on synthetic delete-one samples)

def fieller(d: float, n: float, Vdd: float, Vnn: float, Vdn: float, z: float) -> Tuple[float, float, str]:
    """Fieller confidence set of the ratio n / d of two jointly Gaussian quantities (variances Vdd, Vnn, covariance
    Vdn) at z standard deviations: {s : (n - s d)^2 <= z^2 Var(n - s d)}.

    Returns:
        (lo, hi, kind): kind 'bounded' (the interval [lo, hi]), 'unbounded: two rays' (s <= lo or s >= hi), or
        'unbounded: all slopes' (lo = -inf, hi = +inf).
    """
    a = d * d - z * z * Vdd
    b = d * n - z * z * Vdn
    c = n * n - z * z * Vnn
    disc = b * b - a * c
    if a > 0:
        r = np.sqrt(max(disc, 0.))
        return (b - r) / a, (b + r) / a, 'bounded'
    if disc <= 0 or a == 0:
        return -np.inf, np.inf, 'unbounded: all slopes'
    r = np.sqrt(disc)
    lo, hi = sorted(((b + r) / a, (b - r) / a))
    return lo, hi, 'unbounded: two rays'


def leakage_fit(xv: np.ndarray, xs: np.ndarray, yv: np.ndarray, ys: np.ndarray, x_full: float, xs_full: np.ndarray,
                y_full: float, ys_full: np.ndarray, snr_min: float, usable_snr_min: float = 5., n_mc: int = 4000,
                mc_seed: int = 0) -> Dict:
    """y_g = y_0 + s (x_g - mean x) across the groups, with the delete-one jackknife of the slope.

    ASSUMPTION of every leakage reading: the true y does not depend on the proxy at fixed M* and z; a real dependence
    (e.g. quiescent galaxies in more massive haloes at fixed M*) enters s exactly like leakage.

    Args:
        xv, yv: (G,) the groups' x (T220 or D) and y, in group order (lowest proxy first).
        xs, ys: (P, G) their delete-one-patch samples on the same patches.
        x_full, y_full: the full sample's x and y; xs_full, ys_full (P,) their samples on the same patches.
        snr_min: |x_highest - x_lowest| / err below this: not ``separated`` (s unconstrained).
        usable_snr_min: the separation from which the slope is quoted as usable (``usable``).

    Returns:
        Dict with s (OLS), s_err (delete-one jackknife), the Fieller sets (68%, 95%) of Delta y / Delta x between the
        extreme groups (for halves: the slope itself) from the 2x2 joint-jackknife covariance of (dx, dy), dx and its
        significance, separated / usable, x_reliability (NaN when not separated), the noise terms (corr_dx_dy,
        noise_slope = tr(H C_xy H) / tr(H C_xx H), null_expectation = tr(H C_xy H) / S_xx: the expected s with no
        leakage at all), the moment-corrected slope s_mc = (S_xy - tr(H C_xy H)) / (S_xx - tr(H C_xx H)) with its
        jackknife error, bias = s x_full, bias_frac = bias / y_full and the same from s_mc.
    """
    xv, yv = np.asarray(xv, float), np.asarray(yv, float)
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    P, G = xs.shape
    s = float(ols_slope(xv, yv))
    s_i = ols_slope(xs, ys)
    dx, dx_i = xv[-1] - xv[0], xs[:, -1] - xs[:, 0]
    dy, dy_i = yv[-1] - yv[0], ys[:, -1] - ys[:, 0]
    V = tj.jackknife_covariance(np.stack([dx_i, dy_i], axis=1))
    dx_err = float(np.sqrt(V[0, 0]))
    dx_snr = dx / dx_err if dx_err > 0 else np.nan
    separated = bool(np.isfinite(dx_snr) and abs(dx_snr) >= snr_min)
    usable = bool(np.isfinite(dx_snr) and abs(dx_snr) >= usable_snr_min)
    chi2, dof, pte = chi2_const(xv, xs)
    fin = np.isfinite(s_i)
    s_err = float(np.sqrt(jk_var(s_i))) if fin.all() else np.nan
    corr = float(V[0, 1] / np.sqrt(V[0, 0] * V[1, 1])) if V[0, 0] > 0 and V[1, 1] > 0 else np.nan
    f68, f95 = fieller(dx, dy, V[0, 0], V[1, 1], V[0, 1], 1.), fieller(dx, dy, V[0, 0], V[1, 1], V[0, 1], 1.959964)
    # noise terms (errors in both variables, correlated): H centres over the groups
    H = np.eye(G) - 1. / G
    Cj = tj.jackknife_covariance(np.concatenate([xs, ys], axis=1))
    tXX = float(np.trace(H @ Cj[:G, :G] @ H))
    tXY = float(np.trace(H @ Cj[:G, G:] @ H))
    Sxx = float(np.sum((xv - xv.mean()) ** 2))
    Sxy = float(np.sum((xv - xv.mean()) * (yv - yv.mean())))
    rel = 1. - tXX / Sxx if (Sxx > 0 and separated) else np.nan
    noise_slope = tXY / tXX if tXX > 0 else np.nan
    null_exp = tXY / Sxx if Sxx > 0 else np.nan
    xc_i = xs - xs.mean(axis=1, keepdims=True)
    Sxx_i = np.sum(xc_i ** 2, axis=1)
    Sxy_i = np.sum(xc_i * (ys - ys.mean(axis=1, keepdims=True)), axis=1)
    with np.errstate(divide='ignore', invalid='ignore'):
        s_mc = (Sxy - tXY) / (Sxx - tXX) if Sxx - tXX > 0 else np.nan
        s_mc_i = (Sxy_i - tXY) / (Sxx_i - tXX)
    s_mc_err = float(np.sqrt(jk_var(s_mc_i))) if np.isfinite(s_mc) and np.all(Sxx_i - tXX > 0) else np.nan
    # parametric simulation of the estimator from the joint jackknife covariance of the 2G vector (x_g, y_g), the
    # observed x as the truth: its mean with no leakage (null_expectation_mc) and its bias at s (bias-corrected s_bc)
    rng = np.random.default_rng(mc_seed)
    try:
        E = rng.multivariate_normal(np.zeros(2 * G), Cj, size=n_mc, method='eigh')
    except (np.linalg.LinAlgError, ValueError):
        E = None
    if E is not None and n_mc > 0:
        xsim = xv[None] + E[:, :G]
        with np.errstate(divide='ignore', invalid='ignore'):
            s0 = ols_slope(xsim, E[:, G:])
            s1 = ols_slope(xsim, s * xv[None] + E[:, G:])
        null_mc = float(np.nanmean(s0))
        s_bc = 2. * s - float(np.nanmean(s1))
        frac_nonpos = float(np.mean(np.sign(xsim[:, -1] - xsim[:, 0]) != np.sign(dx)))
    else:
        null_mc = s_bc = frac_nonpos = np.nan
    xf, yf = np.asarray(xs_full, float), np.asarray(ys_full, float)
    bias, bias_i = s * x_full, s_i * xf
    with np.errstate(divide='ignore', invalid='ignore'):
        frac, frac_i = bias / y_full, bias_i / yf
        frac_mc, frac_mc_i = s_mc * x_full / y_full, s_mc_i * xf / yf
    ok = lambda a: bool(np.all(np.isfinite(a)))
    return {'s': s, 's_err': s_err, 's_snr': s / s_err if s_err and np.isfinite(s_err) else np.nan,
            's_jk_mean': float(np.mean(s_i)) if fin.all() else np.nan,
            'fieller68_lo': f68[0], 'fieller68_hi': f68[1], 'fieller68_kind': f68[2],
            'fieller95_lo': f95[0], 'fieller95_hi': f95[1], 'fieller95_kind': f95[2],
            'y0': float(np.mean(yv)), 'x_mean': float(np.mean(xv)), 'dx': dx, 'dx_err': dx_err, 'dx_snr': dx_snr,
            'dy': dy, 'dy_err': float(np.sqrt(V[1, 1])),
            'separated': separated, 'usable': usable, 'x_chi2': chi2, 'x_dof': dof, 'x_pte': pte,
            'x_reliability': rel, 'corr_dx_dy': corr, 'noise_slope': noise_slope, 'null_expectation': null_exp,
            'null_expectation_mc': null_mc, 's_bc': s_bc, 'mc_frac_dx_sign_flip': frac_nonpos,
            's_mc': s_mc, 's_mc_err': s_mc_err,
            'x_full': float(x_full), 'y_full': float(y_full),
            'bias': float(bias), 'bias_err': float(np.sqrt(jk_var(bias_i))) if ok(bias_i) else np.nan,
            'bias_frac': float(frac), 'bias_frac_err': float(np.sqrt(jk_var(frac_i))) if ok(frac_i) else np.nan,
            'bias_frac_mc': float(frac_mc), 'bias_frac_mc_err': float(np.sqrt(jk_var(frac_mc_i))) if ok(frac_mc_i) and np.isfinite(frac_mc) else np.nan,
            'n_patch': P}


##################################################################################
# inputs

def group_file(cfg: Dict, sample: str, filt: Dict, group: str, overrides: Dict) -> Tuple[Optional[str], str, str]:
    """(path, status, note) of a joint-group file; status 'ok', 'not_configured' (the stack config has no such group,
    e.g. BGS has no dust groups) or 'missing' (no config or no file yet)."""
    if filt.get('group_file'):
        p = fmt(filt['group_file'], cfg, sample=sample, cat=cat_name(cfg, sample), group=group)
        return (p, 'ok', '') if os.path.isfile(p) else (None, 'missing', f"{p} missing")
    sc = overrides.get((sample, filt['name'])) or fmt(filt['stack_config'], cfg, sample=sample)
    sc = sc if os.path.isabs(sc) else os.path.join(HERE, sc)
    if not os.path.isfile(sc):
        return None, 'missing', f"stack config {sc} missing"
    try:
        p = tj.tsz_group_path(sc, group)
    except KeyError as e:
        return None, 'not_configured', f"no joint group {group!r} in {sc} ({str(e)[:80]}...)"
    if not os.path.isfile(p):
        return None, 'missing', f"{p} missing (stack config {sc})"
    return p, 'ok', ''


def ksz_file(cfg: Dict, sample: str, filt: Dict, override: Optional[str]) -> str:
    return fmt(override or cfg['ksz']['file'], cfg, sample=sample, filter=filt['name'], cat=cat_name(cfg, sample))


class GroupInfo:
    """The per-group descriptions of the selection summaries (cached CSVs)."""

    def __init__(self, cfg: Dict, missing: List[str]):
        self.cfg = cfg
        ss = cfg.get('selections_summary', {})
        self.groups, self.matching = [], []
        for key, attr in (('groups_csv', 'groups'), ('matching_csv', 'matching')):
            p = fmt(ss[key], cfg) if ss.get(key) else None
            if p and os.path.isfile(p):
                setattr(self, attr, read_csv(p))
                setattr(self, attr + '_path', p)
            else:
                setattr(self, attr + '_path', None)
                missing.append(f"selection summary {key}: {p} missing (group descriptions / matching left empty)")

    @staticmethod
    def _f(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return np.nan

    def group_rows(self, cat: str, split: Dict, members: Sequence[str], missing: List[str]) -> List[Dict]:
        """Per member (in the given order) a dict of GROUP_META_COLS (NaN where unknown)."""
        out = []
        for sel in members:
            k = int(GROUP_RE.search(sel).group(1))
            r = [x for x in self.groups if x.get('cat_name') == cat and x.get('proxy') == split['proxy']
                 and x.get('cells_tag') == split.get('cells_tag', 'm40') and int(x.get('n_groups', -1)) == split['n_groups']
                 and int(x.get('group', -1)) == k]
            d = {c: (self._f(r[0].get(c)) if r else np.nan) for c in GROUP_META_COLS}
            if not r:
                d['proxy_median'] = self._median_from_selection(cat, sel, missing)
                if self.groups:
                    missing.append(f"{cat}/{sel}: not in {self.groups_path}")
            out.append(d)
        return out

    def _median_from_selection(self, cat: str, sel: str, missing: List[str]) -> float:
        t = self.cfg.get('selections_summary', {}).get('selection_file')
        p = fmt(t, self.cfg, cat=cat, sel=sel) if t else None
        if not p or not os.path.isfile(p):
            missing.append(f"{cat}/{sel}: no proxy median (no summary row, selection file {p} missing)")
            return np.nan
        with np.load(p, allow_pickle=False) as f:
            keep = np.asarray(f['keep'], bool)
            if 'cell' in f.files:
                keep &= np.asarray(f['cell']) >= 0
            return float(np.nanmedian(np.asarray(f['proxy'], float)[keep])) if 'proxy' in f.files else np.nan

    def matching_row(self, cat: str, split: Dict) -> Dict:
        r = [x for x in self.matching if x.get('cat_name') == cat and x.get('proxy') == split['proxy']
             and x.get('cells_tag') == split.get('cells_tag', 'm40') and int(x.get('n_groups', -1)) == split['n_groups']]
        return {c: (self._f(r[0].get(c)) if r else np.nan) for c in MATCH_COLS}


def mass_bin_means(cfg: Dict, cat: str, members: Sequence[str], missing: List[str]) -> Optional[np.ndarray]:
    """Mean log M* of the stellar-mass bins (mass_pct_{cat}.json), in the members' order."""
    p = fmt(cfg['mass']['json'], cfg, cat=cat)
    if not os.path.isfile(p):
        missing.append(f"{cat}: {p} missing (no residual-mass systematic)")
        return None
    with open(p) as f:
        bins = {b['sel_name']: b for b in json.load(f)['bins']}
    if any(m not in bins for m in members):
        missing.append(f"{cat}: {p} lacks {[m for m in members if m not in bins]}")
        return None
    return np.array([float(bins[m]['logmstar_mean']) for m in members])


##################################################################################
# tSZ routes: fixed linear maps of the file's extended vector [members (S, K, n) ; full (K, n)]

def ext_stat(g: Dict) -> tj.JKStat:
    """The members' and the full sample's profiles as one JKStat (shared patches; bootstrap cross-covariance)."""
    P = len(g['jk_patch_ids'])
    v = np.concatenate([g['profile'].ravel(), g['full_profile'].ravel()])
    s = np.concatenate([g['jk_samples'].reshape(P, -1), g['full_jk_samples'].reshape(P, -1)], axis=1)
    X = g['full_cov_boot_cross']
    cb = np.block([[g['cov_boot'], X], [X.T, g['full_cov_boot']]])
    return tj.JKStat(v, s, g['jk_patch_ids'], g['patch_key'], [], cb)


def member_index(g: Dict, j: int, ks: Sequence[int]) -> np.ndarray:
    """Indices into the extended vector of member j (j = S: the full sample), maps ks, all bins, map-major."""
    S, K, n = g['profile'].shape
    if j < S:
        return np.array([(j * K + k) * n + i for k in ks for i in range(n)])
    return np.array([S * K * n + k * n + i for k in ks for i in range(n)])


def analysis_maps(cfg: Dict) -> List[str]:
    return list(cfg['data']['ymaps']) + [cfg['data']['bands'][b] for b in tsz_sed.BANDS]


def member_st(g: Dict, ext: tj.JKStat, j: int, maps: Sequence[str]) -> Dict:
    """The st dict of tsz_hole_compare.level1_route for member j (j = S: the full sample)."""
    ks = [g['map_tags'].index(t) for t in maps]
    idx = member_index(g, j, ks)
    return {'x': ext.value[idx], 'C': tj.jackknife_covariance(ext.samples[:, idx]), 'maps': list(maps),
            'n': g['profile'].shape[2], 'radii': g['radii'], 'n_patch': int(g['n_patch']), 'path': g['path'],
            'idx': idx}


def route_matrices(g: Dict, ext: tj.JKStat, cfg: Dict, ctx: Optional[Dict], six: Optional[Tuple[float, float]],
                   missing: List[str], what: str) -> Tuple[Dict[str, List[np.ndarray]], List[Dict]]:
    """Per route, per member j = 0..S (S = the full sample), a matrix A (n bins x len(ext)): the route's per-bin
    values are A @ ext (rows of NaN for bins where the route is undefined). Also the fit diagnostics."""
    S, K, n = g['profile'].shape
    L = len(ext.value)
    maps = [t for t in analysis_maps(cfg) if t in g['map_tags']]
    absent = [t for t in analysis_maps(cfg) if t not in g['map_tags']]
    if absent:
        missing.append(f"{what}: maps {absent} not in {g['path']}")
    out: Dict[str, List[np.ndarray]] = {}
    for t in maps:
        name = f"y:{t}" if t in cfg['data']['ymaps'] else \
            'T:' + next(b for b, tag in cfg['data']['bands'].items() if tag == t)
        out[name] = []
        for j in range(S + 1):
            A = np.zeros((n, L))
            A[np.arange(n), member_index(g, j, [g['map_tags'].index(t)])] = 1.
            out[name].append(A)
    diag: List[Dict] = []
    bmaps = [cfg['data']['bands'][b] for b in tsz_sed.BANDS]
    if ctx is None or any(t not in maps for t in bmaps):
        if ctx is not None:
            missing.append(f"{what}: three-band fits skipped (bands missing)")
        return add_differences(out, cfg), diag
    sts = [member_st(g, ext, j, maps) for j in range(S + 1)]
    names = list(g['selections']) + [FULL]
    io = HC.outer_bins(g['radii'], cfg['data']['r_min'])
    sel_outer = np.zeros(n, bool)
    sel_outer[io] = True

    def operator(st, beta, T_d, sel):
        bidx = np.concatenate([np.arange(maps.index(t) * n, (maps.index(t) + 1) * n) for t in bmaps])
        Cb = st['C'][np.ix_(bidx, bidx)]
        G, gi = tsz_sed.level1_operator(Cb, ctx['bands'], ctx['const'], T_d, beta, sel, ctx['conv'], ctx['nu_ref'])
        bins = np.arange(n) if sel is None else np.flatnonzero(sel)
        ns = len(bins)
        Ay, AD = np.full((n, L), np.nan), np.full((n, L), np.nan)
        Ay[bins], AD[bins] = 0., 0.
        cols = st['idx'][bidx[gi]]
        Ay[np.ix_(bins, cols)] = G[:ns]
        AD[np.ix_(bins, cols)] = G[ns:2 * ns]
        return Ay, AD

    if six is None:
        missing.append(f"{what}: no six-band (beta, T_d) in {cfg['sed']['fit_summary']}: L1six skipped")
    else:
        out['L1six'], out['D:L1six'] = [], []
        for j, st in enumerate(sts):
            r = HC.level1_route(st, cfg, ctx, six[0], six[1])      # checks the operator against level1_fit
            Ay, AD = operator(st, six[0], six[1], None)
            if not np.allclose(Ay[io] @ ext.value, r['M'] @ st['x'], rtol=1e-8, atol=1e-8 * np.max(np.abs(r['y']))):
                raise ValueError(f"{what}/{names[j]}: L1six operator does not reproduce level1_route")
            out['L1six'].append(Ay)
            out['D:L1six'].append(AD)
            diag.append({'route': 'L1six', 'member': names[j], 'beta': six[0], 'T_d': six[1], 'chi2': r['chi2'],
                         'dof': r['dof'], 'pte': float(sstats.chi2.sf(r['chi2'], r['dof'])) if r['dof'] > 0 else np.nan,
                         'hartlap': r['hartlap'], 'n_bins_fit': r['n_bins_fit']})
    td = ctx['free_td']
    rf = HC.level1_route(sts[S], cfg, ctx, None, td, outer_only=True)
    beta_full = rf['beta']
    out['L1free_outer6'], out['D:L1free_outer6'] = [], []
    for j, st in enumerate(sts):
        r = HC.level1_route(st, cfg, ctx, beta_full, td, outer_only=True)
        Ay, AD = operator(st, beta_full, td, sel_outer)
        if not np.allclose(Ay[io] @ ext.value, r['M'] @ st['x'], rtol=1e-8, atol=1e-8 * np.max(np.abs(r['y']))):
            raise ValueError(f"{what}/{names[j]}: L1free_outer6 operator does not reproduce level1_route")
        out['L1free_outer6'].append(Ay)
        out['D:L1free_outer6'].append(AD)
        own = rf if j == S else HC.level1_route(st, cfg, ctx, None, td, outer_only=True)
        diag.append({'route': 'L1free_outer6', 'member': names[j], 'beta': beta_full, 'T_d': td, 'chi2': r['chi2'],
                     'dof': r['dof'], 'pte': float(sstats.chi2.sf(r['chi2'], r['dof'])) if r['dof'] > 0 else np.nan,
                     'hartlap': r['hartlap'], 'n_bins_fit': r['n_bins_fit'], 'beta_own_free': own['beta'],
                     'beta_own_lo': own['beta_lo'], 'beta_own_hi': own['beta_hi'],
                     'beta_own_interval': own['beta_interval'], 'beta_own_at_grid_edge': own['free_at_grid_edge']})
    return add_differences(out, cfg), diag


DIFF_ROUTES = (('ydiff:fid-cib', 0, 'y1'), ('ydiff:fid-L1six', 0, 'L1six'), ('ydiff:cib-L1six', 1, 'L1six'))


def add_differences(out: Dict[str, List[np.ndarray]], cfg: Dict) -> Dict[str, List[np.ndarray]]:
    """Difference routes, per group and bin (fixed linear maps like the others): 'ydiff:fid-cib' = y on the first y
    map minus y on the second (cfg data.ymaps; the true tSZ cancels, what remains is the differential leakage between
    the two maps, plus noise), 'ydiff:fid-L1six' and 'ydiff:cib-L1six' = each y map minus the fixed-spectrum
    three-band y."""
    ym = [f"y:{t}" for t in cfg['data']['ymaps']]
    for name, ia, b in DIFF_ROUTES:
        rb = ym[1] if b == 'y1' else b
        if ym[ia] in out and rb in out:
            out[name] = [A - B for A, B in zip(out[ym[ia]], out[rb])]
    return out


def region_bins(radii: np.ndarray, r_min: float, region: str) -> np.ndarray:
    io = HC.outer_bins(radii, r_min)
    return io if region == 'outer' else np.setdiff1d(np.arange(len(radii)), io)


def random_ext(g: Dict) -> np.ndarray:
    """The common random term r at every member's and the full sample's slot of the extended vector (each profile is
    data - r)."""
    S = g['profile'].shape[0]
    r = np.asarray(g['random_profile'], float)
    return np.concatenate([np.tile(r.ravel(), S), r.ravel()])


def tsz_region_stats(g: Dict, ext: tj.JKStat, routes: Dict[str, List[np.ndarray]], region: str,
                     r_min: float, missing: Optional[List[str]] = None, what: str = '') -> Dict[str, Dict]:
    """Per route: {'value' (S+1,), 'samples' (P, S+1), 'cov_boot' (S+1, S+1), 'random' (S+1,): the common random
    term's part of each value (it enters with a minus sign), 'patch_key', 'patch_ids'} of the region's sums (last =
    full). A route undefined in the region by design (every row NaN: L1free_outer6 inside) is skipped silently; one
    with some non-finite weights is dropped and reported in missing."""
    b = region_bins(g['radii'], r_min, region)
    out = {}
    if not len(b):
        return out
    rext = random_ext(g)
    for name, As in routes.items():
        W = np.stack([A[b].sum(axis=0) for A in As])
        if not np.all(np.isfinite(W)):
            if missing is not None and not all(np.all(np.isnan(A[b])) for A in As):
                missing.append(f"{what}/{region}: route {name} dropped (non-finite weights)")
            continue
        st = ext.linear(W)
        out[name] = {'value': st.value, 'samples': st.samples, 'cov_boot': st.cov_boot, 'patch_key': st.patch_key,
                     'patch_ids': st.patch_ids, 'random': W @ rext}
    return out


def counts_of(g: Dict, route: str, cfg: Dict) -> np.ndarray:
    """Stacked objects per member (and the full sample) on the route's map (the f220 map for three-band routes)."""
    if route.startswith('y:'):
        t = route[2:]
    elif route.startswith('T:'):
        t = cfg['data']['bands'][route[2:]]
    else:
        t = cfg['data']['bands']['f220']
    k = g['map_tags'].index(t)
    return np.concatenate([g['counts'][:, k], [g['full_counts'][k]]]) if 'full_counts' in g else \
        np.concatenate([g['counts'][:, k], [np.nan]])


def ksz_region_stats(path: str, members: Sequence[str], conventions: Sequence[str], region: str, r_min: float,
                     missing: List[str], what: str) -> Tuple[Dict[str, Dict], Dict[str, np.ndarray]]:
    """Per convention 'tau|<conv>': the region's tau sums of the members and the full sample (last)."""
    out, ns = {}, {}
    for conv in conventions:
        try:
            k = tj.load_ksz_group(path, list(members) + [None], conv)
        except (ValueError, KeyError) as e:
            missing.append(f"{what}: kSZ {conv}: {e}")
            continue
        b = region_bins(k['radii'], r_min, region)
        if not len(b):
            continue
        S1, nk = k['profile'].shape
        M = np.zeros((S1, S1 * nk))
        for j in range(S1):
            M[j, j * nk + b] = 1.
        st = k['stat'].linear(M)
        out[f"tau|{conv}"] = {'value': st.value, 'samples': st.samples, 'cov_boot': st.cov_boot,
                              'patch_key': st.patch_key, 'patch_ids': st.patch_ids}
        ns[f"tau|{conv}"] = np.asarray(k['n_stacked'], float)
    return out, ns


def profile_rows(base: Dict, g: Dict, ext: tj.JKStat, routes: Dict[str, List[np.ndarray]], order: Sequence[int],
                 kpath: Optional[str], conventions: Sequence[str], missing: List[str], what: str) -> List[Dict]:
    """Per route, group (q order, then the full sample) and radial bin: the value with err_jk and err_boot."""
    out = []
    names = [g['selections'][i] for i in order] + [FULL]
    jj = list(order) + [len(order)]
    for route, As in routes.items():
        for pos, j in enumerate(jj):
            A = As[j]
            ok = np.all(np.isfinite(A), axis=1)
            if not ok.any():
                continue
            st = ext.linear(A[ok])
            ej = np.sqrt(np.diag(st.cov_jk()))
            eb = np.sqrt(np.clip(np.diag(st.cov_boot), 0, None))
            for b, i in enumerate(np.flatnonzero(ok)):
                out.append(dict(base, tracer=route, unit=unit_of(route), group=FULL if pos == len(order) else pos,
                                selection=names[pos], R0_arcmin=float(g['radii'][i]), value=float(st.value[b]),
                                err_jk=float(ej[b]), err_boot=float(eb[b])))
    if kpath and os.path.isfile(kpath):
        for conv in conventions:
            try:
                k = tj.load_ksz_group(kpath, [g['selections'][i] for i in order] + [None], conv)
            except (ValueError, KeyError):
                continue      # reported by ksz_region_stats
            S1, nk = k['profile'].shape
            ej = np.sqrt(np.diag(k['cov_jk'])).reshape(S1, nk)
            eb = np.sqrt(np.clip(np.diag(k['cov_boot']), 0, None)).reshape(S1, nk)
            for pos in range(S1):
                for i in range(nk):
                    out.append(dict(base, tracer=f"tau|{conv}", unit='tau', group=FULL if pos == S1 - 1 else pos,
                                    selection=names[pos], R0_arcmin=float(k['radii'][i]), value=float(k['profile'][pos, i]),
                                    err_jk=float(ej[pos, i]), err_boot=float(eb[pos, i])))
    return out


def profile_diff_rows(base: Dict, g: Dict, ext: tj.JKStat, routes: Dict[str, List[np.ndarray]], order: Sequence[int],
                      kpath: Optional[str], conventions: Sequence[str]) -> List[Dict]:
    """Per route and radial bin: the highest-proxy group minus the lowest (joint jackknife), next to the full sample's
    value in that bin (is the difference concentrated in the inner bins, or shaped like the signal?)."""
    out = []
    hi, lo, S = order[-1], order[0], len(order)
    for route, As in routes.items():
        D = As[hi] - As[lo]
        ok = np.all(np.isfinite(D), axis=1) & np.all(np.isfinite(As[S]), axis=1)
        if not ok.any():
            continue
        st = ext.linear(np.vstack([D[ok], As[S][ok]]))
        m = int(ok.sum())
        e = np.sqrt(jk_var(st.samples))
        eb = np.sqrt(np.clip(np.diag(st.cov_boot), 0, None))
        for b, i in enumerate(np.flatnonzero(ok)):
            v, f = float(st.value[b]), float(st.value[m + b])
            out.append(dict(base, tracer=route, unit=unit_of(route), R0_arcmin=float(g['radii'][i]), hilo=v,
                            hilo_err_jk=float(e[b]), hilo_err_boot=float(eb[b]),
                            hilo_snr=v / e[b] if e[b] > 0 else np.nan, full=f, full_err_jk=float(e[m + b]),
                            hilo_over_full=v / f if f else np.nan))
    if kpath and os.path.isfile(kpath):
        for conv in conventions:
            try:
                k = tj.load_ksz_group(kpath, [g['selections'][i] for i in order] + [None], conv)
            except (ValueError, KeyError):
                continue
            S1, nk = k['profile'].shape
            sm = k['jk_samples']
            for i in range(nk):
                v = float(k['profile'][S1 - 2, i] - k['profile'][0, i])
                e = float(np.sqrt(jk_var(sm[:, S1 - 2, i] - sm[:, 0, i])))
                f = float(k['profile'][S1 - 1, i])
                out.append(dict(base, tracer=f"tau|{conv}", unit='tau', R0_arcmin=float(k['radii'][i]), hilo=v,
                                hilo_err_jk=e, hilo_snr=v / e if e > 0 else np.nan, full=f,
                                full_err_jk=float(np.sqrt(jk_var(sm[:, S1 - 1, i]))), hilo_over_full=v / f if f else np.nan))
    return out


def ratio_stat(num: Dict, den: Dict, G: int) -> Dict:
    """num / den per group (G groups, then the full sample) and the highest-minus-lowest difference of the ratios.

    Joint jackknife when num and den share the patch definition (tsz_joint_io.combine: samples on the union of the
    patches), else the delta method with each one's own jackknife covariance (num and den independent, their
    correlation ignored; stated in 'note')."""
    a = tj.JKStat(num['value'], num['samples'], num['patch_ids'], num['patch_key'])
    b = tj.JKStat(den['value'], den['samples'], den['patch_ids'], den['patch_key'])
    c = tj.combine(a, b, 'ratio')
    C = c['cov_jk'] if c['joint'] else c['cov_lin']
    w = np.zeros(G + 1)
    w[G - 1], w[0] = 1., -1.
    err = np.sqrt(np.clip(np.diag(C), 0, None))
    hv, he = float(w @ c['value']), float(np.sqrt(max(w @ C @ w, 0.)))
    return {'value': c['value'], 'err': err, 'hilo': hv, 'hilo_err': he, 'joint': c['joint'], 'note': c['note']}


def unit_of(route: str) -> str:
    if route.startswith('tau'):
        return 'tau'
    if route.startswith('T:') or route.startswith('D:'):
        return 'uK'
    return 'y'


##################################################################################
# per (sample, filter, split, region)

def lin(q: Dict, w: np.ndarray) -> Tuple[float, float, float]:
    """(value, err_jk, err_boot) of w . (the members' values), members in q's order."""
    v = float(w @ q['value'])
    ej = float(np.sqrt(jk_var(q['samples'] @ w)))
    eb = float(np.sqrt(max(w @ q['cov_boot'] @ w, 0.))) if q.get('cov_boot') is not None else np.nan
    return v, ej, eb


def reorder(q: Dict, order: Sequence[int]) -> Dict:
    """The members in group order, then the full sample (last)."""
    idx = list(order) + [len(q['value']) - 1]
    return {'value': q['value'][idx], 'samples': q['samples'][:, idx],
            'cov_boot': None if q['cov_boot'] is None else q['cov_boot'][np.ix_(idx, idx)],
            'patch_key': q.get('patch_key'), 'patch_ids': q.get('patch_ids'),
            'random': None if q.get('random') is None else np.asarray(q['random'])[idx]}


def mass_slope_for(qm: Optional[Dict], route: str, logm: Optional[np.ndarray]) -> Optional[Dict]:
    """d(route) / d log M* from the stellar-mass bins: (value, err_jk, err_boot) and d ln / d log M* (over full)."""
    if qm is None or route not in qm or logm is None:
        return None
    q = qm[route]
    S = len(logm)
    w = np.zeros(S + 1)
    w[:S] = lsq_weights(logm)
    m, mj, mb = lin(q, w)
    m_i = q['samples'] @ w
    f, f_i = q['value'][-1], q['samples'][:, -1]
    with np.errstate(divide='ignore', invalid='ignore'):
        dl, dl_i = m / f, m_i / f_i
    return {'slope': m, 'slope_err_jk': mj, 'slope_err_boot': mb, 'dln_dlogm': dl,
            'dln_dlogm_err_jk': float(np.sqrt(jk_var(dl_i))) if np.isfinite(dl_i).all() else np.nan,
            'full': f, 'patch_key': q.get('patch_key')}


def analyse_split(ctx_rows: Dict, base: Dict, qs: Dict[str, Dict], counts: Dict[str, np.ndarray], gmeta: List[Dict],
                  match: Dict, mass: Dict[str, Optional[Dict]], members: List[str], cfg: Dict) -> None:
    """Fill the rows of every table for one (sample, filter, split, region); qs already in group order."""
    G = len(members)
    pm = np.array([d['proxy_median'] for d in gmeta], float)
    lm = np.array([d['logmstar_mean'] for d in gmeta], float)
    w_hilo = np.zeros(G + 1)
    w_hilo[G - 1], w_hilo[0] = 1., -1.
    w_tr = np.zeros(G + 1)
    w_tr[:G] = lsq_weights(pm) if np.all(np.isfinite(pm)) else np.nan
    lm_trend = float(lsq_weights(pm) @ lm) if np.all(np.isfinite(pm)) and np.all(np.isfinite(lm)) else np.nan
    dlm = lm - lm[0]
    for route, q in qs.items():
        ms = mass.get(route)
        for j in range(G + 1):
            w = np.zeros(G + 1)
            w[j] = 1.
            v, ej, eb = lin(q, w)
            row = dict(base, tracer=route, unit=unit_of(route), group=FULL if j == G else j,
                       selection=FULL if j == G else members[j], value=v, err_jk=ej, err_boot=eb,
                       n_stacked=counts.get(route, np.full(G + 1, np.nan))[j])
            if j < G:
                row.update({f"sel_{c}": gmeta[j][c] for c in GROUP_META_COLS})
                if j > 0:
                    d, dj, _ = lin(q, np.eye(G + 1)[j] - np.eye(G + 1)[0])
                    row.update(diff_vs_lowest=d, diff_vs_lowest_err_jk=dj)
                row['dlogmstar_vs_lowest'] = dlm[j]
                if ms is not None:
                    row['mass_expected_diff_vs_lowest'] = ms['slope'] * dlm[j]
                    row['mass_expected_diff_err'] = abs(dlm[j]) * ms['slope_err_jk']
            ctx_rows['groups'].append(row)
        hv, hj, hb = lin(q, w_hilo)
        tv, tj_, tb = lin(q, w_tr) if np.all(np.isfinite(w_tr)) else (np.nan,) * 3
        chi2, dof, pte = chi2_const(q['value'][:G], q['samples'][:, :G])
        full = q['value'][G]
        hilo_i = q['samples'] @ w_hilo
        dr = dict(base, tracer=route, unit=unit_of(route), n_groups=G, full=full,
                  full_err_jk=float(np.sqrt(jk_var(q['samples'][:, G]))),
                  hilo=hv, hilo_err_jk=hj, hilo_err_boot=hb, hilo_snr=hv / hj if hj > 0 else np.nan,
                  hilo_over_full=hv / full if full else np.nan,
                  hilo_over_full_err_jk=float(np.sqrt(jk_var(hilo_i / q['samples'][:, G]))) if full else np.nan,
                  trend_per_proxy=tv, trend_err_jk=tj_, trend_err_boot=tb,
                  trend_snr=tv / tj_ if tj_ and np.isfinite(tj_) and tj_ > 0 else np.nan,
                  chi2_const=chi2, dof_const=dof, pte_const=pte,
                  proxy_median_lowest=pm[0], proxy_median_highest=pm[-1])
        if q.get('random') is not None:      # the common random term enters every value as - W r
            dr['random_part_hilo_over_err'] = float(-w_hilo @ q['random']) / hj if hj > 0 else np.nan
        if ms is not None:
            dr.update(mass_slope=ms['slope'], mass_slope_err_jk=ms['slope_err_jk'],
                      mass_expected_hilo=ms['slope'] * dlm[-1], mass_expected_hilo_err=abs(dlm[-1]) * ms['slope_err_jk'],
                      mass_expected_trend=ms['slope'] * lm_trend)
        dr.update({f"match_{c}": v for c, v in match.items()})
        ctx_rows['differences'].append(dr)
    # does the proxy work: the 220 GHz (and D) separation
    for xr in cfg['regression']['x']:
        if xr not in qs:
            continue
        q = qs[xr]
        hv, hj, _ = lin(q, w_hilo)
        chi2, dof, pte = chi2_const(q['value'][:G], q['samples'][:, :G])
        snr = hv / hj if hj > 0 else np.nan
        ctx_rows['proxy_works'].append(dict(base, x=xr, n_groups=G, x_lowest=q['value'][0], x_highest=q['value'][G - 1],
                                            hilo=hv, hilo_err_jk=hj, hilo_snr=snr, chi2_const=chi2, dof_const=dof,
                                            pte_const=pte, separated=bool(np.isfinite(snr) and abs(snr) >= cfg['regression']['separation_snr_min']),
                                            x_full=q['value'][G]))
    # leakage regression
    for xr in cfg['regression']['x']:
        for yr in cfg['regression']['y']:
            if xr not in qs or yr not in qs:
                continue
            qx, qy = qs[xr], qs[yr]
            if qx.get('patch_key') != qy.get('patch_key'):
                continue
            smin = cfg['regression']['separation_snr_min']
            umin = cfg['regression'].get('usable_snr_min', 5.)
            # the full-sample y of a difference route's bias fraction: the first y map's (the difference itself is ~0)
            qf = qs.get(f"y:{cfg['data']['ymaps'][0]}", qy) if yr.startswith('ydiff') else qy
            r = leakage_fit(qx['value'][:G], qx['samples'][:, :G], qy['value'][:G], qy['samples'][:, :G],
                            qx['value'][G], qx['samples'][:, G], qf['value'][G], qf['samples'][:, G], smin, umin)
            if not r['separated']:
                flag = f"proxy does not separate {xr} (|dx|/err = {abs(r['dx_snr']):.2f} < {smin:g}): s unconstrained"
            elif not r['usable']:
                flag = f"|dx|/err = {abs(r['dx_snr']):.2f} < {umin:g}: s not quoted (attenuated, use the Fieller set)"
            else:
                flag = ''
            row = dict(base, x=xr, y=yr, n_groups=G,
                       method='OLS across groups; err: refit per delete-one sample; Fieller on the extreme groups'
                              + (' (= the slope for halves)' if G == 2 else ''),
                       assumption='true y independent of the proxy at fixed M* and z',
                       **{k: v for k, v in r.items()}, flag=flag)
            ctx_rows['leakage'].append(row)
    # y / tau per group (y and tau on different patches: delta method, independent)
    for yr in cfg.get('ratio', {}).get('y', []):
        for tr in [k for k in qs if k.startswith('tau|')]:
            if yr not in qs:
                continue
            rt = ratio_stat(qs[yr], qs[tr], G)
            for j in range(G + 1):
                ctx_rows['y_over_tau'].append(dict(base, y=yr, tau=tr, n_groups=G, group=FULL if j == G else j,
                                                   selection=FULL if j == G else members[j], value=float(rt['value'][j]),
                                                   err=float(rt['err'][j]),
                                                   hilo=rt['hilo'], hilo_err=rt['hilo_err'],
                                                   hilo_snr=rt['hilo'] / rt['hilo_err'] if rt['hilo_err'] > 0 else np.nan,
                                                   joint=rt['joint'], note=rt['note']))


##################################################################################
# lensing in the same groups, and the separation of a halo-mass difference from leakage

def lensing_path(cfg: Dict, key: str, sample: str, **kw) -> str:
    lc = cfg['lensing']
    return fmt(lc[key], cfg, bin=lc['sample_bin'][sample], **kw)


def load_lensing_product(path: str) -> Dict:
    """A DeltaSigma product of DESIxHSC-Lensing (HDU 1: nine radial rows): ds [comoving Msun / pc^2, lens magnification
    removed] = ds_nolm - ds_lm, its delete-one-field samples (ds_jk holds ds_nolm: ds_lm, a fixed model term, is
    subtracted so the samples scatter around ds), cov, rp, and the header (JK_HASH, SM_NL, SM_NLP, ...)."""
    from astropy.io import fits
    with fits.open(path) as h:
        d, hd = h[1].data, h[1].header
        cols = d.columns.names
        out = {'ds': np.asarray(d['ds'], float), 'cov': np.asarray(d['cov'], float), 'rp': np.asarray(d['rp'], float),
               'header': {k: hd[k] for k in hd if k[:3] in ('SM_', 'GS_', 'JK_', 'MP_')}, 'path': os.path.realpath(path)}
        if 'ds_jk' in cols:
            lm = np.asarray(d['ds_lm'], float) if 'ds_lm' in cols else np.zeros(len(out['ds']))
            out['jk'] = (np.asarray(d['ds_jk'], float) - lm[:, None]).T          # (P, 9)
    return out


def lensing_split(cfg: Dict, sample: str, split: Dict, missing: List[str]) -> Optional[Dict]:
    """The lensing products of the groups of one split (q order) on shared jackknife fields.

    Returns:
        None (with a note in missing) if a product is absent or the groups do not share JK_HASH (refused); else
        {'members', 'products', 'stats' (the stats YAML per group or None), 'jk_hash', 'P', 'jointcov_dev' (the
        largest scaled deviation of the jackknife covariance of the samples from the joint_cov file, NaN if absent)}.
    """
    lc = cfg.get('lensing')
    if not lc or sample not in lc.get('sample_bin', {}):
        return None
    n, proxy = split['n_groups'], split['proxy']
    mem = [f"dust-{proxy}-m40-q{k}of{n}" for k in range(n)]
    prods, stats = [], []
    for k in range(n):
        p = lensing_path(cfg, 'product', sample, proxy=proxy, n=n, k=k)
        if not os.path.isfile(p):
            missing.append(f"{sample}/{split['group']}: lensing {p} missing")
            return None
        prods.append(load_lensing_product(p))
        sp = lensing_path(cfg, 'stats', sample, proxy=proxy, n=n, k=k)
        stats.append(yaml.safe_load(open(sp)) if os.path.isfile(sp) else None)
        if stats[-1] is None:
            missing.append(f"{sample}/{split['group']}: lensing stats {sp} missing")
    hashes = {pr['header'].get('JK_HASH') for pr in prods}
    if len(hashes) != 1 or None in hashes or any('jk' not in pr for pr in prods):
        missing.append(f"{sample}/{split['group']}: lensing groups do not share jackknife fields (JK_HASH {sorted(map(str, hashes))}"
                       f" or no ds_jk): refused")
        return None
    P = {len(pr['jk']) for pr in prods}
    if len(P) != 1:
        missing.append(f"{sample}/{split['group']}: lensing groups with different numbers of fields: refused")
        return None
    dev = np.nan
    jp = lensing_path(cfg, 'joint_cov', sample, proxy=proxy, n=n)
    if os.path.isfile(jp):
        from astropy.io import fits
        with fits.open(jp) as h:
            Cf = np.asarray(h[0].data, float)
            labels = [str(x).strip() for x in h['BINS'].data['label']] if 'BINS' in h else mem
        if labels == mem and Cf.shape == (9 * n, 9 * n):
            C = tj.jackknife_covariance(np.concatenate([pr['jk'] for pr in prods], axis=1))
            dev = tj.scaled_dev(C, Cf)
            if dev > 1e-8:
                missing.append(f"{sample}/{split['group']}: lensing samples differ from {jp} (scaled dev {dev:.2g}): refused")
                return None
    return {'members': mem, 'products': prods, 'stats': stats, 'jk_hash': hashes.pop(), 'P': P.pop(),
            'jointcov_dev': dev}


def _stats_get(st: Optional[Dict], *keys):
    try:
        for k in keys:
            st = st[k]
        return float(st)
    except (TypeError, KeyError, ValueError):
        return np.nan


def lensing_sums(ls: Dict, bins: Sequence[int]) -> Dict:
    """Per group the sum of DeltaSigma over the bins: value (G,), samples (P, G)."""
    b = list(bins)
    v = np.array([pr['ds'][b].sum() for pr in ls['products']])
    s = np.stack([pr['jk'][:, b].sum(axis=1) for pr in ls['products']], axis=1)
    return {'value': v, 'samples': s}


def lensing_rows(base: Dict, ls: Dict, outer: Sequence[int]) -> Tuple[List[Dict], List[Dict]]:
    """Rows of lensing_groups (sums over the outer bins and over all nine, differences with the lowest group and their
    fractions of the groups' mean, the stats YAML) and lensing_profiles (per bin)."""
    G = len(ls['members'])
    rows, prof = [], []
    sums = {'outer6': lensing_sums(ls, outer), 'all9': lensing_sums(ls, range(len(ls['products'][0]['ds'])))}
    for j in range(G):
        st = ls['stats'][j]
        r = dict(base, group=j, selection=ls['members'][j], jk_hash=ls['jk_hash'], n_fields=ls['P'],
                 jointcov_dev=ls['jointcov_dev'],
                 n_stacked=_stats_get(st, 'lens_selection', 'group_lenses', 'stacked', 'n'),
                 n_with_pairs=_stats_get(st, 'lens_selection', 'group_lenses', 'stacked_with_pairs', 'n'),
                 logmstar_mean_with_pairs=_stats_get(st, 'lens_selection', 'group_lenses', 'stacked_with_pairs', 'logmstar_mean'),
                 z_mean_with_pairs=_stats_get(st, 'lens_selection', 'group_lenses', 'stacked_with_pairs', 'z_mean'),
                 logmstar_mean_stacked=_stats_get(st, 'lens_selection', 'group_lenses', 'stacked', 'logmstar_mean'),
                 z_mean_stacked=_stats_get(st, 'lens_selection', 'group_lenses', 'stacked', 'z_mean'),
                 SM_NL=ls['products'][j]['header'].get('SM_NL'), SM_NLP=ls['products'][j]['header'].get('SM_NLP'))
        for name, q in sums.items():
            v, s = q['value'], q['samples']
            mean, mean_s = v.mean(), s.mean(axis=1)
            r[f"ds_{name}"] = v[j]
            r[f"ds_{name}_err"] = float(np.sqrt(jk_var(s[:, j])))
            if j > 0:
                d, d_s = v[j] - v[0], s[:, j] - s[:, 0]
                r[f"diff_{name}"] = d
                r[f"diff_{name}_err"] = float(np.sqrt(jk_var(d_s)))
                r[f"diff_{name}_over_mean"] = d / mean
                r[f"diff_{name}_over_mean_err"] = float(np.sqrt(jk_var(d_s / mean_s)))
        rows.append(r)
        pr = ls['products'][j]
        e = np.sqrt(jk_var(pr['jk']))
        for i in range(len(pr['ds'])):
            prof.append(dict(base, group=j, selection=ls['members'][j], bin=i, rp=pr['rp'][i], ds=pr['ds'][i],
                             ds_err_jk=float(e[i]), ds_err_cov=float(np.sqrt(pr['cov'][i, i]))))
    return rows, prof


def lensing_thirds(cfg: Dict, sample: str, outer: Sequence[int], missing: List[str]) -> Optional[Dict]:
    """The stellar-mass thirds of the lensing: sums over the outer bins (value (3,), var (3,) from each product's cov;
    the thirds are treated as independent: no joint covariance exists) and the source folder."""
    lc = cfg.get('lensing', {})
    tmpl = lc.get('thirds', {}).get(sample, lc.get('thirds', {}).get('default'))
    if tmpl is None:
        return None
    v, var, paths = [], [], []
    for k in range(3):
        p = fmt(tmpl, cfg, k=k, bin=lc['sample_bin'][sample])
        if not os.path.isfile(p):
            missing.append(f"{sample}: lensing third {p} missing (no fitted p)")
            return None
        pr = load_lensing_product(p)
        b = list(outer)
        v.append(pr['ds'][b].sum())
        var.append(float(pr['cov'][np.ix_(b, b)].sum()))
        paths.append(pr['path'])
    return {'value': np.array(v), 'var': np.array(var), 'paths': paths, 'source': os.path.dirname(os.path.dirname(paths[0]))}


def fit_p(yv: np.ndarray, ys: np.ndarray, Lv: np.ndarray, Lvar: np.ndarray, n_mc: int = 4000, seed: int = 0) -> Dict:
    """p = the least-squares slope of ln y against ln DeltaSigma across the stellar-mass thirds.

    Errors: tSZ part from the delete-one-patch samples of y (lensing fixed; samples ys (P, 3)); lensing part from
    n_mc Gaussian draws of the thirds' DeltaSigma sums (independent, variances Lvar; y fixed); added in quadrature (the
    tSZ and lensing errors are independent). NaN where a y or DeltaSigma sum is not positive.
    """
    yv, Lv = np.asarray(yv, float), np.asarray(Lv, float)
    if np.any(yv <= 0) or np.any(Lv <= 0):
        return {'p': np.nan, 'p_err_tsz': np.nan, 'p_err_lens': np.nan, 'p_err': np.nan, 'p_samples_tsz': None,
                'p_draws_lens': None}
    lL = np.log(Lv)
    p = float(ols_slope(lL, np.log(yv)))
    with np.errstate(invalid='ignore', divide='ignore'):
        p_i = ols_slope(lL[None], np.log(ys))
    e_t = float(np.sqrt(jk_var(p_i))) if np.all(np.isfinite(p_i)) else np.nan
    rng = np.random.default_rng(seed)
    Ld = Lv[None] + rng.normal(size=(n_mc, len(Lv))) * np.sqrt(Lvar)[None]
    with np.errstate(invalid='ignore', divide='ignore'):
        p_d = ols_slope(np.log(Ld), np.log(yv)[None])
    p_d = p_d[np.isfinite(p_d)]
    e_l = float(np.std(p_d)) if len(p_d) > 10 else np.nan
    return {'p': p, 'p_err_tsz': e_t, 'p_err_lens': e_l, 'p_err': float(np.hypot(e_t, e_l)), 'p_samples_tsz': p_i,
            'p_draws_lens': p_d}


def mass_vs_leakage(qy: Dict, qxs: Dict[str, Dict], Lsum: Dict, pfit: Optional[Dict], p_fixed: Sequence[float],
                    mass_term: bool, snr_min: float, y_full_ref: Optional[float] = None) -> List[Dict]:
    """The measured y difference between the extreme groups next to the one expected from the lensing difference alone.

    qy: the route's group values / delete-one samples (members in q order, then the full sample); Lsum: the lensing sums
    of the same groups (value (G,), samples (P_L, G)); pfit: fit_p's result (its tSZ samples on the same patches as qy
    when the joint groups share the patches; else treated as independent); p_fixed: brackets. With mass_term False (the
    map difference fid - CIB-deprojected), no mass term: expected 0.

    For each p: d_y = (y_hi - y_lo) / ybar, ybar = (y_hi + y_lo) / 2 (~ d ln y); d_L likewise for DeltaSigma;
    expected d_y = p d_L; residual = d_y - p d_L; in y units dy_residual = (y_hi - y_lo) - p d_L ybar. Errors: the tSZ
    part from the delete-one-patch samples (p refitted per sample for the fitted p), the lensing part from the
    delete-one-field samples of d_L and the draws of p, added in quadrature (independent). Then the residual over the
    T220 (and D) difference: a leakage slope with Fieller sets (68%, 95%) from the joint tSZ jackknife of (dx, dy_res) plus
    the lensing variance of dy_res, and the implied bias of the full sample, s x_full / y_full (the Fieller ends scaled
    by x_full / y_full, which are held fixed).
    """
    G = len(qy['value']) - 1
    yh, yl = qy['value'][G - 1], qy['value'][0]
    yhs, yls = qy['samples'][:, G - 1], qy['samples'][:, 0]
    dy, dy_s = yh - yl, yhs - yls
    ybar, ybar_s = 0.5 * (yh + yl), 0.5 * (yhs + yls)
    Lh, Ll = Lsum['value'][-1], Lsum['value'][0]
    dL = (Lh - Ll) / (0.5 * (Lh + Ll))
    dL_s = (Lsum['samples'][:, -1] - Lsum['samples'][:, 0]) / (0.5 * (Lsum['samples'][:, -1] + Lsum['samples'][:, 0]))
    var_dL = float(jk_var(dL_s))
    cases = []
    if not mass_term:
        cases.append(('none (no mass term)', 0., None, 0.))
    else:
        if pfit is not None and np.isfinite(pfit['p']):
            cases.append(('fitted on the thirds', pfit['p'], pfit, pfit['p_err']))
        for p in p_fixed:
            cases.append((f"fixed {p:g}", float(p), None, 0.))
    out = []
    for kind, p, pf, perr in cases:
        # tSZ part: per delete-one sample (p refitted if fitted and on the same patches)
        p_s = pf['p_samples_tsz'] if (pf is not None and pf.get('same_patches')) else np.full(len(dy_s), p)
        res_y_s = dy_s - p_s * dL * ybar_s
        var_t = float(jk_var(res_y_s))
        if pf is not None and not pf.get('same_patches'):
            var_t += (dL * ybar * pf['p_err_tsz']) ** 2
        var_l = (ybar * p) ** 2 * var_dL + ((dL * ybar * pf['p_err_lens']) ** 2 if pf is not None else 0.)
        res_y = dy - p * dL * ybar
        with np.errstate(divide='ignore', invalid='ignore'):
            d_y = dy / ybar if mass_term else np.nan
            d_y_err = float(np.sqrt(jk_var(dy_s / ybar_s))) if mass_term else np.nan
            res_f = res_y / ybar if mass_term else np.nan
            res_f_err = float(np.sqrt(var_t + var_l)) / abs(ybar) if mass_term else np.nan
        row = {'p_kind': kind, 'p': p, 'p_err': perr, 'y_lowest': yl, 'y_highest': yh, 'dy_measured': dy,
               'dy_measured_err': float(np.sqrt(jk_var(dy_s))), 'dlnDS': dL, 'dlnDS_err': float(np.sqrt(var_dL)),
               'dlny_measured': d_y, 'dlny_measured_err': d_y_err, 'dlny_expected': p * dL if mass_term else 0.,
               'dlny_expected_err': float(np.sqrt((p ** 2) * var_dL + (dL * perr) ** 2)) if mass_term else 0.,
               'dlny_residual': res_f, 'dlny_residual_err': res_f_err,
               'dy_expected': p * dL * ybar, 'dy_residual': res_y, 'dy_residual_err': float(np.sqrt(var_t + var_l)),
               'dy_residual_err_tsz': float(np.sqrt(var_t)), 'dy_residual_err_lens': float(np.sqrt(var_l)),
               'dy_residual_snr': res_y / np.sqrt(var_t + var_l) if var_t + var_l > 0 else np.nan}
        for xr, qx in qxs.items():
            dx, dx_s = qx['value'][G - 1] - qx['value'][0], qx['samples'][:, G - 1] - qx['samples'][:, 0]
            V = tj.jackknife_covariance(np.stack([dx_s, res_y_s], axis=1))
            V[1, 1] = V[1, 1] - float(jk_var(res_y_s)) + var_t + var_l   # tSZ part (incl. an independent p term) + lensing
            tag = xr.replace(':', '_')
            f68 = fieller(dx, res_y, V[0, 0], V[1, 1], V[0, 1], 1.)
            f95 = fieller(dx, res_y, V[0, 0], V[1, 1], V[0, 1], 1.959964)
            xf, yf = qx['value'][G], (qy['value'][G] if y_full_ref is None else y_full_ref)
            k = xf / yf if yf else np.nan
            dxe = float(np.sqrt(V[0, 0]))
            row.update({f"{tag}_dx": dx, f"{tag}_dx_snr": dx / dxe if dxe > 0 else np.nan,
                        f"{tag}_separated": bool(dxe > 0 and abs(dx / dxe) >= snr_min),
                        f"{tag}_s_residual": res_y / dx if dx else np.nan,
                        f"{tag}_s68_lo": f68[0], f"{tag}_s68_hi": f68[1], f"{tag}_s68_kind": f68[2],
                        f"{tag}_s95_lo": f95[0], f"{tag}_s95_hi": f95[1], f"{tag}_s95_kind": f95[2],
                        f"{tag}_bias_frac": res_y / dx * k if dx else np.nan,
                        f"{tag}_bias_frac68_lo": min(f68[0] * k, f68[1] * k), f"{tag}_bias_frac68_hi": max(f68[0] * k, f68[1] * k),
                        f"{tag}_bias_frac95_lo": min(f95[0] * k, f95[1] * k), f"{tag}_bias_frac95_hi": max(f95[0] * k, f95[1] * k)})
        out.append(row)
    return out


def make_mass_figure(cfg: Dict, sample: str, mv_rows: List[Dict], out: str, copy_dir: Optional[str]) -> List[str]:
    """Per split (rows) and y route (columns): the measured d ln y between the extreme groups and the one expected
    from the lensing difference (fitted p, and the brackets p = 2, 2.5), per filter."""
    rows = [r for r in mv_rows if r['sample'] == sample and r['route'] != 'ydiff:fid-cib']
    if not rows:
        return []
    splits = list(dict.fromkeys(r['split'] for r in rows))
    routes = list(dict.fromkeys(r['route'] for r in rows))
    fnames = [f['name'] for f in cfg['filters']]
    fig, axes = plt.subplots(len(splits), len(routes), figsize=(3.6 * len(routes), 2.4 * len(splits)), squeeze=False)
    for a, sp in enumerate(splits):
        for b, rt in enumerate(routes):
            ax = axes[a, b]
            for f, fn in enumerate(fnames):
                rr = [r for r in rows if r['split'] == sp and r['route'] == rt and r['filter'] == fn]
                if not rr:
                    continue
                m = rr[0]
                ax.errorbar(f - 0.15, m['dlny_measured'], m['dlny_measured_err'], fmt='o', color=FILTER_COLOURS[f],
                            ms=5, capsize=2, label='measured' if (a, b, f) == (0, 0, 0) else None)
                for r in rr:
                    mk = {'fitted on the thirds': 's'}.get(r['p_kind'], '_')
                    ax.errorbar(f + 0.15, r['dlny_expected'], r['dlny_expected_err'] if mk == 's' else None, fmt=mk,
                                color='0.35', ms=6 if mk == 's' else 9, capsize=2,
                                label=('expected, fitted p' if mk == 's' else 'expected, p = 2 / 2.5')
                                if (a, b, f) == (0, 0, 0) and (mk == 's' or r['p'] == 2.0) else None)
            ax.axhline(0, color='0.6', lw=0.6)
            ax.set_xticks(range(len(fnames)))
            ax.set_xticklabels([n.replace('DSigma_lensing', 'DSigma_lensing\n') for n in fnames], fontsize=6)
            if a == 0:
                ax.set_title(rt, fontsize=8)
            if b == 0:
                ax.set_ylabel(sp.replace('dust_', '') + '\nd ln y (high - low)', fontsize=7)
            ax.tick_params(labelsize=7)
    axes[0, 0].legend(fontsize=6, loc='best')
    fig.suptitle(f"{sample}: y difference between the extreme proxy groups, measured (colour, per filter) and expected "
                 f"from the lensing difference alone, d ln y = p d ln DeltaSigma (grey)\nassumes y depends on the groups "
                 f"only through halo mass as traced by DeltaSigma; lensing on the lenses with HSC pairs", fontsize=8)
    fig.tight_layout()
    pre = cfg['output'].get('figure_prefix', 'dust_split_')
    w = HC.save_figure(fig, os.path.join(out, 'figures', f"{pre}{sample}_mass_vs_leakage"), out, copy_dir)
    plt.close(fig)
    return w


##################################################################################
# figures

def make_figures(cfg: Dict, sample: str, figdata: Dict, out: str, copy_dir: Optional[str]) -> List[str]:
    """figdata[(filter_label, split, region)] = {'qs', 'pm', 'members', 'leak'}."""
    written = []
    splits = [s['group'] for s in cfg['splits']]
    flabels = [f.get('label', f['name']) for f in cfg['filters']]
    fnames = [f['name'] for f in cfg['filters']]
    conv = cfg['ksz'].get('figure_convention', 'catalogue_mean')
    have = [s for s in splits if any((fl, s, 'outer') in figdata for fl in flabels)]
    if not have:
        return written
    pre = cfg['output'].get('figure_prefix', 'dust_split_')
    tracers = cfg.get('figures', {}).get('tracers', ['y:nilc-fid', 'L1six', 'T:f220', 'tau'])
    fig, axes = plt.subplots(len(have), len(tracers), figsize=(3.1 * len(tracers), 2.5 * len(have)), squeeze=False)
    for a, sp in enumerate(have):
        for b, tr in enumerate(tracers):
            ax = axes[a, b]
            key = f"tau|{conv}" if tr == 'tau' else tr
            for f, fl in enumerate(flabels):
                d = figdata.get((fl, sp, 'outer'))
                if d is None or key not in d['qs']:
                    continue
                q, G = d['qs'][key], len(d['members'])
                x = np.arange(G) + (f - 1) * 0.12
                e = np.sqrt(jk_var(q['samples'][:, :G]))
                ax.errorbar(x, q['value'][:G], e, fmt=FILTER_MARKERS[f], color=FILTER_COLOURS[f], ms=5, lw=1.2,
                            capsize=2, label=f"{fnames[f]}")
            ax.axhline(0, color='0.6', lw=0.6)
            d0 = next((figdata[(fl, sp, 'outer')] for fl in flabels if (fl, sp, 'outer') in figdata), None)
            if d0 is not None:
                G = len(d0['members'])
                ax.set_xticks(range(G))
                ax.set_xticklabels([f"q{k}\n{p:.3g}" for k, p in enumerate(d0['pm'])], fontsize=7)
            if a == 0:
                ax.set_title(f"{key} [{unit_of(key)}]", fontsize=8)
            if b == 0:
                ax.set_ylabel(sp.replace('dust_', ''), fontsize=8)
            ax.tick_params(labelsize=7)
    axes[0, 0].legend(fontsize=6, loc='best')
    fig.suptitle(f"{sample}: sums over R0 >= {cfg['data']['r_min']}' per proxy group (x: group, median proxy); "
                 f"joint-jackknife errors", fontsize=9)
    fig.tight_layout()
    written += HC.save_figure(fig, os.path.join(out, 'figures', f"{pre}{sample}_groups"), out, copy_dir)
    plt.close(fig)
    yr = cfg['regression']['y']
    fig, axes = plt.subplots(len(have), len(yr), figsize=(3.2 * len(yr), 2.6 * len(have)), squeeze=False)
    for a, sp in enumerate(have):
        for b, y in enumerate(yr):
            ax = axes[a, b]
            txt = []
            for f, fl in enumerate(flabels):
                d = figdata.get((fl, sp, 'outer'))
                if d is None or y not in d['qs'] or 'T:f220' not in d['qs']:
                    continue
                qx, qy, G = d['qs']['T:f220'], d['qs'][y], len(d['members'])
                ex, ey = np.sqrt(jk_var(qx['samples'][:, :G])), np.sqrt(jk_var(qy['samples'][:, :G]))
                ax.errorbar(qx['value'][:G], qy['value'][:G], ey, ex, fmt=FILTER_MARKERS[f], color=FILTER_COLOURS[f],
                            ms=5, lw=1.0, capsize=2, label=fnames[f])
                r = d['leak'].get(('T:f220', y))
                if r is not None:
                    xx = np.linspace(qx['value'][:G].min(), qx['value'][:G].max(), 2)
                    ax.plot(xx, r['y0'] + r['s'] * (xx - r['x_mean']), color=FILTER_COLOURS[f], lw=1.2, ls='-')
                    tag = 'usable' if r['usable'] else ('separated, below usable' if r['separated'] else 'not separated')
                    txt.append(f"{fnames[f]} ({tag}):\ns={r['s']:.2g}+-{r['s_err']:.2g}\n"
                               f"F68 [{r['fieller68_lo']:.2g}, {r['fieller68_hi']:.2g}]")
            t = ax.text(0.02, 0.98, '\n'.join(txt), transform=ax.transAxes, va='top', fontsize=5)
            t.set_in_layout(False)
            if a == len(have) - 1:
                ax.set_xlabel('T220 sum [uK]', fontsize=8)
            if a == 0:
                ax.set_title(y, fontsize=8)
            if b == 0:
                ax.set_ylabel(sp.replace('dust_', '') + ': y sum', fontsize=8)
            ax.tick_params(labelsize=7)
    axes[0, 0].legend(fontsize=6, loc='lower right')
    fig.suptitle(f"{sample}: y against T220 across the proxy groups, least-squares line (s in y per uK);\na leakage "
                 f"reading assumes the true y independent of the proxy at fixed M* and z", fontsize=9)
    fig.tight_layout()
    written += HC.save_figure(fig, os.path.join(out, 'figures', f"{pre}{sample}_y_vs_T220"), out, copy_dir)
    plt.close(fig)
    return written


##################################################################################
# run

README = """# The dust / star-formation split of the tSZ stacks (tsz_dust_split.py)

Provisional. Written by `desi/spec_Y3/tsz_dust_split.py` (branch `tsz`) with `{config}` on {date}.{format_note}

## Question

A dust / CIB residual in the y estimate is degenerate with a tSZ deficit, and every dust treatment so far assumes one
modified blackbody. This test needs no spectral model: each LRG sample is split into groups of equal size by a
per-galaxy dust / star-formation proxy at matched stellar mass and redshift (ranked inside 40 stellar-mass cells x 5
redshift slices; `make_tsz_extra_selections.py`, selections `dust-{{proxy}}-m40-q{{k}}of{{n}}`, q0 = lowest proxy), and
asks whether the stacked y changes with the proxy as the stacked 220 GHz signal (the dust tracer; the tSZ is null
there) does. If the proxy separates the 220 GHz signal, the slope s = dy / dT220 across the groups measures how much
dust leaks into y (s < 0: dust biases y low). The kSZ optical depth should not change between groups if the
matching worked.

Proxies: Dn4000 measured (`dn4000`) and model (`dn4000model`), quartiles and halves (lower = younger stellar
population); W3/W1 (`w3w1`) halves only (its quartile extremes select on WISE depth and sky position).
Filters: the v2 filter (`DSigma_lensing`), the central-hole v2 filter (`DSigma_lensing_hole1.96`, primary) and the
central-hole v2 filter (`DSigma_lensing_hole2.59`, strict).

## Definitions

- Regions: `outer` = the sum over the bins R0 >= {r_min}' (six bins for all three filters); `inner` = R0 < {r_min}'
  (the v2 filter only; dust dominates there).
- Tracers (`tracer` column): `y:<map>` (the y maps), `T:f090/f150/f220` (the night tapered trio, micro-K), `L1six` /
  `D:L1six` (three-band fit with (beta, T_d) fixed to the sample's six-band best fit, `planck_dust/fit_summary.csv`
  variant `six`: y and the dust amplitude D in micro-K_CMB at 220 GHz), `L1free_outer6` / `D:L1free_outer6` (beta free
  at T_d = 20 K on the six outer bins, fitted ONCE on the full sample of each file and applied to every group, so the
  groups share one spectrum; the per-group free beta is in `fit_diagnostics`), `tau|catalogue_mean`,
  `tau|subset_mean` (kSZ optical depth, both mean-velocity conventions; S34 open). The three-band routes are
  `tsz_hole_compare.level1_route` (each group's GLS weights from its own jackknife covariance block), applied as fixed
  linear maps to the jackknife samples: conditional on beta.
- Errors: `err_jk` from the joint jackknife (200 k-means patches shared by every group of a file and by the full
  sample: the groups share the random term and the map noise, so differences and trends are formed on each
  delete-one sample); `err_boot` from the bootstrap covariance (linear quantities only). tau has its own patches
  (other objects); y and tau are never combined here.
- `differences`: `hilo` = highest-proxy group minus lowest; `trend_per_proxy` = unweighted least-squares slope
  against the group's median proxy; `chi2_const` = constancy across groups (G - 1 contrasts, Hartlap factor);
  `mass_expected_*` = the residual-mass systematic (below); `match_*` = the selection summary's largest residual
  differences between groups.
- `proxy_works`: does the proxy separate x (T220, D)? `separated` (1 = yes, 0 = no) if |hilo| / err >= {snr_min:g}.
- `leakage`: y_g = y_0 + s (x_g - mean x) across the groups of one split, unweighted least squares (equal-size groups;
  for halves s = Delta y / Delta x exactly). **Assumption of every leakage reading: the true y does not depend on the
  proxy at fixed M* and z.** A real dependence (quiescent galaxies, high Dn4000 / low W3, living in more massive haloes
  at fixed M*, so higher y, and carrying less dust) gives a negative s with no leakage at all; the routes below
  (`ydiff:*`, `y_over_tau`, `profile_differences`, `retained`) are there to separate the two readings.
  - Errors: `s_err` refits s on each delete-one-patch sample (y_g and x_g of that sample together). It is calibrated
    (68% coverage, spread / mean error 0.95-0.98) only at large separation: the calibration test runs at |dx|/err
    about 9; at 3-4 sigma it over-covers (0.72-0.76 for halves). `fieller68_*`, `fieller95_*`: Fieller confidence sets of
    Delta y / Delta x between the extreme groups (for halves: the slope itself) from the 2x2 joint-jackknife covariance
    of (dx, dy), `*_kind` 'bounded' or 'unbounded' (two rays or all slopes); calibrated on synthetic splits at 3-4.5
    sigma (68% sets 0.66-0.69, 95% sets 0.94-0.95). Quote slopes only where `usable` (|dx|/err >= {usable_min:g});
    `separated` (>= {snr_min:g}) is a weaker flag; `x_reliability` is NaN where not separated.
  - Noise in both variables, correlated: `corr_dx_dy` (delete-one Delta x, Delta y), `noise_slope` =
    tr(H C_xy H) / tr(H C_xx H) (H centres over the groups, C from the joint jackknife), `null_expectation` =
    tr(H C_xy H) / S_xx and `s_mc` = (S_xy - tr(H C_xy H)) / (S_xx - tr(H C_xx H)) (moment formulas, ratio of
    expectations), `null_expectation_mc` = the mean of the estimator with NO leakage, simulated from the joint
    jackknife covariance of the 2G vector with the observed x as the truth (4000 draws), `s_bc` = 2 s - (its simulated
    mean at s): the bias-corrected slope. For the three-band routes the fitted y and D (and T220, which the fit uses)
    are anticorrelated by construction, so the noise slope is negative, the sign of "dust lowers y". Calibration on
    synthetic splits (correlation -0.7, no leakage, about 4.4 sigma): for quartiles the mean s is pulled towards the
    noise slope (-0.031 +- 0.009; `null_expectation_mc` -0.039, the moment formula -0.106) and `s_bc` is unbiased
    (0.010 +- 0.010) while `s_mc` over-corrects (+0.114); for HALVES the second-order bias of a ratio has the OPPOSITE
    sign (+0.062 +- 0.012; `null_expectation_mc` +0.092, the moment formula -0.044, wrong sign). Use
    `null_expectation_mc` and `s_bc`; `s_mc` and `null_expectation` are listed as asked, not recommended.
  - `bias` = s x_full, `bias_frac` = bias / y_full (and `bias_frac_mc` from `s_mc`): attenuated or inflated like s,
    meaningful only where `usable` and under the assumption above. T220 = 0 is not exactly the no-dust point (residual
    tSZ response of the 220 GHz band, CMB / kSZ residuals, the beam mismatch); the fitted D is the cleaner regressor.
- Difference routes (per group and per bin, fixed linear maps): `ydiff:fid-cib` = y on `{ymap0}` minus y on `{ymap1}`
  (the true tSZ cancels: its dependence on the proxy and its regression on T220 measure the DIFFERENTIAL leakage
  between the two maps; a proxy dependence of `y:*` with a flat `ydiff:fid-cib` favours a real y dependence or a
  leakage common to both maps), `ydiff:fid-L1six`, `ydiff:cib-L1six` (each y map minus the fixed-spectrum three-band y).
- `y_over_tau`: y / tau per group (both kSZ conventions) and its highest-minus-lowest difference; y and tau are on
  different patches: delta method with each one's own jackknife covariance, correlation ignored. A real halo-mass
  dependence moves y and tau together (flat y / tau); leakage moves y only. Uninformative where tau is noisy: read the
  errors.
- `profile_differences`: the highest-minus-lowest difference per radial bin with the full sample's value in that bin:
  a difference concentrated in the inner bins favours central dust; one shaped like the signal (`hilo_over_full`
  flat) favours a real y dependence.
- `retained`: the central-hole v2 filter over the v2 filter per group and its highest-minus-lowest difference (joint
  jackknife when the files share patches); central dust lowers the retained y fraction of the dusty group.
- `lensing_groups`, `lensing_profiles`: lensing v2.1 (DESIxHSC-Lensing, `lensing.product`) in the same groups:
  DeltaSigma [comoving Msun / pc^2, lens magnification removed] summed over the six outer bins (the nine lensing rows
  are the nine 1-6' bins; `lensing.outer_bins`) and over all nine, per bin, differences with the lowest group and as
  fractions of the groups' mean, jackknifed over the fields the groups share (`JK_HASH` checked, refused otherwise;
  `jointcov_dev` = largest scaled deviation of the samples' covariance from the split's `joint_cov` file); the stacked
  and with-pairs counts and mean LOGMSTAR / z per group (the matching check on the lensing sub-sample).
- `mass_vs_leakage` (per sample, filter, split and route, extreme groups, outer sums): **assumes y depends on the
  groups only through halo mass as traced by DeltaSigma, d ln y = p d ln DeltaSigma.** `dlny_measured` =
  (y_hi - y_lo) / mean, `dlnDS` likewise for DeltaSigma, `dlny_expected` = p dlnDS, `dlny_residual` = measured -
  expected (the part of the y difference not explained by the halo-mass difference; `dy_*` the same in y units). p:
  fitted in the data as the least-squares slope of ln(y sum) against ln(DeltaSigma sum) across the stellar-mass thirds
  (`p_fit`: tSZ thirds from the `mstar_thirds` joint group of the same stack config; lensing thirds from
  `lensing.thirds`, the `spec_Y3_v2.1_dropneg` products for LRG bin 1 and `spec_Y3_v2.1` for the others, treated as
  independent), and fixed at 2 and 2.5 (= 5/3 x 3/2) as brackets since the thirds give a noisy p. Errors: tSZ (joint
  jackknife; p refitted per delete-one sample when the thirds share the patches, `p_tsz_same_patches`) and lensing
  (delete-one fields of the groups; draws of the thirds) are independent and added in quadrature. `T_f220_*`, `D_L1six_*`:
  the residual over the extreme groups' x difference, a leakage slope with Fieller sets (68%, 95%; the lensing variance
  added to that of the residual), and the implied bias of the full sample (the Fieller ends times x_full / y_full,
  held fixed). For `ydiff:fid-cib` no mass term is expected (the true tSZ cancels): expected 0, it is unaffected by the
  lensing. The lensing uses the lenses with HSC pairs, about 9% of each group; the tSZ uses all of them (the stats YAML
  gives the with-pairs mean LOGMSTAR and z per group); the lensing radial bins are the parent sample's, converted at
  its mean redshift; the lensing keeps the v2 filter's bins for the central-hole v2 filters.
- The common random term cancels exactly in group differences of single-map routes; the three-band routes weight each
  group with its own covariance, so it leaves `random_part_hilo_over_err` (in `differences`), at most
  {random_max:.2g} sigma here.
- `mass_slope`: d(tracer) / d log M* from an unweighted least-squares line through the six stellar-mass bins
  (`mstar_pct`, mean log M* from `mass_pct_{{cat}}.json`) of the same sample and filter; `dln_dlogm` = slope /
  full-sample value. Reported as a systematic, not applied: in `groups`, `mass_expected_diff_vs_lowest` = slope x
  (the group's mean log M* minus the lowest group's), next to the measured `diff_vs_lowest`.
- `profiles`: the same tracers per radial bin R0 (every valid bin of the filter; `L1free_outer6` on the outer bins
  only), per group and the full sample, with `err_jk` and `err_boot`.
- `groups` carries the per-group description of the selection summary (`sel_*`: n selected, median proxy, mean /
  median log M*, mean z, W3 S/N and sigma_W3 (depth), |b|, the fraction with |b| < 30 deg, |ecliptic latitude|, NGC
  fraction) and the stacked count `n_stacked` on the tracer's map.

## Caveats

- The proxies trace the stacked galaxy itself, not dust in satellites or neighbours inside the aperture.
- W3 is mostly noise for LRGs (median S/N about 1.2 in LRG bin 1 down to 0.3 in bin 4): the W3/W1 split is diluted and
  partly a split on WISE depth and sky position (see the `sel_sigma_w3_median`, `sel_abs_b_median` columns).
- Residual mean-mass differences between groups are up to about 0.014 dex (`match_max_dmean_logmstar`); their effect
  is estimated in `mass_expected_*`, not removed.
- The group descriptions are over every member of a group; the stacks keep about 73% of them (the masks), so the
  stacked groups' mean mass can differ slightly from the listed one.
- The 220 GHz map (tapered, effective beam 1.88') and the y maps (1.6') are not at one beam, so s relates aperture
  sums at two beams; the implied bias assumes one linear leakage coefficient for the whole sample.
- The three-band routes are conditional on beta (fixed six-band spectrum, or the full sample's free beta).
- Where the proxy does not separate T220, s is unconstrained: the absence of a y trend then says nothing about dust.
- The key caveat: s mixes dust leakage with any real dependence of y on the proxy at fixed stellar mass and redshift
  (the leakage reading assumes none). Quiescent galaxies are expected in more massive haloes at fixed M* (higher y) and
  carry less dust: a negative s without leakage. Read s together with `ydiff:fid-cib`, `y_over_tau`,
  `profile_differences` and `retained`.

## Missing inputs

{missing}
"""


def run(cfg: Dict, samples: Optional[Sequence[str]] = None, overrides: Optional[Dict] = None,
        ksz_override: Optional[str] = None, out: Optional[str] = None, figures: bool = True,
        figure_copy: bool = True, format_note: str = '', log=print) -> Dict:
    """Run the analysis; returns {'tables': {...}, 'missing': [...], 'not_configured': [...], 'written': [...]}."""
    t0 = time.time()
    overrides = overrides or {}
    samples = list(samples or cfg['samples'])
    out = out or out_dir(cfg)
    os.makedirs(out, exist_ok=True)
    missing: List[str] = []
    not_conf: List[str] = []
    rows = {k: [] for k in ('groups', 'differences', 'proxy_works', 'leakage', 'mass_vs_leakage', 'p_fit',
                            'lensing_groups', 'y_over_tau', 'retained', 'profile_differences', 'mass_slope',
                            'fit_diagnostics', 'profiles', 'lensing_profiles')}
    mvl = cfg.get('mass_vs_leakage') or {}
    lc = cfg.get('lensing') or {}
    louter = list(lc.get('outer_bins', [3, 4, 5, 6, 7, 8]))
    info = GroupInfo(cfg, missing)
    try:
        ctx = HC.sed_context(cfg) if cfg.get('sed') else None
    except (OSError, ValueError, KeyError) as e:
        ctx = None
        missing.append(f"three-band fits: band passbands unavailable ({e})")
    r_min = float(cfg['data']['r_min'])
    inner_f = set(cfg['data'].get('inner_filters', []))
    convs = cfg['ksz'].get('conventions', ['catalogue_mean', 'subset_mean'])
    inputs: Dict[str, Dict] = {}
    written: List[str] = []
    day = datetime.date.today()
    copy_dir = (os.path.join(cfg['output']['figure_copy_root'], day.strftime('%Y-%m'), day.strftime('%m-%d'))
                if figure_copy and cfg['output'].get('figure_copy_root') else None)
    for sample in samples:
        cat = cat_name(cfg, sample)
        six = HC.six_band_params(cfg, sample) if cfg.get('sed') else None
        figdata: Dict = {}
        outer_qs: Dict[Tuple[str, str], Tuple[Dict, List[str]]] = {}
        lens_cache: Dict[str, Optional[Dict]] = {}
        lthirds = lensing_thirds(cfg, sample, louter, missing) if (lc and mvl and sample in lc.get('sample_bin', {})) else None
        if lthirds is not None:
            inputs.update({p: file_record(p) for p in lthirds['paths']})
        for filt in cfg['filters']:
            fl = filt.get('label', filt['name'])
            what0 = f"{sample}/{filt['name']}"
            regions = ['outer'] + (['inner'] if filt['name'] in inner_f else [])
            # the stellar-mass bins (y-mass slope)
            mass_q: Dict[str, Optional[Dict]] = {rg: None for rg in regions}
            mgroup = cfg.get('mass', {}).get('group')
            mp, mstat, mnote = group_file(cfg, sample, filt, mgroup, overrides) if mgroup else (None, 'missing', '')
            logm = None
            if mp is None:
                (not_conf if mstat == 'not_configured' else missing).append(f"{what0}/{mgroup}: {mnote}")
            else:
                gm = tj.load_tsz_group(mp)
                inputs[mp] = tj_record(mp, gm)
                logm = mass_bin_means(cfg, cat, gm['selections'], missing)
                extm = ext_stat(gm)
                rmm, dm = route_matrices(gm, extm, cfg, ctx, six, missing, f"{what0}/{mgroup}")
                for d in dm:
                    rows['fit_diagnostics'].append(dict(sample=sample, filter=filt['name'], split=mgroup, **d))
                kp = ksz_file(cfg, sample, filt, ksz_override)
                for rg in regions:
                    q = tsz_region_stats(gm, extm, rmm, rg, r_min, missing, f"{what0}/{mgroup}")
                    if os.path.isfile(kp):
                        kq, _ = ksz_region_stats(kp, gm['selections'], convs, rg, r_min, missing, f"{what0}/{mgroup}")
                        q.update(kq)
                    mass_q[rg] = q
                    if logm is not None:
                        for route in q:
                            ms = mass_slope_for(q, route, logm)
                            rows['mass_slope'].append(dict(sample=sample, filter=filt['name'], region=rg, tracer=route,
                                                           unit=unit_of(route), source=mgroup, n_bins=len(logm),
                                                           logmstar_min=float(logm.min()), logmstar_max=float(logm.max()),
                                                           **{k: v for k, v in ms.items() if k != 'patch_key'}))
            # the stellar-mass thirds (p of d ln y = p d ln DeltaSigma)
            pfits: Dict[str, Dict] = {}
            th_key = None
            if mvl and lthirds is not None:
                tg = mvl.get('thirds_group', 'mstar_thirds')
                tp, tstat, tnote = group_file(cfg, sample, filt, tg, overrides)
                if tp is None:
                    (not_conf if tstat == 'not_configured' else missing).append(f"{what0}/{tg}: {tnote}")
                else:
                    gt = tj.load_tsz_group(tp)
                    inputs[tp] = tj_record(tp, gt)
                    th_order = sorted(range(len(gt['selections'])), key=lambda i: gt['selections'][i])
                    extt = ext_stat(gt)
                    rmt, _ = route_matrices(gt, extt, cfg, ctx, six, missing, f"{what0}/{tg}")
                    qt = {r: reorder(v, th_order) for r, v in
                          tsz_region_stats(gt, extt, rmt, 'outer', r_min, missing, f"{what0}/{tg}").items()}
                    th_key = gt['patch_key']
                    for route in mvl.get('routes', []):
                        if route not in qt or route.startswith('ydiff'):
                            continue
                        pf = fit_p(qt[route]['value'][:3], qt[route]['samples'][:, :3], lthirds['value'],
                                   lthirds['var'], int(mvl.get('n_mc', 4000)))
                        pfits[route] = pf
                        rows['p_fit'].append(dict(sample=sample, filter=filt['name'], route=route,
                                                  tsz_thirds=' '.join(gt['selections'][i] for i in th_order),
                                                  y_thirds=' '.join(f"{v:.6g}" for v in qt[route]['value'][:3]),
                                                  lensing_thirds=' '.join(f"{v:.6g}" for v in lthirds['value']),
                                                  lensing_thirds_err=' '.join(f"{v:.6g}" for v in np.sqrt(lthirds['var'])),
                                                  lensing_source=lthirds['source'],
                                                  **{k: v for k, v in pf.items() if k in ('p', 'p_err', 'p_err_tsz', 'p_err_lens')}))
            for split in cfg['splits']:
                grp = split['group']
                what = f"{what0}/{grp}"
                p, status, note = group_file(cfg, sample, filt, grp, overrides)
                if p is None:
                    (not_conf if status == 'not_configured' else missing).append(f"{what}: {note}")
                    continue
                g = tj.load_tsz_group(p)
                inputs[p] = tj_record(p, g)
                order = group_order(g['selections'], split['n_groups'])
                members = [g['selections'][i] for i in order]
                gmeta = info.group_rows(cat, split, members, missing)
                match = info.matching_row(cat, split)
                ext = ext_stat(g)
                rm, diag = route_matrices(g, ext, cfg, ctx, six, missing, what)
                for d in diag:
                    rows['fit_diagnostics'].append(dict(sample=sample, filter=filt['name'], split=grp, **d))
                kp = ksz_file(cfg, sample, filt, ksz_override)
                if not os.path.isfile(kp):
                    missing.append(f"{what}: kSZ {kp} missing (no tau)")
                else:
                    inputs[kp] = file_record(kp)
                rows['profiles'] += profile_rows(dict(sample=sample, filter=filt['name'], split=grp, proxy=split['proxy'],
                                                      grouping=f"q{split['n_groups']}"), g, ext, rm, order, kp, convs,
                                                 missing, what)
                rows['profile_differences'] += profile_diff_rows(
                    dict(sample=sample, filter=filt['name'], split=grp, proxy=split['proxy'],
                         grouping=f"q{split['n_groups']}", lowest=members[0], highest=members[-1]),
                    g, ext, rm, order, kp, convs)
                for rg in regions:
                    q = tsz_region_stats(g, ext, rm, rg, r_min, missing, what)
                    counts = {r: counts_of(g, r, cfg) for r in q}
                    if os.path.isfile(kp):
                        kq, kn = ksz_region_stats(kp, g['selections'], convs, rg, r_min, missing, what)
                        q.update(kq)
                        counts.update(kn)
                    qs = {r: reorder(v, order) for r, v in q.items()}
                    counts = {r: np.asarray(c)[list(order) + [len(order)]] for r, c in counts.items()}
                    mass = {r: mass_slope_for(mass_q.get(rg), r, logm) for r in qs}
                    base = dict(sample=sample, filter=filt['name'], split=grp, proxy=split['proxy'],
                                grouping=f"q{split['n_groups']}", region=rg)
                    n0 = len(rows['leakage'])
                    analyse_split(rows, base, qs, counts, gmeta, match, mass, members, cfg)
                    leak = {(r['x'], r['y']): r for r in rows['leakage'][n0:]}
                    if rg == 'outer':
                        outer_qs[(filt['name'], grp)] = (qs, members)
                        if mvl and lc:
                            if grp not in lens_cache:
                                lens_cache[grp] = lensing_split(cfg, sample, split, missing)
                                ls = lens_cache[grp]
                                if ls is not None:
                                    if ls['members'] != members:
                                        missing.append(f"{what}: lensing members {ls['members']} differ: refused")
                                        lens_cache[grp] = None
                                    else:
                                        inputs.update({pr['path']: file_record(pr['path']) for pr in ls['products']})
                                        lr, lp = lensing_rows(dict(sample=sample, split=grp, proxy=split['proxy'],
                                                                   grouping=f"q{split['n_groups']}"), ls, louter)
                                        rows['lensing_groups'] += lr
                                        rows['lensing_profiles'] += lp
                            ls = lens_cache.get(grp)
                            if ls is not None:
                                Lsum = lensing_sums(ls, louter)
                                qxs = {x: qs[x] for x in mvl.get('x', ['T:f220', 'D:L1six']) if x in qs}
                                for route in mvl.get('routes', []):
                                    if route not in qs:
                                        continue
                                    pf = pfits.get(route)
                                    if pf is not None:
                                        pf = dict(pf, same_patches=(th_key == g['patch_key']))
                                    mrows = mass_vs_leakage(qs[route], qxs, Lsum, pf, mvl.get('p_fixed', [2.0, 2.5]),
                                                            not route.startswith('ydiff'),
                                                            cfg['regression']['separation_snr_min'],
                                                            qs[f"y:{cfg['data']['ymaps'][0]}"]['value'][-1]
                                                            if route.startswith('ydiff') and f"y:{cfg['data']['ymaps'][0]}" in qs
                                                            else None)
                                    for mr in mrows:
                                        rows['mass_vs_leakage'].append(dict(
                                            sample=sample, filter=filt['name'], split=grp, proxy=split['proxy'],
                                            grouping=f"q{split['n_groups']}", route=route, lowest=members[0],
                                            highest=members[-1], **mr,
                                            p_tsz_same_patches=None if pf is None else pf['same_patches']))
                    figdata[(fl, grp, rg)] = {'qs': qs, 'pm': [d['proxy_median'] for d in gmeta], 'members': members,
                                              'leak': leak}
                log(f"[dust-split] {what}: {len(members)} groups, {g['n_patch']} patches, n_boot {g.get('n_boot')}")
        # retained fraction (central-hole v2 filter over the v2 filter) per group, once both exist
        v2n = cfg['filters'][0]['name']
        for filt in cfg['filters'][1:]:
            for split in cfg['splits']:
                kh, kv = (filt['name'], split['group']), (v2n, split['group'])
                if kh not in outer_qs or kv not in outer_qs:
                    continue
                (qh, mh), (qv, mv) = outer_qs[kh], outer_qs[kv]
                if mh != mv:
                    missing.append(f"{sample}/{split['group']}: members differ between {filt['name']} and {v2n}")
                    continue
                G = len(mh)
                for r in cfg.get('retained', {}).get('routes', []):
                    for rr in ([k for k in qh if k.startswith('tau|')] if r == 'tau' else [r]):
                        if rr not in qh or rr not in qv:
                            continue
                        rt = ratio_stat(qh[rr], qv[rr], G)
                        for j in range(G + 1):
                            rows['retained'].append(dict(
                                sample=sample, filter=filt['name'], over=v2n, split=split['group'], proxy=split['proxy'],
                                tracer=rr, group=FULL if j == G else j, selection=FULL if j == G else mh[j],
                                fraction=float(rt['value'][j]), err=float(rt['err'][j]), hilo=rt['hilo'],
                                hilo_err=rt['hilo_err'], hilo_snr=rt['hilo'] / rt['hilo_err'] if rt['hilo_err'] > 0 else np.nan,
                                joint=rt['joint'], note=rt['note']))
        if figures and figdata:
            written += make_figures(cfg, sample, figdata, out, copy_dir)
        if figures and rows['mass_vs_leakage']:
            written += make_mass_figure(cfg, sample, rows['mass_vs_leakage'], out, copy_dir)
    notes = {
        'groups': 'Per group (q0 = lowest proxy) and the full sample: sums over the region per tracer, joint-jackknife and bootstrap errors, the selection summary (sel_*), the residual-mass expectation.',
        'differences': 'Highest minus lowest group, trend against the median proxy, constancy chi2, the residual-mass expectation and the matching summary (match_*); joint-jackknife errors.',
        'proxy_works': f"Does the proxy separate the dust tracer? hilo of T220 / D between the extreme groups; separated if |snr| >= {cfg['regression']['separation_snr_min']:g}.",
        'leakage': ('ASSUMPTION: the true y does not depend on the proxy at fixed M* and z (a real dependence, e.g. quiescent galaxies in more massive haloes, enters s like leakage). '
                    'y_g = y0 + s (x_g - mean x) across the groups; s by OLS, s_err by refitting each delete-one-patch sample; fieller68/95 = Fieller sets of Delta y / Delta x between the extreme groups (the slope itself for halves) from the joint-jackknife covariance of (dx, dy). '
                    f"usable only at |dx|/err >= {cfg['regression'].get('usable_snr_min', 5.):g}; separated at >= {cfg['regression']['separation_snr_min']:g}. "
                    'Correlated noise: noise_slope, null_expectation and s_mc (moment formulas); null_expectation_mc (simulated mean with no leakage) and s_bc (bias-corrected) are the calibrated ones (README: for quartiles s is pulled towards the noise slope, for halves the ratio bias has the opposite sign). '
                    'For the three-band routes the fitted y and D (and T220, which the fit uses) are anticorrelated by construction: a negative pull, the sign of "dust lowers y". '
                    'bias = s x_full and bias_frac = bias / y_full are attenuated like s and meaningful only where usable; T220 = 0 is not exactly the no-dust point (residual tSZ response of the 220 GHz band, CMB / kSZ residuals, beam mismatch); D is the cleaner regressor. For ydiff routes y_full is the first y map\'s full-sample y.'),
        'mass_vs_leakage': ('ASSUMES y depends on the groups only through halo mass as traced by DeltaSigma, d ln y = p d ln DeltaSigma. '
                            'Extreme groups (highest minus lowest proxy), outer sums (tSZ R0 >= 2.875 arcmin; lensing the six matching bins, the parent sample\'s radial bins, lenses with HSC pairs only). '
                            'dlny_* = difference / mean of the two groups; expected = p dlnDS; residual = measured - expected (dy_* the same in y units). p fitted on the stellar-mass thirds (p_fit) or fixed (2, 2.5: brackets). '
                            'Errors: tSZ (joint jackknife; p refitted per sample when the thirds share the patches) and lensing (delete-one fields; draws of the thirds) independent, added in quadrature. '
                            'T_f220_* / D_L1six_*: the residual over the x difference, a leakage slope with Fieller sets (68%, 95%), and the implied bias of the full sample (Fieller ends x x_full / y_full). ydiff:fid-cib: no mass term (expected 0; its bias fraction relative to the first y map\'s full-sample y).'),
        'p_fit': 'p = slope of ln(y sum) against ln(DeltaSigma sum) across the stellar-mass thirds (tSZ: the mstar_thirds joint group of the same stack config; lensing: lensing.thirds, sums over the outer bins, thirds independent); errors: tSZ jackknife and lensing draws.',
        'lensing_groups': 'Lensing v2.1 (DESIxHSC-Lensing) in the same groups: DeltaSigma [comoving Msun / pc^2, lens magnification removed] summed over the six outer bins and all nine; differences with the lowest group and as fractions of the groups\' mean, jackknife over the shared fields (JK_HASH checked; jointcov_dev = deviation from the joint_cov file); counts and mean LOGMSTAR / z of the stacked lenses and of those with HSC pairs (stats YAML).',
        'lensing_profiles': 'Lensing per group and radial bin (rp comoving Mpc; the parent sample\'s bins): ds with jackknife and covariance errors.',
        'y_over_tau': 'y / tau per group and its highest-minus-lowest difference; y and tau on different patches: delta method with each one\'s own jackknife covariance, their correlation ignored. Uninformative where tau is noisy.',
        'retained': 'Retained fraction (central-hole v2 filter over the v2 filter) per group and its highest-minus-lowest difference; joint jackknife across filters when the files share patches (joint), else independent (note).',
        'profile_differences': 'Highest-proxy minus lowest-proxy group per radial bin (joint jackknife), next to the full sample in that bin: concentrated in the inner bins (as central dust would be) or shaped like the signal?',
        'mass_slope': 'd(tracer) / d log M* through the six stellar-mass bins (OLS, jackknife); dln_dlogm = slope / full.',
        'profiles': 'Per group (q order, then the full sample) and radial bin R0: the per-bin values of every tracer (three-band routes on their fitted bins) with joint-jackknife and bootstrap errors.',
        'fit_diagnostics': 'Three-band fits per member: L1six (fixed six-band spectrum) and L1free_outer6 (beta of the full sample applied to every group; beta_own_* the member\'s own free fit, a check).',
    }
    for k, v in rows.items():
        if v:
            write_table(v, os.path.join(out, k), out, notes[k])
            written += [os.path.join(out, k + '.csv'), os.path.join(out, k + '.md')]
    miss_txt = '\n'.join(f"- {m}" for m in missing) or '- none'
    nc_txt = '\n'.join(f"- {m}" for m in not_conf)
    TS.save_text_atomic(os.path.join(out, 'missing.md'), out,
                        "# Missing inputs\n\n" + miss_txt + ("\n\n## Not configured (no such group in the stack config)\n\n"
                                                              + nc_txt if nc_txt else '') + '\n')
    TS.save_text_atomic(os.path.join(out, 'README.md'), out, README.format(
        config=cfg.get('_config_path', ''), date=day.isoformat(), r_min=r_min,
        snr_min=cfg['regression']['separation_snr_min'], format_note=format_note,
        usable_min=cfg['regression'].get('usable_snr_min', 5.), ymap0=cfg['data']['ymaps'][0],
        ymap1=cfg['data']['ymaps'][1], random_max=max([abs(r['random_part_hilo_over_err']) for r in rows['differences']
                                                       if np.isfinite(r.get('random_part_hilo_over_err', np.nan))] or [np.nan]),
        missing=miss_txt + ('\n\nNot configured:\n' + nc_txt if nc_txt else '')))
    try:
        commit = subprocess.run(['git', '-C', REPO, 'rev-parse', 'HEAD'], capture_output=True, text=True).stdout.strip()
        mine = [os.path.relpath(f, REPO) for f in (os.path.abspath(__file__), cfg.get('_config_path') or '') if f]
        st = subprocess.run(['git', '-C', REPO, 'status', '--porcelain', '--'] + mine, capture_output=True,
                            text=True).stdout.strip()
        dirty = {'script_or_config_uncommitted': bool(st), 'status': st}
    except OSError:
        commit, dirty = '', None
    TS.save_text_atomic(os.path.join(out, 'run.json'), out, json.dumps(
        {'config': cfg.get('_config_path'), 'samples': samples, 'overrides': {f"{k[0]}|{k[1]}": v for k, v in overrides.items()},
         'ksz_override': ksz_override, 'inputs': inputs, 'commit': commit, 'dirty': dirty, 'format_note': format_note,
         'date': datetime.datetime.now().isoformat(timespec='seconds'), 'seconds': round(time.time() - t0, 1),
         'n_missing': len(missing), 'n_not_configured': len(not_conf)}, indent=1, default=str))
    written += [os.path.join(out, f) for f in ('missing.md', 'README.md', 'run.json')]
    log(f"[dust-split] {len(missing)} missing, {len(not_conf)} not configured; wrote {len(written)} files to {out} "
        f"in {time.time() - t0:.1f} s")
    return {'tables': rows, 'missing': missing, 'not_configured': not_conf, 'written': written}


def file_record(p: str) -> Dict:
    st = os.stat(p)
    return {'realpath': os.path.realpath(p), 'size': st.st_size, 'mtime': st.st_mtime}


def tj_record(p: str, g: Dict) -> Dict:
    return dict(file_record(p), n_patch=int(g['n_patch']), n_boot=int(g['n_boot']) if 'n_boot' in g else None,
                selections=g['selections'], filterType=g['filterType'])


def main(argv: Optional[List[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2], formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-p', '--config', required=True)
    ap.add_argument('--samples', nargs='+')
    ap.add_argument('--stack-config', nargs=3, action='append', metavar=('SAMPLE', 'FILTER', 'PATH'), default=[],
                    help="use this stack config for (sample, filter name), e.g. a smoke-test copy")
    ap.add_argument('--ksz-file', help="kSZ file template ({sample}, {filter}) instead of ksz.file")
    ap.add_argument('--out-dir', help="output folder instead of output.out_dir")
    ap.add_argument('--format-note', default='', help="a line added to the README (e.g. a format check on smoke inputs)")
    ap.add_argument('--no-figures', action='store_true')
    ap.add_argument('--no-figure-copy', action='store_true')
    a = ap.parse_args(argv)
    cfg = load_config(a.config)
    ov = {(s, f): os.path.realpath(p) for s, f, p in a.stack_config}
    note = f"\n\n**{a.format_note}**" if a.format_note else ''
    run(cfg, a.samples, ov, a.ksz_file, a.out_dir, not a.no_figures, not a.no_figure_copy, note)


if __name__ == '__main__':
    main()
