"""
tsz_ksz_ratio.py
The filter-matched tSZ/kSZ ratio theta = <Delta y> / <Delta tau> = k_B T_eff / (m_e c^2) (docs/tsz_plan.md,
section 2 and direction B), per sample, selection (full sample, stellar-mass thirds) and y map, with the v2 filter
(`DSigma_lensing`). Both the NILC y maps and the kSZ map (hILC) carry a 1.6' beam: no beam correction. No
mass-weighting correction either: T_eff is the temperature of the stack (the tSZ stack weights haloes as M^5/3,
the kSZ as M), labelled as such.

Inputs (all read only; locations are config keys, so stacks with more randoms, e.g. a `more_randoms_` stack tag,
need only new templates):
- tSZ (tsz_stack.py outputs), the measurement of tsz_phase1_summary.py: the full sample's data minus random
  (`profile`, jackknife covariance `cov_jk`) and, for a stellar-mass third, the random-corrected vector
  d_b - r_full (`profile_b` of the `data-rc-random-s1` file, with the b block of `cov_jk_joint`), exactly as
  tsz_phase1_summary.tables_selections reads them. `tsz.cov: boot` uses the bootstrap instead.
- kSZ (ThumbStack, estimator `ksz_uniformweight`): `*_measured.txt` (column 1, uK) and the bootstrap covariance.
  The number of bootstrap samples is counted from the samples file when it exists, else `ksz.n_boot_default`
  (ThumbStack's nSamples, thumbstack.py:100; the production stacks keep no samples).

Mean velocity of the stellar-mass thirds (ksz.zero_v; every third is fitted under each listed convention, labelled
in the zero_v column). subset_mean, the primary: the third's own mean vR removed, the production masscut convention
(make_stacks_yaml.py applies the mass cut, then zeroV); the profile is the offline estimator
(checks/tsz_ksz_joint_resampling.ksz_two_conventions, from the production per-object filtering, the catalogue
velocities and the selection file), which reproduces the production masscut profiles to ~1e-14; the covariance is
the production masscut bootstrap (ksz.masscut: LRG bin 1 and BGS), else the selection run's (an approximation: its
size, where both exist, is in the JSON sidecar's subset_mean_checks). catalogue_mean: the selection run of
make_ksz_selection_stacks.py (the whole catalogue's mean removed), profile and covariance. They differ by the
monopole leakage <T> sum(v) / sum(v^2) of a stacked set with non-zero mean velocity. The full sample is one row
(FULL_ZV: the conventions coincide).

kSZ -> tau. ThumbStack's estimator (thumbstack.py:1259 and 1338-1344, run with the Catalog default rV = 1) is
    T_kSZ = std(v) sum_i v_i T_i / sum_i v_i^2,   v_i = -vR_i / 3e5   (vR > 0 away from us, catalog.py:149),
in uK (the DSigma_lensing weights are per sr, so filtMap is in map units, thumbstack.py:659-663). For
T_i = -T_CMB tau v_true,i / c + noise and <v_true v_rec> = r_V sigma_true sigma_rec it returns
+T_CMB tau r_V sigma_true / c: positive for a positive optical depth, independent of any rescaling of the
reconstructed velocities (the 3e5 cancels). The DESIxHSC-Lensing ratio code divides the profile by r_V
(scripts/plot_scripts/plot_ratio_all.py:298, 311-312) and compares it with T_CMB (v_los / c) tau
(src/utils.py:201-311, ksz_from_delta_sigma, its alpha at line 268, with the defaults v_los = 300 km/s at
line 204 and T_CMB = Planck18.Tcmb0 at lines 205 and 247; every caller keeps the default v_los). The same
conversion here:
    tau = T_kSZ / (r_V T_CMB v_los / c),
with r_V per sample (0.65 for LRG, 0.64 for BGS: DESIxHSC-Lensing configs ksz_self_LRG_dsigma_lensing.yaml:18
and ksz_self_BGS_dsigma_lensing.yaml:19) and one v_los for all samples: v_los plays the role of the sample's
true line-of-sight velocity rms. All constants are config keys (section `conversion`, `samples.*.r_V`).

The fit. For Gaussian errors on y and tau and an unknown true tau profile t (y = theta t + n_y, tau = t + n_tau),
profiling over t gives exactly
    chi2(theta) = (y - theta tau)^T R(theta)^-1 (y - theta tau),
    R(theta) = C_y + theta^2 C_tau - theta (C_y,tau + C_y,tau^T),
with C_y,tau the optional tSZ-kSZ cross-covariance (zero by default: independent probes). The Hartlap factor
(n - p - 2)/(n - 1) of each probe (n its jackknife patches or bootstrap samples, p the number of bins fitted) is
applied by dividing that probe's covariance by it before the sum (C_y / h_y, C_tau / h_tau), since the inverse of
a sum has no single factor; with one term dominant this is the usual rescaled inverse. For the kSZ's 10,000
bootstrap resamples h_tau = 0.9993 (six bins): it only accounts for the finite number of resamples and is not a
genuine correction of the bootstrap covariance. A cross-covariance (config cross_cov) enters as the joint
bootstrap's Cov(y_data, kSZ) (checks/tsz_ksz_joint_resampling.py) times the tau factor, divided by sqrt(h_y h_tau):
Cov(y_data - y_random, kSZ) = Cov(y_data, kSZ), the random catalogue being independent of the data objects.
theta may be negative (inner bins). As theta -> +-inf, chi2 -> tau^T (C_tau / h_tau)^-1 tau, a finite asymptote:
a Delta chi2 interval whose level reaches it is open on that side (flagged), and the confidence set can be
disjoint (it then also contains a neighbourhood of infinity: flagged). The crossings are found by root
bracketing on theta = s tan(phi), phi in (-pi/2, pi/2), so the whole real line is searched.

Outputs per sample x selection x map x radial range (config `ranges`: R0 >= 2.875' (the six bins 2.875'-6.0'), the two broad
ranges 2.875-4.125' and 4.75-6.0', and all nine bins, flagged because the inner bins are foreground dominated):
theta, the Delta chi2 = 1 and 4 intervals with their status, chi2_min, dof = p - 1 and PTE (the test that the y
and tau shapes agree), k_B T_eff = theta m_e c^2 in keV, and sqrt(chi2) against zero of y and of tau over the
same bins (Hartlap). Also the per-bin profiles, the 9-bin kSZ sqrt(chi2) of every kSZ input (bootstrap, Hartlap;
the plan quotes 10.04 for LRG bin 1) and a JSON sidecar with the constants, inputs and their sizes and mtimes.
A selection whose tSZ or kSZ input is missing is skipped with a note. Figures: T_eff against stellar-mass third
per sample, and y with theta * tau overlaid; copies to output.figure_copy_dir. theta * tau is drawn only where the fit
of the figure range is usable (fit_usable: theta > 0 with a closed Delta chi2 = 1 interval, as tsz_summary_figures.py);
otherwise the panel keeps y and says the temperature fit failed.

Run from desi/spec_Y3/ in rhliu_tSZ (seconds, login node):
    python tsz_ksz_ratio.py -p configs/tsz/ksz_ratio_phase1.yaml
Figures only, from the tables of an earlier run, under new names (no table written, no figure overwritten):
    python tsz_ksz_ratio.py -p configs/tsz/ksz_ratio_more_randoms.yaml --figures-only --suffix _fitguard \
        [--figure-copy-dir DIR]
"""
import argparse
import datetime
import json
import os
import shutil
import subprocess
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import optimize, stats  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'checks'))
import tsz_ksz_joint_resampling as J  # noqa: E402

N_PHI = 4001   # grid in phi = arctan(theta / s), only to bracket the minimum and the crossings


##################################################################################
# Conversion

def tau_per_uK(r_V: float, T_CMB_K: float, v_los_km_s: float, c_km_s: float) -> float:
    """Factor f with tau = f * T_kSZ[uK]: 1 / (r_V T_CMB[uK] v_los / c).

    Args:
        r_V: Velocity reconstruction correlation coefficient of the sample.
        T_CMB_K: CMB temperature [K].
        v_los_km_s: Line-of-sight velocity rms that the conversion assumes [km/s].
        c_km_s: Speed of light [km/s].

    Returns:
        The factor [1/uK].
    """
    if r_V <= 0 or T_CMB_K <= 0 or v_los_km_s <= 0 or c_km_s <= 0:
        raise ValueError("r_V, T_CMB, v_los and c must be positive")
    return 1. / (r_V * T_CMB_K * 1.e6 * v_los_km_s / c_km_s)


def ksz_to_tau(profile_uK: np.ndarray, cov_uK2: np.ndarray, factor: float) -> Tuple[np.ndarray, np.ndarray]:
    """The kSZ profile [uK] and covariance [uK^2] as tau and its covariance (factor from tau_per_uK)."""
    return np.asarray(profile_uK, float) * factor, np.asarray(cov_uK2, float) * factor ** 2


##################################################################################
# The profile likelihood

def hartlap(n_samples: Optional[int], p: int) -> float:
    """Hartlap factor (n - p - 2) / (n - 1); 1 if n_samples is None (as tsz_stack.hartlap).

    Raises:
        ValueError: If n_samples <= p + 2.
    """
    if n_samples is None:
        return 1.
    if n_samples <= p + 2:
        raise ValueError(f"{n_samples} samples are too few for a {p}-dim inverse covariance")
    return (n_samples - p - 2.) / (n_samples - 1.)


def residual_cov(theta: float, Cy: np.ndarray, Ct: np.ndarray, Cyt: Optional[np.ndarray] = None) -> np.ndarray:
    """Covariance of y - theta tau: C_y + theta^2 C_tau - theta (C_yt + C_yt^T)."""
    R = Cy + theta ** 2 * Ct
    if Cyt is not None:
        R = R - theta * (Cyt + Cyt.T)
    return R


def chi2_theta(theta: float, y: np.ndarray, tau: np.ndarray, Cy: np.ndarray, Ct: np.ndarray,
               Cyt: Optional[np.ndarray] = None) -> float:
    """chi2(theta) = (y - theta tau)^T R(theta)^-1 (y - theta tau), the profile over the true tau profile.

    Covariances are used as given (apply Hartlap factors before calling, see fit_ratio).
    """
    if not np.isfinite(theta):
        return float(tau @ np.linalg.solve(Ct, tau))
    d = y - theta * tau
    return float(d @ np.linalg.solve(residual_cov(theta, Cy, Ct, Cyt), d))


def profiled_tau(theta: float, y: np.ndarray, tau: np.ndarray, Cy: np.ndarray, Ct: np.ndarray) -> np.ndarray:
    """The true tau profile that maximises the likelihood at theta (independent probes)."""
    Ay, At = np.linalg.inv(Cy), np.linalg.inv(Ct)
    return np.linalg.solve(theta ** 2 * Ay + At, theta * Ay @ y + At @ tau)


def _interval(f, phi: np.ndarray, c: np.ndarray, phi_hat: float, level: float, chi2_inf: float,
              to_theta) -> Dict:
    """Connected Delta chi2 interval around the minimum phi_hat and its status.

    f(phi) is chi2 at theta = to_theta(phi); c the values on the grid phi. From phi_hat (chi2_min < level) the
    walk goes outwards over the grid to the first point above the level and brackets the crossing between it
    and the previous point (or phi_hat). A side whose walk reaches the edge of the grid without crossing the
    level is open (chi2 stays below the level up to theta = +-inf).
    """
    out = {}
    below = c <= level
    g = lambda p: f(p) - level  # noqa: E731
    # upper side: grid points right of phi_hat
    j = int(np.searchsorted(phi, phi_hat, side='right'))
    prev = phi_hat
    while j < len(phi) and below[j]:
        prev = phi[j]
        j += 1
    if j == len(phi):
        out['hi'], open_hi = np.inf, True
    else:
        out['hi'], open_hi = float(to_theta(optimize.brentq(g, prev, phi[j], xtol=1e-15))), False
    j_hi = j - 1
    # lower side: grid points left of phi_hat
    j = int(np.searchsorted(phi, phi_hat, side='left')) - 1
    prev = phi_hat
    while j >= 0 and below[j]:
        prev = phi[j]
        j -= 1
    if j < 0:
        out['lo'], open_lo = -np.inf, True
    else:
        out['lo'], open_lo = float(to_theta(optimize.brentq(g, phi[j], prev, xtol=1e-15))), False
    j_lo = j + 1
    outside = np.ones(len(phi), bool)
    outside[j_lo:j_hi + 1] = False
    disjoint = bool(np.any(below & outside)) or (chi2_inf <= level and not (open_hi and open_lo))
    status = {(False, False): 'closed', (True, False): 'open_upper', (False, True): 'open_lower',
              (True, True): 'open_both'}[(open_hi, open_lo)]
    out['status'] = status + ('+disjoint' if disjoint else '')
    return out


N_EDGE = 3   # a grid minimum this close to either end of the phi grid is taken as the asymptote (theta = +-inf)


def minimum_at_edge(i0: int, n_phi: int, n_edge: int = N_EDGE) -> bool:
    """Whether grid index i0 lies within n_edge steps of either end of a grid of n_phi points."""
    return i0 < n_edge or i0 >= n_phi - n_edge


def fit_ratio(y: np.ndarray, Cy: np.ndarray, tau: np.ndarray, Ct: np.ndarray, n_y: Optional[int] = None,
              n_tau: Optional[int] = None, cov_yt: Optional[np.ndarray] = None,
              deltas: Sequence[float] = (1., 4.), n_phi: int = N_PHI) -> Dict:
    """Profile-likelihood fit of theta = y / tau for two noisy profiles.

    Args:
        y: (p,) numerator profile.
        Cy: (p, p) its covariance (estimated from n_y samples, or exact if n_y is None).
        tau: (p,) denominator profile.
        Ct: (p, p) its covariance (n_tau samples, or exact if None).
        n_y, n_tau: Numbers of jackknife patches / bootstrap samples for the Hartlap factors (None: 1).
        cov_yt: Optional (p, p) cross-covariance Cov(y_i, tau_j) in y x tau units; None treats the probes as
            independent. It is divided by sqrt(h_y h_tau), so that the correlation it implies with the
            Hartlap-scaled covariances is the one it was estimated with.
        deltas: Delta chi2 levels of the intervals.
        n_phi: Points of the phi grid that brackets the minimum and the crossings.

    Returns:
        Dict with theta (best fit; +-inf if the minimum is at infinity), chi2_min, dof, pte, chi2_inf (the
        asymptote tau^T C_tau^-1 tau), chi2_zero (chi2 at theta = 0), hartlap_y, hartlap_tau, snr_y and
        snr_tau (sqrt(chi2) against zero, Hartlap), and per Delta d: lo_d, hi_d (+-inf if open), status_d
        ('closed', 'open_upper', 'open_lower', 'open_both', '+disjoint' when the set has another piece).
        The best fit is at infinity (status 'unbounded_best_fit') when chi2_inf is below the finite minimum or
        the grid minimum lies within N_EDGE steps of either end of the phi grid.
    """
    y, tau = np.asarray(y, float), np.asarray(tau, float)
    p = len(y)
    hy, ht = hartlap(n_y, p), hartlap(n_tau, p)
    Cy_h, Ct_h = np.asarray(Cy, float) / hy, np.asarray(Ct, float) / ht
    Cyt = None
    if cov_yt is not None:
        Cyt = np.asarray(cov_yt, float) / np.sqrt(hy * ht)
        if np.linalg.eigvalsh(np.block([[Cy_h, Cyt], [Cyt.T, Ct_h]]))[0] <= 0:
            raise ValueError("the joint covariance with cov_yt is not positive definite")
    snr_y = float(np.sqrt(max(y @ np.linalg.solve(Cy_h, y), 0.)))
    snr_t = float(np.sqrt(max(tau @ np.linalg.solve(Ct_h, tau), 0.)))
    chi2_inf = snr_t ** 2
    # theta scale: the amplitude ratio of y and tau in one metric (only sets the resolution of the phi grid)
    ty = float(tau @ np.linalg.solve(Cy_h, tau))
    s = np.sqrt(snr_y ** 2 / ty) if ty > 0 and snr_y > 0 else 1.
    if not np.isfinite(s) or s <= 0:
        s = 1.
    to_theta = lambda ph: s * np.tan(ph)  # noqa: E731
    f = lambda ph: chi2_theta(to_theta(ph), y, tau, Cy_h, Ct_h, Cyt)  # noqa: E731
    eps = 1e-9
    phi = np.linspace(-np.pi / 2 + eps, np.pi / 2 - eps, n_phi)
    c = np.array([f(ph) for ph in phi])
    i0 = int(np.argmin(c))
    lo, hi = phi[max(i0 - 1, 0)], phi[min(i0 + 1, len(phi) - 1)]
    r = optimize.minimize_scalar(f, bounds=(lo, hi), method='bounded', options={'xatol': 1e-13})
    phi_hat, chi2_min = (r.x, float(r.fun)) if r.fun <= c[i0] else (phi[i0], float(c[i0]))
    theta_hat = float(to_theta(phi_hat))
    at_infinity = chi2_inf < chi2_min or minimum_at_edge(i0, len(phi))
    if at_infinity:   # the minimum is the asymptote: theta unbounded
        chi2_min = min(chi2_inf, chi2_min)
        theta_hat = np.inf if i0 >= len(phi) // 2 else -np.inf
    # other local minima on the grid (chi2 of the effective-variance form can have two when the shapes disagree)
    loc = [i for i in range(1, len(phi) - 1) if c[i] <= c[i - 1] and c[i] < c[i + 1] and i != i0]
    alt = min(loc, key=lambda i: c[i]) if loc else None
    out = {'theta': theta_hat, 'chi2_min': chi2_min, 'dof': p - 1,
           'theta_alt': float(to_theta(phi[alt])) if alt is not None else np.nan,
           'chi2_alt': float(c[alt]) if alt is not None else np.nan,
           'pte': float(stats.chi2.sf(chi2_min, p - 1)) if p > 1 else np.nan, 'chi2_inf': chi2_inf,
           'chi2_zero': chi2_theta(0., y, tau, Cy_h, Ct_h, Cyt), 'hartlap_y': hy, 'hartlap_tau': ht,
           'snr_y': snr_y, 'snr_tau': snr_t, 'scale': s, 'best_fit_at_infinity': bool(at_infinity),
           'cross_covariance': cov_yt is not None}
    for d in deltas:
        key = f"{d:g}"
        if at_infinity:
            out.update({f'lo_{key}': -np.inf, f'hi_{key}': np.inf, f'status_{key}': 'unbounded_best_fit'})
            continue
        iv = _interval(f, phi, c, phi_hat, chi2_min + d, chi2_inf, to_theta)
        out.update({f'lo_{key}': iv['lo'], f'hi_{key}': iv['hi'], f'status_{key}': iv['status']})
    return out


##################################################################################
# Inputs

def fmt(template: str, **kw) -> str:
    """str.format with the config's placeholders."""
    return template.format(**kw)


def file_record(path: str) -> Dict:
    """Path, size and mtime of an input (for the sidecar)."""
    st = os.stat(path)
    return {'path': os.path.realpath(path), 'size': st.st_size, 'mtime': st.st_mtime}


def load_tsz(cfg: Dict, sample: str, spec: Dict, sel: Optional[str], map_tag: str) -> Optional[Dict]:
    """The tSZ measurement vector of one map and its covariance (None if the file is missing).

    Full sample: `profile` and `cov_jk` (or `cov_boot`) of the data-minus-random file. A stellar-mass third: the
    random-corrected d_b - r_full, `profile_b` and the b block of `cov_jk_joint` (or `cov_boot_joint`), as
    tsz_phase1_summary.tables_selections.
    """
    t = cfg['tsz']
    kw = dict(tsz_root=t['root'], sample=sample, cat=spec['cat'], sel=sel)
    path = fmt(t['full'] if sel is None else t['selection'], **kw)
    if not os.path.exists(path):
        return None
    kind = t.get('cov', 'jk')
    if kind not in ('jk', 'boot'):
        raise ValueError(f"tsz.cov must be 'jk' or 'boot', got {kind!r}")
    with np.load(path, allow_pickle=False) as f:
        tags = [str(x) for x in f['map_tags']]
        if map_tag not in tags:
            raise ValueError(f"{path} has no map {map_tag!r} (maps: {tags})")
        meta = json.loads(str(f['meta']))
        radii = f['RApArcmin'].copy()
        n, k, K = len(radii), tags.index(map_tag), len(tags)
        if sel is None:
            prof = f['profile'][k].copy()
            idx = np.arange(k * n, (k + 1) * n)
            cov = f['cov_jk' if kind == 'jk' else 'cov_boot'][np.ix_(idx, idx)].copy()
        else:
            if meta.get('sel_b') != sel or meta.get('sel_a') is not None:
                raise ValueError(f"{path}: expected sel_a None and sel_b {sel}, got {meta.get('sel_a')}, "
                                 f"{meta.get('sel_b')}")
            prof = f['profile_b'][k].copy()
            idx = K * n + np.arange(k * n, (k + 1) * n)
            cov = f['cov_jk_joint' if kind == 'jk' else 'cov_boot_joint'][np.ix_(idx, idx)].copy()
    sel_rec = None if sel is None else check_tsz_selection(cfg, sample, spec, sel, meta, path)
    n_samp = meta.get('n_patch') if kind == 'jk' else meta.get('n_boot')
    if n_samp is None:
        raise ValueError(f"{path}: no {'n_patch' if kind == 'jk' else 'n_boot'} in the metadata")
    return {'profile': prof, 'cov': cov, 'n': int(n_samp), 'radii': radii, 'file': file_record(path),
            'kind': kind, 'vector': 'data - random' if sel is None else 'data_sel - random_full',
            'selection_check': sel_rec}


def check_tsz_selection(cfg: Dict, sample: str, spec: Dict, sel: str, meta: Dict, path: str) -> Dict:
    """Check that the tSZ stack of a third used the selection file the kSZ uses (ksz.selection_file).

    The tSZ stack's file is resolved from its stack config (tsz.selection_stack_config: paths.selection_template at
    the data positions); it must be the same file (real path). The stack's metadata does not record the selection
    file's size or mtime, so the file must also be older than the stack (meta timestamp); where the metadata does
    record them (keys selection_file / selection_size / selection_mtime), they must match.

    Raises:
        ValueError: On a different file, a selection modified after the stack, or a recorded size/mtime mismatch.
    """
    import datetime as _dt
    t = cfg['tsz']
    scfg_path = fmt(t['selection_stack_config'], sample=sample)
    if not os.path.isabs(scfg_path):
        scfg_path = os.path.join(HERE, scfg_path)
    with open(scfg_path) as fh:
        scfg = yaml.safe_load(fh)
    pth, d = scfg['paths'], scfg['data']
    tsz_file = pth['selection_template'].format(tsz_root=pth.get('tsz_root', t['root']), positions=d['positions'][0],
                                                field=d['field'], filter_cut=d['filter_cut'], cat_name=spec['cat'],
                                                sel_name=sel)
    ksz_file = fmt(cfg['ksz']['selection_file'], tsz_root=t['root'], cat=spec['cat'], sel=sel)
    if os.path.realpath(tsz_file) != os.path.realpath(ksz_file):
        raise ValueError(f"{sample}/{sel}: the tSZ stack used {tsz_file}, the kSZ uses {ksz_file}")
    st = os.stat(ksz_file)
    rec = {'tsz_stack_config': os.path.realpath(scfg_path), 'selection_file': os.path.realpath(ksz_file),
           'size': st.st_size, 'mtime': st.st_mtime}
    if meta.get('selection_file') is not None and os.path.realpath(meta['selection_file']) != rec['selection_file']:
        raise ValueError(f"{path} records selection {meta['selection_file']}, the kSZ uses {ksz_file}")
    for key, val in (('selection_size', st.st_size), ('selection_mtime', st.st_mtime)):
        if meta.get(key) is not None and abs(float(meta[key]) - val) > 1e-3:
            raise ValueError(f"{path} records {key} {meta[key]}, the file has {val}")
    ts = meta.get('timestamp')
    if ts:
        t_stack = _dt.datetime.fromisoformat(ts.rstrip('Z')).replace(tzinfo=_dt.timezone.utc).timestamp()
        rec['stack_timestamp'] = ts
        if st.st_mtime > t_stack:
            raise ValueError(f"{ksz_file} was modified after the tSZ stack {path} ({ts})")
    return rec


def count_lines(path: str) -> int:
    with open(path) as f:
        return sum(1 for _ in f)


def load_ksz(cfg: Dict, sample: str, spec: Dict, sel: Optional[str]) -> Optional[Dict]:
    """The kSZ profile [uK], its bootstrap covariance and the number of bootstrap samples (None if missing):
    the production stack of the full sample, or the selection run of a third (whole-catalogue mean vR removed)."""
    k = cfg['ksz']
    return load_ksz_dir(cfg, fmt(k['full'] if sel is None else k['selection'], ksz_root=k['root'], sample=sample,
                                 cat=spec['cat'], sub=spec.get('sub', ''), sel=sel))


def load_ksz_dir(cfg: Dict, d: str) -> Optional[Dict]:
    """Profile, bootstrap covariance and number of bootstrap samples of the ThumbStack stack in folder d."""
    k = cfg['ksz']
    pf, cf, sf = (os.path.join(d, k[x]) for x in ('profile_file', 'cov_file', 'samples_file'))
    if not (os.path.exists(pf) and os.path.exists(cf)):
        return None
    m = np.loadtxt(pf)
    n_boot, n_src = (count_lines(sf), 'samples file') if os.path.exists(sf) else \
        (int(k['n_boot_default']), 'ksz.n_boot_default')
    return {'radii': m[:, 0], 'profile': m[:, 1], 'cov': np.loadtxt(cf), 'n': n_boot, 'n_src': n_src,
            'file': file_record(pf), 'cov_file': file_record(cf)}


FULL_ZV = 'catalogue_mean=subset_mean'   # the full sample: the two conventions coincide
REPRO_TOL = 1e-10   # the offline kSZ estimator reproduces ThumbStack's to ~1e-14 on the same inputs
ZERO_V = ('subset_mean', 'catalogue_mean')


def per_object(cfg: Dict, sample: str, spec: Dict, cache: Dict) -> Dict:
    """The production per-object filtering and the catalogue velocities of a sample (read once)."""
    if sample not in cache:
        k = cfg['ksz']
        d = fmt(k['full'], ksz_root=k['root'], sample=sample, cat=spec['cat'], sub=spec.get('sub', ''), sel=None)
        fm, fk = J.read_ksz_products(d)
        vR = J.read_velocities(spec['catalogue'])
        if len(vR) != len(fm):
            raise ValueError(f"{sample}: {len(vR)} catalogue rows, {len(fm)} per-object rows in {d}")
        cache[sample] = {'fm': fm, 'fk': fk, 'vR': vR, 'dir': os.path.realpath(d),
                         'catalogue': file_record(spec['catalogue'])}
    return cache[sample]


def cov_comparison(Ca: np.ndarray, Cb: np.ndarray) -> Dict[str, float]:
    """How far covariance Ca is from Cb: diagonal max |a/b - 1|, off-diagonal max |a - b| / sqrt(b_ii b_jj) (the
    change in the correlation scale) and max |a/b - 1| element by element."""
    off = ~np.eye(len(Cb), dtype=bool)
    e = np.sqrt(np.diag(Cb))
    return {'diag_max_rel': float(np.max(np.abs(np.diag(Ca) / np.diag(Cb) - 1.))),
            'offdiag_max_abs_over_sqrt_bii_bjj': float(np.max(np.abs(Ca - Cb)[off] / np.outer(e, e)[off])),
            'offdiag_max_rel': float(np.max(np.abs(Ca[off & (Cb != 0)] / Cb[off & (Cb != 0)] - 1.)))
            if np.any(off & (Cb != 0)) else np.nan}


def ksz_subset_mean(cfg: Dict, sample: str, spec: Dict, sel: str, cache: Dict, checks: Dict) -> Optional[Dict]:
    """The kSZ of a third with the third's own mean vR removed (the production masscut convention).

    Profile: the offline estimator (checks/tsz_ksz_joint_resampling.ksz_two_conventions) from the production
    per-object filtering, the catalogue velocities and the selection. Covariance: the production masscut stack's
    bootstrap (ksz.masscut, where it exists: LRG bin 1 and BGS), else the selection run's (whole-catalogue mean
    removed; an approximation, quantified in checks where both exist). Records the checks in *checks*.

    Raises:
        ValueError: If the offline subset_mean profile differs from the production masscut stack (max relative
            difference > REPRO_TOL), or the offline catalogue_mean profile from the selection run (max |difference|
            over max |profile| > REPRO_TOL), where those exist: the per-object inputs are not those of the stacks.
    """
    from tsz_selections import load_selection
    k = cfg['ksz']
    run = load_ksz(cfg, sample, spec, sel)
    prod = load_ksz_dir(cfg, fmt(k['masscut'], ksz_root=k['root'], sample=sample, cat=spec['cat'],
                                 sub=spec.get('sub', ''), sel=sel, mbin=sel.replace('mstar-bin', 'mbin')))
    if run is None and prod is None:
        return None
    po = per_object(cfg, sample, spec, cache)
    spath = fmt(k['selection_file'], tsz_root=cfg['tsz']['root'], cat=spec['cat'], sel=sel)
    keep, _, _ = load_selection(spath, spec['catalogue'], n_obj=len(po['fm']))
    m, prof, means = J.ksz_two_conventions(po['fm'], po['fk'], po['vR'], keep)
    src = prod if prod is not None else run
    chk = {'n_stacked': int(m.sum()), 'mean_vR_removed_km_s': means, 'selection_file': file_record(spath),
           'per_object_dir': po['dir'], 'catalogue': po['catalogue'],
           'covariance_used': ('production masscut bootstrap' if prod is not None else
                               'selection-run bootstrap (whole-catalogue mean removed): an approximation for '
                               'the subset_mean profile')}
    if prod is not None:
        chk['offline_subset_mean_vs_production_masscut_max_abs_uK'] = float(np.max(np.abs(prof['subset_mean'] - prod['profile'])))
        chk['offline_subset_mean_vs_production_masscut_max_rel'] = float(np.max(np.abs(prof['subset_mean'] / prod['profile'] - 1.)))
        chk['production_masscut_profile'] = prod['file']['path']
        if not chk['offline_subset_mean_vs_production_masscut_max_rel'] <= REPRO_TOL:
            raise ValueError(f"{sample}/{sel}: the offline subset_mean profile does not reproduce the production "
                             f"masscut stack {prod['file']['path']} (max rel "
                             f"{chk['offline_subset_mean_vs_production_masscut_max_rel']:.3g} > {REPRO_TOL:g})")
    if run is not None:
        chk['offline_catalogue_mean_vs_selection_run_max_abs_uK'] = float(np.max(np.abs(prof['catalogue_mean'] - run['profile'])))
        chk['offline_catalogue_mean_vs_selection_run_max_over_max_abs'] = \
            chk['offline_catalogue_mean_vs_selection_run_max_abs_uK'] / float(np.max(np.abs(run['profile'])))
        if not chk['offline_catalogue_mean_vs_selection_run_max_over_max_abs'] <= REPRO_TOL:
            raise ValueError(f"{sample}/{sel}: the offline catalogue_mean profile does not reproduce the selection "
                             f"run {run['file']['path']} (max |diff| / max |profile| "
                             f"{chk['offline_catalogue_mean_vs_selection_run_max_over_max_abs']:.3g} > {REPRO_TOL:g})")
    if prod is not None and run is not None:
        chk['selection_run_cov_vs_production_masscut_cov'] = cov_comparison(run['cov'], prod['cov'])
    checks[f"{sample}/{sel}"] = chk
    return {'radii': src['radii'], 'profile': prof['subset_mean'], 'cov': src['cov'], 'n': src['n'],
            'n_src': src['n_src'], 'file': {'path': f"offline (subset_mean) from {po['dir']}"},
            'cov_file': src['cov_file'],
            'cov_source': 'production masscut' if prod is not None else 'selection run (approximation)'}


def ksz_inputs(cfg: Dict, sample: str, spec: Dict, sel: Optional[str], cache: Dict,
               checks: Dict) -> List[Tuple[str, Optional[Dict]]]:
    """(convention, kSZ input or None) for the full sample (one) or a third (one per ksz.zero_v entry)."""
    if sel is None:
        d = load_ksz(cfg, sample, spec, None)
        if d is not None:
            d['cov_source'] = 'production'
        return [(FULL_ZV, d)]
    out = []
    for zv in cfg['ksz'].get('zero_v', ['catalogue_mean']):
        if zv == 'catalogue_mean':
            d = load_ksz(cfg, sample, spec, sel)
            if d is not None:
                d['cov_source'] = 'selection run'
            out.append((zv, d))
        elif zv == 'subset_mean':
            out.append((zv, ksz_subset_mean(cfg, sample, spec, sel, cache, checks)))
        else:
            raise ValueError(f"ksz.zero_v entries must be in {ZERO_V}, got {zv!r}")
    return out


def load_cross(cfg: Dict, sample: str, sel: Optional[str], map_tag: str,
               factor: float) -> Tuple[Optional[np.ndarray], str]:
    """The optional tSZ-kSZ cross-covariance Cov(y_i, tau_j) listed (config cross_cov) for this sample, selection
    and map: the joint bootstrap's Cov(y_data, kSZ) [y uK] (checks/tsz_ksz_joint_resampling.py, key cov_y_ksz)
    times the tau factor [1/uK]. The y of the fit is data minus random, and Cov(y_d - y_r, kSZ) = Cov(y_d, kSZ)
    (the random catalogue is independent of the data objects), so the covariance itself is used, not a
    correlation rescaled by the data-minus-random errors."""
    for e in cfg.get('cross_cov') or []:
        if e['sample'] == sample and e.get('selection') == sel and e['map'] == map_tag:
            with np.load(e['path'], allow_pickle=False) as f:
                meta = json.loads(str(f['meta'])) if 'meta' in f.files else {}
                if meta.get('map') not in (None, map_tag):
                    raise ValueError(f"{e['path']} is for map {meta.get('map')}, not {map_tag}")
                return f[e.get('key', 'cov_y_ksz')] * factor, os.path.realpath(e['path'])
    return None, ''


##################################################################################
# Outputs

def check_inside(path: str, root: str) -> str:
    """Real path of *path* after checking it lies strictly inside *root* (as tsz_maps.check_inside)."""
    real, real_root = os.path.realpath(path), os.path.realpath(root)
    if not real.startswith(real_root.rstrip(os.sep) + os.sep):
        raise ValueError(f"refusing to write {path}: outside the output root {root}")
    return real


def write_text(path: str, root: str, text: str) -> None:
    """Write through a temporary file and os.replace, inside root only."""
    check_inside(path, root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.tmp{os.getpid()}"
    with open(tmp, 'w') as f:
        f.write(text)
    os.replace(tmp, path)


def csv_text(rows: List[Dict], note: str) -> str:
    """Rows as CSV with '# ' comment lines of the note on top."""
    keys = list(dict.fromkeys(k for r in rows for k in r))

    def f(v):
        if v is None:
            return ''
        if isinstance(v, (bool, np.bool_)):
            return str(bool(v))
        if isinstance(v, (int, np.integer)):
            return str(int(v))
        if isinstance(v, (float, np.floating)):
            return 'inf' if v == np.inf else ('-inf' if v == -np.inf else f"{v:.6g}")
        s = str(v)
        return f'"{s}"' if ',' in s else s
    head = ''.join(f"# {line}\n" for line in note.splitlines())
    return head + ','.join(keys) + '\n' + ''.join(','.join(f(r.get(k)) for k in keys) + '\n' for r in rows)


def save_figure(fig, stem: str, root: str, copy_dir: Optional[str]) -> List[str]:
    """PNG + PDF inside root (temp then replace), copied to copy_dir if given."""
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
            shutil.copy2(f"{stem}.{ext}", os.path.join(copy_dir, os.path.basename(stem) + '.' + ext))
            written.append(os.path.join(copy_dir, os.path.basename(stem) + '.' + ext))
    plt.close(fig)
    return written


def _git_commit() -> str:
    try:
        here = os.path.dirname(os.path.abspath(__file__))
        return subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=here, capture_output=True, text=True,
                              timeout=20).stdout.strip()
    except Exception:  # noqa: BLE001
        return ''


##################################################################################
# Run

def sel_label(sel: Optional[str]) -> str:
    return 'full' if sel is None else sel


def run(cfg: Dict) -> Dict[str, List[Dict]]:
    """Fit every sample x selection x map x range; write the tables, the sidecar and the figures."""
    out = cfg['output']
    root, tag = out['out_dir'], out['tag']
    conv = cfg['conversion']
    ranges = cfg['ranges']
    deltas = [float(d) for d in cfg.get('deltas', [1., 4.])]
    fit_rows, prof_rows, snr_rows, notes, inputs = [], [], [], [], {}
    fits, cache, checks = {}, {}, {}
    for sample, spec in cfg['samples'].items():
        factor = tau_per_uK(spec['r_V'], conv['T_CMB_K'], conv['v_los_km_s'], conv['c_km_s'])
        for sel, zv, ksz in [(sl, z, d) for sl in cfg['selections']
                             for z, d in ksz_inputs(cfg, sample, spec, sl, cache, checks)]:
            if ksz is None:
                notes.append(f"{sample}/{sel_label(sel)}/{zv}: kSZ input missing, skipped")
                continue
            A = hartlap(ksz['n'], len(ksz['profile'])) * np.linalg.inv(ksz['cov'])
            snr9 = float(np.sqrt(ksz['profile'] @ A @ ksz['profile']))
            snr_rows.append({'sample': sample, 'selection': sel_label(sel), 'zero_v': zv,
                             'ksz_snr_chi2_all9_boot': snr9,
                             'n_boot': ksz['n'], 'n_boot_from': ksz['n_src'], 'ksz_file': ksz['file']['path']})
            tau, Ct = ksz_to_tau(ksz['profile'], ksz['cov'], factor)
            for map_tag in cfg['tsz']['maps']:
                tsz = load_tsz(cfg, sample, spec, sel, map_tag)
                if tsz is None:
                    notes.append(f"{sample}/{sel_label(sel)}/{map_tag}: tSZ input missing, skipped")
                    continue
                if not np.allclose(tsz['radii'], ksz['radii'], rtol=1e-6, atol=0):
                    raise ValueError(f"{sample}/{sel_label(sel)}: tSZ radii {tsz['radii']} != kSZ {ksz['radii']}")
                cross, cross_path = load_cross(cfg, sample, sel, map_tag, factor)
                key = (sample, sel_label(sel), zv, map_tag)
                inputs['/'.join(key)] = {'ksz_cov_source': ksz['cov_source'],
                                         'tsz_selection_check': tsz['selection_check'], 'tsz': tsz['file'], 'tsz_cov': tsz['kind'], 'tsz_n': tsz['n'],
                                         'ksz': ksz['file'], 'ksz_cov': ksz['cov_file'], 'ksz_n_boot': ksz['n'],
                                         'tau_per_uK': factor, 'cross_cov': cross_path or None}
                radii = tsz['radii']
                for rg in ranges:
                    sel_bins = (radii >= rg['r_min'] - 1e-6) & (radii <= rg['r_max'] + 1e-6)
                    ib = np.where(sel_bins)[0]
                    c = None if cross is None else cross[np.ix_(ib, ib)]
                    r = fit_ratio(tsz['profile'][ib], tsz['cov'][np.ix_(ib, ib)], tau[ib], Ct[np.ix_(ib, ib)],
                                  n_y=tsz['n'], n_tau=ksz['n'], cov_yt=c, deltas=deltas)
                    fits[key + (rg['name'],)] = r
                    me = conv['m_e_c2_keV']
                    row = {'sample': sample, 'cat': spec['cat'], 'selection': sel_label(sel), 'zero_v': zv,
                           'ksz_cov_source': ksz['cov_source'], 'map': map_tag,
                           'range': rg['name'], 'R0_bins': ' '.join(f"{x:g}" for x in radii[ib]),
                           'n_bins': len(ib), 'theta': r['theta']}
                    for d in deltas:
                        k = f"{d:g}"
                        row.update({f'theta_lo_d{k}': r[f'lo_{k}'], f'theta_hi_d{k}': r[f'hi_{k}'],
                                    f'interval_d{k}': r[f'status_{k}']})
                    row.update({'chi2_min': r['chi2_min'], 'dof': r['dof'], 'pte': r['pte'],
                                'chi2_inf': r['chi2_inf'], 'chi2_theta0': r['chi2_zero'],
                                'theta_alt': r['theta_alt'], 'chi2_alt': r['chi2_alt'],
                                'kT_eff_keV': r['theta'] * me})
                    for d in deltas:
                        k = f"{d:g}"
                        row.update({f'kT_lo_d{k}_keV': r[f'lo_{k}'] * me, f'kT_hi_d{k}_keV': r[f'hi_{k}'] * me})
                    row.update({'snr_y': r['snr_y'], 'snr_tau': r['snr_tau'], 'hartlap_y': r['hartlap_y'],
                                'hartlap_tau': r['hartlap_tau'], 'n_y': tsz['n'], 'n_tau': ksz['n'],
                                'tsz_cov': tsz['kind'], 'r_V': spec['r_V'], 'tau_per_uK': factor,
                                'cross_cov': bool(c is not None), 'flag': rg.get('flag', '') or '',
                                'tsz_file': tsz['file']['path'], 'ksz_file': ksz['file']['path']})
                    fit_rows.append(row)
                ey, et = np.sqrt(np.diag(tsz['cov'])), np.sqrt(np.diag(Ct))
                th = fits[key + (cfg['figures']['range'],)]['theta']
                for i, R in enumerate(radii):
                    prof_rows.append({'sample': sample, 'selection': sel_label(sel), 'zero_v': zv, 'map': map_tag,
                                      'R0': R,
                                      'y': tsz['profile'][i], 'y_err': ey[i], 'ksz_uK': ksz['profile'][i],
                                      'ksz_err_uK': np.sqrt(ksz['cov'][i, i]), 'tau': tau[i], 'tau_err': et[i],
                                      'theta_fig_range': th, 'theta_tau': th * tau[i], 'theta_tau_err': abs(th) * et[i]})
    note_fit = (
        f"tSZ/kSZ ratio theta = <Delta y>/<Delta tau>, the v2 filter (DSigma_lensing); tsz_ksz_ratio.py, config "
        f"{cfg['_config_path']}.\n"
        "tau = T_kSZ / (r_V T_CMB v_los / c): T_CMB = {T_CMB_K} K, v_los = {v_los_km_s} km/s, c = {c_km_s} km/s "
        "(DESIxHSC-Lensing src/utils.py:201-311 and plot_ratio_all.py:298-330); r_V per row.\n".format(**conv)
        + "chi2(theta) = (y - theta tau)^T (C_y/h_y + theta^2 C_tau/h_tau [- theta (C_yt + C_yt^T)])^-1 (y - theta tau): "
        "the profile over the true tau profile; h the Hartlap factors (each covariance divided by its own); "
        "dof = n_bins - 1, pte tests that the shapes agree.\n"
        "theta_lo/hi_dD: Delta chi2 = D interval; +-inf and interval 'open_*': chi2 stays below the level up to "
        "theta = +-inf (chi2_inf = tau^T C_tau^-1 tau); '+disjoint': the set has another piece. chi2_min close to "
        "chi2_inf: the fit is uninformative (with a low pte, the shapes disagree). theta_alt, chi2_alt: another "
        "local minimum of chi2(theta), if any.\n"
        f"kT_eff = theta m_e c^2 (m_e c^2 = {conv['m_e_c2_keV']} keV): the temperature of the stack (no beam, no "
        "mass-weighting correction). snr_y, snr_tau: sqrt(chi2) against zero over the same bins (Hartlap).\n"
        "hartlap_tau for the 10,000-resample bootstrap (0.9993 for six bins) only accounts for the finite number of "
        "resamples; it is not a genuine correction of the bootstrap covariance.\n"
        "tSZ: data minus random (full sample) or d_sel - r_full (stellar-mass thirds), jackknife unless tsz_cov "
        "says boot. kSZ: ThumbStack ksz_uniformweight, bootstrap. PROVISIONAL.\n"
        "zero_v (stellar-mass thirds): subset_mean = the third's own mean vR removed (production masscut "
        "convention; primary): offline profile, covariance from the production masscut stack where it exists "
        "(ksz_cov_source), else from the selection run (an approximation; see the JSON checks); catalogue_mean = the "
        "whole catalogue's mean removed: the selection run (make_ksz_selection_stacks.py). Full sample: the two "
        "coincide.")
    if notes:
        note_fit += '\nSkipped: ' + '; '.join(notes)
    write_text(os.path.join(root, f"ksz_ratio_{tag}.csv"), root, csv_text(fit_rows, note_fit))
    write_text(os.path.join(root, f"ksz_ratio_{tag}_profiles.csv"), root, csv_text(
        prof_rows, f"Profiles behind ksz_ratio_{tag}.csv: y (tSZ measurement), ksz_uK (ThumbStack), tau = "
                   "ksz_uK * tau_per_uK, errors from the diagonals; theta_tau with theta from the figure range "
                   f"({cfg['figures']['range']})."))
    write_text(os.path.join(root, f"ksz_ratio_{tag}_ksz_snr.csv"), root, csv_text(
        snr_rows, "kSZ sqrt(chi2) against zero, all nine bins, bootstrap covariance with the Hartlap factor "
                  "(the plan's 10.04 for LRG bin 1)."))
    side = {'config_path': cfg['_config_path'], 'config': {k: v for k, v in cfg.items() if k != '_config_path'},
            'inputs': inputs, 'subset_mean_checks': checks, 'skipped': notes,
            'hartlap_note': 'The Hartlap factor on the 10,000-resample kSZ bootstrap covariance (0.9993 for six bins) '
                            'only accounts for the finite number of resamples; it is not a genuine correction.', 'git_commit': _git_commit(),
            'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
    write_text(os.path.join(root, f"ksz_ratio_{tag}.json"), root, json.dumps(side, indent=1, default=str))
    figs = figures(cfg, fits, prof_rows)
    for line in notes:
        print(f"[ksz_ratio] {line}")
    print(f"[ksz_ratio] wrote {os.path.join(root, f'ksz_ratio_{tag}.csv')} ({len(fit_rows)} rows) and "
          f"{len(figs)} figure files")
    return {'fits': fit_rows, 'profiles': prof_rows, 'ksz_snr': snr_rows, 'notes': notes, 'figures': figs}


##################################################################################
# Figures

def fit_usable(r: Optional[Dict]) -> Tuple[bool, str]:
    """Whether a fit gives a usable temperature: a finite theta > 0 with a closed Delta chi2 = 1 interval.

    The rule of tsz_summary_figures.py (is_T: interval_d1 == 'closed' and theta > 0, about line 217).

    Returns:
        (usable, reason): the reason is '' when usable, else a short note for the figure.
    """
    if r is None:
        return False, 'no fit'
    if 'status_1' not in r:     # a config without the Delta chi2 = 1 level: no interval to judge
        return False, 'no Delta chi2 = 1 interval'
    why = []
    if not (np.isfinite(r['theta']) and r['theta'] > 0):
        why.append('theta <= 0' if np.isfinite(r['theta']) else 'theta unbounded')
    if r['status_1'] != 'closed':
        why.append(f"interval {r['status_1']}")
    return not why, ', '.join(why)


def figures(cfg: Dict, fits: Dict, prof_rows: List[Dict], suffix: str = '',
            marked: Optional[List[Tuple[str, str, str, str]]] = None, guard_teff: bool = False) -> List[str]:
    """T_eff against stellar-mass third per sample and map (thirds under every zero_v convention); y and theta tau
    overlaid per sample and selection (thirds under the primary convention). theta tau is drawn only where the fit
    is usable (fit_usable); otherwise the panel keeps y and notes the failed fit, and (sample, selection, map,
    reason) is appended to *marked* if given. *suffix* is appended to every figure name. guard_teff: the T_eff
    figure also lists every unusable fit (fit_usable) as 'temperature fit failed' instead of drawing it (the
    figures-only mode); False keeps the earlier behaviour (only open intervals listed)."""
    out, fc = cfg['output'], cfg['figures']
    root, tag, copy_dir = out['out_dir'], out['tag'], out.get('figure_copy_dir')
    rng, me = fc['range'], cfg['conversion']['m_e_c2_keV']
    samples, sels, maps = list(cfg['samples']), [sel_label(s) for s in cfg['selections']], cfg['tsz']['maps']
    written = []
    if not fits:
        return written
    # (1) T_eff per sample against the selection (full, then the thirds under each zero_v convention: the first
    # listed, the primary, filled; the others hollow and offset)
    zvs = list(cfg['ksz'].get('zero_v', ['catalogue_mean']))
    fig, axes = plt.subplots(1, len(maps), figsize=(5.5 * len(maps), 4), sharey=True, squeeze=False)
    for ax, m in zip(axes[0], maps):
        closed, opened = [], []
        for j, s in enumerate(samples):
            col = f"C{j}"
            for zi, zv in enumerate(zvs):
                xs, ys, lo, hi, opn = [], [], [], [], []
                for i, sl in enumerate(sels):
                    r = fits.get((s, sl, FULL_ZV if sl == 'full' else zv, m, rng))
                    if r is None or (sl == 'full' and zi > 0):
                        continue
                    x = i + 0.07 * (j - len(samples) / 2) + 0.025 * zi
                    ok, why = fit_usable(r)
                    if guard_teff and not ok:          # unusable fit: listed, not drawn
                        opened.append((x, r['theta'] * me, f"{s} {zv}", col, 'temperature fit failed'))
                        continue
                    if not np.isfinite(r['theta']):   # best fit at theta = +-inf: listed, not drawn
                        opened.append((x, r['theta'] * me, f"{s} {zv}", col, 'best fit unbounded'))
                        continue
                    xs.append(x)
                    ys.append(r['theta'] * me)
                    lo.append(r['lo_1'] * me)
                    hi.append(r['hi_1'] * me)
                    opn.append(r['status_1'] != 'closed')   # open or disjoint: listed, not drawn to scale
                if not xs:
                    continue
                xs, ys, lo, hi, opn = np.array(xs), np.array(ys), np.array(lo), np.array(hi), np.array(opn)
                yl = np.where(np.isfinite(lo), ys - lo, 0.)
                yh = np.where(np.isfinite(hi), hi - ys, 0.)
                if np.any(~opn):
                    ax.errorbar(xs[~opn], ys[~opn], yerr=[yl[~opn], yh[~opn]], fmt='o' if zi == 0 else 's',
                                mfc=col if zi == 0 else 'none', color=col, capsize=3,
                                label=s if zi == 0 else None)
                for x, yv in zip(xs[opn], ys[opn]):   # open or disjoint intervals: listed, not drawn to scale
                    opened.append((x, yv, f"{s} {zv}", col, f"{yv:.2g} keV, interval not closed"))
                closed += list(lo[~opn]) + list(hi[~opn])
        if closed:
            pad = 0.15 * (max(closed) - min(closed) + 1e-3)
            ax.set_ylim(min(min(closed), 0.) - pad, max(closed) + pad)
        for x, yv, s, col, what in opened:
            ax.annotate(f"{s}: {what}", (x, ax.get_ylim()[0]), textcoords='offset points', xytext=(2, 6),
                        fontsize=7, rotation=90, color=col or 'k')
        ax.axhline(0, color='k', lw=0.5)
        ax.set_xticks(range(len(sels)))
        ax.set_xticklabels(sels, rotation=20)
        ax.set_title(f"{m}, {rng}")
        ax.set_ylabel(r'$k_B T_{\rm eff}$ [keV] (stack; $\Delta\chi^2=1$)')
    for zi, zv in enumerate(zvs):
        axes[0][0].errorbar([], [], yerr=[], fmt='o' if zi == 0 else 's', mfc='k' if zi == 0 else 'none',
                            color='k', label=f"thirds: {zv}" + (' (primary)' if zi == 0 else ''))
    axes[0][0].legend(fontsize=7)
    fig.suptitle('tSZ/kSZ, the v2 filter (DSigma_lensing); provisional', fontsize=10)
    written += save_figure(fig, os.path.join(root, 'figures', f"ksz_ratio_{tag}_teff{suffix}"), root, copy_dir)
    # (2) profiles: y and theta tau, one figure per map, samples in rows and selections in columns
    for m in maps:
        fig, axes = plt.subplots(len(samples), len(sels), figsize=(3.2 * len(sels), 2.4 * len(samples)),
                                 squeeze=False, sharex=True)
        for i, s in enumerate(samples):
            for j, sl in enumerate(sels):
                ax = axes[i][j]
                rows = [r for r in prof_rows if r['sample'] == s and r['selection'] == sl and r['map'] == m
                        and r['zero_v'] in (FULL_ZV, zvs[0])]
                if not rows:
                    ax.set_axis_off()
                    continue
                R = np.array([r['R0'] for r in rows])
                ax.errorbar(R, [r['y'] * 1e8 for r in rows], yerr=[r['y_err'] * 1e8 for r in rows], fmt='o',
                            ms=3, capsize=2, label='y')
                ok, why = fit_usable(fits.get((s, sl, rows[0]['zero_v'], m, rng)))
                if ok:
                    ax.errorbar(R + 0.06, [r['theta_tau'] * 1e8 for r in rows],
                                yerr=[r['theta_tau_err'] * 1e8 for r in rows], fmt='s', ms=3, capsize=2,
                                label=r'$\hat\theta\,\tau$')
                else:   # a failed fit: no theta tau curve
                    ax.text(0.5, 0.06, f"temperature fit failed\n({why})", transform=ax.transAxes, ha='center',
                            va='bottom', fontsize=7, color='C3')
                    if marked is not None:
                        marked.append((s, sl, m, why))
                ax.axhline(0, color='k', lw=0.5)
                rr = next(g for g in cfg['ranges'] if g['name'] == rng)
                ax.axvspan(rr['r_min'] - 0.3, rr['r_max'] + 0.3, color='0.9', zorder=0)
                th = rows[0]['theta_fig_range']
                ax.set_title(f"{s} {sl}: kT={th * me:.2f} keV" if ok else f"{s} {sl}: no usable kT", fontsize=8)
                if j == 0:
                    ax.set_ylabel(r'$10^8\times$')
                if i == len(samples) - 1:
                    ax.set_xlabel(r"$R_0$ [arcmin]")
        axes[0][0].legend(fontsize=7)
        fig.suptitle(f"y and theta*tau ({m}; theta from {rng}, shaded; thirds: {zvs[0]}); provisional", fontsize=10)
        fig.tight_layout()
        written += save_figure(fig, os.path.join(root, 'figures', f"ksz_ratio_{tag}_profiles_{m}{suffix}"), root,
                               copy_dir)
    return written


def read_table(path: str) -> List[Dict]:
    """Rows of a csv_text table (the '# ' note lines skipped), numbers as floats."""
    import io
    import pandas as pd
    with open(path) as f:
        text = ''.join(line for line in f if not line.startswith('# '))
    return pd.read_csv(io.StringIO(text), keep_default_na=False, na_values=['']).to_dict('records')


def figures_from_tables(cfg: Dict, suffix: str, copy_dir: Optional[str] = None,
                        marked: Optional[List] = None) -> List[str]:
    """The figures alone, from the tables a full run wrote (ksz_ratio_{tag}.csv and _profiles.csv), under names
    ending in *suffix* (no table is written; existing figures are not overwritten)."""
    if not suffix:
        raise ValueError('figures-only mode needs a suffix (it never overwrites the run\'s figures)')
    out = cfg['output']
    root, tag = out['out_dir'], out['tag']
    fit_rows = read_table(os.path.join(root, f"ksz_ratio_{tag}.csv"))
    prof_rows = read_table(os.path.join(root, f"ksz_ratio_{tag}_profiles.csv"))
    fits = {(r['sample'], r['selection'], r['zero_v'], r['map'], r['range']):
            {'theta': float(r['theta']), 'lo_1': float(r['theta_lo_d1']), 'hi_1': float(r['theta_hi_d1']),
             'status_1': r['interval_d1']} if 'interval_d1' in r else
            {'theta': float(r['theta'])} for r in fit_rows}
    cfg2 = dict(cfg, output=dict(out, figure_copy_dir=copy_dir))
    stems = [f"ksz_ratio_{tag}_teff{suffix}"] + [f"ksz_ratio_{tag}_profiles_{m}{suffix}" for m in cfg['tsz']['maps']]
    for st in stems:
        for d in [os.path.join(root, 'figures')] + ([copy_dir] if copy_dir else []):
            for ext in ('png', 'pdf'):
                if os.path.exists(os.path.join(d, f"{st}.{ext}")):
                    raise FileExistsError(f"{os.path.join(d, st)}.{ext} exists: choose another suffix")
    return figures(cfg2, fits, prof_rows, suffix=suffix, marked=marked, guard_teff=True)


def main(argv: Optional[List[str]] = None) -> None:
    p = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    p.add_argument('-p', '--config', required=True, help='configs/tsz/ksz_ratio_*.yaml')
    p.add_argument('--figures-only', action='store_true',
                   help='redraw the figures from the existing tables (needs --suffix; writes no table)')
    p.add_argument('--suffix', default='', help='appended to the figure names (--figures-only)')
    p.add_argument('--figure-copy-dir', default=None, help='copy folder of the figures (--figures-only)')
    a = p.parse_args(argv)
    with open(a.config) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(a.config)
    if not a.figures_only and (a.suffix or a.figure_copy_dir):
        print('[ksz_ratio] WARNING: --suffix and --figure-copy-dir only act with --figures-only; ignored')
    if a.figures_only:
        marked = []
        written = figures_from_tables(cfg, a.suffix, a.figure_copy_dir, marked)
        for s, sl, m, why in marked:
            print(f"[ksz_ratio] no theta*tau drawn: {s}/{sl}/{m} ({why})")
        print(f"[ksz_ratio] wrote {len(written)} figure files: " + ' '.join(written))
        return
    res = run(cfg)
    for r in res['ksz_snr']:
        print(f"[ksz_ratio] kSZ sqrt(chi2), nine bins, bootstrap: {r['sample']}/{r['selection']} "
              f"{r['ksz_snr_chi2_all9_boot']:.3f} (n_boot {r['n_boot']}, {r['n_boot_from']})")


if __name__ == '__main__':
    main()
