"""
tsz_ksz_ratio_sims.py
The tSZ/kSZ ratio theta = <Delta y>/<Delta tau> = k_B T_eff/(m_e c^2) of the data (tsz_ksz_ratio.py) against the
same ratio in simulations, like for like: the same haloes (the simulation's SHAM of each data sample), the same filter
(the v2 filter, `DSigma_lensing`, nine bins), the same 1.6' beam and the same estimator with the data's weights.

Data side (read only, through tsz_ksz_ratio.py's loaders and fit_ratio; nothing re-implemented): the data config
(`data.config`, e.g. configs/tsz/ksz_ratio_more_randoms.yaml) gives the tSZ and kSZ inputs, the kSZ -> tau conversion,
the covariances, the Hartlap handling, the y maps, the stellar-mass thirds, the radial ranges and the constants. One
mean-velocity convention for the thirds, `data.zero_v` (the primary, subset_mean: the third's own mean vR removed; its
profile needs the per-object kSZ filtering, about a minute for the five samples). Every data fit is recomputed and
compared with the data script's CSV as written (the same '.6g' strings): theta, the Delta chi2 intervals and their
status, chi2_min, pte, n_y, n_tau. A difference stops the run (the message says whether the input files still match the
records of the data JSON).

Simulation side, one file per target and simulation, `{sims_root}/{target}/{sim_label}.npz` (the labels per target
come from the config). LRG bins 3 and 4 share the target LRG_z34: their stellar-mass thirds are different cuts compared
with one simulation third, and both full samples are compared with the same haloes (column sim_target_shared_by).
Arrays: R_arcmin (9,); string arrays variants, beams,
selections; y and tau [variant, beam, sel, R]; y_boot and tau_boot [variant, beam, sel, boot, R] (the same halo
resamples for y and tau); n_halo, mean_log10_mstar, mean_log10_mparent, log10_mean_mparent [variant, sel]; a .json
sidecar with the settings. Everything is indexed by name, never by position; R_arcmin must equal the data radii
(allclose) or the run stops. A missing file is skipped with a note.

Simulation theta: for each data sample, selection, y map, simulation, variant, beam and radial range,
    theta_sim = argmin_theta (y_s - theta tau_s)^T (C_y/h_y + theta^2 C_tau/h_tau)^-1 (y_s - theta tau_s),
with C_y, C_tau the DATA covariances (and Hartlap factors) of the matching sample, selection and y map: the
simulation is weighted across bins as the data are (with noise-free profiles a weighted ratio). No tSZ-kSZ
cross-covariance enters (the data config's cross_cov is used for the data fit only). Evaluated in the whitened basis
P = U^T L^-1 (C_y/h_y = L L^T, L^-1 (C_tau/h_tau) L^-T = U diag(lam) U^T):
    chi2(theta) = sum_k (a_k - theta b_k)^2 / (1 + theta^2 lam_k),   a = P y_s, b = P tau_s,
on a grid theta = s tan(phi) (s = |a| / |b|), refined by bisection of d chi2/d theta. The best fit is theta = +-inf
by fit_ratio's rules on fit_ratio's own grid whatever grid brackets the minimum (chi2(+-inf) below the finite minimum,
or the argmin of fit_ratio's 4001-point grid within N_EDGE steps of phi = +-pi/2), so the coarser grid of the
resamples (sims.boot_n_phi) changes nothing but the cost; the sign at exactly tau_s = 0 is arbitrary, as in fit_ratio.
Its error: the same estimator on every bootstrap resample of the simulation's haloes. p16 and p84 over ALL resamples
(numpy's linear interpolation, a resample at +-inf ordered beyond every finite value on its side, so a percentile can
be infinite: an open interval, flagged); the standard deviation (ddof = 1) over the finite resamples only, in its own
column (theta_sim_std_finite); the number and fraction of non-finite resamples, flagged above sims.max_nonfinite_frac
(2%). Also the plain per-bin ratio y_s/tau_s and the ratio of sums sum(y_s)/sum(tau_s) over the range, to show how
much the weighting matters.

Normalisation of tau: the data tau is T_kSZ / (r_V T_CMB v_los / c) with v_los = 300 km/s and r_V = 0.65 (LRG) or
0.64 (BGS) (the data config), while the simulations give the true tau. data/simulation, A_tau and A_y/A_tau are
therefore like for like only up to the factor r_V v_los against the true velocity normalisation of each sample
(theta_data scales as r_V v_los); nsigma_from_1 assumes that factor is 1.

Comparison (beam `sims.data_beam`, 1.6'), per data sample x selection x y map x simulation x variant x range:
- the data theta with its Delta chi2 = 1 interval (status as in the data CSV), the simulation theta with its
  bootstrap interval, data/simulation r = theta_d/theta_s and its error in two pieces, each exact: the data piece
  maps the data interval [lo, hi] to [lo/theta_s, hi/theta_s], the simulation piece maps the bootstrap interval
  [p16, p84] to theta_d/[p84, p16]; on each side the combined error is the quadrature sum of the two pieces
  (independent errors, first order). Combined only when the data interval is 'closed' and the simulation interval is
  finite, contains theta_s and excludes zero; otherwise flagged (ratio_flag) and left empty. nsigma_from_1 = (r - 1)
  over the combined error on the side facing 1;
- the profiles' goodness of fit, without the ratio: amplitudes A_y (y_d = A_y y_s) and A_tau (tau_d = A_tau tau_s),
  generalised least squares with the data covariance (Hartlap); their errors in two pieces, the data's
  ((s^T C^-1 s)^-1/2) and the simulation's (the standard deviation of the same fit on each simulation resample, the
  data weights unchanged), and their quadrature sum (likewise for A_y/A_tau, the simulation piece from the
  per-resample ratio); chi2_min (dof = n_bins - 1) and PTE, and chi2 and PTE of the simulation as it is (A = 1,
  dof = n_bins), both with the data covariance only. A simulation can match theta while missing both
  profiles; A_y/A_tau is close to data/simulation when the profiles are proportional.
- k_B T_eff = theta m_e c^2 (the data config's m_e_c2_keV) in keV.

Beam table: theta(beam)/theta(nobeam) and the y and tau amplitudes beam/nobeam (weighted, with the data's C_y or
C_tau: A = m^T W d / m^T W m with m the nobeam profile; and as ratios of sums), with two errors of the theta factor:
from the per-resample factor (valid only if resample k is the same haloes in both beams, which the schema does not
promise) and from the two bootstrap standard deviations in quadrature (valid if the beams' resamples are independent).
The spread of the theta beam factor across simulations per sample, map, selection, variant and range (mean, standard
deviation with ddof = 1, min, max, (max - min)/mean, and the standard deviation over the median per-simulation
bootstrap error): whether the beam factor of the ratio is simulation-independent.

Mass table: n_halo, mean log10 M*, mean log10 M_parent and log10 mean M_parent per simulation, variant and selection,
next to theta_sim (beam `sims.data_beam`, the figure range, each map's weights) and the ratio of sums, so the
M^(5/3)-against-M weighting can be read off.

Outputs under output.out_dir (temp then replace, inside it only): ksz_ratio_sims_{tag}_{comparison, sim_theta, beam,
beam_spread, mass, sim_profiles, data_check}.csv, ksz_ratio_sims_{tag}.json (config, every input with size and mtime,
the simulations' sidecars, notes), figures (PNG + PDF) in figures/ and copied to output.figure_copy_dir ('auto': the
run date's {figure_copy_root}/YYYY-MM/MM-DD): (i) k_B T_eff per sample against selection, data for both y maps,
simulations one colour each, variant by line style; (ii) y(R) and theta tau(R), data and simulations, full samples.
Data intervals that are not plain 'closed' are flagged and not drawn to scale.

Run from desi/spec_Y3/ in rhliu_tSZ (login node):
    python tsz_ksz_ratio_sims.py -p configs/tsz/ksz_ratio_sims.yaml --dry-run      # what it would read
    python tsz_ksz_ratio_sims.py -p configs/tsz/ksz_ratio_sims.yaml --data-check   # data fits against the CSV only
    python tsz_ksz_ratio_sims.py -p configs/tsz/ksz_ratio_sims.yaml                # everything
--samples and --selections ('full', 'mstar-bin0of3', ...) restrict the data side (the full samples need no
per-object reads). Measured on 2026-11-20 with one thread (the BLAS thread variables default to 1 below): the data
check of all 120 fits 56 s and 1.1 GB; a full run on 20 synthetic simulation files of the schema with 1000 resamples
each 4 min 12 s, 1.1 GB.
"""
import argparse
import copy
import csv
import datetime
import glob
import json
import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

# the fits use 2x2 to 9x9 matrices: threaded BLAS only adds overhead (and login-node load); an explicit setting wins
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import stats  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsz_ksz_ratio as R  # noqa: E402

SIM_STRINGS = ('variants', 'beams', 'selections')
SIM_PROFILES = ('y', 'tau')
SIM_BOOTS = ('y_boot', 'tau_boot')
SIM_MASSES = ('n_halo', 'mean_log10_mstar', 'mean_log10_mparent', 'log10_mean_mparent')
N_BISECT = 200   # bisection steps of d chi2 / d theta (stops early at machine precision)


##################################################################################
# Simulation files

def _strings(a: np.ndarray, name: str, path: str) -> List[str]:
    """A 1-d string array (unicode or bytes) as a list of str; refuses object arrays."""
    if a.ndim != 1:
        raise ValueError(f"{path}: {name} must be 1-d, got shape {a.shape}")
    if a.dtype.kind == 'U':
        out = [str(x) for x in a.tolist()]
    elif a.dtype.kind == 'S':
        out = [x.decode() for x in a.tolist()]
    else:
        raise ValueError(f"{path}: {name} must be a string array, got dtype {a.dtype}")
    if len(set(out)) != len(out):
        raise ValueError(f"{path}: {name} has repeated names {out}")
    return out


def load_sim(path: str, radii: np.ndarray) -> Dict:
    """Read and validate one simulation file of the fixed schema.

    Args:
        path: The .npz file.
        radii: The data radii [arcmin]; R_arcmin must equal them (np.allclose, rtol 1e-6).

    Returns:
        Dict with the name -> index maps ('variants', 'beams', 'selections'), the arrays, n_boot, the file record and
        the JSON sidecar (None if absent).

    Raises:
        ValueError: On a missing array, a wrong shape or dtype, or radii that differ from the data's.
    """
    need = ('R_arcmin',) + SIM_STRINGS + SIM_PROFILES + SIM_BOOTS + SIM_MASSES
    with np.load(path, allow_pickle=False) as f:
        miss = [k for k in need if k not in f.files]
        if miss:
            raise ValueError(f"{path}: missing arrays {miss}")
        arr = {k: f[k].copy() for k in need}
    names = {k: _strings(arr[k], k, path) for k in SIM_STRINGS}
    nv, nb, ns = (len(names[k]) for k in SIM_STRINGS)
    rad = np.asarray(arr['R_arcmin'], float)
    if rad.ndim != 1:
        raise ValueError(f"{path}: R_arcmin must be 1-d")
    nR = len(rad)
    if nR != len(radii) or not np.allclose(rad, radii, rtol=1e-6, atol=0):
        raise ValueError(f"{path}: R_arcmin {rad} differs from the data radii {np.asarray(radii)}")
    for k in SIM_PROFILES:
        if arr[k].shape != (nv, nb, ns, nR):
            raise ValueError(f"{path}: {k} has shape {arr[k].shape}, expected {(nv, nb, ns, nR)}")
    nboot = arr['y_boot'].shape[3] if arr['y_boot'].ndim == 5 else -1
    for k in SIM_BOOTS:
        if arr[k].shape != (nv, nb, ns, nboot, nR) or nboot < 2:
            raise ValueError(f"{path}: {k} has shape {arr[k].shape}, expected {(nv, nb, ns, 'n_boot >= 2', nR)}")
    for k in SIM_MASSES:
        if arr[k].shape != (nv, ns):
            raise ValueError(f"{path}: {k} has shape {arr[k].shape}, expected {(nv, ns)}")
    side_path = os.path.splitext(path)[0] + '.json'
    side = None
    if os.path.exists(side_path):
        with open(side_path) as fh:
            side = json.load(fh)
    idx = {k: {n: i for i, n in enumerate(names[k])} for k in SIM_STRINGS}
    return {'path': os.path.realpath(path), 'record': R.file_record(path), 'names': names, 'idx': idx,
            'arrays': arr, 'n_boot': int(nboot), 'radii': rad, 'sidecar': side,
            'sidecar_record': R.file_record(side_path) if side is not None else None}


def sim_get(sim: Dict, key: str, variant: str, beam: Optional[str] = None,
            sel: Optional[str] = None) -> np.ndarray:
    """Array *key* of a simulation at the named variant (and beam and selection), indexed by name.

    Raises:
        KeyError: If a name is not in the file's string arrays.
    """
    ix = sim['idx']
    iv = ix['variants'][variant]
    if key in SIM_MASSES:
        return sim['arrays'][key][iv, ix['selections'][sel]]
    return sim['arrays'][key][iv, ix['beams'][beam], ix['selections'][sel]]


def has_names(sim: Dict, variant: str, beam: str, sel: str) -> bool:
    """Whether the simulation file has this variant, beam and selection."""
    ix = sim['idx']
    return variant in ix['variants'] and beam in ix['beams'] and sel in ix['selections']


##################################################################################
# The simulation's theta: fit_ratio's chi2 with the data's covariances, vectorised over resamples

def whitening(Cy_h: np.ndarray, Ct_h: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """P and lam with P (C_y + theta^2 C_tau) P^T = diag(1 + theta^2 lam) (covariances already Hartlap-scaled)."""
    L = np.linalg.cholesky(Cy_h)
    Li = np.linalg.inv(L)
    M = Li @ Ct_h @ Li.T
    lam, U = np.linalg.eigh(0.5 * (M + M.T))
    return U.T @ Li, lam


def _chi2(theta: np.ndarray, a: np.ndarray, b: np.ndarray, lam: np.ndarray) -> np.ndarray:
    """chi2 at theta (..., m) for whitened a, b (..., p) broadcast to (..., m)."""
    th = theta[..., None]
    return np.sum((a[..., None, :] - th * b[..., None, :]) ** 2 / (1. + th ** 2 * lam), axis=-1)


def _dchi2(theta: np.ndarray, a: np.ndarray, b: np.ndarray, lam: np.ndarray) -> np.ndarray:
    """d chi2 / d theta at theta (n,) for a, b (n, p)."""
    th = theta[:, None]
    r, q = a - th * b, 1. + th ** 2 * lam
    return np.sum((-2. * b * r * q - 2. * th * lam * r ** 2) / q ** 2, axis=-1)


def theta_estimator(y: np.ndarray, tau: np.ndarray, Cy_h: np.ndarray, Ct_h: np.ndarray, n_phi: int = R.N_PHI,
                    chunk: int = 64) -> Dict[str, np.ndarray]:
    """theta = argmin (y - theta tau)^T (C_y + theta^2 C_tau)^-1 (y - theta tau) for one or many profile pairs.

    The estimator of tsz_ksz_ratio.fit_ratio without a cross-covariance: theta = s tan(phi) on a phi grid
    (s = sqrt(y^T C_y^-1 y / tau^T C_y^-1 tau), 1 if undefined), the grid minimum refined by bisection of
    d chi2 / d theta between its grid neighbours. The best fit is at +-inf by fit_ratio's rules, applied on fit_ratio's
    own grid (R.N_PHI points) whatever n_phi is: chi2(+-inf) = tau^T C_tau^-1 tau below the finite minimum, or the
    argmin of fit_ratio's grid within R.N_EDGE steps of either end, that argmin being the lower of the two points of
    fit_ratio's grid that bracket the refined minimum (exact where chi2 is unimodal between them); the sign is that
    of the half of the grid, so at exactly tau = 0 (s = 1, chi2 flat at large |theta|) it is arbitrary, as in
    fit_ratio. So n_phi only sets how finely the minimum is bracketed, not where infinity starts.

    Args:
        y, tau: (..., p) profiles (the leading axes, e.g. bootstrap resamples, are fitted independently).
        Cy_h, Ct_h: (p, p) covariances, already divided by their Hartlap factors.
        n_phi: Points of the phi grid that brackets the minimum (its ends are fit_ratio's).
        chunk: Profiles per grid evaluation (memory: chunk x n_phi x p doubles).

    Returns:
        Dict with theta, chi2_min and at_infinity, each of shape y.shape[:-1].
    """
    y, tau = np.broadcast_arrays(np.asarray(y, float), np.asarray(tau, float))
    shape, p = y.shape[:-1], y.shape[-1]
    P, lam = whitening(np.asarray(Cy_h, float), np.asarray(Ct_h, float))
    a, b = y.reshape(-1, p) @ P.T, tau.reshape(-1, p) @ P.T
    n = len(a)
    snr_y2, ty = np.sum(a ** 2, -1), np.sum(b ** 2, -1)
    chi2_inf = np.sum(b ** 2 / lam, -1)
    with np.errstate(divide='ignore', invalid='ignore'):
        s = np.where((ty > 0) & (snr_y2 > 0), np.sqrt(snr_y2 / ty), 1.)
    s = np.where(np.isfinite(s) & (s > 0), s, 1.)
    eps = 1e-9
    phi = np.linspace(-np.pi / 2 + eps, np.pi / 2 - eps, n_phi)
    tphi = np.tan(phi)
    i0 = np.empty(n, int)
    c0 = np.empty(n)
    for j in range(0, n, chunk):
        sl = slice(j, j + chunk)
        c = _chi2(s[sl, None] * tphi[None, :], a[sl], b[sl], lam)
        i0[sl] = np.argmin(c, axis=1)
        c0[sl] = c[np.arange(len(c)), i0[sl]]
    # bisection of d chi2 / d theta on [theta(i0 - 1), theta(i0 + 1)] (theta increases with phi)
    lo = s * tphi[np.maximum(i0 - 1, 0)]
    hi = s * tphi[np.minimum(i0 + 1, n_phi - 1)]
    glo, ghi = _dchi2(lo, a, b, lam), _dchi2(hi, a, b, lam)
    ok = (glo < 0) & (ghi > 0)
    for _ in range(N_BISECT):
        mid = 0.5 * (lo + hi)
        gm = _dchi2(mid, a, b, lam)
        lo, hi = np.where(ok & (gm < 0), mid, lo), np.where(ok & (gm >= 0), mid, hi)
        if np.all(~ok | (hi - lo <= 2. * np.finfo(float).eps * np.abs(mid))):
            break
    th_ref = 0.5 * (lo + hi)
    c_ref = _chi2(th_ref[:, None], a, b, lam)[:, 0]
    th_grid = s * tphi[i0]
    use_ref = ok & (c_ref <= c0)
    theta = np.where(use_ref, th_ref, th_grid)
    chi2_min = np.where(use_ref, c_ref, c0)
    # the argmin of fit_ratio's grid (R.N_PHI points, the same ends): the lower of its two points around the minimum
    step = (np.pi - 2. * eps) / (R.N_PHI - 1)
    phi_hat = np.clip(np.arctan(theta / s), -np.pi / 2 + eps, np.pi / 2 - eps)
    jf = np.clip(np.floor((phi_hat + np.pi / 2 - eps) / step).astype(int), 0, R.N_PHI - 2)
    pf = -np.pi / 2 + eps + step * np.stack([jf, jf + 1], axis=1)
    pf[:, 1] = np.where(jf + 1 == R.N_PHI - 1, np.pi / 2 - eps, pf[:, 1])
    cf = _chi2(s[:, None] * np.tan(pf), a, b, lam)
    i_fine = np.where(cf[:, 1] < cf[:, 0], jf + 1, jf)
    at_inf = (chi2_inf < chi2_min) | (i_fine < R.N_EDGE) | (i_fine >= R.N_PHI - R.N_EDGE)
    theta = np.where(at_inf, np.where(i_fine >= R.N_PHI // 2, np.inf, -np.inf), theta)
    chi2_min = np.where(at_inf, np.minimum(chi2_inf, chi2_min), chi2_min)
    return {'theta': theta.reshape(shape), 'chi2_min': chi2_min.reshape(shape), 'at_infinity': at_inf.reshape(shape),
            'i_fine': i_fine.reshape(shape)}


MAX_NONFINITE_FRAC = 0.02   # default of sims.max_nonfinite_frac: more non-finite resamples than this flags the row


def percentile_with_inf(values: np.ndarray, q: float) -> float:
    """numpy's linear percentile over values that may hold +-inf, ordered beyond every finite value on their side.

    Equal to np.percentile(values, q) when all values are finite. Between a finite neighbour and an infinite one the
    interpolation gives the infinite one (an open interval), unless it falls exactly on the finite point.
    """
    x = np.sort(np.asarray(values, float).ravel())
    if len(x) == 0:
        return np.nan
    h = (len(x) - 1) * q / 100.
    k = int(np.floor(h))
    f = h - k
    if k >= len(x) - 1 or f == 0.:
        return float(x[min(k, len(x) - 1)])
    lo, hi = x[k], x[k + 1]
    if np.isfinite(lo) and np.isfinite(hi):
        return float(lo + f * (hi - lo))
    if lo == hi:                # both +inf or both -inf
        return float(lo)
    if np.isinf(lo) and np.isinf(hi):   # between -inf and +inf: undefined
        return np.nan
    return float(lo if np.isinf(lo) else hi)


def boot_summary(values: np.ndarray, max_nonfinite_frac: float = MAX_NONFINITE_FRAC) -> Dict:
    """Bootstrap summary: p16 and p84 over ALL resamples (+-inf beyond every finite value: a percentile can be
    infinite, an open interval), the standard deviation (ddof = 1) over the finite ones only, the counts of +-inf and
    NaN resamples (NaN, e.g. inf / inf in a ratio, are left out of the percentiles) and a flag.

    Returns:
        Dict with n_boot, n_nonfinite (inf and NaN), frac_nonfinite, p16, p84, std_finite and boot_flag ('' or
        why: an infinite percentile, a non-finite fraction above max_nonfinite_frac).
    """
    v = np.asarray(values, float).ravel()
    nan = np.isnan(v)
    fin = v[np.isfinite(v)]
    n_nf = int(len(v) - len(fin))
    out = {'n_boot': int(len(v)), 'n_nonfinite': n_nf, 'frac_nonfinite': n_nf / len(v) if len(v) else np.nan}
    vv = v[~nan]
    out['p16'] = percentile_with_inf(vv, 16.) if len(vv) >= 2 else np.nan
    out['p84'] = percentile_with_inf(vv, 84.) if len(vv) >= 2 else np.nan
    out['std_finite'] = float(np.std(fin, ddof=1)) if len(fin) >= 2 else np.nan
    flags = []
    if np.isinf(out['p16']) or np.isinf(out['p84']):
        flags.append('bootstrap interval open (infinite percentile)')
    if len(v) and out['frac_nonfinite'] > max_nonfinite_frac:
        flags.append(f"non-finite resamples {out['frac_nonfinite']:.3g} > {max_nonfinite_frac:g}")
    if nan.any():
        flags.append(f"{int(nan.sum())} NaN resamples left out of the percentiles")
    out['boot_flag'] = '; '.join(flags)
    return out


##################################################################################
# Comparison statistics

def amplitude_fit(d: np.ndarray, m: np.ndarray, C: np.ndarray) -> Dict:
    """Generalised least squares of d = A m with covariance C (already Hartlap-scaled).

    Returns:
        Dict with A, A_err, chi2_min, dof (n - 1), pte, chi2_A1 (chi2 of d - m), pte_A1 (dof n).
    """
    d, m = np.asarray(d, float), np.asarray(m, float)
    W = np.linalg.inv(C)
    mm = float(m @ W @ m)
    if not mm > 0:
        return {'A': np.nan, 'A_err': np.nan, 'chi2_min': np.nan, 'dof': len(d) - 1, 'pte': np.nan,
                'chi2_A1': np.nan, 'pte_A1': np.nan}
    A = float(m @ W @ d) / mm
    r, r1 = d - A * m, d - m
    c, c1 = float(r @ W @ r), float(r1 @ W @ r1)
    n = len(d)
    return {'A': A, 'A_err': 1. / np.sqrt(mm), 'chi2_min': c, 'dof': n - 1,
            'pte': float(stats.chi2.sf(c, n - 1)) if n > 1 else np.nan, 'chi2_A1': c1,
            'pte_A1': float(stats.chi2.sf(c1, n))}


def amplitude_boot(d: np.ndarray, M: np.ndarray, C: np.ndarray) -> np.ndarray:
    """The amplitude of amplitude_fit for each simulation resample: A_k = m_k^T W d / m_k^T W m_k (W = C^-1, the
    data weights); NaN where m_k^T W m_k <= 0."""
    W = np.linalg.inv(np.asarray(C, float))
    M = np.asarray(M, float)
    num, den = M @ W @ np.asarray(d, float), np.einsum('ki,ij,kj->k', M, W, M)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(den > 0, num / den, np.nan)


def std_finite(x: np.ndarray) -> float:
    """Standard deviation (ddof = 1) over the finite values; NaN with fewer than two."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(np.std(x, ddof=1)) if len(x) >= 2 else np.nan


def ratio_errors(theta_d: float, lo_d: float, hi_d: float, status_d: str, theta_s: float, p16_s: float,
                 p84_s: float) -> Dict:
    """data/simulation r = theta_d / theta_s and its error pieces.

    Data piece: the data interval [lo_d, hi_d] divided by theta_s (exact). Simulation piece: theta_d divided by the
    bootstrap interval [p16_s, p84_s] (exact, valid when it is finite, contains theta_s and excludes zero). Combined,
    per side, in quadrature (the two errors independent, first order); only for a 'closed' data interval and a valid
    simulation interval, else ratio_flag says why and the combined error is NaN (a negative half-width never enters).
    nsigma_from_1 takes r at face value: it assumes the data's tau normalisation (r_V v_los) equals the simulations'
    true one.
    """
    out = {'data_over_sim': np.nan, 'err_data_lo': np.nan, 'err_data_hi': np.nan, 'err_sim_lo': np.nan,
           'err_sim_hi': np.nan, 'err_lo': np.nan, 'err_hi': np.nan, 'nsigma_from_1': np.nan, 'ratio_flag': ''}
    flags = []
    if not (np.isfinite(theta_d) and np.isfinite(theta_s)) or theta_s == 0:
        out['ratio_flag'] = 'theta not finite or zero'
        return out
    r = theta_d / theta_s
    out['data_over_sim'] = r
    with np.errstate(divide='ignore', invalid='ignore'):
        dl, dh = sorted((lo_d / theta_s, hi_d / theta_s))
    out['err_data_lo'], out['err_data_hi'] = r - dl, dh - r
    if status_d != 'closed':
        flags.append(f'data interval {status_d}')
    if not (np.isfinite(p16_s) and np.isfinite(p84_s)):
        flags.append('simulation bootstrap interval open or undefined')
    elif not p16_s <= theta_s <= p84_s:
        flags.append('simulation theta outside its bootstrap interval')
    elif not p16_s * p84_s > 0:
        flags.append('simulation bootstrap interval includes zero')
    else:
        sl, sh = sorted((theta_d / p84_s, theta_d / p16_s))
        out['err_sim_lo'], out['err_sim_hi'] = r - sl, sh - r
    pieces = [out[k] for k in ('err_data_lo', 'err_data_hi', 'err_sim_lo', 'err_sim_hi')]
    if not flags and not all(np.isfinite(x) and x >= 0 for x in pieces):
        flags.append('negative or non-finite error piece')
    if not flags:
        out['err_lo'] = float(np.hypot(out['err_data_lo'], out['err_sim_lo']))
        out['err_hi'] = float(np.hypot(out['err_data_hi'], out['err_sim_hi']))
        e = out['err_lo'] if r >= 1 else out['err_hi']
        out['nsigma_from_1'] = (r - 1.) / e if e > 0 else np.nan
    out['ratio_flag'] = '; '.join(flags)
    return out


def range_bins(radii: np.ndarray, rg: Dict) -> np.ndarray:
    """Indices of the bins in a radial range (the rule of tsz_ksz_ratio.run)."""
    return np.where((radii >= rg['r_min'] - 1e-6) & (radii <= rg['r_max'] + 1e-6))[0]


##################################################################################
# Data side

def data_config(cfg: Dict) -> Tuple[Dict, str]:
    """The data config (a deep copy, ksz.zero_v restricted to the primary) and the primary convention.

    Raises:
        ValueError: If data.zero_v is not one of the data config's conventions.
    """
    path = cfg['data']['config']
    if not os.path.isabs(path):
        path = os.path.join(HERE, path)
    with open(path) as f:
        dcfg = yaml.safe_load(f)
    dcfg = copy.deepcopy(dcfg)
    dcfg['_config_path'] = os.path.realpath(path)
    zv = cfg['data']['zero_v']
    listed = dcfg['ksz'].get('zero_v', ['catalogue_mean'])
    if zv not in listed:
        raise ValueError(f"data.zero_v {zv!r} is not among the data config's conventions {listed}")
    dcfg['ksz']['zero_v'] = [zv]
    return dcfg, zv


def data_outputs(dcfg: Dict) -> Tuple[str, str]:
    """The data script's CSV and JSON of this data config."""
    o = dcfg['output']
    return (os.path.join(o['out_dir'], f"ksz_ratio_{o['tag']}.csv"),
            os.path.join(o['out_dir'], f"ksz_ratio_{o['tag']}.json"))


def selected_ranges(cfg: Dict, dcfg: Dict) -> List[Dict]:
    """The data config's ranges named in cfg['ranges'], in that order."""
    by = {g['name']: g for g in dcfg['ranges']}
    miss = [n for n in cfg['ranges'] if n not in by]
    if miss:
        raise ValueError(f"ranges {miss} are not in the data config ({list(by)})")
    return [by[n] for n in cfg['ranges']]


def load_data(dcfg: Dict, samples: Sequence[str], selections: Sequence[Optional[str]],
              notes: List[str], csv_rows: Sequence[Dict[str, str]] = ()) -> Tuple[Dict, Dict]:
    """The data vectors and covariances per (sample, selection label, map), through tsz_ksz_ratio's loaders.

    An input that is missing is skipped with a note, unless the data CSV has rows for it (sample, selection, zero_v,
    map): then the data script did fit it and the run stops.

    Returns:
        (data, subset_mean_checks): data[(sample, sel, map)] holds y, Cy, n_y, tau, Ct, n_tau, radii, the zero_v
        label of the data CSV, the cross-covariance (or None) and the input records.

    Raises:
        ValueError: If an input is missing for which the data CSV has rows.
    """
    in_csv = {(r['sample'], r['selection'], r['zero_v'], r['map']) for r in csv_rows}

    def missing(what: str, sample: str, sel: Optional[str], zlab: str, maps: Sequence[str]) -> None:
        had = [m for m in maps if (sample, R.sel_label(sel), zlab, m) in in_csv]
        if had:
            raise ValueError(f"data {sample}/{R.sel_label(sel)}/{zlab}: {what} input missing, but the data CSV has "
                             f"rows for it (maps {had}): the inputs have changed since the data script ran")
        notes.append(f"data {sample}/{R.sel_label(sel)}/{zlab}/{' '.join(maps)}: {what} input missing, skipped")

    conv = dcfg['conversion']
    out, cache, checks = {}, {}, {}
    for sample in samples:
        spec = dcfg['samples'][sample]
        factor = R.tau_per_uK(spec['r_V'], conv['T_CMB_K'], conv['v_los_km_s'], conv['c_km_s'])
        for sel in selections:
            pairs = R.ksz_inputs(dcfg, sample, spec, sel, cache, checks)
            if len(pairs) != 1:
                raise RuntimeError(f"{sample}/{R.sel_label(sel)}: expected one kSZ convention, got {len(pairs)}")
            zlab, ksz = pairs[0]
            if ksz is None:
                missing('kSZ', sample, sel, zlab, dcfg['tsz']['maps'])
                continue
            tau, Ct = R.ksz_to_tau(ksz['profile'], ksz['cov'], factor)
            for m in dcfg['tsz']['maps']:
                tsz = R.load_tsz(dcfg, sample, spec, sel, m)
                if tsz is None:
                    missing('tSZ', sample, sel, zlab, [m])
                    continue
                if not np.allclose(tsz['radii'], ksz['radii'], rtol=1e-6, atol=0):
                    raise ValueError(f"{sample}/{R.sel_label(sel)}: tSZ radii {tsz['radii']} != kSZ {ksz['radii']}")
                cross, cpath = R.load_cross(dcfg, sample, sel, m, factor)
                out[(sample, R.sel_label(sel), m)] = {
                    'cat': spec['cat'], 'zero_v': zlab, 'y': tsz['profile'], 'Cy': tsz['cov'], 'n_y': tsz['n'],
                    'tau': tau, 'Ct': Ct, 'n_tau': ksz['n'], 'radii': tsz['radii'], 'cross': cross,
                    'records': {'tsz': tsz['file'], 'tsz_cov': tsz['kind'], 'tsz_selection_check': tsz['selection_check'],
                                'ksz': ksz['file'], 'ksz_cov': ksz['cov_file'], 'ksz_cov_source': ksz['cov_source'],
                                'ksz_n_boot': ksz['n'], 'tau_per_uK': factor, 'cross_cov': cpath or None}}
    return out, checks


def read_csv_rows(path: str) -> List[Dict[str, str]]:
    """Rows of a CSV written by tsz_ksz_ratio.csv_text ('# ' comment lines on top)."""
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith('#')]
    return list(csv.DictReader(lines))


def csv_string(v) -> str:
    """A value formatted exactly as tsz_ksz_ratio.csv_text writes it (unquoted)."""
    s = R.csv_text([{'v': v}], '').splitlines()[1]
    return s[1:-1] if s.startswith('"') and s.endswith('"') else s


def record_mismatches(rec: Dict, ref: Optional[Dict]) -> List[str]:
    """Differences between this run's input records and the data JSON's for one key (files with a size only)."""
    if ref is None:
        return ['no record in the data JSON']
    out = []
    for k in ('tsz', 'ksz', 'ksz_cov'):
        a, b = rec.get(k) or {}, ref.get(k) or {}
        if 'size' not in a:
            continue
        if a.get('path') != b.get('path') or a.get('size') != b.get('size') or \
                abs(float(a.get('mtime', 0)) - float(b.get('mtime', -1))) > 1e-3:
            out.append(f"{k}: now {a.get('path')} ({a.get('size')} B, mtime {a.get('mtime')}), data JSON "
                       f"{b.get('path')} ({b.get('size')} B, mtime {b.get('mtime')})")
    return out


def fit_data(data: Dict, ranges: List[Dict], deltas: Sequence[float], csv_rows: List[Dict[str, str]],
             data_json: Dict) -> Tuple[Dict, List[Dict]]:
    """Fit every data key and range with tsz_ksz_ratio.fit_ratio and check it against the data CSV.

    The recomputed values, formatted as the CSV writes them ('.6g'), must equal the CSV's strings for theta, the
    Delta chi2 intervals and their status, chi2_min, pte, n_y, n_tau and n_bins.

    Raises:
        ValueError: On a missing CSV row or any difference (the message lists whether the inputs still match the data
            JSON's records).
    """
    by = {(r['sample'], r['selection'], r['zero_v'], r['map'], r['range']): r for r in csv_rows}
    fits, rows = {}, []
    for (sample, sel, m), d in data.items():
        for rg in ranges:
            ib = range_bins(d['radii'], rg)
            c = None if d['cross'] is None else d['cross'][np.ix_(ib, ib)]
            r = R.fit_ratio(d['y'][ib], d['Cy'][np.ix_(ib, ib)], d['tau'][ib], d['Ct'][np.ix_(ib, ib)],
                            n_y=d['n_y'], n_tau=d['n_tau'], cov_yt=c, deltas=deltas)
            r['n_bins'] = len(ib)
            fits[(sample, sel, m, rg['name'])] = r
            key = (sample, sel, d['zero_v'], m, rg['name'])
            jkey = '/'.join(key[:4])
            mism = record_mismatches(d['records'], data_json.get('inputs', {}).get(jkey))
            row = by.get(key)
            if row is None:
                raise ValueError(f"data CSV has no row {key}; inputs vs data JSON: {mism or 'match'}")
            ours = {'theta': r['theta'], 'chi2_min': r['chi2_min'], 'pte': r['pte'], 'n_y': d['n_y'],
                    'n_tau': d['n_tau'], 'n_bins': len(ib)}
            for dl in deltas:
                k = f"{dl:g}"
                ours.update({f'theta_lo_d{k}': r[f'lo_{k}'], f'theta_hi_d{k}': r[f'hi_{k}'],
                             f'interval_d{k}': r[f'status_{k}']})
            diff = {f: (csv_string(v), row.get(f)) for f, v in ours.items() if csv_string(v) != row.get(f)}
            if diff:
                raise ValueError(f"data fit {key} differs from the data CSV: {diff}; inputs vs data JSON: "
                                 f"{mism or 'match (same files, sizes and mtimes)'}")
            rows.append({'sample': sample, 'selection': sel, 'zero_v': d['zero_v'], 'map': m, 'range': rg['name'],
                         'n_bins': len(ib), 'theta_recomputed': r['theta'], 'theta_csv': row['theta'],
                         'theta_lo_d1': r['lo_1'], 'theta_hi_d1': r['hi_1'], 'interval_d1': r['status_1'],
                         'fields_compared': ' '.join(ours), 'agree': True,
                         'inputs_match_data_json': not mism, 'input_mismatches': '; '.join(mism)})
    return fits, rows


##################################################################################
# Plan (dry run) and inputs

def sim_paths(cfg: Dict, root: str, target: str, label: str) -> str:
    s = cfg['sims']
    return R.fmt(s['file'], sims_root=R.fmt(s['root'], tsz_root=root), target=target, sim_label=label)


def plan(cfg: Dict, dcfg: Dict, samples: Sequence[str], selections: Sequence[Optional[str]]) -> Dict:
    """What a run would read, from the config templates alone (no per-object reads, nothing opened)."""
    root = dcfg['tsz']['root']
    k = dcfg['ksz']
    dcsv, djson = data_outputs(dcfg)
    p = {'data_config': dcfg['_config_path'], 'data_csv': dcsv, 'data_json': djson, 'data': [], 'sims': [],
         'unlisted_sims': []}
    for sample in samples:
        spec = dcfg['samples'][sample]
        for sel in selections:
            kw = dict(ksz_root=k['root'], sample=sample, cat=spec['cat'], sub=spec.get('sub', ''), sel=sel)
            ent = {'sample': sample, 'selection': R.sel_label(sel),
                   'tsz': R.fmt(dcfg['tsz']['full'] if sel is None else dcfg['tsz']['selection'], tsz_root=root,
                                sample=sample, cat=spec['cat'], sel=sel),
                   'ksz': R.fmt(k['full'], **dict(kw, sel=None)) if sel is None else None}
            if sel is not None:
                ent['ksz_masscut'] = R.fmt(k['masscut'], **kw, mbin=sel.replace('mstar-bin', 'mbin'))
                ent['ksz_selection_run'] = R.fmt(k['selection'], **kw)
                ent['selection_file'] = R.fmt(k['selection_file'], tsz_root=root, cat=spec['cat'], sel=sel)
                ent['per_object'] = R.fmt(k['full'], **dict(kw, sel=None)) + ' (DSigma_lensing_filt{map,mask}.txt) + ' \
                    + spec['catalogue']
            p['data'].append(ent)
    targets = []
    for sample in samples:
        t = cfg['sims']['sample_target'][sample]
        if t not in targets:
            targets.append(t)
    for t in targets:
        labels = cfg['sims']['labels'].get(t) or []
        for lab in labels:
            path = sim_paths(cfg, root, t, lab)
            p['sims'].append({'target': t, 'sim': lab, 'path': path, 'exists': os.path.exists(path)})
        d = os.path.dirname(sim_paths(cfg, root, t, 'X'))
        listed = {os.path.realpath(sim_paths(cfg, root, t, lab)) for lab in labels}
        for f in sorted(glob.glob(os.path.join(d, '*.npz'))):
            if os.path.realpath(f) not in listed:
                p['unlisted_sims'].append({'target': t, 'path': f})
    return p


def print_plan(p: Dict, outputs: Dict) -> None:
    print(f"[ksz_ratio_sims] dry run; data config {p['data_config']}")
    for k in ('data_csv', 'data_json'):
        print(f"  {k}: {p[k]} [{'exists' if os.path.exists(p[k]) else 'MISSING'}]")
    for e in p['data']:
        print(f"  data {e['sample']}/{e['selection']}:")
        for k in ('tsz', 'ksz', 'ksz_masscut', 'ksz_selection_run', 'selection_file'):
            if e.get(k):
                print(f"    {k}: {e[k]} [{'exists' if os.path.exists(e[k]) else 'missing'}]")
        if e.get('per_object'):
            print(f"    per-object kSZ reads (subset_mean): {e['per_object']}")
    for e in p['sims']:
        print(f"  sim {e['target']}/{e['sim']}: {e['path']} [{'exists' if e['exists'] else 'missing: would be skipped'}]")
    for e in p['unlisted_sims']:
        print(f"  NOTE: {e['path']} is present for target {e['target']} but not listed in the config")
    print(f"  would write under {outputs['out_dir']} (tag {outputs['tag']}); figure copies to {outputs['copy_dir']}")


def figure_copy_dir(out: Dict, when: Optional[datetime.date] = None) -> Optional[str]:
    """output.figure_copy_dir; 'auto' gives {figure_copy_root}/YYYY-MM/MM-DD of the run date."""
    d = out.get('figure_copy_dir')
    if d != 'auto':
        return d
    when = when or datetime.date.today()
    return os.path.join(out['figure_copy_root'], when.strftime('%Y-%m'), when.strftime('%m-%d'))


##################################################################################
# Run

def run(cfg: Dict, dry_run: bool = False, data_check: bool = False, samples: Optional[Sequence[str]] = None,
        selections: Optional[Sequence[str]] = None) -> Dict:
    """Data fits and their check, simulation thetas, comparison, beam and mass tables, outputs and figures.

    Args:
        cfg: The sims config (with '_config_path').
        dry_run: Only list what would be read and written.
        data_check: Only recompute the data fits and check them against the data CSV (nothing written).
        samples, selections: Restrict the data side (selection labels: 'full', 'mstar-bin0of3', ...).

    Returns:
        Dict of the table rows, notes and written files (the plan for a dry run).
    """
    dcfg, zv = data_config(cfg)
    out = cfg['output']
    root_out = out['out_dir']
    copy_dir = figure_copy_dir(out)
    samples = list(samples) if samples else list(dcfg['samples'])
    sel_all = [R.sel_label(s) for s in dcfg['selections']]
    sels_lbl = list(selections) if selections else sel_all
    bad = [s for s in sels_lbl if s not in sel_all] + [s for s in samples if s not in dcfg['samples']]
    if bad:
        raise ValueError(f"unknown samples or selections {bad}")
    selections_d = [None if s == 'full' else s for s in sels_lbl]
    ranges = selected_ranges(cfg, dcfg)
    deltas = [float(d) for d in dcfg.get('deltas', [1., 4.])]
    maps = list(dcfg['tsz']['maps'])
    me = dcfg['conversion']['m_e_c2_keV']
    p = plan(cfg, dcfg, samples, selections_d)
    if dry_run:
        print_plan(p, {'out_dir': root_out, 'tag': out['tag'], 'copy_dir': copy_dir})
        return {'plan': p}
    notes: List[str] = []
    dcsv, djson = data_outputs(dcfg)
    with open(djson) as fh:
        data_json = json.load(fh)
    csv_rows = read_csv_rows(dcsv)
    data, sm_checks = load_data(dcfg, samples, selections_d, notes, csv_rows)
    dfits, check_rows = fit_data(data, ranges, deltas, csv_rows, data_json)
    n_mism = sum(not r['inputs_match_data_json'] for r in check_rows)
    print(f"[ksz_ratio_sims] data check: {len(check_rows)} fits equal the data CSV ({dcsv}); "
          f"{n_mism} with inputs that differ from the data JSON records")
    if data_check:
        for r in check_rows:
            print(f"  {r['sample']}/{r['selection']}/{r['map']}/{r['range']}: theta {r['theta_recomputed']:.6g} "
                  f"(CSV {r['theta_csv']}) [{r['theta_lo_d1']:.6g}, {r['theta_hi_d1']:.6g}] {r['interval_d1']}")
        for line in notes:
            print(f"[ksz_ratio_sims] {line}")
        return {'data_check': check_rows, 'notes': notes}
    if dcfg.get('cross_cov'):
        notes.append('the data config lists cross-covariances: used for the data fits, not for the simulation '
                     'weights (the formula of the simulation theta has none)')
    sc = cfg['sims']
    data_beam, (beam_a, beam_b) = sc['data_beam'], sc['beam_pair']
    variants, beams = list(sc['variants']), list(dict.fromkeys([data_beam, beam_a, beam_b]))
    boot_n_phi = int(sc.get('boot_n_phi', R.N_PHI))
    max_nf = float(sc.get('max_nonfinite_frac', MAX_NONFINITE_FRAC))
    shared = {t: [x for x in dcfg['samples'] if sc['sample_target'].get(x) == t]
              for t in set(sc['sample_target'].values())}
    # simulations, per target
    sims: Dict[Tuple[str, str], Dict] = {}
    for e in p['sims']:
        if not e['exists']:
            notes.append(f"simulation {e['target']}/{e['sim']}: {e['path']} missing, skipped")
            continue
        radii = next((d['radii'] for (s, _, _), d in data.items() if sc['sample_target'][s] == e['target']), None)
        if radii is None:
            notes.append(f"simulation {e['target']}/{e['sim']}: no data sample loaded for this target, skipped")
            continue
        sims[(e['target'], e['sim'])] = load_sim(e['path'], radii)
    for e in p['unlisted_sims']:
        notes.append(f"{e['path']} is present for target {e['target']} but not listed in the config: not used")
    # simulation thetas
    sim_rows, theta_res = [], {}
    for (sample, sel, m), d in data.items():
        tgt = sc['sample_target'][sample]
        for (t, lab), sim in sims.items():
            if t != tgt:
                continue
            if not np.allclose(sim['radii'], d['radii'], rtol=1e-6, atol=0):
                raise ValueError(f"{sim['path']}: R_arcmin {sim['radii']} differs from {sample}'s radii {d['radii']}")
            for v in variants:
                for bm in beams:
                    if not has_names(sim, v, bm, sel):
                        notes.append(f"simulation {t}/{lab}: no {v}/{bm}/{sel}, skipped")
                        continue
                    ys, ts = sim_get(sim, 'y', v, bm, sel), sim_get(sim, 'tau', v, bm, sel)
                    yb, tb = sim_get(sim, 'y_boot', v, bm, sel), sim_get(sim, 'tau_boot', v, bm, sel)
                    for rg in ranges:
                        ib = range_bins(d['radii'], rg)
                        hy, ht = R.hartlap(d['n_y'], len(ib)), R.hartlap(d['n_tau'], len(ib))
                        Cy_h, Ct_h = d['Cy'][np.ix_(ib, ib)] / hy, d['Ct'][np.ix_(ib, ib)] / ht
                        c = theta_estimator(ys[ib], ts[ib], Cy_h, Ct_h)
                        cb = theta_estimator(yb[:, ib], tb[:, ib], Cy_h, Ct_h, n_phi=boot_n_phi)
                        bs = boot_summary(cb['theta'], max_nf)
                        th = float(c['theta'])
                        with np.errstate(divide='ignore', invalid='ignore'):
                            pb = ys[ib] / ts[ib]
                            ros = float(np.sum(ys[ib]) / np.sum(ts[ib]))
                        key = (sample, sel, m, t, lab, v, bm, rg['name'])
                        theta_res[key] = {'theta': th, 'boot': cb['theta'], 'summary': bs, 'ratio_of_sums': ros,
                                          'y': ys[ib], 'tau': ts[ib], 'Cy_h': Cy_h, 'Ct_h': Ct_h}
                        if bm == data_beam:   # the amplitudes of the data on each simulation resample
                            theta_res[key]['A_y_boot'] = amplitude_boot(d['y'][ib], yb[:, ib], Cy_h)
                            theta_res[key]['A_tau_boot'] = amplitude_boot(d['tau'][ib], tb[:, ib], Ct_h)
                        sim_rows.append({
                            'sample': sample, 'selection': sel, 'map': m, 'range': rg['name'], 'n_bins': len(ib),
                            'target': t, 'sim': lab, 'variant': v, 'beam': bm, 'theta_sim': th,
                            'theta_sim_p16': bs['p16'], 'theta_sim_p84': bs['p84'],
                            'theta_sim_std_finite': bs['std_finite'], 'n_boot': bs['n_boot'],
                            'n_boot_nonfinite': bs['n_nonfinite'], 'frac_boot_nonfinite': bs['frac_nonfinite'],
                            'boot_flag': bs['boot_flag'],
                            'kT_sim_keV': th * me, 'kT_sim_p16_keV': bs['p16'] * me, 'kT_sim_p84_keV': bs['p84'] * me,
                            'best_fit_at_infinity': bool(c['at_infinity']),
                            'chi2_min_datacov': float(c['chi2_min']), 'ratio_of_sums': ros,
                            'theta_over_ratio_of_sums': th / ros if ros else np.nan,
                            'ratio_per_bin': ' '.join(f"{x:.6g}" for x in pb),
                            'ratio_per_bin_min': float(np.min(pb)), 'ratio_per_bin_max': float(np.max(pb)),
                            'hartlap_y': hy, 'hartlap_tau': ht, 'sim_file': sim['path']})
    # comparison at the data beam
    cmp_rows = []
    for (sample, sel, m, t, lab, v, bm, rgn), res in theta_res.items():
        if bm != data_beam:
            continue
        d, f = data[(sample, sel, m)], dfits[(sample, sel, m, rgn)]
        sim = sims[(t, lab)]
        ib = range_bins(d['radii'], next(g for g in ranges if g['name'] == rgn))
        bs = res['summary']
        re = ratio_errors(f['theta'], f['lo_1'], f['hi_1'], f['status_1'], res['theta'], bs['p16'], bs['p84'])
        ay = amplitude_fit(d['y'][ib], res['y'], res['Cy_h'])
        at = amplitude_fit(d['tau'][ib], res['tau'], res['Ct_h'])
        q = ay['A'] / at['A'] if at['A'] else np.nan
        row = {'sample': sample, 'cat': d['cat'], 'selection': sel, 'zero_v': d['zero_v'], 'map': m, 'range': rgn,
               'R0_bins': ' '.join(f"{x:g}" for x in d['radii'][ib]), 'n_bins': len(ib), 'target': t, 'sim': lab,
               'variant': v, 'beam': bm, 'sim_target_shared_by': ' '.join(shared[t]) if len(shared[t]) > 1 else '',
               'n_halo': int(sim_get(sim, 'n_halo', v, sel=sel)),
               'theta_data': f['theta'], 'theta_data_lo_d1': f['lo_1'], 'theta_data_hi_d1': f['hi_1'],
               'interval_d1': f['status_1'], 'data_interval_flag': '' if f['status_1'] == 'closed' else
               f"not closed ({f['status_1']}): not drawn to scale",
               'data_pte': f['pte'], 'kT_data_keV': f['theta'] * me, 'kT_data_lo_d1_keV': f['lo_1'] * me,
               'kT_data_hi_d1_keV': f['hi_1'] * me, 'theta_sim': res['theta'], 'theta_sim_p16': bs['p16'],
               'theta_sim_p84': bs['p84'], 'theta_sim_std_finite': bs['std_finite'], 'n_boot': bs['n_boot'],
               'n_boot_nonfinite': bs['n_nonfinite'], 'frac_boot_nonfinite': bs['frac_nonfinite'],
               'boot_flag': bs['boot_flag'], 'kT_sim_keV': res['theta'] * me,
               'kT_sim_p16_keV': bs['p16'] * me, 'kT_sim_p84_keV': bs['p84'] * me,
               'ratio_of_sums_sim': res['ratio_of_sums']}
        row.update(re)
        for nm, a in (('y', ay), ('tau', at)):
            e_sim = std_finite(res[f'A_{nm}_boot'])
            row.update({f'A_{nm}': a['A'], f'A_{nm}_err_data': a['A_err'], f'A_{nm}_err_sim': e_sim,
                        f'A_{nm}_err': float(np.hypot(a['A_err'], e_sim)), f'chi2_{nm}': a['chi2_min'],
                        f'dof_{nm}': a['dof'], f'pte_{nm}': a['pte'], f'chi2_{nm}_A1': a['chi2_A1'],
                        f'pte_{nm}_A1': a['pte_A1']})
        with np.errstate(divide='ignore', invalid='ignore'):
            q_data = abs(q) * np.hypot(ay['A_err'] / ay['A'], at['A_err'] / at['A']) if ay['A'] and at['A'] \
                else np.nan
            q_sim = std_finite(res['A_y_boot'] / res['A_tau_boot'])
        row.update({'A_y_over_A_tau': q, 'A_y_over_A_tau_err_data': q_data, 'A_y_over_A_tau_err_sim': q_sim,
                    'A_y_over_A_tau_err': float(np.hypot(q_data, q_sim)), 'sim_file': sim['path']})
        cmp_rows.append(row)
    beam_rows, spread_rows = beam_tables(theta_res, data, ranges, beam_a, beam_b, sims)
    mass_rows = mass_table(theta_res, sims, data, cfg, me, data_beam, maps, variants)
    prof_rows = sim_profile_rows(sims, variants, beams)
    # outputs
    notes[:] = list(dict.fromkeys(notes))   # one line per distinct note
    tag = out['tag']
    stem = os.path.join(root_out, f"ksz_ratio_sims_{tag}")
    head = header(cfg, dcfg, zv, data_beam, boot_n_phi, max_nf, shared)
    written = []
    for name, rows, note in (
            ('comparison', cmp_rows, head + COMPARISON_NOTE),
            ('sim_theta', sim_rows, head + SIM_THETA_NOTE),
            ('beam', beam_rows, head + BEAM_NOTE.format(a=beam_a, b=beam_b)),
            ('beam_spread', spread_rows, head + SPREAD_NOTE.format(a=beam_a, b=beam_b)),
            ('mass', mass_rows, head + MASS_NOTE.format(beam=data_beam, rng=cfg['figures']['range'])),
            ('sim_profiles', prof_rows, head + 'Simulation profiles as read (bin averages), their bootstrap standard '
                                                'deviations (ddof = 1) and y/tau per bin.'),
            ('data_check', check_rows, head + 'Every data fit recomputed with tsz_ksz_ratio.fit_ratio equals the data '
                                              'CSV as written (.6g strings) in fields_compared; inputs_match_data_json:'
                                              ' the same files, sizes and mtimes as the data JSON records.')):
        path = f"{stem}_{name}.csv"
        R.write_text(path, root_out, R.csv_text(rows, note + ('\nSkipped: ' + '; '.join(notes) if notes else '')))
        written.append(path)
    side = {'config_path': cfg['_config_path'], 'config': {k: v for k, v in cfg.items() if k != '_config_path'},
            'data_config_path': dcfg['_config_path'], 'zero_v': zv,
            'data_csv': R.file_record(dcsv), 'data_json': R.file_record(djson),
            'data_inputs': {'/'.join(k): v['records'] for k, v in data.items()}, 'subset_mean_checks': sm_checks,
            'sims': {f"{t}/{lab}": {'record': s['record'], 'sidecar_record': s['sidecar_record'],
                                    'sidecar': s['sidecar'], 'names': s['names'], 'n_boot': s['n_boot'],
                                    'resample_keys_in_sidecar': resample_keys(s['sidecar'])}
                     for (t, lab), s in sims.items()},
            'conventions': head, 'notes': notes, 'git_commit': R._git_commit(),
            'timestamp': datetime.datetime.now(datetime.timezone.utc).isoformat()}
    R.write_text(f"{stem}.json", root_out, json.dumps(side, indent=1, default=str))
    written.append(f"{stem}.json")
    written += figures(cfg, dcfg, dfits, data, theta_res, sims, ranges, maps, variants, data_beam, me, copy_dir)
    for line in notes:
        print(f"[ksz_ratio_sims] {line}")
    print(f"[ksz_ratio_sims] {len(cmp_rows)} comparison rows; wrote {len(written)} files under {root_out}"
          + (f" (figure copies in {copy_dir})" if copy_dir else ''))
    return {'comparison': cmp_rows, 'sim_theta': sim_rows, 'beam': beam_rows, 'beam_spread': spread_rows,
            'mass': mass_rows, 'sim_profiles': prof_rows, 'data_check': check_rows, 'notes': notes,
            'written': written}


def resample_keys(side: Optional[Dict]) -> Dict:
    """Sidecar entries whose key mentions a seed, resample or bootstrap (whether resamples are shared across beams)."""
    out = {}

    def walk(d, pre=''):
        if isinstance(d, dict):
            for k, v in d.items():
                if any(w in str(k).lower() for w in ('seed', 'resampl', 'boot')):
                    out[pre + str(k)] = v
                walk(v, pre + str(k) + '.')
    walk(side or {})
    return out


def beam_tables(theta_res: Dict, data: Dict, ranges: List[Dict], beam_a: str, beam_b: str,
                sims: Dict) -> Tuple[List[Dict], List[Dict]]:
    """Per simulation: theta(beam_a)/theta(beam_b) and the y and tau amplitudes; the spread across simulations."""
    rows, groups = [], {}
    for (sample, sel, m, t, lab, v, bm, rgn), ra in theta_res.items():
        if bm != beam_a:
            continue
        rb = theta_res.get((sample, sel, m, t, lab, v, beam_b, rgn))
        if rb is None:
            continue
        with np.errstate(divide='ignore', invalid='ignore'):
            F = ra['theta'] / rb['theta']
            Fk = ra['boot'] / rb['boot']
        fs = boot_summary(Fk)
        sa, sb = ra['summary'], rb['summary']
        F_quad = abs(F) * np.hypot(sa['std_finite'] / ra['theta'], sb['std_finite'] / rb['theta']) \
            if ra['theta'] and rb['theta'] else np.nan
        ay = amplitude_fit(ra['y'], rb['y'], ra['Cy_h'])
        at = amplitude_fit(ra['tau'], rb['tau'], ra['Ct_h'])
        row = {'sample': sample, 'selection': sel, 'map': m, 'range': rgn, 'target': t, 'sim': lab, 'variant': v,
               f'theta_{beam_a}': ra['theta'], f'theta_{beam_b}': rb['theta'], 'theta_beam_factor': F,
               'theta_beam_factor_std_finite_shared_resamples': fs['std_finite'],
               'theta_beam_factor_p16_shared_resamples': fs['p16'],
               'theta_beam_factor_p84_shared_resamples': fs['p84'],
               'theta_beam_factor_boot_flag_shared_resamples': fs['boot_flag'],
               'theta_beam_factor_std_independent': F_quad,
               'y_amp_beam_over_nobeam': ay['A'], 'y_sum_beam_over_nobeam': float(np.sum(ra['y']) / np.sum(rb['y'])),
               'tau_amp_beam_over_nobeam': at['A'],
               'tau_sum_beam_over_nobeam': float(np.sum(ra['tau']) / np.sum(rb['tau'])),
               'y_amp_over_tau_amp': ay['A'] / at['A'] if at['A'] else np.nan, 'sim_file': sims[(t, lab)]['path']}
        rows.append(row)
        groups.setdefault((sample, sel, m, rgn, v), []).append(row)
    spread = []
    for (sample, sel, m, rgn, v), rs in groups.items():
        F = np.array([r['theta_beam_factor'] for r in rs], float)
        e = np.array([r['theta_beam_factor_std_independent'] for r in rs], float)
        fin = F[np.isfinite(F)]
        mean = float(np.mean(fin)) if len(fin) else np.nan
        sd = float(np.std(fin, ddof=1)) if len(fin) > 1 else np.nan
        med_e = float(np.nanmedian(e)) if np.any(np.isfinite(e)) else np.nan
        spread.append({'sample': sample, 'selection': sel, 'map': m, 'range': rgn, 'variant': v,
                       'n_sims': len(rs), 'sims': ' '.join(r['sim'] for r in rs), 'theta_beam_factor_mean': mean,
                       'theta_beam_factor_std_across_sims': sd,
                       'theta_beam_factor_min': float(np.min(fin)) if len(fin) else np.nan,
                       'theta_beam_factor_max': float(np.max(fin)) if len(fin) else np.nan,
                       'max_minus_min_over_mean': float((np.max(fin) - np.min(fin)) / mean) if len(fin) and mean
                       else np.nan,
                       'median_per_sim_std_independent': med_e,
                       'std_across_sims_over_median_per_sim_std': sd / med_e if med_e else np.nan})
    return rows, spread


def mass_table(theta_res: Dict, sims: Dict, data: Dict, cfg: Dict, me: float, beam: str, maps: List[str],
               variants: List[str]) -> List[Dict]:
    """n_halo and the mean masses per data sample, simulation, variant and selection, next to theta_sim."""
    rng = cfg['figures']['range']
    rows = []
    seen = set()
    for (sample, sel, m, t, lab, v, bm, rgn) in theta_res:
        k = (sample, sel, t, lab, v)
        if bm != beam or rgn != rng or k in seen:
            continue
        seen.add(k)
        sim = sims[(t, lab)]
        g = {x: float(sim_get(sim, x, v, sel=sel)) for x in SIM_MASSES}
        row = {'sample': sample, 'selection': sel, 'target': t, 'sim': lab, 'variant': v,
               'n_halo': int(g['n_halo']), 'mean_log10_mstar': g['mean_log10_mstar'],
               'mean_log10_mparent': g['mean_log10_mparent'], 'log10_mean_mparent': g['log10_mean_mparent'],
               'log10_mean_minus_mean_log10_mparent': g['log10_mean_mparent'] - g['mean_log10_mparent'],
               'range': rng, 'beam': beam}
        for mm in maps:
            r = theta_res.get((sample, sel, mm, t, lab, v, bm, rgn))
            row[f'theta_sim_{mm}'] = r['theta'] if r else np.nan
            row[f'kT_sim_{mm}_keV'] = r['theta'] * me if r else np.nan
        r0 = theta_res.get((sample, sel, maps[0], t, lab, v, bm, rgn))
        row['ratio_of_sums_sim'] = r0['ratio_of_sums'] if r0 else np.nan
        rows.append(row)
    return rows


def sim_profile_rows(sims: Dict, variants: List[str], beams: List[str]) -> List[Dict]:
    """The simulations' profiles per target, simulation, variant, beam, selection and radius."""
    rows = []
    for (t, lab), sim in sims.items():
        for v in variants:
            for bm in beams:
                for sel in sim['names']['selections']:
                    if not has_names(sim, v, bm, sel):
                        continue
                    y, tau = sim_get(sim, 'y', v, bm, sel), sim_get(sim, 'tau', v, bm, sel)
                    ey = np.std(sim_get(sim, 'y_boot', v, bm, sel), axis=0, ddof=1)
                    et = np.std(sim_get(sim, 'tau_boot', v, bm, sel), axis=0, ddof=1)
                    for i, Rr in enumerate(sim['radii']):
                        rows.append({'target': t, 'sim': lab, 'variant': v, 'beam': bm, 'selection': sel, 'R0': Rr,
                                     'y': y[i], 'y_boot_std': ey[i], 'tau': tau[i], 'tau_boot_std': et[i],
                                     'y_over_tau': y[i] / tau[i] if tau[i] else np.nan})
    return rows


def shared_lines(cfg: Dict, shared: Dict[str, List[str]]) -> str:
    """Header lines for the simulation targets that several data samples share (with sims.shared_target_notes)."""
    notes = cfg['sims'].get('shared_target_notes') or {}
    return ''.join(f"Shared simulation target {t} ({', '.join(xs)}): their stellar-mass thirds are different cuts "
                   "compared with one simulation third, and the full samples are each compared with the same haloes"
                   + (f" ({notes[t]})" if notes.get(t) else '') + ".\n"
                   for t, xs in sorted(shared.items()) if len(xs) > 1)


def header(cfg: Dict, dcfg: Dict, zv: str, beam: str, boot_n_phi: int, max_nf: float,
           shared: Dict[str, List[str]]) -> str:
    c = dcfg['conversion']
    return (f"tSZ/kSZ ratio, data against simulations, the v2 filter (DSigma_lensing); tsz_ksz_ratio_sims.py, config "
            f"{cfg['_config_path']}; data config {dcfg['_config_path']} (data zero_v for the thirds: {zv}).\n"
            "theta_sim = argmin (y_s - theta tau_s)^T (C_y/h_y + theta^2 C_tau/h_tau)^-1 (y_s - theta tau_s) with the "
            "DATA covariances and Hartlap factors of the same sample, selection and y map (no cross-covariance); "
            f"bootstrap: the same estimator on each simulation resample (bracketing grid of {boot_n_phi} points, "
            "refined; theta = +-inf decided on fit_ratio's own grid, so independent of that number); p16/p84 = numpy "
            "linear percentiles over ALL resamples with +-inf ordered beyond the finite values (an infinite percentile "
            "is an open interval, boot_flag); theta_sim_std_finite = std (ddof = 1) over the finite resamples only; "
            f"frac_boot_nonfinite above {max_nf:g} is flagged.\n"
            "tau normalisation: the data tau = T_kSZ / (r_V T_CMB v_los / c) (v_los below; r_V "
            + ', '.join(f"{k} {v['r_V']}" for k, v in dcfg['samples'].items())
            + "), the simulations' tau is the true one: data/simulation, A_tau and A_y/A_tau are like for like only "
            "up to r_V v_los against the true velocity normalisation; nsigma_from_1 assumes that factor is 1.\n"
            + shared_lines(cfg, shared)
            + f"kT = theta m_e c^2, m_e c^2 = {c['m_e_c2_keV']} keV; tau = T_kSZ / (r_V T_CMB v_los / c) with "
            f"v_los = {c['v_los_km_s']} km/s for the data (the simulations give tau directly). Comparison at the "
            f"simulation beam {beam}. PROVISIONAL.\n")


COMPARISON_NOTE = (
    "theta_data, theta_data_lo/hi_d1, interval_d1: the data fit (tsz_ksz_ratio.fit_ratio, Delta chi2 = 1), equal to "
    "the data CSV (see _data_check.csv). data_interval_flag: intervals that are not plain 'closed' are not drawn to "
    "scale.\n"
    "data_over_sim = theta_data / theta_sim. err_data_lo/hi: the data interval divided by theta_sim (exact); "
    "err_sim_lo/hi: theta_data divided by the simulation's [p16, p84] (exact); err_lo/hi: the two in quadrature per "
    "side (independent, first order), only when the data interval is closed and the simulation interval is finite, "
    "contains theta_sim and excludes zero (else ratio_flag). nsigma_from_1 = (r - 1) / err on the side facing 1, "
    "assuming the data's tau normalisation equals the simulations' (see above).\n"
    "A_y, A_tau: d = A s fitted with the data covariance (Hartlap) over the range; A_*_err_data = (s^T C^-1 s)^-1/2, "
    "A_*_err_sim = std (ddof = 1, finite) of the same fit on each simulation resample, A_*_err = the two in quadrature "
    "(A_y_over_A_tau likewise, its simulation piece from the per-resample ratio); chi2 and pte with dof = n_bins - 1 "
    "and chi2_*_A1, pte_*_A1 (the simulation as it is, dof = n_bins) with the data covariance only.\n"
    "sim_target_shared_by: the data samples compared with the same simulation target (see above).")
SIM_THETA_NOTE = (
    "One row per data sample (its weights) x y map x selection x range x simulation x variant x beam. ratio_per_bin: "
    "y_s / tau_s per bin; ratio_of_sums = sum y_s / sum tau_s over the range; theta_over_ratio_of_sums shows the effect "
    "of the weighting. chi2_min_datacov: the simulation's own shape mismatch in the data's metric. "
    "best_fit_at_infinity: theta = +-inf by fit_ratio's rules.")
BEAM_NOTE = (
    "theta_beam_factor = theta({a}) / theta({b}) with the data weights. theta_beam_factor_*_shared_resamples: from the "
    "per-resample factor, valid only if resample k is the same haloes in both beams (the schema promises this for y "
    "and tau, not across beams: see resample_keys_in_sidecar in the JSON; p16/p84 over all resamples as theta_sim's, "
    "NaN factors (inf / inf) left out and flagged); theta_beam_factor_std_independent: the two finite-only bootstrap "
    "standard deviations in quadrature (independent resamples). y_amp / tau_amp: the {a} profile fitted as "
    "A times the {b} profile with the data covariance; *_sum: ratios of sums over the range.")
SPREAD_NOTE = (
    "Spread of theta({a}) / theta({b}) across the simulations of a target, per data sample (weights), y map, "
    "selection, variant and range: mean, std (ddof = 1), min, max, (max - min) / mean, and std over the median "
    "per-simulation error (independent-resample error).")
MASS_NOTE = (
    "n_halo and the mean masses of each simulation's selection, next to theta_sim at {beam} over {rng} with each y "
    "map's data weights and the weight-free ratio of sums. log10_mean_minus_mean_log10_mparent = log10<M> - <log10 M>, "
    "a measure of the mass spread behind the M^(5/3) (tSZ) against M (kSZ) weighting.")


##################################################################################
# Figures

VARIANT_STYLE = ['-', '--', ':', '-.']


def figures(cfg: Dict, dcfg: Dict, dfits: Dict, data: Dict, theta_res: Dict, sims: Dict, ranges: List[Dict],
            maps: List[str], variants: List[str], beam: str, me: float, copy_dir: Optional[str]) -> List[str]:
    """(i) k_B T_eff against selection per sample; (ii) y and theta tau profiles of the full samples."""
    out, fc = cfg['output'], cfg['figures']
    root, tag = out['out_dir'], out['tag']
    rng = fc['range']
    wmap = fc.get('sim_weight_map') or maps[0]
    samples = list(dict.fromkeys(s for (s, _, _) in data))
    sels = [R.sel_label(s) for s in dcfg['selections']]
    sim_labels = list(dict.fromkeys(lab for (_, lab) in sims))
    written = []
    if not samples:
        return written
    # (i) T_eff against selection
    ncol = min(3, len(samples))
    nrow = int(np.ceil(len(samples) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5.2 * ncol, 4.2 * nrow), squeeze=False)
    for ax in axes.ravel()[len(samples):]:
        ax.set_axis_off()
    for ax, s in zip(axes.ravel(), samples):
        vals, notes, labelled = [], [], set()
        for mi, m in enumerate(maps):
            for i, sl in enumerate(sels):
                f = dfits.get((s, sl, m, rng))
                if f is None:
                    continue
                x = i - 0.22 + 0.08 * mi
                if not np.isfinite(f['theta']) or f['status_1'] != 'closed':
                    notes.append((x, f"{m}: {f['theta'] * me:.2g} keV, {f['status_1']}"))
                    continue
                ax.errorbar([x], [f['theta'] * me],
                            yerr=[[(f['theta'] - f['lo_1']) * me], [(f['hi_1'] - f['theta']) * me]],
                            fmt='o' if mi == 0 else 's', color='k', mfc='k' if mi == 0 else 'none', capsize=3, zorder=5,
                            label=None if m in labelled else f"data, {m}")
                labelled.add(m)
                vals += [f['lo_1'] * me, f['hi_1'] * me]
        tgt = cfg['sims']['sample_target'][s]
        for j, lab in enumerate(sim_labels):
            if (tgt, lab) not in sims:
                continue
            for vi, v in enumerate(variants):
                xs, ys, lo, hi, is_third = [], [], [], [], []
                for i, sl in enumerate(sels):
                    r = theta_res.get((s, sl, wmap, tgt, lab, v, beam, rng))
                    if r is None or not np.isfinite(r['theta']):
                        continue
                    is_third.append(sl != 'full')
                    xs.append(i + 0.02 + 0.05 * j + 0.015 * vi)
                    ys.append(r['theta'] * me)
                    lo.append(r['summary']['p16'] * me)
                    hi.append(r['summary']['p84'] * me)
                if not xs:
                    continue
                xs, ys, lo, hi, third = map(np.array, (xs, ys, lo, hi, is_third))
                with np.errstate(invalid='ignore'):
                    el, eh = ys - lo, hi - ys
                op_lo, op_hi = ~np.isfinite(el), ~np.isfinite(eh)   # open bootstrap intervals: an arrow, no bar
                ax.errorbar(xs, ys, yerr=[np.where(op_lo, 0., np.clip(el, 0, None)),
                                          np.where(op_hi, 0., np.clip(eh, 0, None))], fmt='none',
                            ecolor=f"C{j}", elinewidth=0.8, capsize=0)
                ax.plot(xs[op_hi], ys[op_hi], marker='^', ms=6, color=f"C{j}", ls='none')
                ax.plot(xs[op_lo], ys[op_lo], marker='v', ms=6, color=f"C{j}", ls='none')
                ax.plot(xs, ys, marker='o' if vi == 0 else 'D', ms=4, mfc=f"C{j}" if vi == 0 else 'none',
                        color=f"C{j}", ls='none')
                # the thirds (by selection name) joined by a line; the full sample alone
                ax.plot(xs[third], ys[third], color=f"C{j}", ls=VARIANT_STYLE[vi % len(VARIANT_STYLE)], lw=1.2,
                        label=f"{lab}" if vi == 0 else None)
                vals += list(ys)
        fin = [x for x in vals if np.isfinite(x)]
        if fin:
            pad = 0.1 * (max(fin) - min(fin) + 1e-3)
            ax.set_ylim(min(min(fin), 0.) - pad, max(fin) + pad)
        for x, txt in notes:
            ax.annotate(f"data {txt} (not to scale)", (x, ax.get_ylim()[0]), textcoords='offset points',
                        xytext=(2, 6), fontsize=6, rotation=90)
        ax.axhline(0, color='k', lw=0.5)
        ax.set_xticks(range(len(sels)))
        ax.set_xticklabels(sels, rotation=20, fontsize=8)
        ax.set_title(f"{s} (simulations: {tgt})", fontsize=9)
        ax.set_ylabel(r'$k_B T_{\rm eff}$ [keV]')
        ax.legend(fontsize=6, loc='upper left')
    for vi, v in enumerate(variants):
        axes[0][0].plot([], [], color='0.4', ls=VARIANT_STYLE[vi % len(VARIANT_STYLE)], label=f"variant {v}")
    axes[0][0].legend(fontsize=6, loc='upper left')
    fig.suptitle(f"tSZ/kSZ, the v2 filter (DSigma_lensing), {rng}; data Delta chi2 = 1; simulations at {beam} with "
                 f"the {wmap} data weights, bootstrap p16-p84; provisional", fontsize=9)
    fig.tight_layout()
    written += R.save_figure(fig, os.path.join(root, 'figures', f"ksz_ratio_sims_{tag}_teff"), root, copy_dir)
    # (ii) profiles of the full samples
    pvars = list(fc.get('profile_variants') or variants[:1])
    rr = next(g for g in ranges if g['name'] == rng)
    for m in maps:
        fs = [s for s in samples if (s, 'full', m) in data]
        if not fs:
            continue
        fig, axes = plt.subplots(2, len(fs), figsize=(3.4 * len(fs), 5.2), squeeze=False, sharex=True)
        for j, s in enumerate(fs):
            d, f = data[(s, 'full', m)], dfits.get((s, 'full', m, rng))
            ey, et = np.sqrt(np.diag(d['Cy'])), np.sqrt(np.diag(d['Ct']))
            th = f['theta'] if f is not None else np.nan
            if f is None:
                f = {'status_1': 'missing'}
            axes[0][j].errorbar(d['radii'], d['y'] * 1e8, yerr=ey * 1e8, fmt='o', color='k', ms=3, capsize=2,
                                label='data')
            if np.isfinite(th) and f['status_1'] == 'closed':
                axes[1][j].errorbar(d['radii'], th * d['tau'] * 1e8, yerr=abs(th) * et * 1e8, fmt='o', color='k',
                                    ms=3, capsize=2, label='data')
            else:   # a data interval that is not plain closed: not drawn to scale
                axes[1][j].text(0.03, 0.95, f"data theta*tau not drawn: interval {f['status_1']}",
                                transform=axes[1][j].transAxes,
                                fontsize=6, va='top')
            tgt = cfg['sims']['sample_target'][s]
            for k, lab in enumerate(sim_labels):
                sim = sims.get((tgt, lab))
                if sim is None:
                    continue
                for vi, v in enumerate(pvars):
                    if not has_names(sim, v, beam, 'full'):
                        continue
                    r = theta_res.get((s, 'full', m, tgt, lab, v, beam, rng))
                    ls = VARIANT_STYLE[variants.index(v) % len(VARIANT_STYLE)] if v in variants else '-'
                    axes[0][j].plot(sim['radii'], sim_get(sim, 'y', v, beam, 'full') * 1e8, color=f"C{k}", ls=ls,
                                    label=lab if vi == 0 else None)
                    if r is not None and np.isfinite(r['theta']):
                        axes[1][j].plot(sim['radii'], r['theta'] * sim_get(sim, 'tau', v, beam, 'full') * 1e8,
                                        color=f"C{k}", ls=ls)
            for i in range(2):
                axes[i][j].axhline(0, color='k', lw=0.5)
                axes[i][j].axvspan(rr['r_min'] - 0.3, rr['r_max'] + 0.3, color='0.92', zorder=0)
            axes[0][j].set_title(f"{s}: data kT = {th * me:.2f} keV ({f['status_1']})", fontsize=8)
            axes[1][j].set_xlabel(r'$R_0$ [arcmin]')
        axes[0][0].set_ylabel(r'$10^8\,y$')
        axes[1][0].set_ylabel(r'$10^8\,\hat\theta\,\tau$')
        axes[0][0].legend(fontsize=6)
        fig.suptitle(f"y and theta*tau, full samples, {m} (data and its weights); theta of each from {rng} (shaded); "
                     f"simulations at {beam}, variants {', '.join(pvars)}; provisional", fontsize=9)
        fig.tight_layout()
        written += R.save_figure(fig, os.path.join(root, 'figures', f"ksz_ratio_sims_{tag}_profiles_{m}"), root,
                                 copy_dir)
    return written


def main(argv: Optional[List[str]] = None) -> None:
    p = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    p.add_argument('-p', '--config', required=True, help='configs/tsz/ksz_ratio_sims.yaml')
    p.add_argument('--dry-run', action='store_true', help='list what would be read and written, read nothing')
    p.add_argument('--data-check', action='store_true',
                   help='only recompute the data fits and check them against the data CSV (writes nothing)')
    p.add_argument('--samples', nargs='+', default=None, help='data samples (default: all of the data config)')
    p.add_argument('--selections', nargs='+', default=None, help="'full', 'mstar-bin0of3', ... (default: all)")
    a = p.parse_args(argv)
    with open(a.config) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(a.config)
    run(cfg, dry_run=a.dry_run, data_check=a.data_check, samples=a.samples, selections=a.selections)


if __name__ == '__main__':
    main()
