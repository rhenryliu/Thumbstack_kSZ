"""
tsz_mass_differential_full.py
The full mass-differential test (the `full` mode of tsz_mass_differential.py; config mode: full): across the
stellar-mass bins k of a sample (the thirds and the six bins at percentiles 0-20-40-60-80-90-100), the data are fitted
against the simulations as

    M0: data_k = alpha sim_k          M1: data_k = alpha sim_k - c          M2: data_k = alpha sim_piv (sim_k / sim_piv)^gamma

(tsz_mass_differential.fit_mass_model) with the FULL covariance across the mass bins: C = C_data (the joint jackknife
of the sums over R0 >= 2.875' across the mass bins; the joint bootstrap as a second column set) + the simulation's
covariance across the mass bins (from its 1000 shared halo-bootstrap resamples) propagated through the model (the
effective variance C_data + D C_sim D, D = d model / d sim, minimised directly), for every sample, filter (the v2
filter (`DSigma_lensing`) and the central-hole v2 filter (`DSigma_lensing_hole`) at 1.96' and 2.59'), simulation,
simulated sample variant, binning and tracer:

  y:<map>        y on each y map (nilc-fid, nilc-cib_b1.6_T24.0) against the simulated y;
  L1six, L1free_outer6
                 y from the three-band fit per mass bin (tsz_hole_compare.level1_route: (beta, T_d) fixed to the
                 sample's six-band fit; beta free at 20 K on the six outer bins), the fit's linear operator applied to
                 the jackknife samples (and to the bootstrap covariance) of the joint vector: the joint covariance of
                 the fitted y across the mass bins, conditional on the fitted beta of each bin (L1free_outer6);
  T:<band>       each band alone against the simulated y: T_b,k = A_b y_sim,k - c_b (micro-K; A_b against a_b);
  bands          the three bands jointly, ONE alpha with the tSZ response fixed, three free offsets:
                 T_b,k = a_b alpha y_sim,k - c_b, then c_b = a_b c_y - g_b D (tSZ-like part c_y, dust-like part D
                 with g_b the modified-blackbody response at the six-band (beta, T_d); 1 dof), and the alternatives
                 D = 0 and c_y = 0;
  tau|<conv>     the data's tau (tsz_hole_ksz.py, both mean-velocity conventions) against the simulated direct tau;
  lensing        lensing v2.1 Delta Sigma (sum over the six outer bins, and per bin), the v2 filter only.

Per radius (y maps): one alpha and a free c(R) per outer bin over the mass bins with the joint covariance, refused
when the data covariance's condition number exceeds cond_max; always also over two radial ranges; c(R) tested
against a constant and a 1/R0^2 shape. Summary per sample and filter with numerical verdict columns (README).

Inputs (read only): tsz_stack.py joint groups (tsz_joint_io.load_tsz_group), tsz_hole_ksz.py ksz_hole.npz
(tsz_joint_io.load_ksz_group), lensing v2.1 FITS tables, SimulationStacker hole_restack.py summaries
(tsz_hole_compare.load_sim_summary), the six-band dust fits (tsz_hole_compare.six_band_params). Missing inputs are
listed, never fatal. Outputs in output.out_dir (temporary file, then rename). Provisional.

    python desi/spec_Y3/tsz_mass_differential.py -p desi/spec_Y3/configs/tsz/mass_differential_full.yaml \
        [--samples ...] [--filters ...] [--binnings ...] [--nproc P] [--no-figures] [--out-dir DIR] [--check]
"""
import argparse
import csv
import datetime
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
from scipy import optimize  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import tsz_mass_differential as Q  # noqa: E402
import tsz_joint_io as tj  # noqa: E402
import tsz_hole_compare as HC  # noqa: E402
import tsz_sed  # noqa: E402
import tsz_stack as TS  # noqa: E402
import tsz_ksz_ratio as R  # noqa: E402
import tsz_ksz_ratio_sims as RS  # noqa: E402
from tsz_pilot_summary import write_table  # noqa: E402

COV_KINDS = ('jk', 'boot')
MODELS = ('M0', 'M1', 'M2')


##################################################################################
# Fit core

def cond(C: np.ndarray) -> float:
    """Condition number (2-norm) of a matrix; inf if it is singular or not finite."""
    C = np.atleast_2d(np.asarray(C, float))
    if not np.all(np.isfinite(C)):
        return np.inf
    try:
        return float(np.linalg.cond(C))
    except np.linalg.LinAlgError:
        return np.inf


def cov_from_samples(B: np.ndarray) -> Tuple[np.ndarray, int]:
    """Covariance (ddof 1) of resamples B (N, m), rows with a non-finite entry left out; (cov, rows used)."""
    B = np.asarray(B, float).reshape(len(B), -1)
    ok = np.all(np.isfinite(B), axis=1)
    if ok.sum() < 3:
        return np.full((B.shape[1], B.shape[1]), np.nan), int(ok.sum())
    return np.atleast_2d(np.cov(B[ok], rowvar=False, ddof=1)), int(ok.sum())


def fit_linear_effvar(d, P, m, X, C_d, C_m=None, cond_max: float = 1e5) -> Dict:
    """d = alpha P m - X c, chi2 with the effective covariance C_eff(alpha) = C_d + alpha^2 P C_m P^T.

    For fixed alpha the offsets c are linear (generalised least squares with C_eff(alpha)); alpha minimises the
    profiled chi2 (bounded 1D minimisation around the linear solution, widened if the minimum is at the edge). Without
    C_m the problem is linear (tsz_mass_differential.fit_linear). Errors: 2 H^-1 from the numerical Hessian of the
    full chi2(alpha, c) at the minimum, or the Fisher matrix (J^T C_eff^-1 J)^-1 (flagged) if H is not positive
    definite. Internally d, P m, c and the covariances are rescaled by the data's error scale.

    Args:
        d: Data (n,).
        P: (n, K) map from the simulated vector to the data space (identity, or the tSZ responses of the bands).
        m: Simulated vector (K,).
        X: (n, q) offset design (data = alpha P m - X c).
        C_d: Data covariance (n, n).
        C_m: Simulated covariance (K, K), or None (exact simulations).
        cond_max: The fit is refused (NaN, flagged) when cond(C_d) exceeds this.

    Returns:
        Dict: theta (alpha, c...), cov, alpha, alpha_err, c (q,), c_err (q,), chi2, dof, pte, cond_data, cond_eff,
        method, flag, converged.
    """
    d = np.asarray(d, float)
    P = np.atleast_2d(np.asarray(P, float))
    m = np.asarray(m, float)
    X = np.asarray(X, float)
    if X.ndim == 1:
        X = X[:, None]
    n, q = d.size, X.shape[1]
    C_d = Q.as_cov(C_d, n)
    out = {'theta': np.full(q + 1, np.nan), 'cov': np.full((q + 1, q + 1), np.nan), 'alpha': np.nan,
           'alpha_err': np.nan, 'c': np.full(q, np.nan), 'c_err': np.full(q, np.nan), 'chi2': np.nan,
           'dof': n - q - 1, 'pte': np.nan, 'cond_data': cond(C_d), 'cond_eff': np.nan, 'flag': '',
           'converged': False, 'method': ''}
    if not out['cond_data'] <= cond_max:
        out['flag'] = f"refused: cond(C_data) = {out['cond_data']:.3g} > {cond_max:g}"
        return out
    pm = P @ m
    S = None
    if C_m is not None:
        C_m = Q.as_cov(C_m, m.size)
        if np.any(C_m):
            S = P @ C_m @ P.T
    if S is not None and not np.all(np.isfinite(S)):
        out['flag'] = 'simulated covariance not finite'
        return out
    s = float(np.sqrt(np.mean(np.diag(C_d))))
    ds, pms, Cds = d / s, pm / s, C_d / s**2
    Ss = None if S is None else S / s**2
    lin = Q.fit_linear(ds, np.column_stack([pms, -X]), Cds)
    if Ss is None:
        th, cov = lin['p'], lin['cov']
        out.update(method='linear', converged=True, cond_eff=out['cond_data'])
        return _pack_lin(out, th, cov, lin['chi2'], s, n, q)

    def ceff(a: float) -> np.ndarray:
        return Cds + a * a * Ss

    def prof(a: float) -> Tuple[float, np.ndarray]:
        try:
            L = np.linalg.cholesky(ceff(a))
        except np.linalg.LinAlgError:
            return np.inf, np.full(q, np.nan)
        Xw = np.linalg.solve(L, X)
        yw = np.linalg.solve(L, a * pms - ds)
        c = np.linalg.lstsq(Xw, yw, rcond=None)[0] if q else np.zeros(0)
        r = yw - Xw @ c
        return float(r @ r), c

    def chi2_full(th: np.ndarray) -> float:
        a, c = th[0], th[1:]
        r = ds - a * pms + X @ c
        try:
            v = float(r @ np.linalg.solve(ceff(a), r))
        except np.linalg.LinAlgError:
            return np.inf
        return v if np.isfinite(v) else np.inf

    a0 = float(lin['p'][0])
    s0 = float(np.sqrt(lin['cov'][0, 0])) if np.isfinite(lin['cov'][0, 0]) else 1.
    s0 = s0 if s0 > 0 else 0.1 * (1. + abs(a0))
    lo, hi = a0 - 30. * s0, a0 + 30. * s0
    res, at_bound = None, False
    for _ in range(4):
        res = optimize.minimize_scalar(lambda a: prof(a)[0], bounds=(lo, hi), method='bounded',
                                       options={'xatol': 1e-10 * (1. + abs(a0))})
        w = hi - lo
        at_bound = min(res.x - lo, hi - res.x) < 1e-3 * w
        if res.x - lo < 1e-3 * w:
            lo -= w
        elif hi - res.x < 1e-3 * w:
            hi += w
        else:
            break
    a_best = float(res.x)
    c2, c_best = prof(a_best)
    th = np.concatenate([[a_best], c_best])
    J = np.column_stack([pms, -X])
    try:
        covF = np.linalg.inv(J.T @ np.linalg.solve(ceff(a_best), J))
        sigF = np.sqrt(np.abs(np.diag(covF)))
    except np.linalg.LinAlgError:
        covF, sigF = np.full((q + 1, q + 1), np.nan), np.full(q + 1, np.nan)
    cov = covF
    flag = ''
    if np.all(np.isfinite(sigF)) and np.all(sigF > 0):
        H = Q._num_hess(chi2_full, th, 0.05 * sigF)
        try:
            cH = 2. * np.linalg.inv(H)
            if np.all(np.isfinite(cH)) and np.all(np.linalg.eigvalsh(0.5 * (cH + cH.T)) > 0):
                cov = 0.5 * (cH + cH.T)
            else:
                flag = 'Hessian not positive definite: Fisher errors'
        except np.linalg.LinAlgError:
            flag = 'Hessian singular: Fisher errors'
    if at_bound:
        flag = '; '.join(x for x in ('alpha at the search bound: unconstrained', flag) if x)
    out.update(method='effvar', converged=bool(res.success), flag=flag, cond_eff=cond(ceff(a_best)))
    return _pack_lin(out, th, cov, c2, s, n, q)


def _pack_lin(out: Dict, th: np.ndarray, cov: np.ndarray, chi2: float, s: float, n: int, q: int) -> Dict:
    """Back to physical units (c and its covariance times the scale s; alpha unchanged)."""
    J = np.diag([1.] + [s] * q)
    th, cov = J @ th, J @ cov @ J
    err = np.sqrt(np.clip(np.diag(cov), 0., None))
    out.update(theta=th, cov=cov, alpha=float(th[0]), alpha_err=float(err[0]), c=th[1:], c_err=err[1:],
               chi2=float(chi2), pte=Q.pte(chi2, n - q - 1))
    return out


def lin_model(d, m, C_d, C_m, model: str, cond_max: float) -> Dict:
    """M0 or M1 through fit_linear_effvar (alpha profiled; the same chi2 and Hessian errors as
    tsz_mass_differential.fit_mass_model, which minimises it with Nelder-Mead: tested equal), in its output format."""
    n = len(d)
    X = np.zeros((n, 0)) if model == 'M0' else np.ones((n, 1))
    f = fit_linear_effvar(d, np.eye(n), m, X, C_d, C_m, cond_max)
    c, ce = (f['c'][0], f['c_err'][0]) if model == 'M1' else (np.nan, np.nan)
    corr = (f['cov'][0, 1] / (f['alpha_err'] * ce)) if model == 'M1' and f['alpha_err'] > 0 and ce > 0 else np.nan
    return {'model': model, 'alpha': f['alpha'], 'alpha_err': f['alpha_err'], 'c': c, 'c_err': ce, 'gamma': np.nan,
            'gamma_err': np.nan, 'corr': corr, 'chi2': f['chi2'], 'dof': f['dof'], 'pte': f['pte'],
            'converged': f['converged'], 'method': f['method'], 'flag': f['flag'], 'm_piv': np.nan}


def fit_sums(d, m, C_d, C_m, gamma_max: float, cond_max: float) -> Dict:
    """M0, M1 (lin_model) and M2 (tsz_mass_differential.fit_mass_model) with the full covariances, refused when
    cond(C_d) > cond_max; also cond_data, cond_eff (of C_d + alpha_M1^2 C_m at the M1 solution) and the linear
    weights of c at that covariance (c_weights: c = w . d at fixed C_eff, for the jackknife of differences between
    maps)."""
    d, m = np.asarray(d, float), np.asarray(m, float)
    C_d = Q.as_cov(C_d, d.size)
    kd = cond(C_d)
    if not kd <= cond_max or not np.all(np.isfinite(d)) or not np.all(np.isfinite(m)):
        why = (f"refused: cond(C_data) = {kd:.3g} > {cond_max:g}" if not kd <= cond_max else 'non-finite input')
        nan = {'alpha': np.nan, 'alpha_err': np.nan, 'c': np.nan, 'c_err': np.nan, 'gamma': np.nan,
               'gamma_err': np.nan, 'corr': np.nan, 'chi2': np.nan, 'dof': np.nan, 'pte': np.nan, 'flag': why,
               'converged': False, 'method': '', 'm_piv': np.nan}
        out = {k: dict(nan, model=k) for k in MODELS}
        out.update(dchi2_M0_M1=np.nan, dchi2_M0_M2=np.nan, dchi2_M1_M2=np.nan, cond_data=kd, cond_eff=np.nan,
                   c_weights=None)
        return out
    out = {k: lin_model(d, m, C_d, C_m, k, cond_max) for k in ('M0', 'M1')}
    out['M2'] = Q.fit_mass_model(d, m, C_d, 'M2', sim_cov=C_m, gamma_max=gamma_max)
    for a_, b_ in (('M0', 'M1'), ('M0', 'M2'), ('M1', 'M2')):
        out[f'dchi2_{a_}_{b_}'] = out[a_]['chi2'] - out[b_]['chi2']
    a = out['M1']['alpha']
    Ce = C_d + (0. if C_m is None else a * a * Q.as_cov(C_m, m.size))
    out['cond_data'], out['cond_eff'] = kd, cond(Ce)
    try:
        W = np.linalg.inv(Ce)
        Xf = np.column_stack([m, -np.ones(d.size)])
        out['c_weights'] = (np.linalg.inv(Xf.T @ W @ Xf) @ Xf.T @ W)[1]
    except np.linalg.LinAlgError:
        out['c_weights'] = None
    return out


def decompose_offsets(c: np.ndarray, cov_c: np.ndarray, a: np.ndarray, g: np.ndarray) -> Dict:
    """c_b = a_b c_y - g_b D: (c_y, D) by generalised least squares on the three offsets with their covariance
    (1 dof), and the alternatives D = 0 (c_b = a_b c_y) and c_y = 0 (c_b = -g_b D), 2 dof each; chi2 of c = 0 (3 dof).

    Returns:
        Dict: c_y, c_y_err, D, D_err, corr, chi2, dof, chi2_tsz_only, c_y_tsz_only, c_y_tsz_only_err,
        chi2_dust_only, D_dust_only, D_dust_only_err, dchi2_tsz_only (chi2_tsz_only - chi2), dchi2_dust_only,
        chi2_zero, pte_zero, cond.
    """
    c, cov_c = np.asarray(c, float), np.asarray(cov_c, float)
    out = {k: np.nan for k in ('c_y', 'c_y_err', 'D', 'D_err', 'corr', 'chi2', 'chi2_tsz_only', 'c_y_tsz_only',
                               'c_y_tsz_only_err', 'chi2_dust_only', 'D_dust_only', 'D_dust_only_err',
                               'dchi2_tsz_only', 'dchi2_dust_only', 'chi2_zero', 'pte_zero')}
    out.update(dof=c.size - 2, cond=cond(cov_c))
    if not (np.all(np.isfinite(c)) and np.all(np.isfinite(cov_c))):
        return out
    try:
        f2 = Q.fit_linear(c, np.column_stack([a, -g]), cov_c)
        ft = Q.fit_linear(c, np.asarray(a)[:, None], cov_c)
        fd = Q.fit_linear(c, -np.asarray(g)[:, None], cov_c)
        chi2_zero = float(c @ np.linalg.solve(cov_c, c))
    except np.linalg.LinAlgError:
        return out
    e = np.sqrt(np.diag(f2['cov']))
    out.update(c_y=f2['p'][0], c_y_err=e[0], D=f2['p'][1], D_err=e[1], corr=f2['cov'][0, 1] / (e[0] * e[1]),
               chi2=f2['chi2'], chi2_tsz_only=ft['chi2'], c_y_tsz_only=ft['p'][0],
               c_y_tsz_only_err=float(np.sqrt(ft['cov'][0, 0])), chi2_dust_only=fd['chi2'], D_dust_only=fd['p'][0],
               D_dust_only_err=float(np.sqrt(fd['cov'][0, 0])), dchi2_tsz_only=ft['chi2'] - f2['chi2'],
               dchi2_dust_only=fd['chi2'] - f2['chi2'], chi2_zero=chi2_zero, pte_zero=Q.pte(chi2_zero, c.size))
    return out


def radial_fits(D: np.ndarray, M: np.ndarray, C_d: np.ndarray, C_m: Optional[np.ndarray], R0: np.ndarray,
                T: Optional[np.ndarray], cond_max: float) -> Dict:
    """One alpha and an offset per radial group over the mass bins, D[r, k] = alpha M[r, k] - c(group r), flattened
    r-major (index r K + k), with the effective covariance; the per-group offsets free, constant and 1/R0^2 (the
    groups: the outer bins themselves (T None) or sums over ranges of them, T (nG, nR) the summing matrix applied to
    the bins, the shapes summed the same way).

    Returns:
        {'free', 'const', 'invR2': fit_linear_effvar results, 'dchi2_const', 'dchi2_invR2' (against free),
         'pte_const', 'pte_invR2' (nG - 1 dof), 'nG', 'n_points'}.
    """
    nR, K = M.shape
    T = np.eye(nR) if T is None else np.asarray(T, float)
    nG = T.shape[0]
    TK = np.kron(T, np.eye(K))                     # (nG K, nR K), r-major in and out
    d = TK @ D.ravel()
    m = M.ravel()
    Cd = TK @ C_d @ TK.T
    rows = np.repeat(np.arange(nG), K)
    shapes = {'free': np.eye(nG)[rows], 'const': (T @ np.ones(nR))[rows][:, None],
              'invR2': (T @ (1. / np.asarray(R0, float) ** 2))[rows][:, None]}
    out = {s: fit_linear_effvar(d, TK, m, X, Cd, C_m, cond_max) for s, X in shapes.items()}
    for s in ('const', 'invR2'):
        out[f'dchi2_{s}'] = out[s]['chi2'] - out['free']['chi2']
        out[f'pte_{s}'] = Q.pte(out[f'dchi2_{s}'], nG - 1)
    out.update(nG=nG, n_points=nG * K)
    return out


##################################################################################
# Verdicts (numerical criteria; the README prints them from the config)

def snr_verdict(c: float, err: float, crit: Dict) -> str:
    """'yes' (c / err >= snr_detect), 'negative' (<= -snr_detect), 'no' (|c / err| < snr_null), 'marginal'
    otherwise, 'undetermined' if not finite."""
    if not (np.isfinite(c) and np.isfinite(err) and err > 0):
        return 'undetermined'
    s = c / err
    if s >= crit['snr_detect']:
        return 'yes'
    if s <= -crit['snr_detect']:
        return 'negative'
    if abs(s) < crit['snr_null']:
        return 'no'
    return 'marginal'


def spectrum_verdict(dec: Dict, crit: Dict) -> str:
    """From the decomposition of the band offsets: 'none' (the offsets are consistent with zero: pte_zero >
    pte_zero_none), 'tSZ-like' (D = 0 acceptable: dchi2_tsz_only < dchi2_spectrum, and c_y = 0 rejected:
    dchi2_dust_only >= dchi2_spectrum), 'dust-like' (the reverse), 'mixed' (both rejected), 'undetermined' (both
    acceptable, or not finite)."""
    if not np.isfinite(dec.get('dchi2_tsz_only', np.nan)) or not np.isfinite(dec.get('dchi2_dust_only', np.nan)):
        return 'undetermined'
    if np.isfinite(dec.get('pte_zero', np.nan)) and dec['pte_zero'] > crit['pte_zero_none']:
        return 'none'
    t_ok = dec['dchi2_tsz_only'] < crit['dchi2_spectrum']
    d_ok = dec['dchi2_dust_only'] < crit['dchi2_spectrum']
    if t_ok and not d_ok:
        return 'tSZ-like'
    if d_ok and not t_ok:
        return 'dust-like'
    if not t_ok and not d_ok:
        return 'mixed'
    return 'undetermined'


def trend_verdict(dchi2_M1_M2: float, crit: Dict) -> str:
    """'multiplicative' (chi2_M1 - chi2_M2 >= dchi2_model), 'offset' (<= -dchi2_model), 'no preference' in
    between, 'not computed' if not finite."""
    if not np.isfinite(dchi2_M1_M2):
        return 'not computed'
    if dchi2_M1_M2 >= crit['dchi2_model']:
        return 'multiplicative'
    if dchi2_M1_M2 <= -crit['dchi2_model']:
        return 'offset'
    return 'no preference'


FLAGGED = 'undetermined (flagged fit)'


def fit_issues(*fits: Tuple[str, Optional[Dict]]) -> str:
    """'' if every (label, fit) converged without a flag; else the issues, joined (a verdict is then FLAGGED)."""
    out = []
    for lab, f in fits:
        if f is None:
            out.append(f'{lab}: not fitted')
        elif f.get('flag'):
            out.append(f"{lab}: {f['flag']}")
        elif not f.get('converged', False):
            out.append(f'{lab}: not converged')
    return '; '.join(out)


def combine_map_verdicts(vs: Sequence[Optional[str]]) -> str:
    """The y-map verdicts together: 'undetermined' if any is not 'yes'/'negative'/'marginal'/'no'; 'yes' or
    'negative' if all maps agree on it; 'maps disagree' if one is 'yes' and another 'negative'; 'some maps' if some
    but not all are 'yes' or 'negative'; 'marginal' if none is significant and one is 'marginal'; else 'no'."""
    vs = list(vs)
    if not vs or any(v not in ('yes', 'negative', 'marginal', 'no') for v in vs):
        return 'undetermined'
    sig = [v for v in vs if v in ('yes', 'negative')]
    if 'yes' in sig and 'negative' in sig:
        return 'maps disagree'
    if sig and len(sig) == len(vs):
        return sig[0]
    if sig:
        return 'some maps'
    return 'marginal' if 'marginal' in vs else 'no'


def hartlap_cov(C: Optional[np.ndarray], n: Optional[int], dim: int, kind: str) -> Tuple[Optional[np.ndarray], float,
                                                                                         str]:
    """The covariance to invert: a jackknife covariance divided by the Hartlap factor (n - dim - 2) / (n - 1) of the
    vector fitted; a bootstrap covariance as it is (factor 1). (None, nan, why) if it cannot be used."""
    if C is None:
        return None, np.nan, f'no {kind} covariance for this tracer'
    if kind != 'jk':
        return C, 1., ''
    try:
        h = TS.hartlap(n, dim)
    except ValueError:
        return None, np.nan, f'refused: {n} jackknife patches for a {dim}-vector (Hartlap factor <= 0)'
    return C / h, h, ''


def nsigma_verdict(diff: float, err: float, n: float, pos: str = 'yes', neg: str = 'opposite') -> str:
    """pos if diff / err >= n, neg if <= -n, 'no' otherwise, 'undetermined' if not finite."""
    if not (np.isfinite(diff) and np.isfinite(err) and err > 0):
        return 'undetermined'
    s = diff / err
    return pos if s >= n else (neg if s <= -n else 'no')


##################################################################################
# Config and inputs

def load_config(path: str) -> Dict:
    with open(path) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(path)
    return prepare(cfg)


def prepare(cfg: Dict) -> Dict:
    """Read the hole-comparison config the full mode borrows its sed, sims, lensing flags and maps from."""
    p = cfg['hole_compare_config']
    p = p if os.path.isabs(p) else os.path.join(HERE, p)
    cfg['_hc'] = HC.load_config(p)
    cfg.setdefault('r_min', cfg['_hc']['data']['r_min'])
    for name, b in cfg['binnings'].items():
        if len(b['selections']) != len(b['sim_groups']) or any(
                sg != sel and f'mstar-{sg}' != sel for sel, sg in zip(b['selections'], b['sim_groups'])):
            raise ValueError(f"binning {name}: data selections {b['selections']} and simulated groups "
                             f"{b['sim_groups']} do not pair by name")
    return cfg


def tsz_root(cfg: Dict) -> str:
    return os.path.expandvars(cfg['paths']['tsz_root'])


def fmt(cfg: Dict, t: str, **kw) -> str:
    return HC.fmt(t, tsz_root=tsz_root(cfg), **kw)


def out_dir(cfg: Dict) -> str:
    return os.path.expandvars(cfg['output']['out_dir'])


def ymaps(cfg: Dict) -> List[str]:
    return list(cfg['_hc']['data']['ymaps'])


def band_maps(cfg: Dict) -> List[str]:
    return [cfg['_hc']['data']['bands'][b] for b in tsz_sed.BANDS]


def is_v2(filt: Dict) -> bool:
    return not TS.is_hole_filter(filt['name'])


def stack_config_path(cfg: Dict, filt: Dict, sample: str) -> str:
    p = fmt(cfg, filt['stack_config'], sample=sample)
    return p if os.path.isabs(p) else os.path.join(HERE, p)


def load_group(cfg: Dict, sample: str, filt: Dict, binning: str, missing: List[str]) -> Optional[Dict]:
    """The tSZ joint group of a (sample, filter, binning), checked (tsz_joint_io.load_tsz_group); None if absent."""
    b = cfg['binnings'][binning]
    what = f"{sample}/{filt['name']}/{binning}: tSZ joint group {b['group']}"
    sc = stack_config_path(cfg, filt, sample)
    if not os.path.isfile(sc):
        missing.append(f"{what}: stack config {sc} missing")
        return None
    try:
        path = tj.tsz_group_path(sc, b['group'])
    except KeyError as e:
        missing.append(f"{what}: {e}")
        return None
    if not os.path.isfile(path):
        missing.append(f"{what}: {path} missing")
        return None
    g = tj.load_tsz_group(path)
    if g['selections'] != list(b['selections']):
        raise ValueError(f"{path}: selections {g['selections']} != {b['selections']}")
    if g['filterType'] != filt['name']:
        raise ValueError(f"{path}: filterType {g['filterType']} != {filt['name']}")
    return g


def _vec(x, C_jk, C_boot, n_jk, n_boot, full, full_err, unit, source, samples=None, diag_err=None, note=''):
    return {'x': np.asarray(x, float), 'C': {'jk': C_jk, 'boot': C_boot}, 'n': {'jk': n_jk, 'boot': n_boot},
            'full': float(full), 'full_err': float(full_err), 'unit': unit, 'source': source, 'samples': samples,
            'diag_err': diag_err, 'note': note}


def tsz_vectors(cfg: Dict, g: Dict, sample: str, binning: str, ctx: Optional[Dict], six: Optional[Tuple],
                missing: List[str], l1_rows: List[Dict], filt: str) -> Dict[str, Dict]:
    """The data vectors across the mass bins of a tSZ group: 'y:<map>', 'T:<band>', 'bands' (band-major (3 K)),
    'L1six', 'L1free_outer6', and 'radial:<map>' ((nR, K) r-major) with jackknife and bootstrap covariances."""
    r_min = cfg['r_min']
    sels = list(cfg['binnings'][binning]['selections'])
    S = len(sels)
    n_jk = len(g['jk_patch_ids'])
    n_boot = int(g['meta'].get('n_boot', 0)) or None
    out = {}
    for mp in ymaps(cfg) + band_maps(cfg):
        if mp not in g['map_tags']:
            missing.append(f"{sample}/{filt}/{binning}: map {mp} not in {g['path']}")
            continue
        s = tj.outer_sums(g, r_min, sels, [mp])
        f = tj.full_stat(g, [mp], r_min)
        b = tj.block(g, sels, [mp], r_min=r_min)
        nR = b['shape'][2]
        de = np.sqrt(np.diag(b['cov_jk']).reshape(S, nR).sum(axis=1))
        unit = 'y' if mp in ymaps(cfg) else 'uK'
        key = f'y:{mp}' if unit == 'y' else 'T:' + next(k for k, t in cfg['_hc']['data']['bands'].items() if t == mp)
        out[key] = _vec(s['sums'][:, 0], s['cov_jk'], s['cov_boot'], n_jk, n_boot, f.value[0],
                        float(np.sqrt(f.cov_jk()[0, 0])), unit, g['path'], s['stat'].samples, de)
        if unit == 'y':
            perm = np.array([j * nR + r for r in range(nR) for j in range(S)])
            out[f'radial:{mp}'] = {'x': b['x'][perm].reshape(nR, S), 'C': {'jk': b['cov_jk'][np.ix_(perm, perm)],
                                                                          'boot': b['cov_boot'][np.ix_(perm, perm)]},
                                   'n': {'jk': n_jk, 'boot': n_boot}, 'radii': b['radii'],
                                   'full': np.asarray(g['full_profile'][g['map_tags'].index(mp)], float)[
                                       tj._bins(g['radii'], None, r_min)], 'unit': 'y', 'source': g['path']}
    bm = band_maps(cfg)
    if all(m in g['map_tags'] for m in bm):
        s = tj.outer_sums(g, r_min, sels, bm)                       # selection-major (S, 3)
        perm = np.array([j * 3 + bi for bi in range(3) for j in range(S)])
        f = tj.full_stat(g, bm, r_min)
        out['bands'] = _vec(s['sums'].T.ravel(), s['cov_jk'][np.ix_(perm, perm)], s['cov_boot'][np.ix_(perm, perm)],
                            n_jk, n_boot, np.nan, np.nan, 'uK', g['path'], s['stat'].samples[:, perm])
        out['bands']['full_bands'] = f.value
        out['bands']['full_bands_err'] = np.sqrt(np.diag(f.cov_jk()))
        if ctx is not None:
            for route, beta, T_d, outer in (('L1six', None if six is None else six[0],
                                             None if six is None else six[1], False),
                                            ('L1free_outer6', None, ctx['free_td'], True)):
                if route == 'L1six' and six is None:
                    missing.append(f"{sample}: no six-band (beta, T_d): L1six and the band decomposition skipped")
                    continue
                v = l1_vector(cfg, g, sels, bm, route, beta, T_d, outer, ctx, n_jk, n_boot, sample, binning, filt,
                              l1_rows)
                if v is not None:
                    out[route] = v
    return out


def l1_vector(cfg, g, sels, bm, route, beta, T_d, outer, ctx, n_jk, n_boot, sample, binning, filt,
              l1_rows) -> Optional[Dict]:
    """The three-band y summed over the outer bins per mass bin: each selection's level1 operator (on its own
    jackknife block, as tsz_hole_compare.routes) applied to the joint vector, so the jackknife samples and the
    bootstrap covariance of the joint vector give the covariance across the mass bins (conditional on beta)."""
    hc = cfg['_hc']
    b = tj.block(g, sels, bm)                                       # selection-major, map, all valid bins
    S, K3, n = len(sels), 3, b['shape'][2]
    W = np.zeros((S, b['x'].size))
    for j, sel in enumerate(sels):
        bj = tj.block(g, [sel], bm)
        st = {'x': bj['x'], 'C': bj['cov_jk'], 'maps': list(bm), 'n': n, 'radii': g['radii'], 'n_patch': n_jk,
              'path': g['path']}
        f = HC.level1_route(st, hc, ctx, beta, T_d, outer_only=outer)
        W[j, j * K3 * n:(j + 1) * K3 * n] = f['M'].sum(axis=0)
        used = np.ones(n, bool) if not outer else (g['radii'] >= cfg['r_min'] - 1e-6)
        iu = np.concatenate([b_ * n + np.flatnonzero(used) for b_ in range(3)])
        l1_rows.append({'sample': sample, 'filter': filt, 'binning': binning, 'selection': sel, 'route': route,
                        'beta': f['beta'], 'beta_lo': f['beta_lo'], 'beta_hi': f['beta_hi'], 'T_d': f['T_d'],
                        'beta_interval': f['beta_interval'], 'free_at_grid_edge': f['free_at_grid_edge'],
                        'chi2': f['chi2'], 'dof': f['dof'], 'hartlap': f['hartlap'], 'n_bins_fit': f['n_bins_fit'],
                        'cond_C': cond(bj['cov_jk'][np.ix_(iu, iu)]),
                        'y_sum_outer': float(W[j] @ b['x'])})
    st = b['stat'].linear(W, [f'{s}|{route}' for s in sels])
    fs = tj.full_stat(g, bm)
    stf = {'x': fs.value, 'C': fs.cov_jk(), 'maps': list(bm), 'n': n, 'radii': g['radii'], 'n_patch': n_jk,
           'path': g['path']}
    ff = HC.level1_route(stf, hc, ctx, beta, T_d, outer_only=outer)
    wf = ff['M'].sum(axis=0)
    full = float(wf @ fs.value)
    full_err = float(np.sqrt(wf @ fs.cov_jk() @ wf))
    return _vec(st.value, st.cov_jk(), st.cov_boot, n_jk, n_boot, full, full_err, 'y', g['path'], st.samples,
                note='conditional on the fitted beta of each mass bin' if beta is None else '')


def tau_vectors(cfg: Dict, sample: str, filt: Dict, binning: str, missing: List[str]) -> Dict[str, Dict]:
    """tau summed over the outer bins per mass bin, per mean-velocity convention (tsz_joint_io.load_ksz_group)."""
    p = fmt(cfg, cfg['ksz']['file'], sample=sample, filter=filt['name'])
    what = f"{sample}/{filt['name']}/{binning}: kSZ"
    if not os.path.isfile(p):
        missing.append(f"{what}: {p} missing")
        return {}
    sels = list(cfg['binnings'][binning]['selections'])
    out = {}
    try:
        kf = tj.ksz_outer_sums(tj.load_ksz_group(p, [None], 'catalogue_mean'), cfg['r_min'])
    except ValueError as e:
        missing.append(f"{what}: full sample: {e}")
        return {}
    for conv in cfg['ksz']['conventions']:
        try:
            k = tj.load_ksz_group(p, sels, conv)
        except ValueError as e:
            missing.append(f"{what} {conv}: {e}")
            continue
        o = tj.ksz_outer_sums(k, cfg['r_min'])
        out[f'tau|{conv}'] = _vec(o['sums'], o['cov_jk'], o['cov_boot'], len(k['jk_patch_ids']),
                                  int(k['meta'].get('n_boot') or (k['meta'].get('config') or {}).get('n_boot') or 0)
                                  or None, kf['sums'][0], kf['err_jk'][0], 'tau', p, o['stat'].samples)
    return out


def _read_lensing_table(path: str) -> Dict:
    from astropy.io import fits
    with fits.open(path) as h:
        t = h[1].data
        hdr = dict(h[1].header)
        out = {'ds': np.asarray(t['ds'], float), 'cov': np.asarray(t['cov'], float),
               'rp': np.asarray(t['rp'], float), 'path': os.path.realpath(path), 'header': hdr}
        if 'ds_jk' in t.columns.names:
            out['ds_jk'] = np.asarray(t['ds_jk'], float)
    return out


def lensing_versions(cfg: Dict, binning: str) -> List[Dict]:
    """The configured lensing tables of a binning, in order of preference: [{label, path, population}]."""
    t = cfg['lensing']['tables'].get(binning)
    if t is None:
        return []
    if isinstance(t, str):
        return [{'label': 'default', 'path': t, 'population': ''}]
    return list(t)


def lensing_vectors(cfg: Dict, sample: str, binning: str, missing: List[str], checks: List[Dict]) -> Dict[str, Dict]:
    """lensing v2.1 Delta Sigma per mass bin from the first configured table version whose tables all exist:
    'lensing' (sum over the outer bins) and 'lensing_bin<r>' (each outer bin); every further existing version as
    'lensing[<label>]' (sums only). Raw jackknife covariances (the Hartlap factor is applied at the fit) across the
    mass bins: the joint jackknife covariance where it exists (cross_cov True), else block diagonal (independent
    mass bins, cross_cov False)."""
    lcat = cfg['lensing']['lens_cat'].get(sample)
    what = f"{sample}/{binning}: lensing"
    vers = lensing_versions(cfg, binning)
    if lcat is None or not vers:
        missing.append(f"{what}: no lensing configured")
        return {}
    out, primary = {}, True
    for ver in vers:
        v = _lensing_version(cfg, sample, binning, lcat, ver, missing, checks, per_bin=primary)
        if v is None:
            continue
        if primary:
            out.update(v)
            primary = False
        else:
            out[f"lensing[{ver['label']}]"] = v['lensing']
    return out


def _lensing_version(cfg, sample, binning, lcat, ver, missing, checks, per_bin) -> Optional[Dict[str, Dict]]:
    lc = cfg['lensing']
    what = f"{sample}/{binning}: lensing {ver['label']}"
    b = cfg['binnings'][binning]
    paths = [fmt(cfg, ver['path'], lcat=lcat, sel=sel, k=k, mlabel=sel.replace('mstar-bin', 'mbin'))
             for k, sel in enumerate(b['selections'])]
    absent = [p for p in paths if not os.path.isfile(p)]
    if absent:
        missing.append(f"{what}: {len(absent)} of {len(paths)} tables missing ({absent[0]} ...)")
        return None
    tabs = [_read_lensing_table(p) for p in paths]
    nbin = len(tabs[0]['ds'])
    io = HC.outer_bins(np.asarray(lc['R_arcmin'], float), cfg['r_min'])
    if any(len(t['ds']) != nbin for t in tabs) or nbin != len(lc['R_arcmin']):
        raise ValueError(f"{what}: tables with {[len(t['ds']) for t in tabs]} rows, the radial grid has "
                         f"{len(lc['R_arcmin'])}")
    K = len(tabs)
    joint, note = None, ''
    jp = fmt(cfg, lc['joint_cov'][binning], lcat=lcat) if (lc.get('joint_cov') or {}).get(binning) else None
    n_jk = int(lc.get('n_jk', 100))
    has_jk = all('ds_jk' in t for t in tabs)
    ck = {'check': 'lensing joint covariance from ds_jk', 'sample': sample, 'binning': f'{binning} {ver["label"]}',
          'tolerance': 1e-8}
    if jp and os.path.isfile(jp):
        from astropy.io import fits
        with fits.open(jp) as h:
            joint = np.asarray(h[0].data, float)
            n_jk = int(h[0].header.get('JK_NFLD', n_jk))
        if joint.shape != (K * nbin, K * nbin):
            raise ValueError(f"{jp}: shape {joint.shape}, expected {(K * nbin,) * 2}")
        note = f'joint jackknife covariance {os.path.basename(jp)}'
        if has_jk:
            smp = np.concatenate([t['ds_jk'].T for t in tabs], axis=1)
            dev = float(np.max(np.abs(tj.jackknife_covariance(smp) - joint)) / np.max(np.abs(np.diag(joint))))
            checks.append({**ck, 'value': dev, 'status': 'ok' if dev <= 1e-8 else 'FAIL', 'n_compared': 1,
                           'note': f'{jp} against the jackknife of the tables ds_jk (ds_nolm samples)'})
        else:
            checks.append({**ck, 'value': np.nan, 'status': 'SKIPPED', 'n_compared': 0,
                           'note': 'the tables have no ds_jk'})
    else:
        checks.append({**ck, 'value': np.nan, 'status': 'SKIPPED', 'n_compared': 0,
                       'note': 'no joint covariance file' + (f' ({jp} missing)' if jp else ' configured')})
        if jp and has_jk:
            joint = tj.jackknife_covariance(np.concatenate([t['ds_jk'].T for t in tabs], axis=1))
            n_jk = tabs[0]['ds_jk'].shape[1]
            note = 'joint covariance from the tables ds_jk (joint file missing)'
            missing.append(f"{what}: {jp} missing: covariance from the tables' ds_jk")
        elif jp:
            missing.append(f"{what}: {jp} missing and no ds_jk: independent mass bins assumed")
    cross = joint is not None
    for k, t in enumerate(tabs):
        if joint is not None:
            blk = joint[k * nbin:(k + 1) * nbin, k * nbin:(k + 1) * nbin]
            dev = float(np.max(np.abs(blk - t['cov'])) / np.max(np.abs(np.diag(t['cov']))))
            if dev > 1e-8:
                raise ValueError(f"{what}: the joint covariance's block {k} differs from {t['path']}'s cov ({dev:.2e})")
    if joint is None:
        joint = np.zeros((K * nbin, K * nbin))
        for k, t in enumerate(tabs):
            joint[k * nbin:(k + 1) * nbin, k * nbin:(k + 1) * nbin] = t['cov']
        note = ('no covariance across the mass bins: independent mass bins (block diagonal of the tables\' own '
                f'{n_jk}-field jackknife covariances; Hartlap factor of the {K}-vector applied as for a joint one)')
    fp = fmt(cfg, lc['full'], lcat=lcat)
    full_ds, full_cov = (np.nan * np.ones(nbin), np.nan * np.ones((nbin, nbin)))
    if os.path.isfile(fp):
        tf = _read_lensing_table(fp)
        full_ds, full_cov = tf['ds'], tf['cov']
    else:
        missing.append(f"{what}: full-sample table {fp} missing: c/full not given")
    hdr = {}
    for t, sel in zip(tabs, b['selections']):
        h = t['header']
        mp = {k_: h[k_] for k_ in h if str(k_).startswith(('MP_', 'SM_NL'))}
        hdr[sel] = mp
        ms = os.path.join(os.path.dirname(t['path']), f'mass_stats_{lcat}.yaml')
        if os.path.isfile(ms):
            with open(ms) as f:
                st = yaml.safe_load(f) or {}
            mp.update({'n_selected': st.get('n_selected'), 'drop_zero_mass': (st.get('mass_config') or {}).get(
                'drop_zero_mass'), 'logm_min': st.get('logm_min')})
        checks.append({'check': 'lensing table header', 'sample': sample, 'binning': f'{binning} {ver["label"]}',
                       'value': sel, 'tolerance': '', 'status': 'info', 'n_compared': 0,
                       'note': json.dumps(mp, default=str)})
    meta = {'version': ver['label'], 'population': ver.get('population', ''), 'cross_cov': cross,
            'header': json.dumps(hdr, default=str)}
    A = np.zeros((K, K * nbin))
    for k in range(K):
        A[k, k * nbin + io] = 1.
    x = np.array([t['ds'][io].sum() for t in tabs])
    out = {'lensing': {**_vec(x, A @ joint @ A.T, None, n_jk, None, full_ds[io].sum(),
                              np.sqrt(full_cov[np.ix_(io, io)].sum()), 'Msun/pc^2', ';'.join(paths), note=note), **meta}}
    if per_bin:
        for r in io:
            Ar = np.zeros((K, K * nbin))
            Ar[np.arange(K), np.arange(K) * nbin + r] = 1.
            out[f'lensing_bin{r}'] = {**_vec([t['ds'][r] for t in tabs], Ar @ joint @ Ar.T, None, n_jk, None,
                                             full_ds[r], np.sqrt(full_cov[r, r]), 'Msun/pc^2', ';'.join(paths),
                                             note=note), **meta, 'R0': float(lc['R_arcmin'][r])}
    return out


##################################################################################
# Simulations

SIM_EXTRA = ('ds', 'ds_boot', 'ds_sum', 'ds_sum_boot', 'sum_weights')
_SIM_CACHE: Dict[str, Optional[Dict]] = {}


def load_sims(cfg: Dict, target: str, missing: List[str]) -> Optional[Dict]:
    """The hole-restack summary of a target (tsz_hole_compare.load_sim_summary) with the lensing keys."""
    if target in _SIM_CACHE:
        return _SIM_CACHE[target]
    sdir = HC.sim_summary_dir(cfg['_hc'], cfg.get('sim_summary_dir'))
    sim = HC.load_sim_summary(cfg['_hc'], target, sdir, missing)
    if sim is not None:
        with np.load(os.path.join(sdir, f'summary_{target}.npz'), allow_pickle=False) as f:
            for k in SIM_EXTRA:
                if k in f.files:
                    sim[k] = f[k]
        sim['sdir'] = sdir
        sim['mass_bins_valid'] = {}
        sc = os.path.join(sdir, f'summary_{target}_sums.csv')
        if os.path.isfile(sc):
            for r in read_csv(sc):
                if 'mass_bins_valid' in r:
                    sim['mass_bins_valid'][(r['sim'], r['variant'])] = str(r['mass_bins_valid']).strip()
        if not np.isclose(float(sim['sum_mask_R0_min']), float(cfg['r_min'])):
            raise ValueError(f"{sim['path']}: sums start at {float(sim['sum_mask_R0_min'])}', the fits at {cfg['r_min']}'")
    _SIM_CACHE[target] = sim
    return sim


def sim_groups(sim: Dict, groups: Sequence[str]) -> Optional[List[int]]:
    return [sim['groups'].index(gr) for gr in groups] if all(gr in sim['groups'] for gr in groups) else None


def sim_sums(sim: Dict, i: int, iv: int, igs: List[int], q: str, jf: Optional[int]) -> Dict:
    """Simulated sums over the outer bins per mass bin and their bootstrap covariance across the mass bins."""
    if q == 'ds':
        v = np.asarray(sim['ds_sum'][i, iv][igs], float)
        B = np.asarray(sim['ds_sum_boot'][i, iv][igs], float).T                   # (1000, K)
    else:
        v = np.asarray(sim[f'{q}_sum'][i, iv][igs][:, jf], float)
        B = np.asarray(sim[f'{q}_sum_boot'][i, iv][igs][:, :, jf], float).T       # (1000, K)
    C, nb = cov_from_samples(B)
    return {'m': v, 'C': C, 'n_boot_used': nb}


def sim_bins(sim: Dict, i: int, iv: int, igs: List[int], q: str, jf: Optional[int], io: np.ndarray) -> Dict:
    """Simulated per-bin values (nR, K) r-major and the bootstrap covariance of the flattened (nR K) vector."""
    if q == 'ds':
        v = np.asarray(sim['ds'][i, iv][igs][:, io], float)                       # (K, nR)
        B = np.asarray(sim['ds_boot'][i, iv][igs][..., io], float)                # (K, 1000, nR)
    else:
        v = np.asarray(sim[q][i, iv][igs][:, jf][:, io], float)
        B = np.asarray(sim[f'{q}_boot'][i, iv][igs][:, :, jf][..., io], float)
    B = np.transpose(B, (1, 2, 0)).reshape(B.shape[1], -1)                        # (1000, nR K) r-major
    C, nb = cov_from_samples(B)
    return {'M': v.T, 'C': C, 'n_boot_used': nb}


def sim_side_rows(cfg: Dict, target: str, sim: Dict) -> List[Dict]:
    """Per simulation, variant, group and filter: the simulated y, tau and (v2 filter) Delta Sigma sums over the
    outer bins with their bootstrap standard deviations (no data needed)."""
    rows = []
    fl = {f['sim']: f['name'] for f in cfg['filters']}
    for i, lab in enumerate(sim['sims']):
        for iv, v in enumerate(sim['variants']):
            cal = HC.calibrated_flag(sim, lab, v)
            for ig, gr in enumerate(sim['groups']):
                n = int(sim['n'][i, iv, ig])
                if n < 2:
                    continue
                for jf, fs in enumerate(sim['filters']):
                    row = {'target': target, 'sim': lab, 'variant': v, 'group': gr, 'filter': fl.get(fs, fs), 'n': n,
                           'calibrated': cal}
                    for q in ('y', 'tau'):
                        row[f'{q}_sum'] = float(sim[f'{q}_sum'][i, iv, ig, jf])
                        row[f'{q}_sum_err'] = HC.std_finite(sim[f'{q}_sum_boot'][i, iv, ig, :, jf])
                    if fs == 'v2' and 'ds_sum' in sim:
                        row['ds_sum'] = float(sim['ds_sum'][i, iv, ig])
                        row['ds_sum_err'] = HC.std_finite(sim['ds_sum_boot'][i, iv, ig])
                    rows.append(row)
    return rows


##################################################################################
# One unit: a sample and a filter

def _fit_cols(prefix: str, fs: Dict, full: float, hartlap: float = np.nan) -> Dict:
    out = {f'{prefix}_hartlap': hartlap, f'{prefix}_cond_data': fs['cond_data'], f'{prefix}_cond_eff': fs['cond_eff']}
    ok = np.isfinite(full) and full > 0
    for k in MODELS:
        f = fs[k]
        out[f'{prefix}_{k}_alpha'] = f['alpha']
        out[f'{prefix}_{k}_alpha_err'] = f['alpha_err']
        if k == 'M1':
            out.update({f'{prefix}_M1_c': f['c'], f'{prefix}_M1_c_err': f['c_err'],
                        f'{prefix}_M1_c_over_full': f['c'] / full if ok else np.nan,
                        f'{prefix}_M1_c_over_full_err': f['c_err'] / full if ok else np.nan,
                        f'{prefix}_M1_corr_alpha_c': f['corr']})
        if k == 'M2':
            out.update({f'{prefix}_M2_gamma': f['gamma'], f'{prefix}_M2_gamma_err': f['gamma_err'],
                        f'{prefix}_M2_sim_piv': f['m_piv']})
        out.update({f'{prefix}_{k}_chi2': f['chi2'], f'{prefix}_{k}_dof': f['dof'], f'{prefix}_{k}_pte': f['pte']})
    for a, b in (('M0', 'M1'), ('M0', 'M2'), ('M1', 'M2')):
        out[f'{prefix}_dchi2_{a}_{b}'] = fs[f'dchi2_{a}_{b}']
    out[f'{prefix}_flag'] = '; '.join(f"{k}: {fs[k]['flag']}" for k in MODELS if fs[k]['flag'])
    return out


def unit_run(cfg: Dict, sample: str, fname: str, binnings: Sequence[str], sims_sel: Optional[Sequence[str]]) -> Dict:
    """Every fit of one sample and filter (all binnings, simulations, variants and tracers)."""
    missing: List[str] = []
    checks: List[Dict] = []
    T = {k: [] for k in ('fits', 'bands', 'radial', 'radial_shape', 'lensing_bins', 'summary', 'l1')}
    filt = next(f for f in cfg['filters'] if f['name'] == fname)
    hc = cfg['_hc']
    target = hc['sims']['sample_target'].get(sample)
    sim = load_sims(cfg, target, missing) if target else None
    if target is None:
        missing.append(f"{sample}: no simulation target")
    gmax = float(cfg['models'].get('gamma_max', 10.))
    cmax = float(cfg['cond_max'])
    crit = cfg['verdicts']
    ctx = HC.sed_context(hc)
    six = HC.six_band_params(hc, sample)
    a_tsz, _ = tsz_sed.band_coefficients(ctx['bands'], 1., ctx['free_td'], ctx['const'], ctx['conv'], ctx['nu_ref'])
    g_dust = None if six is None else tsz_sed.band_coefficients(ctx['bands'], six[0], six[1], ctx['const'],
                                                                ctx['conv'], ctx['nu_ref'])[1]
    for binning in binnings:
        bc = cfg['binnings'][binning]
        g = load_group(cfg, sample, filt, binning, missing)
        data = {}
        if g is not None:
            data.update(tsz_vectors(cfg, g, sample, binning, ctx, six, missing, T['l1'], fname))
        data.update(tau_vectors(cfg, sample, filt, binning, missing))
        if is_v2(filt):
            data.update(lensing_vectors(cfg, sample, binning, missing, checks))
        if sim is None:
            continue
        jf = sim['filters'].index(filt['sim']) if filt['sim'] in sim['filters'] else None
        if jf is None:
            missing.append(f"simulations {target}: filter {filt['sim']} absent")
            continue
        igs = sim_groups(sim, bc['sim_groups'])
        if igs is None:
            missing.append(f"simulations {target}: groups {bc['sim_groups']} absent")
            continue
        io = HC.outer_bins(sim['R_arcmin'], cfg['r_min'])
        if is_v2(filt) and not np.allclose(cfg['lensing']['R_arcmin'], sim['R_arcmin'], rtol=1e-9):
            raise ValueError(f"lensing.R_arcmin {cfg['lensing']['R_arcmin']} != the summary's {sim['R_arcmin']}")
        flags = HC.LensingFlags(hc, sim['sdir'])
        for i, lab in enumerate(sim['sims']):
            if sims_sel and not any(lab.startswith(p) for p in sims_sel):
                continue
            srows = []
            for vname, short in HC.sample_variants(sim, sample, HC.target_samples(hc, target)):
                if cfg.get('variants') not in (None, 'all') and short not in cfg['variants']:
                    continue
                iv = sim['variants'].index(vname)
                if sim.get('mass_bins_valid', {}).get((lab, vname)) in ('False', 'false', '0'):
                    missing.append(f"simulations {target} {lab} {vname}: mass_bins_valid false: no mass-bin fits")
                    continue
                ns = [int(sim['n'][i, iv, ig]) for ig in igs]
                if min(ns) < 2:
                    missing.append(f"simulations {target} {lab} {vname} {binning}: mass bins absent (n {ns})")
                    continue
                meta = {'sample': sample, 'filter': fname, 'binning': binning, 'target': target, 'sim': lab,
                        'sim_family': Q.sim_family(lab), 'variant': short, 'sim_variant': vname,
                        'calibrated': HC.calibrated_flag(sim, lab, vname),
                        **flags.get(sample, target, lab, short)}
                res = {}
                for tr, dv in data.items():
                    if tr.startswith('radial:') or tr == 'bands' or tr.startswith('lensing_bin'):
                        continue
                    q = 'tau' if tr.startswith('tau') else ('ds' if tr.startswith('lensing') else 'y')
                    ss = sim_sums(sim, i, iv, igs, q, jf)
                    row = {**meta, 'tracer': tr, 'unit': dv['unit'], 'sim_quantity': q,
                           'beam_flag': beam_flag(hc, fname, tr), 'n_sim_boot_used': ss['n_boot_used']}
                    K = len(ss['m'])
                    for k in range(K):
                        row.update({f'data_k{k}': dv['x'][k], f'data_err_jk_k{k}': np.sqrt(dv['C']['jk'][k, k]),
                                    f'sim_k{k}': ss['m'][k], f'sim_err_k{k}': np.sqrt(ss['C'][k, k])})
                    row.update(full=dv['full'], full_err=dv['full_err'], data_note=dv['note'])
                    if tr.startswith('lensing'):
                        row.update(lensing_version=dv.get('version', ''), lensing_population=dv.get('population', ''),
                                   lensing_cross_cov=str(dv.get('cross_cov', '')), lensing_header=dv.get('header', ''))
                    if tr.startswith('T:'):
                        b = tr[2:]
                        row['a_tsz_uK_per_y'] = float(a_tsz[list(tsz_sed.BANDS).index(b)])
                    fits_ = {}
                    for ck in COV_KINDS:
                        C, h, why = hartlap_cov(dv['C'][ck], dv['n'][ck], K, ck)
                        if C is None:
                            row[f'{ck}_flag'] = why
                            continue
                        fs = fit_sums(dv['x'], ss['m'], C, ss['C'], gmax, cmax)
                        fits_[ck] = fs
                        row.update(_fit_cols(ck, fs, dv['full'], h))
                        if tr.startswith('T:'):
                            row[f'{ck}_M1_A_over_a'] = fs['M1']['alpha'] / row['a_tsz_uK_per_y']
                    res[tr] = (row, fits_, dv)
                    T['fits'].append(row)
                # the three bands jointly, and the offsets' decomposition
                if 'bands' in data:
                    T['bands'].append(bands_row(meta, data['bands'], sim_sums(sim, i, iv, igs, 'y', jf), a_tsz,
                                                g_dust, six, cmax, res.get('L1six'), beam_flag(hc, fname, 'bands')))
                # per radius, y maps
                for mp in ymaps(cfg):
                    if f'radial:{mp}' in data:
                        if not np.allclose(data[f'radial:{mp}']['radii'], sim['R_arcmin'][io], rtol=1e-6):
                            raise ValueError(f"{sample}/{fname}/{binning}: data outer radii "
                                             f"{data[f'radial:{mp}']['radii']} != simulated {sim['R_arcmin'][io]}")
                        sb = sim_bins(sim, i, iv, igs, 'y', jf, io)
                        rr, sh = radial_rows(cfg, meta, mp, data[f'radial:{mp}'], sb, cmax)
                        T['radial'] += rr
                        T['radial_shape'] += sh
                # lensing per bin
                for tr, dv in data.items():
                    if tr.startswith('lensing_bin'):
                        r = int(tr[len('lensing_bin'):])
                        sb = sim_bins(sim, i, iv, igs, 'ds', None, np.array([r]))
                        C, h, why = hartlap_cov(dv['C']['jk'], dv['n']['jk'], len(dv['x']), 'jk')
                        if C is None:
                            continue
                        fs = fit_sums(dv['x'], sb['M'][0], C, sb['C'], gmax, cmax)
                        T['lensing_bins'].append({**meta, 'R0': dv['R0'], 'lensing_version': dv.get('version', ''),
                                                  'lensing_cross_cov': str(dv.get('cross_cov', '')),
                                                  **{f'data_k{k}': x for k, x in enumerate(dv['x'])},
                                                  **{f'sim_k{k}': x for k, x in enumerate(sb['M'][0])},
                                                  'full': dv['full'], **_fit_cols('jk', fs, dv['full'], h)})
                srows.append(summary_row(cfg, meta, res, T['bands'][-1] if 'bands' in data else None, crit))
            centrals_verdicts(srows, crit)
            T['summary'] += srows
    return {'tables': T, 'missing': missing, 'checks': checks}


def beam_flag(hc: Dict, fname: str, tracer: str) -> str:
    """The beam caveat on the three-band routes and the single bands of a central-hole v2 filter."""
    if not TS.is_hole_filter(fname):
        return ''
    if tracer.startswith('L1') or tracer.startswith('T:') or tracer == 'bands':
        return str(hc.get('beam_caveat', '')).strip()
    return ''


def bands_row(meta: Dict, dv: Dict, ss: Dict, a: np.ndarray, g: Optional[np.ndarray], six, cmax: float,
              l1six, bflag: str = '') -> Dict:
    """T_b,k = a_b alpha y_sim,k - c_b (three bands jointly, one alpha) with the jackknife (and bootstrap)
    covariance, and the decomposition c_b = a_b c_y - g_b D."""
    K = len(ss['m'])
    P = np.kron(np.asarray(a)[:, None], np.eye(K))                 # (3 K, K): band-major
    X = np.kron(np.eye(3), np.ones((K, 1)))                         # (3 K, 3)
    row = {**meta, 'tracer': 'bands', 'beam_flag': bflag,
           'a_f090': a[0], 'a_f150': a[1], 'a_f220': a[2],
           'g_f090': np.nan if g is None else g[0], 'g_f150': np.nan if g is None else g[1],
           'g_f220': np.nan if g is None else g[2], 'six_beta': np.nan if six is None else six[0],
           'six_T_d_obs': np.nan if six is None else six[1],
           'full_f090': dv['full_bands'][0], 'full_f150': dv['full_bands'][1], 'full_f220': dv['full_bands'][2],
           'full_f220_err': dv['full_bands_err'][2]}
    for ck in COV_KINDS:
        C, h, why = hartlap_cov(dv['C'][ck], dv['n'][ck], 3 * K, ck)
        if C is None:
            row[f'{ck}_flag'] = why
            continue
        f = fit_linear_effvar(dv['x'], P, ss['m'], X, C, ss['C'], cmax)
        row.update({f'{ck}_hartlap': h, f'{ck}_alpha': f['alpha'], f'{ck}_alpha_err': f['alpha_err'],
                    f'{ck}_chi2': f['chi2'], f'{ck}_dof': f['dof'], f'{ck}_pte': f['pte'],
                    f'{ck}_cond_data': f['cond_data'], f'{ck}_cond_eff': f['cond_eff'], f'{ck}_flag': f['flag'],
                    f'{ck}_converged': str(bool(f['converged']))})
        for bi, b in enumerate(tsz_sed.BANDS):
            row[f'{ck}_c_{b}'] = f['c'][bi]
            row[f'{ck}_c_{b}_err'] = f['c_err'][bi]
        if g is None or not np.all(np.isfinite(f['cov'])):
            continue
        dec = decompose_offsets(f['c'], f['cov'][1:, 1:], a, g)
        row.update({f'{ck}_dec_{k}': v for k, v in dec.items()})
        full_y = np.nan if l1six is None else l1six[0]['full']
        row[f'{ck}_dec_c_y_over_full_L1six'] = dec['c_y'] / full_y if np.isfinite(full_y) and full_y > 0 else np.nan
        row[f'{ck}_dec_D_over_full_f220'] = dec['D'] / row['full_f220'] if row['full_f220'] > 0 else np.nan
    return row


def radial_rows(cfg: Dict, meta: Dict, mp: str, dv: Dict, sb: Dict, cmax: float) -> Tuple[List[Dict], List[Dict]]:
    """Per radius: one alpha and a free c(R) per outer bin (refused above cond_max), and per radial range; the
    shape test against a constant and 1/R0^2."""
    R0 = dv['radii']
    rows, shapes = [], []
    ranges = cfg['radial']['ranges']
    Tr = np.array([[(lo - 1e-6 <= r <= hi + 1e-6) for r in R0] for lo, hi in ranges], float)
    for grouping, Tm in (('bins', None), ('ranges', Tr)):
        nG = len(R0) if Tm is None else Tm.shape[0]
        for ck in COV_KINDS:
            C, h, why = hartlap_cov(dv['C'][ck], dv['n'][ck], nG * dv['x'].shape[1], ck)
            if C is None:
                shapes.append({**meta, 'map': mp, 'grouping': grouping, 'cov': ck, 'flag': why})
                continue
            t = radial_fits(dv['x'], sb['M'], C, sb['C'], R0, Tm, cmax)
            fr = t['free']
            labels = [f'{r:g}' for r in R0] if Tm is None else [f'{lo:g}-{hi:g}' for lo, hi in ranges]
            fullg = (dv['full'] if Tm is None else Tm @ dv['full'])
            for j, lb in enumerate(labels):
                ok = fullg[j] > 0
                rows.append({**meta, 'map': mp, 'grouping': grouping, 'cov': ck, 'R0': lb, 'alpha': fr['alpha'],
                             'alpha_err': fr['alpha_err'], 'c': fr['c'][j], 'c_err': fr['c_err'][j], 'full': fullg[j],
                             'c_over_full': fr['c'][j] / fullg[j] if ok else np.nan,
                             'c_over_full_err': fr['c_err'][j] / fullg[j] if ok else np.nan,
                             'hartlap': h, 'cond_data': fr['cond_data'], 'flag': fr['flag']})
            shapes.append({**meta, 'map': mp, 'grouping': grouping, 'cov': ck, 'n_groups': t['nG'], 'hartlap': h,
                           'n_points': t['n_points'], 'n_patch': dv['n'][ck], 'cond_data': fr['cond_data'],
                           'cond_eff': fr['cond_eff'], 'free_alpha': fr['alpha'], 'free_alpha_err': fr['alpha_err'],
                           'free_chi2': fr['chi2'], 'free_dof': fr['dof'], 'free_pte': fr['pte'],
                           'const_alpha': t['const']['alpha'], 'const_c': t['const']['c'][0],
                           'const_c_err': t['const']['c_err'][0], 'const_chi2': t['const']['chi2'],
                           'dchi2_const': t['dchi2_const'], 'pte_const': t['pte_const'],
                           'invR2_alpha': t['invR2']['alpha'], 'invR2_b': t['invR2']['c'][0],
                           'invR2_b_err': t['invR2']['c_err'][0], 'invR2_chi2': t['invR2']['chi2'],
                           'dchi2_invR2': t['dchi2_invR2'], 'pte_invR2': t['pte_invR2'],
                           'flag': '; '.join(x for x in (fr['flag'], t['const']['flag'], t['invR2']['flag']) if x)})
    return rows, shapes


def summary_row(cfg: Dict, meta: Dict, res: Dict, brow: Optional[Dict], crit: Dict) -> Dict:
    """One row per (simulation, variant): alpha and c/full per tracer (M1, the jackknife covariance), Delta chi2,
    the band decomposition and the verdict columns (README). A verdict whose fits carry a flag or did not converge
    is FLAGGED, the flags in `<tracer>_fit_flags` / `bands_fit_flags`."""
    ck = crit.get('cov', 'jk')
    row = {k: meta[k] for k in ('sample', 'filter', 'binning', 'sim', 'sim_family', 'variant', 'sim_variant',
                                'calibrated', 'lensing_consistent', 'hod_calibrated')}
    tracers = [f'y:{m}' for m in ymaps(cfg)] + ['L1six', 'L1free_outer6'] + \
              [f'tau|{c}' for c in cfg['ksz']['conventions']] + ['lensing']
    for tr in tracers:
        r = res.get(tr)
        lab = tr.replace('y:', 'y_').replace('|', '_').replace('nilc-cib_b1.6_T24.0', 'cib').replace('nilc-fid', 'fid')
        if r is None or ck not in r[1]:
            row[f'{lab}_offset'] = row[f'{lab}_trend'] = 'not computed'
            continue
        fs = r[1][ck]
        full = r[2]['full']
        ok = np.isfinite(full) and full > 0
        iss_c = fit_issues(('M1', fs['M1']))
        iss_t = fit_issues(('M1', fs['M1']), ('M2', fs['M2']))
        off = FLAGGED if iss_c else snr_verdict(fs['M1']['c'], fs['M1']['c_err'], crit)
        if tr == 'lensing' and not r[2].get('cross_cov', True):
            off = 'undetermined (no cross-bin covariance)'
        row.update({f'{lab}_alpha': fs['M1']['alpha'], f'{lab}_alpha_err': fs['M1']['alpha_err'],
                    f'{lab}_c': fs['M1']['c'], f'{lab}_c_err': fs['M1']['c_err'],
                    f'{lab}_c_over_full': fs['M1']['c'] / full if ok else np.nan,
                    f'{lab}_c_over_full_err': fs['M1']['c_err'] / full if ok else np.nan,
                    f'{lab}_dchi2_M0_M1': fs['dchi2_M0_M1'], f'{lab}_dchi2_M1_M2': fs['dchi2_M1_M2'],
                    f'{lab}_offset': off, f'{lab}_trend': FLAGGED if iss_t else trend_verdict(fs['dchi2_M1_M2'], crit),
                    f'{lab}_fit_flags': iss_t})
        if tr == 'lensing':
            row.update(lensing_version=r[2].get('version', ''), lensing_population=r[2].get('population', ''))
    if brow is not None and f'{ck}_dec_c_y' in brow:
        row.update({'bands_alpha': brow[f'{ck}_alpha'], 'bands_alpha_err': brow[f'{ck}_alpha_err'],
                    'bands_c_y': brow[f'{ck}_dec_c_y'], 'bands_c_y_err': brow[f'{ck}_dec_c_y_err'],
                    'bands_c_y_over_full_L1six': brow[f'{ck}_dec_c_y_over_full_L1six'],
                    'bands_D_uK': brow[f'{ck}_dec_D'], 'bands_D_err_uK': brow[f'{ck}_dec_D_err'],
                    'bands_D_over_full_f220': brow[f'{ck}_dec_D_over_full_f220'],
                    'bands_dec_chi2': brow[f'{ck}_dec_chi2'], 'bands_dchi2_tsz_only': brow[f'{ck}_dec_dchi2_tsz_only'],
                    'bands_dchi2_dust_only': brow[f'{ck}_dec_dchi2_dust_only'],
                    'bands_pte_offsets_zero': brow[f'{ck}_dec_pte_zero']})
        bf = fit_issues(('bands', {'flag': brow.get(f'{ck}_flag', ''),
                                   'converged': brow.get(f'{ck}_converged') == 'True'}))
        row['bands_fit_flags'] = bf
        row['offset_spectrum'] = FLAGGED if bf else spectrum_verdict(
            {k[len(ck) + 5:]: v for k, v in brow.items() if k.startswith(f'{ck}_dec_')}, crit)
    else:
        row['offset_spectrum'] = 'not computed'
    # verdicts
    row['offset_in_y'] = combine_map_verdicts([row.get('y_fid_offset'), row.get('y_cib_offset')])
    row['offset_in_y_L1six'] = row.get('L1six_offset', 'not computed')
    row['offset_differs_between_y_maps'], row['offset_y_maps_nsigma'] = map_difference(cfg, res, ck, crit)
    for c in cfg['ksz']['conventions']:
        row[f'offset_in_tau_{c}'] = row.get(f'tau_{c}_offset', 'not computed')
    row['offset_in_lensing'] = row.get('lensing_offset', 'not computed')
    row['trend_y_fid'] = row.get('y_fid_trend', 'not computed')
    row['offset_shrinks_for_centrals'] = ''
    return row


def map_difference(cfg: Dict, res: Dict, ck: str, crit: Dict) -> Tuple[str, float]:
    """c(nilc-fid) - c(nilc-cib) over its jackknife error. Linearised: c is taken as linear in the data with the
    fixed weights of the generalised least squares at C_eff(alpha_M1) (c_weights); the two maps' sums share the
    patches, so the difference's samples give its error (the simulation error, common to both, is left out)."""
    ms = ymaps(cfg)
    a, b = res.get(f'y:{ms[0]}'), res.get(f'y:{ms[1]}')
    if a is None or b is None or ck not in a[1] or ck not in b[1]:
        return 'not computed', np.nan
    if fit_issues(('M1 fid', a[1][ck]['M1']), ('M1 cib', b[1][ck]['M1'])):
        return FLAGGED, np.nan
    wa, wb = a[1][ck]['c_weights'], b[1][ck]['c_weights']
    sa, sb = a[2]['samples'], b[2]['samples']
    if wa is None or wb is None or sa is None or sb is None:
        return 'not computed', np.nan
    diff = a[1][ck]['M1']['c'] - b[1][ck]['M1']['c']
    err = float(np.sqrt(tj.jackknife_covariance((sa @ wa - sb @ wb)[:, None])[0, 0]))
    ns = diff / err if err > 0 else np.nan
    return nsigma_verdict(diff, err, crit['nsigma_maps'], 'yes', 'yes'), ns


def centrals_verdicts(srows: List[Dict], crit: Dict) -> None:
    """On the rows of the centrals-like variants: c/full of y on nilc-fid against that of its reference variant
    (crit['centrals_pairs']), 'yes' if it is lower by >= nsigma_centrals (errors in quadrature: approximate, the
    two fits share the data), 'grows' if higher, 'no' otherwise; 'undetermined (reference variant absent)' and
    FLAGGED (either fit flagged) where it cannot be formed."""
    by = {r['variant']: r for r in srows}
    for cv, ref in crit['centrals_pairs'].items():
        rc, rr = by.get(cv), by.get(ref)
        if rc is None:
            continue
        rc['centrals_reference_variant'] = ref
        if rr is None:
            rc['offset_shrinks_for_centrals'] = 'undetermined (reference variant absent)'
            continue
        if FLAGGED in (rc.get('y_fid_offset'), rr.get('y_fid_offset')):
            rc['offset_shrinks_for_centrals'] = FLAGGED
            continue
        dd = rr.get('y_fid_c_over_full', np.nan) - rc.get('y_fid_c_over_full', np.nan)
        ee = float(np.hypot(rr.get('y_fid_c_over_full_err', np.nan), rc.get('y_fid_c_over_full_err', np.nan)))
        rc['offset_shrinks_for_centrals'] = nsigma_verdict(dd, ee, crit['nsigma_centrals'], 'yes', 'grows')
        rc['centrals_dc_over_full'] = -dd
        rc['centrals_dc_over_full_err'] = ee


##################################################################################
# Checks

def read_csv(path: str) -> List[Dict[str, str]]:
    with open(path) as f:
        return list(csv.DictReader(ln for ln in f if not ln.startswith('#')))


def check_quick_machinery(cfg: Dict) -> List[Dict]:
    """The full mode's diagonal-error path on the quick fit's own inputs (sums.csv: data_k, data_err_k, sim_k)
    reproduces the quick fit's diag_ columns (to the 6 significant figures of the table)."""
    qc = cfg['quick_check']
    p = os.path.join(fmt(cfg, qc['quick_dir']), 'sums.csv')
    if not os.path.isfile(p):
        return [{'check': 'quick machinery', 'sample': qc['sample'], 'binning': 'thirds', 'value': np.nan,
                 'tolerance': '', 'status': 'SKIPPED', 'n_compared': 0, 'note': f'{p} missing'}]
    rows = [r for r in read_csv(p) if r['tracer'] == 'y' and r['sample'] == qc['sample']]
    worst, n = 0., 0
    for r in rows:
        d = np.array([float(r[f'data_k{k}']) for k in range(3)])
        e = np.array([float(r[f'data_err_k{k}']) for k in range(3)])
        m = np.array([float(r[f'sim_k{k}']) for k in range(3)])
        f = diag_fit(d, e, m, float(r['full']))
        for q in ('alpha', 'alpha_err', 'c_over_full', 'c_over_full_err', 'chi2'):
            ref = float(r[f'diag_{q}'])
            scale = max(abs(ref), float(r['diag_alpha_err']) if q.startswith('alpha') else
                        float(r['diag_c_over_full_err']) if q.startswith('c_') else 1.)
            worst = max(worst, abs(f[q] - ref) / scale)
            n += 1
    tol = float(qc.get('machinery_tol', 1e-3))
    return [{'check': 'quick machinery', 'sample': qc['sample'], 'binning': 'thirds', 'value': worst, 'tolerance': tol,
             'status': ('SKIPPED' if not n else 'ok' if worst <= tol else 'FAIL'), 'n_compared': n,
             'note': f'{n} numbers of {len(rows)} quick rows (y, diag_ M1) refitted by the full mode from their own '
                     'inputs; value: max |diff| / max(|ref|, its error) (the table holds 6 significant figures)'}]


def diag_fit(d, e, m, full) -> Dict:
    """M1 with diagonal data errors and exact simulations (the quick fit's diag_ treatment)."""
    f = Q.fit_mass_model(d, m, e, 'M1')
    ok = full > 0
    return {'alpha': f['alpha'], 'alpha_err': f['alpha_err'], 'c': f['c'], 'c_err': f['c_err'],
            'c_over_full': f['c'] / full if ok else np.nan, 'c_over_full_err': f['c_err'] / full if ok else np.nan,
            'chi2': f['chi2']}


def check_quick_reproduction(cfg: Dict, missing: List[str]) -> Tuple[List[Dict], List[Dict]]:
    """With the thirds, diagonal errors and the v2 filter, the full mode against the quick fit (sample
    quick_check.sample): the joint files' data sums and the full sample's sum against sums.csv (ENFORCED, to the
    table's precision: the quick fit read the 100-patch stacks, the joint files have 200 patches, so only the central
    values must agree), the simulated sums against sums.csv (ENFORCED), and the diag_ M1 numbers against
    headline.csv and sums.csv (reported; the errors differ with the patches). SKIPPED when the joint files are
    absent."""
    qc = cfg['quick_check']
    s = qc['sample']
    qd = fmt(cfg, qc['quick_dir'])
    filt = next(f for f in cfg['filters'] if is_v2(f))
    chk, det = [], []
    miss: List[str] = []
    g = load_group(cfg, s, filt, 'thirds', miss)
    if g is None or not os.path.isfile(os.path.join(qd, 'sums.csv')):
        why = (miss[0] if miss else f"{qd}/sums.csv missing")
        print(f"[mass_differential full] quick reproduction SKIPPED: inputs missing ({why})")
        return [{'check': 'quick reproduction (sums)', 'sample': s, 'binning': 'thirds', 'value': np.nan,
                 'tolerance': '', 'status': 'SKIPPED', 'n_compared': 0, 'note': f'inputs missing: {why}'}], []
    sums = [r for r in read_csv(os.path.join(qd, 'sums.csv')) if r['sample'] == s and r['tracer'] == 'y']
    head = {(r['variant'], r['sim'], r['map']): r for r in read_csv(os.path.join(qd, 'headline.csv'))
            if r['sample'] == s and r['tracer'] == 'y'}
    rtol = float(qc.get('sum_rtol', 1e-5))
    sim = load_sims(cfg, cfg['_hc']['sims']['sample_target'][s], missing)
    worst_d = worst_s = 0.
    n_d = n_s = 0
    err_ratios = []
    for mp in ymaps(cfg):
        dv = tj.outer_sums(g, cfg['r_min'], cfg['binnings']['thirds']['selections'], [mp])
        d = dv['sums'][:, 0]
        b = tj.block(g, cfg['binnings']['thirds']['selections'], [mp], r_min=cfg['r_min'])
        e = np.sqrt(np.diag(b['cov_jk']).reshape(3, -1).sum(axis=1))
        full = float(tj.full_stat(g, [mp], cfg['r_min']).value[0])
        for r in [r for r in sums if r['map'] == mp]:
            qd_ = np.array([float(r[f'data_k{k}']) for k in range(3)])
            qe = np.array([float(r[f'data_err_k{k}']) for k in range(3)])
            dev = float(np.max(np.abs(d - qd_) / np.abs(qd_)))
            devf = abs(full - float(r['full'])) / abs(float(r['full']))
            worst_d = max(worst_d, dev, devf)
            n_d += 1
            err_ratios += list(e / qe)
            m = None
            if sim is not None and r['sim'] in sim['sims']:
                vn = r['sim_variant'] if r['sim_variant'] in sim['variants'] else None
                if vn is not None:
                    i, iv = sim['sims'].index(r['sim']), sim['variants'].index(vn)
                    igs = sim_groups(sim, cfg['binnings']['thirds']['sim_groups'])
                    m = np.asarray(sim['y_sum'][i, iv][igs][:, sim['filters'].index(filt['sim'])], float)
                    qm = np.array([float(r[f'sim_k{k}']) for k in range(3)])
                    worst_s = max(worst_s, float(np.max(np.abs(m - qm) / np.abs(qm))))
                    n_s += 1
            if m is None:
                continue
            f = diag_fit(d, e, m, full)
            h = head.get((r['variant'], r['sim'], mp))
            row = {'map': mp, 'variant': r['variant'], 'sim': r['sim'], 'data_rel_dev_max': dev,
                   'full_rel_dev': devf, 'data_err_ratio_k0': e[0] / qe[0], 'data_err_ratio_k1': e[1] / qe[1],
                   'data_err_ratio_k2': e[2] / qe[2]}
            for q in ('alpha', 'alpha_err', 'c_over_full', 'c_over_full_err', 'chi2'):
                row[f'full_{q}'] = f[q]
                row[f'quick_{q}'] = float(r[f'diag_{q}'])
                row[f'diff_{q}'] = f[q] - float(r[f'diag_{q}'])
            row['in_headline'] = str(h is not None)
            det.append(row)
    st = lambda n, w: 'SKIPPED' if not n else ('ok' if w <= rtol else 'FAIL')
    chk.append({'check': 'quick reproduction: data and full-sample sums', 'sample': s, 'binning': 'thirds',
                'value': worst_d if n_d else np.nan, 'tolerance': rtol, 'status': st(n_d, worst_d), 'n_compared': n_d,
                'note': 'max relative difference of the central values, joint files (200 patches) against sums.csv '
                        '(100-patch stacks)' + ('' if n_d else ': no quick row to compare')})
    chk.append({'check': 'quick reproduction: simulated sums', 'sample': s, 'binning': 'thirds',
                'value': worst_s if n_s else np.nan, 'tolerance': rtol, 'status': st(n_s, worst_s), 'n_compared': n_s,
                'note': 'hole-restack summary against the quick fit\'s simulated profiles (sums.csv)'
                        + ('' if n_s else ': no (sim, variant) of the quick rows in the summary')})
    chk.append({'check': 'quick reproduction: diagonal data errors (reported)', 'sample': s, 'binning': 'thirds',
                'value': (json.dumps({'min': round(float(np.min(err_ratios)), 4),
                                      'max': round(float(np.max(err_ratios)), 4)}) if err_ratios else np.nan),
                'tolerance': '', 'status': 'reported', 'n_compared': len(err_ratios),
                'note': 'ratio of the joint files\' quadrature-summed per-bin jackknife errors (200 patches) to the '
                        'quick fit\'s (100 patches): expected to differ'})
    tolq = cfg['quick_check'].get('fit_tol', {})
    hrows = [x for x in det if x['in_headline'] == 'True']
    worst = {q: max([abs(x[f'diff_{q}']) for x in hrows] or [np.nan]) for q in tolq}
    chk.append({'check': 'quick reproduction: diag_ M1 fits (headline rows)', 'sample': s, 'binning': 'thirds',
                'value': json.dumps({q: round(v, 5) for q, v in worst.items()}), 'tolerance': json.dumps(tolq),
                'status': ('reported: within' if all(worst[q] <= tolq[q] for q in tolq) else 'reported: outside')
                + ' the quick check tolerances', 'n_compared': len(hrows),
                'note': 'not enforced: the diagonal errors come from 200 jackknife patches here, 100 in the quick fit'})
    return chk, det


def check_lensing_conversion(cfg: Dict, missing: List[str]) -> Tuple[List[Dict], List[Dict]]:
    """The simulated thirds' Delta Sigma of the summary against the lensing fit's own (ds_third{k}), and the GLS
    amplitude data / simulation of the existing lensing fit (thirds_report) reproduced from the same data tables (the
    lensfit's dropneg thirds), the summary's Delta Sigma and its bootstrap covariance of the mean, Hartlap on the six
    outer bins: the unit chain (comoving Msun/pc^2 on both sides, no conversion) checked end to end."""
    lc = cfg['lensing']['conversion_check']
    chk, det = [], []
    if not lc.get('samples'):
        return [{'check': 'lensing conversion', 'sample': '', 'binning': 'thirds', 'value': np.nan, 'tolerance': '',
                 'status': 'SKIPPED', 'n_compared': 0, 'note': 'no sample configured'}], []
    for s in lc['samples']:
        t = cfg['_hc']['sims']['sample_target'][s]
        sim = load_sims(cfg, t, missing)
        for lab in lc['sims']:
            jp = fmt(cfg, lc['json'], sample=s, sim=lab)
            if sim is None or not os.path.isfile(jp) or lab not in sim['sims']:
                chk.append({'check': 'lensing conversion', 'sample': s, 'binning': 'thirds', 'value': np.nan,
                            'tolerance': '', 'status': 'SKIPPED', 'n_compared': 0,
                            'note': f'{lab}: {jp} or the simulation summary missing'})
                continue
            with open(jp) as f:
                rec = json.load(f)
            th = rec.get('thirds', {})
            vn = next((v for v, short in HC.sample_variants(sim, s, HC.target_samples(cfg['_hc'], t))
                       if short == lc['variant']), None)
            if th.get('status') != 'compared' or vn is None:
                chk.append({'check': 'lensing conversion', 'sample': s, 'binning': 'thirds', 'value': np.nan,
                            'tolerance': '', 'status': 'SKIPPED', 'n_compared': 0,
                            'note': f"{lab}: thirds status {th.get('status')!r}, variant {lc['variant']} "
                                    f"{'absent' if vn is None else 'present'}"})
                continue
            npz = np.load(jp.replace('.json', '.npz'))
            i, iv = sim['sims'].index(lab), sim['variants'].index(vn)
            io = HC.outer_bins(sim['R_arcmin'], cfg['r_min'])
            for k, b in enumerate(th['bins']):
                ig = sim['groups'].index(b['sim_third'])
                m = np.asarray(sim['ds'][i, iv, ig], float)
                ref = np.asarray(npz[f'ds_third{k}'], float)
                dsim = float(np.max(np.abs(m / ref - 1.)))
                tab = _read_lensing_table(b['esd_check']['file']['path'])
                Cs, _ = cov_from_samples(np.asarray(sim['ds_boot'][i, iv, ig], float)[:, io])
                c = tab['cov'][np.ix_(io, io)] / TS.hartlap(int(cfg['lensing'].get('n_jk', 100)), len(io)) + Cs
                mm, dd = m[io], tab['ds'][io]
                fA = float(mm @ np.linalg.solve(c, mm))
                A = float(mm @ np.linalg.solve(c, dd)) / fA
                Aref = b['primary']['A']
                det.append({'sample': s, 'sim': lab, 'third': b['sim_third'], 'data_table': tab['path'],
                            'sim_ds_max_rel_dev': dsim, 'A': A, 'A_err': fA ** -0.5, 'A_lensfit': Aref,
                            'A_err_lensfit': b['primary']['A_err'], 'A_diff': A - Aref,
                            'A_diff_over_err': (A - Aref) / b['primary']['A_err']})
                chk.append({'check': 'lensing conversion: simulated Delta Sigma', 'sample': s,
                            'binning': b['sim_third'], 'value': dsim, 'tolerance': 1e-6,
                            'status': 'ok' if dsim <= 1e-6 else 'FAIL', 'n_compared': len(m),
                            'note': f'{lab}: summary ds against {jp} npz'})
                chk.append({'check': 'lensing conversion: amplitude', 'sample': s, 'binning': b['sim_third'],
                            'value': (A - Aref) / b['primary']['A_err'], 'tolerance': 0.1,
                            'status': 'ok' if abs(A - Aref) <= 0.1 * b['primary']['A_err'] else 'FAIL', 'n_compared': 1,
                            'note': f'{lab}: (A - A_lensfit) / A_err; the simulation covariance of the mean from the '
                                    'bootstrap here, from the per-halo profiles there'})
    return chk, det


##################################################################################
# Outputs

README = """# Mass-differential test, full version

Written by `desi/spec_Y3/tsz_mass_differential_full.py` (the `full` mode of `tsz_mass_differential.py`, branch `tsz`),
config `{config}`, on {date}. Provisional. Filters: the v2 filter (`DSigma_lensing`) and the central-hole v2 filter
(`DSigma_lensing_hole`) with the hole at 1.96' and 2.59'; lensing is lensing v2.1 with the v2 filter only.

## Model

Across the stellar-mass bins k of a sample (binnings: {binnings}), sums over R0 >= {r_min}' (six bins, valid for all
three filters):

- M0: data_k = alpha sim_k; M1: data_k = alpha sim_k - c; M2: data_k = alpha sim_piv (sim_k / sim_piv)^gamma
  (sim_piv the geometric mean of the simulated sums; |gamma| <= {gamma_max:g}). M1 and M2 have the same number of
  parameters; dchi2_A_B = chi2_A - chi2_B (positive: B fits better).
- Covariance: C = C_data + D C_sim D, D = d model / d sim_k (alpha I for M0 and M1), minimised directly over all
  parameters (the effective variance; tsz_mass_differential.fit_mass_model). C_data: the joint jackknife covariance
  across the mass bins of the sums (columns `jk_`, the 200 k-means patches of the joint files) or the joint bootstrap
  (`boot_`); C_sim: the covariance across the mass bins of the 1000 shared halo-bootstrap resamples of the summary.
  Hartlap: EVERY jackknife covariance that is inverted (tSZ sums, kSZ sums, the three-band y sums, the 3K-vector of
  the band fit, the radial vectors, lensing) is divided by (n - p - 2) / (n - 1), n the jackknife patches (fields)
  and p the length of the vector fitted; the factor is in `*_hartlap` of every row. The bootstrap covariances
  (`boot_`) are used as they are (factor 1). The `data_err_jk_k*` columns are the raw jackknife errors. For the
  lensing thirds, whose covariance is block diagonal (no cross-covariance exists), the factor of the K-vector is
  applied as for a joint covariance. The quick-reproduction check uses raw diagonal errors (as the quick fit).
- The chi2 minimised with the effective variance omits the ln det C_eff(theta) term of a Gaussian likelihood (as the
  quick fit): the minimum is that of chi2, not of -2 ln L. This matters where the simulation term is not small
  against the data term: compare `sim_err_k*` with `data_err_jk_k*` in `fits`.
- A minimum of alpha at the bound of the widened search interval is flagged ('alpha at the search bound:
  unconstrained').
- Condition numbers: every data covariance inverted is recorded (`*_cond_data`, and `*_cond_eff` of C_data + alpha^2
  C_sim at the solution); a fit whose data covariance has cond > {cond_max:g} is refused (NaN, flagged).
- c_over_full = c / (the full sample's sum of the same tracer), its error c_err / full (the full sample's own error not
  propagated). The full sample is the joint file's full_profile (tSZ), the kSZ file's full set (catalogue_mean), the
  parent lensing table.
- Simulated mass bins are percentiles of each variant's OWN mass proxy (true stellar mass, or the scattered one for
  scatter0.2; for the HOD variants their own proxy), split in the same fractions (thirds; 0-20-40-60-80-90-100), not the
  data's photometric-mass edges.

## Tracers

- `y:<map>`: y on {ymaps} against the simulated y (1.6' beam maps).
- `L1six`, `L1free_outer6`: the three-band y per mass bin (tsz_hole_compare.level1_route on each mass bin's band
  profiles and its own jackknife block: (beta, T_d) fixed to the sample's six-band fit, and beta free at 20 K on the six
  outer bins); the linear operator applied to the joint vector's jackknife samples and bootstrap covariance gives the
  covariance across the mass bins, conditional on each bin's fitted beta (`l1_fits` table). The tapered trio is at an
  effective 1.88' against 1.6' simulations (beam_flag on the central-hole v2 filter rows).
  The condition number of each mass bin's band covariance inverted by the three-band fit is `cond_C` in `l1_fits`.
- `T:<band>`: each band alone against the simulated y, T_b,k = A_b y_sim,k - c_b in micro-K; `*_M1_A_over_a` = A_b /
  a_b, the tSZ response a_b (`a_tsz_uK_per_y`) from the passbands (tsz_sed.band_coefficients, as tsz_hole_compare).
- `bands` (table `bands`): the three bands jointly, T_b,k = a_b alpha y_sim,k - c_b (one alpha, a_b fixed, three free
  offsets; the joint covariance across bands and mass bins; effective variance alpha^2 a a^T (x) C_sim), then the
  decomposition c_b = a_b c_y - g_b D by generalised least squares with the offsets' covariance (1 dof): c_y is the
  mass-independent y offset that survives a mass-independent dust term (same sign convention as c: data y = alpha
  y_sim - c_y), D the mass-independent dust amplitude in micro-K at a delta-function band at 220 GHz (g = 1 there;
  positive D = dust emission added to the data stack; compare `full_f220`, the full sample's 220 GHz sum, and
  `dec_D_over_full_f220`); g_b the modified-blackbody response (eq13, 220 GHz) at the sample's six-band (beta, T_d
  observer frame) from planck_dust/fit_summary.csv variant six. Alternatives: D = 0 (`dec_chi2_tsz_only`, 2 dof) and
  c_y = 0 (`dec_chi2_dust_only`, 2 dof); `dec_chi2_zero`, `dec_pte_zero`: the offsets against zero (3 dof).
- `tau|<convention>`: the data's tau (tsz_hole_ksz.py: T_kSZ / (r_V T_CMB v_los / c), v_los = 300 km/s) per
  mean-velocity convention against the simulated direct tau: alpha carries that normalisation and is not expected to
  be 1.
- `lensing`: lensing v2.1 Delta Sigma summed over the outer bins (and `lensing_bins`: each outer bin alone), the v2
  filter only. {lensing_units}

## Per radius (tables `radial`, `radial_shape`)

One alpha and a free offset per outer bin (`grouping` bins: {n_outer} x K points) or per radial range ({ranges};
`grouping` ranges), D[r, k] = alpha M[r, k] - c(r), with the joint covariance and the effective variance; refitted with
c(r) constant and c(r) = b / R0^2 (summed over the bins of a range for `ranges`); dchi2 against the free fit, nG - 1
dof. The bins version is refused above cond_max (with 200 jackknife patches a 36-vector, six bins by six mass bins, is
at the limit of a usable covariance; the ranges version is always given).

## Notes

- Lensing thirds: the tSZ/kSZ thirds are of LOGMSTAR > 0 objects. The primary lensing thirds are the
  `spec_Y3_v2.1_dropneg` tables (the same population) where they exist (LRG bin 1); `spec_Y3_v2.1/mass_bins`
  (LOGMSTAR <= 0 objects in the lowest third) is carried as `lensing[all_mass]` there and is the primary elsewhere,
  with the column `lensing_population` saying so. No covariance across the thirds exists (no `ds_jk`, no joint file):
  block-diagonal covariance, and the offset verdict reads 'undetermined (no cross-bin covariance)'. The six bins use
  the joint jackknife covariance `jkcov_*.fits` (checked against the tables' `ds_jk`; its samples are of ds_nolm, the
  lens-magnification term being a fixed model); their headers (MP_BINS, MP_ZRP, MP_NLE0, ...) are in
  `lensing_header` and in the `lensing table header` rows of checks.csv. `lensing_conversion` reproduces the existing
  calibration's thirds amplitudes from the dropneg tables.
- Reproduction of the quick fit (`quick_reproduction`, checks): with the thirds, the v2 filter and diagonal data errors
  (the per-bin jackknife variances of the joint file summed in quadrature, as the quick fit's), the joint files' data
  sums and full-sample sums must equal the quick fit's `sums.csv` to {sum_rtol:g} (the quick fit read the 100-patch
  stacks, the joint files have 200 patches: only the central values are expected to agree; enforced), and the
  simulated sums of the hole-restack summary those of the quick fit (enforced); the M1 numbers are reported against
  `headline.csv` with the quick check's tolerances, not enforced (the errors change with the patches). SKIPPED while
  the LRG bin 1 joint files are missing. `quick machinery`: the full mode's diagonal path on the quick fit's own inputs.
- A sample without a simulation summary (BGS until `summary_BGS.npz` exists) has data vectors but no fits.

## Verdict columns (table `summary`; covariance `{vcov}`, model M1)

{criteria}

## Tables

{tables}

## Checks (`checks.csv`)

{checks}

## Missing inputs

{missing}
"""


def criteria_text(cfg: Dict) -> str:
    c = cfg['verdicts']
    return '\n'.join([
        f"- `<tracer>_offset` (`offset_in_y_L1six`, `offset_in_tau_<convention>`, `offset_in_lensing`): s = c / c_err "
        f"of M1; 'yes' if s >= {c['snr_detect']:g}, 'negative' if s <= -{c['snr_detect']:g}, 'no' if |s| < "
        f"{c['snr_null']:g}, 'marginal' otherwise, 'undetermined' if not computed.",
        "- `offset_in_y` from `y_fid_offset` and `y_cib_offset`: 'undetermined' if either is not one of 'yes', "
        "'negative', 'marginal', 'no' (flagged or not computed); 'yes' (or 'negative') if both are 'yes' (both "
        "'negative'); 'maps disagree' if one is 'yes' and the other 'negative'; 'some maps' if one is 'yes' or "
        "'negative' and the other is not significant; 'marginal' if neither is significant and one is 'marginal'; "
        "'no' otherwise.",
        "- Flagged fits: a verdict is never drawn from a fit that carries a flag (Hessian not positive definite, alpha "
        "or gamma at a bound, refused for its condition number or Hartlap factor, ...) or did not converge: it reads "
        f"'{FLAGGED}' and the flags are in `<tracer>_fit_flags` (M1 for the offsets, M1 and M2 for the trend) and "
        "`bands_fit_flags` (the joint band fit, for the spectrum). Not available at all: 'not computed'.",
        "- `offset_in_lensing` for a covariance without cross-covariance between the mass bins (the thirds): "
        "'undetermined (no cross-bin covariance)'; the numbers stay in the table.",
        f"- `offset_differs_between_y_maps`: |c(nilc-fid) - c(nilc-cib)| / sigma >= {c['nsigma_maps']:g} ('yes'), with "
        "sigma the jackknife error of the difference (c linear in the data at the fitted C_eff; both maps' sums on the "
        "same patches; the simulation error, common to both, left out; linearised: c taken as linear in the data with the "
        "fixed generalised-least-squares weights at C_eff(alpha_M1)); `offset_y_maps_nsigma` the ratio.",
        f"- `offset_spectrum`: from the band decomposition: 'none' if the three offsets are consistent with zero "
        f"(pte_zero > {c['pte_zero_none']:g}); else 'tSZ-like' if dchi2(D = 0) < {c['dchi2_spectrum']:g} and "
        f"dchi2(c_y = 0) >= {c['dchi2_spectrum']:g}; 'dust-like' if the reverse; 'mixed' if both >= "
        f"{c['dchi2_spectrum']:g}; 'undetermined' if both are below it or the decomposition is not available.",
        f"- `<tracer>_trend`, `trend_y_fid`: chi2(M1) - chi2(M2) >= {c['dchi2_model']:g}: 'multiplicative'; <= "
        f"-{c['dchi2_model']:g}: 'offset'; otherwise 'no preference'; 'not computed' if unavailable.",
        f"- `offset_shrinks_for_centrals` (on the rows of {', '.join(c['centrals_pairs'])}): the difference of "
        f"y_fid c/full between the reference variant ({', '.join(f'{k} -> {v}' for k, v in c['centrals_pairs'].items())}) "
        f"and this one, over the quadrature sum of their errors (approximate: both fits use the same data): 'yes' if "
        f">= {c['nsigma_centrals']:g}, 'grows' if <= -{c['nsigma_centrals']:g}, 'no' otherwise; 'undetermined (reference "
        "variant absent)' without the reference."])


NOTES = {
    'fits': "One row per sample, filter, binning, simulation, variant and tracer: data and simulated sums per mass bin "
            "(errors: diagonal of the jackknife covariance; the simulation's bootstrap std), the full sample's sum, "
            "and M0/M1/M2 with the jackknife (`jk_`) and bootstrap (`boot_`) data covariances, effective variance.",
    'bands': "The three bands jointly (one alpha, a_b fixed, offsets c_b) and the decomposition c_b = a_b c_y - g_b D.",
    'radial': "Per radius (y maps): one alpha and a free offset per outer bin or radial range.",
    'radial_shape': "The c(R) shape test: free against constant and 1/R0^2.",
    'lensing_bins': "Lensing per outer radial bin across the mass bins (M0/M1/M2, jackknife covariance with Hartlap).",
    'summary': "Per sample, filter, binning and (simulation, variant): M1 alpha and c/full per tracer, Delta chi2, the "
               "band decomposition, the flags calibrated and lensing_consistent, and the verdict columns.",
    'l1_fits': "The three-band fit of each mass bin (beta, interval, chi2) behind the L1 tracers.",
    'sim_side': "Simulated sums over R0 >= 2.875' per simulation, variant, group and filter (y, tau; Delta Sigma in "
                "comoving Msun/pc^2 with the v2 filter), bootstrap standard deviations. No data needed.",
    'quick_reproduction': "The full mode with the thirds, diagonal errors and the v2 filter against the quick fit.",
    'lensing_conversion': "The existing lensing fit's thirds amplitude reproduced from the summary's Delta Sigma.",
    'checks': "Enforced and reported checks.",
}


def write_outputs(cfg: Dict, T: Dict, missing: List[str], checks: List[Dict], figures: bool,
                  samples: Sequence[str]) -> List[str]:
    root = out_dir(cfg)
    os.makedirs(root, exist_ok=True)
    written = []
    for name in ('summary', 'fits', 'bands', 'radial', 'radial_shape', 'lensing_bins', 'l1_fits', 'sim_side',
                 'quick_reproduction', 'lensing_conversion'):
        rows = T.get(name, [])
        if rows:
            write_table(rows, os.path.join(root, name), root, note=NOTES[name])
            written += [os.path.join(root, f'{name}.{e}') for e in ('csv', 'md')]
    # per sample and filter
    for s in samples:
        for f in cfg['filters']:
            rows = [r for r in T.get('summary', []) if r['sample'] == s and r['filter'] == f['name']]
            if rows:
                stem = os.path.join(root, 'summary_by_sample', f"summary_{s}_{f['label']}")
                os.makedirs(os.path.dirname(stem), exist_ok=True)
                write_table(rows, stem, root, note=NOTES['summary'])
                written += [stem + '.csv', stem + '.md']
    write_table(checks or [{'check': 'none'}], os.path.join(root, 'checks'), root, note=NOTES['checks'])
    written += [os.path.join(root, 'checks.csv')]
    miss = sorted(set(missing))
    R.write_text(os.path.join(root, 'missing.md'), root,
                 '# Skipped or missing inputs\n\n' + (''.join(f'- {m}\n' for m in miss) or 'None.\n'))
    if figures:
        written += make_figures(cfg, T, samples)
    lu = cfg['lensing'].get('units_note', '')
    tables = '\n'.join(f"- `{n}.csv` / `.md`: {NOTES[n]}" for n in NOTES if T.get(n) or n == 'checks')
    tables += "\n- `summary_by_sample/summary_{sample}_{filter label}.csv` / `.md`: the summary split per sample and filter."
    ck = '\n'.join(f"- {c['check']} ({c.get('sample', '')} {c.get('binning', '')}): {c.get('status', '')} "
                   f"(value {c.get('value', '')}, tolerance {c.get('tolerance', '')}). {c.get('note', '')}"
                   for c in checks if c.get('status') != 'info')
    ranges = ', '.join(f"{lo:g}-{hi:g}'" for lo, hi in cfg['radial']['ranges'])
    readme = README.format(config=cfg.get('_config_path', ''), date=datetime.date.today().isoformat(),
                           binnings=', '.join(f"{k} ({v['group']})" for k, v in cfg['binnings'].items()),
                           r_min=cfg['r_min'], gamma_max=float(cfg['models'].get('gamma_max', 10.)),
                           cond_max=float(cfg['cond_max']), ymaps=', '.join(ymaps(cfg)), lensing_units=lu,
                           n_outer=6, ranges=ranges, vcov=cfg['verdicts'].get('cov', 'jk'),
                           sum_rtol=float(cfg['quick_check'].get('sum_rtol', 1e-5)),
                           criteria=criteria_text(cfg), tables=tables, checks=ck or 'None.',
                           missing=('`missing.md` lists ' + str(len(miss)) + ' items:\n\n'
                                    + ''.join(f'- {m}\n' for m in miss[:400])) if miss else 'None.')
    R.write_text(os.path.join(root, 'README.md'), root, readme)
    side = {'config': {k: v for k, v in cfg.items() if not k.startswith('_')}, 'config_path': cfg.get('_config_path'),
            'hole_compare_config': cfg['_hc'].get('_config_path'), 'git_commit': R._git_commit(),
            'timestamp': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'written': written}
    R.write_text(os.path.join(root, 'run.json'), root, json.dumps(side, indent=1, default=str))
    return written + [os.path.join(root, x) for x in ('missing.md', 'README.md', 'run.json')]


def _legend(ax, **kw) -> None:
    if ax.get_legend_handles_labels()[0]:
        ax.legend(**kw)


def _fig_path(cfg: Dict, name: str) -> str:
    return os.path.join(out_dir(cfg), 'figures', cfg['output'].get('figure_prefix', 'mass_differential_full_') + name)


def make_figures(cfg: Dict, T: Dict, samples: Sequence[str]) -> List[str]:
    """Per sample: data against simulation per mass bin with the M1 fits for the three filters; the band offsets
    against the tSZ and dust responses; alpha and c/full against the simulated sample variant."""
    root = out_dir(cfg)
    copy_dir = RS.figure_copy_dir(cfg['output'])
    fc = cfg['figures']
    written = []
    names = [f['name'] for f in cfg['filters']]
    labels = {f['name']: f['label'] for f in cfg['filters']}
    for s in samples:
        fits_ = [r for r in T.get('fits', []) if r['sample'] == s and Q.sim_family(r['sim']) == fc['sim_family']]
        # (1) data against simulation
        for tr in fc['tracers']:
            rows = [r for r in fits_ if r['tracer'] == tr and r['variant'] in fc['variants']]
            if not rows:
                continue
            bins_ = [b for b in fc['binnings'] if any(r['binning'] == b for r in rows)]
            fig, axes = plt.subplots(len(bins_), len(names), figsize=(4.3 * len(names), 4. * len(bins_)),
                                     squeeze=False)
            for bi, b in enumerate(bins_):
                for fi, fn in enumerate(names):
                    ax = axes[bi, fi]
                    for vi, v in enumerate(fc['variants']):
                        r = next((x for x in rows if x['binning'] == b and x['filter'] == fn and x['variant'] == v),
                                 None)
                        if r is None:
                            continue
                        K = len([k for k in r if k.startswith('data_k')])
                        xs = np.array([r[f'sim_k{k}'] for k in range(K)])
                        ys = np.array([r[f'data_k{k}'] for k in range(K)])
                        col = f'C{vi}'
                        ax.errorbar(xs, ys, xerr=[r[f'sim_err_k{k}'] for k in range(K)],
                                    yerr=[r[f'data_err_jk_k{k}'] for k in range(K)], fmt='o', ms=3, color=col,
                                    label=f"{v}: $\\alpha$={r['jk_M1_alpha']:.2f}, c/full={r['jk_M1_c_over_full']:.2f}")
                        xx = np.linspace(0., 1.1 * np.nanmax(xs), 50)
                        ax.plot(xx, r['jk_M1_alpha'] * xx - r['jk_M1_c'], '-', color=col, lw=1)
                        ax.plot(xx, r['jk_M0_alpha'] * xx, ':', color=col, lw=0.8)
                    ax.axhline(0, color='0.8', lw=0.6)
                    ax.set_title(f"{fn}, {b}", fontsize=9)
                    ax.set_xlabel(f"simulated {tr} sum ({fc['sim_family']})", fontsize=8)
                    ax.set_ylabel(f"data {tr} sum", fontsize=8)
                    _legend(ax, fontsize=6, loc='upper left')
            fig.suptitle(f"{s}: data against simulation per stellar-mass bin, {tr}; solid M1, dotted M0 (jackknife "
                         "covariance, effective variance); DSigma_lensing = the v2 filter, DSigma_lensing_hole* = the "
                         "central-hole v2 filter", fontsize=8)
            fig.tight_layout()
            tag = tr.replace(':', '_').replace('|', '_')
            written += Q.save_png(fig, _fig_path(cfg, f'{s}_data_vs_sim_{tag}'), root, copy_dir)
        # (2) band offsets against the responses
        brows = [r for r in T.get('bands', []) if r['sample'] == s and Q.sim_family(r['sim']) == fc['sim_family']
                 and r['variant'] == fc['variants'][0] and r['binning'] == fc['binnings'][0]]
        if brows and any(np.isfinite(r.get('jk_dec_c_y', np.nan)) for r in brows):
            fig, axes = plt.subplots(1, len(names), figsize=(4.3 * len(names), 3.8), squeeze=False)
            for fi, fn in enumerate(names):
                ax = axes[0, fi]
                r = next((x for x in brows if x['filter'] == fn), None)
                if r is None or not np.isfinite(r.get('jk_dec_c_y', np.nan)):
                    continue
                nu = np.array([90., 150., 220.])
                c = np.array([r[f'jk_c_{b}'] for b in tsz_sed.BANDS])
                ce = np.array([r[f'jk_c_{b}_err'] for b in tsz_sed.BANDS])
                a = np.array([r[f'a_{b}'] for b in tsz_sed.BANDS])
                gg = np.array([r[f'g_{b}'] for b in tsz_sed.BANDS])
                ax.errorbar(nu, c, ce, fmt='o', color='k', label='fitted offsets c_b')
                ax.plot(nu, a * r['jk_dec_c_y'], 's--', color='C0', label=f"tSZ part a_b c_y (c_y={r['jk_dec_c_y']:.2e})")
                ax.plot(nu, -gg * r['jk_dec_D'], '^--', color='C3', label=f"dust part -g_b D (D={r['jk_dec_D']:.2f} uK)")
                ax.plot(nu, a * r['jk_dec_c_y'] - gg * r['jk_dec_D'], '-', color='0.4', lw=0.8, label='sum')
                ax.axhline(0, color='0.8', lw=0.6)
                ax.set_xlabel('band [GHz]')
                ax.set_ylabel('offset c_b [uK]')
                ax.set_title(f"{fn}: chi2 {r['jk_dec_chi2']:.2f}, D=0: +{r['jk_dec_dchi2_tsz_only']:.1f}, "
                             f"c_y=0: +{r['jk_dec_dchi2_dust_only']:.1f}", fontsize=8)
                _legend(ax, fontsize=6)
            fig.suptitle(f"{s}, {fc['sim_family']} {fc['variants'][0]}, {fc['binnings'][0]}: band offsets "
                         "against the tSZ and dust responses (jackknife covariance)", fontsize=8)
            fig.tight_layout()
            written += Q.save_png(fig, _fig_path(cfg, f'{s}_band_offsets'), root, copy_dir)
        # (3) alpha and c/full against the variant
        srows = [r for r in T.get('summary', []) if r['sample'] == s and r['sim_family'] == fc['sim_family']]
        for tr in ('y_fid', 'lensing'):
            if not any(np.isfinite(r.get(f'{tr}_alpha', np.nan)) for r in srows):
                continue
            fig, axes = plt.subplots(2, len(fc['binnings']), figsize=(7. * len(fc['binnings']), 6.5), squeeze=False)
            for bi, b in enumerate(fc['binnings']):
                vs = []
                for r in srows:
                    if r['binning'] == b and r['variant'] not in vs:
                        vs.append(r['variant'])
                x = np.arange(len(vs))
                for fi, fn in enumerate(names):
                    rr = {r['variant']: r for r in srows if r['binning'] == b and r['filter'] == fn}
                    if not rr or not any(np.isfinite(r.get(f'{tr}_alpha', np.nan)) for r in rr.values()):
                        continue
                    for pi, (q, lab) in enumerate(((f'{tr}_alpha', 'alpha'), (f'{tr}_c_over_full', 'c / full'))):
                        y = [rr[v].get(q, np.nan) if v in rr else np.nan for v in vs]
                        e = [rr[v].get(q + '_err', np.nan) if v in rr else np.nan for v in vs]
                        axes[pi, bi].errorbar(x + 0.12 * (fi - 1), y, e, fmt="o", ms=3, label=fn)
                        axes[pi, bi].set_ylabel(lab)
                for pi in range(2):
                    axes[pi, bi].set_xticks(x)
                    axes[pi, bi].set_xticklabels(vs, rotation=60, fontsize=6)
                    axes[pi, bi].axhline(1 if pi == 0 else 0, color='0.8', lw=0.6)
                    _legend(axes[pi, bi], fontsize=6)
                axes[0, bi].set_title(f"{b}", fontsize=9)
            fig.suptitle(f"{s}, {fc['sim_family']}: M1 alpha and c/full of {tr} against the simulated sample variant "
                         "(jackknife covariance)", fontsize=9)
            fig.tight_layout()
            written += Q.save_png(fig, _fig_path(cfg, f'{s}_variants_{tr}'), root, copy_dir)
    return written


##################################################################################
# Run

def _unit(args) -> Dict:
    cfg, s, f, binnings, sims_sel = args
    return unit_run(cfg, s, f, binnings, sims_sel)


def run(cfg: Dict, samples: Optional[Sequence[str]] = None, filters: Optional[Sequence[str]] = None,
        binnings: Optional[Sequence[str]] = None, sims_sel: Optional[Sequence[str]] = None, nproc: int = 1,
        figures: bool = True, check_only: bool = False) -> Dict:
    """Checks, then every unit (sample, filter), then the outputs. A FAIL of an enforced check stops the run before
    anything is written (SystemExit)."""
    samples = list(samples or cfg['samples'])
    filters = list(filters or [f['name'] for f in cfg['filters']])
    binnings = list(binnings or cfg['binnings'])
    missing: List[str] = []
    checks = check_quick_machinery(cfg)
    qchk, qdet = check_quick_reproduction(cfg, missing)
    lchk, ldet = check_lensing_conversion(cfg, missing)
    checks += qchk + lchk
    for c in checks:
        print(f"[mass_differential full] check {c['check']} {c.get('sample', '')} {c.get('binning', '')}: "
              f"{c['status']} ({c['value']})")
    bad = [c for c in checks if c['status'] == 'FAIL']
    if bad:
        raise SystemExit("[mass_differential full] CHECK FAILED, nothing written:\n  "
                         + '\n  '.join(f"{c['check']} {c.get('sample', '')}: {c['value']} ({c['note']})" for c in bad))
    if check_only:
        return {'checks': checks, 'written': []}
    units = [(cfg, s, f, binnings, sims_sel) for s in samples for f in filters]
    if nproc > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(min(nproc, len(units))) as pool:
            res = pool.map(_unit, units)
    else:
        res = [_unit(u) for u in units]
    T: Dict[str, List[Dict]] = {}
    for r in res:
        for k, v in r['tables'].items():
            T.setdefault('l1_fits' if k == 'l1' else k, []).extend(v)
        missing += r['missing']
        checks += r['checks']
    bad = [c for c in checks if c['status'] == 'FAIL']
    if bad:
        raise SystemExit("[mass_differential full] CHECK FAILED, nothing written:\n  "
                         + '\n  '.join(f"{c['check']} {c.get('sample', '')}: {c['value']} ({c['note']})" for c in bad))
    T['sim_side'] = []
    for t in sorted({cfg['_hc']['sims']['sample_target'][s] for s in samples if s in cfg['_hc']['sims']['sample_target']}):
        sim = load_sims(cfg, t, missing)
        if sim is not None:
            T['sim_side'] += sim_side_rows(cfg, t, sim)
    T['quick_reproduction'], T['lensing_conversion'] = qdet, ldet
    written = write_outputs(cfg, T, missing, checks, figures, samples)
    print(f"[mass_differential full] wrote {len(written)} files under {out_dir(cfg)}; {len(set(missing))} missing "
          "inputs (missing.md)")
    return {'tables': T, 'checks': checks, 'missing': sorted(set(missing)), 'written': written}


def main(argv: Optional[List[str]] = None, cfg: Optional[Dict] = None) -> None:
    p = argparse.ArgumentParser(description='Mass-differential test, full version')
    p.add_argument('-p', '--config', required=True)
    p.add_argument('--samples', nargs='+', default=None)
    p.add_argument('--filters', nargs='+', default=None)
    p.add_argument('--binnings', nargs='+', default=None)
    p.add_argument('--sims', nargs='+', default=None, help='simulation name prefixes')
    p.add_argument('--nproc', type=int, default=1)
    p.add_argument('--check', action='store_true', help='only the checks; write nothing')
    p.add_argument('--no-figures', action='store_true')
    p.add_argument('--out-dir', default=None)
    a = p.parse_args(argv)
    if (a.samples or a.filters or a.binnings or a.sims) and not a.out_dir and not a.check:
        p.error('a partial run (--samples/--filters/--binnings/--sims) needs --out-dir, so the full tables in '
                'output.out_dir are not overwritten')
    cfg = load_config(a.config) if cfg is None else prepare(cfg)
    if a.out_dir:
        cfg['output'].update(out_dir=os.path.realpath(a.out_dir), figure_copy_dir=None)
    run(cfg, a.samples, a.filters, a.binnings, a.sims, a.nproc, not a.no_figures, a.check)


if __name__ == '__main__':
    main()
