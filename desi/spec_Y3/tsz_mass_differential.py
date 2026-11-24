"""
tsz_mass_differential.py
Step 1 of the mass-differential test: is the data's deficit against the simulations a mass-independent offset or a
change of scale? Across the three stellar-mass thirds k of a sample, with sums over the six outer bins
(R0 >= 2.875'), the data are fitted as

    M0: data_k = alpha sim_k                                  (1 parameter, 2 dof)
    M1: data_k = alpha sim_k - c                              (2 parameters, 1 dof; the quick fit)
    M2: data_k = alpha sim_piv (sim_k / sim_piv)^gamma        (2 parameters, 1 dof; a multiplicative mass trend,
                                                               sim_piv the geometric mean of the three thirds, so
                                                               alpha is data/simulation at the pivot and gamma = 1
                                                               is M0)

for the tracer y (both y maps at the simulations' 1.6' beam, the simulated y) and the tracer tau (the data's tau with
both mean-velocity conventions of the thirds, against the simulations' direct tau and their simulated kSZ estimator
tau_ksz), for every data sample, simulation and simulated sample variant, all with the v2 filter (`DSigma_lensing`).
Per radial bin: M1 in each of the nine R0 bins alone (alpha(R), c(R)), and one alpha with a free c(R) per bin over
the six outer bins, whose c(R) is tested against a constant and a 1/R0^2 shape (the far-field response of the filter
to a central point source) by refitting the joint model with c(R) so constrained.

Error treatments (column prefixes):
  diag_   the data's diagonal errors alone (data error of a sum = sqrt(sum of y_err^2)); the simulations exact. This is
          the quick fit; M0 and M1 are linear least squares in closed form.
  effvar_ the data's diagonal errors and the simulations' bootstrap errors, the latter through the effective variance
          sigma_k^2 = sigma_data,k^2 + (d model / d sim_k)^2 sigma_sim,k^2 (alpha^2 sigma_sim^2 for M0 and M1). The
          chi2 with that parameter-dependent variance is minimised directly over all parameters (Nelder-Mead from
          the diag_ solution, then a restart), not by iterated reweighting; errors from the numerical Hessian of
          chi2 at the minimum (cov = 2 H^-1), the linearised Fisher matrix if the Hessian is not positive definite.
  jointcov_ a full data covariance across the thirds (and bins): every fit function takes a covariance matrix in place
          of errors; these tables hold no cross-covariance between the thirds, so it is not run (status column).

Inputs (read only): the data profiles of tsz_ksz_ratio.py (ksz_ratio_more_randoms_profiles.csv) and the simulated
profiles of tsz_ksz_ratio_sims.py (sims_lensfit/ksz_ratio_sims_lensfit_sim_profiles.csv). Outputs (tables csv + md,
README.md, run.json, figures png) in output.out_dir ($TSZ/mass_differential/quick/), each written to a temporary file
and renamed; figures also copied to output.figure_copy_root/YYYY-MM/MM-DD/. The target numbers of the quick fit (the
config's check: list) are compared before anything is written, and a mismatch stops the run.

    python desi/spec_Y3/tsz_mass_differential.py -p desi/spec_Y3/configs/tsz/mass_differential_quick.yaml
        [--check] [--samples ...] [--no-figures] [--out-dir DIR]
    (rhliu_tSZ; login node, seconds)

A config with `mode: full` (configs/tsz/mass_differential_full.yaml) runs the full version instead: joint covariances
across the mass bins, three filters, six mass bins, every y map, band, tau and lensing (tsz_mass_differential_full.py).

Provisional.
"""
import argparse
import csv
import datetime
import json
import os
import re
import shutil
import sys
from typing import Callable, Dict, List, Optional, Sequence, Tuple

for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import optimize, stats  # noqa: E402
from scipy.linalg import solve_triangular  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsz_ksz_ratio as R  # noqa: E402
import tsz_ksz_ratio_sims as RS  # noqa: E402
from tsz_maps import check_inside  # noqa: E402
from tsz_pilot_summary import write_table  # noqa: E402

JOINTCOV_STATUS = 'not run: no covariance across the thirds in the input tables'
DATA_COLS = {'y': ('y', 'y_err'), 'tau': ('tau', 'tau_err')}
SIM_COLS = {'y': ('y', 'y_boot_std'), 'tau': ('tau', 'tau_boot_std'), 'tau_ksz': ('tau_ksz', 'tau_ksz_boot_std')}


##################################################################################
# Fit functions: generic arrays (data vector, model vector(s), covariance); no I/O

def as_cov(err_or_cov, n: int) -> np.ndarray:
    """A covariance matrix from a vector of standard errors (diagonal) or a covariance matrix (returned as is).

    Raises:
        ValueError: If the shape does not match n.
    """
    a = np.asarray(err_or_cov, dtype=float)
    if a.ndim == 1 and a.shape == (n,):
        return np.diag(a**2)
    if a.shape == (n, n):
        return a
    raise ValueError(f"errors or covariance of shape {a.shape} for {n} data points")


def fit_linear(d: np.ndarray, X: np.ndarray, cov) -> Dict:
    """Generalised least squares: minimise (d - X p)^T C^-1 (d - X p).

    The system is whitened with the Cholesky factor of C and the columns scaled to unit norm before solving, so
    data of order 1e-8 next to columns of ones are well conditioned.

    Args:
        d: Data vector (n,).
        X: Design matrix (n, n_par) (or a vector, one parameter).
        cov: Standard errors (n,) or covariance (n, n) of d.

    Returns:
        Dict with p (n_par,), cov (n_par, n_par), chi2, dof, pte, model (X p).
    """
    d = np.asarray(d, dtype=float)
    X = np.asarray(X, dtype=float)
    if X.ndim == 1:
        X = X[:, None]
    C = as_cov(cov, d.size)
    L = np.linalg.cholesky(C)
    Xw = solve_triangular(L, X, lower=True)
    dw = solve_triangular(L, d, lower=True)
    norms = np.sqrt((Xw**2).sum(axis=0))
    norms[norms == 0] = 1.
    Xs = Xw / norms
    cov_s = np.linalg.inv(Xs.T @ Xs)
    ps = cov_s @ (Xs.T @ dw)
    p, pcov = ps / norms, cov_s / np.outer(norms, norms)
    chi2 = float(np.sum((dw - Xs @ ps)**2))
    dof = d.size - X.shape[1]
    return {'p': p, 'cov': pcov, 'chi2': chi2, 'dof': dof, 'pte': pte(chi2, dof), 'model': X @ p}


def pte(chi2: float, dof: int) -> float:
    """Probability to exceed chi2 with dof degrees of freedom (NaN for dof <= 0)."""
    return float(stats.chi2.sf(chi2, dof)) if dof > 0 and np.isfinite(chi2) else np.nan


def _model_fn(model: str, m: np.ndarray, m_piv: float) -> Callable:
    """Prediction and its derivative with respect to the simulated values, for parameters theta."""
    if model == 'M0':
        return lambda th: (th[0] * m, np.full_like(m, th[0]))
    if model == 'M1':
        return lambda th: (th[0] * m - th[1], np.full_like(m, th[0]))
    if model == 'M2':
        x = m / m_piv
        return lambda th: (th[0] * m_piv * x**th[1], th[0] * th[1] * x**(th[1] - 1.))
    raise ValueError(f"unknown model {model!r} (M0, M1 or M2)")


def _num_jac(f: Callable, th: np.ndarray, h: np.ndarray) -> np.ndarray:
    return np.stack([(f(th + h[i] * e)[0] - f(th - h[i] * e)[0]) / (2. * h[i])
                     for i, e in enumerate(np.eye(th.size))], axis=1)


def _num_hess(g: Callable, th: np.ndarray, h: np.ndarray) -> np.ndarray:
    n = th.size
    H = np.zeros((n, n))
    E = np.eye(n)
    for i in range(n):
        for j in range(i, n):
            ei, ej = h[i] * E[i], h[j] * E[j]
            H[i, j] = H[j, i] = (g(th + ei + ej) - g(th + ei - ej) - g(th - ei + ej) + g(th - ei - ej)) / (4. * h[i] * h[j])
    return H


def fit_mass_model(d, m, cov_d, model: str = 'M1', sim_cov=None, gamma_max: float = 10.) -> Dict:
    """Fit one mass model to the data across mass bins.

    M0: d_k = alpha m_k; M1: d_k = alpha m_k - c; M2: d_k = alpha m_piv (m_k / m_piv)^gamma, m_piv the geometric
    mean of m (M2 needs every m_k > 0; it is never fitted in log space, so d_k may have any sign; |gamma| is bounded
    by gamma_max).

    Without simulation errors, M0 and M1 are closed-form least squares (fit_linear). With them (sim_cov), the chi2
    uses the effective variance C_d + D C_m D, D = diag(d model / d m_k), minimised directly over all parameters
    (Nelder-Mead from the linear solution, restarted once); M2 always goes this way (start: the best point of a grid
    in gamma, alpha by least squares at each gamma). Errors of a nonlinear fit: 2 H^-1 from the numerical Hessian of
    chi2 at the minimum, or the linearised Fisher matrix if H is not positive definite (flagged). Internally the
    data and the simulated values are rescaled to order one.

    Args:
        d: Data across the mass bins (K,).
        m: Simulated values across the same bins (K,).
        cov_d: Data standard errors (K,) or covariance (K, K) (treatment iii passes a joint covariance here).
        model: 'M0', 'M1' or 'M2'.
        sim_cov: Simulated standard errors (K,) or covariance (K, K); None or all zero: the simulations are exact.
        gamma_max: M2 is fitted inside |gamma| <= gamma_max (also the span of its grid of starting points); a
            minimum at the bound is flagged (the trend is unconstrained) and given Fisher errors.

    Returns:
        Dict: model, alpha, alpha_err, c, c_err (M1), gamma, gamma_err (M2), corr (of the two parameters), chi2,
        dof, pte, method ('linear', 'nonlinear' or 'effvar'), converged, flag (empty if none), m_piv (M2).
    """
    d = np.asarray(d, dtype=float)
    m = np.asarray(m, dtype=float)
    n = d.size
    C_d = as_cov(cov_d, n)
    C_m = None if sim_cov is None else as_cov(sim_cov, n)
    if C_m is not None and not np.any(C_m):
        C_m = None
    npar = 1 if model == 'M0' else 2
    out = {'model': model, 'alpha': np.nan, 'alpha_err': np.nan, 'c': np.nan, 'c_err': np.nan, 'gamma': np.nan,
           'gamma_err': np.nan, 'corr': np.nan, 'chi2': np.nan, 'dof': n - npar, 'pte': np.nan, 'converged': False,
           'method': 'effvar' if C_m is not None else ('linear' if model != 'M2' else 'nonlinear'), 'flag': '',
           'm_piv': np.nan}

    def pack(th: np.ndarray, cov: np.ndarray, chi2: float) -> Dict:
        err = np.sqrt(np.clip(np.diag(cov), 0., None))
        out.update(alpha=float(th[0]), alpha_err=float(err[0]), chi2=float(chi2), pte=pte(chi2, n - npar))
        if npar == 2:
            out['c' if model == 'M1' else 'gamma'] = float(th[1])
            out['c_err' if model == 'M1' else 'gamma_err'] = float(err[1])
            out['corr'] = float(cov[0, 1] / (err[0] * err[1])) if err[0] > 0 and err[1] > 0 else np.nan
        return out

    if model != 'M2' and C_m is None:
        X = m[:, None] if model == 'M0' else np.stack([m, -np.ones(n)], axis=1)
        f = fit_linear(d, X, C_d)
        out['converged'] = True
        return pack(f['p'], f['cov'], f['chi2'])

    if model == 'M2' and not np.all(m > 0):
        out['flag'] = 'a simulated value <= 0: M2 not fitted'
        return out
    # rescale to order one: d by the data error scale, m by its mean magnitude
    s_d = float(np.sqrt(np.mean(np.diag(C_d))))
    s_m = float(np.mean(np.abs(m))) or 1.
    ds, ms, Cds = d / s_d, m / s_m, C_d / s_d**2
    Cms = None if C_m is None else C_m / s_m**2
    m_piv = float(np.exp(np.mean(np.log(ms)))) if model == 'M2' else 1.
    f = _model_fn(model, ms, m_piv)

    def ceff(th: np.ndarray) -> np.ndarray:
        if Cms is None:
            return Cds
        g = f(th)[1]
        return Cds + g[:, None] * Cms * g[None, :]

    def chi2(th: np.ndarray) -> float:
        if model == 'M2' and abs(th[1]) > gamma_max:
            return np.inf  # M2 is fitted inside |gamma| <= gamma_max
        with np.errstate(over='ignore', invalid='ignore'):
            r = ds - f(th)[0]
            try:
                v = float(r @ np.linalg.solve(ceff(th), r))
            except (np.linalg.LinAlgError, ValueError):
                return np.inf
        return v if np.isfinite(v) else np.inf

    def fisher_cov(th: np.ndarray, h: np.ndarray) -> np.ndarray:
        J = _num_jac(f, th, h)
        return np.linalg.inv(J.T @ np.linalg.solve(ceff(th), J))

    if model == 'M2':
        # grid in gamma, alpha by weighted least squares with the data covariance at each gamma (vectorised)
        W = np.linalg.inv(Cds)
        gs = np.linspace(-gamma_max, gamma_max, 201)
        with np.errstate(over='ignore', invalid='ignore'):
            Xg = m_piv * (ms[None, :] / m_piv)**gs[:, None]
            ag = (Xg @ W @ ds) / np.einsum('gi,ij,gj->g', Xg, W, Xg)
        if Cms is None:
            rg = ds[None, :] - ag[:, None] * Xg
            c2g = np.einsum('gi,ij,gj->g', rg, W, rg)
        else:
            c2g = np.array([chi2(np.array([a, g])) for a, g in zip(ag, gs)])
        i = int(np.nanargmin(c2g))
        th0 = np.array([ag[i], gs[i]])
    else:
        X = ms[:, None] if model == 'M0' else np.stack([ms, -np.ones(n)], axis=1)
        th0 = fit_linear(ds, X, Cds)['p']
    h0 = 1e-6 * (1. + np.abs(th0))
    try:
        sig0 = np.sqrt(np.abs(np.diag(fisher_cov(th0, h0))))
    except np.linalg.LinAlgError:
        sig0 = 0.1 * (1. + np.abs(th0))
    sig0 = np.where(np.isfinite(sig0) & (sig0 > 0), sig0, 0.1 * (1. + np.abs(th0)))
    th, ok = th0, False
    for _ in range(2):
        simplex = np.vstack([th] + [th + sig0[i] * e for i, e in enumerate(np.eye(npar))])
        res = optimize.minimize(chi2, th, method='Nelder-Mead',
                                options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 20000, 'maxfev': 40000,
                                         'initial_simplex': simplex})
        th, ok = res.x, bool(res.success)
    c2min = chi2(th)
    hf = 1e-6 * (1. + np.abs(th))
    try:
        covF = fisher_cov(th, hf)
        sigF = np.sqrt(np.abs(np.diag(covF)))
    except np.linalg.LinAlgError:
        covF, sigF = np.full((npar, npar), np.nan), np.full(npar, np.nan)
    cov = covF
    at_bound = model == 'M2' and abs(th[1]) > 0.99 * gamma_max
    if at_bound:
        out['flag'] = f'gamma at the bound |gamma| = {gamma_max:g}: trend unconstrained, Fisher errors'
    elif np.all(np.isfinite(sigF)) and np.all(sigF > 0):
        H = _num_hess(chi2, th, 0.05 * sigF)
        try:
            cH = 2. * np.linalg.inv(H)
            if np.all(np.isfinite(cH)) and np.all(np.linalg.eigvalsh(0.5 * (cH + cH.T)) > 0):
                cov = cH
            else:
                out['flag'] = 'Hessian not positive definite: Fisher errors'
        except np.linalg.LinAlgError:
            out['flag'] = 'Hessian singular: Fisher errors'
    out['converged'] = ok
    # back to physical units: alpha x s_d / s_m, c x s_d, gamma unchanged
    J = np.diag([s_d / s_m] + ([s_d] if model == 'M1' else [1.] if model == 'M2' else []))
    thp = J @ th
    covp = J @ cov @ J
    if model == 'M2':
        out['m_piv'] = m_piv * s_m
    return pack(thp, covp, c2min)


def compare_models(d, m, cov_d, sim_cov=None, gamma_max: float = 10.) -> Dict[str, Dict]:
    """M0, M1 and M2 on the same data, and their chi2 differences.

    Returns:
        Dict with 'M0', 'M1', 'M2' (fit_mass_model results) and 'dchi2_M0_M1', 'dchi2_M0_M2', 'dchi2_M1_M2'
        (chi2 of the first minus chi2 of the second: positive when the second fits better).
    """
    out = {k: fit_mass_model(d, m, cov_d, k, sim_cov=sim_cov, gamma_max=gamma_max) for k in ('M0', 'M1', 'M2')}
    for a, b in (('M0', 'M1'), ('M0', 'M2'), ('M1', 'M2')):
        out[f'dchi2_{a}_{b}'] = out[a]['chi2'] - out[b]['chi2']
    return out


def joint_design(M: np.ndarray, R0: np.ndarray, shape: str = 'free') -> Tuple[np.ndarray, List[str]]:
    """Design matrix of data[r, k] = alpha M[r, k] - c(R_r), flattened r-major.

    Args:
        M: Simulated values (nR, K).
        R0: Radii of the nR bins.
        shape: 'free' (one c per bin), 'const' (c(R) = c0) or 'invR2' (c(R) = b / R0^2).
    """
    nR, K = M.shape
    rows = np.repeat(np.arange(nR), K)
    if shape == 'free':
        C = np.zeros((nR * K, nR))
        C[np.arange(nR * K), rows] = -1.
        names = [f'c_R{r}' for r in range(nR)]
    elif shape == 'const':
        C, names = -np.ones((nR * K, 1)), ['c0']
    elif shape == 'invR2':
        C, names = -(1. / np.asarray(R0, dtype=float)**2)[rows][:, None], ['b']
    else:
        raise ValueError(f"unknown c(R) shape {shape!r}")
    return np.hstack([M.reshape(-1, 1), C]), ['alpha'] + names


def fit_alpha_cR(D: np.ndarray, M: np.ndarray, cov, R0: np.ndarray, shape: str = 'free') -> Dict:
    """One alpha and an offset c(R) across radial bins and mass bins: D[r, k] = alpha M[r, k] - c(R_r).

    Args:
        D, M: Data and simulated values (nR, K).
        cov: Data standard errors (nR, K) or covariance of D.ravel() (nR K, nR K).
        R0: Radii (nR,).
        shape: 'free', 'const' or 'invR2' (joint_design).

    Returns:
        fit_linear's dict with 'names'.
    """
    D = np.asarray(D, dtype=float)
    X, names = joint_design(np.asarray(M, dtype=float), R0, shape)
    e = np.asarray(cov, dtype=float)
    f = fit_linear(D.ravel(), X, e.ravel() if e.shape == D.shape else e)
    f['names'] = names
    return f


def radial_shape_test(D, M, cov, R0) -> Dict:
    """c(R) free against c(R) constant and c(R) = b / R0^2, each a refit of the joint model.

    For a linear model the chi2 increase of a constrained refit equals the chi2 of the free c(R) against that shape
    with its marginal covariance; dchi2 has nR - 1 degrees of freedom.

    Returns:
        Dict with 'free', 'const', 'invR2' (fit_alpha_cR results), dchi2_const, dchi2_invR2 (against free),
        pte_const, pte_invR2 (of those dchi2) and preferred ('const' or 'invR2', the lower chi2).
    """
    out = {s: fit_alpha_cR(D, M, cov, R0, s) for s in ('free', 'const', 'invR2')}
    nR = np.asarray(R0).size
    for s in ('const', 'invR2'):
        out[f'dchi2_{s}'] = out[s]['chi2'] - out['free']['chi2']
        out[f'pte_{s}'] = pte(out[f'dchi2_{s}'], nR - 1)
    out['preferred'] = 'const' if out['const']['chi2'] <= out['invR2']['chi2'] else 'invR2'
    return out


##################################################################################
# Inputs

def read_csv(path: str) -> List[Dict[str, str]]:
    """Rows of a CSV whose comment lines start with '#'."""
    with open(path) as f:
        return list(csv.DictReader(ln for ln in f if not ln.startswith('#')))


def _profiles(rows: List[Dict[str, str]], key: Callable, cols: Sequence[str]) -> Dict[Tuple, Dict[str, np.ndarray]]:
    groups: Dict[Tuple, List[Dict[str, str]]] = {}
    for r in rows:
        groups.setdefault(key(r), []).append(r)
    out = {}
    for k, g in groups.items():
        g = sorted(g, key=lambda r: float(r['R0']))
        out[k] = {c: np.array([float(r[c]) for r in g]) for c in ('R0',) + tuple(cols)}
    return out


def load_data_profiles(path: str) -> Dict[Tuple, Dict[str, np.ndarray]]:
    """Data profiles keyed (sample, selection, zero_v, map): R0, y, y_err, tau, tau_err (sorted by R0)."""
    return _profiles(read_csv(path), lambda r: (r['sample'], r['selection'], r['zero_v'], r['map']),
                     ('y', 'y_err', 'tau', 'tau_err'))


def load_sim_profiles(path: str, beam: str) -> Dict[Tuple, Dict[str, np.ndarray]]:
    """Simulated profiles at one beam keyed (target, variant, sim, selection) (sorted by R0)."""
    rows = [r for r in read_csv(path) if r['beam'] == beam]
    return _profiles(rows, lambda r: (r['target'], r['variant'], r['sim'], r['selection']),
                     ('y', 'y_boot_std', 'tau', 'tau_boot_std', 'tau_ksz', 'tau_ksz_boot_std'))


def sim_family(sim: str) -> str:
    """A simulation's name without its snapshot suffix (FLAMINGO_L1_m9_67 -> FLAMINGO_L1_m9)."""
    return re.sub(r'_\d+$', '', sim)


def data_block(data: Dict, sample: str, case: Dict, cfg: Dict) -> Optional[Dict[str, np.ndarray]]:
    """Per-bin data of the thirds (nR, K) and of the full sample (nR,) for one case; None if a row set is missing."""
    dc = cfg['data']
    v, e = DATA_COLS[case['tracer']]
    th = [data.get((sample, s, case['zero_v'], case['map'])) for s in dc['thirds']]
    full = data.get((sample, dc['full_selection'], dc['full_zero_v'], case['map']))
    if full is None or any(t is None for t in th):
        return None
    for t in th:
        if not np.allclose(t['R0'], full['R0']):
            raise ValueError(f"{sample}: R0 grids of the thirds and the full sample differ")
    return {'R0': full['R0'], 'D': np.stack([t[v] for t in th], axis=1), 'E': np.stack([t[e] for t in th], axis=1),
            'full': full[v], 'full_err': full[e]}


def sim_block(sims: Dict, target: str, variant: str, sim: str, quantity: str,
              thirds: Sequence[str]) -> Optional[Dict[str, np.ndarray]]:
    """Per-bin simulated thirds (nR, K) and their bootstrap errors; None if a third is missing."""
    v, e = SIM_COLS[quantity]
    th = [sims.get((target, variant, sim, s)) for s in thirds]
    if any(t is None for t in th):
        return None
    return {'R0': th[0]['R0'], 'M': np.stack([t[v] for t in th], axis=1), 'S': np.stack([t[e] for t in th], axis=1)}


def sum_err(E: np.ndarray, mode: str = 'quadrature') -> np.ndarray:
    """Error of a sum over bins (axis 0): quadrature (independent bins) or linear (fully correlated)."""
    if mode == 'quadrature':
        return np.sqrt(np.sum(E**2, axis=0))
    if mode == 'linear':
        return np.sum(E, axis=0)
    raise ValueError(f"sim_sum_err {mode!r}: quadrature or linear")


def cases(cfg: Dict) -> List[Dict]:
    """The (tracer, map, data zero_v, simulated quantity) combinations of the config."""
    out = []
    dc = cfg['data']
    for tracer, quantities in cfg['tracers'].items():
        if tracer == 'y':
            out += [{'tracer': 'y', 'map': mp, 'zero_v': dc['y_zero_v'], 'sim_quantity': q}
                    for mp in dc['maps'] for q in quantities]
        elif tracer == 'tau':
            out += [{'tracer': 'tau', 'map': dc['tau_map'], 'zero_v': zv, 'sim_quantity': q}
                    for zv in dc['tau_zero_v'] for q in quantities]
        else:
            raise ValueError(f"unknown tracer {tracer!r}")
    return out


def check_tau_maps(data: Dict, cfg: Dict, samples: Sequence[str]) -> List[str]:
    """Notes where a sample's tau differs between the tau map and the other maps (tau should not depend on it)."""
    dc, notes = cfg['data'], []
    for s in samples:
        for sel in list(dc['thirds']) + [dc['full_selection']]:
            for zv in (list(dc['tau_zero_v']) if sel != dc['full_selection'] else [dc['full_zero_v']]):
                ref = data.get((s, sel, zv, dc['tau_map']))
                for mp in dc['maps']:
                    other = data.get((s, sel, zv, mp))
                    if ref is not None and other is not None and not (
                            np.allclose(ref['tau'], other['tau'], rtol=1e-6, atol=0.)
                            and np.allclose(ref['tau_err'], other['tau_err'], rtol=1e-6, atol=0.)):
                        notes.append(f"{s} {sel} {zv}: tau on {mp} differs from {dc['tau_map']}")
    return notes


##################################################################################
# Rows

def _fit_cols(prefix: str, f: Dict, full: float, full_err: float) -> Dict:
    ok = full > 0
    flag = '; '.join(x for x in (f['flag'], '' if ok else 'full-sample sum <= 0: c/full not given') if x)
    return {f'{prefix}_alpha': f['alpha'], f'{prefix}_alpha_err': f['alpha_err'], f'{prefix}_c': f['c'],
            f'{prefix}_c_err': f['c_err'], f'{prefix}_c_over_full': f['c'] / full if ok else np.nan,
            f'{prefix}_c_over_full_err': f['c_err'] / full if ok else np.nan, f'{prefix}_corr_alpha_c': f['corr'],
            f'{prefix}_chi2': f['chi2'], f'{prefix}_dof': f['dof'], f'{prefix}_pte': f['pte'],
            f'{prefix}_method': f['method'], f'{prefix}_converged': str(bool(f['converged'])),
            f'{prefix}_flag': flag}


def _model_cols(prefix: str, cm: Dict) -> Dict:
    out = {}
    for k in ('M0', 'M1', 'M2'):
        f = cm[k]
        out.update({f'{prefix}_{k}_alpha': f['alpha'], f'{prefix}_{k}_alpha_err': f['alpha_err']})
        if k == 'M1':
            out.update({f'{prefix}_M1_c': f['c'], f'{prefix}_M1_c_err': f['c_err']})
        if k == 'M2':
            out.update({f'{prefix}_M2_gamma': f['gamma'], f'{prefix}_M2_gamma_err': f['gamma_err'],
                        f'{prefix}_M2_corr_alpha_gamma': f['corr'], f'{prefix}_M2_sim_piv': f['m_piv']})
        out.update({f'{prefix}_{k}_chi2': f['chi2'], f'{prefix}_{k}_dof': f['dof'], f'{prefix}_{k}_pte': f['pte']})
    for a, b in (('M0', 'M1'), ('M0', 'M2'), ('M1', 'M2')):
        out[f'{prefix}_dchi2_{a}_{b}'] = cm[f'dchi2_{a}_{b}']
    out[f'{prefix}_flag'] = '; '.join(f"{k}: {cm[k]['flag']}" for k in ('M0', 'M1', 'M2') if cm[k]['flag'])
    return out


def build(cfg: Dict, data: Dict, sims: Dict, samples: Sequence[str]) -> Dict[str, List[Dict]]:
    """All fits. Returns tables: sums, models, radial_perbin, radial_joint, radial_shape, and the missing list."""
    dc, rmin = cfg['data'], float(cfg['range']['r_min'])
    gmax = float(cfg.get('models', {}).get('gamma_max', 10.))
    mode = cfg.get('sim_sum_err', 'quadrature')
    radial_tracers = cfg.get('radial', {}).get('tracers', ['y'])
    T = {k: [] for k in ('sums', 'models', 'radial_perbin', 'radial_joint', 'radial_shape')}
    missing: List[str] = []
    for sample in samples:
        pair = cfg['pairs'][sample]
        target = pair['target']
        families = sorted({k[2] for k in sims if k[0] == target})
        for vlabel, svariant in pair['variants'].items():
            avail = sorted({k[2] for k in sims if k[0] == target and k[1] == svariant
                            and all((target, svariant, k[2], s) in sims for s in dc['thirds'])})
            for sm in families:
                if sm not in avail:
                    missing.append(f"{sample} {vlabel} ({target} {svariant}): no thirds for {sm}")
            for case in cases(cfg):
                db = data_block(data, sample, case, cfg)
                if db is None:
                    missing.append(f"{sample} {case['tracer']} {case['map']} {case['zero_v']}: no data rows")
                    continue
                flags = [f for f in (pair.get('flag'), cfg.get('sample_flags', {}).get(sample, {}).get(case['tracer']))
                         if f]
                mask = db['R0'] >= rmin - 1e-9
                T.setdefault('R0_all', db['R0'])
                d, e = db['D'][mask].sum(axis=0), sum_err(db['E'][mask])
                full, full_err = float(db['full'][mask].sum()), float(np.sqrt(np.sum(db['full_err'][mask]**2)))
                for sm in avail:
                    sb = sim_block(sims, target, svariant, sm, case['sim_quantity'], dc['thirds'])
                    if not np.allclose(sb['R0'], db['R0']):
                        raise ValueError(f"{sample}/{sm}: data and simulated R0 grids differ")
                    m, s = sb['M'][mask].sum(axis=0), sum_err(sb['S'][mask], mode)
                    meta = {'tracer': case['tracer'], 'sample': sample, 'target': target, 'variant': vlabel,
                            'sim_variant': svariant, 'sim': sm, 'sim_family': sim_family(sm), 'map': case['map'],
                            'data_zero_v': case['zero_v'], 'sim_quantity': case['sim_quantity'],
                            'flag': '; '.join(flags)}
                    row = dict(meta)
                    for k in range(d.size):
                        row.update({f'data_k{k}': d[k], f'data_err_k{k}': e[k], f'sim_k{k}': m[k],
                                    f'sim_err_k{k}': s[k], f'ratio_k{k}': d[k] / m[k]})
                    row.update(full=full, full_err=full_err)
                    row.update(_fit_cols('diag', fit_mass_model(d, m, e, 'M1'), full, full_err))
                    row.update(_fit_cols('effvar', fit_mass_model(d, m, e, 'M1', sim_cov=s), full, full_err))
                    row['jointcov_status'] = JOINTCOV_STATUS
                    T['sums'].append(row)
                    mrow = dict(meta)
                    mrow.update(_model_cols('diag', compare_models(d, m, e, gamma_max=gmax)))
                    mrow.update(_model_cols('effvar', compare_models(d, m, e, sim_cov=s, gamma_max=gmax)))
                    T['models'].append(mrow)
                    if case['tracer'] not in radial_tracers:
                        continue
                    T['radial_perbin'] += perbin_rows(meta, db, sb)
                    jr, sr = joint_rows(meta, db, sb, mask)
                    T['radial_joint'] += jr
                    T['radial_shape'].append(sr)
    T['missing'] = missing
    return T


def perbin_rows(meta: Dict, db: Dict, sb: Dict) -> List[Dict]:
    """M1 (diagonal data errors) in each radial bin alone."""
    out = []
    for r, R0 in enumerate(db['R0']):
        f = fit_mass_model(db['D'][r], sb['M'][r], db['E'][r], 'M1')
        yf = float(db['full'][r])
        ok = yf > 0
        out.append({**meta, 'R0': R0, 'alpha': f['alpha'], 'alpha_err': f['alpha_err'], 'c': f['c'],
                    'c_err': f['c_err'], 'full': yf, 'full_err': float(db['full_err'][r]),
                    'c_over_full': f['c'] / yf if ok else np.nan, 'c_over_full_err': f['c_err'] / yf if ok else np.nan,
                    'corr_alpha_c': f['corr'], 'chi2': f['chi2'], 'dof': f['dof'], 'pte': f['pte'],
                    'bin_flag': '' if ok else 'full-sample value <= 0: c/full not given'})
    return out


def joint_rows(meta: Dict, db: Dict, sb: Dict, mask: np.ndarray) -> Tuple[List[Dict], Dict]:
    """One alpha and a free c(R) over the outer bins (diagonal data errors), and the c(R) shape test."""
    R0 = db['R0'][mask]
    D, M, E = db['D'][mask], sb['M'][mask], db['E'][mask]
    t = radial_shape_test(D, M, E, R0)
    fr, fc, fi = t['free'], t['const'], t['invR2']
    c, ce = fr['p'][1:], np.sqrt(np.diag(fr['cov'])[1:])
    rows = []
    for r in range(R0.size):
        yf = float(db['full'][mask][r])
        ok = yf > 0
        rows.append({**meta, 'R0': R0[r], 'alpha': fr['p'][0], 'alpha_err': float(np.sqrt(fr['cov'][0, 0])),
                     'c': c[r], 'c_err': ce[r], 'full': yf, 'c_over_full': c[r] / yf if ok else np.nan,
                     'c_over_full_err': ce[r] / yf if ok else np.nan, 'c_const_fit': fc['p'][1],
                     'c_invR2_fit': fi['p'][1] / R0[r]**2,
                     'bin_flag': '' if ok else 'full-sample value <= 0: c/full not given'})
    shape = {**meta, 'n_bins': R0.size, 'R0_bins': ' '.join(f'{x:g}' for x in R0),
             'free_alpha': fr['p'][0], 'free_alpha_err': float(np.sqrt(fr['cov'][0, 0])), 'free_chi2': fr['chi2'],
             'free_dof': fr['dof'], 'free_pte': fr['pte'],
             'const_alpha': fc['p'][0], 'const_c0': fc['p'][1], 'const_c0_err': float(np.sqrt(fc['cov'][1, 1])),
             'const_c0_over_full_mean': fc['p'][1] / float(np.mean(db['full'][mask])),
             'const_chi2': fc['chi2'], 'const_dof': fc['dof'], 'dchi2_const': t['dchi2_const'],
             'pte_const': t['pte_const'],
             'invR2_alpha': fi['p'][0], 'invR2_b': fi['p'][1], 'invR2_b_err': float(np.sqrt(fi['cov'][1, 1])),
             'invR2_chi2': fi['chi2'], 'invR2_dof': fi['dof'], 'dchi2_invR2': t['dchi2_invR2'],
             'pte_invR2': t['pte_invR2'], 'chi2_invR2_minus_const': fi['chi2'] - fc['chi2'],
             'preferred': t['preferred']}
    return rows, shape


##################################################################################
# The full sample's random term subtracted from every third

def _load_npz(path: str) -> Dict:
    with np.load(path, allow_pickle=False) as f:
        out = {k: f[k] for k in f.files if k != 'boot_samples'}
    out['map_tags'] = [str(x) for x in out['map_tags']]
    return out


def random_term_rows(cfg: Dict, data: Dict, T: Dict, samples: Sequence[str]) -> Tuple[List[Dict], List[Dict]]:
    """The full sample's random stack subtracted from every third, against the full sample's y and the fitted c.

    Reads the data, random and difference stacks of tsz_stack.py (config random_term) and first verifies, per sample
    and y map, that data - random reproduces the difference stack and the y of the data table, for the full sample
    and each third (relative to max |table y|, below random_term.verify_rtol).

    Returns:
        (rows: per sample, y map and bin, plus a 'sum' row over R0 >= r_min; the input file records).

    Raises:
        ValueError: If a stack file lacks a map, the radii differ, or data - random does not reproduce the table.
    """
    rc, dc = cfg['random_term'], cfg['data']
    rmin, rtol = float(cfg['range']['r_min']), float(rc.get('verify_rtol', 1e-4))
    hc = cfg['headline']
    rows, inputs = [], []
    for s in samples:
        cat = rc['cats'][s]
        d = rc['stack_dir'].format(sample=s)
        path = lambda key, sel=None: os.path.join(d, rc[key].format(cat=cat, sel=sel))
        files = {'data': path('data'), 'random': path('random'), 'difference': path('difference')}
        for sel in dc['thirds']:
            files[f'data_{sel}'] = path('data_third', sel)
            files[f'difference_{sel}'] = path('third_difference', sel)
        st = {k: _load_npz(p) for k, p in files.items()}
        inputs += [R.file_record(p) for p in files.values()]
        Rn = st['random']
        radii = Rn['RApArcmin']
        n = radii.size
        mask = radii >= rmin - 1e-9
        v = headline_variant(cfg, s)
        for mp in dc['maps']:
            if any(mp not in x['map_tags'] for x in st.values()):
                raise ValueError(f"{s}: a stack file in {d} has no map {mp}")
            k = {key: x['map_tags'].index(mp) for key, x in st.items()}
            r = Rn['profile'][k['random']]
            tab_full = data[(s, dc['full_selection'], dc['full_zero_v'], mp)]
            if not np.allclose(tab_full['R0'], radii):
                raise ValueError(f"{s} {mp}: stack radii differ from the table's")
            dev = [np.max(np.abs(st['data']['profile'][k['data']] - r - tab_full['y'])),
                   np.max(np.abs(st['difference']['profile'][k['difference']] - tab_full['y']))]
            scale = [np.max(np.abs(tab_full['y']))] * 2
            for sel in dc['thirds']:
                ty = data[(s, sel, dc['y_zero_v'], mp)]['y']
                dev += [np.max(np.abs(st[f'data_{sel}']['profile'][k[f'data_{sel}']] - r - ty)),
                        np.max(np.abs(st[f'difference_{sel}']['profile_b'][k[f'difference_{sel}']] - ty))]
                scale += [np.max(np.abs(ty))] * 2
            rel = float(np.max(np.array(dev) / np.array(scale)))
            if not rel < rtol:
                raise ValueError(f"{s} {mp}: data - random does not reproduce the table y (max rel. dev. {rel:.2e})")
            kk = k['random']
            C = Rn[rc.get('cov', 'cov_jk')][kk * n:(kk + 1) * n, kk * n:(kk + 1) * n]
            key = lambda x: (x['sample'] == s and x['variant'] == v and x['tracer'] == 'y' and x['map'] == mp
                             and x['data_zero_v'] == dc['y_zero_v'] and x['sim_quantity'] == 'y'
                             and sim_family(x['sim']) == hc['sim_family'])
            srow = next((x for x in T['sums'] if key(x)), None)
            pb = {x['R0']: x for x in T['radial_perbin'] if key(x)}
            jt = {x['R0']: x for x in T['radial_joint'] if key(x)}
            base = {'sample': s, 'map': mp, 'random_positions': json.loads(str(Rn['meta'])).get('positions'),
                    'n_random': int(Rn['n_union']) if 'n_union' in Rn else None,
                    'sim': srow['sim'] if srow else '', 'variant': v, 'verify_max_rel_dev': rel}
            fs, fse = float(tab_full['y'][mask].sum()), float(np.sqrt(np.sum(tab_full['y_err'][mask]**2)))
            rs, rse = float(r[mask].sum()), float(np.sqrt(np.sum(C[np.ix_(mask, mask)])))
            c = srow['diag_c'] if srow else np.nan
            rows.append({**base, 'bin': f'sum R0>={rmin:g}', 'R0': np.nan, 'random': rs, 'random_err': rse,
                         'random_snr': rs / rse, 'full_y': fs, 'full_y_err': fse, 'random_over_full_y': rs / fs,
                         'c': c, 'random_over_c': rs / c, 'c_joint': np.nan, 'random_over_c_joint': np.nan})
            for i, R0 in enumerate(radii):
                re_ = float(np.sqrt(C[i, i]))
                cp = pb[R0]['c'] if R0 in pb else np.nan
                cj = jt[R0]['c'] if R0 in jt else np.nan
                rows.append({**base, 'bin': f'{R0:g}', 'R0': R0, 'random': r[i], 'random_err': re_,
                             'random_snr': r[i] / re_, 'full_y': tab_full['y'][i], 'full_y_err': tab_full['y_err'][i],
                             'random_over_full_y': r[i] / tab_full['y'][i], 'c': cp, 'random_over_c': r[i] / cp,
                             'c_joint': cj, 'random_over_c_joint': r[i] / cj})
    return rows, inputs


##################################################################################
# Check against the quick fit

def check_targets(sums: List[Dict], cfg: Dict) -> Tuple[List[Dict], List[str]]:
    """Compare the diag_ M1 fits of tracer y with the config's target numbers.

    Targets of samples that were not run are skipped (printed), but if targets are configured and none is
    evaluated, that is a failure too.

    Returns:
        (rows of target against computed, list of failures; empty if all agree within the tolerances).
    """
    ck = cfg.get('check', {})
    tol, out, bad = ck.get('tol', {}), [], []
    run_samples = {r['sample'] for r in sums}
    for t in ck.get('targets', []):
        if t['sample'] not in run_samples:
            print(f"[mass_differential] check: {t['sample']} not run (--samples): its target skipped")
            continue
        hit = [r for r in sums if r['tracer'] == 'y' and r['sim_quantity'] == 'y' and r['sample'] == t['sample']
               and r['variant'] == t['variant'] and r['map'] == t['map'] and r['sim'] == t['sim']]
        lab = f"{t['sample']} {t['variant']} {t['map']} {t['sim']}"
        if len(hit) != 1:
            bad.append(f"{lab}: {len(hit)} computed rows")
            continue
        for q in ('alpha', 'alpha_err', 'c_over_full', 'c_over_full_err', 'chi2'):
            if q not in t:
                continue
            got = hit[0][f'diag_{q}']
            ok = abs(got - t[q]) <= tol.get(q, 0.01) + 1e-9
            out.append({'sample': t['sample'], 'variant': t['variant'], 'map': t['map'], 'sim': t['sim'],
                        'quantity': q, 'target': t[q], 'computed': got, 'tolerance': tol.get(q, 0.01),
                        'agrees': str(ok)})
            if not ok:
                bad.append(f"{lab}: {q} = {got:.4f}, target {t[q]} (tolerance {tol.get(q, 0.01)})")
    if ck.get('targets') and not out:
        bad.append('no check target evaluated (none of the target samples was run): the check would be vacuous')
    return out, bad


##################################################################################
# Outputs

def headline_rows(T: Dict, cfg: Dict) -> List[Dict]:
    """Per sample: the headline simulation family and variant, y on each map and tau, both error treatments."""
    hc = cfg['headline']
    rej = float(cfg.get('radial', {}).get('reject_pte', 0.01))
    out = []
    for r in T['sums']:
        if sim_family(r['sim']) != hc['sim_family'] or r['variant'] != headline_variant(cfg, r['sample']):
            continue
        if r['tracer'] == 'tau' and r['data_zero_v'] != hc.get('tau_zero_v', 'subset_mean'):
            continue
        mr = next(x for x in T['models'] if all(x[k] == r[k] for k in ('tracer', 'sample', 'variant', 'sim', 'map',
                                                                          'data_zero_v', 'sim_quantity')))
        sh = next((x for x in T['radial_shape'] if all(x[k] == r[k] for k in ('tracer', 'sample', 'variant', 'sim',
                                                                                'map', 'data_zero_v',
                                                                                'sim_quantity'))), None)
        out.append({**{k: r[k] for k in ('sample', 'variant', 'sim', 'tracer', 'map', 'data_zero_v', 'sim_quantity')},
                    **{f'{p}_{q}': r[f'{p}_{q}'] for p in ('diag', 'effvar')
                       for q in ('alpha', 'alpha_err', 'c_over_full', 'c_over_full_err', 'chi2')},
                    **{'diag_dchi2_M0_M1': mr['diag_dchi2_M0_M1'], 'diag_dchi2_M1_M2': mr['diag_dchi2_M1_M2'],
                       'diag_M2_gamma': mr['diag_M2_gamma'], 'diag_M2_gamma_err': mr['diag_M2_gamma_err'],
                       'effvar_dchi2_M1_M2': mr['effvar_dchi2_M1_M2'],
                       'cR_preferred': cr_preferred(sh, rej) if sh else '',
                       'cR_pte_const': sh['pte_const'] if sh else None,
                       'cR_pte_invR2': sh['pte_invR2'] if sh else None,
                       'cR_chi2_invR2_minus_const': sh['chi2_invR2_minus_const'] if sh else None,
                       'flag': '; '.join(x for x in (r['flag'], f"diag: {mr['diag_flag']}" if mr['diag_flag'] else '',
                                                     f"effvar: {mr['effvar_flag']}" if mr['effvar_flag'] else '')
                                         if x)}})
    return out


def cr_preferred(sh: Dict, reject_pte: float = 0.01) -> str:
    """The lower-chi2 c(R) shape, marked '(both rejected)' when both shapes have PTE below reject_pte."""
    both = sh['pte_const'] < reject_pte and sh['pte_invR2'] < reject_pte
    return sh['preferred'] + (' (both rejected)' if both else '')


def headline_variant(cfg: Dict, sample: str) -> str:
    v = cfg['pairs'][sample]['variants']
    return cfg['headline']['variant'] if cfg['headline']['variant'] in v else next(iter(v))


CAVEATS = ("Errors ignore bin-to-bin and third-to-third correlations (the jackknife cov_jk_joint of the thirds exists "
           "upstream in the stack files, not in these tables), so chi2, PTEs and Delta chi2 are indicative only. "
           "c absorbs any additive term common to the thirds, including the shared random correction: each third is "
           "its data stack minus the FULL sample's random stack r_full, so c = c_raw + r_full (random_term table).")
SUMS_NOTE = ("Fits across the three stellar-mass thirds k, sums over R0 >= {r_min}' (the v2 filter (`DSigma_lensing`)): "
             "data_k = alpha sim_k - c (M1). data_k, sim_k: the sums; data_err: sqrt(sum of the per-bin diagonal errors "
             "squared); sim_err: the per-bin bootstrap std combined in {mode}; ratio_k = data_k / sim_k; full: the full "
             "sample's sum (zero_v {full_zero_v}). diag_: data errors only (closed-form least squares); effvar_: "
             "data and simulation errors, chi2 with the effective variance sigma_data^2 + alpha^2 sigma_sim^2 "
             "minimised directly (not iterated), Hessian errors. c_over_full = c / full, its error c_err / full (the "
             "full sample's own error not propagated; not given if full <= 0). jointcov_: a covariance across the "
             "thirds, not in these tables, so not run. " + CAVEATS + " tau: the data's tau = T_kSZ / (r_V T_CMB "
             "v_los / c) with v_los = 300 km/s, the simulations' tau the true one, tau_ksz the simulated kSZ estimator "
             "with each sample's true rms velocity: alpha for tau includes that normalisation and is not expected to "
             "be 1. Provisional.")
MODELS_NOTE = ("Model comparison on the same sums: M0 data_k = alpha sim_k (2 dof); M1 data_k = alpha sim_k - c (1 dof); "
               "M2 data_k = alpha sim_piv (sim_k / sim_piv)^gamma, sim_piv the geometric mean of the three simulated "
               "sums (alpha = data/simulation at the pivot; gamma = 1 is M0; 1 dof; fitted inside |gamma| <= "
               "gamma_max, a minimum at the bound flagged). dchi2_A_B = chi2_A - chi2_B (positive: B fits better). M1 "
               "and M2 have the same number of parameters. diag_/effvar_ as in sums. Errors ignore bin-to-bin and "
               "third-to-third correlations: chi2 and Delta chi2 are indicative only.")
PERBIN_NOTE = ("M1 in each radial bin alone ({n_all} R0 bins), diagonal data errors; c_over_full = c / the full "
               "sample's value in that bin, not given where that value is <= 0 (bin_flag). c includes the bin's "
               "random term r_full(R) (random_term table).")
JOINT_NOTE = ("One alpha and a free c(R) per bin over R0 >= {r_min}' ({n_outer} bins x 3 thirds, diagonal data "
              "errors): c(R) and c(R)/full(R); c_const_fit and c_invR2_fit: c(R) of the refits with c(R) = c0 and "
              "c(R) = b / R0^2. c(R) includes r_full(R).")
SHAPE_NOTE = ("c(R) shape test: the joint model refitted with c(R) = c0 (const) and c(R) = b / R0^2 (invR2, the "
              "far-field response of the filter to a central point source; the exact beam-convolved response is not "
              "used). dchi2_* = chi2 of the refit - chi2 of the free c(R) fit, pte_* with n_bins - 1 dof; preferred: "
              "the lower chi2 of the two, a relative statement only: pte_* says whether either shape is acceptable "
              "at all. const_c0_over_full_mean: c0 / the mean of the full sample's values over the bins. The errors "
              "ignore the strong bin-to-bin correlations of the profiles, so these chi2 and PTEs are indicative only, "
              "this test most of all; c(R) also carries the shared random term r_full(R).")
RANDOM_NOTE = ("The full sample's random stack (positions random-s1+s2) subtracted from every third, per bin and summed "
               "over R0 >= {r_min}'; error from its jackknife covariance (cov_jk: diagonal per bin, the full block for "
               "the sum). The thirds are d_k - r_full, so in data_k = alpha sim_k - c the fitted c = c_raw + r_full: "
               "random_over_c is the share of c that is this common term. c: the {fam} {var} diag_ fit (sum: sums; "
               "bins: radial_perbin; c_joint: radial_joint). verify_max_rel_dev: max |data - random - table y| / "
               "max |table y| over the full sample and the three thirds (must be below {rtol:g}).")

README = """# Mass-differential test, step 1 (quick fit made a script)

Written by `desi/spec_Y3/tsz_mass_differential.py` (branch `tsz`), config `{config}`, on {date}. Provisional.
All stacks use the v2 filter (`DSigma_lensing`).

## Inputs (read only)

- data: `{data_csv}` (tsz_ksz_ratio.py): per-bin y, y_err, tau, tau_err; thirds `mstar-bin{{0,1,2}}of3`, rows with
  zero_v `{y_zero_v}` for y (y does not depend on it), `{tau_zero_v}` for tau (both carried); the full sample's rows
  with zero_v `{full_zero_v}`; tau read from the `{tau_map}` rows ({tau_map_note}).
- simulations: `{sim_csv}` (tsz_ksz_ratio_sims.py), beam `{beam}`: y, tau (direct), tau_ksz (simulated kSZ estimator)
  and their bootstrap std per bin.
- random term: the data, random-s1+s2 and difference stacks in `{stack_dir}` (tsz_stack.py), checked against the y of
  the data table before use.
- pairing (data sample: target, variants): {pairs}

## Definitions

- Sums over R0 >= {r_min}' ({n_outer} of the {n_all} bins). Data error of a sum: sqrt(sum of the per-bin diagonal
  errors squared); simulation error of a sum: the per-bin bootstrap std in {mode}.
- M0: data_k = alpha sim_k. M1: data_k = alpha sim_k - c (the quick fit). M2: data_k = alpha sim_piv (sim_k /
  sim_piv)^gamma, sim_piv the geometric mean of the three simulated sums (never fitted in log space; needs all
  sim_k > 0; fitted inside |gamma| <= {gamma_max:g}, a minimum at the bound flagged, with Fisher errors). M2 starts
  from the best point of a grid of 201 gamma values over [-{gamma_max:g}, {gamma_max:g}], alpha by least squares at
  each, then Nelder-Mead. With three thirds, M1 and M2 both have 1 dof; dchi2_M1_M2 = chi2(M1) - chi2(M2).
- c_over_full = c / (the full sample's sum); its error is c_err / full (the full sample's error not propagated;
  not given where full <= 0).
- tau: the data's tau = T_kSZ / (r_V T_CMB v_los / c), v_los = 300 km/s; the simulations' tau is the true optical
  depth and tau_ksz uses each sample's true rms velocity, so alpha for tau carries that normalisation (r_V and the
  velocity scale) and is not expected to be 1.

## Caveats

- Every error here ignores bin-to-bin and third-to-third correlations: the data errors are the diagonals of the
  table, while the jackknife covariance of the thirds (`cov_jk_joint`) exists upstream in the stack files. chi2,
  PTEs and Delta chi2 are therefore indicative only, the radial shape test most of all (neighbouring bins of these
  profiles are strongly correlated).
- c absorbs any additive term common to the three thirds. One is known: each third is its data stack minus the FULL
  sample's random stack (d_k - r_full), so c = c_raw + r_full. `random_term` gives r_full against c.

## Error treatments (column prefixes)

- `diag_`: data diagonal errors only; the simulations exact. Closed-form weighted least squares for M0 and M1.
- `effvar_`: data and simulation errors. The chi2 with the effective variance sigma_data,k^2 + (d model / d sim_k)^2
  sigma_sim,k^2 (alpha^2 sigma_sim^2 for M0 and M1) is minimised directly over all parameters (Nelder-Mead from the
  diag_ solution, restarted once): a proper effective-variance fit, not iterated reweighting. Errors: 2 H^-1 from the
  numerical Hessian of chi2 at the minimum (the Fisher matrix if H is not positive definite; flagged).
- `jointcov_`: the fit functions take a full covariance in place of errors; the input tables hold no covariance across
  the thirds, so this treatment is not run (`jointcov_status`).

## Per radial bin

- `radial_perbin`: M1 in each of the {n_all} bins alone (diagonal errors); c/full(R) not given where the full sample's
  value is <= 0 (LRG_z1, for example, is negative in the two inner bins).
- `radial_joint`, `radial_shape`: one alpha and a free c(R) over the {n_outer} outer bins ({n_points} points,
  {n_par} parameters), refitted with c(R) = c0 and with c(R) = b / R0^2 (what a central point source gives far from
  the beam; the exact beam-convolved response of the filter is not used); chi2 of each and the increase over the free
  fit. `preferred` only ranks the two shapes; `pte_const` and `pte_invR2` say whether either is acceptable (in
  `headline`, '(both rejected)' when both are below {reject:g}).

## Tables

{tables}

## Check

Before anything is written, the run reproduces the quick fit's numbers listed in the config (`check:`): tracer y,
the `diag_` M1 fit of the sums (alpha, c/full, chi2 and, where given, their errors) for the listed sample, variant,
map and simulation combinations only (LRG_z1, LRG_z2, LRG_z3). It does not test tau, `effvar_`, the models or the
radial fits (the unit tests cover those on synthetic data). A mismatch, or no target evaluated, stops the run:
`check.csv`.

## Flags and notes

{notes}
"""


def make_figures(T: Dict, cfg: Dict, samples: Sequence[str], root: str, copy_dir: Optional[str]) -> List[str]:
    """Per sample: data thirds against simulated thirds with the fitted lines; c(R)/full(R) against R0."""
    written = []
    hc, fams = cfg['headline'], cfg['figures']['sims']
    colours = plt.rcParams['axes.prop_cycle'].by_key()['color']
    tz = hc.get('tau_zero_v', 'subset_mean')
    panels = [('y', mp, cfg['data']['y_zero_v'], 'y') for mp in cfg['data']['maps']] + \
             [('tau', cfg['data']['tau_map'], tz, q) for q in cfg['tracers'].get('tau', [])]
    for s in samples:
        v = headline_variant(cfg, s)
        fig, axes = plt.subplots(1, len(panels), figsize=(4.2 * len(panels), 4.2))
        for ax, (tr, mp, zv, q) in zip(np.atleast_1d(axes), panels):
            xmax = 0.
            for i, fam in enumerate(fams):
                r = next((x for x in T['sums'] if x['sample'] == s and x['variant'] == v and x['tracer'] == tr
                          and x['map'] == mp and x['data_zero_v'] == zv and x['sim_quantity'] == q
                          and sim_family(x['sim']) == fam), None)
                if r is None:
                    continue
                col = colours[i % len(colours)]
                xs = np.array([r[f'sim_k{k}'] for k in range(3)])
                ys = np.array([r[f'data_k{k}'] for k in range(3)])
                ax.errorbar(xs, ys, xerr=[r[f'sim_err_k{k}'] for k in range(3)],
                            yerr=[r[f'data_err_k{k}'] for k in range(3)], fmt='o', color=col, ms=4,
                            label=f"{fam}: $\\alpha$={r['diag_alpha']:.2f}, c/full={r['diag_c_over_full']:.2f}")
                xmax = max(xmax, 1.15 * xs.max())
                xx = np.linspace(0., 1.15 * xs.max(), 50)
                ax.plot(xx, r['diag_alpha'] * xx - r['diag_c'], '-', color=col, lw=1)
                ax.plot(xx, r['effvar_alpha'] * xx - r['effvar_c'], ':', color=col, lw=1)
            if xmax > 0:
                ax.plot([0, xmax], [0, xmax], color='0.6', lw=0.8, ls='--', zorder=0)
            ax.axhline(0, color='0.8', lw=0.6, zorder=0)
            lab = 'y' if tr == 'y' else r'$\tau$'
            ax.set_xlabel(f"simulated {q} sum, thirds (R0 $\\geq$ {cfg['range']['r_min']}')")
            ax.set_ylabel(f"data {lab} sum, thirds")
            ax.set_title(f"{lab} {mp}" if tr == 'y' else f"{lab} ({zv}) vs sim {q}", fontsize=9)
            ax.legend(fontsize=6, loc='upper left')
        fig.suptitle(f"{s}, {v}: data thirds against simulated thirds, the v2 filter (DSigma_lensing); "
                     "solid: diag fit, dotted: effvar fit, dashed: 1:1", fontsize=9)
        fig.tight_layout()
        written += save_png(fig, os.path.join(root, 'figures', f'mass_differential_thirds_{s}'), root, copy_dir)
        # c(R) / full(R)
        maps = cfg['data']['maps']
        fig, axes = plt.subplots(1, len(maps), figsize=(5. * len(maps), 4.))
        for ax, mp in zip(np.atleast_1d(axes), maps):
            key = lambda x: (x['sample'] == s and x['variant'] == v and x['tracer'] == 'y' and x['map'] == mp
                             and sim_family(x['sim']) == hc['sim_family'])
            pb = [x for x in T['radial_perbin'] if key(x)]
            jt = [x for x in T['radial_joint'] if key(x)]
            sh = next((x for x in T['radial_shape'] if key(x)), None)
            if not jt or sh is None:
                continue
            R0p = np.array([x['R0'] for x in pb])
            ax.errorbar(R0p - 0.04, [x['c_over_full'] for x in pb], yerr=[x['c_over_full_err'] for x in pb],
                        fmt='o', mfc='none', color='C0', ms=4, label='M1 per bin alone')
            R0j = np.array([x['R0'] for x in jt])
            fj = np.array([x['full'] for x in jt])
            ax.errorbar(R0j + 0.04, [x['c_over_full'] for x in jt], yerr=[x['c_over_full_err'] for x in jt],
                        fmt='s', color='C1', ms=4, label=f"one $\\alpha$, free c(R): $\\chi^2$={sh['free_chi2']:.1f}/{sh['free_dof']}")
            ok = fj > 0
            ax.plot(R0j[ok], np.array([x['c_const_fit'] for x in jt])[ok] / fj[ok], '-', color='C2',
                    label=f"c = const: $\\Delta\\chi^2$={sh['dchi2_const']:.1f}")
            ax.plot(R0j[ok], np.array([x['c_invR2_fit'] for x in jt])[ok] / fj[ok], '--', color='C3',
                    label=f"c = b/R0$^2$: $\\Delta\\chi^2$={sh['dchi2_invR2']:.1f}")
            ax.axhline(0, color='0.8', lw=0.6)
            ax.set_xlabel("R0 [arcmin]")
            ax.set_ylabel("c(R) / y_full(R)")
            ax.set_title(f"y {mp}, {sh['sim']}", fontsize=9)
            ax.legend(fontsize=7)
        fig.suptitle(f"{s}, {v}: the offset c(R) relative to the full sample's y, the v2 filter (DSigma_lensing)",
                     fontsize=9)
        fig.tight_layout()
        written += save_png(fig, os.path.join(root, 'figures', f'mass_differential_cR_{s}'), root, copy_dir)
    return written


def save_png(fig, stem: str, root: str, copy_dir: Optional[str]) -> List[str]:
    """PNG inside root (temporary file, then renamed), copied the same way to copy_dir if given."""
    check_inside(stem, root)
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    tmp = f"{stem}.tmp{os.getpid()}.png"
    fig.savefig(tmp, format='png', bbox_inches='tight', dpi=120)
    os.replace(tmp, f"{stem}.png")
    written = [f"{stem}.png"]
    if copy_dir:
        os.makedirs(copy_dir, exist_ok=True)
        dst = os.path.join(copy_dir, os.path.basename(stem) + '.png')
        shutil.copy2(f"{stem}.png", dst + f".tmp{os.getpid()}")
        os.replace(dst + f".tmp{os.getpid()}", dst)
        written.append(dst)
    plt.close(fig)
    return written


def write_outputs(T: Dict, cfg: Dict, samples: Sequence[str], check_rows: List[Dict], notes: List[str],
                  figures: bool) -> List[str]:
    root = cfg['output']['out_dir']
    os.makedirs(root, exist_ok=True)
    dc = cfg['data']
    R0_all = np.asarray(T.get('R0_all', []))
    n_outer = int(np.sum(R0_all >= float(cfg['range']['r_min']) - 1e-9))
    n_thirds = len(dc['thirds'])
    fmt = {'r_min': cfg['range']['r_min'], 'mode': cfg.get('sim_sum_err', 'quadrature'),
           'full_zero_v': dc['full_zero_v'], 'n_all': R0_all.size, 'n_outer': n_outer,
           'n_points': n_thirds * n_outer, 'n_par': 1 + n_outer}
    head = headline_rows(T, cfg)
    rc = cfg.get('random_term', {})
    tables = [('sums', T['sums'], SUMS_NOTE.format(**fmt)), ('models', T['models'], MODELS_NOTE),
              ('radial_perbin', T['radial_perbin'], PERBIN_NOTE.format(**fmt)),
              ('radial_joint', T['radial_joint'], JOINT_NOTE.format(**fmt)),
              ('radial_shape', T['radial_shape'], SHAPE_NOTE),
              ('random_term', T.get('random_term', []),
               RANDOM_NOTE.format(r_min=cfg['range']['r_min'], fam=cfg['headline']['sim_family'],
                                  var=cfg['headline']['variant'], rtol=float(rc.get('verify_rtol', 1e-4)))),
              ('headline', head, f"Headline: {cfg['headline']['sim_family']}, variant {cfg['headline']['variant']} "
                                 "(the first variant of the pairing where it is absent), tau with zero_v "
                                 f"{cfg['headline'].get('tau_zero_v', 'subset_mean')}. Columns as in sums, models and "
                                 "radial_shape."),
              ('check', check_rows, 'The quick fit (tracer y, diag_ M1) against its target numbers.')]
    written = []
    for name, rows, note in tables:
        if rows:
            write_table(rows, os.path.join(root, name), root, note=note)
            written += [os.path.join(root, f'{name}.{e}') for e in ('csv', 'md')]
    R.write_text(os.path.join(root, 'missing.md'), root,
                 '# Skipped or missing inputs\n\n' + (''.join(f'- {m}\n' for m in T['missing']) or 'None.\n'))
    copy_dir = RS.figure_copy_dir(cfg['output']) if figures else None
    if figures:
        written += make_figures(T, cfg, samples, root, copy_dir)
    pairs = '; '.join(f"{s}: {p['target']} {', '.join(f'{k}={v}' for k, v in p['variants'].items())}"
                      for s, p in cfg['pairs'].items() if s in samples)
    tab = '\n'.join(f"- `{n}.csv` / `.md`: {nt.split('. ')[0].rstrip('.')}." for n, rws, nt in tables if rws)
    note_lines = [f"- {s}: {p['flag']}" for s, p in cfg['pairs'].items() if p.get('flag') and s in samples]
    note_lines += [f"- {s} {tr}: {fl}" for s, d in cfg.get('sample_flags', {}).items() if s in samples
                   for tr, fl in d.items()]
    note_lines += [f"- {n}" for n in notes] + ["- Missing inputs: `missing.md`."]
    if figures:
        note_lines.append(f"- Figures: `figures/mass_differential_thirds_{{sample}}.png`, "
                          f"`figures/mass_differential_cR_{{sample}}.png`"
                          + (f", copied to `{copy_dir}`." if copy_dir else "."))
    readme = README.format(config=cfg.get('_config_path', ''), date=datetime.date.today().isoformat(),
                           data_csv=cfg['inputs']['data_profiles'], sim_csv=cfg['inputs']['sim_profiles'],
                           beam=cfg['inputs']['sim_beam'], y_zero_v=dc['y_zero_v'],
                           tau_zero_v=', '.join(dc['tau_zero_v']),
                           tau_map=dc['tau_map'],
                           tau_map_note='identical on the other map' if not any('tau on' in n for n in notes)
                           else 'NOT identical on the other map: see the notes',
                           pairs=pairs, tables=tab, notes='\n'.join(note_lines),
                           stack_dir=rc.get('stack_dir', '(not configured)'),
                           gamma_max=float(cfg.get('models', {}).get('gamma_max', 10.)),
                           reject=float(cfg.get('radial', {}).get('reject_pte', 0.01)), **fmt)
    R.write_text(os.path.join(root, 'README.md'), root, readme)
    side = {'config': {k: v for k, v in cfg.items() if k != '_config_path'}, 'config_path': cfg.get('_config_path'),
            'inputs': {k: R.file_record(cfg['inputs'][k]) for k in ('data_profiles', 'sim_profiles')},
            'random_term_inputs': T.get('random_term_inputs', []),
            'git_commit': R._git_commit(), 'timestamp': datetime.datetime.now(datetime.timezone.utc).isoformat(),
            'written': written}
    R.write_text(os.path.join(root, 'run.json'), root, json.dumps(side, indent=1, default=str))
    return written + [os.path.join(root, x) for x in ('missing.md', 'README.md', 'run.json')]


##################################################################################
# Run

def run(cfg: Dict, samples: Optional[Sequence[str]] = None, check_only: bool = False, figures: bool = True) -> Dict:
    """Read the tables, fit, check against the quick fit and (unless check_only) write everything.

    Raises:
        SystemExit: If a target number of the quick fit is not reproduced (nothing is written).
    """
    samples = list(samples or cfg['pairs'])
    data = load_data_profiles(cfg['inputs']['data_profiles'])
    sims = load_sim_profiles(cfg['inputs']['sim_profiles'], cfg['inputs']['sim_beam'])
    notes = check_tau_maps(data, cfg, samples)
    T = build(cfg, data, sims, samples)
    check_rows, bad = check_targets(T['sums'], cfg)
    print("[mass_differential] check of the quick fit (tracer y, diag_ M1):")
    for r in check_rows:
        print(f"  {r['sample']:7s} {r['variant']:8s} {r['map']:20s} {r['sim']:28s} {r['quantity']:16s} "
              f"target {r['target']:7.2f}  computed {r['computed']:8.4f}  {'ok' if r['agrees'] == 'True' else 'FAIL'}")
    if bad:
        raise SystemExit("[mass_differential] CHECK FAILED, nothing written:\n  " + '\n  '.join(bad))
    print(f"[mass_differential] check passed: {len(check_rows)} numbers within tolerance")
    if cfg.get('random_term'):
        T['random_term'], T['random_term_inputs'] = random_term_rows(cfg, data, T, samples)
        print(f"[mass_differential] random term: data - random reproduces the table y for {len(samples)} samples")
    for n in notes:
        print(f"[mass_differential] NOTE: {n}")
    if check_only:
        return {'tables': T, 'check': check_rows, 'written': []}
    written = write_outputs(T, cfg, samples, check_rows, notes, figures)
    print(f"[mass_differential] wrote {len(written)} files under {cfg['output']['out_dir']}"
          + (f" and {RS.figure_copy_dir(cfg['output'])}" if figures else ''))
    return {'tables': T, 'check': check_rows, 'written': written}


def main(argv: Optional[List[str]] = None) -> None:
    # a config with 'mode: full' runs the full version (tsz_mass_differential_full.py, its own options)
    pp = argparse.ArgumentParser(add_help=False)
    pp.add_argument('-p', '--config')
    pre, _ = pp.parse_known_args(argv)
    if pre.config and os.path.isfile(pre.config):
        with open(pre.config) as f:
            if (yaml.safe_load(f) or {}).get('mode', 'quick') == 'full':
                import tsz_mass_differential_full as F
                return F.main(argv)
    p = argparse.ArgumentParser(description='Mass-differential test, step 1: offset against scale across the '
                                            'stellar-mass thirds')
    p.add_argument('-p', '--config', required=True)
    p.add_argument('--samples', nargs='+', default=None)
    p.add_argument('--check', action='store_true', help='only reproduce the quick fit; write nothing')
    p.add_argument('--no-figures', action='store_true')
    p.add_argument('--out-dir', default=None)
    a = p.parse_args(argv)
    if a.samples and not a.out_dir and not a.check:
        p.error('--samples writes a partial set of tables: give --out-dir (or use --check), so the full tables in '
                'output.out_dir are not overwritten')
    with open(a.config) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = os.path.realpath(a.config)
    if a.out_dir:
        cfg['output'].update(out_dir=os.path.realpath(a.out_dir), figure_copy_dir=None)
    run(cfg, samples=a.samples, check_only=a.check, figures=not a.no_figures)


if __name__ == '__main__':
    main()
