"""
tsz_sed.py
Spectra, band coefficients and the stacked tSZ/dust separation of route S (single-frequency maps)
for the tSZ pilot (component B, NOTES/tsz/design.md; docs/tsz_plan.md section 5).

Data model, per band b and aperture bin i, in uK_CMB:

    d_{b,i} = a_b y_i + g_b(beta, T_d) D_i ,

with a_b the tSZ response [uK_CMB per unit y] and g_b the modified-blackbody response [uK_CMB per
unit D]. D_i is normalised so that g = 1 for a delta-function band at nu_ref (default 220 GHz):
D is the dust in uK_CMB that a monochromatic nu_ref map would see. The plan's
d = T_CMB [a y + g D] is the same model with a and D rescaled.

Spectra in CMB temperature units (dT_CMB per unit amplitude):
  - tSZ (non-relativistic): T_CMB f(x), f(x) = x coth(x/2) - 4, x = h nu / k T_CMB.
  - modified blackbody, equation 13 of arXiv:2609.08939:
    S(nu) = nu^(3+beta) / (exp(h nu / k T_d) - 1) / (dB_nu/dT at T_CMB).
    dust_convention 'zenodo_script' instead MULTIPLIES by dB/dT, as f_CIB does in
    ~/projects/ThumbStack_new/scripts/ThumbStack_DustDeproject_zenodo.py (lines 45-47); kept only
    to reproduce that script. It is not equation 13.

Band coefficients ('passband' method). Derivation and assumptions:
  1. The ACT DR6 passband files give tau(nu), "the response to a Rayleigh-Jeans source (the FTS
     measurement has not been divided by nu^2)" (README_passbands.txt). The FTS source has
     I_nu proportional to nu^2, so tau(nu) = eta(nu) nu^2 up to a constant, with eta the
     response per unit specific intensity: a detector sees P = int eta(nu) I_nu dnu
     = const * int tau(nu) nu^-2 I_nu dnu.
  2. A map calibrated in CMB temperature divides P by the response to a CMB fluctuation,
     dI_nu = dB_nu/dT|T_CMB dT. So a sky signal dI_nu appears in the map as
        dT_map = int tau nu^-2 dI_nu dnu / int tau nu^-2 dB/dT dnu
               = <S_CMB>_w,   w(nu) = tau(nu) nu^-2 dB/dT ,  S_CMB = dI_nu / (dB/dT),
     the w-weighted band average of the signal's spectrum in CMB units. Since
     nu^-2 dB/dT is proportional to x^2 e^x / (e^x - 1)^2, w is the passband times the
     RJ-to-CMB factor.
  3. Hence a_b = T_CMB <f>_w [uK per y] and g_b = <S>_w / S(nu_ref).
  Assumptions: the map's calibration is exact for the CMB spectrum (true for ACT, calibrated on
  the CMB); one passband describes the whole map (not true for the ACT+Planck coadds, decision
  A2: an ACT array's passband stands in for the coadd); the beam is achromatic (no beam colour
  correction); the processed .dat passbands are used as they are, small negative wings included.
  passband_convention 'intensity' is the alternative reading (tau already per unit intensity,
  w = tau dB/dT): mflike's _bandpass_construction applies w = tau dB/dT to the passbands it is
  given and states that RJ-referenced bands must first be divided by nu^2. A narrow top-hat
  cannot tell the two apart (the nu^2 factor is nearly constant across it); real bands can.

Level 0 (Appendix C of 2502.08850, equations 12-13 of 2609.08939): f220 is the dust tracer
(a_220 = 0), y_b = (d_b - G_b d_220) / a_b with G_b = g_b / g_220, and beta minimises the chi2 of
y_090 - y_150 over the bins R >= r_min. covariance 'joint' propagates the full joint covariance;
'independent' drops the cross-band blocks, as the reference script does.

Level 1: for fixed (beta, T_d), generalised least squares of (y_i, D_i) in every bin to the
3 n data vector with the joint covariance (a_220 from the coefficients, not zero); beta by profile
likelihood on a grid refined by a bounded 1D minimisation; T_d from a list.
"""
import argparse
import os
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import constants as sc
from scipy import optimize

BANDS = ('f090', 'f150', 'f220')
NOMINAL_GHZ = {'f090': 90., 'f150': 150., 'f220': 220.}
NILC_NOMINAL_GHZ = {'f090': 93., 'f150': 148., 'f220': 225.}
PASSBAND_DIR = '/global/cfs/cdirs/cmb/data/act_dr6/dr6.02/passbands/processed'
PASSBAND_ARRAYS = {'f090': 'pa5', 'f150': 'pa5', 'f220': 'pa4'}


##################################################################################
# Constants and spectra

def get_constants(name: str = 'codata', T_cmb: Optional[float] = None) -> Dict[str, float]:
    """Physical constants.

    Args:
        name: 'codata' (scipy.constants, T_CMB = 2.7255 K) or 'zenodo_script' (h = 6.63e-34,
            k_B = 1.38e-23, T_CMB = 2.726 K, as the reference script and thumbstack.py).
        T_cmb: Override of T_CMB [K].

    Returns:
        Dict with h, k, c [SI] and T_cmb [K].
    """
    if name == 'codata':
        out = {'h': sc.h, 'k': sc.k, 'c': sc.c, 'T_cmb': 2.7255}
    elif name == 'zenodo_script':
        out = {'h': 6.63e-34, 'k': 1.38e-23, 'c': sc.c, 'T_cmb': 2.726}
    else:
        raise ValueError(f"[tsz_sed] unknown constants {name!r}")
    if T_cmb is not None:
        out['T_cmb'] = float(T_cmb)
    return out


def f_tsz(nu: np.ndarray, const: Dict[str, float]) -> np.ndarray:
    """Non-relativistic tSZ spectrum in CMB temperature, dT/T_CMB per unit y: x coth(x/2) - 4.

    Args:
        nu: Frequency [Hz].
        const: get_constants output.
    """
    x = const['h'] * np.asarray(nu, dtype=np.float64) / (const['k'] * const['T_cmb'])
    return x * (np.exp(x) + 1.) / (np.exp(x) - 1.) - 4.


def dB_dT(nu: np.ndarray, T: float, const: Dict[str, float]) -> np.ndarray:
    """dB_nu/dT of a blackbody at T [W m^-2 Hz^-1 sr^-1 K^-1]."""
    nu = np.asarray(nu, dtype=np.float64)
    x = const['h'] * nu / (const['k'] * T)
    return 2. * const['h'] * nu**3 / const['c']**2 * x * np.exp(x) / (T * (np.exp(x) - 1.)**2)


def dust_sed_cmb(nu: np.ndarray, beta: float, T_d: float, const: Dict[str, float],
                 convention: str = 'eq13') -> np.ndarray:
    """Modified blackbody in CMB temperature units (arbitrary normalisation).

    Args:
        nu: Frequency [Hz].
        beta: Emissivity index.
        T_d: Dust temperature [K].
        const: get_constants output.
        convention: 'eq13' (divide by dB/dT, equation 13 of 2609.08939) or 'zenodo_script'
            (multiply by dB/dT, as the reference script's f_CIB).
    """
    nu = np.asarray(nu, dtype=np.float64)
    mbb = nu**(3. + beta) / (np.exp(const['h'] * nu / (const['k'] * T_d)) - 1.)
    if convention == 'eq13':
        return mbb / dB_dT(nu, const['T_cmb'], const)
    if convention == 'zenodo_script':
        return mbb * dB_dT(nu, const['T_cmb'], const)
    raise ValueError(f"[tsz_sed] unknown dust convention {convention!r}")


##################################################################################
# Bands

def load_passband(path: str) -> Tuple[np.ndarray, np.ndarray]:
    """Read an ACT DR6 processed passband (columns nu [GHz], response; '#' comments).

    Returns:
        Frequencies [Hz] and the response tau (RJ-source convention).
    """
    data = np.loadtxt(path)
    return data[:, 0] * 1.e9, data[:, 1]


def band_weights(nu: np.ndarray, tau: np.ndarray, const: Dict[str, float],
                 passband_convention: str = 'rj') -> np.ndarray:
    """Weights w(nu) whose normalised integral gives a CMB-calibrated map's response.

    Args:
        nu: Frequencies [Hz].
        tau: Passband response.
        const: get_constants output.
        passband_convention: 'rj' (tau is the response to a Rayleigh-Jeans source:
            w = tau nu^-2 dB/dT) or 'intensity' (tau is per unit intensity: w = tau dB/dT).
    """
    if passband_convention == 'rj':
        return tau * dB_dT(nu, const['T_cmb'], const) / nu**2
    if passband_convention == 'intensity':
        return tau * dB_dT(nu, const['T_cmb'], const)
    raise ValueError(f"[tsz_sed] unknown passband convention {passband_convention!r}")


def band_average(sed_cmb: Callable[[np.ndarray], np.ndarray], band: Dict,
                 const: Dict[str, float]) -> float:
    """Response of a CMB-calibrated map to a signal with CMB-unit spectrum sed_cmb.

    Args:
        sed_cmb: Spectrum in CMB temperature units, a function of nu [Hz].
        band: {'nu': float} for a delta function, or {'nu': array, 'tau': array,
            'convention': 'rj' | 'intensity'} for a passband.
        const: get_constants output.
    """
    if np.ndim(band['nu']) == 0:
        return float(sed_cmb(np.array(band['nu'])))
    w = band_weights(band['nu'], band['tau'], const, band.get('convention', 'rj'))
    return float(np.trapz(w * sed_cmb(band['nu']), band['nu']) / np.trapz(w, band['nu']))


def make_bands(method: str, sed_cfg: Optional[Dict] = None) -> Dict[str, Dict]:
    """Band descriptions for one coefficient set.

    Args:
        method: 'nominal' (90/150/220 GHz delta functions), 'nilc_nominal' (93/148/225 GHz) or
            'passband' (ACT DR6 array passbands).
        sed_cfg: Optional keys nominal_ghz, nilc_nominal_ghz (dicts band -> GHz), passband_dir,
            passband_arrays (band -> array, default pa5/pa5/pa4), passband_convention.

    Returns:
        Dict band -> band description (see band_average).
    """
    sed_cfg = sed_cfg or {}
    if method == 'nominal':
        return {b: {'nu': v * 1.e9} for b, v in sed_cfg.get('nominal_ghz', NOMINAL_GHZ).items()}
    if method == 'nilc_nominal':
        return {b: {'nu': v * 1.e9} for b, v in sed_cfg.get('nilc_nominal_ghz', NILC_NOMINAL_GHZ).items()}
    if method == 'passband':
        pdir = sed_cfg.get('passband_dir', PASSBAND_DIR)
        out = {}
        for b, arr in sed_cfg.get('passband_arrays', PASSBAND_ARRAYS).items():
            nu, tau = load_passband(os.path.join(pdir, f"passband_dr6_{arr}_{b}.dat"))
            out[b] = {'nu': nu, 'tau': tau, 'convention': sed_cfg.get('passband_convention', 'rj'),
                      'array': arr}
        return out
    raise ValueError(f"[tsz_sed] unknown coefficient method {method!r}")


def band_coefficients(bands: Dict[str, Dict], beta: float, T_d: float, const: Dict[str, float],
                      dust_convention: str = 'eq13', nu_ref: float = 220.e9,
                      order: Sequence[str] = BANDS) -> Tuple[np.ndarray, np.ndarray]:
    """tSZ and dust coefficients of each band.

    Args:
        bands: make_bands output.
        beta, T_d: Modified-blackbody parameters.
        const: get_constants output.
        dust_convention: See dust_sed_cmb.
        nu_ref: Frequency [Hz] where a delta-function band has g = 1.
        order: Band order of the returned arrays.

    Returns:
        a [uK_CMB per unit y] and g [uK_CMB per unit D], each (len(order),).
    """
    norm = float(dust_sed_cmb(np.array(nu_ref), beta, T_d, const, dust_convention))
    a = np.array([const['T_cmb'] * 1.e6 * band_average(lambda nu: f_tsz(nu, const), bands[b], const)
                  for b in order])
    g = np.array([band_average(lambda nu: dust_sed_cmb(nu, beta, T_d, const, dust_convention),
                               bands[b], const) / norm for b in order])
    return a, g


##################################################################################
# Level 0

def _block(cov: np.ndarray, n: int, sel: np.ndarray, bi: int, bj: int) -> np.ndarray:
    return cov[bi * n:(bi + 1) * n, bj * n:(bj + 1) * n][np.ix_(sel, sel)]


def level0_chi2(beta: float, d: np.ndarray, cov: np.ndarray, a: np.ndarray,
                g_func: Callable[[float], np.ndarray], sel: np.ndarray,
                covariance: str = 'joint', hartlap: float = 1.) -> float:
    """chi2 between the dust-corrected y profiles of bands 0 and 1 (band 2 is the dust tracer).

    Args:
        beta: Emissivity index.
        d: (3, n) band profiles [uK].
        cov: (3 n, 3 n) joint covariance, band-major.
        a: (3,) tSZ coefficients (a[2] is not used: level 0 assumes it is zero).
        g_func: beta -> (3,) dust coefficients.
        sel: (n,) boolean bins used.
        covariance: 'joint' or 'independent' (cross-band blocks dropped, as the reference script).
        hartlap: Factor applied to the inverse covariance.
    """
    n = d.shape[1]
    g = g_func(beta)
    H1, H2 = 1. / a[0], 1. / a[1]
    G1, G2 = g[0] / g[2], g[1] / g[2]
    y1, y2, y3 = (d[b][sel] for b in range(3))
    r = H1 * (y1 - G1 * y3) - H2 * (y2 - G2 * y3)
    coef = np.array([H1, -H2, H2 * G2 - H1 * G1])
    if covariance == 'independent':
        Cr = sum(coef[b]**2 * _block(cov, n, sel, b, b) for b in range(3))
    elif covariance == 'joint':
        Cr = sum(coef[i] * coef[j] * _block(cov, n, sel, i, j) for i in range(3) for j in range(3))
    else:
        raise ValueError(f"[tsz_sed] unknown covariance mode {covariance!r}")
    return float(hartlap * r @ np.linalg.solve(Cr, r))


def deprojected_profiles(beta: float, d: np.ndarray, cov: np.ndarray, a: np.ndarray,
                         g_func: Callable[[float], np.ndarray], covariance: str = 'joint'
                         ) -> Tuple[np.ndarray, np.ndarray]:
    """Dust-corrected y profiles of bands 0 and 1 in every bin, with their covariance.

    Args:
        As level0_chi2.

    Returns:
        y (2, n) and its (2 n, 2 n) covariance. 'independent' reproduces the reference script's
        compute_deproj_profile (H^2 (C_bb + G^2 C_22) per band, no cross term); 'joint' is
        L C L^T with the full joint covariance, including the cross-covariance of the two bands.
    """
    n = d.shape[1]
    g = g_func(beta)
    L = np.zeros((2 * n, 3 * n))
    eye = np.eye(n)
    for b in range(2):
        H, G = 1. / a[b], g[b] / g[2]
        L[b * n:(b + 1) * n, b * n:(b + 1) * n] = H * eye
        L[b * n:(b + 1) * n, 2 * n:] = -H * G * eye
    y = (L @ d.ravel()).reshape(2, n)
    if covariance == 'joint':
        C = L @ cov @ L.T
    else:
        C = np.zeros((2 * n, 2 * n))
        for b in range(2):
            H, G = 1. / a[b], g[b] / g[2]
            C[b * n:(b + 1) * n, b * n:(b + 1) * n] = H**2 * (cov[b * n:(b + 1) * n, b * n:(b + 1) * n]
                                                              + G**2 * cov[2 * n:, 2 * n:])
    return y, C


def level0_fit(d: np.ndarray, cov: np.ndarray, radii: np.ndarray, bands: Dict[str, Dict],
               const: Dict[str, float], T_d: float = 10.7, r_min: float = 3.,
               covariance: str = 'joint', beta_grid: Optional[np.ndarray] = None,
               optimizer: str = 'grid', dust_convention: str = 'eq13', nu_ref: float = 220.e9,
               hartlap: float = 1., order: Sequence[str] = BANDS) -> Dict:
    """Level 0: beta from the agreement of the dust-corrected f090 and f150 y profiles.

    Args:
        d: (3, n) band profiles [uK], in the order of `order`.
        cov: (3 n, 3 n) joint covariance.
        radii: (n,) aperture radii [arcmin].
        bands, const, dust_convention, nu_ref: As band_coefficients.
        T_d: Dust temperature [K] (T_CIB = 10.7 K in the reference script).
        r_min: Bins with radii >= r_min enter the chi2.
        covariance: 'joint' (default) or 'independent'.
        beta_grid: Grid of beta for the chi2 curve (default 0.01-10 in 0.01 steps).
        optimizer: 'grid' (grid minimum refined by a bounded 1D minimisation) or 'lbfgsb' (the
            reference script's minimize(..., x0=[1.0], method='L-BFGS-B', bounds=[(0.01, 10)])).
        hartlap: Factor applied to the inverse covariance.

    Returns:
        Dict with beta, chi2, dof (n_sel - 1), beta_lo/beta_hi (delta chi2 = 1 on the grid),
        the chi2 curve, the coefficients a and g at beta, and y (2, n), cov_y (2 n, 2 n).
    """
    sel = np.asarray(radii) >= r_min
    if beta_grid is None:
        beta_grid = np.arange(0.01, 10.0001, 0.01)
    a, _ = band_coefficients(bands, 1., T_d, const, dust_convention, nu_ref, order)

    def g_func(beta):
        return band_coefficients(bands, beta, T_d, const, dust_convention, nu_ref, order)[1]

    chi2 = lambda b: level0_chi2(b, d, cov, a, g_func, sel, covariance, hartlap)
    curve = np.array([chi2(b) for b in beta_grid])
    if optimizer == 'lbfgsb':
        res = optimize.minimize(lambda b: chi2(b[0]), x0=[1.0], method='L-BFGS-B', bounds=[(0.01, 10.0)])
        beta = float(res.x[0])
    elif optimizer == 'grid':
        beta = _refine(chi2, beta_grid, curve)
    else:
        raise ValueError(f"[tsz_sed] unknown optimizer {optimizer!r}")
    chi2_min = chi2(beta)
    lo, hi = _interval(beta_grid, curve, chi2_min, beta)
    y, cov_y = deprojected_profiles(beta, d, cov, a, g_func, covariance)
    return {'beta': beta, 'chi2': chi2_min, 'dof': int(sel.sum()) - 1, 'beta_lo': lo, 'beta_hi': hi,
            'beta_grid': beta_grid, 'chi2_curve': curve, 'a': a, 'g': g_func(beta), 'y': y,
            'cov_y': cov_y, 'T_d': T_d, 'r_min': r_min, 'covariance': covariance}


def _refine(func, grid, curve):
    i = int(np.nanargmin(curve))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    if hi <= lo:
        return float(grid[i])
    res = optimize.minimize_scalar(func, bounds=(lo, hi), method='bounded', options={'xatol': 1e-6})
    return float(res.x) if res.fun <= curve[i] else float(grid[i])


def _interval(grid, curve, chi2_min, best):
    """Edges where the chi2 curve crosses chi2_min + 1 (linear interpolation; nan if not reached)."""
    target = chi2_min + 1.
    left, right = grid <= best, grid >= best
    lo = hi = np.nan
    gl, cl = grid[left][::-1], curve[left][::-1]
    idx = np.flatnonzero(cl > target)
    if len(idx):
        j = idx[0]
        lo = float(np.interp(target, [cl[j - 1] if j else chi2_min, cl[j]], [gl[j - 1] if j else best, gl[j]]))
    gr, cr = grid[right], curve[right]
    idx = np.flatnonzero(cr > target)
    if len(idx):
        j = idx[0]
        hi = float(np.interp(target, [cr[j - 1] if j else chi2_min, cr[j]], [gr[j - 1] if j else best, gr[j]]))
    return lo, hi


##################################################################################
# Level 1

def gls(d: np.ndarray, cov: Optional[np.ndarray], A: np.ndarray, hartlap: float = 1.,
        cinv: Optional[np.ndarray] = None) -> Dict:
    """Generalised least squares d = A theta.

    Args:
        d: (m,) data.
        cov: (m, m) covariance (ignored if cinv is given).
        A: (m, p) design matrix.
        hartlap: Factor applied to the inverse covariance.
        cinv: Precomputed inverse covariance (without the Hartlap factor).

    Returns:
        Dict with theta (p,), cov_theta (p, p) and chi2.
    """
    Cinv = hartlap * (np.linalg.inv(cov) if cinv is None else cinv)
    F = A.T @ Cinv @ A
    cov_t = np.linalg.inv(F)
    theta = cov_t @ (A.T @ Cinv @ d)
    r = d - A @ theta
    return {'theta': theta, 'cov_theta': cov_t, 'chi2': float(r @ Cinv @ r)}


def level1_design(a: np.ndarray, g: np.ndarray, n: int) -> np.ndarray:
    """Design matrix (3 n, 2 n): band-major data, parameters (y_1..y_n, D_1..D_n)."""
    eye = np.eye(n)
    return np.vstack([np.hstack([a[b] * eye, g[b] * eye]) for b in range(len(a))])


def level1_fit(d: np.ndarray, cov: np.ndarray, bands: Dict[str, Dict], const: Dict[str, float],
               T_d: float, beta_grid: Optional[np.ndarray] = None, sel: Optional[np.ndarray] = None,
               dust_convention: str = 'eq13', nu_ref: float = 220.e9, hartlap: float = 1.,
               beta_fixed: Optional[float] = None, order: Sequence[str] = BANDS) -> Dict:
    """Level 1: y_i and D_i free in every bin, one beta by profile likelihood, T_d fixed.

    Args:
        d: (3, n) band profiles [uK].
        cov: (3 n, 3 n) joint covariance.
        bands, const, dust_convention, nu_ref: As band_coefficients.
        T_d: Dust temperature [K].
        beta_grid: Grid for the profile likelihood (default 0.5-3.5 in 0.01 steps).
        sel: (n,) bins used (default all).
        hartlap: Factor applied to the inverse covariance.
        beta_fixed: Fix beta instead of profiling it (dof then n_sel).

    Returns:
        Dict with beta, beta_lo/beta_hi (delta chi2 = 1), chi2, dof (n_sel - 1 with beta
        profiled), y and cov_y (conditional on beta), D and cov_D, a and g, and the chi2 curve.
    """
    n = d.shape[1]
    sel = np.ones(n, bool) if sel is None else np.asarray(sel, bool)
    ns = int(sel.sum())
    idx = np.concatenate([b * n + np.flatnonzero(sel) for b in range(3)])
    dv, C = d[:, sel].ravel(), cov[np.ix_(idx, idx)]
    a, _ = band_coefficients(bands, 1., T_d, const, dust_convention, nu_ref, order)
    cinv = np.linalg.inv(C)

    def fit(beta):
        g = band_coefficients(bands, beta, T_d, const, dust_convention, nu_ref, order)[1]
        return gls(dv, None, level1_design(a, g, ns), hartlap, cinv=cinv), g

    if beta_fixed is not None:
        beta, grid, curve, lo, hi = float(beta_fixed), None, None, np.nan, np.nan
    else:
        grid = np.arange(0.5, 3.5001, 0.01) if beta_grid is None else np.asarray(beta_grid, float)
        curve = np.array([fit(b)[0]['chi2'] for b in grid])
        beta = _refine(lambda b: fit(b)[0]['chi2'], grid, curve)
    res, g = fit(beta)
    if beta_fixed is None:
        lo, hi = _interval(grid, curve, res['chi2'], beta)
    th, ct = res['theta'], res['cov_theta']
    return {'beta': beta, 'beta_lo': lo, 'beta_hi': hi, 'chi2': res['chi2'],
            'dof': 3 * ns - 2 * ns - (0 if beta_fixed is not None else 1),
            'y': th[:ns], 'cov_y': ct[:ns, :ns], 'D': th[ns:], 'cov_D': ct[ns:, ns:],
            'a': a, 'g': g, 'T_d': T_d, 'sel': sel, 'beta_grid': grid, 'chi2_curve': curve}


def level2_design(a: np.ndarray, g: np.ndarray, p_bands: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Design matrix (3 n, n + 2) of level 2: parameters (y_1..y_n, A, B).

    d_{b,i} = a_b y_i + g_b (A p_{b,i} + B q_i): the dust is a point source (amplitude A, through
    each band's own point-source response p_b) plus an extended part of fixed shape q (amplitude B).
    """
    n = len(q)
    rows = []
    for b in range(len(a)):
        rows.append(np.hstack([a[b] * np.eye(n), (g[b] * p_bands[b])[:, None], (g[b] * q)[:, None]]))
    return np.vstack(rows)


def level2_fit(d: np.ndarray, cov: np.ndarray, bands: Dict[str, Dict], const: Dict[str, float], T_d: float,
               p_bands: np.ndarray, q: np.ndarray, beta_grid: Optional[np.ndarray] = None,
               sel: Optional[np.ndarray] = None, dust_convention: str = 'eq13', nu_ref: float = 220.e9,
               hartlap: float = 1., cond_max: float = 1.e12, order: Sequence[str] = BANDS) -> Dict:
    """Level 2: y free per bin; dust = A x (point-source response) + B x (extended shape q).

    Linear at fixed (beta, T_d); beta by profile likelihood on a grid, as level 1. Two modelling
    choices, stated: the extended part has the fixed shape q (e.g. the bin response to a broad
    Gaussian), and q is not convolved with each band's beam (p_b is). If the Fisher matrix is
    singular or ill-conditioned (A and B degenerate), the result is nan with a message.

    Args:
        d, cov, bands, const, T_d, beta_grid, sel, dust_convention, nu_ref, hartlap, order: as level1_fit.
        p_bands: (3, n) point-source response per band (the units of p fix those of A).
        q: (n,) shape of the extended part.
        cond_max: Largest accepted condition number of the Fisher matrix normalised by its diagonal.

    Returns:
        Dict with beta, beta_lo/hi, chi2, dof (3 n_sel - n_sel - 2 - 1), y, cov_y, A, A_err, B, B_err,
        cov_AB, a, g, sel, the chi2 curve and 'message'.
    """
    n = d.shape[1]
    sel = np.ones(n, bool) if sel is None else np.asarray(sel, bool)
    ns = int(sel.sum())
    idx = np.concatenate([b * n + np.flatnonzero(sel) for b in range(3)])
    dv, C = d[:, sel].ravel(), cov[np.ix_(idx, idx)]
    a, _ = band_coefficients(bands, 1., T_d, const, dust_convention, nu_ref, order)
    cinv = np.linalg.inv(C)
    P, Q = np.asarray(p_bands)[:, sel], np.asarray(q)[sel]

    def fit(beta):
        g = band_coefficients(bands, beta, T_d, const, dust_convention, nu_ref, order)[1]
        A = level2_design(a, g, P, Q)
        F = A.T @ cinv @ A
        dg = np.sqrt(np.abs(np.diag(F)))
        if np.any(dg == 0):
            return None, g
        w = np.linalg.eigvalsh(0.5 * (F + F.T) / np.outer(dg, dg))   # scale-free: y, A, B differ in units
        if w[0] <= 0 or w[-1] / w[0] > cond_max:
            return None, g
        return gls(dv, None, A, hartlap, cinv=cinv), g

    nanres = {'beta': np.nan, 'beta_lo': np.nan, 'beta_hi': np.nan, 'chi2': np.nan, 'dof': 2 * ns - 3,
              'y': np.full(ns, np.nan), 'cov_y': np.full((ns, ns), np.nan), 'A': np.nan, 'A_err': np.nan,
              'B': np.nan, 'B_err': np.nan, 'cov_AB': np.full((2, 2), np.nan), 'a': a, 'g': np.full(3, np.nan),
              'sel': sel, 'beta_grid': None, 'chi2_curve': None}
    grid = np.arange(0.5, 3.5001, 0.01) if beta_grid is None else np.asarray(beta_grid, float)
    results = [fit(b)[0] for b in grid]
    if any(r is None for r in results):
        nanres['message'] = ('level 2: the Fisher matrix is singular or ill-conditioned (the point-source and '
                             'extended dust shapes are degenerate here): no fit')
        print(f"[tsz_sed] {nanres['message']}")
        return nanres
    curve = np.array([r['chi2'] for r in results])
    beta = _refine(lambda b: (fit(b)[0] or {'chi2': np.inf})['chi2'], grid, curve)
    res, g = fit(beta)
    lo, hi = _interval(grid, curve, res['chi2'], beta)
    th, ct = res['theta'], res['cov_theta']
    return {'beta': beta, 'beta_lo': lo, 'beta_hi': hi, 'chi2': res['chi2'], 'dof': 3 * ns - (ns + 2) - 1,
            'y': th[:ns], 'cov_y': ct[:ns, :ns], 'A': th[ns], 'A_err': float(np.sqrt(ct[ns, ns])),
            'B': th[ns + 1], 'B_err': float(np.sqrt(ct[ns + 1, ns + 1])), 'cov_AB': ct[ns:, ns:],
            'a': a, 'g': g, 'sel': sel, 'beta_grid': grid, 'chi2_curve': curve, 'message': ''}


def level1_operator(cov: np.ndarray, bands: Dict[str, Dict], const: Dict[str, float], T_d: float,
                    beta: float, sel: Optional[np.ndarray] = None, dust_convention: str = 'eq13',
                    nu_ref: float = 220.e9, order: Sequence[str] = BANDS) -> Tuple[np.ndarray, np.ndarray]:
    """The level 1 GLS at fixed (beta, T_d) as a matrix: theta = G d[:, sel].ravel().

    The Hartlap factor scales C^-1 by a constant and cancels in G.

    Args:
        cov: (3 n, 3 n) joint covariance of the band profiles, band-major.
        bands, const, T_d, beta, dust_convention, nu_ref, order: As level1_fit.
        sel: (n,) bins used (default all).

    Returns:
        G (2 n_sel, 3 n_sel), whose first n_sel rows give y and last n_sel rows D, and the indices
        into the band-major (3 n,) data vector that G acts on.
    """
    n = cov.shape[0] // 3
    sel = np.ones(n, bool) if sel is None else np.asarray(sel, bool)
    ns = int(sel.sum())
    idx = np.concatenate([b * n + np.flatnonzero(sel) for b in range(3)])
    a, _ = band_coefficients(bands, 1., T_d, const, dust_convention, nu_ref, order)
    g = band_coefficients(bands, beta, T_d, const, dust_convention, nu_ref, order)[1]
    A = level1_design(a, g, ns)
    Cinv = np.linalg.inv(cov[np.ix_(idx, idx)])
    return np.linalg.solve(A.T @ Cinv @ A, A.T @ Cinv), idx


def level0_operator(beta: float, bands: Dict[str, Dict], const: Dict[str, float], T_d: float, n: int,
                    dust_convention: str = 'eq13', nu_ref: float = 220.e9,
                    order: Sequence[str] = BANDS) -> np.ndarray:
    """The level 0 dust-corrected y profiles at fixed beta as a matrix: y (2 n,) = L d (3 n,)."""
    a, _ = band_coefficients(bands, 1., T_d, const, dust_convention, nu_ref, order)
    g = band_coefficients(bands, beta, T_d, const, dust_convention, nu_ref, order)[1]
    L = np.zeros((2 * n, 3 * n))
    eye = np.eye(n)
    for b in range(2):
        L[b * n:(b + 1) * n, b * n:(b + 1) * n] = eye / a[b]
        L[b * n:(b + 1) * n, 2 * n:] = -(g[b] / g[2]) / a[b] * eye
    return L


##################################################################################
# Level 1 with a radius-dependent beta (decision test T4's fit range; new, used only when asked for)

def level1_design_perbin(a: np.ndarray, G: np.ndarray) -> np.ndarray:
    """Design matrix (nb n, 2 n) of level 1 with a dust coefficient per band AND bin: G (nb, n), G[b, i] the dust
    response of band b in bin i (beta changing with radius). Equal to level1_design(a, G[:, 0], n) when every column
    of G is the same."""
    nb, n = np.shape(G)
    eye = np.eye(n)
    return np.vstack([np.hstack([a[b] * eye, np.diag(G[b])]) for b in range(nb)])


def beta_per_bin(model: str, p: Sequence[float], R0: np.ndarray, r_split: float = 2.875,
                 r_ref: float = 3.5) -> np.ndarray:
    """beta of every bin under a beta model.

    Args:
        model: 'split' (p = (beta_inner, beta_outer); bins with R0 < r_split are inner) or 'linear'
            (p = (beta at r_ref, slope per arcmin): beta_i = p0 + p1 (R0_i - r_ref)).
        p: The two parameters.
        R0: (n,) bin radii [arcmin].
    """
    R0 = np.asarray(R0, float)
    if model == 'split':
        return np.where(R0 < r_split - 1e-9, float(p[0]), float(p[1]))
    if model == 'linear':
        return float(p[0]) + float(p[1]) * (R0 - r_ref)
    raise ValueError(f"[tsz_sed] unknown beta model {model!r}")


def level1_fit_beta_model(d: np.ndarray, cov: np.ndarray, bands: Dict[str, Dict], const: Dict[str, float],
                          T_d: float, R0: np.ndarray, model: str, grid0: np.ndarray, grid1: np.ndarray,
                          r_split: float = 2.875, r_ref: float = 3.5, dust_convention: str = 'eq13',
                          nu_ref: float = 220.e9, hartlap: float = 1., order: Sequence[str] = BANDS,
                          table_step: float = 2e-3, refine: bool = True) -> Dict:
    """Level 1 (y_i, D_i free per bin, T_d fixed) with beta a two-parameter function of radius (beta_per_bin).

    The two parameters are profiled on the grid grid0 x grid1 with the joint covariance (dust coefficients linearly
    interpolated from a table in beta of step table_step; relative error below 1e-6), the minimum refined by
    Nelder-Mead with the exact band integrals inside the grid's bounds. dof = 3 n - 2 n - 2.

    Args:
        d: (3, n) band profiles [uK]; cov: (3 n, 3 n) joint covariance, band-major.
        bands, const, T_d, dust_convention, nu_ref, hartlap, order: As level1_fit.
        R0: (n,) bin radii [arcmin].
        model, r_split, r_ref: See beta_per_bin.
        grid0, grid1: Grids of the two parameters.

    Returns:
        Dict with p (the two parameters), p_lo/p_hi (Delta chi2 = 1 on each parameter's profile; nan if not reached),
        for 'split' diff = beta_inner - beta_outer with diff_lo/diff_hi (its own profile; nan otherwise), at_edge (the minimum on a bound of either grid), chi2, dof, betas per bin, y, cov_y, D, cov_D (conditional on
        the betas), G (the GLS operator at the best fit: theta = G d.ravel()), g (3, n), a and the chi2 grid.
    """
    nb, n = d.shape
    R0 = np.asarray(R0, float)
    grid0, grid1 = np.asarray(grid0, float), np.asarray(grid1, float)
    dv = d.ravel()
    cinv = hartlap * np.linalg.inv(cov)
    a, _ = band_coefficients(bands, 1., T_d, const, dust_convention, nu_ref, order)
    corners = np.array([beta_per_bin(model, (p0, p1), R0, r_split, r_ref) for p0 in (grid0[0], grid0[-1])
                        for p1 in (grid1[0], grid1[-1])])
    lo, hi = float(corners.min()) - 2 * table_step, float(corners.max()) + 2 * table_step
    tab = np.arange(lo, hi + table_step, table_step)
    gtab = np.array([band_coefficients(bands, b, T_d, const, dust_convention, nu_ref, order)[1] for b in tab])

    def coeffs(betas, exact=False):
        if exact:
            return np.array([band_coefficients(bands, b, T_d, const, dust_convention, nu_ref, order)[1]
                             for b in betas]).T
        return np.array([np.interp(betas, tab, gtab[:, k]) for k in range(nb)])

    def solve(G):
        A = level1_design_perbin(a, G)
        F = A.T @ cinv @ A
        Gop = np.linalg.solve(F, A.T @ cinv)
        r = dv - A @ (Gop @ dv)
        return float(r @ cinv @ r), Gop, F

    chi = np.array([[solve(coeffs(beta_per_bin(model, (p0, p1), R0, r_split, r_ref)))[0] for p1 in grid1]
                    for p0 in grid0])
    i0, j0 = np.unravel_index(np.nanargmin(chi), chi.shape)
    p = np.array([grid0[i0], grid1[j0]], float)
    best = float(chi[i0, j0])
    if refine:
        def f(q):
            if not (grid0[0] <= q[0] <= grid0[-1] and grid1[0] <= q[1] <= grid1[-1]):
                return 1e30
            return solve(coeffs(beta_per_bin(model, q, R0, r_split, r_ref), exact=True))[0]
        res = optimize.minimize(f, p, method='Nelder-Mead', options={'xatol': 1e-5, 'fatol': 1e-7, 'maxiter': 4000})
        if res.fun <= best + 1e-9:
            p = np.asarray(res.x, float)
    betas = beta_per_bin(model, p, R0, r_split, r_ref)
    G = coeffs(betas, exact=True)
    chi2, Gop, F = solve(G)
    cov_t = np.linalg.inv(F)
    prof0, prof1 = np.nanmin(chi, axis=1), np.nanmin(chi, axis=0)
    m = min(chi2, prof0.min(), prof1.min())
    lo0, hi0 = _interval(grid0, prof0, m, p[0])
    lo1, hi1 = _interval(grid1, prof1, m, p[1])
    tol0, tol1 = 1e-3 * (grid0[-1] - grid0[0]), 1e-3 * (grid1[-1] - grid1[0])
    at_edge = bool(min(p[0] - grid0[0], grid0[-1] - p[0]) < tol0 or min(p[1] - grid1[0], grid1[-1] - p[1]) < tol1)
    diff = diff_lo = diff_hi = np.nan
    if model == 'split':
        # the profile of beta_inner - beta_outer: minimum over the grid nodes with that difference (each parameter's
        # own profile follows the common beta, since the other parameter moves with it)
        dd = np.round(np.subtract.outer(grid0, grid1), 9)
        dg = np.unique(dd)
        dprof = np.array([np.nanmin(chi[dd == v]) for v in dg])
        diff = float(p[0] - p[1])
        diff_lo, diff_hi = _interval(dg, dprof, min(chi2, dprof.min()), diff)
    return {'model': model, 'p': p, 'p_lo': np.array([lo0, lo1]), 'p_hi': np.array([hi0, hi1]), 'at_edge': at_edge,
            'diff': diff, 'diff_lo': diff_lo, 'diff_hi': diff_hi,
            'chi2': chi2, 'dof': int(nb * n - 2 * n - 2), 'betas': betas, 'y': Gop[:n] @ dv,
            'cov_y': cov_t[:n, :n], 'D': Gop[n:] @ dv, 'cov_D': cov_t[n:, n:], 'G': Gop, 'g': G, 'a': a,
            'grid0': grid0, 'grid1': grid1, 'chi2_grid': chi, 'r_split': r_split, 'r_ref': r_ref, 'T_d': T_d}


##################################################################################
# Table of effective coefficients

def passband_table(passband_dir: str = PASSBAND_DIR, const_name: str = 'codata',
                   arrays: Sequence[str] = ('pa5_f090', 'pa6_f090', 'pa4_f150', 'pa5_f150',
                                            'pa6_f150', 'pa4_f220')) -> List[Dict]:
    """Effective tSZ coefficients of the ACT DR6 array passbands, both conventions.

    Returns:
        One dict per array: f_tSZ at the nominal and NILC-nominal frequencies, and the
        band-averaged f_tSZ for passband_convention 'rj' and 'intensity'.
    """
    const = get_constants(const_name)
    rows = []
    for arr in arrays:
        pa, band = arr.split('_')
        nu, tau = load_passband(os.path.join(passband_dir, f"passband_dr6_{arr}.dat"))
        row = {'array': arr, 'f_nominal': float(f_tsz(NOMINAL_GHZ[band] * 1e9, const)),
               'f_nilc_nominal': float(f_tsz(NILC_NOMINAL_GHZ[band] * 1e9, const))}
        for conv in ('rj', 'intensity'):
            row[f'f_passband_{conv}'] = band_average(lambda x: f_tsz(x, const),
                                                     {'nu': nu, 'tau': tau, 'convention': conv}, const)
            w = band_weights(nu, tau, const, conv)
            row[f'nu_eff_tsz_{conv}_ghz'] = float(optimize.brentq(
                lambda x: f_tsz(x, const) - row[f'f_passband_{conv}'], nu.min(), nu.max()) / 1e9) \
                if np.sign(f_tsz(nu.min(), const) - row[f'f_passband_{conv}']) != \
                np.sign(f_tsz(nu.max(), const) - row[f'f_passband_{conv}']) else np.nan
            row[f'nu_centroid_{conv}_ghz'] = float(np.trapz(w * nu, nu) / np.trapz(w, nu) / 1e9)
        rows.append(row)
    return rows


def main(argv: Optional[List[str]] = None) -> None:
    parser = argparse.ArgumentParser(description='Print the effective tSZ coefficients of the ACT DR6 passbands')
    parser.add_argument('--passband-dir', default=PASSBAND_DIR)
    parser.add_argument('--constants', default='codata')
    args = parser.parse_args(argv)
    rows = passband_table(args.passband_dir, args.constants)
    keys = list(rows[0])
    print('| ' + ' | '.join(keys) + ' |')
    print('|' + '---|' * len(keys))
    for r in rows:
        print('| ' + ' | '.join(v if isinstance(v, str) else f"{v:.5f}" for v in r.values()) + ' |')


if __name__ == '__main__':
    main()
