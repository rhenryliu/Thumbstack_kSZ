"""
tsz_planck_dust.py
Six-band (ACT 90/150/220 + Planck 353/545/857 GHz) tSZ + dust fit of the 5' CAP stacks, and its use.

    python tsz_planck_dust.py -p configs/tsz/planck_dust_fit.yaml [--samples LRG_z1 ...] [--no-figures]

Model, per band b and aperture i (data minus random, micro-K_CMB x sr; tsz_sed's eq13 convention):

    d_{b,i} = a_b y_i + g_b(beta, T_d) D_i ,

a_b the band-integrated non-relativistic tSZ response [uK_CMB per unit y] and g_b the band-integrated modified
blackbody nu^(3+beta) / (exp(h nu / k T_d) - 1) in CMB units, normalised to 1 for a delta band at nu_ref (220 GHz:
D is the dust a monochromatic 220 GHz map would see). This is the plan's d = T_CMB [a y + g D] with a and D
rescaled. ACT bands: the DR6 array passbands as in tsz_sed ('passband', convention 'rj', pa5/pa5/pa4; decision
A2). Planck bands: the RIMO bandpasses with the published unit conversion (tsz_planck: w = tau dB/dT, times
UC_IRAS,RIMO / UC_IRAS,published at 545 and 857 GHz). T_d is the OBSERVER-frame temperature of the modified
blackbody (no redshift in the model); the rest-frame temperature of a source at z is (1 + z) T_d.

Fit: y_i and D_i free in every aperture (generalised least squares, linear at fixed beta, T_d), beta and T_d
global, by profile likelihood on a (beta, T_d) grid (coefficients on the grid computed in one matrix product per
band) refined by a Nelder-Mead minimisation with the exact band integrals. Covariance: the joint jackknife
covariance of the stack across bands and apertures (``cov`` key), its inverse times the Hartlap factor
h(n_patch, n_bands n_apertures). Reported: chi2/dof and PTE, beta and T_d with Delta chi2 = 1 intervals of
their profile curves, the Fisher (linearised) marginal errors and the beta-T_d correlation, y and D per
aperture with their errors conditional on (beta, T_d) and marginalised over them (Fisher). Variants: the six
bands; the six with the 857 GHz dust response scaled (the RIMO bandpass reproduces the published alpha = 4 colour
correction at 857 GHz only to 1.05%, tsz_planck); five bands without 857; the three ACT bands with beta and T_d
free and with T_d = 20 K (the Phase 1 convention), to show what Planck adds.

Robustness variants (config ``variants``): ``r_min_arcmin`` drops apertures (7-15': the Planck beam and pixel-window
uncertainty sits at R = 5', beam_effects), ``response_scale`` scales a and g of a band (the 545/857 GHz calibration),
``dust_scale`` g only (the 857 GHz bandpass), ``passband_convention`` the reading of the ACT passbands. The covariance is
inverted through its correlation matrix (inverse_via_correlation), and a missing number of jackknife patches is an
error (hartlap_factor).

Use (config section ``use``):

a. At 5': the six-band y per aperture against the two y maps reconvolved to the same 5' beam and filtered with
   the same CAP apertures: amplitude ratio s = x^T A y / x^T A x (A = C_xx^-1, tsz_compare.amplitude_ratio) over all
   apertures with its error at fixed (beta, T_d) from the joint jackknife covariance, the half-range of s over the
   beta profile's 1 sigma end points (T_d profiled) as a systematic, and the plain sum ratio.
b. At ACT resolution: the existing level 1 fit of the night tapered trio (v2 filter, 9 bins, the 5x random stacks
   data minus random-s1+s2 of stack_more_randoms_*.yaml) with beta free at T_d = 20 K (Phase 1) and with (beta,
   T_d) FIXED to this sample's six-band values and to the two 1 sigma end points of its beta profile; y per v2 bin
   for each, and its amplitude over R0 >= 2.875' relative to the two tapered y maps (as tsz_phase1_summary's
   route_s_amplitude: GLS operator at the fixed (beta, T_d), joint jackknife covariance), with the sum ratio.
c. ``{out_dir}/cap5_data_{sample}.npz``: the 5' CAP profiles (six-band y, the two y maps) with covariances,
   radii, the filter definition and the beam, for a comparison with simulations.

Outputs under ``paths.out_dir`` ($TSZ/planck_dust/): fit_summary, y_cap5_{sample}, amplitude_cap5,
act_refit_{sample}, act_refit_amplitude (csv and md), cap5_data_{sample}.npz, figures/, README.md; figures copied
to ``paths.figure_copy_root/YYYY-MM/MM-DD/`` of the run date.
"""
import argparse
import datetime
import json
import os
import shutil
import sys
from typing import Dict, List, Optional, Sequence

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy import optimize, stats  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tsz_compare  # noqa: E402
import tsz_planck  # noqa: E402
import tsz_sed  # noqa: E402
import tsz_stack  # noqa: E402
from tsz_maps import check_inside  # noqa: E402
from tsz_pilot_summary import save_figure, write_table  # noqa: E402

ACT_BANDS = ('f090', 'f150', 'f220')
SIX_BANDS = ('f090', 'f150', 'f220', 'f353', 'f545', 'f857')
ARCMIN2_PER_SR = (180. * 60. / np.pi)**2

ONE_SPECTRUM = ("one dust spectrum across scales assumed: (beta, T_d) fitted to the 5' CAP at 5-15 arcmin, applied to "
                "the 1-6 arcmin v2-filter profile")
SOURCES_CAVEAT = ("Point sources: the ACT maps are map_srcfree (catalogue sources subtracted), the Planck maps are not; "
                  "sources associated with the galaxies are removed at 90/150/220 GHz and present at 353/545/857 GHz. "
                  "Dropping objects with a masked pixel within sqrt(2) R_max removes only the brightest. The ACT night "
                  "trio with sources (map, indices 8-10 of common_beam_planck_dust.yaml) can be filtered to test this.")
# Planck HEALPix nside 2048 pixel: side sqrt(4 pi / N_pix) = 1.718'; a square top hat of side s has an rms of s / sqrt(12)
# per axis, i.e. a Gaussian-equivalent FWHM of sqrt(8 ln 2) s / sqrt(12) = 1.168' (in quadrature)
PIXWIN_FWHM_NSIDE2048 = float(np.sqrt(8. * np.log(2.)) * np.sqrt(4. * np.pi / (12 * 2048**2)) * 180. * 60. / np.pi
                              / np.sqrt(12.))


def cap_point_source(fwhm_arcmin: float, R: np.ndarray) -> np.ndarray:
    """Continuous CAP ('diskring') response to a unit-flux point source in a Gaussian beam: 2 P(R) - P(sqrt(2) R),
    P(r) = 1 - exp(-r^2 / 2 sigma^2) the enclosed flux (no stamp pixelisation)."""
    sig = fwhm_arcmin / np.sqrt(8. * np.log(2.))
    P = lambda r: 1. - np.exp(-0.5 * (np.asarray(r, float) / sig)**2)  # noqa: E731
    return 2. * P(R) - P(np.sqrt(2.) * np.asarray(R, float))


def beam_effects(radii: Sequence[float], target: float = 5.0) -> List[Dict]:
    """Relative change of the CAP response to a point source at each aperture if the Planck input beam assumed by the
    common-beam step (tsz_maps.PLANCK_FWHM_ARCMIN, FWHM1) is not the map's: the output beam is then a Gaussian of
    FWHM sqrt(target^2 - FWHM_assumed^2 + FWHM_true^2) instead of the target. Cases: the HEALPix pixel window not in
    FWHM1 (true = sqrt(FWHM1^2 + PIXWIN_FWHM_NSIDE2048^2)); the core of FWHM2 (Planck 2018 III Table 12: 4.92, 4.67,
    4.22'); the FEBeCoP mean FWHM (PLA wiki 'Effective Beams': 4.818, 4.682, 4.325'). A point source is the worst
    case: an extended profile changes less."""
    from tsz_maps import PLANCK_FWHM_ARCMIN
    alt = {'FWHM2 core (2018 III Table 12)': {'f353': 4.92, 'f545': 4.67, 'f857': 4.22},
           'FEBeCoP mean FWHM (PLA wiki)': {'f353': 4.818, 'f545': 4.682, 'f857': 4.325}}
    R = np.asarray(radii, float)
    ref = cap_point_source(target, R)
    rows = []
    for f, f1 in PLANCK_FWHM_ARCMIN.items():
        cases = {'pixel window not in FWHM1': np.hypot(f1, PIXWIN_FWHM_NSIDE2048)}
        cases.update({k: v[f] for k, v in alt.items()})
        for case, true in cases.items():
            eff = np.sqrt(target**2 - f1**2 + true**2)
            for Ri, r in zip(R, cap_point_source(eff, R) / ref - 1.):
                rows.append({'band': f, 'case': case, 'fwhm_assumed': f1, 'fwhm_true': float(true),
                             'fwhm_output': float(eff), 'R_arcmin': float(Ri), 'cap_response_change': float(r)})
    return rows


# The CAP filter of make_tsz_stacks_yaml.py with filterType 'diskring' (ThumbStack.aperturePhotometryFilter):
FILTER_DEFINITION = (
    "ThumbStack 'diskring' (thumbstack.py aperturePhotometryFilter, analyzeObject): on a 0.25' CEA stamp centred on "
    "the object (map values bilinearly interpolated at the stamp pixel centres, enmap.at order 1; stamp side "
    "ceil(2 sqrt(2) R_max) arcmin), with r the distance of a stamp pixel centre from the object: disk pixels r <= R "
    "(weight 1), ring pixels R < r <= sqrt(2) R (weight -N_disk / N_ring, so the weights sum to exactly zero), output "
    "sum over pixels of (pixel area [sr]) x weight x map, in map unit x sr. Objects with any masked pixel within "
    "sqrt(2) R_max are dropped (filtmask of the last aperture), no outlier cut, uniform weights; data minus random-s1.")


##################################################################################
# bands and coefficients

def make_bands(sed_cfg: Dict, const: Dict[str, float]) -> Dict[str, Dict]:
    """The ACT passbands (tsz_sed 'passband') and the Planck bands (tsz_planck.planck_band), by band name."""
    bands = tsz_sed.make_bands('passband', sed_cfg)
    for f in tsz_planck.PLANCK_FREQS:
        bands[f] = tsz_planck.planck_band(f, const, sed_cfg.get('planck_rimo', tsz_planck.RIMO_PATH))
    return bands


def _quad(nu: np.ndarray) -> np.ndarray:
    """Trapezoid weights: sum(q f) = np.trapz(f, nu)."""
    q = np.zeros_like(nu)
    dn = np.diff(nu)
    q[:-1] += 0.5 * dn
    q[1:] += 0.5 * dn
    return q


def coefficient_grid(bands: Dict[str, Dict], order: Sequence[str], beta_grid: np.ndarray, td_grid: np.ndarray,
                     const: Dict[str, float], dust_convention: str = 'eq13', nu_ref: float = 220.e9,
                     dust_scale: Optional[Dict[str, float]] = None,
                     response_scale: Optional[Dict[str, float]] = None):
    """a (nb,) and g (n_beta, n_T, nb) on a grid; equal to tsz_planck.coefficients at every node."""
    h, k = const['h'], const['k']
    a = tsz_planck.coefficients(bands, order, 1., 20., const, dust_convention, nu_ref,
                                response_scale=response_scale)[0]
    g = np.zeros((len(beta_grid), len(td_grid), len(order)))
    norm = np.array([[float(tsz_sed.dust_sed_cmb(np.array(nu_ref), b, t, const, dust_convention)) for t in td_grid]
                     for b in beta_grid])
    for j, name in enumerate(order):
        band = bands[name]
        if np.ndim(band['nu']) == 0:
            nu, wq = np.atleast_1d(float(band['nu'])), np.ones(1)
        else:
            nu = band['nu']
            wq = tsz_sed.band_weights(nu, band['tau'], const, band.get('convention', 'rj')) * _quad(nu)
            wq = wq / wq.sum()
        cmb = tsz_sed.dB_dT(nu, const['T_cmb'], const)
        conv = 1. / cmb if dust_convention == 'eq13' else cmb
        E = 1. / np.expm1(np.outer(1. / td_grid, h * nu / k))                    # (nT, nnu)
        P = nu[None, :]**(3. + beta_grid[:, None]) * (wq * conv)[None, :]       # (nbeta, nnu)
        g[:, :, j] = (P @ E.T) * float(band.get('scale', 1.))
    g /= norm[:, :, None]
    if dust_scale:
        g *= np.array([float(dust_scale.get(b, 1.)) for b in order])[None, None, :]
    if response_scale:
        g *= np.array([float(response_scale.get(b, 1.)) for b in order])[None, None, :]
    return a, g


def inverse_via_correlation(cov: np.ndarray) -> np.ndarray:
    """C^-1 computed as D^-1 R^-1 D^-1 with D = diag(sqrt(C_ii)) and R the correlation matrix.

    The six bands' profiles differ by up to about 1e5 in scale (857 GHz dust against 90 GHz), so C itself is badly
    scaled; R is not (its condition number is that of the correlations alone).

    Raises:
        ValueError: If a diagonal element is not positive.
    """
    sd = np.sqrt(np.diag(cov))
    if not np.all(np.isfinite(sd)) or np.any(sd <= 0):
        raise ValueError("covariance with a non-positive diagonal element")
    R = cov / np.outer(sd, sd)
    Rinv = np.linalg.inv(0.5 * (R + R.T))
    return Rinv / np.outer(sd, sd)


def hartlap_factor(n_samples: Optional[int], p: int) -> float:
    """tsz_stack.hartlap, but an error when the number of samples is unknown (it would silently be 1)."""
    if n_samples is None:
        raise ValueError("the stack's meta has no number of jackknife patches / bootstrap samples: no Hartlap factor")
    return tsz_stack.hartlap(int(n_samples), p)


def design(a: np.ndarray, g: np.ndarray, n: int, r: Optional[np.ndarray] = None) -> np.ndarray:
    """Design matrix (nb n, 2 n): band-major data, parameters (y_1..y_n, D_1..D_n); with r (the bands' responses to a
    CMB fluctuation, cmb_response) (nb n, 3 n), parameters (y, D, c) with c the blackbody (primary CMB) amplitude per
    aperture in uK_CMB x sr."""
    eye = np.eye(n)
    if r is None:
        return np.vstack([np.hstack([a[b] * eye, g[b] * eye]) for b in range(len(a))])
    return np.vstack([np.hstack([a[b] * eye, g[b] * eye, r[b] * eye]) for b in range(len(a))])


def cmb_response(bands: Dict[str, Dict], order: Sequence[str], const: Dict[str, float],
                 response_scale: Optional[Dict[str, float]] = None) -> np.ndarray:
    """Response of each band's micro-K_CMB map to a CMB temperature fluctuation (spectrum 1 in CMB units): exactly 1
    for a CMB-calibrated band (the ACT bands, 353 GHz); for 545 and 857 GHz, converted from MJy/sr with the published
    UC_IRAS, UC_IRAS,RIMO / UC_IRAS,published (the bands' ``scale``; tsz_planck.planck_band). Times response_scale."""
    r = np.array([tsz_planck.band_response(lambda nu: np.ones_like(np.asarray(nu, float)), bands[b], const)
                  for b in order])
    if response_scale:
        r = r * np.array([float(response_scale.get(b, 1.)) for b in order])
    return r


def gls_operator(a, g, n, cinv, r: Optional[np.ndarray] = None):
    """(G, chi2 function): theta = G d, G = (A^T C^-1 A)^-1 A^T C^-1 (the Hartlap factor cancels)."""
    A = design(a, g, n, r)
    F = A.T @ cinv @ A
    return np.linalg.solve(F, A.T @ cinv), A, F


##################################################################################
# the N-band fit

def nband_fit(d: np.ndarray, cov: np.ndarray, bands: Dict[str, Dict], order: Sequence[str], const: Dict[str, float],
              beta_grid: np.ndarray, td_grid: np.ndarray, hartlap: float = 1., dust_convention: str = 'eq13',
              nu_ref: float = 220.e9, dust_scale: Optional[Dict[str, float]] = None, td_fixed: Optional[float] = None,
              refine: bool = True, response_scale: Optional[Dict[str, float]] = None, cmb: bool = False) -> Dict:
    """y_i, D_i (and with cmb a blackbody amplitude c_i) free per aperture; beta (and T_d unless td_fixed) global.

    Args:
        d: (nb, n) band profiles, in the order of ``order``.
        cov: (nb n, nb n) joint covariance, band-major.
        bands, order, const, dust_convention, nu_ref, dust_scale, response_scale: As coefficient_grid.
        beta_grid, td_grid: Grids of the profile likelihood (td_grid ignored with td_fixed).
        hartlap: Factor on the inverse covariance.
        td_fixed: Fix T_d [K] (only beta profiled).
        refine: Refine the grid minimum with the exact band integrals (Nelder-Mead).

    Returns:
        Dict with beta, T_d, chi2, dof, pte, at_edge, the profile curves and Delta chi2 = 1 intervals, the
        Fisher marginal errors and beta-T_d correlation, y, D, a, g and their conditional (fixed beta, T_d) and
        marginal covariances, the chi2 grid and G (the GLS operator at the best fit).
    """
    nb, n = d.shape
    if cov.shape != (nb * n, nb * n):
        raise ValueError(f"covariance {cov.shape} for data {d.shape}")
    dv = d.ravel()
    cinv = hartlap * inverse_via_correlation(cov)
    tds = np.array([td_fixed], float) if td_fixed is not None else np.asarray(td_grid, float)
    a, ggrid = coefficient_grid(bands, order, np.asarray(beta_grid, float), tds, const, dust_convention, nu_ref,
                                dust_scale, response_scale)

    rc = cmb_response(bands, order, const, response_scale) if cmb else None
    nl = (3 if cmb else 2) * n                 # linear parameters: y, D (and c)

    def chi2_of(g):
        G, A, _ = gls_operator(a, g, n, cinv, rc)
        r = dv - A @ (G @ dv)
        return float(r @ cinv @ r)

    chi = np.array([[chi2_of(ggrid[i, j]) for j in range(len(tds))] for i in range(len(beta_grid))])
    i0, j0 = np.unravel_index(np.nanargmin(chi), chi.shape)
    at_edge = bool(i0 in (0, len(beta_grid) - 1) or (td_fixed is None and j0 in (0, len(tds) - 1)))

    def exact_g(beta, td):
        return tsz_planck.coefficients(bands, order, beta, td, const, dust_convention, nu_ref, dust_scale,
                                       response_scale)[1]

    beta, td = float(beta_grid[i0]), float(tds[j0])
    if refine:
        if td_fixed is None:
            def f(p):
                if not (beta_grid[0] <= p[0] <= beta_grid[-1] and tds[0] <= p[1] <= tds[-1]):
                    return 1e30
                return chi2_of(exact_g(p[0], p[1]))
            res = optimize.minimize(f, [beta, td], method='Nelder-Mead',
                                    options={'xatol': 1e-4, 'fatol': 1e-6, 'maxiter': 2000})
            if res.fun <= chi[i0, j0] + 1e-9:
                beta, td = float(res.x[0]), float(res.x[1])
        else:
            lo_b, hi_b = beta_grid[max(i0 - 1, 0)], beta_grid[min(i0 + 1, len(beta_grid) - 1)]
            if hi_b > lo_b:
                res = optimize.minimize_scalar(lambda b: chi2_of(exact_g(b, td)), bounds=(lo_b, hi_b), method='bounded',
                                               options={'xatol': 1e-6})
                if res.fun <= chi[i0, j0] + 1e-9:
                    beta = float(res.x)
    # a refined minimum that lands on a bound of the grid is at the edge as well: its y is the bounded value
    at_edge = at_edge or bool(
        min(beta - beta_grid[0], beta_grid[-1] - beta) < 1e-3 * (beta_grid[-1] - beta_grid[0])
        or (td_fixed is None and min(td - tds[0], tds[-1] - td) < 1e-3 * (tds[-1] - tds[0])))
    g = exact_g(beta, td)
    G, A, F = gls_operator(a, g, n, cinv, rc)
    theta = G @ dv
    r = dv - A @ theta
    chi2 = float(r @ cinv @ r)
    npar = nl + (1 if td_fixed is not None else 2)
    dof = nb * n - npar
    prof_b = _profile(chi, tds)
    b_lo, b_hi = tsz_sed._interval(np.asarray(beta_grid, float), prof_b, min(chi2, prof_b.min()), beta)
    out = {'order': list(order), 'beta': beta, 'T_d': td, 'td_fixed': td_fixed, 'chi2': chi2, 'dof': int(dof),
           'pte': float(stats.chi2.sf(chi2, dof)) if dof > 0 else np.nan, 'at_edge': at_edge, 'hartlap': hartlap,
           'beta_grid': np.asarray(beta_grid, float), 'td_grid': tds, 'chi2_grid': chi, 'profile_beta': prof_b,
           'beta_lo': b_lo, 'beta_hi': b_hi, 'a': a, 'g': g, 'G': G,
           'y': theta[:n], 'D': theta[n:2 * n], 'cov_theta_cond': np.linalg.inv(F), 'cmb': bool(cmb), 'r_cmb': rc,
           'c': theta[2 * n:3 * n] if cmb else None}
    # T_d along the beta profile (its minimum over the grid at each beta), for the 1 sigma end points
    out['td_of_beta'] = tds[np.nanargmin(chi, axis=1)]
    if td_fixed is None:
        prof_t = _profile(chi.T, np.asarray(beta_grid, float))
        out['profile_td'] = prof_t
        out['td_lo'], out['td_hi'] = tsz_sed._interval(tds, prof_t, min(chi2, prof_t.min()), td)
    else:
        out['profile_td'], out['td_lo'], out['td_hi'] = None, np.nan, np.nan
    # Fisher (linearised) marginalisation over beta and T_d
    eps = {'beta': 1e-3, 'T_d': 1e-3 * max(td, 1.)}
    cols = []
    for name in (('beta',) if td_fixed is not None else ('beta', 'T_d')):
        p, m = (beta + eps['beta'], td) if name == 'beta' else (beta, td + eps['T_d'])
        q, mm = (beta - eps['beta'], td) if name == 'beta' else (beta, td - eps['T_d'])
        dg = (exact_g(p, m) - exact_g(q, mm)) / (2 * eps[name])
        cols.append(np.concatenate([dg[b] * theta[n:2 * n] for b in range(nb)]))
    J = np.column_stack([A] + [c[:, None] for c in cols])
    Ff = J.T @ cinv @ J
    try:
        cm = np.linalg.inv(Ff)
    except np.linalg.LinAlgError:
        cm = np.full_like(Ff, np.nan)
    out['cov_theta_marg'] = cm[:nl, :nl]
    dg = np.diag(cm)
    ok = np.isfinite(dg) & (dg > 0)           # a degenerate Fisher matrix (e.g. beta and T_d from three bands): nan
    out['beta_err_fisher'] = float(np.sqrt(dg[nl])) if ok[nl] else np.nan
    if td_fixed is None:
        out['T_d_err_fisher'] = float(np.sqrt(dg[nl + 1])) if ok[nl + 1] else np.nan
        out['corr_beta_td'] = (float(cm[nl, nl + 1] / np.sqrt(dg[nl] * dg[nl + 1]))
                               if ok[nl] and ok[nl + 1] else np.nan)
    else:
        out['T_d_err_fisher'], out['corr_beta_td'] = np.nan, np.nan
    return out


def _profile(chi: np.ndarray, other: np.ndarray) -> np.ndarray:
    """Minimum of each row of chi over the other parameter's grid, refined by a parabola through the grid minimum
    and its two neighbours (the grid alone biases a profile upwards, so Delta chi2 = 1 intervals come out narrow)."""
    out = np.nanmin(chi, axis=1)
    if len(other) < 3:
        return out
    for i in range(chi.shape[0]):
        j = int(np.nanargmin(chi[i]))
        if 0 < j < len(other) - 1:
            x, yv = other[j - 1:j + 2], chi[i, j - 1:j + 2]
            c2, c1, c0 = np.polyfit(x - x[1], yv, 2)
            if c2 > 0:
                out[i] = min(out[i], c0 - c1**2 / (4. * c2))
    return out


def endpoint_params(fit: Dict) -> List[Dict]:
    """(beta, T_d) at the best fit and at the two Delta chi2 = 1 end points of the beta profile (T_d profiled)."""
    pts = [{'label': 'best', 'beta': fit['beta'], 'T_d': fit['T_d']}]
    for lab, b in (('beta-1sigma', fit['beta_lo']), ('beta+1sigma', fit['beta_hi'])):
        if b is None or not np.isfinite(b):
            pts.append({'label': lab, 'beta': np.nan, 'T_d': np.nan})
            continue
        td = fit['td_fixed'] if fit['td_fixed'] is not None else float(np.interp(b, fit['beta_grid'], fit['td_of_beta']))
        pts.append({'label': lab, 'beta': float(b), 'T_d': td})
    return pts


##################################################################################
# inputs

def _cfg(path: str, base: str) -> Dict:
    with open(path if os.path.isabs(path) else os.path.join(base, path)) as f:
        return yaml.safe_load(f)


def load_difference(stack_cfg: Dict, minuend: str, subtrahend: str, label: str = 'none') -> Dict:
    """The data-minus-random output of a tsz_stack config (tsz_phase1_summary.load conventions)."""
    res = tsz_stack.resolve(stack_cfg)
    cat = stack_cfg['data']['cat_names'][0]
    key = (cat, minuend, subtrahend, None, label)
    if key not in res['differences']:
        raise KeyError(f"no difference {key} in {stack_cfg['stack_tag']}")
    path = res['differences'][key]['npz']
    if not os.path.isfile(path):
        raise FileNotFoundError(path)
    with np.load(path, allow_pickle=False) as f:
        out = {k: f[k] for k in f.files}
    out['meta'] = json.loads(str(out['meta'])) if 'meta' in out else {}
    out['tags'] = [str(t) for t in out['map_tags']]
    out['path'] = path
    return out


def block(st: Dict, tags: Sequence[str], key: str):
    """Profiles of the given maps (concatenated, map-major) and their joint covariance block."""
    n = st['profile'].shape[1]
    missing = [t for t in tags if t not in st['tags']]
    if missing:
        raise KeyError(f"maps {missing} not in {st['path']}")
    ks = [st['tags'].index(t) for t in tags]
    idx = np.concatenate([np.arange(k * n, (k + 1) * n) for k in ks])
    return np.concatenate([st['profile'][k] for k in ks]), st[key][np.ix_(idx, idx)], idx


def grid_from(g: Dict) -> np.ndarray:
    return np.arange(g['start'], g['stop'] + 0.5 * g['step'], g['step'])


##################################################################################
# the 5' analysis of one sample

def block_sel(st: Dict, tags: Sequence[str], key: str, sel: np.ndarray):
    """block() restricted to the apertures ``sel`` of every map (map-major)."""
    n = st['profile'].shape[1]
    x, C, idx = block(st, tags, key)
    keep = np.concatenate([k * n + np.flatnonzero(sel) for k in range(len(tags))])
    return x[keep], C[np.ix_(keep, keep)]


def variant_setup(var: Dict, bands: Dict, sed: Dict, const: Dict, cache: Dict, radii: np.ndarray):
    """Bands (with the variant's ACT passband convention), that convention, and the aperture selection."""
    conv = var.get('passband_convention', sed.get('passband_convention', 'rj'))
    if conv != sed.get('passband_convention', 'rj'):
        if conv not in cache:
            cache[conv] = make_bands(dict(sed, passband_convention=conv), const)
        bands = cache[conv]
    sel = radii >= float(var.get('r_min_arcmin', 0.)) - 1e-9
    if sel.sum() < 2:
        raise ValueError(f"variant {var['name']}: fewer than two apertures with R >= {var.get('r_min_arcmin')}")
    return bands, conv, sel


def amplitude_rows(name: str, vname: str, fit: Dict, var: Dict, st: Dict, key: str, c5: Dict, sel: np.ndarray,
                   radii: np.ndarray, bands_v: Dict, const: Dict, conv_dust: str, nu_ref: float, pb_conv: str) -> List[Dict]:
    """Amplitude of a fit's y relative to each y map at 5', on the fit's own apertures (module docstring, use a)."""
    order = fit['order']
    nb, ns = len(order), int(sel.sum())
    tagmap = c5['bands']
    tags_all = [tagmap[b] for b in order] + list(c5['ymaps'])
    xall, Call = block_sel(st, tags_all, key, sel)
    T_y = np.zeros((ns, len(tags_all) * ns))
    T_y[:, :nb * ns] = fit['G'][:ns]
    pts = endpoint_params(fit)
    cinv_b = inverse_via_correlation(Call[:nb * ns, :nb * ns])
    rows = []
    for k, ym in enumerate(c5['ymaps']):
        T_m = np.zeros((ns, len(tags_all) * ns))
        T_m[:, (nb + k) * ns:(nb + k + 1) * ns] = np.eye(ns)
        Tm = np.vstack([T_m, T_y])
        v = Tm @ xall
        Cv = Tm @ Call @ Tm.T
        s, se = tsz_compare.amplitude_ratio(v[:ns], v[ns:], Cv)
        one = np.ones(ns)
        sr = float(one @ v[ns:] / (one @ v[:ns]))
        gsum = np.concatenate([-sr * one, one]) / (one @ v[:ns])
        s_end = []
        for p in pts[1:]:
            if not np.isfinite(p['beta']):
                continue
            g = tsz_planck.coefficients(bands_v, order, p['beta'], p['T_d'], const, conv_dust, nu_ref,
                                        var.get('dust_scale'), var.get('response_scale'))[1]
            Tp = np.zeros((ns, len(tags_all) * ns))
            Tp[:, :nb * ns] = gls_operator(fit['a'], g, ns, cinv_b, fit.get('r_cmb'))[0][:ns]
            T2 = np.vstack([T_m, Tp])
            s_end.append(tsz_compare.amplitude_ratio(v[:ns], Tp @ xall, T2 @ Call @ T2.T)[0])
        rows.append({'sample': name, 'reference_map': ym, 'fit': vname, 'apertures': ' '.join(f"{r:g}" for r in radii[sel]),
                     'act_passband_convention': pb_conv, 'beta': fit['beta'], 'T_d_obs': fit['T_d'],
                     's_gls': s, 's_err_stat_fixed_beta_Td': se,
                     's_sys_beta_profile_halfrange': 0.5 * (max(s_end) - min(s_end)) if len(s_end) == 2 else None,
                     'sum_ratio': sr, 'sum_ratio_err_fixed_beta_Td': float(np.sqrt(gsum @ Cv @ gsum))})
    return rows


def cap5_sample(name: str, scfg: Dict, cfg: Dict, bands: Dict, const: Dict) -> Dict:
    """Fits, the comparison with the y maps at 5' and the cap5 arrays of one sample."""
    c5 = cfg['cap5']
    sed = cfg['sed']
    base = cfg['_base']
    st_cfg = _cfg(scfg['cap5_stack'], base)
    st = load_difference(st_cfg, *c5['difference'])
    radii = np.asarray(st['RApArcmin'], float)
    want = np.asarray(c5.get('radii_arcmin', radii), float)
    if radii.shape != want.shape or not np.allclose(radii, want):
        raise ValueError(f"{name}: radii {radii} in {st['path']}, {want} expected (cap5.radii_arcmin)")
    if st.get('filterType') is not None and str(st['filterType']) != 'diskring':
        raise ValueError(f"{name}: filterType {st['filterType']} in {st['path']}, diskring expected")
    key = c5.get('cov', 'cov_jk')
    n_samp = st['meta'].get('n_patch') if key == 'cov_jk' else st['meta'].get('n_boot')
    conv, nu_ref = sed.get('dust_convention', 'eq13'), float(sed.get('nu_ref_ghz', 220.)) * 1e9
    bg, tg = grid_from(sed['beta_grid']), grid_from(sed['td_grid'])
    tagmap = c5['bands']
    fits, setups, cache = {}, {}, {}
    for var in cfg['variants']:
        order = var['bands']
        bands_v, pb_conv, sel = variant_setup(var, bands, sed, const, cache, radii)
        ns = int(sel.sum())
        x, C = block_sel(st, [tagmap[b] for b in order], key, sel)
        h = hartlap_factor(n_samp, len(order) * ns)
        f = nband_fit(x.reshape(len(order), ns), C, bands_v, order, const, bg, tg, hartlap=h,
                      dust_convention=conv, nu_ref=nu_ref, dust_scale=var.get('dust_scale'),
                      td_fixed=var.get('td_fixed'), response_scale=var.get('response_scale'),
                      cmb=bool(var.get('cmb', False)))
        f['variant_meta'] = {'act_passband_convention': pb_conv, 'apertures': ' '.join(f"{r:g}" for r in radii[sel]),
                             'dust_scale': json.dumps(var.get('dust_scale')) if var.get('dust_scale') else '',
                             'response_scale': json.dumps(var.get('response_scale')) if var.get('response_scale') else ''}
        if var.get('cmb'):    # only on the CMB variants, so the other rows keep their columns
            f['variant_meta'].update(cmb_term='free blackbody amplitude c_i per aperture',
                                     cmb_response=' '.join(f"{x:.6g}" for x in f['r_cmb']))
        fits[var['name']] = f
        setups[var['name']] = (var, bands_v, pb_conv, sel)
        print(f"[planck_dust] {name} {var['name']}: beta {f['beta']:.3f} [{f['beta_lo']:.3f}, {f['beta_hi']:.3f}], "
              f"T_d {f['T_d']:.2f} K, chi2 {f['chi2']:.2f} / {f['dof']} (PTE {f['pte']:.3g}), corr {f['corr_beta_td']:.2f}"
              f"{' AT GRID EDGE' if f['at_edge'] else ''}")
    amp_rows = []
    for vname in c5.get('amplitude_variants', [c5['reference_variant']]):
        var, bands_v, pb_conv, sel = setups[vname]
        amp_rows += amplitude_rows(name, vname, fits[vname], var, st, key, c5, sel, radii, bands_v, const, conv,
                                   nu_ref, pb_conv)
    ref = fits[c5['reference_variant']]
    _, _, _, rsel = setups[c5['reference_variant']]
    order = ref['order']
    nb, n = len(order), int(rsel.sum())
    tags_all = [tagmap[b] for b in order] + list(c5['ymaps'])
    xall, Call = block_sel(st, tags_all, key, rsel)
    T_y = np.zeros((n, len(tags_all) * n))
    T_y[:, :nb * n] = ref['G'][:n]
    # cap5 arrays (use c); covariances WITHOUT the Hartlap factor (as cov_joint; 'hartlap' is stored next to them)
    cov_cond_y = ref['G'][:n] @ Call[:nb * n, :nb * n] @ ref['G'][:n].T
    joint_T = np.vstack([T_y] + [np.eye(len(tags_all) * n)[(nb + k) * n:(nb + k + 1) * n] for k in range(len(c5['ymaps']))])
    cap5 = {'radii_arcmin': radii[rsel], 'y_sixband': T_y @ xall, 'D_sixband': ref['D'],
            'cov_y_sixband_fixed_beta_Td': cov_cond_y,
            'cov_y_sixband_marginal_fisher': ref['cov_theta_marg'][:n, :n] * ref['hartlap'], 'hartlap': ref['hartlap'],
            'beta': ref['beta'], 'T_d_obs': ref['T_d'], 'beta_lo': ref['beta_lo'], 'beta_hi': ref['beta_hi'],
            'ymap_tags': np.array(list(c5['ymaps'])),
            'y_maps': np.stack([xall[(nb + k) * n:(nb + k + 1) * n] for k in range(len(c5['ymaps']))]),
            'cov_joint': joint_T @ Call @ joint_T.T,
            'joint_order': np.array(['y_sixband'] + list(c5['ymaps'])),
            'band_profiles_uK_sr': xall[:nb * n].reshape(nb, n), 'band_order': np.array(order),
            'band_tags': np.array([tagmap[b] for b in order]), 'cov_bands': Call[:nb * n, :nb * n],
            'a_uK_per_y': ref['a'], 'g_per_D': ref['g'],
            'act_passband_convention': np.array(ref['variant_meta']['act_passband_convention'])}
    y_rows = _y_rows(name, radii[rsel], ref, xall, Call, nb, c5)
    # additional y profiles (e.g. the explicit CMB term): exported under their own keys, next to the reference's
    for vname, prefix in (c5.get('export_variants') or {}).items():
        f = fits[vname]
        _, _, _, vsel = setups[vname]
        nv = int(vsel.sum())
        xv, Cv = block_sel(st, [tagmap[b] for b in f['order']], key, vsel)
        Gy = f['G'][:nv]
        nl = f['cov_theta_marg'].shape[0]
        cap5.update({prefix: Gy @ xv, f'cov_{prefix}_fixed_beta_Td': Gy @ Cv @ Gy.T,
                     f'cov_{prefix}_marginal_fisher': f['cov_theta_marg'][:nv, :nv] * f['hartlap'],
                     f'{prefix}_radii_arcmin': radii[vsel], f'{prefix}_beta': f['beta'], f'{prefix}_T_d_obs': f['T_d'],
                     f'{prefix}_variant': np.array(vname)})
        if f['cmb']:
            Gc = f['G'][2 * nv:3 * nv]
            cap5.update({f'{prefix}_c_cmb_uK_sr': Gc @ xv, f'{prefix}_cov_c_fixed_beta_Td': Gc @ Cv @ Gc.T,
                         f'{prefix}_cov_c_marginal_fisher': f['cov_theta_marg'][2 * nv:3 * nv, 2 * nv:3 * nv]
                         * f['hartlap'], f'{prefix}_cmb_response': f['r_cmb']})
        del nl
    for vname in c5.get('y_table_variants') or []:
        f = fits[vname]
        _, _, _, vsel = setups[vname]
        nv = int(vsel.sum())
        ce, me = np.sqrt(np.diag(f['cov_theta_cond'])), np.sqrt(np.diag(f['cov_theta_marg']))
        rv = radii[vsel]
        for row in y_rows:
            hit = np.flatnonzero(np.isclose(rv, row['R_arcmin']))
            j = int(hit[0]) if len(hit) else None
            row[f'y_{vname}_sr'] = f['y'][j] if j is not None else None
            row[f'y_{vname}_err_fixed'] = ce[j] if j is not None else None
            row[f'y_{vname}_err_marginal'] = me[j] if j is not None else None
            row[f'y_{vname}_over_y_sixband'] = f['y'][j] / row['y_sixband_sr'] if j is not None else None
            if f['cmb']:
                row[f'c_{vname}_uK_sr'] = f['c'][j] if j is not None else None
                row[f'c_{vname}_err_fixed'] = ce[2 * nv + j] if j is not None else None
                row[f'c_{vname}_err_marginal'] = me[2 * nv + j] if j is not None else None
    return {'name': name, 'radii': radii[rsel], 'fits': fits, 'amp_rows': amp_rows, 'cap5': cap5, 'stack': st,
            'n_samples': n_samp, 'cov_key': key, 'y_rows': y_rows, 'setups': setups}


def _grid_chi2(f: Dict, beta: float, td: float) -> float:
    """chi2 of a fit's grid at the node nearest to (beta, T_d)."""
    i = int(np.argmin(np.abs(f['beta_grid'] - beta)))
    j = int(np.argmin(np.abs(f['td_grid'] - td)))
    return float(f['chi2_grid'][i, j])


def cmb_rows(name: str, res: Dict, pairs: Dict[str, str]) -> List[Dict]:
    """The explicit-CMB variants against their base variant: sum of y with errors (fixed beta, T_d and Fisher
    marginal, with the Hartlap factor), the per-aperture ratio, the CMB amplitudes' chi2 against zero (conditional
    covariance) and the chi2 improvement over the base fit."""
    rows = []
    for cv, base in pairs.items():
        if cv not in res['fits'] or base not in res['fits']:
            continue
        f, b = res['fits'][cv], res['fits'][base]
        if f['variant_meta']['apertures'] != b['variant_meta']['apertures']:
            raise ValueError(f"{name}: the CMB variant {cv} ({f['variant_meta']['apertures']}) and its base {base} "
                             f"({b['variant_meta']['apertures']}) use different apertures")
        n = len(f['y'])
        one = np.ones(n)
        Cc, Cm = f['cov_theta_cond'], f['cov_theta_marg']
        bc, bm = b['cov_theta_cond'], b['cov_theta_marg']
        c, Ccc = f['c'], Cc[2 * n:3 * n, 2 * n:3 * n]
        chi_c = float(c @ np.linalg.solve(Ccc, c))
        rows.append({'sample': name, 'variant': cv, 'base': base,
                     'apertures': f['variant_meta']['apertures'],
                     'sum_y_base_sr': float(b['y'].sum()), 'sum_y_base_err_fixed': float(np.sqrt(one @ bc[:n, :n] @ one)),
                     'sum_y_base_err_marginal': float(np.sqrt(one @ bm[:n, :n] @ one)),
                     'sum_y_cmb_sr': float(f['y'].sum()), 'sum_y_cmb_err_fixed': float(np.sqrt(one @ Cc[:n, :n] @ one)),
                     'sum_y_cmb_err_marginal': float(np.sqrt(one @ Cm[:n, :n] @ one)),
                     'sum_ratio_cmb_over_base': float(f['y'].sum() / b['y'].sum()),
                     'ratio_per_aperture': ' '.join(f"{x:.4g}" for x in f['y'] / b['y']),
                     'c_uK_sr': ' '.join(f"{x:.4g}" for x in c),
                     'c_over_err': ' '.join(f"{x:.2f}" for x in c / np.sqrt(np.diag(Ccc))),
                     'chi2_c_vs_0': chi_c, 'dof_c': n, 'pte_c_vs_0': float(stats.chi2.sf(chi_c, n)),
                     'chi2_base': b['chi2'], 'dof_base': b['dof'], 'pte_base': b['pte'],
                     'chi2_cmb': f['chi2'], 'dof_cmb': f['dof'], 'pte_cmb': f['pte'],
                     'delta_chi2': b['chi2'] - f['chi2'], 'beta_base': b['beta'], 'T_d_base': b['T_d'],
                     'beta_cmb': f['beta'], 'T_d_cmb': f['T_d'], 'cmb_at_grid_edge': f['at_edge'],
                     # the CMB term opens a second (beta, T_d) valley (cold, steep dust + a large blackbody term; tests):
                     # the CMB fit's chi2 at the base fit's (beta, T_d), nearest grid node, against its minimum
                     'chi2_cmb_at_base_beta_Td': _grid_chi2(f, b['beta'], b['T_d']),
                     'cmb_response': f['variant_meta']['cmb_response']})
    return rows


def _variant(cfg: Dict, name: str) -> Dict:
    for v in cfg['variants']:
        if v['name'] == name:
            return v
    raise KeyError(name)


def _y_rows(name, radii, ref, xall, Call, nb, c5):
    n = len(radii)
    rows = []
    ce = np.sqrt(np.diag(ref['cov_theta_cond']))
    me = np.sqrt(np.diag(ref['cov_theta_marg']))
    for i, R in enumerate(radii):
        row = {'sample': name, 'R_arcmin': R, 'y_sixband_sr': ref['y'][i], 'err_fixed_beta_Td': ce[i],
               'err_marginal_fisher': me[i], 'D_uK_sr': ref['D'][i], 'D_err_fixed': ce[n + i],
               'y_sixband_arcmin2': ref['y'][i] * ARCMIN2_PER_SR}
        for k, ym in enumerate(c5['ymaps']):
            j = (nb + k) * n + i
            row[f'{ym}_sr'] = xall[j]
            row[f'{ym}_err'] = float(np.sqrt(Call[j, j]))
        rows.append(row)
    return rows


##################################################################################
# ACT-resolution refit (use b)

def act_refit(name: str, scfg: Dict, cfg: Dict, act_bands: Dict, const: Dict, fit6: Dict) -> Dict:
    """Level 1 of the night tapered trio with beta free (T_d = 20 K) and with (beta, T_d) fixed to the six-band
    values; y per bin and the amplitude against the y maps over R0 >= r_min."""
    ac = cfg['act']
    sed = cfg['sed']
    conv, nu_ref = sed.get('dust_convention', 'eq13'), float(sed.get('nu_ref_ghz', 220.)) * 1e9
    st = load_difference(_cfg(scfg['act_stack'], cfg['_base']), *ac['difference'])
    radii = np.asarray(st['RApArcmin'], float)
    n = len(radii)
    key = ac.get('cov', 'cov_jk')
    n_samp = st['meta'].get('n_patch') if key == 'cov_jk' else st['meta'].get('n_boot')
    trio = [ac['bands'][b] for b in ACT_BANDS]
    x, C, _ = block(st, trio, key)
    d = x.reshape(3, n)
    h = hartlap_factor(n_samp, 3 * n)
    outer = radii >= float(ac.get('r_min', 2.875)) - 1e-9
    pb_conv = cfg['sed'].get('passband_convention', 'rj')
    cases = [{'label': f"free beta, T_d = {ac['free_td']:g} K", 'beta': None, 'T_d': float(ac['free_td'])}]
    for p in endpoint_params(fit6):
        cases.append({'label': f"fixed {p['label']} (six-band)", 'beta': p['beta'], 'T_d': p['T_d'],
                      'assumption': ONE_SPECTRUM})
    rows, amp, ys = [], [], {}
    for c in cases:
        if c['beta'] is not None and not np.isfinite(c['beta']):
            continue
        r1 = tsz_sed.level1_fit(d, C, act_bands, const, c['T_d'], beta_grid=grid_from(ac['beta_grid']),
                                dust_convention=conv, nu_ref=nu_ref, hartlap=h, beta_fixed=c['beta'])
        G, idx = tsz_sed.level1_operator(C, act_bands, const, c['T_d'], r1['beta'], None, conv, nu_ref)
        ys[c['label']] = (r1['y'], np.sqrt(np.diag(r1['cov_y'])))
        for i, R in enumerate(radii):
            rows.append({'sample': name, 'case': c['label'], 'beta': r1['beta'], 'T_d': c['T_d'], 'R0_arcmin': R,
                         'y': r1['y'][i], 'y_err': float(np.sqrt(r1['cov_y'][i, i])), 'chi2': r1['chi2'],
                         'dof': r1['dof'], 'act_passband_convention': pb_conv,
                         'assumption': c.get('assumption', 'beta fitted to the 1-6 arcmin profile itself')})
        for ym in ac['ymaps']:
            xall, Call, _ = block(st, [ym] + trio, key)
            no = int(outer.sum())
            Tm = np.zeros((2 * no, 4 * n))
            Tm[:no, np.flatnonzero(outer)] = np.eye(no)
            Tm[no:, n:] = G[:n][outer]
            v = Tm @ xall
            Cv = Tm @ Call @ Tm.T
            s, se = tsz_compare.amplitude_ratio(v[:no], v[no:], Cv)
            one = np.ones(no)
            sr = float(one @ v[no:] / (one @ v[:no]))
            gs = np.concatenate([-sr * one, one]) / (one @ v[:no])
            amp.append({'sample': name, 'case': c['label'], 'beta': r1['beta'], 'T_d': c['T_d'], 'reference_map': ym,
                        'bins': f"R0 >= {ac.get('r_min', 2.875):g}'", 's_gls': s, 's_err_stat_fixed_beta': se,
                        'act_passband_convention': pb_conv,
                        'assumption': c.get('assumption', 'beta fitted to the 1-6 arcmin profile itself'),
                        'sum_ratio': sr, 'sum_ratio_err': float(np.sqrt(gs @ Cv @ gs)), 'chi2_level1': r1['chi2'],
                        'dof_level1': r1['dof']})
    ymaps = {ym: (st['profile'][st['tags'].index(ym)], np.sqrt(np.diag(st[key]))[st['tags'].index(ym) * n:
                                                                                   (st['tags'].index(ym) + 1) * n])
             for ym in ac['ymaps']}
    return {'rows': rows, 'amp': amp, 'radii': radii, 'ys': ys, 'ymaps': ymaps, 'path': st['path']}


##################################################################################
# figures

def figure_sample(res: Dict, act: Optional[Dict], cfg: Dict, stem: str, root: str) -> None:
    """Band S/N profiles with the model, the beta-T_d chi2 surface, y at 5', and y at ACT resolution."""
    ref = res['fits'][cfg['cap5']['reference_variant']]
    radii = res['radii']
    n = len(radii)
    cap = res['cap5']
    fig, ax = plt.subplots(1, 4 if act else 3, figsize=(22 if act else 16, 4.5))
    err = np.sqrt(np.diag(cap['cov_bands'])).reshape(len(ref['order']), n)
    model = (design(ref['a'], ref['g'], n, ref.get('r_cmb')) @ np.concatenate(
        [ref['y'], ref['D']] + ([ref['c']] if ref.get('cmb') else []))).reshape(len(ref['order']), n)
    for b, bn in enumerate(ref['order']):
        eb = ax[0].errorbar(radii + 0.08 * b, cap['band_profiles_uK_sr'][b] / err[b], yerr=1., fmt='o', ms=3, label=bn)
        ax[0].plot(radii + 0.08 * b, model[b] / err[b], '-', color=eb[0].get_color())
    ax[0].axhline(0, color='k', lw=0.5)
    ax[0].set(xlabel="R [arcmin]", ylabel="d / sigma (points), model / sigma (lines)",
              title=f"{res['name']}: CAP at 5', data - random")
    ax[0].legend(fontsize=7)
    for fname, ls in ((cfg['cap5']['reference_variant'], '-'), ((cfg.get('figures') or {}).get('compare_variant'), '--')):
        if not fname or fname not in res['fits']:
            continue
        f = res['fits'][fname]
        if f['td_fixed'] is not None:
            continue
        dchi = f['chi2_grid'] - np.nanmin(f['chi2_grid'])
        color = 'k' if ls == '-' else 'tab:red'
        ax[1].contour(f['td_grid'], f['beta_grid'], dchi, levels=[2.30, 6.18], linestyles=ls, colors=color)
        ax[1].plot(f['T_d'], f['beta'], 'x', color=color, label=f"{fname}: beta {f['beta']:.2f}, T_d {f['T_d']:.1f} K")
    ax[1].set(xlabel="T_d (observer frame) [K]", ylabel="beta", title="Delta chi2 = 2.30, 6.18")
    ax[1].legend(fontsize=7)
    s = ARCMIN2_PER_SR
    ax[2].errorbar(radii, cap['y_sixband'] * s, yerr=np.sqrt(np.diag(cap['cov_y_sixband_marginal_fisher'])) * s,
                   fmt='ko', label='six-band y (marginal errors)')
    for k, t in enumerate(cap['ymap_tags']):
        e = np.sqrt(np.diag(cap['cov_joint']))[(k + 1) * n:(k + 2) * n]
        ax[2].errorbar(radii + 0.12 * (k + 1), cap['y_maps'][k] * s, yerr=e * s, fmt='s', ms=3, label=str(t))
    ax[2].axhline(0, color='k', lw=0.5)
    ax[2].set(xlabel="R [arcmin]", ylabel="CAP y [arcmin^2]", title="5' beam, CAP")
    ax[2].legend(fontsize=7)
    if act:
        for k, (lab, (y, e)) in enumerate(act['ys'].items()):
            ax[3].errorbar(act['radii'] + 0.04 * k, y * 1e8, yerr=e * 1e8, fmt='o-', ms=3, lw=0.8, label=lab)
        for ym, (y, e) in act['ymaps'].items():
            ax[3].errorbar(act['radii'] - 0.05, y * 1e8, yerr=e * 1e8, fmt='k--', lw=0.8, alpha=0.6, label=ym)
        ax[3].axhline(0, color='k', lw=0.5)
        ax[3].set(xlabel="R0 [arcmin]", ylabel="<Delta y> [1e-8]", title="v2 filter, night trio (5x randoms)")
        ax[3].legend(fontsize=6)
    save_figure(fig, stem, root)


##################################################################################
# run

def run(cfg: Dict, samples: Optional[Sequence[str]] = None, figures: bool = True) -> None:
    """Every sample of the config (module docstring)."""
    root = cfg['output']['root']
    out_dir = cfg['paths']['out_dir'].format(tsz_root=cfg['paths']['tsz_root'])
    check_inside(os.path.join(out_dir, 'x'), root)
    sed = cfg['sed']
    const = tsz_sed.get_constants(sed.get('constants', 'codata'))
    bands = make_bands(sed, const)
    act_bands = {b: bands[b] for b in ACT_BANDS}
    names = list(samples) if samples else list(cfg['samples'])
    fit_rows, y_rows, amp_rows, act_rows, act_amp, cmb_tab = [], [], [], [], [], []
    run_date = datetime.date.today()
    copy_dir = None
    if cfg['paths'].get('figure_copy_root'):
        copy_dir = os.path.join(cfg['paths']['figure_copy_root'], run_date.strftime('%Y-%m'), run_date.strftime('%m-%d'))
    for name in names:
        scfg = cfg['samples'][name]
        res = cap5_sample(name, scfg, cfg, bands, const)
        for vname, f in res['fits'].items():
            fit_rows.append({'sample': name, 'variant': vname, 'bands': ' '.join(f['order']), 'beta': f['beta'],
                             'beta_lo': f['beta_lo'], 'beta_hi': f['beta_hi'], 'beta_err_fisher': f['beta_err_fisher'],
                             'T_d_obs': f['T_d'], 'T_d_lo': f['td_lo'], 'T_d_hi': f['td_hi'],
                             'T_d_err_fisher': f['T_d_err_fisher'], 'T_d_fixed': f['td_fixed'],
                             'corr_beta_Td': f['corr_beta_td'], 'chi2': f['chi2'], 'dof': f['dof'], 'pte': f['pte'],
                             'at_grid_edge': f['at_edge'], 'hartlap': f['hartlap'], 'n_patch': res['n_samples'],
                             **f['variant_meta']})
        y_rows += res['y_rows']
        cmb_tab += cmb_rows(name, res, cfg['cap5'].get('cmb_pairs') or {})
        amp_rows += res['amp_rows']
        cap = dict(res['cap5'])
        cap.update(filter_definition=np.array(FILTER_DEFINITION), filter_type=np.array('diskring'),
                   beam=np.array(cfg['cap5']['beam_note']), units=np.array(
                       "y and y maps: Compton-y x sr (x ARCMIN2_PER_SR for arcmin^2); band profiles: uK_CMB x sr; "
                       "D: uK_CMB x sr at a monochromatic 220 GHz band"),
                   arcmin2_per_sr=ARCMIN2_PER_SR, source_stack=np.array(res['stack']['path']),
                   covariance=np.array(f"{res['cov_key']} over {res['n_samples']} patches (tsz_stack), no Hartlap factor"),
                   model=np.array("d_b = a_b y + g_b(beta, T_d) D, eq13 modified blackbody in CMB units, observer-frame T_d"),
                   sources_caveat=np.array(SOURCES_CAVEAT),
                   meta=np.array(json.dumps({'sample': name, 'config': cfg['_path'], 'reference_variant':
                                             cfg['cap5']['reference_variant'], 'date': run_date.isoformat()})))
        npz = os.path.join(out_dir, f"cap5_data_{name}.npz")
        tsz_stack.save_npz_atomic(npz, root, **cap)
        print(f"[planck_dust] wrote {npz}")
        act = None
        if scfg.get('act_stack'):
            act = act_refit(name, scfg, cfg, act_bands, const, res['fits'][cfg['cap5']['reference_variant']])
            act_rows += act['rows']
            act_amp += act['amp']
            write_table(act['rows'], os.path.join(out_dir, f"act_refit_{name}"), root,
                        note=f"Level 1 of the night tapered trio, {name}, data minus {cfg['act']['difference'][1]} "
                             f"({act['path']}); y per v2 bin [Compton-y], errors at fixed beta (conditional). The 'fixed' "
                             f"cases ASSUME ONE DUST SPECTRUM ACROSS SCALES: {ONE_SPECTRUM}.")
        write_table(res['y_rows'], os.path.join(out_dir, f"y_cap5_{name}"), root,
                    note=f"{name}: six-band y per CAP aperture (5' beam), conditional and Fisher-marginal errors (with the "
                         "Hartlap factor), and the y maps at the same beam and apertures (jackknife errors, no Hartlap). "
                         "Units: Compton-y x sr (y_sixband_arcmin2: x arcmin^2).")
        if figures:
            stem = os.path.join(out_dir, 'figures', f"planck_dust_{name}")
            figure_sample(res, act, cfg, stem, root)
            if copy_dir:
                _copy_figure(stem, copy_dir)
    write_table(cmb_tab, os.path.join(out_dir, 'cmb_term'), root, note=(
        "Explicit CMB term: variants with a free blackbody amplitude c_i per aperture (uK_CMB x sr; response "
        "cmb_response per band: 1 for the CMB-calibrated maps, UC_IRAS,RIMO / UC_IRAS,published at 545 and 857 GHz) "
        "against their base variant: sums of y with errors at fixed (beta, T_d) and Fisher-marginal (with the Hartlap "
        "factor), the per-aperture ratio, c over its conditional error, chi2 of c against 0 (dof = apertures), and "
        "delta_chi2 = chi2(base) - chi2(cmb) for as many extra parameters as apertures. Which variant to quote is the "
        "user's decision; the reference stays 'six'."))
    write_table(fit_rows, os.path.join(out_dir, 'fit_summary'), root, note=(
        "Six-band and variant fits of the 5' CAP stacks (data minus random-s1). beta_lo/hi, T_d_lo/hi: Delta chi2 = 1 "
        "on the profile curves (grid); *_err_fisher: linearised marginal errors; T_d is observer-frame; chi2 with the "
        "Hartlap factor; at_grid_edge: the grid minimum is on the grid's edge. act_passband_convention: the ACT passband "
        "reading of the variant ('rj': tau is the response to a Rayleigh-Jeans source; 'intensity': per unit intensity); "
        "apertures: the R used; dust_scale / response_scale: factors on g / on a and g per band (bandpass and "
        "calibration variants). " + SOURCES_CAVEAT))
    write_table(beam_effects(cfg['cap5']['radii_arcmin']), os.path.join(out_dir, 'beam_effects'), root, note=(
        "Relative change of the CAP response to a point source (worst case) per aperture if the Planck input beam of the "
        "common-beam step (FWHM1 of Planck 2018 III Table 12) is not the map's (tsz_planck_dust.beam_effects): the "
        "HEALPix pixel window not in FWHM1, or the beam core of FWHM2 or of the FEBeCoP mean FWHM. The variants with "
        "apertures 7-15' (r_min_arcmin 7) avoid R = 5', where these effects sit."))
    write_table(amp_rows, os.path.join(out_dir, 'amplitude_cap5'), root, note=(
        "Six-band y over each y map at the same 5' beam and CAP apertures: s_gls = x^T A y / x^T A x (A = C_xx^-1) "
        "with its error at fixed (beta, T_d) from the joint jackknife covariance; s_sys: half the range of s at the beta "
        "profile's 1 sigma end points (T_d profiled); sum ratio of the plain sums with its error."))
    if act_rows:
        write_table(act_amp, os.path.join(out_dir, 'act_refit_amplitude'), root, note=(
            "ACT resolution (v2 filter, night tapered trio, 5x randoms): amplitude of the level 1 y over R0 >= r_min "
            "relative to each tapered y map, beta free at T_d = 20 K and (beta, T_d) fixed to the six-band values of the "
            "same sample (best, and the beta profile's 1 sigma end points); error at fixed beta (a lower bound). "
            "The fixed cases ASSUME ONE DUST SPECTRUM ACROSS SCALES: " + ONE_SPECTRUM + "."))
    readme = README.format(config=cfg['_path'], date=run_date.isoformat(), samples=', '.join(names))
    tsz_stack.save_text_atomic(os.path.join(out_dir, 'README.md'), root, readme)
    print(f"[planck_dust] tables in {out_dir}")


def _copy_figure(stem: str, copy_dir: str) -> None:
    os.makedirs(copy_dir, exist_ok=True)
    for ext in ('png', 'pdf'):
        src = f"{stem}.{ext}"
        dst = os.path.join(copy_dir, os.path.basename(src))
        tmp = f"{dst}.tmp{os.getpid()}"
        shutil.copyfile(src, tmp)
        os.replace(tmp, dst)
    print(f"[planck_dust] copied {os.path.basename(stem)} to {copy_dir}")


README = """# Planck-anchored dust: six-band fits of the 5' CAP stacks

Written by tsz_planck_dust.py ({config}) on {date}; samples {samples}.

- fit_summary: beta, T_d (observer frame), chi2/dof per sample and variant (six bands; 857 GHz dust response scaled;
  five bands without 857; ACT only with T_d free and at 20 K).
- y_cap5_{{sample}}: six-band y per aperture (Compton-y x sr) with conditional and marginal errors, and the y maps at the
  same 5' beam and apertures.
- amplitude_cap5: six-band y over each y map at 5'.
- act_refit_{{sample}}, act_refit_amplitude: the level 1 fit at ACT resolution (v2 filter) with beta free and with (beta,
  T_d) fixed to the six-band values. The fixed cases assume ONE dust spectrum across scales (5-15' CAP -> 1-6' v2 filter).
- beam_effects: the CAP response change per aperture if the Planck beam or pixel window differs from the one assumed.
- Variants: see fit_summary (bands, apertures, ACT passband convention, bandpass and calibration scalings).
- Caveat: the ACT maps are map_srcfree, the Planck maps are not (sources at the galaxies removed in three bands only).
- cap5_data_{{sample}}.npz: the data CAP profiles at 5' for the comparison with simulations (filter definition, beam,
  units and covariances inside).
- figures/: per sample, band profiles and model, the beta-T_d chi2 surface, y at 5', y at ACT resolution.
"""


def main(argv: Optional[List[str]] = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    parser.add_argument('-p', '--path2config', required=True)
    parser.add_argument('--samples', nargs='+', default=None)
    parser.add_argument('--no-figures', action='store_true')
    args = parser.parse_args(argv)
    path = os.path.abspath(args.path2config)
    with open(path) as f:
        cfg = yaml.safe_load(f)
    cfg['_path'] = path
    cfg['_base'] = os.path.dirname(os.path.dirname(os.path.dirname(path)))   # desi/spec_Y3
    run(cfg, args.samples, figures=not args.no_figures)


if __name__ == '__main__':
    main()
