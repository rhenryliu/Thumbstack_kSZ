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

Optional (absent from planck_dust_fit.yaml, so its outputs are unchanged; used by planck_dust_spectrum_only.yaml):
variant key ``r_max_arcmin`` (an upper aperture bound, for inner-aperture fits); ``cap5.split_pairs`` (base ->
[inner, outer]: the spectrum_split table, split_rows); ``act.spectrum_variants`` (act_refit with each listed 5'
spectrum, best and 1 sigma end points, and the act_refit_spectra table); section ``beta_gradient`` (one beta, inner
and outer betas, a beta linear in R0 at ACT resolution: beta_gradient/); ``paths.figure_prefix``; ``readme_note``.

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
    if var.get('r_max_arcmin') is not None:       # optional upper bound (the inner-aperture variants); absent: as before
        sel &= radii <= float(var['r_max_arcmin']) + 1e-9
    if sel.sum() < 2:
        raise ValueError(f"variant {var['name']}: fewer than two apertures with R >= {var.get('r_min_arcmin')}"
                         + (f" and R <= {var['r_max_arcmin']}" if var.get('r_max_arcmin') is not None else ''))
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


def chi2_per_aperture_spectrum(x: np.ndarray, cinv: np.ndarray, a: np.ndarray, gm: np.ndarray) -> float:
    """chi2 of d_{b,i} = a_b y_i + gm[b, i] D_i (y_i, D_i free per aperture; gm (nb, n) the dust response of band b at
    aperture i, so each aperture can have its own spectrum), x band-major, cinv with the Hartlap factor."""
    A = tsz_sed.level1_design_perbin(a, gm)
    F = A.T @ cinv @ A
    r = x - A @ np.linalg.solve(F, A.T @ cinv @ x)
    return float(r @ cinv @ r)


# a joint fit whose inverted correlation matrix has a larger condition number is labelled unreliable (beta gradient)
JOINT_UNRELIABLE_COND = 1e5
JOINT_CAVEAT = ("The joint split/linear intervals and Delta chi2 use the inverse of a 27x27 jackknife correlation with "
                "condition number ~2e7 (100 patches) and are not reliable; the usable numbers are the 'inner bins alone' "
                "and 'outer bins alone' rows (9x9 block, condition number ~1e3; 18x18 block, ~1e5, at the flag's "
                "threshold, so the outer-only interval is the less secure of the two: see cov_corr_cond)")


def corr_cond(cov: np.ndarray) -> float:
    """Condition number of the correlation matrix of cov (the matrix inverse_via_correlation and level1_fit invert,
    up to the diagonal scaling)."""
    sd = np.sqrt(np.diag(cov))
    R = cov / np.outer(sd, sd)
    w = np.linalg.eigvalsh(0.5 * (R + R.T))
    return float(w[-1] / w[0]) if w[0] > 0 else np.inf


def ratio_of_sums(w: np.ndarray, w_ref: np.ndarray, x: np.ndarray, C: np.ndarray):
    """(w.x) / (w_ref.x) and its error by linear propagation through C (both sums from the same data vector x)."""
    S, Sr = float(w @ x), float(w_ref @ x)
    r = S / Sr
    g = (w - r * w_ref) / Sr
    return r, float(np.sqrt(max(g @ C @ g, 0.)))


def split_rows(name: str, res: Dict, pairs: Dict, cfg: Dict, const: Dict) -> List[Dict]:
    """"One spectrum at every scale": for each base variant and its (inner, outer) pair of the same bands on disjoint
    apertures whose union is the base's (config cap5.split_pairs: base -> [inner, outer]):

    - the two separate fits (beta, T_d with their Delta chi2 = 1 intervals, chi2, grid-edge flags);
    - each region's chi2 at the other region's best (beta, T_d) and at the base fit's, minus its own minimum (that
      region's data alone, its own Hartlap factor; 2 parameters);
    - a joint test on the base's data with its full covariance (inner-outer correlations included): one spectrum (the
      base fit, chi2_one) against a spectrum for the inner and one for the outer apertures (4 parameters, Nelder-Mead
      from the separate best fits, from the base's, and from two points along the base's (beta, T_d) degeneracy (its
      beta profile's 1 sigma end points, or beta -/+ 0.5 on its T_d valley), inside the (beta, T_d) grid's bounds):
      Delta chi2 for 2 more parameters and its PTE (the test); extra_starts_changed_min says whether the last two
      starts found a lower minimum. chi2_one is recomputed through the per-aperture design and must equal the base
      fit's. cov_corr_cond: the condition number of the base data's correlation matrix (the matrix inverted).
    - pte_{region}_at_other is None when the other region's fit is at a grid edge (it takes that fit as exact; not
      a test).

    Raises:
        ValueError: If a pair does not split its base (bands, scalings, apertures) or the recomputed chi2 differs.
    """
    sed = cfg['sed']
    conv, nu_ref = sed.get('dust_convention', 'eq13'), float(sed.get('nu_ref_ghz', 220.)) * 1e9
    bg, tg = grid_from(sed['beta_grid']), grid_from(sed['td_grid'])
    st, key, n_samp, tagmap = res['stack'], res['cov_key'], res['n_samples'], cfg['cap5']['bands']
    radii = np.asarray(st['RApArcmin'], float)
    rows = []
    for base, (vin, vout) in pairs.items():
        fb, fi, fo = res['fits'][base], res['fits'][vin], res['fits'][vout]
        varb, bands_v, _, selb = res['setups'][base]
        vari, _, _, seli = res['setups'][vin]
        varo, _, _, selo = res['setups'][vout]
        same = all(v.get(k) == varb.get(k) for v in (vari, varo)
                   for k in ('bands', 'dust_scale', 'response_scale', 'passband_convention', 'cmb', 'td_fixed'))
        if not same or varb.get('cmb') or varb.get('td_fixed') is not None:
            raise ValueError(f"{name}: split pair {vin}/{vout} does not share the bands and settings of {base} "
                             "(or the base has a CMB term or a fixed T_d)")
        if np.any(seli & selo) or not np.array_equal(seli | selo, selb):
            raise ValueError(f"{name}: apertures of {vin} ({radii[seli]}) and {vout} ({radii[selo]}) do not split "
                             f"those of {base} ({radii[selb]})")
        order = fb['order']
        nb, n = len(order), int(selb.sum())
        x, C = block_sel(st, [tagmap[b] for b in order], key, selb)
        cinv = hartlap_factor(n_samp, nb * n) * inverse_via_correlation(C)
        inner = seli[selb]

        def coeff(b, t, order=order, bands_v=bands_v, varb=varb):
            return tsz_planck.coefficients(bands_v, order, b, t, const, conv, nu_ref, varb.get('dust_scale'),
                                           varb.get('response_scale'))[1]

        def chi2_two(q, x=x, cinv=cinv, a=fb['a'], inner=inner):
            gi, go = coeff(q[0], q[1]), coeff(q[2], q[3])
            return chi2_per_aperture_spectrum(x, cinv, a, np.where(inner[None, :], gi[:, None], go[:, None]))

        one = chi2_two([fb['beta'], fb['T_d'], fb['beta'], fb['T_d']])
        if abs(one - fb['chi2']) > 1e-6 * max(1., fb['chi2']):
            raise ValueError(f"{name}: chi2 of {base} recomputed per aperture {one} != {fb['chi2']}")

        def f(q):
            if not (bg[0] <= q[0] <= bg[-1] and tg[0] <= q[1] <= tg[-1] and bg[0] <= q[2] <= bg[-1]
                    and tg[0] <= q[3] <= tg[-1]):
                return 1e30
            return chi2_two(q)
        starts = [[fi['beta'], fi['T_d'], fo['beta'], fo['T_d']], [fb['beta'], fb['T_d'], fb['beta'], fb['T_d']]]
        deg = [p for p in endpoint_params(fb)[1:] if np.isfinite(p['beta'])]
        for db in (-0.5, 0.5):                 # fall-backs along the T_d valley where an end point is missing
            if len(deg) >= 2:
                break
            b = float(np.clip(fb['beta'] + db, bg[0], bg[-1]))
            deg.append({'beta': b, 'T_d': float(np.interp(b, fb['beta_grid'], fb['td_of_beta']))})
        starts += [[p['beta'], p['T_d'], p['beta'], p['T_d']] for p in deg[:2]]
        best_q, best, best_first = None, np.inf, np.inf
        for k, start in enumerate(starts):
            r = optimize.minimize(f, start, method='Nelder-Mead',
                                  options={'xatol': 1e-4, 'fatol': 1e-6, 'maxiter': 6000, 'adaptive': True})
            for q, v in ((np.asarray(start, float), f(start)), (r.x, r.fun)):
                if v < best:
                    best_q, best = np.asarray(q, float), float(v)
            if k == 1:
                best_first = best
        two = min(best, one)
        dchi = one - two

        def region_chi2(fr, sel, beta, td):
            xr, Cr = block_sel(st, [tagmap[b] for b in order], key, sel)
            nr = int(sel.sum())
            ci = hartlap_factor(n_samp, nb * nr) * inverse_via_correlation(Cr)
            return chi2_per_aperture_spectrum(xr, ci, fr['a'], np.repeat(coeff(beta, td)[:, None], nr, axis=1))

        row = {'sample': name, 'base': base, 'inner': vin, 'outer': vout, 'bands': ' '.join(order),
               'inner_apertures': fi['variant_meta']['apertures'], 'outer_apertures': fo['variant_meta']['apertures']}
        for lab, fr in (('base', fb), ('inner', fi), ('outer', fo)):
            row.update({f'beta_{lab}': fr['beta'], f'beta_{lab}_lo': fr['beta_lo'], f'beta_{lab}_hi': fr['beta_hi'],
                        f'T_d_{lab}': fr['T_d'], f'T_d_{lab}_lo': fr['td_lo'], f'T_d_{lab}_hi': fr['td_hi'],
                        f'corr_{lab}': fr['corr_beta_td'], f'chi2_{lab}': fr['chi2'], f'dof_{lab}': fr['dof'],
                        f'at_grid_edge_{lab}': fr['at_edge']})
        for lab, fr, sel, other in (('inner', fi, seli, fo), ('outer', fo, selo, fi)):
            row[f'dchi2_{lab}_at_other'] = region_chi2(fr, sel, other['beta'], other['T_d']) - fr['chi2']
            row[f'dchi2_{lab}_at_base'] = region_chi2(fr, sel, fb['beta'], fb['T_d']) - fr['chi2']
            row[f'pte_{lab}_at_other'] = (None if other['at_edge']
                                           else float(stats.chi2.sf(max(row[f'dchi2_{lab}_at_other'], 0.), 2)))
        row.update({'cov_corr_cond': corr_cond(C), 'n_data': nb * n,
                    'chi2_one_spectrum': one, 'chi2_two_spectra': two, 'dchi2_two_vs_one': dchi, 'ddof': 2,
                    'pte_two_vs_one': float(stats.chi2.sf(max(dchi, 0.), 2)),
                    'n_starts': len(starts), 'chi2_two_first_two_starts': min(best_first, one),
                    'extra_starts_changed_min': bool(best < best_first - 1e-6),
                    'two_spectra_fit': ' '.join(f"{v:.4g}" for v in best_q) if best_q is not None else '',
                    'two_spectra_at_bound': bool(best_q is not None and (
                        min(best_q[0] - bg[0], bg[-1] - best_q[0], best_q[2] - bg[0], bg[-1] - best_q[2])
                        < 1e-3 * (bg[-1] - bg[0]) or min(best_q[1] - tg[0], tg[-1] - best_q[1], best_q[3] - tg[0],
                                                         tg[-1] - best_q[3]) < 1e-3 * (tg[-1] - tg[0])))})
        rows.append(row)
        print(f"[planck_dust] {name} split {base}: inner beta {fi['beta']:.2f} T_d {fi['T_d']:.1f}, outer beta "
              f"{fo['beta']:.2f} T_d {fo['T_d']:.1f}; two vs one spectrum dchi2 {dchi:.2f} (PTE {row['pte_two_vs_one']:.3g})")
    return rows


##################################################################################
# beta gradient at ACT resolution (decision test T4's fit range; config section beta_gradient, off by default)

def beta_gradient(name: str, scfg: Dict, cfg: Dict, act_bands: Dict, const: Dict) -> Dict:
    """Level 1 of the night tapered trio (the act section's stack, difference, covariance, bands) at fixed T_d with
    one beta (tsz_sed.level1_fit, as act_refit's free case), a beta for the inner bins (R0 < r_split) and one for the
    outer bins (joint, full covariance), a beta linear in R0 (tsz_sed.level1_fit_beta_model), and beta fitted on the
    inner bins alone and on the outer bins alone (level1_fit with sel). Per model: the parameters (for the split also
    beta_inner - beta_outer with its own profile interval), chi2/dof, Delta chi2 against one beta (joint models), and
    the outer-bin y sum (R0 >= r_split) with its error, over the one-beta sum and over each y map's sum (errors at
    fixed beta from the joint jackknife covariance of the trio and the y maps, ratio_of_sums). cov_corr_cond: the
    condition number of the correlation matrix the fit inverts; joint_unreliable: a joint split or linear row with
    cov_corr_cond > JOINT_UNRELIABLE_COND (JOINT_CAVEAT; the one-beta row inverts the same matrix, its interval agrees
    with the separate fits, and it is left as it is); betas_outside_grid: a per-bin beta outside the beta grid
    (possible for the linear model without at_edge firing)."""
    ac, bgc, sed = cfg['act'], cfg['beta_gradient'], cfg['sed']
    conv, nu_ref = sed.get('dust_convention', 'eq13'), float(sed.get('nu_ref_ghz', 220.)) * 1e9
    st = load_difference(_cfg(scfg['act_stack'], cfg['_base']), *ac['difference'])
    radii = np.asarray(st['RApArcmin'], float)
    n = len(radii)
    key = ac.get('cov', 'cov_jk')
    n_samp = st['meta'].get('n_patch') if key == 'cov_jk' else st['meta'].get('n_boot')
    trio = [ac['bands'][b] for b in ACT_BANDS]
    ymaps = list(ac['ymaps'])
    xall, Call, _ = block(st, trio + ymaps, key)
    x, C = xall[:3 * n], Call[:3 * n, :3 * n]
    d = x.reshape(3, n)
    h = hartlap_factor(n_samp, 3 * n)
    T = float(bgc.get('T_d', ac['free_td']))
    grid = grid_from(bgc.get('beta_grid', ac['beta_grid']))
    r_split = float(bgc.get('r_split', ac.get('r_min', 2.875)))
    r_ref = float(bgc.get('r_ref', 3.5))
    one = tsz_sed.level1_fit(d, C, act_bands, const, T, beta_grid=grid, dust_convention=conv, nu_ref=nu_ref,
                             hartlap=h)
    G1, _ = tsz_sed.level1_operator(C, act_bands, const, T, one['beta'], None, conv, nu_ref)
    a = tsz_sed.band_coefficients(act_bands, 1., T, const, conv, nu_ref)[0]
    g1 = tsz_sed.band_coefficients(act_bands, one['beta'], T, const, conv, nu_ref)[1]
    chk = chi2_per_aperture_spectrum(x, h * np.linalg.inv(C), a, np.repeat(g1[:, None], n, axis=1))
    if abs(chk - one['chi2']) > 1e-6 * max(1., one['chi2']):
        raise ValueError(f"{name}: one-beta chi2 through the per-bin design {chk} != level1_fit's {one['chi2']}")
    outer_b = radii >= r_split - 1e-9
    outer = outer_b.astype(float)
    m = 3 * n + len(ymaps) * n

    def weights(Gop, idx, sel):
        """Weights on the joint vector (trio, then y maps) of the y summed over the outer bins of a fit."""
        w = np.zeros(m)
        w[idx] = outer[sel] @ Gop[:int(sel.sum())]
        return w

    def full(v, sel):
        out = np.full(n, np.nan)
        out[sel] = v
        return out

    allb = np.ones(n, bool)
    fits = {'one beta': {'p': [one['beta'], np.nan], 'p_lo': [one['beta_lo'], np.nan], 'p_hi': [one['beta_hi'], np.nan],
                         'chi2': one['chi2'], 'dof': one['dof'],
                         'at_edge': bool(min(one['beta'] - grid[0], grid[-1] - one['beta']) < 1e-3 * (grid[-1] - grid[0])),
                         'betas': np.full(n, one['beta']), 'y': one['y'], 'y_err': np.sqrt(np.diag(one['cov_y'])),
                         'w': weights(G1, np.arange(3 * n), allb), 'joint': True, 'cond': corr_cond(C)}}
    for lab, model, g0, g1_ in (('split', 'split', grid, grid),
                                ('linear', 'linear', grid_from(bgc['linear_beta_grid']), grid_from(bgc['slope_grid']))):
        f = tsz_sed.level1_fit_beta_model(d, C, act_bands, const, T, radii, model, g0, g1_, r_split=r_split, r_ref=r_ref,
                                          dust_convention=conv, nu_ref=nu_ref, hartlap=h)
        f.update(y_err=np.sqrt(np.diag(f['cov_y'])), w=weights(f['G'], np.arange(3 * n), allb), joint=True,
                 cond=corr_cond(C))
        fits[lab] = f
    # T4 literally: beta fitted on the inner bins alone and on the outer bins alone (each block of the covariance,
    # its own Hartlap factor); no cross-covariance between the two
    for lab, sel in (('inner bins alone', ~outer_b), ('outer bins alone', outer_b)):
        ns = int(sel.sum())
        hs = hartlap_factor(n_samp, 3 * ns)
        r1 = tsz_sed.level1_fit(d, C, act_bands, const, T, beta_grid=grid, sel=sel, dust_convention=conv,
                                nu_ref=nu_ref, hartlap=hs)
        Gs, idx = tsz_sed.level1_operator(C, act_bands, const, T, r1['beta'], sel, conv, nu_ref)
        fits[lab] = {'p': [r1['beta'], np.nan], 'p_lo': [r1['beta_lo'], np.nan], 'p_hi': [r1['beta_hi'], np.nan],
                     'chi2': r1['chi2'], 'dof': r1['dof'],
                     'at_edge': bool(min(r1['beta'] - grid[0], grid[-1] - r1['beta']) < 1e-3 * (grid[-1] - grid[0])),
                     'betas': full(r1['beta'], sel), 'y': full(r1['y'], sel),
                     'y_err': full(np.sqrt(np.diag(r1['cov_y'])), sel),
                     'w': weights(Gs, idx, sel) if outer[sel].any() else None, 'joint': False,
                     'cond': corr_cond(C[np.ix_(idx, idx)])}
    w1 = fits['one beta']['w']
    pnames = {'one beta': ('beta', ''), 'split': ('beta_inner', 'beta_outer'),
              'linear': (f'beta_at_{r_ref:g}', 'dbeta_dR0_per_arcmin'), 'inner bins alone': ('beta_inner', ''),
              'outer bins alone': ('beta_outer', '')}
    rows, prof = [], []
    for lab, f in fits.items():
        row = {'sample': name, 'model': lab, 'T_d': T, 'r_split_arcmin': r_split,
               'p0_name': pnames[lab][0], 'p0': f['p'][0], 'p0_lo': f['p_lo'][0], 'p0_hi': f['p_hi'][0],
               'p1_name': pnames[lab][1], 'p1': f['p'][1], 'p1_lo': f['p_lo'][1], 'p1_hi': f['p_hi'][1],
               'beta_inner_minus_outer': f.get('diff'), 'diff_lo': f.get('diff_lo'), 'diff_hi': f.get('diff_hi'),
               'at_grid_edge': f['at_edge'], 'chi2': f['chi2'], 'dof': f['dof'],
               'dchi2_vs_one_beta': one['chi2'] - f['chi2'] if f['joint'] and lab != 'one beta' else None,
               'pte_dchi2': (float(stats.chi2.sf(max(one['chi2'] - f['chi2'], 0.), 1))
                             if f['joint'] and lab != 'one beta' else None),
               'betas_per_bin': ' '.join(f"{b:.3g}" for b in f['betas']),
               'betas_outside_grid': bool(np.any((f['betas'][np.isfinite(f['betas'])] < grid[0] - 1e-9)
                                                 | (f['betas'][np.isfinite(f['betas'])] > grid[-1] + 1e-9))),
               'cov_corr_cond': f['cond'],
               'joint_unreliable': bool(lab in ('split', 'linear') and f['cond'] > JOINT_UNRELIABLE_COND)}
        w = f['w']
        if w is not None:
            S = float(w @ xall)
            r1_, e1_ = ratio_of_sums(w, w1, xall, Call)
            row.update({'y_outer_sum': S, 'y_outer_sum_err': float(np.sqrt(w @ Call @ w)),
                        'y_outer_sum_over_one_beta': r1_, 'y_outer_sum_over_one_beta_err': e1_})
            for k, ym in enumerate(ymaps):
                wy = np.zeros(m)
                wy[3 * n + k * n:3 * n + (k + 1) * n] = outer
                row[f'sum_ratio_{ym}'], row[f'sum_ratio_{ym}_err'] = ratio_of_sums(w, wy, xall, Call)
        rows.append(row)
        for i, R in enumerate(radii):
            if np.isfinite(f['y'][i]):
                prof.append({'sample': name, 'model': lab, 'R0_arcmin': R, 'beta': f['betas'][i], 'y': f['y'][i],
                             'y_err': f['y_err'][i]})
        print(f"[planck_dust] {name} beta gradient {lab}: p {np.round(f['p'], 3)}, chi2 {f['chi2']:.2f}/{f['dof']}"
              + (f", outer y sum / one beta {row['y_outer_sum_over_one_beta']:.3f}" if w is not None else '')
              + (' AT GRID EDGE' if f['at_edge'] else ''))
    ymp = {ym: (xall[3 * n + k * n:3 * n + (k + 1) * n], np.sqrt(np.diag(Call))[3 * n + k * n:3 * n + (k + 1) * n])
           for k, ym in enumerate(ymaps)}
    return {'rows': rows, 'profiles': prof, 'fits': fits, 'radii': radii, 'ymaps': ymp, 'path': st['path']}


def figure_beta_gradient(bgr: Dict, name: str, stem: str, root: str) -> None:
    """Delta chi2 of the split model in (beta_inner, beta_outer), and y per bin under the three models."""
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    sp = bgr['fits']['split']
    dchi = sp['chi2_grid'] - np.nanmin(sp['chi2_grid'])
    ax[0].contour(sp['grid1'], sp['grid0'], dchi, levels=[2.30, 6.18], colors='k')
    ax[0].plot(sp['p'][1], sp['p'][0], 'kx', label=f"joint split (not reliable): {sp['p'][0]:.2f} / {sp['p'][1]:.2f}")
    b1 = bgr['fits']['one beta']['p'][0]
    ax[0].plot(b1, b1, 'o', color='tab:red', label=f"one beta {b1:.2f}")
    lim = [sp['grid0'][0], sp['grid0'][-1]]
    ax[0].plot(lim, lim, ':', color='gray')
    ax[0].set(xlabel="beta (outer bins)", ylabel="beta (inner bins)",
              title=f"{name}: joint split, Delta chi2 = 2.30, 6.18 (not reliable)")
    ax[0].legend(fontsize=7)
    r = bgr['radii']
    for k, (lab, f) in enumerate(bgr['fits'].items()):
        ax[1].errorbar(r + 0.04 * k, f['y'] * 1e8, yerr=f['y_err'] * 1e8, fmt='o-', ms=3, lw=0.8,
                       label=lab + (' (joint; not reliable)' if lab in ('split', 'linear') else ''))
    for ym, (y, e) in bgr['ymaps'].items():
        ax[1].errorbar(r - 0.05, y * 1e8, yerr=e * 1e8, fmt='k--', lw=0.8, alpha=0.6, label=ym)
    ax[1].axhline(0, color='k', lw=0.5)
    ax[1].axvline(sp['r_split'], color='gray', ls=':', lw=0.8)
    ax[1].set(xlabel="R0 [arcmin]", ylabel="<Delta y> [1e-8]",
              title="the v2 filter (DSigma_lensing), night trio, T_d fixed")
    ax[1].legend(fontsize=6)
    import textwrap
    fig.text(0.5, -0.02, textwrap.fill(JOINT_CAVEAT + '.', 150), ha='center', va='top', fontsize=7)
    save_figure(fig, stem, root)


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

def act_refit(name: str, scfg: Dict, cfg: Dict, act_bands: Dict, const: Dict, fit6: Dict,
              spectra: Optional[List[Dict]] = None) -> Dict:
    """Level 1 of the night tapered trio with beta free (T_d = 20 K) and with (beta, T_d) fixed to the six-band
    values; y per bin and the amplitude against the y maps over R0 >= r_min.

    spectra (optional; default: the six-band reference fit alone, labelled 'six-band', as before): a list of
    {'tag', 'fit', 'assumption', 'extra'}, each fit's best (beta, T_d) and its beta profile's 1 sigma end points
    (endpoint_params) applied in turn; 'extra' columns are added to that spectrum's rows."""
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
    explicit = spectra is not None           # the new path: the free case also records its interval and edge flag
    if spectra is None:
        spectra = [{'tag': 'six-band', 'fit': fit6, 'assumption': ONE_SPECTRUM, 'extra': {}}]
    cases = [{'label': f"free beta, T_d = {ac['free_td']:g} K", 'beta': None, 'T_d': float(ac['free_td'])}]
    for sp in spectra:
        for p in endpoint_params(sp['fit']):
            cases.append({'label': f"fixed {p['label']} ({sp['tag']})", 'beta': p['beta'], 'T_d': p['T_d'],
                          'assumption': sp['assumption'], 'extra': dict(sp.get('extra') or {}, point=p['label'])
                          if sp.get('extra') else {}})
    rows, amp, ys = [], [], {}
    for c in cases:
        if c['beta'] is not None and not np.isfinite(c['beta']):
            continue
        r1 = tsz_sed.level1_fit(d, C, act_bands, const, c['T_d'], beta_grid=grid_from(ac['beta_grid']),
                                dust_convention=conv, nu_ref=nu_ref, hartlap=h, beta_fixed=c['beta'])
        if explicit and c['beta'] is None:
            bgr_ = grid_from(ac['beta_grid'])
            c['extra'] = {'free_beta_lo': r1['beta_lo'], 'free_beta_hi': r1['beta_hi'], 'free_at_grid_edge': bool(
                min(r1['beta'] - bgr_[0], bgr_[-1] - r1['beta']) < 1e-3 * (bgr_[-1] - bgr_[0]))}
        G, idx = tsz_sed.level1_operator(C, act_bands, const, c['T_d'], r1['beta'], None, conv, nu_ref)
        ys[c['label']] = (r1['y'], np.sqrt(np.diag(r1['cov_y'])))
        for i, R in enumerate(radii):
            rows.append({'sample': name, 'case': c['label'], 'beta': r1['beta'], 'T_d': c['T_d'], 'R0_arcmin': R,
                         'y': r1['y'][i], 'y_err': float(np.sqrt(r1['cov_y'][i, i])), 'chi2': r1['chi2'],
                         'dof': r1['dof'], 'act_passband_convention': pb_conv,
                         'assumption': c.get('assumption', 'beta fitted to the 1-6 arcmin profile itself'),
                         **c.get('extra', {})})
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
                        'dof_level1': r1['dof'], **c.get('extra', {})})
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
        ax[3].set(xlabel="R0 [arcmin]", ylabel="<Delta y> [1e-8]", title=("the v2 filter (DSigma_lensing), night trio (5x randoms)"
                                                                if cfg['act'].get('spectrum_variants')
                                                                else "v2 filter, night trio (5x randoms)"))
        ax[3].legend(fontsize=6)
    save_figure(fig, stem, root)


##################################################################################
# run

def spectrum_list(res: Dict, cfg: Dict) -> Optional[List[Dict]]:
    """The 5' spectra fed to act_refit (config act.spectrum_variants, variant names); None (the six-band reference
    alone, as before) when the key is absent."""
    names = cfg['act'].get('spectrum_variants')
    if not names:
        return None
    out = []
    for v in names:
        f = res['fits'][v]
        ap = f['variant_meta']['apertures']
        out.append({'tag': v, 'fit': f,
                    'assumption': (f"one dust spectrum across scales assumed: (beta, T_d) fitted to the 5' CAP "
                                   f"({' '.join(f['order'])}; R = {ap} arcmin), applied to the 1-6 arcmin profile of "
                                   "the v2 filter (DSigma_lensing)"),
                    'extra': {'spectrum': v, 'spectrum_bands': ' '.join(f['order']), 'spectrum_apertures': ap,
                              'spectrum_at_grid_edge': f['at_edge']}})
    return out


INTERVAL_LABELS = {True: 'two-sided', False: 'one-sided (Delta chi2 = 1 not reached inside the grid)'}


def spectra_summary(act_amp: List[Dict], cfg: Dict) -> List[Dict]:
    """One row per sample and spectrum from act_refit's amplitude rows: (beta, T_d) at the best fit and the two 1 sigma
    end points, and per y map the sum ratio at each (the free-beta case first)."""
    ymaps = list(cfg['act']['ymaps'])
    out = []
    for name in dict.fromkeys(r['sample'] for r in act_amp):
        rs = [r for r in act_amp if r['sample'] == name]
        free = [r for r in rs if r['case'].startswith('free')]
        if free:
            f0 = free[0]
            two = all(f0.get(k) is not None and np.isfinite(f0[k]) for k in ('free_beta_lo', 'free_beta_hi'))
            row = {'sample': name, 'spectrum': f0['case'], 'bands': 'f090 f150 f220 (this profile)',
                   'apertures': "1-6 arcmin bins of the v2 filter (DSigma_lensing)", 'beta': f0['beta'],
                   'T_d': f0['T_d'], 'at_grid_edge': f0.get('free_at_grid_edge'),
                   'interval': INTERVAL_LABELS[two], 'beta_minus': f0.get('free_beta_lo'),
                   'beta_plus': f0.get('free_beta_hi'),
                   'chi2_level1': f0['chi2_level1'], 'dof_level1': f0['dof_level1']}
            for r in free:
                row[f"sum_ratio_{r['reference_map']}"] = r['sum_ratio']
                row[f"sum_ratio_{r['reference_map']}_err"] = r['sum_ratio_err']
            out.append(row)
        for sp in dict.fromkeys(r['spectrum'] for r in rs if r.get('spectrum')):
            pts = {(r['point'], r['reference_map']): r for r in rs if r.get('spectrum') == sp}
            b = pts.get(('best', ymaps[0]))
            if b is None:
                continue
            two = all((lab, ymaps[0]) in pts for lab in ('beta-1sigma', 'beta+1sigma'))
            row = {'sample': name, 'spectrum': sp, 'bands': b['spectrum_bands'], 'apertures': b['spectrum_apertures'],
                   'beta': b['beta'], 'T_d': b['T_d'], 'at_grid_edge': b['spectrum_at_grid_edge'],
                   'interval': INTERVAL_LABELS[two],
                   'chi2_level1': b['chi2_level1'], 'dof_level1': b['dof_level1']}
            for lab, sfx in (('beta-1sigma', 'minus'), ('beta+1sigma', 'plus')):
                p = pts.get((lab, ymaps[0]))
                row[f'beta_{sfx}'] = p['beta'] if p else None
                row[f'T_d_{sfx}'] = p['T_d'] if p else None
            for ym in ymaps:
                row[f'sum_ratio_{ym}'] = pts[('best', ym)]['sum_ratio']
                row[f'sum_ratio_{ym}_err'] = pts[('best', ym)]['sum_ratio_err']
                for lab, sfx in (('beta-1sigma', 'minus'), ('beta+1sigma', 'plus')):
                    p = pts.get((lab, ym))
                    row[f'sum_ratio_{ym}_{sfx}'] = p['sum_ratio'] if p else None
            out.append(row)
    return out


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
    split_tab, bg_rows, bg_prof = [], [], []      # filled only by the optional config keys (split_pairs, beta_gradient)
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
        split_tab += split_rows(name, res, cfg['cap5'].get('split_pairs') or {}, cfg, const)
        act = None
        if scfg.get('act_stack'):
            act = act_refit(name, scfg, cfg, act_bands, const, res['fits'][cfg['cap5']['reference_variant']],
                            spectra=spectrum_list(res, cfg))
            act_rows += act['rows']
            act_amp += act['amp']
            if cfg.get('beta_gradient'):
                bgr = beta_gradient(name, scfg, cfg, act_bands, const)
                bg_rows += bgr['rows']
                bg_prof += bgr['profiles']
                if figures:
                    bstem = os.path.join(out_dir, 'beta_gradient', 'figures', f"beta_gradient_{name}")
                    figure_beta_gradient(bgr, name, bstem, root)
                    if copy_dir:
                        _copy_figure(bstem, copy_dir)
            if cfg['act'].get('spectrum_variants'):
                anote = (f"Level 1 of the night tapered trio, {name}, data minus {cfg['act']['difference'][1]} "
                         f"({act['path']}); y per bin of the v2 filter (DSigma_lensing) [Compton-y], errors at fixed "
                         "beta (conditional). Each 'fixed' case uses the 5' spectrum named in its 'spectrum' column (its "
                         "bands and apertures in 'spectrum_bands' / 'spectrum_apertures') and ASSUMES it from 1' to 6' "
                         "(the row's 'assumption' column).")
            else:
                anote = (f"Level 1 of the night tapered trio, {name}, data minus {cfg['act']['difference'][1]} "
                         f"({act['path']}); y per v2 bin [Compton-y], errors at fixed beta (conditional). The 'fixed' "
                         f"cases ASSUME ONE DUST SPECTRUM ACROSS SCALES: {ONE_SPECTRUM}.")
            write_table(act['rows'], os.path.join(out_dir, f"act_refit_{name}"), root, note=anote)
        write_table(res['y_rows'], os.path.join(out_dir, f"y_cap5_{name}"), root,
                    note=f"{name}: six-band y per CAP aperture (5' beam), conditional and Fisher-marginal errors (with the "
                         "Hartlap factor), and the y maps at the same beam and apertures (jackknife errors, no Hartlap). "
                         "Units: Compton-y x sr (y_sixband_arcmin2: x arcmin^2).")
        if figures:
            stem = os.path.join(out_dir, 'figures', f"{cfg['paths'].get('figure_prefix', 'planck_dust')}_{name}")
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
    if act_rows and cfg['act'].get('spectrum_variants'):
        write_table(act_amp, os.path.join(out_dir, 'act_refit_amplitude'), root, note=(
            "ACT resolution (the v2 filter (DSigma_lensing), night tapered trio, 5x randoms): amplitude of the level 1 y "
            "over R0 >= r_min relative to each tapered y map, beta free at the act section's T_d, and (beta, T_d) fixed "
            "to each 5' spectrum named in the row's 'spectrum' column (best, and its beta profile's 1 sigma end points: "
            "'point'); error at fixed beta (a lower bound). The spectrum's bands, apertures and what each fixed row "
            "assumes are in its 'spectrum_bands', 'spectrum_apertures' and 'assumption' columns."))
    elif act_rows:
        write_table(act_amp, os.path.join(out_dir, 'act_refit_amplitude'), root, note=(
            "ACT resolution (v2 filter, night tapered trio, 5x randoms): amplitude of the level 1 y over R0 >= r_min "
            "relative to each tapered y map, beta free at T_d = 20 K and (beta, T_d) fixed to the six-band values of the "
            "same sample (best, and the beta profile's 1 sigma end points); error at fixed beta (a lower bound). "
            "The fixed cases ASSUME ONE DUST SPECTRUM ACROSS SCALES: " + ONE_SPECTRUM + "."))
    if cfg['act'].get('spectrum_variants') and act_amp:
        write_table(spectra_summary(act_amp, cfg), os.path.join(out_dir, 'act_refit_spectra'), root, note=(
            "ACT resolution (the v2 filter (DSigma_lensing), night tapered trio, 5x randoms): the level 1 y summed over "
            "R0 >= r_min over each tapered y map's sum, with (beta, T_d) fixed to each 5' spectrum (variant; its bands "
            "and apertures) at its best fit (sum_ratio, error at fixed beta) and at the two 1 sigma end points of its beta "
            "profile, T_d along the degeneracy (sum_ratio_minus/plus: the spectrum's uncertainty propagated); first row "
            "per sample: beta free at the act section's T_d (beta_minus/plus: its own Delta chi2 = 1 interval). Each "
            "fixed row ASSUMES that spectrum from 1' to 6'. interval: 'one-sided' where the spectrum's beta profile does "
            "not reach Delta chi2 = 1 inside the grid on one side, so only one end point is propagated (the other "
            "sum_ratio_*_minus/plus is blank); at_grid_edge: the spectrum (or the free beta) sits on the grid's bound, "
            "so its y is the bounded value."))
    write_table(split_tab, os.path.join(out_dir, 'spectrum_split'), root, note=(
        "One dust spectrum at every scale? Per base variant: its inner and outer aperture fits (beta, T_d with Delta "
        "chi2 = 1 intervals, correlation, chi2/dof, grid-edge flags); dchi2_{region}_at_other / _at_base: that region's "
        "chi2 (its own data and Hartlap factor) at the other region's / the base fit's (beta, T_d) minus its minimum "
        "(PTE for 2 parameters); dchi2_two_vs_one: the base data with the full covariance fitted with one spectrum for "
        "the inner and one for the outer apertures against one spectrum (2 more parameters): THIS is the test "
        "(pte_two_vs_one); pte_{region}_at_other takes the other region's best fit as exact, is not a test, and is blank "
        "when that fit is at a grid edge. two_spectra_fit: beta_in T_in beta_out T_out from n_starts Nelder-Mead starts "
        "(the separate fits, the base fit, two points along the base's (beta, T_d) degeneracy; "
        "extra_starts_changed_min: the last two found a lower minimum than the first two, chi2_two_first_two_starts); "
        "two_spectra_at_bound: that fit on the (beta, T_d) grid's bound. cov_corr_cond: the condition number of the "
        "base data's correlation matrix (n_data x n_data, 100 jackknife patches): for six (36 x 36, about 2e6) the "
        "two-against-one Delta chi2 is indicative only."))
    if bg_rows:
        bdir = os.path.join(out_dir, 'beta_gradient')
        blank = ('p0_lo', 'p0_hi', 'p1_lo', 'p1_hi', 'diff_lo', 'diff_hi', 'dchi2_vs_one_beta', 'pte_dchi2')
        bg_clean = [dict(r, **{k: np.nan for k in blank}) if r['joint_unreliable'] else r for r in bg_rows]
        write_table(bg_rows, os.path.join(bdir, 'beta_gradient_summary_raw'), root, note=(
            "RAW beta-gradient rows, unreliable joint intervals and Delta chi2 INCLUDED (beta_gradient_summary blanks "
            "them). " + JOINT_CAVEAT + "."))
        write_table(bg_clean, os.path.join(bdir, 'beta_gradient_summary'), root, note=(
            JOINT_CAVEAT + ". Their interval and Delta chi2 columns are NaN here (joint_unreliable; the values are in "
            "beta_gradient_summary_raw); the one-beta row inverts the same 27x27 matrix, its interval agrees with the "
            "separate fits and it is left as it is. cov_corr_cond: the condition number of the correlation matrix each "
            "row's fit inverts; betas_outside_grid: a per-bin beta of the linear model outside the beta grid (at_edge "
            "does not see it). "
            "Beta gradient at ACT resolution (decision test T4's fit range): level 1 of the night tapered trio (the v2 "
            "filter (DSigma_lensing), data minus " + cfg['act']['difference'][1] + ", jackknife, Hartlap) at fixed T_d "
            "with one beta, with beta_inner (R0 < r_split) and beta_outer (joint, full covariance), with beta linear "
            "in R0 (p0 at the reference radius, p1 per arcmin), and with beta fitted on the inner bins alone and on the "
            "outer bins alone (their own covariance blocks and Hartlap factors). beta_inner_minus_outer and diff_lo/hi: "
            "the split's difference on its own profile (each beta's own profile follows the common beta). p_lo/p_hi: Delta chi2 = 1 on each parameter's profile (blank if not "
            "reached inside the grid); dchi2_vs_one_beta for 1 more parameter; y_outer_sum: the level 1 y summed over "
            "R0 >= r_split [Compton-y], over the one-beta sum and over each y map's sum, errors at fixed beta from the "
            "joint jackknife covariance (no Hartlap)."))
        write_table(bg_prof, os.path.join(bdir, 'beta_gradient_profiles'), root, note=(
            "Beta gradient: beta and the level 1 y per bin of the v2 filter (DSigma_lensing) under each model (errors "
            "conditional on the betas). " + JOINT_CAVEAT + "."))
    if cfg.get('readme_note'):               # the optional configs: their own README, built from the config
        readme = readme_spectrum_only(cfg, run_date, names, bool(bg_rows))
    else:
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


def readme_spectrum_only(cfg: Dict, run_date, names: Sequence[str], beta_grad: bool) -> str:
    """README of a run with the optional keys: the variants actually run (from the config) and the tables written."""
    lines = [f"# Dust-spectrum variants of the 5' CAP fit ({os.path.basename(str(cfg['_path']))})",
             "", f"Written by tsz_planck_dust.py ({cfg['_path']}) on {run_date.isoformat()}; samples {', '.join(names)}.",
             "", cfg['readme_note'].strip(), "", "Variants fitted to the 5' CAP stacks (fit_summary):"]
    for v in cfg['variants']:
        rr = [f"R >= {v['r_min_arcmin']:g}'" if v.get('r_min_arcmin') is not None else '',
              f"R <= {v['r_max_arcmin']:g}'" if v.get('r_max_arcmin') is not None else '']
        extra = ', '.join(x for x in rr if x) or 'all apertures'
        lines.append(f"- {v['name']}: bands {' '.join(v['bands'])}; {extra}"
                     + ('; CMB term' if v.get('cmb') else '') + (f"; T_d fixed {v['td_fixed']}" if v.get('td_fixed') else ''))
    lines += ["", "Tables:",
              "- fit_summary, y_cap5_{sample}, amplitude_cap5 (variants " + ', '.join(cfg['cap5'].get('amplitude_variants', [])) + "), beam_effects, cap5_data_{sample}.npz (reference variant "
              + cfg['cap5']['reference_variant'] + ").",
              "- spectrum_split: inner against outer spectra (pairs " + json.dumps(cfg['cap5'].get('split_pairs') or {})
              + "); the test is dchi2_two_vs_one (see its note on the covariance's condition number).",
              "- act_refit_{sample}, act_refit_amplitude, act_refit_spectra: the level 1 refit at ACT resolution (the v2 "
              "filter (DSigma_lensing)) with beta free and with each spectrum of act.spectrum_variants ("
              + ', '.join(cfg['act'].get('spectrum_variants') or []) + ") fixed; one-sided intervals and grid edges "
              "flagged in act_refit_spectra."]
    if beta_grad:
        lines += ["- beta_gradient/: beta_gradient_summary (usable rows), beta_gradient_summary_raw, "
                  "beta_gradient_profiles, figures/. " + JOINT_CAVEAT + "."]
    lines += ["- figures/: per sample, band profiles and model, the beta-T_d chi2 surface, y at 5', y at ACT resolution.",
              "", "Caveat: " + SOURCES_CAVEAT, ""]
    return '\n'.join(lines)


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
