"""
tsz_cluster_model.py
The predicted v2-filter (`DSigma_lensing`) profile of each ACT DR5 cluster from the Arnaud et al.
(2010) universal pressure profile, for the known-answer test of the tSZ amplitude ("Unit I";
make_tsz_cluster_catalog.py, tsz_cluster_check.py).

    python -u tsz_cluster_model.py -p configs/tsz/cluster_model_act_dr5.yaml [--rows N]

Sources (quoted in the docstrings below; nothing is taken from memory):

- A10 = Arnaud et al. 2010, A&A 517, A92, arXiv:0910.1234 (read as the ar5iv render of the arXiv
  version): P500, eq. (5), 1.65e-3 h(z)^{8/3} [M500 / 3e14 h70^-1 Msun]^{2/3} h70^2 keV cm^-3;
  alpha_P = 0.12, eq. (7); alpha'_P(x) = 0.10 - (alpha_P + 0.10) (x/0.5)^3 / (1 + (x/0.5)^3),
  eq. (9); the GNFW shape eq. (11) with [P0, c500, gamma, alpha, beta] = [8.403 h70^{-3/2}, 1.177,
  0.3081, 1.0510, 5.4905], eq. (12); P(r) = P500 [M500 / 3e14]^{alpha_P + alpha'_P(x)} p(x), eq. (13);
  Y_sph(R) = sigma_T / (m_e c^2) int 4 pi r^2 P dr, eq. (14); Y_cyl with R_b = 5 R500 ("we adopt
  R_b = 5 R500", Sec. 6.1); Y500 = 2.925e-5 h(z)^{2/3} [M500 / 3e14]^{5/3} h70^-1 Mpc^2, eq. (16);
  I(x) = int_0^x 3 p(u) u^2 du with I(1) = 0.6145, I(5) = 1.1037, eq. (24); J(1) = 0.7398, eq. (27).
  Cosmology H0 = 70, Omega_M = 0.3, Omega_Lambda = 0.7 (Sec. 1), so h70 = 1.
- H21 = Hilton et al. 2021, ApJS 253, 3, arXiv:2009.11043 (v2 HTML): flat Omega_m = 0.3,
  Omega_Lambda = 0.7, H0 = 70 (Sec. I); masses in 1e14 Msun (Table 1); y_c and fixed_y_c the
  central Comptonization parameter in units of 1e-4, fixed_y_c at the reference filter scale
  theta500c = 2.4' (Table 1, Sec. II.2); eq. (5): y~0 = 10^A0 E(z)^2 (M500c / M_pivot)^{1+B0}
  Q(theta500c) f_rel(M500c, z) with 10^A0 = 4.95e-5, B0 = 0.08, M_pivot = 3e14 Msun, "equivalent
  to the [A10] scaling relation"; f_rel from "the Arnaud et al. mass-temperature relation" and "the
  formulae of Itoh et al.", "approximately 3% for the median mass"; M500cUncorr "uncorrected for
  bias due to the steepness of the cluster mass function and intrinsic scatter". No truncation
  radius is stated.
- nemo (Hilton's cluster finder, github simonsobs/nemo, branch main, read 2026-11-21): the template
  is the GNFW shape projected along the line of sight to zmax = 1e5 (in R500), on b up to 100 R500,
  normalised to 1 at the centre (signals.makeArnaudModelProfile, gnfw.tsz_profile_los), so y_c is
  the central y of the unconvolved model; calcFRel (copied in f_rel below) at 148 GHz with the
  Arnaud et al. (2005) M-T relation T = 5 keV (E(z) M500 / 3.84e14)^{1/1.71}.

Two amplitudes, both carried (the prediction the user asked for, and the catalogue's own relation):

- ``upp``: the A10 profile itself, eq. (13), projected; its central y scales as about M^{1.1-1.2}
  (alpha'_P depends on x).
- ``hilton_eq5``: the GNFW shape of eq. (11) without the alpha_P terms (as nemo's template),
  normalised to 1 at the centre, times 10^A0 E(z)^2 (M500 / 3e14)^{1+B0}: the model that eq. (5)
  inverts (Q, the filter-mismatch function of the 2.4' matched filter, is not part of the signal).
  At M500 = 3e14 Msun the two have the same central y (checked: 4.949e-5 E^2 against 4.95e-5 E^2).

f_rel is stored per cluster, not applied: the NILC y maps assume the non-relativistic tSZ spectrum,
so a hot cluster appears with about f_rel times its y (tsz_cluster_check.py applies it on request).

The filter chain (StampResponse): y(theta) on a uniform radial grid (0 to theta_max) -> Hankel
transform to ell -> times the 1.6' Gaussian beam of the NILC maps ("The maps have a 1.6 arcmin
Gaussian beam applied to them", DR6.02 nilc/README_nilc.txt) and a pixel window -> back to real
space at the radii of ThumbStack's 0.25' stamp pixel centres -> the `DSigma_lensing` weights of
dsigma_lensing.delta_sigma_lensing_weights on that stamp (checks/tsz_beam_day_night.stamp_weights:
half-width 34 pixels, the cutout of ThumbStack.cutoutGeometry for rApMax = 6'). The result is in y
(the units of the driver's ``filtmap``). Windows: ``none``; ``pixwin``, the isotropised 0.5' CAR
pixel window sinc(l_x d/2pi) sinc(l_y d/2pi) (as the Phase 1 point-source responses assume);
``interp``, its square, which is the mean over sub-pixel positions of ThumbStack's bilinear
interpolation of 0.5' pixel-centre samples onto the stamp (a tent kernel per axis);
``pixwin_interp``, the cube. Whether the NILC pixel values carry a pixel window is not known; the
interpolation is certain. NOT modelled: the declination dependence of the CAR pixel shape, the
individual sub-pixel position of each cluster (only the mean), miscentring, and the scatter of
real clusters about the profile.
"""

import argparse
import datetime
import json
import os
import sys
from typing import Dict, List, Optional, Sequence

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, REPO)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'checks'))

import numpy as np  # noqa: E402
import yaml  # noqa: E402
from scipy.special import j0  # noqa: E402

from tsz_maps import check_inside  # noqa: E402

ARCMIN = np.pi / 180. / 60.
# A10 eq. (12) (h70 = 1) and eqs. (5), (7)
GNFW_A10 = {'P0': 8.403, 'c500': 1.177, 'gamma': 0.3081, 'alpha': 1.0510, 'beta': 5.4905}
ALPHA_P = 0.12
P500_NORM = 1.65e-3      # keV cm^-3
M_PIVOT_A10 = 3.e14      # Msun (h70 = 1)
# H21 eq. (5)
HILTON_TEN_TO_A0, HILTON_B0, HILTON_M_PIVOT = 4.95e-5, 0.08, 3.e14
AMPLITUDES = ('upp', 'hilton_eq5')
WINDOWS = {'none': 0, 'pixwin': 1, 'interp': 2, 'pixwin_interp': 3}   # power of the pixel sinc
PIX_MAP = 0.5            # CAR map pixel [arcmin]
B_MIN = 1.e-6            # smallest projected radius [R500]: the central value is taken there


##################################################################################
# Cosmology and the A10 profile

def make_cosmology(H0: float = 70., Om0: float = 0.3):
    """Flat LambdaCDM without radiation (astropy's default Tcmb0 = 0): Omega_Lambda = 1 - Om0."""
    from astropy.cosmology import FlatLambdaCDM
    return FlatLambdaCDM(H0=H0, Om0=Om0)


def gnfw(x: np.ndarray, params: Optional[Dict] = None) -> np.ndarray:
    """A10 eq. (11): P0 / [(c500 x)^gamma (1 + (c500 x)^alpha)^((beta - gamma) / alpha)]."""
    p = GNFW_A10 if params is None else params
    cx = p['c500'] * np.asarray(x, dtype=np.float64)
    return p['P0'] / (cx**p['gamma'] * (1. + cx**p['alpha'])**((p['beta'] - p['gamma']) / p['alpha']))


def alpha_p_prime(x: np.ndarray) -> np.ndarray:
    """A10 eq. (9)."""
    t = (np.asarray(x, dtype=np.float64) / 0.5)**3
    return 0.10 - (ALPHA_P + 0.10) * t / (1. + t)


def halo_quantities(m500: np.ndarray, z: np.ndarray, cosmo) -> Dict[str, np.ndarray]:
    """E(z), R500 [Mpc], theta500 [arcmin], P500 [keV cm^-3] (A10 eq. 5) and D_A [Mpc].

    Args:
        m500: M500c [Msun] (physical, h70 = 1).
        z: Redshifts.
        cosmo: An astropy cosmology (make_cosmology).
    """
    from astropy import units as u
    m500, z = np.asarray(m500, dtype=np.float64), np.asarray(z, dtype=np.float64)
    ez = np.asarray(cosmo.efunc(z))
    rho_c = cosmo.critical_density(z).to(u.Msun / u.Mpc**3).value
    r500 = (3. * m500 / (4. * np.pi * 500. * rho_c))**(1. / 3.)
    da = cosmo.angular_diameter_distance(z).to(u.Mpc).value
    p500 = P500_NORM * ez**(8. / 3.) * (m500 / M_PIVOT_A10)**(2. / 3.)
    return {'E': ez, 'R500_mpc': r500, 'theta500_arcmin': r500 / da / ARCMIN, 'P500': p500, 'DA_mpc': da}


def sigma_t_over_mec2() -> float:
    """sigma_T / (m_e c^2) in cm^2 / keV (astropy CODATA constants)."""
    from astropy import constants as c, units as u
    return (c.sigma_T / (c.m_e * c.c**2)).to(u.cm**2 / u.keV).value


def mpc_cm() -> float:
    from astropy import units as u
    return u.Mpc.to(u.cm)


_GL = {}


def _gl(n: int):
    if n not in _GL:
        _GL[n] = np.polynomial.legendre.leggauss(n)
    return _GL[n]


def los_integral(b: np.ndarray, trunc: float, mass_ratio: Optional[float] = None,
                 n_nodes: int = 256) -> np.ndarray:
    """int 2 f(x) dl along the line of sight at projected radius b (all in R500), inside the sphere
    x <= trunc: f = p(x) (A10 eq. 11) if mass_ratio is None, else p(x) mass_ratio^(alpha_P +
    alpha'_P(x)) (eq. 13 / P500).

    With l = b sinh(u) the integrand f(b cosh u) b cosh u is smooth for any b > 0; Gauss-Legendre
    on u in [0, asinh(L / b)], L = sqrt(trunc^2 - b^2). Zero for b >= trunc; b is floored at B_MIN.

    Args:
        b: Projected radii [R500].
        trunc: Truncation radius of the sphere [R500].
        mass_ratio: M500 / 3e14 Msun, or None for the shape without the alpha_P terms.
        n_nodes: Gauss-Legendre nodes.

    Returns:
        Array shaped like b.
    """
    b = np.maximum(np.asarray(b, dtype=np.float64), B_MIN)
    out = np.zeros_like(b)
    inside = b < trunc
    if not inside.any():
        return out
    bi = b[inside]
    umax = np.arcsinh(np.sqrt(trunc**2 - bi**2) / bi)
    t, w = _gl(n_nodes)
    u = 0.5 * umax[:, None] * (t[None, :] + 1.)
    x = bi[:, None] * np.cosh(u)
    f = gnfw(x)
    if mass_ratio is not None:
        f = f * float(mass_ratio)**(ALPHA_P + alpha_p_prime(x))
    out[inside] = 2. * np.sum(f * x * w[None, :], axis=1) * 0.5 * umax
    return out


def b_grid(trunc: float, n_log: int = 320, n_edge: int = 40) -> np.ndarray:
    """Projected-radius grid [R500] for interpolation: log-spaced from B_MIN, dense near trunc."""
    g = np.logspace(np.log10(B_MIN), np.log10(trunc * (1. - 1e-6)), n_log)
    edge = trunc * (1. - np.logspace(-6, -1, n_edge))
    return np.unique(np.concatenate([[0.], g, edge, [trunc]]))


def y_profiles(theta_arcmin: np.ndarray, m500: np.ndarray, z: np.ndarray, cosmo, amplitude: str = 'upp',
               trunc: float = 5., n_nodes: int = 256) -> Dict[str, np.ndarray]:
    """Unconvolved Compton-y profiles y(theta) of clusters (A10 projected; module docstring).

    Args:
        theta_arcmin: (n_theta,) angular radii [arcmin].
        m500: (n_cl,) M500c [Msun].
        z: (n_cl,) redshifts.
        cosmo: astropy cosmology.
        amplitude: 'upp' or 'hilton_eq5'.
        trunc: Truncation of the pressure sphere [R500].
        n_nodes: Gauss-Legendre nodes of the line-of-sight integral.

    Returns:
        Dict with 'y' (n_cl, n_theta), 'y0' (n_cl,) the central value (at B_MIN), and the
        halo_quantities.
    """
    if amplitude not in AMPLITUDES:
        raise ValueError(f"amplitude must be one of {AMPLITUDES}, got {amplitude!r}")
    m500, z = np.atleast_1d(np.asarray(m500, dtype=np.float64)), np.atleast_1d(np.asarray(z, dtype=np.float64))
    theta = np.asarray(theta_arcmin, dtype=np.float64)
    hq = halo_quantities(m500, z, cosmo)
    grid = b_grid(trunc)
    y = np.zeros((len(m500), len(theta)))
    y0 = np.zeros(len(m500))
    if amplitude == 'hilton_eq5':
        shape = los_integral(grid, trunc, None, n_nodes)
        shape = shape / shape[0]
        amp = HILTON_TEN_TO_A0 * hq['E']**2 * (m500 / HILTON_M_PIVOT)**(1. + HILTON_B0)
    else:
        conv = sigma_t_over_mec2() * mpc_cm()
    for i in range(len(m500)):
        if amplitude == 'upp':
            shape = los_integral(grid, trunc, m500[i] / M_PIVOT_A10, n_nodes)
            a = conv * hq['P500'][i] * hq['R500_mpc'][i]
        else:
            a = amp[i]
        bi = theta / hq['theta500_arcmin'][i]
        y[i] = a * np.interp(bi, grid, shape, right=0.)
        y0[i] = a * shape[0]
    out = dict(hq)
    out.update(y=y, y0=y0)
    return out


def y500_mpc2(m500: np.ndarray, z: np.ndarray, cosmo) -> np.ndarray:
    """Y500 = sigma_T / (m_e c^2) (4 pi / 3) R500^3 P500 [Mpc^2] (A10 eq. 16, first form)."""
    hq = halo_quantities(m500, z, cosmo)
    return sigma_t_over_mec2() * mpc_cm() * (4. * np.pi / 3.) * hq['R500_mpc']**3 * hq['P500']


def f_rel(m500: np.ndarray, ez: np.ndarray, obs_freq_ghz: float = 148.) -> np.ndarray:
    """Relativistic correction 1 + delta_SZE at one frequency: nemo's signals.calcFRel, line for line
    (Itoh et al. 1998 expansion with the Arnaud et al. 2005 M-T relation; constants as in nemo).

    Args:
        m500: M500c [Msun].
        ez: E(z) of each cluster.
        obs_freq_ghz: Frequency [GHz]; nemo's default 148.

    Returns:
        f_rel (< 1 at 148 GHz for hot clusters).
    """
    h, kB, me, e, c = 6.63e-34, 1.38e-23, 9.11e-31, 1.6e-19, 3e8
    TCMB = 2.72548
    A, B = 3.84e14, 1.71
    TkeV = 5. * np.power(((np.asarray(ez) * np.asarray(m500)) / A), 1 / B)
    TKelvin = TkeV * ((1000 * e) / kB)
    thetae = (kB * TKelvin) / (me * c**2)
    X = (h * obs_freq_ghz * 1e9) / (kB * TCMB)
    Xtw = X * (np.cosh(X / 2.) / np.sinh(X / 2.))
    Stw = X / np.sinh(X / 2.)
    Y0 = -4 + Xtw
    Y1 = -10. + (47 / 2.) * Xtw - (42 / 5.) * Xtw**2 + (7 / 10.) * Xtw**3 + np.power(Stw, 2) * (-(21 / 5.) + (7 / 5.) * Xtw)
    Y2 = -(15 / 2.) + (1023 / 8.) * Xtw - (868 / 5.) * Xtw**2 + (329 / 5.) * Xtw**3 - (44 / 5.) * Xtw**4 + (11 / 30.) * Xtw**5 \
        + np.power(Stw, 2) * (-(434 / 5.) + (658 / 5.) * Xtw - (242 / 5.) * Xtw**2 + (143 / 30.) * Xtw**3) \
        + np.power(Stw, 4) * (-(44 / 5.) + (187 / 60.) * Xtw)
    Y3 = (15 / 2.) + (2505 / 8.) * Xtw - (7098 / 5.) * Xtw**2 + (14253 / 10.) * Xtw**3 - (18594 / 35.) * Xtw**4 \
        + (12059 / 140.) * Xtw**5 - (128 / 21.) * Xtw**6 + (16 / 105.) * Xtw**7 \
        + np.power(Stw, 2) * (-(7098 / 10.) + (14253 / 5.) * Xtw - (102267 / 35.) * Xtw**2 + (156767 / 140.) * Xtw**3
                              - (1216 / 7.) * Xtw**4 + (64 / 7.) * Xtw**5) \
        + np.power(Stw, 4) * (-(18594 / 35.) + (205003 / 280.) * Xtw - (1920 / 7.) * Xtw**2 + (1024 / 35.) * Xtw**3) \
        + np.power(Stw, 6) * (-(544 / 21.) + (992 / 105.) * Xtw)
    Y4 = -(135 / 32.) + (30375 / 128.) * Xtw - (62391 / 10.) * Xtw**2 + (614727 / 40.) * Xtw**3 - (124389 / 10.) * Xtw**4 \
        + (355703 / 80.) * Xtw**5 - (16568 / 21.) * Xtw**6 + (7516 / 105.) * Xtw**7 - (22 / 7.) * Xtw**8 + (11 / 210.) * Xtw**9 \
        + np.power(Stw, 2) * (-(62391 / 20.) + (614727 / 20.) * Xtw - (1368279 / 20.) * Xtw**2 + (4624139 / 80.) * Xtw**3
                              - (157396 / 7.) * Xtw**4 + (30064 / 7.) * Xtw**5 - (2717 / 7.) * Xtw**6 + (2761 / 210.) * Xtw**7) \
        + np.power(Stw, 4) * (-(124389 / 10.) + (6046951 / 160.) * Xtw - (248520 / 7.) * Xtw**2 + (481024 / 35.) * Xtw**3
                              - (15972 / 7.) * Xtw**4 + (18689 / 140.) * Xtw**5) \
        + np.power(Stw, 6) * (-(70414 / 21.) + (465992 / 105.) * Xtw - (11792 / 7.) * Xtw**2 + (19778 / 105.) * Xtw**3) \
        + np.power(Stw, 8) * (-(682 / 7.) + (7601 / 210.) * Xtw)
    deltaSZE = ((X**3) / (np.exp(X) - 1)) * ((thetae * X * np.exp(X)) / (np.exp(X) - 1)) \
        * (Y0 + Y1 * thetae + Y2 * thetae**2 + Y3 * thetae**3 + Y4 * thetae**4)
    # deltaSZE is the change of the spectral shape; nemo returns 1 + deltaSZE
    return 1 + deltaSZE


##################################################################################
# The filter chain on ThumbStack's stamp

def pixel_window_iso(ell: np.ndarray, power: int = 1, pix_arcmin: float = PIX_MAP, n_phi: int = 64) -> np.ndarray:
    """Azimuthal mean of [sinc(l_x d / 2pi) sinc(l_y d / 2pi)]^power (power 1: the pixel window of
    checks/tsz_beam_day_night.pixel_window; 2: the mean bilinear-interpolation kernel)."""
    ell = np.asarray(ell, dtype=np.float64)
    if power == 0:
        return np.ones_like(ell)
    phi = (np.arange(n_phi) + 0.5) * (np.pi / 2) / n_phi
    d = pix_arcmin * ARCMIN
    out = np.zeros_like(ell)
    for p in phi:
        out += (np.sinc(ell * np.cos(p) * d / (2 * np.pi)) * np.sinc(ell * np.sin(p) * d / (2 * np.pi)))**power
    return out / n_phi


def _trapz_weights(x: np.ndarray) -> np.ndarray:
    w = np.zeros_like(x)
    dx = np.diff(x)
    w[:-1] += 0.5 * dx
    w[1:] += 0.5 * dx
    return w


class StampResponse:
    """Linear map from y(theta) on a radial grid to the nine `DSigma_lensing` filter values.

    The matrix is S W_stamp G diag(B_ell) F with F the forward Hankel transform (trapezoid in
    theta), B_ell the Gaussian beam times the window, G the inverse transform at the unique radii
    of the stamp pixel centres (trapezoid in ell), and W_stamp the filter weights of
    checks/tsz_beam_day_night.stamp_weights times the 0.25' pixel area. The input profile is taken as
    zero beyond theta_max, which is exact for the filtered values as long as theta_max exceeds the
    outer bin edge (6.34') by many beam widths.

    Args:
        beam_fwhm: Gaussian beam FWHM [arcmin]; None for no beam (the input must be band-limited).
        window: A key of WINDOWS.
        theta_max: Outer edge of the input grid [arcmin].
        dtheta: Input grid step [arcmin].
        ell_max: Largest multipole of the transforms.
        dell: Multipole step.
    """

    def __init__(self, beam_fwhm: Optional[float] = 1.6, window: str = 'none', theta_max: float = 12.,
                 dtheta: float = 0.01, ell_max: float = 60000., dell: float = 10.):
        import tsz_beam_day_night as bc
        if window not in WINDOWS:
            raise ValueError(f"window must be one of {sorted(WINDOWS)}, got {window!r}")
        self.beam_fwhm, self.window = beam_fwhm, window
        self.theta = np.arange(0., theta_max + 0.5 * dtheta, dtheta)
        self.R0, self.edges = bc.R0, bc.EDGES
        W, rr = bc.stamp_weights()
        radii, inv = np.unique(np.round(rr, 12), return_inverse=True)
        wsum = np.zeros((W.shape[0], len(radii)))
        np.add.at(wsum.T, inv.ravel(), W.reshape(W.shape[0], -1).T)
        wsum *= bc.STAMP_PIX**2
        ell = np.arange(0., ell_max + 0.5 * dell, dell)
        bl = pixel_window_iso(ell, WINDOWS[window])
        if beam_fwhm is not None:
            s = beam_fwhm / np.sqrt(8. * np.log(2.)) * ARCMIN
            bl = bl * np.exp(-0.5 * ell**2 * s**2)
        th = self.theta * ARCMIN
        wth = _trapz_weights(th) * th * 2. * np.pi                  # forward: 2 pi int y J0 theta dtheta
        wl = _trapz_weights(ell) * ell / (2. * np.pi) * bl          # inverse: (1/2 pi) int B y~ J0 ell dell
        rows = (wsum @ j0(np.outer(radii * ARCMIN, ell))) * wl[None, :]     # (nbin, n_ell)
        self.matrix = np.zeros((W.shape[0], len(th)))
        for s0 in range(0, len(ell), 2000):
            sl = slice(s0, s0 + 2000)
            self.matrix += rows[:, sl] @ (j0(np.outer(ell[sl], th)) * wth[None, :])

    def __call__(self, y: np.ndarray) -> np.ndarray:
        """Filter values (..., 9) of profiles y (..., n_theta) on self.theta."""
        return np.asarray(y) @ self.matrix.T


##################################################################################
# Run

def load_config(path: str) -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


def predict(clusters: Dict[str, np.ndarray], cfg: dict, rows: Optional[np.ndarray] = None,
            verbose: bool = True) -> Dict:
    """Model filter values of every variant for the clusters (module docstring).

    Args:
        clusters: Sidecar columns (make_tsz_cluster_catalog.read_sidecar): redshift and the mass
            columns in 1e14 Msun.
        cfg: The ``model`` section: cosmology {H0, Om0}, masses (column names), amplitudes,
            truncations [R500], windows, beam_fwhm, grid {theta_max, dtheta, ell_max, dell,
            n_nodes}, f_rel_ghz.
        rows: Rows to compute (default all); others are NaN.

    Returns:
        Dict of arrays: 'profiles' (n_mass, n_amp, n_trunc, n_window, n_rows, 9), 'y0' (n_mass,
        n_amp, n_trunc, n_rows), 'theta500_arcmin', 'E', 'R500_mpc', 'DA_mpc', 'Y500_mpc2', 'f_rel'
        (n_mass, n_rows), 'R0', 'edges', and 'axes' (the labels).
    """
    cosmo = make_cosmology(**cfg.get('cosmology', {}))
    g = dict(cfg.get('grid', {}))
    n_nodes = int(g.pop('n_nodes', 256))
    masses, amps = list(cfg['masses']), list(cfg['amplitudes'])
    truncs, windows = [float(t) for t in cfg['truncations']], list(cfg['windows'])
    n = len(clusters['redshift'])
    rows = np.arange(n) if rows is None else np.asarray(rows)
    z = np.asarray(clusters['redshift'], dtype=np.float64)
    resp = {w: StampResponse(beam_fwhm=cfg.get('beam_fwhm', 1.6), window=w, **g) for w in windows}
    theta = resp[windows[0]].theta
    shape4 = (len(masses), len(amps), len(truncs))
    prof = np.full(shape4 + (len(windows), n, len(resp[windows[0]].R0)), np.nan)
    y0 = np.full(shape4 + (n,), np.nan)
    per_mass = {k: np.full((len(masses), n), np.nan) for k in ('theta500_arcmin', 'E', 'R500_mpc', 'DA_mpc',
                                                                'Y500_mpc2', 'f_rel')}
    for im, mcol in enumerate(masses):
        m = np.asarray(clusters[mcol], dtype=np.float64)[rows] * 1.e14
        hq = halo_quantities(m, z[rows], cosmo)
        for k in ('theta500_arcmin', 'E', 'R500_mpc', 'DA_mpc'):
            per_mass[k][im, rows] = hq[k]
        per_mass['Y500_mpc2'][im, rows] = y500_mpc2(m, z[rows], cosmo)
        per_mass['f_rel'][im, rows] = f_rel(m, hq['E'], float(cfg.get('f_rel_ghz', 148.)))
        for ia, amp in enumerate(amps):
            for it, tr in enumerate(truncs):
                out = y_profiles(theta, m, z[rows], cosmo, amplitude=amp, trunc=tr, n_nodes=n_nodes)
                y0[im, ia, it, rows] = out['y0']
                for iw, w in enumerate(windows):
                    prof[im, ia, it, iw][rows] = resp[w](out['y'])
                if verbose:
                    print(f"[model] {mcol} {amp} trunc {tr:g}: done ({len(rows)} clusters)")
    res = dict(profiles=prof, y0=y0, R0=resp[windows[0]].R0, edges=resp[windows[0]].edges, theta=theta, **per_mass)
    res['axes'] = {'masses': masses, 'amplitudes': amps, 'truncations': truncs, 'windows': windows}
    return res


def run(cfg: dict, config_path: str, n_rows: Optional[int] = None) -> str:
    """Compute the model for the sidecar of ``catalogue.sidecar`` and write ``output.path`` (.npz;
    ``*_rows{N}.npz`` with n_rows)."""
    from make_tsz_cluster_catalog import read_sidecar
    root, out_path = cfg['output']['root'], cfg['output']['path']
    if n_rows is not None:   # a quick look never replaces the full model
        out_path = out_path[:-len('.npz')] + f'_rows{int(n_rows)}.npz'
    check_inside(out_path, root)
    clusters = read_sidecar(cfg['catalogue']['sidecar'])
    rows = None if n_rows is None else np.arange(min(n_rows, len(clusters['row'])))
    res = predict(clusters, cfg['model'], rows=rows)
    meta = {'config': os.path.abspath(config_path), 'model': cfg['model'], 'sidecar': cfg['catalogue']['sidecar'],
            'axes': res.pop('axes'), 'n_rows': int(len(clusters['row'])), 'rows_computed': None if rows is None else int(len(rows)),
            'units': {'profiles': 'y (filtmap units of DSigma_lensing)', 'y0': 'y', 'Y500_mpc2': 'Mpc^2',
                      'theta500_arcmin': 'arcmin'},
            'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    tmp = f"{out_path}.tmp-{os.getpid()}.npz"
    np.savez(tmp, meta=np.array(json.dumps(meta)), names=np.asarray(clusters['name']).astype(str), **res)
    os.replace(tmp, out_path)
    print(f"[model] wrote {out_path}")
    return out_path


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('-p', '--path2config', required=True)
    ap.add_argument('--rows', type=int, default=None, help='compute only the first N rows (a quick look)')
    args = ap.parse_args(argv)
    run(load_config(args.path2config), args.path2config, n_rows=args.rows)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
