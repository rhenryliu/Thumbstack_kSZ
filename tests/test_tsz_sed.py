"""Tests of the tSZ/dust separation of route S (desi/spec_Y3/tsz_sed.py).

The level 0 reference is a verbatim copy of the formulas of
~/projects/ThumbStack_new/scripts/ThumbStack_DustDeproject_zenodo.py (lines 22-47, 72-93 and
171-186; constants, f, dB_dT, f_CIB, CIB_scale, T_to_y, chi2, compute_deproj_profile), which is
read, not imported or run (it imports emcee and reads data at import time).
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import os
import sys

import numpy as np
import pytest
import scipy.constants
from scipy.optimize import minimize

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))

import tsz_sed as sed  # noqa: E402

RADII = np.linspace(1., 6., 9)


##################################################################################
# Reference script formulas (copied)

class Ref:
    Tcmb = 2.726
    h = 6.63e-34
    kB = 1.38e-23
    c = scipy.constants.c
    T_CIB = 10.7

    @staticmethod
    def f(nu):
        x = Ref.h * nu / (Ref.kB * Ref.Tcmb)
        return x * (np.exp(x) + 1.) / (np.exp(x) - 1.) - 4.

    @staticmethod
    def dB_dT(nu, T):
        x = Ref.h * nu / (Ref.kB * T)
        numerator = 2 * Ref.h * nu**3 / Ref.c**2 * x * np.exp(x)
        denominator = T * (np.exp(x) - 1)**2
        return numerator / denominator

    @staticmethod
    def f_CIB(nu, beta, Tcib):
        term1 = (nu)**(3 + beta) / (np.exp(Ref.h * nu / (Ref.kB * Tcib)) - 1)
        return term1 * Ref.dB_dT(nu, Ref.Tcmb)

    @staticmethod
    def CIB_scale(beta, nu):
        return Ref.f_CIB(nu, beta, Ref.T_CIB) / Ref.f_CIB(220e9, beta, Ref.T_CIB)

    @staticmethod
    def T_to_y(nu):
        return 1.0 / (Ref.Tcmb * Ref.f(nu) * 1.e6)

    @staticmethod
    def chi2(beta, y1, y2, y3, C1, C2, C3, nu1, nu2):
        H1, H2 = Ref.T_to_y(nu1), Ref.T_to_y(nu2)
        G1, G2 = Ref.CIB_scale(beta, nu1), Ref.CIB_scale(beta, nu2)
        r = H1 * (y1 - G1 * y3) - H2 * (y2 - G2 * y3)
        Cr = H1**2 * C1 + H2**2 * C2 + (H1 * G1 - H2 * G2)**2 * C3
        return r.T @ np.linalg.inv(Cr) @ r

    @staticmethod
    def compute_deproj_profile(beta, y, y3, Cy, C3, nu):
        H, G = Ref.T_to_y(nu), Ref.CIB_scale(beta, nu)
        return H * (y - G * y3), H**2 * (Cy + G**2 * C3)


def random_spd(n, rng, scale):
    A = rng.normal(size=(n, n))
    return scale**2 * (A @ A.T / n + np.eye(n))


def synthetic_bands(beta=1.6, T_d=10.7, const=None, bands=None, a220_zero=False):
    const = const or sed.get_constants()
    bands = bands or sed.make_bands('nominal')
    a, g = sed.band_coefficients(bands, beta, T_d, const)
    if a220_zero:
        a = a.copy()
        a[2] = 0.
    y = 3e-7 * np.exp(-RADII / 2.5)
    D = 2. * np.exp(-RADII / 1.5) + 0.1
    return np.outer(a, y) + np.outer(g, D), y, D


##################################################################################

def test_tsz_spectrum_identities():
    const = sed.get_constants()
    nu = np.linspace(10e9, 600e9, 50)
    x = const['h'] * nu / (const['k'] * const['T_cmb'])
    np.testing.assert_allclose(sed.f_tsz(nu, const), x / np.tanh(x / 2.) - 4., rtol=1e-12)
    assert sed.f_tsz(1e6, const) == pytest.approx(-2., abs=1e-6)   # Rayleigh-Jeans limit


def test_level0_reproduces_reference_script():
    rng = np.random.default_rng(0)
    n = len(RADII)
    d, _, _ = synthetic_bands(beta=1.3)
    d = d + rng.normal(size=d.shape) * 0.05
    C = [random_spd(n, rng, 0.05) for _ in range(3)]
    cov = np.zeros((3 * n, 3 * n))
    for b in range(3):
        cov[b * n:(b + 1) * n, b * n:(b + 1) * n] = C[b]
    sel = RADII >= 3.
    const = sed.get_constants('zenodo_script')
    bands = sed.make_bands('nominal')
    kw = dict(dust_convention='zenodo_script')
    a, _ = sed.band_coefficients(bands, 1., 10.7, const, **kw)
    g_func = lambda beta: sed.band_coefficients(bands, beta, 10.7, const, **kw)[1]
    args = (d[0][sel], d[1][sel], d[2][sel], C[0][np.ix_(sel, sel)], C[1][np.ix_(sel, sel)],
            C[2][np.ix_(sel, sel)], 90e9, 150e9)
    for beta in (0.3, 1.0, 1.6, 2.5, 4.0):
        assert sed.level0_chi2(beta, d, cov, a, g_func, sel, 'independent') == \
            pytest.approx(Ref.chi2(beta, *args), rel=1e-10)
    res = sed.level0_fit(d, cov, RADII, bands, const, T_d=10.7, r_min=3., covariance='independent',
                         optimizer='lbfgsb', **kw)
    ref = minimize(lambda b: Ref.chi2(b[0], *args), x0=[1.0], method='L-BFGS-B', bounds=[(0.01, 10.0)])
    # same optimiser and settings; its finite-difference path differs at rounding level (np.linalg
    # solve here, inv there), so beta agrees to ~1e-7 where the chi2 is flat to ~1e-12
    assert res['beta'] == pytest.approx(ref.x[0], abs=1e-5)
    assert res['chi2'] == pytest.approx(ref.fun, rel=1e-9)
    for b, nu in ((0, 90e9), (1, 150e9)):
        prof, cprof = Ref.compute_deproj_profile(res['beta'], d[b], d[2], C[b], C[2], nu)
        np.testing.assert_allclose(res['y'][b], prof, rtol=1e-10)
        np.testing.assert_allclose(res['cov_y'][b * n:(b + 1) * n, b * n:(b + 1) * n], cprof, rtol=1e-10)
    # the joint covariance equals the independent one when the cross-band blocks vanish
    joint = sed.level0_fit(d, cov, RADII, bands, const, T_d=10.7, covariance='joint', optimizer='lbfgsb', **kw)
    assert joint['chi2'] == pytest.approx(res['chi2'], rel=1e-8)


def test_dust_conventions_differ():
    """Equation 13 divides by dB/dT; the reference script multiplies: different band ratios."""
    const = sed.get_constants()
    nu = np.array([90e9, 150e9, 220e9])
    eq13 = sed.dust_sed_cmb(nu, 1.6, 10.7, const, 'eq13')
    script = sed.dust_sed_cmb(nu, 1.6, 10.7, const, 'zenodo_script')
    np.testing.assert_allclose(script / eq13, sed.dB_dT(nu, const['T_cmb'], const)**2, rtol=1e-12)
    assert abs(eq13[0] / eq13[2] - script[0] / script[2]) > 0.1 * eq13[0] / eq13[2]


def test_level0_exact_recovery_without_noise():
    n = len(RADII)
    d, y, _ = synthetic_bands(beta=1.45, T_d=20., a220_zero=True)
    cov = random_spd(3 * n, np.random.default_rng(1), 0.01)
    res = sed.level0_fit(d, cov, RADII, sed.make_bands('nominal'), sed.get_constants(), T_d=20.)
    assert res['beta'] == pytest.approx(1.45, abs=1e-4)
    assert res['chi2'] < 1e-6
    np.testing.assert_allclose(res['y'][0], y, rtol=1e-4)
    np.testing.assert_allclose(res['y'][1], y, rtol=1e-4)


@pytest.mark.parametrize('cset', ['nominal', 'nilc_nominal', 'passband'])
def test_level1_exact_recovery_without_noise(cset):
    if cset == 'passband' and not os.path.isdir(sed.PASSBAND_DIR):
        pytest.skip('ACT DR6 passbands not reachable')
    n = len(RADII)
    const = sed.get_constants()
    bands = sed.make_bands(cset)
    d, y, D = synthetic_bands(beta=1.7, T_d=24., const=const, bands=bands)
    cov = random_spd(3 * n, np.random.default_rng(2), 0.01)
    res = sed.level1_fit(d, cov, bands, const, T_d=24., beta_grid=np.arange(1.0, 2.5, 0.05))
    assert res['beta'] == pytest.approx(1.7, abs=1e-4)
    assert res['chi2'] < 1e-6 and res['dof'] == n - 1
    np.testing.assert_allclose(res['y'], y, rtol=1e-4)
    np.testing.assert_allclose(res['D'], D, rtol=1e-4)


def test_level1_unbiased_over_noise():
    n, n_real = len(RADII), 300
    const, bands = sed.get_constants(), sed.make_bands('nominal')
    d, y, _ = synthetic_bands(beta=1.6, T_d=20., const=const, bands=bands)
    rng = np.random.default_rng(3)
    # band noise with a common CMB-like component (cross-band correlated)
    cmb = random_spd(n, rng, 0.03)
    cov = np.kron(np.ones((3, 3)), cmb) + np.kron(np.eye(3), random_spd(n, rng, 0.02))
    L = np.linalg.cholesky(cov)
    ys_fix, ys_prof, chi2s = [], [], []
    for _ in range(n_real):
        dn = d + (L @ rng.normal(size=3 * n)).reshape(3, n)
        ys_fix.append(sed.level1_fit(dn, cov, bands, const, 20., beta_fixed=1.6)['y'])
        r = sed.level1_fit(dn, cov, bands, const, 20., beta_grid=np.arange(1.0, 2.3, 0.05))
        ys_prof.append(r['y'])
        chi2s.append(r['chi2'])
    for ys in (np.array(ys_fix), np.array(ys_prof)):
        sem = ys.std(axis=0) / np.sqrt(n_real)
        assert np.all(np.abs(ys.mean(axis=0) - y) < 4 * sem)
    # chi2 at the profiled beta: mean n - 1, with standard error sqrt(2 (n - 1) / n_real)
    assert abs(np.mean(chi2s) - (n - 1)) < 4 * np.sqrt(2. * (n - 1) / n_real)
    # the GLS covariance at fixed beta matches the scatter
    sig = np.sqrt(np.diag(sed.level1_fit(d, cov, bands, const, 20., beta_fixed=1.6)['cov_y']))
    np.testing.assert_allclose(np.array(ys_fix).std(axis=0), sig, rtol=4 / np.sqrt(2 * n_real))


@pytest.mark.parametrize('convention', ['rj', 'intensity'])
def test_narrow_tophat_tends_to_nominal(convention):
    const = sed.get_constants()
    for nu0 in (90e9, 150e9, 220e9):
        nu = np.linspace(nu0 - 0.05e9, nu0 + 0.05e9, 21)
        band = {'f150': {'nu': nu, 'tau': np.ones_like(nu), 'convention': convention}}
        delta = {'f150': {'nu': nu0}}
        a, g = sed.band_coefficients(band, 1.6, 20., const, order=['f150'])
        a0, g0 = sed.band_coefficients(delta, 1.6, 20., const, order=['f150'])
        np.testing.assert_allclose(a, a0, rtol=1e-5, atol=1e-6 * abs(a0).max())
        np.testing.assert_allclose(g, g0, rtol=1e-5)


def test_passband_conventions_on_act_bands():
    """The two readings of the passband files give different effective tSZ coefficients."""
    if not os.path.isdir(sed.PASSBAND_DIR):
        pytest.skip('ACT DR6 passbands not reachable')
    rows = sed.passband_table()
    for r in rows:
        assert r['f_passband_rj'] != pytest.approx(r['f_passband_intensity'], rel=1e-3)
    f090 = [r for r in rows if r['array'] == 'pa5_f090'][0]
    const = sed.get_constants()
    assert sed.f_tsz(80e9, const) < f090['f_passband_rj'] < sed.f_tsz(110e9, const)


def test_level0_and_level1_operators():
    rng = np.random.default_rng(7)
    n = len(RADII)
    d, _, _ = synthetic_bands(beta=1.5, T_d=20.)
    cov = random_spd(3 * n, rng, 0.05)
    const, bands = sed.get_constants(), sed.make_bands('nominal')
    a, _ = sed.band_coefficients(bands, 1., 20., const)
    g_func = lambda b: sed.band_coefficients(bands, b, 20., const)[1]
    L = sed.level0_operator(1.5, bands, const, 20., n)
    y, cy = sed.deprojected_profiles(1.5, d, cov, a, g_func, 'joint')
    np.testing.assert_allclose(L @ d.ravel(), y.ravel(), rtol=1e-12)
    np.testing.assert_allclose(L @ cov @ L.T, cy, rtol=1e-12)
    sel = RADII >= 2.
    G, idx = sed.level1_operator(cov, bands, const, 20., 1.5, sel)
    r = sed.level1_fit(d, cov, bands, const, 20., sel=sel, beta_fixed=1.5)
    ns = int(sel.sum())
    np.testing.assert_allclose(G[:ns] @ d.ravel()[idx], r['y'], rtol=1e-10)
    np.testing.assert_allclose(G[ns:] @ d.ravel()[idx], r['D'], rtol=1e-10)


def test_level2_point_source_plus_extended_dust():
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
    from dsigma_lensing import bins_from_geomean_monotonic, gaussian_lensing_bin_profile
    n = len(RADII)
    edges = bins_from_geomean_monotonic(RADII, pick='geom')[0]
    resp = lambda fwhm: gaussian_lensing_bin_profile(edges, RADII, fwhm / np.sqrt(8 * np.log(2))) / (np.pi * RADII**2)
    p_bands = np.stack([resp(2.1), resp(1.4), resp(1.0)])
    q = resp(5.0)
    const, bands = sed.get_constants(), sed.make_bands('nominal')
    a, g = sed.band_coefficients(bands, 1.7, 20., const)
    y = 3e-7 * np.exp(-RADII / 2.5)
    A, B = 4.0, 1.5
    d = np.outer(a, y) + g[:, None] * (A * p_bands + B * q[None, :])
    cov = random_spd(3 * n, np.random.default_rng(8), 0.01)
    r = sed.level2_fit(d, cov, bands, const, 20., p_bands, q, beta_grid=np.arange(1.0, 2.5, 0.05))
    assert r['beta'] == pytest.approx(1.7, abs=1e-4) and r['chi2'] < 1e-6
    assert r['A'] == pytest.approx(A, rel=1e-4) and r['B'] == pytest.approx(B, rel=1e-4)
    np.testing.assert_allclose(r['y'], y, rtol=1e-4)
    assert r['dof'] == 3 * n - (n + 2) - 1
    # point-source and extended shapes identical: degenerate, nan with a message
    r2 = sed.level2_fit(d, cov, bands, const, 20., np.stack([q, q, q]), q, beta_grid=np.arange(1.0, 2.5, 0.25))
    assert np.isnan(r2['beta']) and 'degenerate' in r2['message']
