"""Tests of the radius-dependent beta of level 1 (desi/spec_Y3/tsz_sed.py: level1_design_perbin, beta_per_bin,
level1_fit_beta_model; decision test T4's fit range).

- The per-bin design equals level1_design when every bin has the same dust coefficients.
- A split (inner / outer) beta and a beta linear in R0 planted in synthetic three-band stacks are recovered exactly
  without noise, and within their errors with noise.
- With one beta planted, the split model finds equal betas and the chi2 of level1_fit (the existing code path).
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))

import tsz_sed as sed  # noqa: E402

RADII = np.linspace(1., 6., 9)        # the v2 filter's nine R0
CONST = sed.get_constants()
BANDS = sed.make_bands('nominal')
T_D = 20.


def _planted(betas, noise_frac=0.0, seed=0):
    a = sed.band_coefficients(BANDS, 1., T_D, CONST)[0]
    G = np.array([sed.band_coefficients(BANDS, b, T_D, CONST)[1] for b in betas]).T
    y = 3e-7 * np.exp(-RADII / 2.5)
    D = 2. * np.exp(-RADII / 1.5) + 0.1
    d = (sed.level1_design_perbin(a, G) @ np.concatenate([y, D])).reshape(3, len(RADII))
    sig = np.concatenate([np.full(len(RADII), 0.02 * np.sqrt(np.mean(d[b]**2))) for b in range(3)])
    C = np.diag(sig**2)
    for i in range(len(sig) - 1):          # neighbouring bins of a band correlated, as the v2 filter's are
        if (i + 1) % len(RADII):
            C[i, i + 1] = C[i + 1, i] = 0.5 * sig[i] * sig[i + 1]
    if noise_frac:
        rng = np.random.default_rng(seed)
        d = d + (np.linalg.cholesky(C) @ rng.standard_normal(3 * len(RADII))).reshape(3, len(RADII))
    return d, C, y, D


def test_perbin_design_equals_level1_design_for_one_beta():
    a, g = sed.band_coefficients(BANDS, 1.7, T_D, CONST)
    G = np.repeat(g[:, None], 9, axis=1)
    assert np.array_equal(sed.level1_design_perbin(a, G), sed.level1_design(a, g, 9))


def test_beta_per_bin_models():
    b = sed.beta_per_bin('split', (1.2, 2.0), RADII, r_split=2.875)
    assert np.all(b[RADII < 2.875] == 1.2) and np.all(b[RADII >= 2.875] == 2.0) and (RADII < 2.875).sum() == 3
    lin = sed.beta_per_bin('linear', (1.8, 0.1), RADII, r_ref=3.5)
    assert np.allclose(lin, 1.8 + 0.1 * (RADII - 3.5))
    with pytest.raises(ValueError):
        sed.beta_per_bin('quadratic', (1., 1.), RADII)


def test_split_model_recovers_two_planted_betas():
    betas = sed.beta_per_bin('split', (1.3, 2.2), RADII)
    d, C, y, D = _planted(betas)
    grid = np.arange(0.5, 3.5001, 0.05)
    f = sed.level1_fit_beta_model(d, C, BANDS, CONST, T_D, RADII, 'split', grid, grid)
    assert abs(f['p'][0] - 1.3) < 1e-3 and abs(f['p'][1] - 2.2) < 1e-3
    assert abs(f['diff'] - (1.3 - 2.2)) < 2e-3
    assert f['chi2'] < 1e-6 and f['dof'] == 27 - 18 - 2 and not f['at_edge']
    assert np.allclose(f['y'], y, rtol=1e-4, atol=1e-4 * y.max()) and np.allclose(f['D'], D, rtol=1e-4)
    # the operator reproduces the fitted parameters
    assert np.allclose(f['G'] @ d.ravel(), np.concatenate([f['y'], f['D']]))


def test_linear_model_recovers_a_planted_slope():
    betas = sed.beta_per_bin('linear', (1.9, -0.15), RADII, r_ref=3.5)
    d, C, _, _ = _planted(betas)
    f = sed.level1_fit_beta_model(d, C, BANDS, CONST, T_D, RADII, 'linear', np.arange(0.5, 3.5001, 0.05),
                                  np.arange(-0.5, 0.5001, 0.02), r_ref=3.5)
    assert abs(f['p'][0] - 1.9) < 1e-3 and abs(f['p'][1] + 0.15) < 1e-3 and f['chi2'] < 1e-6
    assert np.isnan(f['diff'])


def test_split_model_with_one_planted_beta_matches_level1():
    betas = np.full(9, 1.75)
    d, C, _, _ = _planted(betas, noise_frac=1., seed=3)
    grid = np.arange(0.5, 3.5001, 0.01)
    one = sed.level1_fit(d, C, BANDS, CONST, T_D, beta_grid=grid)
    f = sed.level1_fit_beta_model(d, C, BANDS, CONST, T_D, RADII, 'split', grid, grid)
    # one more parameter: the chi2 can only fall, by at most a chi2 with one degree of freedom
    assert f['chi2'] <= one['chi2'] + 1e-8 and one['chi2'] - f['chi2'] < 15.
    # the split model evaluated at the one-beta fit gives level1_fit's chi2 (the two code paths agree)
    a = sed.band_coefficients(BANDS, 1., T_D, CONST)[0]
    g = sed.band_coefficients(BANDS, one['beta'], T_D, CONST)[1]
    A = sed.level1_design_perbin(a, np.repeat(g[:, None], 9, axis=1))
    r = sed.gls(d.ravel(), C, A)
    assert abs(r['chi2'] - one['chi2']) < 1e-8 * max(1., one['chi2'])


def test_split_model_with_noise_is_within_its_errors():
    betas = sed.beta_per_bin('split', (1.5, 2.0), RADII)
    d, C, _, _ = _planted(betas, noise_frac=1., seed=7)
    grid = np.arange(0.5, 3.5001, 0.01)
    f = sed.level1_fit_beta_model(d, C, BANDS, CONST, T_D, RADII, 'split', grid, grid)
    lo, hi = f['diff_lo'], f['diff_hi']
    assert np.isfinite(lo) and np.isfinite(hi) and lo < f['diff'] < hi
    width = 0.5 * (hi - lo)
    assert abs(f['diff'] - (-0.5)) < 4 * width
