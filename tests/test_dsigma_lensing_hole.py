"""Tests of the central-hole v2 filter (`DSigma_lensing_hole`, dsigma_lensing_hole.py).

The filter is the lensing-bin average, over [a, b] with a >= r_h, of
DS_h(R) = [M(<R) - M(<r_h)] / (pi (R^2 - r_h^2)) - Sigma(R). Known answers use a circular Gaussian
of width s: with x = R^2 / 2 s^2, u = x - x_h and Ein(z) = E1(z) + ln z + gamma,
<DS_h>_[a,b] = {e^-x_h [Ein(u_b) - Ein(u_a)] + e^-x_b - e^-x_a} / (pi (b^2 - a^2)) for unit flux.
At r_h = 0 everything must reduce to the v2 filter (`DSigma_lensing`, dsigma_lensing.py).
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import functools
import os
import sys

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import erf

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

import dsigma_lensing as dl  # noqa: E402
import dsigma_lensing_hole as dh  # noqa: E402

R0S = np.linspace(1.0, 6.0, 9)
EDGES = dl.bins_from_geomean_monotonic(R0S, pick='geom')[0]
HOLES = [EDGES[2], EDGES[3]]
FWHMS = [1.6, 1.88, 2.07, 4.0]                               # arcmin; the last is a broad profile


def half_for(pix, offset=(0.0, 0.0)):
    """Smallest half-width whose cutout holds the outer bin edge."""
    return int(np.ceil((EDGES[-1] + np.max(np.abs(offset))) / pix - 0.5))


@functools.lru_cache(maxsize=None)
def hole_weights(pix, r_hole, offset=(0.0, 0.0)):
    """Cached (half, W, valid): the weights are the slow part of these tests."""
    half = half_for(pix, offset)
    W, valid = dh.delta_sigma_lensing_hole_weights(half, pix, EDGES, r_hole, offset=offset)
    return half, W, valid


def pixel_far_radius(half, pix, offset=(0.0, 0.0)):
    """Distance from the centre to the farthest corner of each pixel, computed independently."""
    c = np.arange(-half, half + 1) * pix
    fx = np.maximum(np.abs(c - 0.5 * pix - offset[0]), np.abs(c + 0.5 * pix - offset[0]))
    fy = np.maximum(np.abs(c - 0.5 * pix - offset[1]), np.abs(c + 0.5 * pix - offset[1]))
    return np.hypot(fx[:, None], fy[None, :])


def gaussian(r, s):
    return np.exp(-r**2 / (2 * s**2)) / (2 * np.pi * s**2)


def gaussian_pixel_integrals(half, pix, s, offset=(0.0, 0.0)):
    """Exact content of each pixel for a unit-flux Gaussian centred at ``offset``."""
    e = (np.arange(-half, half + 2) - 0.5) * pix
    dx = np.diff(0.5 * erf((e - offset[0]) / (np.sqrt(2) * s)))
    dy = np.diff(0.5 * erf((e - offset[1]) / (np.sqrt(2) * s)))
    return np.outer(dx, dy)


def exact_hole(s, r_hole):
    """<DS_h> per bin for a unit-flux Gaussian (pi R0^2 removed); NaN for invalid bins."""
    return dh.gaussian_lensing_hole_bin_profile(EDGES, R0S, s, r_hole) / (np.pi * R0S**2)


def exact_v2(s):
    """<DS> per bin of the v2 filter (`DSigma_lensing`) for a unit-flux Gaussian."""
    return dl.gaussian_lensing_bin_profile(EDGES, R0S, s) / (np.pi * R0S**2)


def apply(W, m):
    return np.tensordot(W, m, axes=([1, 2], [0, 1]))


# ---------------------------------------------------------------- pixel weights


def test_zero_hole_is_the_v2_filter():
    """r_hole = 0 reproduces delta_sigma_lensing_weights in all nine bins (the same arithmetic)."""
    pix = 0.25
    half = half_for(pix)
    W0 = dl.delta_sigma_lensing_weights(half, pix, EDGES)
    W, valid = dh.delta_sigma_lensing_hole_weights(half, pix, EDGES, 0.0)
    assert valid.all() and W.shape == (9, 2 * half + 1, 2 * half + 1)
    scale = np.abs(W0).max(axis=(1, 2))[:, None, None]
    assert np.all(np.abs(W - W0) <= 1e-12 * scale)


@pytest.mark.parametrize('ih', [2, 3])
def test_hole_geometry_sheet_and_point_mass(ih):
    """valid flags, zero weights in invalid bins and inside the hole, a uniform sheet cancels,
    and a central point mass gives exactly 0."""
    pix, r_hole = 0.25, EDGES[ih]
    half, W, valid = hole_weights(pix, r_hole)
    np.testing.assert_array_equal(valid, np.arange(9) >= ih)
    assert np.all(W[~valid] == 0.0)
    inside = pixel_far_radius(half, pix) <= r_hole
    assert inside.sum() > 0 and np.all(W[:, inside] == 0.0)
    assert np.all(np.abs(W[valid]).sum(axis=(1, 2)) > 0)
    scale = np.abs(W).sum(axis=(1, 2)) * pix**2
    assert np.all(np.abs(W.sum(axis=(1, 2)) * pix**2) <= 1e-12 * scale)
    m = np.zeros((2 * half + 1,) * 2)
    m[half, half] = 1.0
    assert np.all(apply(W, m) == 0.0)


def test_invalid_arguments():
    with pytest.raises(ValueError):
        dh.delta_sigma_lensing_hole_weights(26, 0.25, EDGES, -0.1)
    with pytest.raises(ValueError):
        dh.delta_sigma_lensing_hole_weights(26, 0.25, EDGES, EDGES[-1])
    with pytest.raises(ValueError):
        dh.delta_sigma_lensing_hole_weights(20, 0.25, EDGES, EDGES[2])
    with pytest.raises(ValueError):
        dh.delta_sigma_lensing_hole_weights(26, 0.25, EDGES[::-1], EDGES[2])
    with pytest.raises(ValueError):
        dh.hole_radial_weight(1.0, EDGES[1], EDGES[2], EDGES[2])
    with pytest.raises(ValueError):
        dh.hole_lensing_kernel(1.0, EDGES[2], EDGES[3], -1.0)


@pytest.mark.parametrize('ih', [2, 3])
def test_pixel_weights_match_continuous_weight(ih):
    """Pixel weights on the exact pixel contents of a broad Gaussian (s = 2') against a 1-D
    radial quadrature of hole_radial_weight. The only error is the uniform-in-pixel assumption:
    max 1.3% (bin a == r_h) on 0.25' pixels, 0.6% on 0.125' (and 0.05% on 0.0625', not run)."""
    r_hole, s = EDGES[ih], 2.0
    cont = np.full(9, np.nan)
    for i, (a, b) in enumerate(zip(EDGES[:-1], EDGES[1:])):
        if i < ih:
            continue
        f = lambda r: dh.hole_radial_weight(r, a, b, r_hole) * gaussian(r, s) * 2 * np.pi * r
        cont[i] = quad(f, r_hole, b, points=[a], limit=200, epsabs=0, epsrel=1e-12)[0]
    valid = np.arange(9) >= ih
    # the continuous weight integrates the Gaussian to its closed form
    np.testing.assert_allclose(cont[valid], exact_hole(s, r_hole)[valid], rtol=1e-10)
    err = []
    for pix in (0.25, 0.125):
        half, W, _ = hole_weights(pix, r_hole)
        got = apply(W, gaussian_pixel_integrals(half, pix, s))
        err.append(np.max(np.abs(got[valid] / cont[valid] - 1)))
    assert err[0] < 0.015
    assert err[1] < 0.007
    assert err[1] < err[0] / 2


@pytest.mark.parametrize('fwhm', FWHMS)
@pytest.mark.parametrize('ih', [2, 3])
def test_gaussian_on_ideal_stamp_converges(fwhm, ih):
    """Gaussian sampled at the stamp's pixel centres (as ThumbStack's stamps are). The hole
    response of a narrow beam is a small residual (2-12% of the v2 filter's for FWHM 1.6-2.07'),
    so the error is measured both relative to it and relative to the v2 filter's (`DSigma_lensing`)
    response. Measured maxima: relative 14% (FWHM 1.6', r_h = edges[3]) on 0.25' stamps and
    <= 1.8% on 0.125'; against the v2 filter's response <= 2.6e-3 on 0.25' and <= 1.2e-3 on 0.125'."""
    r_hole, s = EDGES[ih], fwhm / np.sqrt(8 * np.log(2))
    exact, ref = exact_hole(s, r_hole), exact_v2(s)
    valid = np.arange(9) >= ih
    rel, vs_v2 = [], []
    for pix in (0.25, 0.125):
        half, W, _ = hole_weights(pix, r_hole)
        c = np.arange(-half, half + 1) * pix
        stamp = gaussian(np.hypot(c[:, None], c[None, :]), s)
        got = apply(W, stamp * pix**2)
        rel.append(np.max(np.abs(got[valid] / exact[valid] - 1)))
        vs_v2.append(np.max(np.abs(got[valid] - exact[valid]) / ref[valid]))
    assert rel[0] < 0.15 and rel[1] < 0.025
    assert vs_v2[0] < 3e-3
    assert vs_v2[1] < vs_v2[0] / 2


def test_offset_centre():
    """A sub-pixel offset: the sheet still cancels, the pixel holding the centre (wholly inside
    the hole) has zero weight, and a Gaussian centred at the offset reads its closed form to the
    same accuracy as without offset (the tests of the v2 filter, `DSigma_lensing`, do not cover
    offsets)."""
    pix, r_hole, off, s = 0.25, EDGES[2], (0.07, -0.11), 2.0
    half, W, valid = hole_weights(pix, r_hole, off)
    scale = np.abs(W).sum(axis=(1, 2)) * pix**2
    assert np.all(np.abs(W.sum(axis=(1, 2)) * pix**2) <= 1e-12 * scale)
    assert np.all(W[:, half, half] == 0.0)
    assert np.all(W[:, pixel_far_radius(half, pix, off) <= r_hole] == 0.0)
    got = apply(W, gaussian_pixel_integrals(half, pix, s, off))
    exact = exact_hole(s, r_hole)
    assert np.max(np.abs(got[valid] / exact[valid] - 1)) < 0.015


# ---------------------------------------------------------------- closed forms


def test_theory_reduces_to_v2_filter():
    for fwhm in FWHMS + [1e-3]:
        s = fwhm / np.sqrt(8 * np.log(2))
        np.testing.assert_allclose(dh.gaussian_lensing_hole_bin_profile(EDGES, R0S, s, 0.0),
                                   dl.gaussian_lensing_bin_profile(EDGES, R0S, s), rtol=1e-12)
    got = dh.gaussian_lensing_hole_bin_profile(EDGES, R0S, 1.0, EDGES[3])
    assert np.all(np.isnan(got[:3])) and np.all(np.isfinite(got[3:]))


@pytest.mark.parametrize('r_hole', [EDGES[2], EDGES[3], 1.5])
def test_theory_against_direct_integration(r_hole):
    """Closed form against a direct radial integration of DS_h(R) over each valid bin, including
    a == r_h (u_a = 0) and a hole between edges (1.5')."""
    for fwhm in FWHMS:
        s = fwhm / np.sqrt(8 * np.log(2))
        xh = r_hole**2 / (2 * s**2)

        def ds_h(R):
            u = (R - r_hole) * (R + r_hole) / (2 * s**2)
            mean_annulus = -np.exp(-xh) * np.expm1(-u) / (np.pi * (R - r_hole) * (R + r_hole))
            return mean_annulus - gaussian(R, s)

        got = dh.gaussian_lensing_hole_bin_profile(EDGES, R0S, s, r_hole)
        for i, (a, b) in enumerate(zip(EDGES[:-1], EDGES[1:])):
            if a < r_hole:
                assert np.isnan(got[i])
                continue
            val = quad(lambda R: ds_h(R) * 2 * np.pi * R, a, b, epsabs=0, epsrel=1e-13, limit=200)[0]
            direct = R0S[i]**2 * val / (b**2 - a**2)
            np.testing.assert_allclose(got[i], direct, rtol=1e-9, atol=1e-15)


def test_radial_weight_and_kernel_at_zero_hole():
    """At r_h = 0, w_h is the v2 filter's weight and Q is the lensing-bin indicator."""
    a, b = EDGES[3], EDGES[4]
    r = np.linspace(0.01, 7.0, 701)
    D = np.pi * (b**2 - a**2)
    w_v2 = np.where(r < a, 2 * np.log(b / a), np.where(r < b, 2 * np.log(b / r) - 1, 0.0)) / D
    np.testing.assert_allclose(dh.hole_radial_weight(r, a, b, 0.0), w_v2, rtol=1e-12, atol=1e-15)
    np.testing.assert_array_equal(dh.hole_lensing_kernel(r, a, b, 0.0), ((r >= a) & (r < b)) / D)


@pytest.mark.parametrize('ih', [2, 3])
def test_lensing_kernel(ih):
    """int w_h Sigma d^2r == int Q DS d^2r for a cored isothermal Sigma (DS from a numerical M),
    Q == 0 outside [r_h, b], and a point mass (DS = 1 / pi r^2) gives exactly zero."""
    r_hole, rc = EDGES[ih], 0.5
    sigma = lambda r: 1.0 / (1.0 + (r / rc)**2)
    mass = lambda r: quad(lambda t: sigma(t) * 2 * np.pi * t, 0, r, epsabs=0, epsrel=1e-12)[0]
    # the numerical M against its closed form, pi rc^2 ln(1 + r^2 / rc^2)
    for r in (0.3, 2.0, 6.0):
        np.testing.assert_allclose(mass(r), np.pi * rc**2 * np.log1p((r / rc)**2), rtol=1e-10)
    ds = lambda r: mass(r) / (np.pi * r**2) - sigma(r)
    for i in (ih, ih + 2, 8):                                    # a == r_h, and two outer bins
        a, b = EDGES[i], EDGES[i + 1]
        lhs = quad(lambda r: dh.hole_radial_weight(r, a, b, r_hole) * sigma(r) * 2 * np.pi * r,
                   r_hole, b, points=[a], epsabs=0, epsrel=1e-11, limit=200)[0]
        rhs = quad(lambda r: dh.hole_lensing_kernel(r, a, b, r_hole) * ds(r) * 2 * np.pi * r,
                   r_hole, b, points=[a], epsabs=0, epsrel=1e-11, limit=200)[0]
        np.testing.assert_allclose(rhs, lhs, rtol=1e-8)
        r_out = np.concatenate([np.linspace(0.0, r_hole, 50), np.linspace(b, 10.0, 50)])
        assert np.all(dh.hole_lensing_kernel(r_out, a, b, r_hole) == 0.0)
        # point mass: int Q 2 / r dr = 0, i.e. the hole term of D Q, (r_h^2 / r^2) ln(...) >= 0,
        # integrates against 2 / r to the bin-indicator part, 2 ln(b / a) (no cancellation)
        D = np.pi * (b**2 - a**2)
        hole_term = lambda r: ((r >= a) & (r < b)) - D * dh.hole_lensing_kernel(r, a, b, r_hole)
        point = quad(lambda r: hole_term(r) * 2 / r, r_hole, b, points=[a], epsabs=0,
                     epsrel=1e-12, limit=200)[0]
        np.testing.assert_allclose(point, 2 * np.log(b / a), rtol=1e-10)
