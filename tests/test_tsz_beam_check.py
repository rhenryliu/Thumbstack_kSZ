"""Tests of desi/spec_Y3/checks/tsz_beam_day_night.py on synthetic inputs (no ACT files needed):
the Gaussian known answer of the Hankel transform and point-source response chain, the pixel
window, and the reading and the three variants of the daytime beam files.

Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import os
import sys

import numpy as np
from scipy import integrate

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3', 'checks'))

import tsz_beam_day_night as bc  # noqa: E402


def test_gaussian_chain_known_answer():
    fwhm = np.array([1.01, 1.6, 2.07])
    bl = np.stack([bc.gaussian_bl(f) for f in fwhm])
    prof = bc.hankel(bl)
    for f, b in zip(fwhm, prof):
        s = f / np.sqrt(8 * np.log(2))
        exact = np.exp(-bc.R_GRID**2 / (2 * s**2)) / (2 * np.pi * s**2)
        assert np.max(np.abs(b - exact)) < 1e-4 * exact[0]
    exact_p = np.stack([bc.gaussian_exact(f) for f in fwhm])
    np.testing.assert_allclose(bc.response_radial(prof), exact_p, rtol=2e-4)
    # the stamp sum samples the profile at pixel centres (as ThumbStack samples the map): against
    # the same sum of the analytic Gaussian it is exact to the Hankel accuracy ...
    W, rr = bc.stamp_weights()
    for f, p in zip(fwhm, bc.response_grid(prof)):
        s = f / np.sqrt(8 * np.log(2))
        g = np.exp(-rr**2 / (2 * s**2)) / (2 * np.pi * s**2)
        np.testing.assert_allclose(p, np.tensordot(W, g, axes=([1, 2], [0, 1])) * bc.STAMP_PIX**2, rtol=2e-4)
    # ... and differs from the continuous answer by the 0.25' sampling: small outside 3'
    grid = bc.response_grid(prof)
    outer = bc.R0 >= 3.
    np.testing.assert_allclose(grid[:, outer], exact_p[:, outer], rtol=1e-3)
    np.testing.assert_allclose(grid, exact_p, rtol=3e-2)


def test_narrow_gaussian_is_a_point_source():
    a, b = bc.EDGES[:-1], bc.EDGES[1:]
    np.testing.assert_allclose(bc.gaussian_exact(0.01), 2 * np.log(b / a) / (np.pi * (b**2 - a**2)), rtol=1e-6)


def test_pixel_window():
    pw = bc.pixel_window(ell_ext=20000)
    assert pw[0] == 1. and abs(pw[1] - 1) < 1e-8
    d = bc.PIX_MAP * bc.ARCMIN
    for ell in (3000, 12000, 20000):
        f = lambda phi: (np.sinc(ell * np.cos(phi) * d / (2 * np.pi))
                         * np.sinc(ell * np.sin(phi) * d / (2 * np.pi)))
        ref = integrate.quad(f, 0., np.pi / 2, epsabs=1e-13, epsrel=1e-12)[0] / (np.pi / 2)
        assert abs(pw[ell] - ref) < 1e-6
    assert np.all(np.diff(pw) < 0)   # monotonic below the first zero


def test_day_file_reading_and_variants(tmp_path):
    ell = np.arange(3001.)
    night = 7e-8 * bc.gaussian_bl(1.4, 3000)
    g_day, g_fit = bc.gaussian_bl(1.6, 3000), bc.gaussian_bl(1.45, 3000)
    tf = 1 - np.exp(-(ell + 1) / 200.)                         # a low-ell transfer function
    cols = np.column_stack([ell, 2.0 * tf * g_day, 0.01 + 0 * ell, 1.5 * tf * g_fit, 0.01 + 0 * ell,
                            night / night[0]])
    path = str(tmp_path / 'beam_full_paX_f150_daydeep_beam.txt')
    with open(path, 'w') as f:
        f.write('# gain_correction 1.2 psgain 1.0 midlnorm_day 1.0 midlnorm_night 1.0\n# params_day x\n')
        np.savetxt(f, cols, fmt='%d %.12e %.6f %.12e %.6f %.12e')
    d, head = bc.read_day_file(path)
    assert d.shape == (3001, 6) and len(head) == 2 and head[0].startswith('# gain_correction')
    np.testing.assert_allclose(d[:, 1], cols[:, 1], rtol=1e-11)
    assert bc.read_day_file(str(tmp_path / 'absent.txt')) == (None, None)

    beams, ratio = bc.day_beams(ell, night, d)
    bn = bc.extend(ell, night / night[0])
    # raw: column 2 as it is inside the file (transfer function and gain 2 included)
    np.testing.assert_allclose(beams['raw'][:3001], d[:, 1], rtol=1e-12)
    # ratio: night x (col2 / col4) / <col2 / col4> over NORM_ELL, forced to night below NORM_ELL[0]
    lo, hi = bc.NORM_ELL
    R = d[:, 1] / d[:, 3]
    Rn = R / R[lo:hi + 1].mean()
    np.testing.assert_allclose(beams['ratio'][lo:3001], bn[lo:3001] * Rn[lo:], rtol=1e-12)
    np.testing.assert_allclose(beams['ratio'][:lo], bn[:lo], rtol=1e-12)
    assert np.all(ratio[3001:] == ratio[3001])
    # direct: column 2 rescaled to the night beam over NORM_ELL, low-ell transfer function kept
    np.testing.assert_allclose(beams['direct'][lo:hi + 1].mean(), bn[lo:hi + 1].mean(), rtol=1e-12)
    np.testing.assert_allclose(beams['direct'][:3001] / d[:, 1], beams['direct'][1500] / d[1500, 1], rtol=1e-12)
