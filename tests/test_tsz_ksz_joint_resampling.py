"""Tests of desi/spec_Y3/checks/tsz_ksz_joint_resampling.py: the offline kSZ estimator and mask against
DESIxHSC-Lensing's ksz_reconstruct (read only; skipped if absent), the count-weighted estimator against explicit
resamples, the joint bootstrap against a direct recomputation, and the row-alignment check.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import importlib.util
import json
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'desi', 'spec_Y3', 'checks'))
import tsz_ksz_joint_resampling as J  # noqa: E402

KSZ_RECONSTRUCT = '/global/u2/r/rhliu/projects/DESIxHSC-Lensing/src/ksz_reconstruct.py'


def _synthetic(n=3000, nrap=9, seed=0):
    rng = np.random.default_rng(seed)
    vR = 300. * rng.standard_normal(n) + 20.
    v = J.velocities(vR)
    t = 0.05 * v[:, None] / v.std() + rng.standard_normal((n, nrap))   # kSZ-like signal plus noise
    t[5] = 40.                                                           # an outlier
    mask = np.zeros((n, nrap))
    mask[::50, -1] = 1.5                                                 # point sources
    y = 1e-8 * (1. + rng.standard_normal((n, nrap)))
    return vR, v, t, mask, y


def test_velocities_zero_mean_and_sign():
    vR = np.array([100., 200., 300.])
    v = J.velocities(vR)
    np.testing.assert_allclose(v, -(vR - 200.) / 3.e5)


@pytest.mark.skipif(not os.path.exists(KSZ_RECONSTRUCT), reason='DESIxHSC-Lensing not available')
def test_estimator_and_mask_match_ksz_reconstruct():
    spec = importlib.util.spec_from_file_location('ksz_reconstruct_readonly', KSZ_RECONSTRUCT)
    kr = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(kr)
    vR, v, t, mask, _ = _synthetic()
    m = J.ksz_mask(t, mask)
    np.testing.assert_array_equal(m, kr.catalogue_mask(t, mask))
    assert not m[5] and not m[0]
    np.testing.assert_allclose(J.ksz_estimator(t[m], v[m]), kr.ksz_delta_sigma(t[m], v[m]), rtol=1e-13)
    np.testing.assert_allclose(v, kr.velocities_from_catalogue(vR), rtol=1e-15)


def test_mask_selection_before_outlier_cut():
    _, _, t, mask, _ = _synthetic()
    sel = np.zeros(len(t), bool)
    sel[:1000] = True
    m = J.ksz_mask(t, mask, extra=sel)
    np.testing.assert_array_equal(m, J.ksz_mask(t[:1000], mask[:1000]).tolist() + [False] * (len(t) - 1000))


def test_counts_estimator_matches_explicit_resample():
    _, v, t, _, _ = _synthetic()
    rng = np.random.default_rng(3)
    idx = rng.integers(0, len(v), size=len(v))
    c = np.bincount(idx, minlength=len(v)).astype(float)[None, :]
    got = J.ksz_from_counts(c, t * v[:, None], v)[0]
    np.testing.assert_allclose(got, J.ksz_estimator(t[idx], v[idx]), rtol=1e-12)
    np.testing.assert_allclose(J.ksz_from_counts(np.ones((1, len(v))), t * v[:, None], v)[0],
                               J.ksz_estimator(t, v), rtol=1e-12)


def test_joint_bootstrap_matches_direct_recomputation():
    _, v, t, mask, y = _synthetic(n=800)
    keep_k = J.ksz_mask(t, mask)
    keep_y = np.abs(mask[:, -1]) < 1.
    S = J.joint_bootstrap(y, keep_y, t, v, keep_k, n_boot=5, seed=7, batch=2)
    u = np.where(keep_y | keep_k)[0]
    for b in range(5):
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(7, spawn_key=(b,))))
        j = u[rng.integers(0, len(u), size=len(u))]
        jy, jk = j[keep_y[j]], j[keep_k[j]]
        np.testing.assert_allclose(S[b, :9], y[jy].mean(axis=0), rtol=1e-12)
        np.testing.assert_allclose(S[b, 9:], J.ksz_estimator(t[jk], v[jk]), rtol=1e-12)
    # the resamples do not depend on the batching (only the BLAS summation order does)
    np.testing.assert_allclose(S, J.joint_bootstrap(y, keep_y, t, v, keep_k, n_boot=5, seed=7, batch=3), rtol=1e-12)


def test_corr_from_cov():
    C = np.array([[4., 1., 0.6, 0.], [1., 1., 0., 0.2], [0.6, 0., 9., 0.], [0., 0.2, 0., 1.]])
    np.testing.assert_allclose(J.corr_from_cov(C, 2), [[0.6 / 6., 0.], [0., 0.2]])


def test_alignment_check(tmp_path):
    cat = tmp_path / 'catalog.txt'
    cat.write_text('1 2\n3 4\n')
    st = os.stat(cat)
    meta = {'catalogue_file': str(cat), 'catalogue_size': st.st_size, 'catalogue_mtime': st.st_mtime, 'n_obj': 2}
    assert J.check_alignment(meta, str(cat), 2, 2, 2)['n_catalogue'] == 2
    with pytest.raises(ValueError, match='row counts'):
        J.check_alignment(meta, str(cat), 2, 3, 2)
    with pytest.raises(ValueError, match='size'):
        J.check_alignment(dict(meta, catalogue_size=st.st_size + 1), str(cat), 2, 2, 2)
    other = tmp_path / 'other.txt'
    other.write_text('1 2\n3 4\n')
    with pytest.raises(ValueError, match='catalogue file'):
        J.check_alignment(json.loads(json.dumps(meta)), str(other), 2, 2, 2)


def test_two_conventions_hand_calculation():
    """Five objects, one aperture, no point sources; the selection keeps the first four (the outlier cut keeps all:
    threshold ~5.4 sigma for 4 objects). With u = vR - mu the estimator is -std(u) sum(T u) / sum(u^2) (the 3e5
    cancels; v = -u / c).
      catalogue mean mu = (100 - 50 + 30 + 200 - 80) / 5 = 40: u = 60, -90, -10, 160; sum T u = 60 - 180 - 30 + 640
        = 490; sum u^2 = 3600 + 8100 + 100 + 25600 = 37400; std(u) = sqrt(9350 - 30^2) = sqrt(8450) = 91.9239;
        T = -91.9239 * 490 / 37400 = -1.204350.
      subset mean mu = (100 - 50 + 30 + 200) / 4 = 70: w = 30, -120, -40, 130; sum T w = 30 - 240 - 120 + 520 = 190;
        sum w^2 = 900 + 14400 + 1600 + 16900 = 33800; std(w) = std(u); T = -91.9239 * 190 / 33800 = -0.516732.
    """
    vR = np.array([100., -50., 30., 200., -80.])
    t = np.array([[1.], [2.], [3.], [4.], [5.]])
    keep = np.array([True, True, True, True, False])
    m, prof, means = J.ksz_two_conventions(t, np.zeros_like(t), vR, keep)
    np.testing.assert_array_equal(m, keep)
    assert means == {'catalogue_mean': pytest.approx(40.), 'subset_mean': pytest.approx(70.)}
    assert prof['catalogue_mean'][0] == pytest.approx(-91.923882 * 490. / 37400., rel=1e-7)
    assert prof['catalogue_mean'][0] == pytest.approx(-1.204350, rel=1e-6)
    assert prof['subset_mean'][0] == pytest.approx(-0.516732, rel=1e-6)
    # the subset mean convention does not depend on the rows outside the selection; the catalogue one does
    vR2 = vR.copy()
    vR2[4] = 1000.
    _, prof2, _ = J.ksz_two_conventions(t, np.zeros_like(t), vR2, keep)
    assert prof2['subset_mean'][0] == pytest.approx(prof['subset_mean'][0], rel=1e-12)
    assert prof2['catalogue_mean'][0] != pytest.approx(prof['catalogue_mean'][0], rel=1e-3)
    # with a selection whose mean equals the catalogue's, the two coincide
    _, prof3, _ = J.ksz_two_conventions(t, np.zeros_like(t), vR, np.ones(5, bool))
    assert prof3['subset_mean'][0] == pytest.approx(prof3['catalogue_mean'][0], rel=1e-12)
