"""Tests of the joint y-tau jackknife temperature (desi/spec_Y3/tsz_hole_teff_joint.py): known answers of the ratio
errors (perfect correlation, zero sample covariance), the difference between filters, the fits with and without the
cross block, and the alignment on patch ids with patches missing on either side, end to end on synthetic files in
the layouts of the tSZ joint jackknife (tsz_hole_compare.py --joint-jk) and tsz_hole_ksz.py.
Run in rhliu_tSZ from the repository root: python -m pytest tests/test_tsz_hole_teff_joint.py
"""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))

import tsz_hole_teff_joint as TJ  # noqa: E402

MEC2 = 510.99895
FILTERS = ['DSigma_lensing', 'DSigma_lensing_hole1.96', 'DSigma_lensing_hole2.59']
RADII = {'DSigma_lensing': 1. + 0.625 * np.arange(9), 'DSigma_lensing_hole1.96': 2.25 + 0.625 * np.arange(7),
         'DSigma_lensing_hole2.59': 2.875 + 0.625 * np.arange(6)}
MAPS = ['nilc-fid', 'nilc-cib_b1.6_T24.0', 'f090']


def centred_orthogonal(n, k, seed):
    """k mean-zero vectors of length n, mutually orthogonal (exactly zero sample covariance up to rounding)."""
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(n, k))
    A -= A.mean(axis=0)
    q, _ = np.linalg.qr(np.column_stack([np.ones(n), A]))
    return q[:, 1:]


##################################################################################
# Ratio of sums

def test_jk_cov_prefactor():
    X = np.random.default_rng(0).normal(size=(10, 3))
    d = X - X.mean(axis=0)
    np.testing.assert_allclose(TJ.jk_cov(X), 9. / 10. * d.T @ d, rtol=1e-14)


def test_perfectly_correlated_patches_give_zero_ratio_error():
    rng = np.random.default_rng(1)
    theta = 2.5e-3
    Tp = 1e-4 * (1. + 0.05 * rng.normal(size=80))
    Tau = 1e-4
    r = TJ.ratio_stats(theta * Tp, Tp, theta * Tau, Tau, MEC2, sY_old=1e-8, sT_old=3e-5)
    assert r['T'] == pytest.approx(MEC2 * theta, rel=1e-14)
    assert r['err_b'] <= 1e-12 * r['T']
    assert r['err_c'] <= 1e-6 * r['T']
    assert r['rho'] == pytest.approx(1., abs=1e-12)
    assert r['err_a_new'] == pytest.approx(r['T'] * np.sqrt(2.) * r['sTau'] / Tau, rel=1e-12)
    assert r['err_a_old'] == pytest.approx(r['T'] * np.hypot(1e-8 / (theta * Tau), 3e-5 / Tau), rel=1e-12)


def test_zero_sample_covariance_gives_the_quadrature_error():
    n = 60
    q = centred_orthogonal(n, 2, 2)
    Y, Tau = 1.4e-7, 1.6e-4
    Yp, Tp = Y + 1e-9 * q[:, 0], Tau + 4e-6 * q[:, 1]
    r = TJ.ratio_stats(Yp, Tp, Y, Tau, MEC2)
    assert abs(r['rho']) < 1e-12
    assert r['err_c'] == pytest.approx(r['err_a_new'], rel=1e-10)
    s = np.sqrt((n - 1.) / n * np.sum(q ** 2, axis=0))
    assert r['sY'] == pytest.approx(1e-9 * s[0], rel=1e-12) and r['sTau'] == pytest.approx(4e-6 * s[1], rel=1e-12)
    # b is the jackknife of the ratio: close to c when the errors are small
    assert r['err_b'] == pytest.approx(r['err_c'], rel=0.02)
    assert np.isnan(r['err_a_old'])


def test_correlated_patches_give_the_delta_method_error():
    n = 50
    q = centred_orthogonal(n, 2, 3)                          # orthonormal, mean-zero columns
    Y, Tau = 1., 2.
    k = (n - 1.) / n                                          # the jackknife prefactor
    sY, sT = 0.01 * np.sqrt(k), 0.02 * np.sqrt(k)             # q[:, 1] carries the rest of tau's unit variance
    for rho, cmp in ((0.8, np.less), (-0.8, np.greater)):
        Yp = Y + 0.01 * q[:, 0]
        Tp = Tau + 0.02 * (rho * q[:, 0] + np.sqrt(1. - rho ** 2) * q[:, 1])
        r = TJ.ratio_stats(Yp, Tp, Y, Tau, MEC2)
        T = MEC2 * Y / Tau
        expect = T * np.sqrt((sY / Y) ** 2 + (sT / Tau) ** 2 - 2. * rho * sY * sT / (Y * Tau))
        assert r['rho'] == pytest.approx(rho, abs=1e-12)
        assert r['sY'] == pytest.approx(sY, rel=1e-12) and r['sTau'] == pytest.approx(sT, rel=1e-12)
        assert r['err_c'] == pytest.approx(expect, rel=1e-12)
        assert r['err_a_new'] == pytest.approx(T * np.hypot(sY / Y, sT / Tau), rel=1e-12)
        assert cmp(r['err_c'], r['err_a_new']) and not r['var_c_rel_negative']


def test_difference_between_filters():
    rng = np.random.default_rng(4)
    n = 40
    Yv, Tv = 1. + 0.01 * rng.normal(size=n), 2. + 0.02 * rng.normal(size=n)
    d = TJ.diff_stats(Yv, Tv, Yv, Tv, (1., 2., 1., 2.), MEC2)        # the same filter twice: zero, zero error
    assert d['diff'] == 0. and d['err_b'] == 0. and d['err_c'] == pytest.approx(0., abs=1e-12)
    Yh, Th = 0.7 + 0.01 * rng.normal(size=n), 1.1 + 0.02 * rng.normal(size=n)
    d = TJ.diff_stats(Yv, Tv, Yh, Th, (1., 2., 0.7, 1.1), MEC2)
    g = MEC2 * np.array([-1. / 2., 1. / 4., 1. / 1.1, -0.7 / 1.1 ** 2])
    C = TJ.jk_cov(np.column_stack([Yv, Tv, Yh, Th]))
    assert d['diff'] == pytest.approx(MEC2 * (0.7 / 1.1 - 0.5), rel=1e-14)
    assert d['err_c'] == pytest.approx(np.sqrt(g @ C @ g), rel=1e-12)
    Dp = MEC2 * (Yh / Th - Yv / Tv)
    assert d['err_b'] == pytest.approx(np.sqrt((n - 1.) / n * np.sum((Dp - Dp.mean()) ** 2)), rel=1e-12)


##################################################################################
# Fits

def test_fits_joint_equals_nocross_when_the_cross_block_is_zero_and_recovers_theta():
    n, p = 100, 6
    rng = np.random.default_rng(5)
    q = centred_orthogonal(n, 2 * p, 6)                      # y and tau deviations orthogonal: cross block 0
    theta0 = 1e-3
    tau = np.linspace(3e-5, 1e-5, p)
    y = theta0 * tau
    X = np.concatenate([y + 0.05 * theta0 * 1e-5 * q[:, :p] * 10, tau + 1e-6 * q[:, p:] * 10], axis=1)
    own = (TJ.jk_cov(X[:, :p]), n, TJ.jk_cov(X[:, p:]), n)
    f = TJ.three_fits(y, tau, X, p, own, MEC2)
    assert np.max(np.abs(TJ.jk_cov(X)[:p, p:])) < 1e-12 * np.max(np.abs(TJ.jk_cov(X)))
    for k in ('theta', 'chi2_min', 'T_lo1_keV', 'T_hi1_keV'):
        assert f['joint'][k] == pytest.approx(f['nocross'][k], rel=1e-6), k
        assert f['own'][k] == pytest.approx(f['nocross'][k], rel=1e-12), k
    assert f['joint']['theta'] == pytest.approx(theta0, rel=1e-8)    # noiseless profiles: theta exact
    assert f['joint']['usable'] and f['joint']['status_1'] == 'closed'
    assert f['joint']['hartlap_y'] == pytest.approx((n - p - 2.) / (n - 1.))
    assert f['joint']['hartlap_p12'] == pytest.approx((n - 2 * p - 2.) / (n - 1.))
    # a correlated cross block changes the joint fit only
    X2 = X.copy()
    X2[:, p:] += 0.5 * (X[:, :p] - X[:, :p].mean(axis=0)) / theta0
    f2 = TJ.three_fits(y, tau, X2, p, own, MEC2)
    assert f2['joint']['T_hi1_keV'] - f2['joint']['T_lo1_keV'] != pytest.approx(
        f2['nocross']['T_hi1_keV'] - f2['nocross']['T_lo1_keV'], rel=1e-3)


##################################################################################
# Alignment and the whole sample from files

def test_common_ids_and_rows_at():
    assert TJ.common_ids([np.array([0, 1, 2, 5]), np.array([1, 2, 5, 7]), np.array([2, 5])]).tolist() == [2, 5]
    rows = np.arange(12.).reshape(4, 3)
    np.testing.assert_array_equal(TJ.rows_at(np.array([0, 3, 4, 9]), rows, np.array([3, 9])), rows[[1, 3]])
    with pytest.raises(ValueError, match='missing'):
        TJ.rows_at(np.array([0, 3, 4, 9]), rows, np.array([3, 8]))


def write_files(tmp, P=30, drop_tsz=(3,), drop_ksz=(7, 11), bad_centres=False, seed=0):
    """A joint_jk file and new/old kSZ files of one sample 'S' (full sample only); returns cfg and the truth."""
    rng = np.random.default_rng(seed)
    root = str(tmp)
    centres = rng.normal(size=(P, 3))
    centres /= np.linalg.norm(centres, axis=1)[:, None]
    jdir = os.path.join(root, 'compare', 'joint_jk')
    os.makedirs(jdir)
    jpath = os.path.join(jdir, 'S.npz')
    arrays, truth = {'centres': centres}, {'y': {}, 'tau': {}, 'y_prof': {}, 'tau_prof': {}}
    for i, fn in enumerate(FILTERS):
        nb = len(RADII[fn])
        prof = 1e-7 * (1 + rng.random((len(MAPS), nb)))
        samp = prof[None] + 1e-9 * rng.normal(size=(P, len(MAPS), nb))
        ne = np.ones(P, bool)
        ne[list(drop_tsz)] = False
        samp[~ne] = np.nan
        arrays.update({f'radii_{i}': RADII[fn], f'profile_{i}_full': prof, f'samples_{i}_full': samp,
                       f'ne_{i}_full': ne})
        truth['y'][fn], truth['y_prof'][fn] = samp, prof
    np.savez(jpath, meta=json.dumps({'maps': MAPS, 'filters': FILTERS, 'checks': []}), **arrays)
    for which in ('new', 'old'):
        for fn in FILTERS:
            nb = len(RADII[fn])
            prof = 3e-2 * (1 + rng.random(nb)) if which == 'new' else truth['tau_prof_uK'][fn]
            used = np.ones(P, bool)
            if which == 'new':
                used[list(drop_ksz)] = False
                truth.setdefault('tau_prof_uK', {})[fn] = prof
            rows = prof[None] + 1e-3 * rng.normal(size=(int(used.sum()), nb))
            c = centres.copy()
            if bad_centres and which == 'new' and fn == FILTERS[1]:
                c[0] = c[1]
            d = os.path.join(root, f'ksz_{which}', 'S', fn)
            os.makedirs(d)
            meta = {'jackknife_centres': {'path': os.path.realpath(jpath), 'file_sha256': TJ.file_sha256(jpath)}} \
                if which == 'new' else {}
            extra = {'jk_centres': c} if which == 'new' else {}
            np.savez(os.path.join(d, 'ksz_hole.npz'), meta=json.dumps(meta), R0=RADII[fn],
                     set_labels=np.array(['full|catalogue_mean']), profile_uK=prof[None], tau_per_uK=np.array(0.1),
                     cov_jk_uK2=np.eye(nb), jk_samples_uK=rows[:, None, :], jk_patches_used=used,
                     valid_bins=np.ones(nb, bool), **extra)
            if which == 'new':
                truth['tau'][fn] = (np.flatnonzero(used), rows)
    cfg = {'paths': {'tsz_root': root},
           'inputs': {'joint_jk': '{tsz_root}/compare/joint_jk/{sample}.npz',
                      'ksz_new': '{tsz_root}/ksz_new/{sample}/{filter}/ksz_hole.npz',
                      'ksz_old': '{tsz_root}/ksz_old/{sample}/{filter}/ksz_hole.npz'},
           'samples': ['S'], 'filters': FILTERS, 'v2': FILTERS[0], 'inner_holes': [FILTERS[1]],
           'ymaps': MAPS[:2], 'r_min': 2.875, 'n_outer': 6, 'm_e_c2_keV': MEC2, 'low_snr': 3.,
           'tolerances': {'ksz_profile_rtol': 1e-10, 'csv_rtol': 1e-5}, 'checks': {},
           'output': {'out_dir': '{tsz_root}/teff_joint', 'figure_dir': os.path.join(root, 'figs'),
                      'figure_prefix': 'tsz_teff_joint_'}}
    return cfg, truth


def test_sample_alignment_on_patch_ids_with_missing_patches(tmp_path):
    cfg, truth = write_files(tmp_path, P=30, drop_tsz=(3,), drop_ksz=(7, 11))
    checks = []
    r = TJ.run_sample(cfg, 'S', checks, log=lambda *a: None)
    # dropped patches are FLAGGED (they bias the joint variances low); every other check passes
    bad = [c for c in checks if c['status'] == 'FAIL']
    assert [c['check'] for c in bad] == ['common_patches_all'] and bad[0]['value'] == 27
    assert all(c['status'] in ('ok', 'SKIPPED') for c in checks if c['check'] != 'common_patches_all')
    assert [c['status'] for c in checks if c['check'] == 'inner_outer_radii_equal'] == ['ok']
    common = np.setdiff1d(np.arange(30), [3, 7, 11])
    np.testing.assert_array_equal(r['common'], common)
    assert r['align']['n_common'] == 27 and r['align']['patches_dropped'] == '3 7 11'
    assert r['align']['n_tsz_DSigma_lensing'] == 29 and r['align']['n_ksz_new_DSigma_lensing'] == 28
    # X by hand: y of map 0 on the outer bins, then tau (x tau_per_uK) on the outer bins, on the common patches
    X = r['X']['nilc-fid']
    cols = []
    for fn in FILTERS:
        cols.append(truth['y'][fn][common][:, 0, -6:])
    for fn in FILTERS:
        ids, rows = truth['tau'][fn]
        cols.append(0.1 * rows[np.searchsorted(ids, common)][:, -6:])
    np.testing.assert_array_equal(X, np.concatenate(cols, axis=1))
    # the v2-filter row: the sums and the joint errors from X
    row = next(x for x in r['sums'] if x['ymap'] == 'nilc-fid' and x['part'] == FILTERS[0])
    assert row['Y'] == pytest.approx(truth['y_prof'][FILTERS[0]][0, -6:].sum(), rel=1e-14)
    assert row['Tau'] == pytest.approx(0.1 * truth['tau_prof_uK'][FILTERS[0]][-6:].sum(), rel=1e-14)
    s = TJ.ratio_stats(X[:, :6].sum(axis=1), X[:, 18:24].sum(axis=1), row['Y'], row['Tau'], MEC2)
    assert row['err_b'] == s['err_b'] and row['err_c'] == s['err_c']
    # inner part = v2 minus hole1.96 per bin
    inner = next(x for x in r['sums'] if x['ymap'] == 'nilc-fid' and x['part'].startswith('inner_'))
    assert inner['Y'] == pytest.approx(row['Y'] - next(x for x in r['sums'] if x['ymap'] == 'nilc-fid'
                                                      and x['part'] == FILTERS[1])['Y'], rel=1e-12)
    assert {f['cov'] for f in r['fits']} == {'joint', 'nocross', 'own'}
    assert len(r['diff']) == 2 * 2


def test_different_centres_fail_the_check(tmp_path):
    cfg, _ = write_files(tmp_path, drop_tsz=(), drop_ksz=(), bad_centres=True)
    checks = []
    TJ.run_sample(cfg, 'S', checks, log=lambda *a: None)
    bad = [c for c in checks if c['status'] == 'FAIL']
    assert [c['check'] for c in bad] == ['ksz_centres_equal_tsz'] and bad[0]['item'] == FILTERS[1]


def test_dropped_patches_make_the_run_fail(tmp_path):
    cfg, _ = write_files(tmp_path)
    assert TJ.run(cfg, log=lambda *a: None) == 1
    assert os.path.isfile(os.path.join(str(tmp_path), 'teff_joint', 'checks.csv'))   # written, then non-zero exit


def test_changed_joint_file_fails_the_sha256_check(tmp_path):
    cfg, _ = write_files(tmp_path, drop_tsz=(), drop_ksz=())
    jpath = os.path.join(str(tmp_path), 'compare', 'joint_jk', 'S.npz')
    d = dict(np.load(jpath))
    d['meta'] = str(d['meta']) + ' '                     # the same content, another file
    np.savez(jpath, **d)
    checks = []
    TJ.run_sample(cfg, 'S', checks, log=lambda *a: None)
    bad = [c for c in checks if c['status'] == 'FAIL']
    assert {c['check'] for c in bad} == {'ksz_centres_file_sha256'} and len(bad) == 3


def test_writers_refuse_existing_files_and_tag(tmp_path):
    cfg, _ = write_files(tmp_path, drop_tsz=(), drop_ksz=())
    assert TJ.run(cfg, log=lambda *a: None) == 0
    paths = TJ.output_paths(cfg, '')
    for p in TJ.all_files(paths):
        assert os.path.isfile(p), p
    with pytest.raises(FileExistsError, match='choose another --tag'):
        TJ.run(cfg, log=lambda *a: None)
    assert TJ.run(cfg, tag='v2', log=lambda *a: None) == 0
    assert os.path.isfile(os.path.join(str(tmp_path), 'teff_joint', 'teff_sums_v2.csv'))
    with np.load(paths['samples']) as f:
        assert f['X_S_nilc-fid'].shape == (30, 36)
    # a failing check gives a non-zero exit status, after the outputs are written
    cfg['checks'] = {'mode_a_map': 'nilc-fid', 'mode_a': {'S': {FILTERS[0]: ['99.0', '0.1']}}}
    assert TJ.run(cfg, tag='bad', log=lambda *a: None) == 1
    assert os.path.isfile(os.path.join(str(tmp_path), 'teff_joint', 'checks_bad.csv'))
