"""Tests of desi/spec_Y3/tsz_ksz_ratio.py: the profile-likelihood fit of theta = y / tau (exact recovery without
noise, recovery and interval coverage with noise drawn from known covariances, open intervals when the
denominator is consistent with zero, the Hartlap scaling), and the kSZ -> tau conversion against a hand
calculation and against DESIxHSC-Lensing's ksz_from_delta_sigma (read only; skipped if that repo is absent).
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import importlib.util
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'desi', 'spec_Y3'))
import tsz_ksz_ratio as R  # noqa: E402

DESIXHSC_UTILS = '/global/u2/r/rhliu/projects/DESIxHSC-Lensing/src/utils.py'
CONFIG = os.path.join(os.path.dirname(__file__), '..', 'desi', 'spec_Y3', 'configs', 'tsz', 'ksz_ratio_phase1.yaml')


def _cov(p: int, scale: np.ndarray, rho: float = 0.4) -> np.ndarray:
    """A positive-definite covariance with correlation rho^|i-j| and the given errors."""
    i = np.arange(p)
    return scale[:, None] * rho ** np.abs(i[:, None] - i[None, :]) * scale[None, :]


def _setup(p=6, snr_tau=10., snr_y=12.):
    r = np.linspace(2.875, 6., p)
    t = np.exp(-r / 4.)
    Ct = _cov(p, 0.25 * t)
    Ct *= (t @ np.linalg.solve(Ct, t)) / snr_tau ** 2      # S/N of the true tau profile = snr_tau
    theta0 = 7.e-4
    y0 = theta0 * t
    Cy = _cov(p, 0.2 * np.abs(y0) + 0.05 * np.abs(y0).max(), rho=0.3)
    Cy *= (y0 @ np.linalg.solve(Cy, y0)) / snr_y ** 2
    return t, Ct, theta0, y0, Cy


def test_exact_recovery_without_noise():
    t, Ct, theta0, y0, Cy = _setup()
    r = R.fit_ratio(y0, Cy, t, Ct)
    assert r['theta'] == pytest.approx(theta0, rel=1e-8)
    assert r['chi2_min'] == pytest.approx(0., abs=1e-12)
    assert r['status_1'] == 'closed' and r['status_4'] == 'closed'
    assert r['lo_1'] < theta0 < r['hi_1'] and r['lo_4'] < r['lo_1'] and r['hi_4'] > r['hi_1']
    # the crossings sit exactly at chi2_min + Delta
    for d in ('1', '4'):
        for side in ('lo', 'hi'):
            assert R.chi2_theta(r[f'{side}_{d}'], y0, t, Cy, Ct) == pytest.approx(float(d), rel=1e-7)


def test_negative_ratio_recovered():
    t, Ct, theta0, y0, Cy = _setup()
    r = R.fit_ratio(-y0, Cy, t, Ct)
    assert r['theta'] == pytest.approx(-theta0, rel=1e-8)


def test_recovery_and_coverage_with_noise():
    t, Ct, theta0, y0, Cy = _setup(snr_tau=12., snr_y=15.)
    rng = np.random.default_rng(12345)
    Ly, Lt = np.linalg.cholesky(Cy), np.linalg.cholesky(Ct)
    n = 600
    th, in1, in4, pte = [], 0, 0, []
    for _ in range(n):
        y = y0 + Ly @ rng.standard_normal(len(t))
        tau = t + Lt @ rng.standard_normal(len(t))
        r = R.fit_ratio(y, Cy, tau, Ct, n_phi=801)
        th.append(r['theta'])
        in1 += r['lo_1'] <= theta0 <= r['hi_1']
        in4 += r['lo_4'] <= theta0 <= r['hi_4']
        pte.append(r['pte'])
    th = np.array(th)
    # unbiased to well within the scatter (the ratio estimator's bias is O(1/snr_tau^2))
    assert abs(np.median(th) / theta0 - 1) < 0.03
    # Delta chi2 = 1 and 4 coverage: 0.683 and 0.954 (binomial errors 0.019 and 0.0085 for n = 600)
    assert abs(in1 / n - 0.683) < 0.06
    assert abs(in4 / n - 0.954) < 0.03
    # chi2_min ~ chi2(p - 1): the PTE is roughly uniform
    assert 0.4 < np.mean(pte) < 0.6


def test_hartlap_divides_each_covariance():
    t, Ct, theta0, y0, Cy = _setup()
    rng = np.random.default_rng(1)
    y = y0 + np.linalg.cholesky(Cy) @ rng.standard_normal(len(t))
    tau = t + np.linalg.cholesky(Ct) @ rng.standard_normal(len(t))
    a = R.fit_ratio(y, Cy, tau, Ct, n_y=100, n_tau=10000)
    hy, ht = R.hartlap(100, len(t)), R.hartlap(10000, len(t))
    b = R.fit_ratio(y, Cy / hy, tau, Ct / ht)
    for k in ('theta', 'chi2_min', 'lo_1', 'hi_1', 'snr_y', 'snr_tau'):
        assert a[k] == pytest.approx(b[k], rel=1e-7)
    assert hy == pytest.approx((100 - 6 - 2) / 99.)
    with pytest.raises(ValueError):
        R.hartlap(8, 6)


def test_zero_cross_covariance_is_independent():
    t, Ct, theta0, y0, Cy = _setup()
    a = R.fit_ratio(1.1 * y0, Cy, t, Ct)
    b = R.fit_ratio(1.1 * y0, Cy, t, Ct, cov_yt=np.zeros((len(t), len(t))))
    assert a['theta'] == pytest.approx(b['theta'], rel=1e-9)
    assert b['cross_covariance'] and not a['cross_covariance']


def test_denominator_zero_gives_unbounded_fit():
    t, Ct, theta0, y0, Cy = _setup()
    r = R.fit_ratio(y0, Cy, np.zeros_like(t), Ct)
    assert r['best_fit_at_infinity'] and not np.isfinite(r['theta'])
    assert r['status_1'] == 'unbounded_best_fit'


def test_denominator_consistent_with_zero_opens_the_interval():
    # tau at S/N 1.5 with y = theta0 tau exactly: chi2_min = 0 and chi2(+-inf) = 2.25, so the Delta chi2 = 4
    # set reaches theta = +inf (open) while the Delta chi2 = 1 interval closes
    t, Ct, theta0, y0, Cy = _setup(snr_tau=1.5, snr_y=10.)
    r = R.fit_ratio(y0, Cy, t, Ct)
    assert r['theta'] == pytest.approx(theta0, rel=1e-6)
    assert r['chi2_inf'] == pytest.approx(1.5 ** 2, rel=1e-9)
    assert r['status_1'] == 'closed'
    assert r['status_4'].startswith('open_upper') and r['hi_4'] == np.inf and np.isfinite(r['lo_4'])
    assert '+disjoint' in r['status_4']   # theta -> -inf has chi2 = 2.25 < 4 too


def test_tau_conversion_hand_calculation():
    # 0.65 * 2.7255e6 uK = 1771575 uK; times 300 / 299792.458 = 1.000692286e-3: 1771.575 + 1.22644 = 1772.80144 uK
    f = R.tau_per_uK(0.65, 2.7255, 300., 299792.458)
    assert 1. / f == pytest.approx(0.65 * 2725500. * 300. / 299792.458, rel=1e-12)
    assert 1. / f == pytest.approx(1772.80144, rel=1e-7)
    tau, C = R.ksz_to_tau(np.array([0.0612]), np.array([[0.0083 ** 2]]), f)
    assert tau[0] == pytest.approx(3.4521e-5, rel=1e-4)
    assert np.sqrt(C[0, 0]) == pytest.approx(0.0083 * f, rel=1e-12)
    with pytest.raises(ValueError):
        R.tau_per_uK(0., 2.7255, 300., 299792.458)


def test_config_constants_match_astropy():
    import yaml
    from astropy import constants as const
    from astropy import units as u
    from astropy.cosmology import Planck18
    with open(CONFIG) as f:
        conv = yaml.safe_load(f)['conversion']
    assert conv['T_CMB_K'] == Planck18.Tcmb0.to_value(u.K)
    assert conv['c_km_s'] == const.c.to_value(u.km / u.s)
    assert conv['m_e_c2_keV'] == pytest.approx((const.m_e * const.c ** 2).to_value(u.keV), rel=1e-8)


@pytest.mark.skipif(not os.path.exists(DESIXHSC_UTILS), reason='DESIxHSC-Lensing not available')
def test_tau_conversion_matches_desixhsc():
    """ThumbStack's stack is +r_V T_CMB tau v_los / c; DESIxHSC's ksz_from_delta_sigma gives -T_CMB (v_los/c) tau
    for the tau of a surface density, so tau_per_uK(r_V) * (-r_V dT) must return that tau."""
    from astropy import units as u
    spec = importlib.util.spec_from_file_location('desixhsc_utils_readonly', DESIXHSC_UTILS)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    ds = np.array([3., 10., 30.]) * u.Msun / u.pc ** 2
    for r_V in (0.65, 0.64):
        dT, tau = mod.ksz_from_delta_sigma(ds, 0.5, return_tau=True, delta_sigma_is_comoving=True)
        assert np.all(dT < 0)
        f = R.tau_per_uK(r_V, 2.7255, 300., 299792.458)
        np.testing.assert_allclose(f * (-r_V * dT), tau, rtol=1e-12)


def test_cov_comparison():
    Cb = np.array([[4., 1.], [1., 1.]])
    Ca = np.array([[4.4, 1.2], [1.2, 1.]])
    c = R.cov_comparison(Ca, Cb)
    assert c['diag_max_rel'] == pytest.approx(0.1)
    assert c['offdiag_max_abs_over_sqrt_bii_bjj'] == pytest.approx(0.2 / 2.)
    assert c['offdiag_max_rel'] == pytest.approx(0.2)


def _write_stack(d, radii, prof, cov):
    os.makedirs(d, exist_ok=True)
    np.savetxt(os.path.join(d, 'DSigma_lensing_ksz_uniformweight_measured.txt'),
               np.column_stack([radii, prof, np.sqrt(np.diag(cov))]))
    np.savetxt(os.path.join(d, 'cov_DSigma_lensing_ksz_uniformweight_bootstrap.txt'), cov)


def test_zero_v_switch_end_to_end(tmp_path):
    """Synthetic catalogue whose selection has a mean vR different from the catalogue's: the subset_mean rows use the
    offline profile with the selection's mean removed and the 'production masscut' covariance; the catalogue_mean
    rows the 'selection run' as on disk; the full sample is one row."""
    import json
    import yaml
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'desi', 'spec_Y3', 'checks'))
    import tsz_ksz_joint_resampling as J
    rng = np.random.default_rng(5)
    n, nrap = 400, 3
    radii = np.array([3., 4., 5.])
    vR = 250. * rng.standard_normal(n) + 30.
    keep = np.arange(n) < 200
    vR[keep] += 40.                                        # the selection's mean differs from the catalogue's
    tau_true = np.array([3e-5, 2.5e-5, 2e-5])
    fm = 2.7255e6 * 0.65 * (-(vR[:, None] - vR.mean()) / 3e5) * tau_true + 0.05 * rng.standard_normal((n, nrap)) + 0.2
    fk = np.zeros((n, nrap))
    ksz_root, tsz_root = tmp_path / 'ksz', tmp_path / 'tsz'
    full = ksz_root / 'full' / 'CAT'
    os.makedirs(full)
    np.savetxt(full / 'DSigma_lensing_filtmap.txt', fm)
    np.savetxt(full / 'DSigma_lensing_filtmask.txt', fk)
    catalogue = tmp_path / 'catalog.txt'
    np.savetxt(catalogue, np.column_stack([np.zeros((n, 15)), vR]))
    st = os.stat(catalogue)
    sel_dir = tsz_root / 'sel' / 'CAT'
    os.makedirs(sel_dir)
    meta = {'catalogue_file': str(catalogue), 'catalogue_size': int(st.st_size), 'catalogue_mtime': float(st.st_mtime),
            'n_obj': n, 'sel_name': 'mstar-bin0of3'}
    np.savez(sel_dir / 'mstar-bin0of3.npz', keep=keep, meta=json.dumps(meta))
    m, prof, means = J.ksz_two_conventions(fm, fk, vR, keep)
    assert abs(means['subset_mean'] - means['catalogue_mean']) > 10.
    C = np.diag([1e-4, 2e-4, 3e-4])
    _write_stack(str(full), radii, J.ksz_estimator(fm[J.ksz_mask(fm, fk)], J.velocities(vR)[J.ksz_mask(fm, fk)]), C)
    _write_stack(str(ksz_root / 'masscut_mbin0of3' / 'CAT'), radii, prof['subset_mean'], 1.1 * C)
    _write_stack(str(ksz_root / 'run' / 'mstar-bin0of3' / 'CAT'), radii, prof['catalogue_mean'], 1.2 * C)
    # tSZ: y = theta tau for both selections
    for name, sel in (('full.npz', None), ('mstar-bin0of3.npz', 'mstar-bin0of3')):
        y = 8e-4 * tau_true
        cy = np.diag((0.1 * y) ** 2)
        tm = json.dumps({'n_patch': 100, 'n_boot': 1000, 'sel_a': None, 'sel_b': sel})
        if sel is None:
            np.savez(tsz_root / name, profile=y[None], cov_jk=cy, map_tags=np.array(['nilc-fid']), RApArcmin=radii,
                     meta=tm)
        else:
            np.savez(tsz_root / name, profile_b=y[None], cov_jk_joint=np.kron(np.eye(2), cy),
                     map_tags=np.array(['nilc-fid']), RApArcmin=radii, meta=tm)
    with open(CONFIG) as f:
        cfg = yaml.safe_load(f)
    cfg['output'].update(out_dir=str(tmp_path / 'out'), tag='t', figure_copy_dir=None)
    scfg = tmp_path / 'stack_sel.yaml'
    scfg.write_text(yaml.safe_dump({'paths': {'tsz_root': str(tsz_root),
                                              'selection_template': '{tsz_root}/sel/{cat_name}/{sel_name}.npz'},
                                    'data': {'positions': ['data'], 'field': 'full', 'filter_cut': 'x'}}))
    cfg['tsz'].update(root=str(tsz_root), full='{tsz_root}/full.npz', selection='{tsz_root}/{sel}.npz',
                      maps=['nilc-fid'], selection_stack_config=str(scfg))
    cfg['ksz'].update(root=str(ksz_root), full='{ksz_root}/full/{cat}/', selection='{ksz_root}/run/{sel}/{cat}/',
                      masscut='{ksz_root}/masscut_{mbin}/{cat}/', selection_file='{tsz_root}/sel/{cat}/{sel}.npz')
    cfg['samples'] = {'S': {'cat': 'CAT', 'sub': '', 'r_V': 0.65, 'catalogue': str(catalogue)}}
    cfg['selections'] = [None, 'mstar-bin0of3']
    cfg['ranges'] = [{'name': 'outer6', 'r_min': 2.875, 'r_max': 6.0, 'flag': ''}]
    cfg['_config_path'] = 'test'
    # a cross-covariance Cov(y_data, kSZ) [y uK] from the joint resampling, for the full sample
    cyk = 0.3 * np.sqrt(np.outer(np.diag(np.diag((0.1 * 8e-4 * tau_true) ** 2)), np.diag(C)))
    np.savez(tmp_path / 'joint.npz', cov_y_ksz=cyk, meta=json.dumps({'map': 'nilc-fid'}))
    cfg['cross_cov'] = [{'sample': 'S', 'selection': None, 'map': 'nilc-fid', 'path': str(tmp_path / 'joint.npz')}]
    res = R.run(cfg)
    rows = {(r['selection'], r['zero_v']): r for r in res['fits']}
    assert set(rows) == {('full', R.FULL_ZV), ('mstar-bin0of3', 'subset_mean'), ('mstar-bin0of3', 'catalogue_mean')}
    assert rows[('mstar-bin0of3', 'subset_mean')]['ksz_cov_source'] == 'production masscut'
    assert rows[('mstar-bin0of3', 'catalogue_mean')]['ksz_cov_source'] == 'selection run'
    f = R.tau_per_uK(0.65, 2.7255, 300., 299792.458)
    pr = {(r['selection'], r['zero_v']): r for r in res['profiles'] if r['R0'] == 3.}
    assert pr[('mstar-bin0of3', 'subset_mean')]['tau'] == pytest.approx(prof['subset_mean'][0] * f, rel=1e-6)
    assert pr[('mstar-bin0of3', 'catalogue_mean')]['tau'] == pytest.approx(prof['catalogue_mean'][0] * f, rel=1e-6)
    assert pr[('mstar-bin0of3', 'subset_mean')]['tau_err'] == pytest.approx(np.sqrt(1.1e-4) * f, rel=1e-6)
    with open(tmp_path / 'out' / 'ksz_ratio_t.json') as fh:
        chk = json.load(fh)['subset_mean_checks']['S/mstar-bin0of3']
    assert chk['offline_subset_mean_vs_production_masscut_max_abs_uK'] < 1e-12
    assert chk['offline_catalogue_mean_vs_selection_run_max_abs_uK'] < 1e-12
    assert chk['selection_run_cov_vs_production_masscut_cov']['diag_max_rel'] == pytest.approx(1.2 / 1.1 - 1.)
    # the cross-covariance enters as cov_y_ksz times the tau factor (known answer: the same fit by hand)
    full_row = rows[('full', R.FULL_ZV)]
    assert full_row['cross_cov'] is True
    y = 8e-4 * tau_true
    tau_full = f * np.loadtxt(full / 'DSigma_lensing_ksz_uniformweight_measured.txt')[:, 1]
    ref = R.fit_ratio(y, np.diag((0.1 * y) ** 2), tau_full, C * f ** 2, n_y=100, n_tau=10000, cov_yt=cyk * f)
    assert full_row['theta'] == pytest.approx(ref['theta'], rel=1e-9)
    # the reproduction checks are enforced: a production masscut profile that differs is refused
    _write_stack(str(ksz_root / 'masscut_mbin0of3' / 'CAT'), radii, prof['subset_mean'] * (1 + 1e-6), 1.1 * C)
    with pytest.raises(ValueError, match='does not reproduce the production'):
        R.run(cfg)
    _write_stack(str(ksz_root / 'masscut_mbin0of3' / 'CAT'), radii, prof['subset_mean'], 1.1 * C)
    _write_stack(str(ksz_root / 'run' / 'mstar-bin0of3' / 'CAT'), radii, prof['catalogue_mean'] * (1 + 1e-6), 1.2 * C)
    with pytest.raises(ValueError, match='does not reproduce the selection'):
        R.run(cfg)
    # the tSZ third must have used the kSZ's selection file
    _write_stack(str(ksz_root / 'run' / 'mstar-bin0of3' / 'CAT'), radii, prof['catalogue_mean'], 1.2 * C)
    scfg.write_text(yaml.safe_dump({'paths': {'tsz_root': str(tsz_root),
                                              'selection_template': '{tsz_root}/other/{cat_name}/{sel_name}.npz'},
                                    'data': {'positions': ['data'], 'field': 'full', 'filter_cut': 'x'}}))
    with pytest.raises(ValueError, match='the tSZ stack used'):
        R.run(cfg)


def test_minimum_at_edge():
    assert R.minimum_at_edge(0, 4001) and R.minimum_at_edge(2, 4001) and R.minimum_at_edge(3998, 4001)
    assert not R.minimum_at_edge(3, 4001) and not R.minimum_at_edge(2000, 4001) and not R.minimum_at_edge(3997, 4001)


def test_minimum_approached_at_infinity_is_unbounded():
    # chi2(theta) = (theta^2 + 1) / (1 + 2 theta^2) for y = (0, 1), tau = (1, 0), C_y = I, C_tau = 2 I: it falls
    # monotonically from 1 at theta = 0 towards chi2_inf = 1/2, so the minimum is at infinity, not at a finite theta
    r = R.fit_ratio(np.array([0., 1.]), np.eye(2), np.array([1., 0.]), 2. * np.eye(2))
    assert r['best_fit_at_infinity'] and not np.isfinite(r['theta'])
    assert r['chi2_min'] == pytest.approx(0.5, rel=1e-6)
    assert r['status_1'] == 'unbounded_best_fit'


def test_cross_covariance_coverage():
    """Correlated y and tau noise with a known joint covariance: with cov_yt the Delta chi2 = 1 interval covers the
    true theta at ~68%; the residual covariance of the fit is the exact Cov(y - theta tau)."""
    t, Ct, theta0, y0, Cy = _setup(snr_tau=12., snr_y=15.)
    p = len(t)
    Ly, Lt = np.linalg.cholesky(Cy), np.linalg.cholesky(Ct)
    Cyt = 0.6 * Ly @ Lt.T          # whitened y and tau noise correlated at 0.6: the joint covariance is positive definite
    J = np.block([[Cy, Cyt], [Cyt.T, Ct]])
    assert np.linalg.eigvalsh(J)[0] > 0
    L = np.linalg.cholesky(J)
    rng = np.random.default_rng(99)
    n, cover, cover_indep = 600, 0, 0
    for _ in range(n):
        e = L @ rng.standard_normal(2 * p)
        y, tau = y0 + e[:p], t + e[p:]
        r = R.fit_ratio(y, Cy, tau, Ct, cov_yt=Cyt, n_phi=801)
        cover += r['lo_1'] <= theta0 <= r['hi_1']
        ri = R.fit_ratio(y, Cy, tau, Ct, n_phi=801)
        cover_indep += ri['lo_1'] <= theta0 <= ri['hi_1']
    assert abs(cover / n - 0.683) < 0.06
    assert cover_indep / n > cover / n + 0.05   # ignoring a positive correlation overstates the error here
    # the chi2 is the quadratic form with the exact residual covariance
    r = R.fit_ratio(y, Cy, tau, Ct, cov_yt=Cyt)
    th = r['theta']
    d = y - th * tau
    Rm = Cy + th ** 2 * Ct - th * (Cyt + Cyt.T)
    assert r['chi2_min'] == pytest.approx(float(d @ np.linalg.solve(Rm, d)), rel=1e-8)
