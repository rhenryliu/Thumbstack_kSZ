"""Tests of desi/spec_Y3/tsz_ksz_ratio_sims.py: the simulation theta (exact for y = theta0 tau whatever the
covariances, equal to tsz_ksz_ratio.fit_ratio otherwise), its bootstrap summary against a hand computation, the
amplitude fits and the data/simulation errors, and end to end on synthetic data inputs (made with tsz_ksz_ratio.run,
as in tests/test_tsz_ksz_ratio.py) and synthetic simulation files of the fixed schema: amplitudes recovered and
data/simulation = A_y/A_tau, string-indexed lookups that survive permuted axes, a radii mismatch refused, the beam table
on a known pair, the data check against the data CSV, missing files skipped and the dry run. The lensing-calibrated
variants and the simulated kSZ estimator (configs/tsz/ksz_ratio_sims_lensfit.yaml) on synthetic new-schema files:
tau_ksz = tau gives identical rows, tau_ksz_v300 scales theta by 300/sigma_v for proportional profiles, the per-sample
variant map never crosses samples, the tau_ksz/tau table against a hand computation, the graceful skips, and the old
config giving byte-identical CSVs with this code and the committed one.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import copy
import datetime
import json
import os
import sys

import numpy as np
import pytest
import yaml

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, '..', 'desi', 'spec_Y3'))
sys.path.insert(0, os.path.join(HERE, '..', 'desi', 'spec_Y3', 'checks'))
import tsz_ksz_ratio as R  # noqa: E402
import tsz_ksz_ratio_sims as S  # noqa: E402

DATA_CONFIG = os.path.join(HERE, '..', 'desi', 'spec_Y3', 'configs', 'tsz', 'ksz_ratio_more_randoms.yaml')
SIMS_CONFIG = os.path.join(HERE, '..', 'desi', 'spec_Y3', 'configs', 'tsz', 'ksz_ratio_sims.yaml')
VARIANTS = ['sham', 'sham_thirds_scatter0.2', 'sham_scatter0.2']
BEAMS = ['beam1.6', 'nobeam']
SELS = ['full', 'mstar-bin0of3', 'mstar-bin1of3', 'mstar-bin2of3']


def _cov(p, scale, rho=0.4):
    i = np.arange(p)
    return scale[:, None] * rho ** np.abs(i[:, None] - i[None, :]) * scale[None, :]


def _random_covs(rng, p):
    A = rng.standard_normal((p, p))
    B = rng.standard_normal((p, p))
    return A @ A.T + p * np.eye(p), 1e-3 * (B @ B.T + p * np.eye(p))


##################################################################################
# Pure functions

def test_theta_exact_for_proportional_profiles():
    rng = np.random.default_rng(3)
    for p in (2, 3, 6, 9):
        for _ in range(5):
            Cy, Ct = _random_covs(rng, p)
            tau = np.abs(rng.standard_normal(p)) + 0.1
            theta0 = 10. ** rng.uniform(-4, -2)
            r = S.theta_estimator(theta0 * tau, tau, Cy, Ct)
            assert float(r['theta']) == pytest.approx(theta0, rel=1e-10)
            assert float(r['chi2_min']) == pytest.approx(0., abs=1e-20)
            assert not bool(r['at_infinity'])


def test_theta_equals_fit_ratio_on_noisy_profiles():
    rng = np.random.default_rng(11)
    p = 6
    t = np.exp(-np.linspace(2.875, 6., p) / 4.)
    Ct = _cov(p, 0.1 * t)
    Cy = _cov(p, 1e-4 * t + 2e-5, rho=0.3)
    ys = 7e-4 * t[:, None] + np.linalg.cholesky(Cy) @ rng.standard_normal((p, 20))
    ts = t[:, None] + np.linalg.cholesky(Ct) @ rng.standard_normal((p, 20))
    vec = S.theta_estimator(ys.T, ts.T, Cy, Ct)
    for k in range(20):
        ref = R.fit_ratio(ys[:, k], Cy, ts[:, k], Ct)
        assert vec['theta'][k] == pytest.approx(ref['theta'], rel=1e-7)
        assert vec['chi2_min'][k] == pytest.approx(ref['chi2_min'], rel=1e-9, abs=1e-12)
    # the coarse resample grid gives the same answer: it only brackets the minimum (infinity is decided on
    # fit_ratio's grid; see test_low_snr_infinity_independent_of_grid)
    coarse = S.theta_estimator(ys.T, ts.T, Cy, Ct, n_phi=801)
    np.testing.assert_allclose(coarse['theta'], vec['theta'], rtol=1e-10)


def test_theta_at_infinity_as_fit_ratio():
    # fit_ratio's case of a minimum approached at infinity, and a zero denominator
    r = S.theta_estimator(np.array([0., 1.]), np.array([1., 0.]), np.eye(2), 2. * np.eye(2))
    assert bool(r['at_infinity']) and not np.isfinite(r['theta'])
    assert float(r['chi2_min']) == pytest.approx(0.5, rel=1e-6)
    r = S.theta_estimator(np.array([1., 2.]), np.zeros(2), np.eye(2), np.eye(2))
    ref = R.fit_ratio(np.array([1., 2.]), np.eye(2), np.zeros(2), np.eye(2))
    assert bool(r['at_infinity']) and ref['best_fit_at_infinity'] and float(r['theta']) == ref['theta']


def test_bootstrap_summary_by_hand():
    rng = np.random.default_rng(7)
    p, nb = 4, 30
    t = np.linspace(1., 0.4, p)
    Cy, Ct = _cov(p, 1e-4 * t), _cov(p, 0.1 * t)
    yb = 6e-4 * t * (1 + 0.1 * rng.standard_normal((nb, p)))
    tb = t * (1 + 0.1 * rng.standard_normal((nb, p)))
    hy, ht = R.hartlap(100, p), R.hartlap(10000, p)
    got = S.boot_summary(S.theta_estimator(yb, tb, Cy / hy, Ct / ht, n_phi=801)['theta'])
    hand = np.array([R.fit_ratio(yb[k], Cy, tb[k], Ct, n_y=100, n_tau=10000)['theta'] for k in range(nb)])
    p16, p84 = np.percentile(hand, [16., 84.])
    assert got['p16'] == pytest.approx(p16, rel=1e-7)
    assert got['p84'] == pytest.approx(p84, rel=1e-7)
    assert got['std_finite'] == pytest.approx(np.std(hand, ddof=1), rel=1e-6)
    assert got['n_boot'] == nb and got['n_nonfinite'] == 0 and got['boot_flag'] == ''
    # +-inf resamples stay in the percentiles, beyond every finite value; the std is over the finite ones only
    s = S.boot_summary(np.array([1., 2., 3., np.inf]))
    assert s['n_nonfinite'] == 1 and s['frac_nonfinite'] == 0.25 and s['std_finite'] == pytest.approx(1.)
    assert s['p16'] == pytest.approx(1.48) and s['p84'] == np.inf      # h = 0.48 and 2.52 (numpy's linear rule)
    assert 'open' in s['boot_flag'] and 'non-finite resamples 0.25 > 0.02' in s['boot_flag']
    s = S.boot_summary(np.array([-np.inf] + [1.] * 99))
    assert s['p16'] == 1. and s['frac_nonfinite'] == 0.01 and s['boot_flag'] == ''
    assert S.boot_summary(np.array([-np.inf, 1., 2., 3.]))['p16'] == -np.inf


def test_percentile_with_inf_is_numpy_on_finite_values():
    rng = np.random.default_rng(2)
    for n in (2, 3, 10, 101, 1000):
        x = rng.standard_normal(n)
        for q in (0., 16., 50., 84., 100.):
            assert S.percentile_with_inf(x, q) == pytest.approx(np.percentile(x, q), rel=1e-14, abs=1e-15)


def test_low_snr_infinity_independent_of_grid():
    """Low tau S/N (true amplitude 0.1-0.3 of a 6-bin profile with unit errors, 2000 resamples; y at S/N 1 per bin):
    theta and at_infinity are the same on the resample grid (801) and fit_ratio's (4001), and equal to fit_ratio
    itself. The earlier rule (3 steps of whichever grid) called about three times as many of these resamples infinite
    on the 801-point grid as on fit_ratio's."""
    rng = np.random.default_rng(2026)
    p, n, theta0 = 6, 2000, 7e-4
    shape = np.linspace(1., 0.5, p)
    amp = rng.uniform(0.1, 0.3, n)
    t_true = amp[:, None] * shape
    tau = t_true + rng.standard_normal((n, p))            # unit errors: C_tau = I
    y = theta0 * (shape + rng.standard_normal((n, p)))    # y errors theta0: C_y = theta0^2 I
    Cy, Ct = theta0 ** 2 * np.eye(p), np.eye(p)
    a = S.theta_estimator(y, tau, Cy, Ct, n_phi=801)
    b = S.theta_estimator(y, tau, Cy, Ct, n_phi=R.N_PHI)
    np.testing.assert_array_equal(a['at_infinity'], b['at_infinity'])
    np.testing.assert_array_equal(a['i_fine'], b['i_fine'])
    fin = np.isfinite(b['theta'])
    np.testing.assert_array_equal(np.isfinite(a['theta']), fin)
    np.testing.assert_array_equal(a['theta'][~fin], b['theta'][~fin])
    np.testing.assert_allclose(a['theta'][fin], b['theta'][fin], rtol=1e-9)
    assert np.any(b['at_infinity'])
    # resamples whose minimum lies within 3 steps of the 801-point grid's ends but not of fit_ratio's: the earlier
    # rule called these infinite on the coarse grid
    band = (R.N_PHI - 1) // (801 - 1) * R.N_EDGE
    edge_coarse = ((b['i_fine'] < band) | (b['i_fine'] >= R.N_PHI - band)) & ~b['at_infinity']
    assert edge_coarse.sum() >= 5
    sa, sb = S.boot_summary(a['theta']), S.boot_summary(b['theta'])
    assert (sa['p16'], sa['p84'], sa['n_nonfinite']) == (sb['p16'], sb['p84'], sb['n_nonfinite'])
    for k in rng.choice(n, 150, replace=False):
        ref = R.fit_ratio(y[k], Cy, tau[k], Ct)
        assert bool(a['at_infinity'][k]) == ref['best_fit_at_infinity'], k
        if ref['best_fit_at_infinity']:
            assert a['theta'][k] == ref['theta'], k
        else:
            assert a['theta'][k] == pytest.approx(ref['theta'], rel=1e-6), k


def test_amplitude_fit():
    m = np.array([3., 2., 1.])
    C = _cov(3, np.array([0.3, 0.2, 0.2]))
    a = S.amplitude_fit(1.3 * m, m, C)
    assert a['A'] == pytest.approx(1.3, rel=1e-12) and a['chi2_min'] == pytest.approx(0., abs=1e-20)
    assert a['A_err'] == pytest.approx(1. / np.sqrt(m @ np.linalg.solve(C, m)), rel=1e-12)
    assert a['chi2_A1'] == pytest.approx(0.09 * m @ np.linalg.solve(C, m), rel=1e-10) and a['dof'] == 2


def test_ratio_errors_by_hand():
    r = S.ratio_errors(2., 1.5, 3., 'closed', 1., 0.8, 1.25)
    assert r['data_over_sim'] == 2.
    assert (r['err_data_lo'], r['err_data_hi']) == pytest.approx((0.5, 1.))
    assert (r['err_sim_lo'], r['err_sim_hi']) == pytest.approx((2. - 2. / 1.25, 2. / 0.8 - 2.))
    assert r['err_lo'] == pytest.approx(np.hypot(0.5, 0.4)) and r['err_hi'] == pytest.approx(np.hypot(1., 0.5))
    assert r['nsigma_from_1'] == pytest.approx(1. / np.hypot(0.5, 0.4)) and r['ratio_flag'] == ''
    o = S.ratio_errors(2., 1.5, np.inf, 'open_upper', 1., 0.8, 1.25)
    assert np.isnan(o['err_hi']) and 'open_upper' in o['ratio_flag'] and o['err_data_hi'] == np.inf
    z = S.ratio_errors(2., 1.5, 3., 'closed', 1., -0.1, 1.25)
    assert np.isnan(z['err_lo']) and 'includes zero' in z['ratio_flag']
    # a simulation theta outside its bootstrap interval never gives a combined error (no negative half-width)
    for p16, p84 in ((1.1, 1.3), (0.7, 0.9)):
        w = S.ratio_errors(2., 1.5, 3., 'closed', 1., p16, p84)
        assert np.isnan(w['err_lo']) and np.isnan(w['err_hi']) and np.isnan(w['nsigma_from_1'])
        assert 'outside its bootstrap interval' in w['ratio_flag']
    o = S.ratio_errors(2., 1.5, 3., 'closed', 1., 0.8, np.inf)
    assert np.isnan(o['err_hi']) and 'open' in o['ratio_flag']


def test_shared_target_lines():
    cfg = {'sims': {'shared_target_notes': {'LRG_z34': 'z = 1.0'}}}
    txt = S.shared_lines(cfg, {'LRG_z1': ['LRG_z1'], 'LRG_z34': ['LRG_z3', 'LRG_z4']})
    assert txt == ("Shared simulation target LRG_z34 (LRG_z3, LRG_z4): their stellar-mass thirds are different cuts "
                   "compared with one simulation third, and the full samples are each compared with the same haloes "
                   "(z = 1.0).\n")


def test_figure_copy_dir_auto():
    out = {'figure_copy_dir': 'auto', 'figure_copy_root': '/x/figures'}
    assert S.figure_copy_dir(out, datetime.date(2026, 11, 20)) == '/x/figures/2026-11/11-20'
    assert S.figure_copy_dir({'figure_copy_dir': None}) is None


def test_sims_config_names_data_ranges_and_constants():
    with open(SIMS_CONFIG) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = SIMS_CONFIG
    dcfg, zv = S.data_config(cfg)
    assert zv == 'subset_mean' and dcfg['ksz']['zero_v'] == ['subset_mean']
    assert [g['name'] for g in S.selected_ranges(cfg, dcfg)] == ['outer6', 'broad_inner', 'broad_outer']
    assert set(cfg['sims']['sample_target']) == set(dcfg['samples'])
    assert cfg['sims']['sample_target']['LRG_z3'] == cfg['sims']['sample_target']['LRG_z4'] == 'LRG_z34'


##################################################################################
# End to end on synthetic inputs

RADII = np.array([3., 4., 5.])


def _write_stack(d, radii, prof, cov):
    os.makedirs(d, exist_ok=True)
    np.savetxt(os.path.join(d, 'DSigma_lensing_ksz_uniformweight_measured.txt'),
               np.column_stack([radii, prof, np.sqrt(np.diag(cov))]))
    np.savetxt(os.path.join(d, 'cov_DSigma_lensing_ksz_uniformweight_bootstrap.txt'), cov)


def _build_data(tmp_path, theta_d=8e-4, samples=('S',)):
    """Data inputs as tests/test_tsz_ksz_ratio.py, one sample 'S' (full + mstar-bin0of3); the full sample's y is
    exactly theta_d times its tau. Writes the data CSV/JSON with tsz_ksz_ratio.run and returns the data config path
    and the full sample's tau and y. Several sample names (samples) share the same inputs."""
    import tsz_ksz_joint_resampling as J
    rng = np.random.default_rng(5)
    n, nrap = 400, 3
    vR = 250. * rng.standard_normal(n) + 30.
    keep = np.arange(n) < 200
    vR[keep] += 40.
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
    m, prof, _ = J.ksz_two_conventions(fm, fk, vR, keep)
    C = np.diag([1e-4, 2e-4, 3e-4])
    _write_stack(str(full), RADII, J.ksz_estimator(fm[J.ksz_mask(fm, fk)], J.velocities(vR)[J.ksz_mask(fm, fk)]), C)
    _write_stack(str(ksz_root / 'masscut_mbin0of3' / 'CAT'), RADII, prof['subset_mean'], 1.1 * C)
    _write_stack(str(ksz_root / 'run' / 'mstar-bin0of3' / 'CAT'), RADII, prof['catalogue_mean'], 1.2 * C)
    f = R.tau_per_uK(0.65, 2.7255, 300., 299792.458)
    tau_full = f * np.loadtxt(full / 'DSigma_lensing_ksz_uniformweight_measured.txt')[:, 1]
    y_full = theta_d * tau_full
    tm = lambda sel: json.dumps({'n_patch': 100, 'n_boot': 1000, 'sel_a': None, 'sel_b': sel})  # noqa: E731
    cy = _cov(3, 0.1 * np.abs(y_full), rho=0.3)
    np.savez(tsz_root / 'full.npz', profile=y_full[None], cov_jk=cy, map_tags=np.array(['nilc-fid']), RApArcmin=RADII,
             meta=tm(None))
    y3 = 6e-4 * f * prof['subset_mean']
    np.savez(tsz_root / 'mstar-bin0of3.npz', profile_b=y3[None], cov_jk_joint=np.kron(np.eye(2), np.diag((0.1 * y3) ** 2)),
             map_tags=np.array(['nilc-fid']), RApArcmin=RADII, meta=tm('mstar-bin0of3'))
    with open(DATA_CONFIG) as fh:
        dcfg = yaml.safe_load(fh)
    dcfg['output'].update(out_dir=str(tmp_path / 'out'), tag='t', figure_copy_dir=None)
    scfg = tmp_path / 'stack_sel.yaml'
    scfg.write_text(yaml.safe_dump({'paths': {'tsz_root': str(tsz_root),
                                              'selection_template': '{tsz_root}/sel/{cat_name}/{sel_name}.npz'},
                                    'data': {'positions': ['data'], 'field': 'full', 'filter_cut': 'x'}}))
    dcfg['tsz'].update(root=str(tsz_root), full='{tsz_root}/full.npz', selection='{tsz_root}/{sel}.npz',
                       maps=['nilc-fid'], selection_stack_config=str(scfg))
    dcfg['ksz'].update(root=str(ksz_root), full='{ksz_root}/full/{cat}/', selection='{ksz_root}/run/{sel}/{cat}/',
                       masscut='{ksz_root}/masscut_{mbin}/{cat}/', selection_file='{tsz_root}/sel/{cat}/{sel}.npz')
    dcfg['samples'] = {s: {'cat': 'CAT', 'sub': '', 'r_V': 0.65, 'catalogue': str(catalogue)} for s in samples}
    dcfg['selections'] = [None, 'mstar-bin0of3']
    dcfg['ranges'] = [{'name': 'outer6', 'r_min': 2.875, 'r_max': 6.0, 'flag': ''},
                      {'name': 'broad_inner', 'r_min': 2.875, 'r_max': 4.125, 'flag': ''}]
    dcfg['cross_cov'] = []
    path = tmp_path / 'data.yaml'
    path.write_text(yaml.safe_dump(dcfg))
    dcfg['_config_path'] = str(path)
    R.run(dcfg)
    return str(path), tau_full, y_full, cy, C * f ** 2


def _sim_arrays(prof, nboot=25, seed=0, beam_factors=(0.8, 0.9)):
    """Arrays of the schema in canonical order; prof[sel] = (y, tau) at beam1.6, nobeam = beam1.6 / beam_factors."""
    rng = np.random.default_rng(seed)
    nv, nb, ns, nR = len(VARIANTS), len(BEAMS), len(SELS), len(RADII)
    y, tau = np.zeros((nv, nb, ns, nR)), np.zeros((nv, nb, ns, nR))
    yb, tb = np.zeros((nv, nb, ns, nboot, nR)), np.zeros((nv, nb, ns, nboot, nR))
    for iv in range(nv):
        for js, s in enumerate(SELS):
            y0, t0 = prof.get(s, (np.array([4e-8, 3e-8, 2e-8]), np.array([5e-5, 4e-5, 3e-5])))
            y0, t0 = y0 * (1 + 0.1 * iv), t0 * (1 + 0.05 * iv)
            ry = 1 + 0.05 * rng.standard_normal((nboot, nR))
            rt = 1 + 0.05 * rng.standard_normal((nboot, nR))
            for ib, fy, ft in ((0, 1., 1.), (1, beam_factors[0], beam_factors[1])):
                y[iv, ib, js], tau[iv, ib, js] = y0 / fy, t0 / ft
                yb[iv, ib, js], tb[iv, ib, js] = y0 * ry / fy, t0 * rt / ft
    masses = {'n_halo': np.arange(nv * ns).reshape(nv, ns) + 100., 'mean_log10_mstar': np.full((nv, ns), 11.2),
              'mean_log10_mparent': np.full((nv, ns), 13.1), 'log10_mean_mparent': np.full((nv, ns), 13.4)}
    return dict(R_arcmin=RADII.copy(), variants=np.array(VARIANTS), beams=np.array(BEAMS), selections=np.array(SELS),
                y=y, tau=tau, y_boot=yb, tau_boot=tb, **masses)


def _permute(a, pv, pb, ps):
    """The same content with the variants, beams and selections axes (and names) permuted."""
    out = dict(a)
    out['variants'], out['beams'], out['selections'] = a['variants'][pv], a['beams'][pb], a['selections'][ps]
    for k in ('y', 'tau', 'y_boot', 'tau_boot'):
        out[k] = a[k][pv][:, pb][:, :, ps]
    for k in S.SIM_MASSES:
        out[k] = a[k][pv][:, ps]
    return out


def _write_sim(root, target, label, arrays, side=None, stacks='stacks'):
    d = os.path.join(root, 'sims', stacks, target)
    os.makedirs(d, exist_ok=True)
    np.savez(os.path.join(d, label + '.npz'), **arrays)
    with open(os.path.join(d, label + '.json'), 'w') as f:
        json.dump(side or {'boot_seed': 1}, f)


def _sims_cfg(tmp_path, data_cfg, labels):
    with open(SIMS_CONFIG) as f:
        cfg = yaml.safe_load(f)
    cfg['output'].update(out_dir=str(tmp_path / 'simout'), tag='t', figure_copy_dir=str(tmp_path / 'copies'))
    cfg['data']['config'] = data_cfg
    cfg['ranges'] = ['outer6', 'broad_inner']
    cfg['sims'].update(root=str(tmp_path / 'tsz' / 'sims' / 'stacks'), sample_target={'S': 'T'}, labels={'T': labels},
                       boot_n_phi=801)
    cfg['_config_path'] = 'test'
    return cfg


def test_end_to_end(tmp_path):
    A_y, A_t, theta_d = 1.25, 0.8, 8e-4
    data_cfg, tau_d, y_d, Cy, Ct = _build_data(tmp_path, theta_d)
    base = _sim_arrays({'full': (y_d / A_y, tau_d / A_t)})
    root = str(tmp_path / 'tsz')
    _write_sim(root, 'T', 'A', base)
    _write_sim(root, 'T', 'P', _permute(base, [2, 0, 1], [1, 0], [3, 1, 0, 2]))
    _write_sim(root, 'T', 'B', _sim_arrays({'full': (y_d / A_y, tau_d / A_t)}, beam_factors=(0.7, 0.9)))
    cfg = _sims_cfg(tmp_path, data_cfg, ['A', 'P', 'B', 'MISSING'])
    res = S.run(cfg)
    assert any('T/MISSING' in n and 'missing, skipped' in n for n in res['notes'])
    # the data check: every data fit equals the data CSV
    assert len(res['data_check']) == 4 and all(r['agree'] and r['inputs_match_data_json'] for r in res['data_check'])
    cmp = {(r['sim'], r['selection'], r['variant'], r['range']): r for r in res['comparison']}
    # amplitudes recovered and data/sim = A_y / A_tau (the simulation's profiles are proportional, variant sham)
    for rg in ('outer6', 'broad_inner'):
        r = cmp[('A', 'full', 'sham', rg)]
        assert r['theta_data'] == pytest.approx(theta_d, rel=1e-10)
        assert r['theta_sim'] == pytest.approx(theta_d * A_t / A_y, rel=1e-10)
        assert r['A_y'] == pytest.approx(A_y, rel=1e-10) and r['A_tau'] == pytest.approx(A_t, rel=1e-10)
        assert r['chi2_y'] == pytest.approx(0., abs=1e-12) and r['chi2_tau'] == pytest.approx(0., abs=1e-12)
        assert r['data_over_sim'] == pytest.approx(A_y / A_t, rel=1e-10)
        assert r['A_y_over_A_tau'] == pytest.approx(A_y / A_t, rel=1e-10)
        assert r['kT_sim_keV'] == pytest.approx(r['theta_sim'] * 510.99895, rel=1e-12)
        assert r['interval_d1'] == 'closed' and r['ratio_flag'] == ''
        ib = np.where((RADII >= 2.875) & (RADII <= (6. if rg == 'outer6' else 4.125)))[0]
        hy = R.hartlap(100, len(ib))
        assert r['A_y_err_data'] == pytest.approx(1. / np.sqrt((y_d[ib] / A_y) @ np.linalg.solve(Cy[np.ix_(ib, ib)] / hy,
                                                                                            y_d[ib] / A_y)), rel=1e-9)
    # the thirds use the primary convention
    dkey = next(k for k in res['data_check'] if k['selection'] == 'mstar-bin0of3' and k['range'] == 'outer6')
    assert dkey['zero_v'] == 'subset_mean'
    # string-indexed: the permuted file gives the same numbers as the canonical one
    for (sim, sel, v, rg), rr in cmp.items():
        if sim != 'A':
            continue
        pp = cmp[('P', sel, v, rg)]
        for k, val in rr.items():
            if k in ('sim', 'sim_file'):
                continue
            if isinstance(val, float) and np.isnan(val):
                assert np.isnan(pp[k])
            else:
                assert pp[k] == val, k
    # the beam table on a known pair: nobeam = beam / (0.8, 0.9) for A and P, (0.7, 0.9) for B
    beam = {(b['sim'], b['selection'], b['variant'], b['range']): b for b in res['beam']}
    b = beam[('A', 'full', 'sham', 'outer6')]
    assert b['theta_beam_factor'] == pytest.approx(0.8 / 0.9, rel=1e-10)
    assert b['y_amp_beam_over_nobeam'] == pytest.approx(0.8, rel=1e-12)
    assert b['tau_amp_beam_over_nobeam'] == pytest.approx(0.9, rel=1e-12)
    assert b['y_sum_beam_over_nobeam'] == pytest.approx(0.8, rel=1e-12)
    assert beam[('B', 'full', 'sham', 'outer6')]['theta_beam_factor'] == pytest.approx(0.7 / 0.9, rel=1e-10)
    sp = next(s for s in res['beam_spread'] if s['selection'] == 'full' and s['variant'] == 'sham'
              and s['range'] == 'outer6')
    F = np.array([0.8, 0.8, 0.7]) / 0.9
    assert sp['n_sims'] == 3 and sp['theta_beam_factor_mean'] == pytest.approx(F.mean(), rel=1e-10)
    assert sp['theta_beam_factor_std_across_sims'] == pytest.approx(np.std(F, ddof=1), rel=1e-8)
    # mass table by name
    ms = next(m for m in res['mass'] if m['sim'] == 'P' and m['variant'] == 'sham_scatter0.2'
              and m['selection'] == 'mstar-bin0of3')
    assert ms['n_halo'] == int(base['n_halo'][2, 1])
    # outputs and records
    js = json.load(open(tmp_path / 'simout' / 'ksz_ratio_sims_t.json'))
    assert js['sims']['T/A']['resample_keys_in_sidecar'] == {'boot_seed': 1}
    assert js['sims']['T/A']['record']['size'] > 0 and js['data_csv']['size'] > 0
    assert os.path.exists(tmp_path / 'copies' / 'ksz_ratio_sims_t_teff.png')
    for name in ('comparison', 'sim_theta', 'beam', 'beam_spread', 'mass', 'sim_profiles', 'data_check'):
        assert os.path.exists(tmp_path / 'simout' / f'ksz_ratio_sims_t_{name}.csv')
    d_rows = S.read_csv_rows(str(tmp_path / 'simout' / 'ksz_ratio_sims_t_sim_theta.csv'))
    assert len(d_rows) == len(res['sim_theta']) and {x['beam'] for x in d_rows} == set(BEAMS)


def test_bootstrap_columns_end_to_end(tmp_path):
    data_cfg, tau_d, y_d, Cy, Ct = _build_data(tmp_path)
    base = _sim_arrays({}, nboot=12)
    _write_sim(str(tmp_path / 'tsz'), 'T', 'A', base)
    res = S.run(_sims_cfg(tmp_path, data_cfg, ['A']))
    r = next(x for x in res['comparison'] if x['selection'] == 'full' and x['variant'] == 'sham_scatter0.2'
             and x['range'] == 'outer6')
    yb, tb = base['y_boot'][2, 0, 0], base['tau_boot'][2, 0, 0]
    hand = np.array([R.fit_ratio(yb[k], Cy, tb[k], Ct, n_y=100, n_tau=10000)['theta'] for k in range(12)])
    assert r['theta_sim_p16'] == pytest.approx(np.percentile(hand, 16.), rel=1e-7)
    assert r['theta_sim_p84'] == pytest.approx(np.percentile(hand, 84.), rel=1e-7)
    assert r['theta_sim_std_finite'] == pytest.approx(np.std(hand, ddof=1), rel=1e-6)
    assert r['theta_sim'] == pytest.approx(R.fit_ratio(base['y'][2, 0, 0], Cy, base['tau'][2, 0, 0], Ct, n_y=100,
                                                       n_tau=10000)['theta'], rel=1e-7)
    # the amplitudes' simulation error: the same fit, data weights, on each simulation resample
    Cy_h, Ct_h = Cy / R.hartlap(100, 3), Ct / R.hartlap(10000, 3)
    ay = np.array([S.amplitude_fit(y_d, yb[k], Cy_h)['A'] for k in range(12)])
    at = np.array([S.amplitude_fit(tau_d, tb[k], Ct_h)['A'] for k in range(12)])
    assert r['A_y_err_sim'] == pytest.approx(np.std(ay, ddof=1), rel=1e-10)
    assert r['A_tau_err_sim'] == pytest.approx(np.std(at, ddof=1), rel=1e-10)
    assert r['A_y_err'] == pytest.approx(np.hypot(r['A_y_err_data'], r['A_y_err_sim']), rel=1e-12)
    assert r['A_y_over_A_tau_err_sim'] == pytest.approx(np.std(ay / at, ddof=1), rel=1e-10)
    assert r['A_y_over_A_tau_err'] == pytest.approx(np.hypot(r['A_y_over_A_tau_err_data'],
                                                             r['A_y_over_A_tau_err_sim']), rel=1e-12)
    assert r['sim_target_shared_by'] == '' and r['boot_flag'] == '' and r['frac_boot_nonfinite'] == 0.


def test_missing_input_with_data_csv_rows_fails(tmp_path):
    """An input the data script fitted (its rows are in the data CSV) that is now missing stops the run."""
    data_cfg, *_ = _build_data(tmp_path)
    with open(data_cfg) as f:
        dcfg = yaml.safe_load(f)
    dcfg['tsz']['selection'] = '{tsz_root}/gone_{sel}.npz'
    with open(data_cfg, 'w') as f:
        yaml.safe_dump(dcfg, f)
    with pytest.raises(ValueError, match='input missing, but the data CSV has rows'):
        S.run(_sims_cfg(tmp_path, data_cfg, []), data_check=True)


def test_radii_mismatch_fails(tmp_path):
    data_cfg, *_ = _build_data(tmp_path)
    a = _sim_arrays({})
    a['R_arcmin'] = RADII * 1.01
    _write_sim(str(tmp_path / 'tsz'), 'T', 'A', a)
    with pytest.raises(ValueError, match='R_arcmin'):
        S.run(_sims_cfg(tmp_path, data_cfg, ['A']))


def test_bad_schema_fails(tmp_path):
    data_cfg, *_ = _build_data(tmp_path)
    a = _sim_arrays({})
    a['tau_boot'] = a['tau_boot'][:, :, :, :-1]
    _write_sim(str(tmp_path / 'tsz'), 'T', 'A', a)
    with pytest.raises(ValueError, match='tau_boot has shape'):
        S.run(_sims_cfg(tmp_path, data_cfg, ['A']))


def test_data_csv_disagreement_fails(tmp_path):
    data_cfg, *_ = _build_data(tmp_path)
    csv_path = tmp_path / 'out' / 'ksz_ratio_t.csv'
    lines = csv_path.read_text().splitlines(keepends=True)
    i = next(k for k, ln in enumerate(lines) if ln.startswith('S,CAT,full,'))
    cols = lines[i].split(',')
    head = next(ln for ln in lines if ln.startswith('sample,')).strip().split(',')
    j = head.index('theta')
    cols[j] = f"{float(cols[j]) * 1.001:.6g}"
    lines[i] = ','.join(cols)
    csv_path.write_text(''.join(lines))
    with pytest.raises(ValueError, match='differs from the data CSV'):
        S.run(_sims_cfg(tmp_path, data_cfg, []), data_check=True)


def test_dry_run_reads_nothing(tmp_path, capsys):
    data_cfg, *_ = _build_data(tmp_path)
    d = tmp_path / 'tsz' / 'sims' / 'stacks' / 'T'
    cfg = _sims_cfg(tmp_path, data_cfg, ['A'])
    res = S.run(cfg, dry_run=True)
    assert res['plan']['sims'] == [{'target': 'T', 'sim': 'A', 'path': str(d / 'A.npz'), 'exists': False}]
    assert not os.path.exists(tmp_path / 'simout')
    _write_sim(str(tmp_path / 'tsz'), 'T', 'other', _sim_arrays({}))
    res = S.run(cfg, dry_run=True)
    assert res['plan']['unlisted_sims'] == [{'target': 'T', 'path': str(d / 'other.npz')}]
    assert 'not listed in the config' in capsys.readouterr().out


def test_sim_get_by_name():
    a = _sim_arrays({})
    p = _permute(a, [1, 2, 0], [1, 0], [2, 3, 0, 1])
    sa = {'idx': {k: {str(n): i for i, n in enumerate(a[k])} for k in S.SIM_STRINGS}, 'arrays': a}
    sp = {'idx': {k: {str(n): i for i, n in enumerate(p[k])} for k in S.SIM_STRINGS}, 'arrays': p}
    for v in VARIANTS:
        for s in SELS:
            assert S.sim_get(sa, 'n_halo', v, sel=s) == S.sim_get(sp, 'n_halo', v, sel=s)
            for bm in BEAMS:
                np.testing.assert_array_equal(S.sim_get(sa, 'tau_boot', v, bm, s), S.sim_get(sp, 'tau_boot', v, bm, s))


##################################################################################
# The lensing-calibrated variants and the simulated kSZ estimator (configs/tsz/ksz_ratio_sims_lensfit.yaml)

LENSFIT_CONFIG = os.path.join(HERE, '..', 'desi', 'spec_Y3', 'configs', 'tsz', 'ksz_ratio_sims_lensfit.yaml')
COMMITTED = '4e4703ae01c8a7e7d04a08eda4dddc80bc878d46'   # the last commit of tsz_ksz_ratio_sims.py before the kSZ tau
COMMITTED_LENSFIT = '9950437fb271ae79830b57f097d80a83e788cbca'   # the code of the lensfit config's run, before generic
OLD_CSVS = ('comparison', 'sim_theta', 'beam', 'beam_spread', 'mass', 'sim_profiles', 'data_check')
SIGMA_V = 250.


def _with_ksz(a, variants, ksz_bin=(1., 1., 1.), boot_factor=None, sigma=SIGMA_V):
    """New-schema arrays: the variants renamed, tau_ksz = tau * ksz_bin (per bin) and tau_ksz_boot = tau_boot * ksz_bin
    (times boot_factor per resample), the velocities."""
    out = dict(a)
    out['variants'] = np.array(variants)
    f = np.asarray(ksz_bin, float)
    out['tau_ksz'] = a['tau'] * f
    g = np.ones(a['tau_boot'].shape[3]) if boot_factor is None else np.asarray(boot_factor, float)
    out['tau_ksz_boot'] = a['tau_boot'] * f * g[:, None]
    nv, ns = a['n_halo'].shape
    out['sigma_v_los'] = np.full((nv, ns), sigma)
    out['mean_v_los'] = np.full((nv, ns), 12.)
    out['sigma_v_axes'] = np.stack([np.full((nv, ns), sigma), np.full((nv, ns), 1.1 * sigma),
                                    np.full((nv, ns), 0.9 * sigma)], axis=-1)
    return out


def _lensfit_cfg(tmp_path, data_cfg, labels, sample_variants, tau_sources=('tau', 'tau_ksz', 'tau_ksz_v300'),
                 calibrated=None):
    with open(LENSFIT_CONFIG) as f:
        cfg = yaml.safe_load(f)
    cfg['output'].update(out_dir=str(tmp_path / 'simout'), tag='t', figure_copy_dir=None)
    cfg['data']['config'] = data_cfg
    cfg['ranges'] = ['outer6', 'broad_inner']
    cfg['sims'].update(root=str(tmp_path / 'tsz' / 'sims' / 'stacks_lensfit'), labels={'T': labels},
                       sample_target={s: 'T' for s in sample_variants}, sample_variants=sample_variants,
                       tau_sources=list(tau_sources), boot_n_phi=801)
    # the second variant of each list tied to the primary fit, a third (if any) to the comoving one
    cfg['lensfit']['variants'] = calibrated or {
        s: [{'variant': v[1], 'fit': 'primary'}] + ([{'variant': v[2], 'fit': 'comoving_matched'}] if len(v) > 2
                                                    else [])
        for s, v in sample_variants.items()}
    cfg['figures']['teff_tau_sources'] = list(tau_sources)
    cfg['_config_path'] = 'test'
    return cfg


def _write_lensfit(tmp_path, sample, label, rec):
    d = tmp_path / 'tsz' / 'sims' / 'lensfit' / sample
    os.makedirs(d, exist_ok=True)
    (d / f'{label}.json').write_text(json.dumps(rec))


def _fit_entry(n_best, calibrated, flags, n_select, n_stacked):
    """One entry of the record's `fits` (the names inside fits.*: n_lo/n_hi, chi2_actual, reasons, n_select,
    n_stacked, as fit_sham_density_lensing.py writes them)."""
    return {'n_best': n_best, 'n_lo': 0.9 * n_best, 'n_hi': 1.1 * n_best, 'chi2_best': 6.9, 'chi2_actual': 7.5,
            'dof': 5, 'pte': 0.19, 'calibrated': calibrated, 'reasons': list(flags), 'n_select': n_select,
            'n_stacked': n_stacked, 'log10_mean_mparent': 13.6, 'mean_log10_mparent': 13.3,
            'mean_log10_mstar': 11.2}


def _producer_record(calibrated=True, flags=(), comoving_calibrated=True, comoving_flags=()):
    """A lensing-fit record with the keys SimulationStacker-tsz scripts/tsz/fit_sham_density_lensing.py writes: the
    primary at the top level and in fits.primary, the comoving fit in fits.comoving_matched."""
    return {'sample': 'S', 'sim_label': 'A', 'n_best': 4.2e-4, 'n_interval': [3.9e-4, 4.6e-4], 'chi2': 7.5,
            'dof': 5, 'pte': 0.19, 'calibrated': calibrated, 'flags': list(flags), 'n_haloes': 1234,
            'n_haloes_stacked': 1000, 'log10_mean_mparent': 13.6, 'mean_log10_mparent': 13.3,
            'fits': {'primary': _fit_entry(4.2e-4, calibrated, flags, 1234, 1000),
                     'comoving_matched': _fit_entry(3.1e-4, comoving_calibrated, comoving_flags, 911, 900)},
            'A_sigma': {'primary': {'A': 0.93, 'A_err': 0.05, 'chi2': 4.1, 'dof': 5, 'pte': 0.5, 'chi2_A1': 5.},
                        'all_bins': {'A': 0.95, 'A_err': 0.04}, 'n': 5e-4},
            'thirds': {'bins': [{'primary': {'A': 0.9}}]}}


def _empty_variant(a, name):
    """The stacker's skipped variant: the name kept, n_halo 0, every array of it NaN (tau_ksz, sigma_v_los too)."""
    out = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in a.items()}
    iv = list(out['variants']).index(name)
    out['n_halo'][iv] = 0
    for k in ('y', 'tau', 'y_boot', 'tau_boot', 'tau_ksz', 'tau_ksz_boot', 'mean_log10_mstar', 'mean_log10_mparent',
              'log10_mean_mparent', 'sigma_v_los', 'mean_v_los', 'sigma_v_axes'):
        if k in out:
            out[k][iv] = np.nan
    return out


def _key(r, drop=('tau_source',)):
    return tuple((k, r[k]) for k in ('sample', 'selection', 'map', 'range', 'sim', 'variant', 'beam') if k in r)


def _same(a, b, skip=('tau_source',)):
    for k, v in a.items():
        if k in skip:
            continue
        if isinstance(v, float) and np.isnan(v):
            assert np.isnan(b[k]), k
        else:
            assert b[k] == v, k


def test_tau_sources_config_rules():
    assert S.tau_source_kinds(['tau', 'tau_ksz', 'tau_ksz_v300'], 300.) == \
        {'tau': 'direct', 'tau_ksz': 'ksz', 'tau_ksz_v300': 'ksz_vdata'}
    with pytest.raises(ValueError, match='unknown tau sources'):
        S.tau_source_kinds(['tau', 'tau_ksz_v300'], 250.)   # the name must match the data config's v_los
    with pytest.raises(ValueError, match="'tau' .* first"):
        S.tau_source_kinds(['tau_ksz', 'tau'], 300.)
    with open(LENSFIT_CONFIG) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = LENSFIT_CONFIG
    dcfg, _ = S.data_config(cfg)
    assert float(dcfg['conversion']['v_los_km_s']) == 300.
    S.tau_source_kinds(cfg['sims']['tau_sources'], float(dcfg['conversion']['v_los_km_s']))
    sv = S.sample_variant_map(cfg, list(dcfg['samples']))
    assert sv == {'LRG_z1': ['sham', 'lensfit', 'lensfit_comoving'], 'LRG_z2': ['sham', 'lensfit', 'lensfit_comoving'],
                  'BGS': ['sham', 'lensfit', 'lensfit_comoving'],
                  'LRG_z3': ['sham', 'lensfit_LRG_z3', 'lensfit_comoving_LRG_z3'],
                  'LRG_z4': ['sham', 'lensfit_LRG_z4', 'lensfit_comoving_LRG_z4']}
    assert S.calibrated_variants(cfg)['LRG_z4'] == [('lensfit_LRG_z4', 'primary'),
                                                    ('lensfit_comoving_LRG_z4', 'comoving_matched')]
    assert set(cfg['sims']['sample_target']) == set(dcfg['samples']) == set(cfg['lensfit']['variants'])
    # LRG_z3 must never be compared with either of LRG_z4's calibrated variants
    for other in ('lensfit_LRG_z4', 'lensfit_comoving_LRG_z4'):
        bad = copy.deepcopy(cfg)
        bad['sims']['sample_variants']['LRG_z3'].append(other)
        with pytest.raises(ValueError, match="another sample's lensing"):
            S.sample_variant_map(bad, list(dcfg['samples']))
    # each calibrated variant must be compared
    bad = copy.deepcopy(cfg)
    bad['sims']['sample_variants']['LRG_z3'] = ['sham', 'lensfit_LRG_z3']
    with pytest.raises(ValueError, match="lensfit_comoving_LRG_z3'] is not among"):
        S.sample_variant_map(bad, list(dcfg['samples']))
    # two samples of one target must not share a calibrated variant name, even one of two; of different targets
    # they may (LRG_z1, LRG_z2 and BGS all use lensfit and lensfit_comoving)
    same = copy.deepcopy(cfg)
    same['lensfit']['variants']['LRG_z3'][1]['variant'] = 'lensfit_comoving'
    same['lensfit']['variants']['LRG_z4'][1]['variant'] = 'lensfit_comoving'
    same['sims']['sample_variants'].update(LRG_z3=['sham', 'lensfit_LRG_z3', 'lensfit_comoving'],
                                           LRG_z4=['sham', 'lensfit_LRG_z4', 'lensfit_comoving'])
    with pytest.raises(ValueError, match=r"share the simulation target LRG_z34 and the calibrated variant names "
                                         r"\['lensfit_comoving'\]"):
        S.sample_variant_map(same, list(dcfg['samples']))
    # without sims.sample_variants the foreign-variant check still runs on sims.variants
    nosv = copy.deepcopy(cfg)
    del nosv['sims']['sample_variants']
    nosv['sims']['variants'] = ['sham', 'lensfit_LRG_z3', 'lensfit_LRG_z4']
    nosv['lensfit']['variants'] = {'LRG_z3': [{'variant': 'lensfit_LRG_z3', 'fit': 'primary'}],
                                   'LRG_z4': [{'variant': 'lensfit_LRG_z4', 'fit': 'primary'}]}
    with pytest.raises(ValueError, match="another sample's lensing"):
        S.sample_variant_map(nosv, ['LRG_z3', 'LRG_z4'])
    nosv['sims']['variants'] = ['sham', 'lensfit']
    with pytest.raises(ValueError, match='is not among'):
        S.sample_variant_map(nosv, ['LRG_z3'])
    # malformed lensfit.variants and fits
    for mut, msg in ((lambda c: c['lensfit']['variants']['LRG_z1'].append({'variant': 'x', 'fit': 'nofit'}),
                      "fit 'nofit' is not in lensfit.fits"),
                     (lambda c: c['lensfit']['variants']['LRG_z1'].append({'variant': 'lensfit', 'fit': 'primary'}),
                      'repeats a variant'),
                     (lambda c: c['lensfit']['fits']['comoving_matched']['fields'].pop('calibrated'),
                      "needs a 'calibrated' field")):
        bad = copy.deepcopy(cfg)
        mut(bad)
        with pytest.raises(ValueError, match=msg):
            S.calibrated_variants(bad)
    # the old config: sims.variants for every sample
    with open(SIMS_CONFIG) as f:
        old = yaml.safe_load(f)
    assert S.sample_variant_map(old, ['LRG_z1', 'LRG_z3']) == {s: VARIANTS for s in ['LRG_z1', 'LRG_z3']}


def test_lensfit_field_lookup():
    rec = {'n_best': 3e-4, 'n_best_interval': [2e-4, 4e-4], 'flags': ['edge'], 'thirds': {'a': 1}}
    vals, used, miss = S.lensfit_fields(rec, {'n_best': ['n_best'], 'n_best_lo': ['n_best_lo', 'n_best_interval.0'],
                                              'flags': ['flags'], 'thirds': ['thirds'], 'A_Sigma': ['A_Sigma']})
    assert vals == {'n_best': 3e-4, 'n_best_lo': 2e-4, 'flags': '["edge"]', 'thirds': '{"a":1}'}
    assert used['n_best_lo'] == 'n_best_interval.0' and miss == ['A_Sigma']


def test_tau_ksz_equal_tau_gives_identical_rows(tmp_path):
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    a = _with_ksz(_sim_arrays({'full': (y_d / 1.25, tau_d / 0.8)}), ['sham', 'lensfit', 'x'])
    _write_sim(str(tmp_path / 'tsz'), 'T', 'A', a, stacks='stacks_lensfit')
    res = S.run(_lensfit_cfg(tmp_path, data_cfg, ['A'], {'S': ['sham', 'lensfit']}, ('tau', 'tau_ksz')))
    for table in ('comparison', 'sim_theta', 'beam', 'mass'):
        rows = res[table]
        by = {}
        for r in rows:
            by.setdefault(r['tau_source'], {})[_key(r)] = r
        assert set(by) == {'tau', 'tau_ksz'} and len(by['tau']) == len(by['tau_ksz']) > 0, table
        for k, r in by['tau'].items():
            _same(r, by['tau_ksz'][k])
    # the default first, the column after 'beam'
    cols = list(res['comparison'][0])
    assert res['comparison'][0]['tau_source'] == 'tau' and cols[cols.index('beam') + 1] == 'tau_source'
    assert {r['variant'] for r in res['comparison']} == {'sham', 'lensfit'}
    # tau_ksz / tau = 1 everywhere, with a zero-width bootstrap interval
    assert all(r['tau_ksz_over_tau'] == pytest.approx(1., rel=1e-12) for r in res['tau_ksz_over_tau'])


def test_tau_ksz_v300_scales_theta(tmp_path):
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    a = _with_ksz(_sim_arrays({'full': (y_d / 1.25, tau_d / 0.8)}), ['sham', 'lensfit', 'x'], ksz_bin=(0.9,) * 3)
    # full selection: every resample's y proportional to its tau_ksz too, so the bootstrap percentiles scale exactly
    c = a['y'][:, :, 0] / a['tau_ksz'][:, :, 0]
    a['y_boot'][:, :, 0] = a['tau_ksz_boot'][:, :, 0] * c[:, :, None, :]
    _write_sim(str(tmp_path / 'tsz'), 'T', 'A', a, stacks='stacks_lensfit')
    res = S.run(_lensfit_cfg(tmp_path, data_cfg, ['A'], {'S': ['sham', 'lensfit']}))
    by = {}
    for r in res['comparison']:
        by.setdefault(r['tau_source'], {})[_key(r)] = r
    f = SIGMA_V / 300.
    n_full = 0
    for k, r in by['tau_ksz'].items():
        v = by['tau_ksz_v300'][k]
        assert r['tau_source_scale'] == 1. and v['tau_source_scale'] == pytest.approx(f, rel=1e-15)
        # exact for any profile: the amplitude and the ratio of sums (linear in the model)
        assert v['A_tau'] == pytest.approx(r['A_tau'] / f, rel=1e-12)
        assert v['ratio_of_sums_sim'] == pytest.approx(r['ratio_of_sums_sim'] / f, rel=1e-12)
        assert v['A_y'] == r['A_y']
        if r['selection'] == 'full':   # y_s proportional to tau_s: theta exactly 300 / sigma_v times
            n_full += 1
            assert v['theta_sim'] == pytest.approx(r['theta_sim'] / f, rel=1e-10)
            assert v['kT_sim_keV'] == pytest.approx(r['kT_sim_keV'] / f, rel=1e-10)
            assert v['data_over_sim'] == pytest.approx(r['data_over_sim'] * f, rel=1e-10)
            assert v['theta_sim_p16'] == pytest.approx(r['theta_sim_p16'] / f, rel=1e-10)
            assert v['theta_sim_p84'] == pytest.approx(r['theta_sim_p84'] / f, rel=1e-10)
            assert v['theta_sim_p84'] > v['theta_sim_p16']
            # and tau_ksz = 0.9 tau: theta(tau_ksz) = theta(tau) / 0.9
            assert r['theta_sim'] == pytest.approx(by['tau'][k]['theta_sim'] / 0.9, rel=1e-10)
    assert n_full == 4   # 2 variants x 2 ranges
    # the velocity table
    vel = [x for x in res['velocity'] if x['variant'] == 'lensfit' and x['selection'] == 'full']
    assert len(vel) == 1 and vel[0]['sigma_v_los_over_v_los_data'] == pytest.approx(f)
    assert vel[0]['sigma_v_axis1_km_s'] == pytest.approx(1.1 * SIGMA_V) and vel[0]['mean_v_los_km_s'] == 12.
    for ts in ('tau', 'tau_ksz', 'tau_ksz_v300'):
        assert os.path.exists(tmp_path / 'simout' / 'figures' / f'ksz_ratio_sims_t_teff_{ts}.png')
    assert os.path.exists(tmp_path / 'simout' / 'figures' / 'ksz_ratio_sims_t_tau_ksz_over_tau.png')
    for name in OLD_CSVS + ('velocity', 'tau_ksz_over_tau', 'lensfit'):
        assert os.path.exists(tmp_path / 'simout' / f'ksz_ratio_sims_t_{name}.csv')
    head = (tmp_path / 'simout' / 'ksz_ratio_sims_t_comparison.csv').read_text()
    assert 'CENTRAL sigma_v_los' in head and 'v_los_data = 300 km/s' in head
    assert 'Rows with tau_source tau_ksz_v300' in head and 'except for r_V alone' in head


def test_variant_map_never_crosses_samples(tmp_path):
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path, samples=('S3', 'S4'))
    cal = {'S3': 'lensfit_LRG_z3', 'S4': 'lensfit_LRG_z4'}
    base = _sim_arrays({'full': (y_d / 1.25, tau_d / 0.8)})
    _write_sim(str(tmp_path / 'tsz'), 'T', 'A', _with_ksz(base, ['sham', 'lensfit_LRG_z3', 'lensfit_LRG_z4']),
               stacks='stacks_lensfit')
    rec = _producer_record()
    _write_lensfit(tmp_path, 'S3', 'A', rec)   # none for S4
    cfg = _lensfit_cfg(tmp_path, data_cfg, ['A'], {'S3': ['sham', cal['S3']], 'S4': ['sham', cal['S4']]})
    res = S.run(cfg)
    for table in ('comparison', 'sim_theta', 'mass', 'beam'):
        seen = {(r['sample'], r['variant']) for r in res[table]}
        assert seen == {('S3', 'sham'), ('S3', cal['S3']), ('S4', 'sham'), ('S4', cal['S4'])}, table
    # the two samples' calibrated variants are different haloes (variant index 1 and 2 of the file)
    t3 = next(r for r in res['comparison'] if r['sample'] == 'S3' and r['variant'] == cal['S3']
              and r['selection'] == 'full' and r['range'] == 'outer6' and r['tau_source'] == 'tau')
    t4 = next(r for r in res['comparison'] if r['sample'] == 'S4' and r['variant'] == cal['S4']
              and r['selection'] == 'full' and r['range'] == 'outer6' and r['tau_source'] == 'tau')
    assert t3['n_halo'] == int(base['n_halo'][1, 0]) and t4['n_halo'] == int(base['n_halo'][2, 0])
    assert t3['theta_sim'] != t4['theta_sim']
    # the lensing-fit table: one row per sample, simulation and tau source, each with its own calibrated variant
    lf = {(r['sample'], r['tau_source']): r for r in res['lensfit']}
    assert len(res['lensfit']) == 6
    r3 = lf[('S3', 'tau')]
    assert r3['calibrated_variant'] == cal['S3'] and r3['lensfit_status'] == 'read'
    assert r3['fit'] == 'primary' and r3['fit_n_best'] == 4.2e-4 and r3['fit_n_interval_lo'] == 3.9e-4
    assert r3['fit_n_interval_hi'] == 4.6e-4 and r3['lensfit_A_Sigma'] == 0.93 and r3['lensfit_A_Sigma_err'] == 0.05
    assert r3['lensfit_A_Sigma_paper_density'] == 5e-4 and r3['fit_calibrated'] is True
    assert r3['fit_n_haloes_selected'] == 1234 and r3['fit_n_haloes_stacked'] == 1000
    assert r3['fit_log10_mean_mparent'] == 13.6 and r3['fit_mean_log10_mparent'] == 13.3
    assert r3['lensfit_thirds'] == '{"bins":[{"primary":{"A":0.9}}]}' and r3['fit_flags'] == '[]'
    assert r3['calibration_flag'] == '' and 'A_Sigma=A_sigma.primary.A' in r3['lensfit_keys_used']
    assert 'fit_n_best=n_best' in r3['lensfit_keys_used']
    assert r3['theta_sim_calibrated'] == t3['theta_sim'] and r3['data_over_sim_calibrated'] == t3['data_over_sim']
    ref = next(r for r in res['comparison'] if r['sample'] == 'S3' and r['variant'] == 'sham'
               and r['selection'] == 'full' and r['range'] == 'outer6' and r['tau_source'] == 'tau'
               and r['map'] == 'nilc-fid')
    assert r3['theta_calibrated_over_reference'] == pytest.approx(t3['theta_sim'] / ref['theta_sim'], rel=1e-14)
    assert r3['mean_log10_mparent_calibrated'] == 13.1
    assert r3['n_halo_stacked_reference'] == int(base['n_halo'][0, 0])
    r4 = lf[('S4', 'tau')]
    assert r4['calibrated_variant'] == cal['S4'] and r4['lensfit_status'] == 'missing'
    assert r4['fit_n_best'] is None and np.isfinite(r4['theta_sim_calibrated'])
    assert any('lensing fit S4/A' in n and 'missing' in n for n in res['notes'])
    js = json.load(open(tmp_path / 'simout' / 'ksz_ratio_sims_t.json'))
    assert js['lensfit_records']['S3/A']['content'] == rec and js['lensfit_records']['S3/A']['record']['size'] > 0
    assert js['lensfit_records']['S4/A']['missing'] is True
    # the CSV leaves the missing record's columns empty
    rows = S.read_csv_rows(str(tmp_path / 'simout' / 'ksz_ratio_sims_t_lensfit.csv'))
    assert next(r for r in rows if r['sample'] == 'S4')['fit_n_best'] == ''


def test_ksz_tau_table_by_hand(tmp_path):
    nboot = 40
    g = 1 + 0.05 * np.random.default_rng(4).standard_normal(nboot)
    fbin = np.array([1.0, 0.9, 0.7])
    a = _with_ksz(_sim_arrays({}, nboot=nboot, seed=3), ['sham', 'lensfit', 'x'], ksz_bin=fbin, boot_factor=g)
    path = tmp_path / 'A.npz'
    np.savez(path, **a)
    sim = S.load_sim(str(path), RADII)
    ranges = [{'name': 'outer6', 'r_min': 2.875, 'r_max': 6.}, {'name': 'broad_inner', 'r_min': 2.875, 'r_max': 4.125}]
    rows = S.ksz_tau_table({('T', 'A'): sim}, {'T': ['lensfit']}, ['nobeam'], ranges)
    assert len(rows) == 4 * (3 + 2) and {r['variant'] for r in rows} == {'lensfit'}
    js = SELS.index('mstar-bin1of3')
    tt, ttb = a['tau'][1, 1, js], a['tau_boot'][1, 1, js]
    tk, tkb = a['tau_ksz'][1, 1, js], a['tau_ksz_boot'][1, 1, js]
    by = {(r['scope'], r['range'], r['R0']): r for r in rows if r['selection'] == 'mstar-bin1of3'}
    for i, R0 in enumerate(RADII):
        r = by[('bin', '', f"{R0:g}")]
        assert r['tau_ksz_over_tau'] == pytest.approx(fbin[i], rel=1e-12)
        hand = tkb[:, i] / ttb[:, i]
        np.testing.assert_allclose(hand, fbin[i] * g, rtol=1e-12)
        assert r['p16'] == pytest.approx(np.percentile(hand, 16.), rel=1e-12)
        assert r['p84'] == pytest.approx(np.percentile(hand, 84.), rel=1e-12)
        assert r['std_finite'] == pytest.approx(np.std(hand, ddof=1), rel=1e-10)
    for rg, ib in (('outer6', [0, 1, 2]), ('broad_inner', [0, 1])):
        r = by[('range', rg, ' '.join(f"{x:g}" for x in RADII[ib]))]
        assert r['tau_ksz_over_tau'] == pytest.approx(tk[ib].sum() / tt[ib].sum(), rel=1e-12)
        hand = tkb[:, ib].sum(1) / ttb[:, ib].sum(1)
        assert r['p16'] == pytest.approx(np.percentile(hand, 16.), rel=1e-12)
        assert r['p84'] == pytest.approx(np.percentile(hand, 84.), rel=1e-12)
        assert r['n_boot'] == nboot and r['boot_flag'] == ''


def test_graceful_skips(tmp_path, capsys):
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    root = str(tmp_path / 'tsz')
    prof = {'full': (y_d / 1.25, tau_d / 0.8)}
    _write_sim(root, 'T', 'K', _with_ksz(_sim_arrays(prof), ['sham', 'lensfit', 'x']), stacks='stacks_lensfit')
    old = _sim_arrays(prof)   # old schema: no tau_ksz, no velocities
    old['variants'] = np.array(['sham', 'lensfit', 'x'])
    _write_sim(root, 'T', 'OLD', old, stacks='stacks_lensfit')
    nocal = _with_ksz(_sim_arrays(prof), ['sham', 'y', 'x'])   # the calibrated variant absent (a failed fit)
    _write_sim(root, 'T', 'NOCAL', nocal, stacks='stacks_lensfit')
    cfg = _lensfit_cfg(tmp_path, data_cfg, ['K', 'OLD', 'NOCAL'], {'S': ['sham', 'lensfit']})
    # the dry run lists the lensing-fit records it would read
    p = S.run(cfg, dry_run=True)['plan']
    assert [(e['sample'], e['sim'], e['exists']) for e in p['lensfit']] == \
        [('S', 'K', False), ('S', 'OLD', False), ('S', 'NOCAL', False)]
    assert 'lensing fit S/OLD' in capsys.readouterr().out
    res = S.run(cfg)
    notes = ' | '.join(res['notes'])
    assert 'T/OLD: no tau_ksz and tau_ksz_boot in the file: tau sources tau_ksz skipped' in notes
    assert 'T/OLD: no tau_ksz and tau_ksz_boot in the file: tau sources tau_ksz_v300 skipped' in notes
    assert 'T/NOCAL: variant lensfit absent from the file' in notes
    assert 'lensing fit S/K' in notes and 'missing: its summary columns left empty' in notes
    src = {}
    for r in res['comparison']:
        src.setdefault(r['sim'], set()).add((r['variant'], r['tau_source']))
    assert src['OLD'] == {('sham', 'tau'), ('lensfit', 'tau')}
    assert src['NOCAL'] == {('sham', t) for t in ('tau', 'tau_ksz', 'tau_ksz_v300')}
    assert src['K'] == {(v, t) for v in ('sham', 'lensfit') for t in ('tau', 'tau_ksz', 'tau_ksz_v300')}
    assert {r['sim'] for r in res['velocity']} == {'K', 'NOCAL'}
    assert {r['sim'] for r in res['tau_ksz_over_tau']} == {'K', 'NOCAL'}
    lf = [r for r in res['lensfit'] if r['sim'] == 'NOCAL' and r['tau_source'] == 'tau']
    assert len(lf) == 1 and lf[0]['theta_sim_calibrated'] is None and np.isfinite(lf[0]['theta_sim_reference'])
    assert lf[0]['ratio_flag_calibrated'] == 'variant not in the file' and lf[0]['lensfit_status'] == 'missing'
    # the dry run names the file that lacks the calibrated variant
    assert [(e['sample'], e['sim'], e['variant']) for e in p['missing_calibrated']] == [('S', 'NOCAL', 'lensfit')]
    # half the kSZ schema is refused
    bad = _with_ksz(_sim_arrays(prof), ['sham', 'lensfit', 'x'])
    del bad['tau_ksz_boot']
    np.savez(tmp_path / 'bad.npz', **bad)
    with pytest.raises(ValueError, match='come together'):
        S.load_sim(str(tmp_path / 'bad.npz'), RADII)


TABLES = ('comparison', 'sim_theta', 'beam', 'beam_spread', 'mass', 'sim_profiles', 'velocity', 'tau_ksz_over_tau')


def test_empty_variant_gives_no_rows(tmp_path):
    """The stacker's skipped variant (name kept, n_halo 0, NaN arrays) reaches no table; with every file of the target
    marking it empty (and its fit not calibrated) the run goes on with a prominent note."""
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    prof = {'full': (y_d / 1.25, tau_d / 0.8)}
    a = _empty_variant(_with_ksz(_sim_arrays(prof), ['sham', 'lensfit', 'x']), 'lensfit')
    _write_sim(str(tmp_path / 'tsz'), 'T', 'A', a, stacks='stacks_lensfit')
    _write_lensfit(tmp_path, 'S', 'A', _producer_record(calibrated=False, flags=['chi2 PTE below 0.01']))
    res = S.run(_lensfit_cfg(tmp_path, data_cfg, ['A'], {'S': ['sham', 'lensfit']}))
    for t in TABLES:
        assert res[t], t
        assert not [r for r in res[t] if r.get('variant') == 'lensfit'], t
    for t in ('comparison', 'sim_theta', 'beam'):
        assert all(np.isfinite(r['theta_sim' if 'theta_sim' in r else 'theta_beam1.6']) for r in res[t]), t
    notes = ' | '.join(res['notes'])
    assert 'T/A: lensfit/full empty: n_halo 0 or NaN profiles, e.g. a skipped lensing fit' in notes
    assert res['notes'][0].startswith("NOTE: S has NO row for its calibrated variant 'lensfit'")
    lf = [r for r in res['lensfit'] if r['tau_source'] == 'tau']
    assert len(lf) == 1 and lf[0]['theta_sim_calibrated'] is None and lf[0]['n_halo_stacked_calibrated'] is None
    assert lf[0]['ratio_flag_calibrated'] == S.EMPTY_NOTE and lf[0]['fit_calibrated'] is False
    assert lf[0]['calibration_flag'].startswith('lensing fit not calibrated')
    assert np.isfinite(lf[0]['theta_sim_reference']) and lf[0]['theta_calibrated_over_reference'] is None
    # nothing non-finite from the empty variant in the written CSVs either
    for t in TABLES + ('lensfit',):
        rows = S.read_csv_rows(str(tmp_path / 'simout' / f'ksz_ratio_sims_t_{t}.csv'))
        assert not [r for r in rows if r.get('variant') == 'lensfit'], t
        assert not [r for r in rows for k, v in r.items() if k.startswith('theta_sim') and v in ('inf', '-inf')], t


def test_calibrated_variant_without_rows_fails(tmp_path):
    """A calibrated variant missing from every file, with no record that excuses it, stops the run; an empty one
    without a record is excused by the file itself."""
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    prof = {'full': (y_d / 1.25, tau_d / 0.8)}
    _write_sim(str(tmp_path / 'tsz'), 'T', 'A', _with_ksz(_sim_arrays(prof), ['sham', 'y', 'x']),
               stacks='stacks_lensfit')
    cfg = _lensfit_cfg(tmp_path, data_cfg, ['A'], {'S': ['sham', 'lensfit']})
    with pytest.raises(ValueError, match=r"calibrated variant 'lensfit' \(fit primary\) gave no simulation row"):
        S.run(cfg)
    # the record says 'not calibrated': a note instead
    _write_lensfit(tmp_path, 'S', 'A', _producer_record(calibrated=False, flags=['at the grid edge']))
    res = S.run(cfg)
    assert res['notes'][0].startswith('NOTE: S has NO row')
    # an empty variant without any record: excused by the file
    tmp2 = tmp_path / 'two'
    data_cfg2, *_ = _build_data(tmp2)
    a = _empty_variant(_with_ksz(_sim_arrays(prof), ['sham', 'lensfit', 'x']), 'lensfit')
    _write_sim(str(tmp2 / 'tsz'), 'T', 'A', a, stacks='stacks_lensfit')
    res = S.run(_lensfit_cfg(tmp2, data_cfg2, ['A'], {'S': ['sham', 'lensfit']}))
    assert res['notes'][0].startswith('NOTE: S has NO row')


def test_lensfit_record_keys_and_verdict(tmp_path):
    """A configured field in none of the records read stops the run; a record with calibrated = false flags the
    calibrated variant's rows (comparison and lensfit tables) when the stacks hold that variant anyway."""
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    prof = {'full': (y_d / 1.25, tau_d / 0.8)}
    _write_sim(str(tmp_path / 'tsz'), 'T', 'A', _with_ksz(_sim_arrays(prof), ['sham', 'lensfit', 'x']),
               stacks='stacks_lensfit')
    _write_lensfit(tmp_path, 'S', 'A', _producer_record(calibrated=False, flags=['chi2 PTE below 0.01']))
    cfg = _lensfit_cfg(tmp_path, data_cfg, ['A'], {'S': ['sham', 'lensfit']})
    bad = copy.deepcopy(cfg)
    bad['lensfit']['fields']['A_Sigma'] = ['A_Sigma']   # the old guess, not the producer's key
    with pytest.raises(ValueError, match=r"fields.A_Sigma \['A_Sigma'\].* are in none of the 1 lensing-fit records"):
        S.run(bad)
    res = S.run(cfg)
    flagged = [r for r in res['comparison'] if r['calibration_flag']]
    assert flagged and {r['variant'] for r in flagged} == {'lensfit'}
    assert all(r['calibration_flag'] == 'lensing fit not calibrated (chi2 PTE below 0.01)' for r in flagged)
    assert all(r['calibration_flag'] == '' for r in res['comparison'] if r['variant'] == 'sham')
    lf = res['lensfit'][0]
    assert lf['fit_calibrated'] is False and lf['calibration_flag'] == flagged[0]['calibration_flag']
    assert all(r['calibration_fit'] == 'primary' for r in flagged)
    assert np.isfinite(lf['theta_sim_calibrated'])   # the stacks hold it: shown, flagged, not drawn
    assert 'calibration_flag (comparison and lensfit tables)' in \
        (tmp_path / 'simout' / 'ksz_ratio_sims_t_comparison.csv').read_text()


def test_two_calibrated_variants(tmp_path):
    """Two calibrated variants per sample, each tied to its own fit: both compared, one lensing-fit row each with its
    fit's fields; the comoving fit not calibrated flags only its own rows; a field of one fit missing from every
    record stops the run; and with the comoving variant empty in the file and not calibrated, a NOTE."""
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    prof = {'full': (y_d / 1.25, tau_d / 0.8)}
    names = ['sham', 'lensfit', 'lensfit_comoving']
    a = _with_ksz(_sim_arrays(prof), names)
    _write_sim(str(tmp_path / 'tsz'), 'T', 'A', a, stacks='stacks_lensfit')
    _write_lensfit(tmp_path, 'S', 'A', _producer_record(comoving_calibrated=False, comoving_flags=['PTE 0.003']))
    cfg = _lensfit_cfg(tmp_path, data_cfg, ['A'], {'S': names})
    assert S.calibrated_variants(cfg) == {'S': [('lensfit', 'primary'), ('lensfit_comoving', 'comoving_matched')]}
    res = S.run(cfg)
    assert {r['variant'] for r in res['comparison']} == set(names)
    fl = {r['variant']: (r['calibration_fit'], r['calibration_flag']) for r in res['comparison']}
    assert fl == {'sham': ('', ''), 'lensfit': ('primary', ''),
                  'lensfit_comoving': ('comoving_matched', 'lensing fit not calibrated (PTE 0.003)')}
    lf = {(r['calibrated_variant'], r['tau_source']): r for r in res['lensfit']}
    assert len(res['lensfit']) == 2 * 3   # 2 calibrated variants x 3 tau sources, one simulation
    p, c = lf[('lensfit', 'tau')], lf[('lensfit_comoving', 'tau')]
    assert (p['fit'], c['fit']) == ('primary', 'comoving_matched')
    assert p['fit_n_best'] == 4.2e-4 and c['fit_n_best'] == 3.1e-4
    assert c['fit_n_interval_lo'] == pytest.approx(0.9 * 3.1e-4) and c['fit_chi2'] == 7.5 and c['fit_dof'] == 5
    assert c['fit_n_haloes_selected'] == 911 and c['fit_n_haloes_stacked'] == 900 and c['fit_flags'] == '["PTE 0.003"]'
    assert p['fit_calibrated'] is True and c['fit_calibrated'] is False
    assert p['calibration_flag'] == '' and c['calibration_flag'] == 'lensing fit not calibrated (PTE 0.003)'
    assert p['lensfit_A_Sigma'] == c['lensfit_A_Sigma'] == 0.93   # record level: the same in both rows
    assert p['theta_sim_reference'] == c['theta_sim_reference']
    for r in (p, c):
        cmp = next(x for x in res['comparison'] if x['variant'] == r['calibrated_variant'] and x['selection'] == 'full'
                   and x['range'] == 'outer6' and x['map'] == 'nilc-fid' and x['tau_source'] == 'tau')
        assert r['theta_sim_calibrated'] == cmp['theta_sim']
        assert r['theta_calibrated_over_reference'] == pytest.approx(cmp['theta_sim'] / r['theta_sim_reference'],
                                                                      rel=1e-14)
    assert p['n_halo_stacked_calibrated'] == int(a['n_halo'][1, 0]) and \
        c['n_halo_stacked_calibrated'] == int(a['n_halo'][2, 0])
    head = (tmp_path / 'simout' / 'ksz_ratio_sims_t_comparison.csv').read_text()
    assert 'S lensfit (primary), lensfit_comoving (comoving_matched)' in head
    for ts in ('tau', 'tau_ksz', 'tau_ksz_v300'):
        assert os.path.exists(tmp_path / 'simout' / 'figures' / f'ksz_ratio_sims_t_teff_{ts}.png')
    # a field of the comoving fit that no record holds stops the run
    bad = copy.deepcopy(cfg)
    bad['lensfit']['fits']['comoving_matched']['fields']['dof'] = ['fits.comoving_matched.ndof']
    with pytest.raises(ValueError, match=r"fits.comoving_matched.fields.dof .* are in none of the 1"):
        S.run(bad)
    # the comoving variant empty in the file (not calibrated): a NOTE, its rows absent, the primary's kept
    tmp2 = tmp_path / 'two'
    data_cfg2, *_ = _build_data(tmp2)
    _write_sim(str(tmp2 / 'tsz'), 'T', 'A', _empty_variant(a, 'lensfit_comoving'), stacks='stacks_lensfit')
    _write_lensfit(tmp2, 'S', 'A', _producer_record(comoving_calibrated=False))
    res = S.run(_lensfit_cfg(tmp2, data_cfg2, ['A'], {'S': names}))
    assert res['notes'][0].startswith("NOTE: S has NO row for its calibrated variant 'lensfit_comoving' "
                                      "(fit comoving_matched")
    assert {r['variant'] for r in res['comparison']} == {'sham', 'lensfit'}
    c = next(r for r in res['lensfit'] if r['calibrated_variant'] == 'lensfit_comoving' and r['tau_source'] == 'tau')
    assert c['theta_sim_calibrated'] is None and c['ratio_flag_calibrated'] == S.EMPTY_NOTE
    # the primary variant missing from the file: excused only by ITS fit's verdict, not the other fit's
    tmp3 = tmp_path / 'three'
    data_cfg3, *_ = _build_data(tmp3)
    b = _with_ksz(_sim_arrays(prof), ['sham', 'x', 'lensfit_comoving'])   # no 'lensfit' in the file
    _write_sim(str(tmp3 / 'tsz'), 'T', 'A', b, stacks='stacks_lensfit')
    _write_lensfit(tmp3, 'S', 'A', _producer_record(calibrated=True, comoving_calibrated=False))
    with pytest.raises(ValueError, match=r"calibrated variant 'lensfit' \(fit primary\) gave no simulation row"):
        S.run(_lensfit_cfg(tmp3, data_cfg3, ['A'], {'S': names}))
    _write_lensfit(tmp3, 'S', 'A', _producer_record(calibrated=False, comoving_calibrated=True))
    res = S.run(_lensfit_cfg(tmp3, data_cfg3, ['A'], {'S': names}))
    assert res['notes'][0].startswith("NOTE: S has NO row for its calibrated variant 'lensfit' (fit primary")


def _committed_module(tmp_path, commit=COMMITTED):
    """tsz_ksz_ratio_sims.py at a commit (git show, read only); by default before the kSZ tau sources."""
    import importlib.util
    import subprocess
    repo = os.path.join(HERE, '..')
    try:
        src = subprocess.run(['git', 'show', f'{commit}:desi/spec_Y3/tsz_ksz_ratio_sims.py'], cwd=repo,
                             capture_output=True, text=True, timeout=60, check=True).stdout
    except (OSError, subprocess.SubprocessError):
        pytest.skip('git or the committed revision is not available')
    path = tmp_path / f'tsz_ksz_ratio_sims_{commit[:7]}.py'
    path.write_text(src)
    spec = importlib.util.spec_from_file_location(f'tsz_ksz_ratio_sims_{commit[:7]}', str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_old_config_matches_committed_code(tmp_path):
    """The old config on old-schema files gives byte-identical CSVs with this code and the committed one."""
    old = _committed_module(tmp_path)
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    root = str(tmp_path / 'tsz')
    base = _sim_arrays({'full': (y_d / 1.25, tau_d / 0.8)})
    _write_sim(root, 'T', 'A', base)
    _write_sim(root, 'T', 'P', _permute(base, [2, 0, 1], [1, 0], [3, 1, 0, 2]))
    _write_sim(root, 'T', 'B', _sim_arrays({}, beam_factors=(0.7, 0.9), seed=8))
    outs = {}
    for name, mod in (('committed', old), ('new', S)):
        cfg = _sims_cfg(tmp_path, data_cfg, ['A', 'P', 'B', 'MISSING'])
        cfg['output'].update(out_dir=str(tmp_path / name), figure_copy_dir=None)
        res = mod.run(cfg)
        outs[name] = res
    for t in OLD_CSVS:
        a = (tmp_path / 'committed' / f'ksz_ratio_sims_t_{t}.csv').read_text()
        b = (tmp_path / 'new' / f'ksz_ratio_sims_t_{t}.csv').read_text()
        assert a == b, t
    assert not os.path.exists(tmp_path / 'new' / 'ksz_ratio_sims_t_velocity.csv')
    assert 'tau_source' not in outs['new']['comparison'][0]
    assert outs['new']['notes'] == outs['committed']['notes']


def test_lensfit_config_matches_committed_code(tmp_path):
    """The lensfit config on lensfit-schema files (two calibrated variants, a record, an empty variant, a file
    without tau_ksz) gives byte-identical CSVs and the same notes with this code and the code of its committed run."""
    old = _committed_module(tmp_path, COMMITTED_LENSFIT)
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    prof = {'full': (y_d / 1.25, tau_d / 0.8)}
    names = ['sham', 'lensfit', 'lensfit_comoving']
    root = str(tmp_path / 'tsz')
    _write_sim(root, 'T', 'A', _with_ksz(_sim_arrays(prof), names, ksz_bin=(1., 0.9, 0.8)), stacks='stacks_lensfit')
    _write_sim(root, 'T', 'E', _empty_variant(_with_ksz(_sim_arrays(prof, seed=4), names), 'lensfit_comoving'),
               stacks='stacks_lensfit')
    no_ksz = _sim_arrays(prof, seed=5)
    no_ksz['variants'] = np.array(names)
    _write_sim(root, 'T', 'O', no_ksz, stacks='stacks_lensfit')
    _write_lensfit(tmp_path, 'S', 'A', _producer_record(comoving_calibrated=False, comoving_flags=['PTE 0.003']))
    _write_lensfit(tmp_path, 'S', 'E', _producer_record())
    outs = {}
    for name, mod in (('committed', old), ('new', S)):
        cfg = _lensfit_cfg(tmp_path, data_cfg, ['A', 'E', 'O'], {'S': names})
        cfg['output'].update(out_dir=str(tmp_path / name), figure_copy_dir=None)
        outs[name] = mod.run(cfg)
    for t in OLD_CSVS + ('velocity', 'tau_ksz_over_tau', 'lensfit'):
        a = (tmp_path / 'committed' / f'ksz_ratio_sims_t_{t}.csv').read_text()
        b = (tmp_path / 'new' / f'ksz_ratio_sims_t_{t}.csv').read_text()
        assert a == b, t
    assert outs['new']['notes'] == outs['committed']['notes']
    for t in ('tau_source_over_tau', 'velocity_sources', 'source_summary'):
        assert not os.path.exists(tmp_path / 'new' / f'ksz_ratio_sims_t_{t}.csv')


##################################################################################
# Generic tau sources (configs/tsz/ksz_ratio_sims_vel.yaml)

VEL_CONFIG = os.path.join(HERE, '..', 'desi', 'spec_Y3', 'configs', 'tsz', 'ksz_ratio_sims_vel.yaml')


def _with_sources(a, factors, sigma=SIGMA_V, vel=True):
    """The vel schema: tau_names, tau_{n} = tau * factor and tau_{n}_boot = tau_boot * factor, and (for names not
    starting with datalike_, if vel) vel_sigma_{n}, vel_r_own_{n} = 0.9, vel_r_host_{n} = 0.7."""
    out = dict(a)
    out['tau_names'] = np.array(list(factors))
    nv, ns = a['n_halo'].shape
    for n, fac in factors.items():
        out[f'tau_{n}'] = a['tau'] * fac
        out[f'tau_{n}_boot'] = a['tau_boot'] * fac
        if vel and not n.startswith('datalike_'):
            out[f'vel_sigma_{n}'] = np.full((nv, ns), sigma)
            out[f'vel_r_own_{n}'] = np.full((nv, ns), 0.9)
            out[f'vel_r_host_{n}'] = np.full((nv, ns), 0.7)
    return out


def _vel_cfg(tmp_path, data_cfg, labels, sample_variants, sources, teff=None):
    cfg = _lensfit_cfg(tmp_path, data_cfg, labels, sample_variants, ('tau',))
    with open(VEL_CONFIG) as f:
        vel = yaml.safe_load(f)
    cfg['sims']['root'] = str(tmp_path / 'tsz' / 'sims' / 'stacks_vel')
    cfg['sims']['tau_sources'] = list(sources)
    cfg['figures'].update({k: vel['figures'][k] for k in ('tau_ratio_variant',)})
    cfg['figures']['tau_ratio_sims'] = ['SIM', 'OTHER']
    cfg['figures']['teff_tau_sources'] = list(teff or ['tau'])
    return cfg


def test_vel_config_and_generic_specs():
    with open(VEL_CONFIG) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = VEL_CONFIG
    dcfg, _ = S.data_config(cfg)
    specs = S.tau_source_specs(cfg['sims']['tau_sources'], float(dcfg['conversion']['v_los_km_s']))
    assert list(specs) == ['tau', 'ksz_own', 'ksz_host', 'ksz_smooth5', 'ksz_smooth10', 'ksz_smooth15',
                           'ksz_recon_paper', 'ksz_recon_cal', 'datalike_recon_paper', 'datalike_recon_cal']
    assert specs['ksz_host'] == {'kind': 'generic', 'array': 'tau_ksz_host', 'boot': 'tau_ksz_host_boot',
                                 'scale': 'none', 'sigma': None, 'velocity': 'ksz_host',
                                 'description': specs['ksz_host']['description']}
    assert S.tau_source_arrays(specs['ksz_own']) == ['tau_ksz_own', 'tau_ksz_own_boot', 'vel_sigma_ksz_own',
                                                     'vel_r_own_ksz_own', 'vel_r_host_ksz_own']
    assert all(s['scale'] == 'none' for s in list(specs.values())[1:])
    assert set(cfg['figures']['teff_tau_sources']) <= set(specs)
    assert cfg['output']['tag'] == 'vel' and cfg['sims']['root'] == '{tsz_root}/sims/stacks_vel'
    with open(LENSFIT_CONFIG) as f:
        lf = yaml.safe_load(f)
    assert cfg['lensfit'] == lf['lensfit'] and cfg['sims']['sample_variants'] == lf['sims']['sample_variants']
    # malformed entries
    for e, msg in (({'name': 'x'}, 'needs name and array'), ({'name': 'x', 'array': 'tau_x', 'scale': 'half'},
                                                             'scale one of'),
                   ({'name': 'x', 'array': 'tau_x', 'scale': 'sigma_over_vlos'}, 'sigma is given exactly'),
                   ({'name': 'x', 'array': 'tau_x', 'sigma': 'vel_sigma_x'}, 'sigma is given exactly'),
                   ({'name': 'x', 'array': 'tau_x', 'colour': 'red'}, 'unknown keys'),
                   ({'name': 'tau_ksz', 'array': 'tau_x'}, 'fixed sources'), (3, 'a name or')):
        with pytest.raises(ValueError, match=msg):
            S.tau_source_specs(['tau', e], 300.)
    with pytest.raises(ValueError, match='no repeats'):
        S.tau_source_specs(['tau', {'name': 'x', 'array': 'tau_x'}, {'name': 'x', 'array': 'tau_y'}], 300.)
    assert S.tau_source_kinds(['tau', 'tau_ksz', {'name': 'x', 'array': 'tau_x'}], 300.) == \
        {'tau': 'direct', 'tau_ksz': 'ksz', 'x': 'generic'}


def test_generic_source_equal_to_tau_gives_identical_rows(tmp_path):
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    names = ['sham', 'lensfit', 'lensfit_comoving']
    a = _with_sources(_with_ksz(_sim_arrays({'full': (y_d / 1.25, tau_d / 0.8)}), names), {'same': 1.0})
    _write_sim(str(tmp_path / 'tsz'), 'T', 'SIM_1', a, stacks='stacks_vel')
    res = S.run(_vel_cfg(tmp_path, data_cfg, ['SIM_1'], {'S': names},
                         ['tau', {'name': 'same', 'array': 'tau_same', 'scale': 'none'}], teff=['tau', 'same']))
    for table in ('comparison', 'sim_theta', 'beam', 'mass'):
        by = {}
        for r in res[table]:
            by.setdefault(r['tau_source'], {})[_key(r)] = r
        assert set(by) == {'tau', 'same'} and len(by['tau']) == len(by['same']) > 0, table
        for k, r in by['tau'].items():
            _same(r, by['same'][k])
    assert all(r['tau_source_over_tau'] == pytest.approx(1., rel=1e-14) for r in res['tau_source_over_tau'])
    assert {r['tau_source'] for r in res['tau_source_over_tau']} == {'same'}
    for ts in ('tau', 'same'):
        assert os.path.exists(tmp_path / 'simout' / 'figures' / f'ksz_ratio_sims_t_teff_{ts}.png')
    assert os.path.exists(tmp_path / 'simout' / 'figures' / 'ksz_ratio_sims_t_tau_source_over_tau.png')
    head = (tmp_path / 'simout' / 'ksz_ratio_sims_t_comparison.csv').read_text()
    assert 'same = tau_same (resamples tau_same_boot) as stored' in head and 'Generic tau sources (same)' in head


def test_generic_sigma_over_vlos(tmp_path):
    """sigma_over_vlos multiplies by the central sigma / 300 km/s exactly, and a generic source on tau_ksz with
    sigma_v_los reproduces tau_ksz_v300 row for row."""
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    names = ['sham', 'lensfit', 'lensfit_comoving']
    a = _with_sources(_with_ksz(_sim_arrays({'full': (y_d / 1.25, tau_d / 0.8)}), names, ksz_bin=(0.9,) * 3),
                      {'g': 0.8}, sigma=240.)
    _write_sim(str(tmp_path / 'tsz'), 'T', 'SIM_1', a, stacks='stacks_vel')
    srcs = ['tau', 'tau_ksz', 'tau_ksz_v300',
            {'name': 'g_raw', 'array': 'tau_g', 'scale': 'none', 'velocity': 'g'},
            {'name': 'g_scaled', 'array': 'tau_g', 'scale': 'sigma_over_vlos', 'sigma': 'vel_sigma_g'},
            {'name': 'v300_again', 'array': 'tau_ksz', 'scale': 'sigma_over_vlos', 'sigma': 'sigma_v_los'}]
    res = S.run(_vel_cfg(tmp_path, data_cfg, ['SIM_1'], {'S': names}, srcs))
    by = {}
    for r in res['comparison']:
        by.setdefault(r['tau_source'], {})[_key(r)] = r
    f = 240. / 300.
    for k, r in by['g_raw'].items():
        v = by['g_scaled'][k]
        assert r['tau_source_scale'] == 1. and v['tau_source_scale'] == pytest.approx(f, rel=1e-15)
        assert v['A_tau'] == pytest.approx(r['A_tau'] / f, rel=1e-12)
        assert v['ratio_of_sums_sim'] == pytest.approx(r['ratio_of_sums_sim'] / f, rel=1e-12)
        if r['selection'] == 'full':   # proportional profiles: theta exactly 300 / sigma times
            assert v['theta_sim'] == pytest.approx(r['theta_sim'] / f, rel=1e-10)
        _same(by['tau_ksz_v300'][k], by['v300_again'][k])
    rt = [r for r in res['tau_source_over_tau'] if r['tau_source'] == 'g_scaled' and r['scope'] == 'bin']
    assert rt and all(r['tau_source_over_tau'] == pytest.approx(0.8 * f, rel=1e-12) for r in rt)
    vs = [r for r in res['velocity_sources'] if r['tau_source'] == 'g_scaled' and r['selection'] == 'full']
    assert vs and all(r['sigma_km_s'] == 240. and r['r_own'] == 0.9 and r['r_host'] == 0.7
                      and r['sigma_over_v_los_data'] == pytest.approx(f) for r in vs)
    assert not [r for r in res['velocity_sources'] if r['tau_source'] == 'v300_again']   # no vel_*_ksz arrays


def test_generic_tables_by_hand(tmp_path):
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    names = ['sham', 'lensfit', 'lensfit_comoving']
    nboot = 30
    a = _with_ksz(_sim_arrays({'full': (y_d / 1.25, tau_d / 0.8)}, nboot=nboot), names)
    a = _with_sources(a, {'ksz_own': 0.95, 'datalike_recon_paper': 0.6})
    g = 1 + 0.05 * np.random.default_rng(9).standard_normal(nboot)
    a['tau_ksz_own_boot'] = a['tau_ksz_own_boot'] * g[:, None]
    _write_sim(str(tmp_path / 'tsz'), 'T', 'SIM_1', a, stacks='stacks_vel')
    _write_lensfit(tmp_path, 'S', 'SIM_1', _producer_record())
    srcs = ['tau', {'name': 'ksz_own', 'array': 'tau_ksz_own', 'scale': 'none'},
            {'name': 'datalike_recon_paper', 'array': 'tau_datalike_recon_paper', 'scale': 'none'}]
    res = S.run(_vel_cfg(tmp_path, data_cfg, ['SIM_1'], {'S': names}, srcs))
    # tau_source / tau against a hand computation (variant lensfit, beam nobeam, selection mstar-bin1of3)
    iv, ib, js = 1, 1, SELS.index('mstar-bin1of3')
    tt, ttb = a['tau'][iv, ib, js], a['tau_boot'][iv, ib, js]
    tk, tkb = a['tau_ksz_own'][iv, ib, js], a['tau_ksz_own_boot'][iv, ib, js]
    rows = {(r['scope'], r['range'], r['R0']): r for r in res['tau_source_over_tau']
            if r['tau_source'] == 'ksz_own' and r['variant'] == 'lensfit' and r['beam'] == 'nobeam'
            and r['selection'] == 'mstar-bin1of3'}
    for i, R0 in enumerate(RADII):
        r = rows[('bin', '', f"{R0:g}")]
        hand = tkb[:, i] / ttb[:, i]
        assert r['tau_source_over_tau'] == pytest.approx(0.95, rel=1e-12)
        assert r['p16'] == pytest.approx(np.percentile(hand, 16.), rel=1e-12)
        assert r['p84'] == pytest.approx(np.percentile(hand, 84.), rel=1e-12)
    r = rows[('range', 'outer6', '3 4 5')]
    assert r['tau_source_over_tau'] == pytest.approx(tk.sum() / tt.sum(), rel=1e-12)
    assert r['p84'] == pytest.approx(np.percentile(tkb.sum(1) / ttb.sum(1), 84.), rel=1e-12)
    # the velocity table: the data-like source has no velocity arrays
    assert {r['tau_source'] for r in res['velocity_sources']} == {'ksz_own'}
    # the summary: one row per sample, simulation and variant; every source side by side, from the comparison table
    sm = {r['variant']: r for r in res['source_summary']}
    assert set(sm) == set(names) and len(res['source_summary']) == 3
    for v, r in sm.items():
        for ts in ('tau', 'ksz_own', 'datalike_recon_paper'):
            c = next(x for x in res['comparison'] if x['variant'] == v and x['tau_source'] == ts and
                     x['selection'] == 'full' and x['range'] == 'outer6' and x['map'] == 'nilc-fid')
            assert r[f'theta_sim_{ts}'] == c['theta_sim'] and r[f'A_tau_{ts}'] == c['A_tau']
            assert r[f'data_over_sim_{ts}'] == c['data_over_sim'] and r['A_y'] == c['A_y']
        assert r['theta_ksz_own_over_tau'] == pytest.approx(r['theta_sim_ksz_own'] / r['theta_sim_tau'], rel=1e-14)
        # proportional full-sample profiles: theta of a source scaled by 0.6 is 1/0.6 times the direct one
        assert r['theta_datalike_recon_paper_over_tau'] == pytest.approx(1 / 0.6, rel=1e-10)
    assert sm['lensfit']['calibration_fit'] == 'primary' and sm['sham']['calibration_fit'] == ''
    assert os.path.exists(tmp_path / 'simout' / 'ksz_ratio_sims_t_source_summary.csv')
    js = json.load(open(tmp_path / 'simout' / 'ksz_ratio_sims_t.json'))
    assert js['sims']['T/SIM_1']['tau_names'] == ['ksz_own', 'datalike_recon_paper']
    assert js['tau_source_specs']['ksz_own']['array'] == 'tau_ksz_own'


def test_generic_source_missing_array(tmp_path):
    """A file without a source's arrays skips it (noted); a source in no file stops the run; a profile without its
    resamples is refused."""
    data_cfg, tau_d, y_d, *_ = _build_data(tmp_path)
    names = ['sham', 'lensfit', 'lensfit_comoving']
    prof = {'full': (y_d / 1.25, tau_d / 0.8)}
    root = str(tmp_path / 'tsz')
    _write_sim(root, 'T', 'SIM_1', _with_sources(_with_ksz(_sim_arrays(prof), names), {'g': 0.9}), stacks='stacks_vel')
    _write_sim(root, 'T', 'OTHER_2', _with_sources(_with_ksz(_sim_arrays(prof, seed=3), names), {'h': 0.9}),
               stacks='stacks_vel')
    srcs = ['tau', {'name': 'g', 'array': 'tau_g', 'scale': 'none'}]
    res = S.run(_vel_cfg(tmp_path, data_cfg, ['SIM_1', 'OTHER_2'], {'S': names}, srcs))
    assert 'simulation T/OTHER_2: no tau_g and tau_g_boot in the file: tau source g skipped for this file' in \
        res['notes']
    got = {(r['sim'], r['tau_source']) for r in res['comparison']}
    assert got == {('SIM_1', 'tau'), ('SIM_1', 'g'), ('OTHER_2', 'tau')}
    assert {r['sim'] for r in res['tau_source_over_tau']} == {'SIM_1'}
    # the sigma of a scaled source missing from one file: skipped there too
    srcs2 = ['tau', {'name': 'g2', 'array': 'tau_g', 'scale': 'sigma_over_vlos', 'sigma': 'vel_sigma_h'}]
    with pytest.raises(ValueError, match=r'tau source g2 \(tau_g, tau_g_boot, vel_sigma_h\) is in none of the 2'):
        S.run(_vel_cfg(tmp_path, data_cfg, ['SIM_1', 'OTHER_2'], {'S': names}, srcs2))
    # a source in no file
    with pytest.raises(ValueError, match=r'tau source nope \(tau_nope, tau_nope_boot\) is in none of the 2'):
        S.run(_vel_cfg(tmp_path, data_cfg, ['SIM_1', 'OTHER_2'], {'S': names},
                       ['tau', {'name': 'nope', 'array': 'tau_nope', 'scale': 'none'}]))
    # a profile without its resamples
    bad = _with_sources(_with_ksz(_sim_arrays(prof), names), {'g': 0.9})
    del bad['tau_g_boot']
    np.savez(tmp_path / 'bad.npz', **bad)
    with pytest.raises(ValueError, match='tau_g and tau_g_boot come together'):
        S.load_sim(str(tmp_path / 'bad.npz'), RADII, ['tau_g', 'tau_g_boot'])
    assert 'tau_g' not in S.load_sim(str(tmp_path / 'bad.npz'), RADII)['arrays']   # read only when wanted
