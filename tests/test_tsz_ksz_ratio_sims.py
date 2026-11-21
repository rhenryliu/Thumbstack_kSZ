"""Tests of desi/spec_Y3/tsz_ksz_ratio_sims.py: the simulation theta (exact for y = theta0 tau whatever the
covariances, equal to tsz_ksz_ratio.fit_ratio otherwise), its bootstrap summary against a hand computation, the
amplitude fits and the data/simulation errors, and end to end on synthetic data inputs (made with tsz_ksz_ratio.run,
as in tests/test_tsz_ksz_ratio.py) and synthetic simulation files of the fixed schema: amplitudes recovered and
data/simulation = A_y/A_tau, string-indexed lookups that survive permuted axes, a radii mismatch refused, the beam table
on a known pair, the data check against the data CSV, missing files skipped and the dry run.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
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


def _build_data(tmp_path, theta_d=8e-4):
    """Data inputs as tests/test_tsz_ksz_ratio.py, one sample 'S' (full + mstar-bin0of3); the full sample's y is
    exactly theta_d times its tau. Writes the data CSV/JSON with tsz_ksz_ratio.run and returns the data config path
    and the full sample's tau and y."""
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
    dcfg['samples'] = {'S': {'cat': 'CAT', 'sub': '', 'r_V': 0.65, 'catalogue': str(catalogue)}}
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


def _write_sim(root, target, label, arrays, side=None):
    d = os.path.join(root, 'sims', 'stacks', target)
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
