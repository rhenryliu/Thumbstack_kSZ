"""Tests of desi/spec_Y3/tsz_mass_tail.py (step A of the mass-tail test): the ratio-of-ratios error with a shared term
against a Monte Carlo, the sum temperature, and end to end on synthetic data and simulation files: a deficit planted in
the top third only is recovered there (Q_y = the planted factor, Q_tau = 1), a uniform deficit gives a flat ratio
(Q = 1), the shared random term enters the data error, the companion file's extra tau is used only when it matches,
and a missing simulation set is listed. The data loaders themselves are tested in tests/test_tsz_ksz_ratio_sims.py;
here the data dictionaries are synthetic (the run's load_data and fit_data are replaced) on top of the real data
CSV/JSON of its fixture.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import os
import sys

import numpy as np
import pytest
import yaml

HERE = os.path.dirname(__file__)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'desi', 'spec_Y3'))
import tsz_ksz_ratio as R  # noqa: E402
import tsz_mass_tail as M  # noqa: E402
import test_tsz_ksz_ratio_sims as T  # noqa: E402  (fixture helpers)

CONFIG = os.path.join(HERE, '..', 'desi', 'spec_Y3', 'configs', 'tsz', 'mass_tail_thirds.yaml')


def test_double_ratio_against_monte_carlo():
    rng = np.random.default_rng(1)
    a, b, c, d = 2.0, 4.0, 3.0, 5.0
    Cab = np.array([[0.02**2 * a * a, 0.6 * 0.02 * 0.03 * a * b], [0.6 * 0.02 * 0.03 * a * b, 0.03**2 * b * b]])
    Ccd = np.diag([(0.01 * c)**2, (0.015 * d)**2])
    q = M.double_ratio(a, b, Cab, c, d, Ccd)
    assert q['Q'] == pytest.approx((a / b) / (c / d), rel=1e-14)
    n = 400000
    ab = rng.multivariate_normal([a, b], Cab, n)
    cd = rng.multivariate_normal([c, d], Ccd, n)
    Qs = (ab[:, 0] / ab[:, 1]) / (cd[:, 0] / cd[:, 1])
    assert q['err'] == pytest.approx(np.std(Qs), rel=0.02)
    # the data piece alone, and the shared term lowering it
    Qd = (ab[:, 0] / ab[:, 1]) / (c / d)
    assert q['err_data'] == pytest.approx(np.std(Qd), rel=0.02)
    q0 = M.double_ratio(a, b, np.diag(np.diag(Cab)), c, d, Ccd)
    assert q0['err_data'] > q['err_data'] and q['relvar_shared_data'] == pytest.approx(-2 * Cab[0, 1] / (a * b))


def test_sum_temperature_by_hand():
    rng = np.random.default_rng(3)
    yd, td = np.array([3., 2., 1.]) * 1e-8, np.array([4., 3., 2.]) * 1e-5
    Cy, Ct = np.diag((0.1 * yd)**2), np.diag((0.2 * td)**2)
    ys, ts = 2 * yd, 1.5 * td
    yb = ys * (1 + 0.05 * rng.standard_normal((50, 3)))
    tb = ts * (1 + 0.05 * rng.standard_normal((50, 3)))
    r = M.sum_temperature(yd, Cy, td, Ct, ys, yb, ts, tb)
    assert r['theta_data'] == pytest.approx(yd.sum() / td.sum(), rel=1e-14)
    assert r['ratio'] == pytest.approx(1.5 / 2, rel=1e-12)
    rel = np.sqrt(np.sum(Cy) / yd.sum()**2 + np.sum(Ct) / td.sum()**2)
    assert r['theta_data_err'] == pytest.approx(r['theta_data'] * rel, rel=1e-12)
    assert r['theta_sim_err'] == pytest.approx(np.std(yb.sum(1) / tb.sum(1), ddof=1), rel=1e-12)


##################################################################################
# end to end

SEL_LIST = ['full', 'mstar-bin0of3', 'mstar-bin1of3', 'mstar-bin2of3']


def _synthetic_data(factors_y, factors_tau, sim_prof, n_y=100, n_tau=10000):
    """Data dictionaries (the shape of tsz_ksz_ratio_sims.load_data's) with y_d = f_y y_s and tau_d = f_tau tau_s per
    selection, the simulation's central sham profiles; and the matching fit_ratio results."""
    data, fits = {}, {}
    for sel in SEL_LIST:
        ys, ts = sim_prof[sel]
        y, tau = factors_y[sel] * ys, factors_tau[sel] * ts
        Cy, Ct = T._cov(3, 0.1 * np.abs(ys), rho=0.3), T._cov(3, 0.15 * np.abs(ts), rho=0.2)   # errors of the simulated size
        data[('S', sel, 'nilc-fid')] = {'cat': 'CAT', 'zero_v': 'subset_mean', 'y': y, 'Cy': Cy, 'n_y': n_y,
                                        'tau': tau, 'Ct': Ct, 'n_tau': n_tau, 'radii': T.RADII.copy(),
                                        'cross': None, 'records': {}}
        f = R.fit_ratio(y, Cy, tau, Ct, n_y=n_y, n_tau=n_tau)
        fits[('S', sel, 'nilc-fid', 'outer6')] = f
    return data, fits


def _setup(tmp_path, monkeypatch, factors_y, factors_tau, companion='same'):
    data_cfg, *_ = T._build_data(tmp_path)
    prof = {sel: (np.array([4e-8, 3e-8, 2e-8]) * (1 + 0.3 * i), np.array([5e-5, 4e-5, 3e-5]) * (1 + 0.1 * i))
            for i, sel in enumerate(SEL_LIST)}
    names = ['sham', 'sham_thirds_scatter0.2', 'lensfit']
    a = T._with_ksz(T._sim_arrays(prof), names)
    root = str(tmp_path / 'tsz')
    T._write_sim(root, 'T', 'FLAMINGO_L1_m9_1', a, stacks='stacks_lensfit')
    if companion:
        b = T._with_sources(a, {'datalike_recon_paper': 0.9}, vel=False)
        if companion == 'differ':
            b['y'] = b['y'] * 1.01
        T._write_sim(root, 'T', 'FLAMINGO_L1_m9_1', b, stacks='stacks_vel')
    # sham profiles (variant 0, beam1.6) as the data's reference
    sim_prof = {sel: (a['y'][0, 0, i], a['tau'][0, 0, i]) for i, sel in enumerate(SEL_LIST)}
    data, fits = _synthetic_data(factors_y, factors_tau, sim_prof)
    monkeypatch.setattr(M.RS, 'load_data', lambda *args, **kw: (data, {}))
    monkeypatch.setattr(M.RS, 'fit_data', lambda *args, **kw: (fits, [{}] * len(fits)))
    rnd = tmp_path / 'random.npz'
    Cr = np.diag([1e-20, 2e-20, 3e-20])
    np.savez(rnd, map_tags=np.array(['nilc-fid']), RApArcmin=T.RADII, cov_jk=Cr)
    with open(CONFIG) as f:
        cfg = yaml.safe_load(f)
    cfg['output'].update(out_dir=str(tmp_path / 'out'), figure_copy_dir=None)
    cfg['data'].update(config=data_cfg, random_stack=str(rnd), mass_stats={})
    cfg['sims'].update(sample_target={'S': 'T'}, labels={'T': ['FLAMINGO_L1_m9_1']})
    cfg['sims']['sets'] = [
        {'name': 'lensfit', 'root': str(tmp_path / 'tsz' / 'sims' / 'stacks_lensfit'),
         'file': '{root}/{target}/{sim_label}.npz',
         'companion': str(tmp_path / 'tsz' / 'sims' / 'stacks_vel' / '{target}' / '{sim_label}.npz'),
         'variants': {'S': ['sham', 'lensfit']}},
        {'name': 'tail', 'root': str(tmp_path / 'tsz' / 'sims' / 'tail'), 'file': '{root}/{target}/{sim_label}.npz',
         'variants': {'S': ['tail']}}]
    cfg['sims']['tau_sources'] = ['tau', 'tau_ksz_v300',
                                  {'name': 'datalike_recon_paper', 'array': 'tau_datalike_recon_paper',
                                   'scale': 'none'}]
    cfg['reproduce'] = {}
    cfg['figures'].update(sims=['FLAMINGO_L1_m9'], variants=['sham', 'lensfit'])
    cfg['_config_path'] = 'test'
    return cfg, a, Cr


def _rr(res, variant='sham', ts='tau'):
    return next(r for r in res['ratio_of_ratios'] if r['variant'] == variant and r['tau_source'] == ts)


def test_planted_top_third_deficit(tmp_path, monkeypatch):
    fy = {'full': 0.8, 'mstar-bin0of3': 1.0, 'mstar-bin1of3': 1.0, 'mstar-bin2of3': 0.5}
    ft = {s: 1.0 for s in SEL_LIST}
    cfg, a, Cr = _setup(tmp_path, monkeypatch, fy, ft)
    res = M.run(cfg)
    rows = {(r['selection'], r['variant'], r['tau_source']): r for r in res['rows']}
    for sel in SEL_LIST:
        r = rows[(sel, 'sham', 'tau')]
        assert r['y_sum_ratio'] == pytest.approx(fy[sel], rel=1e-12)
        assert r['tau_sum_ratio'] == pytest.approx(1.0, rel=1e-12)
        assert r['A_y'] == pytest.approx(fy[sel], rel=1e-10)    # proportional profiles: GLS = sum ratio
        assert r['flag_y_gls_vs_sum'] == ''
        assert r['T_sum_ratio'] == pytest.approx(fy[sel], rel=1e-12)
    q = _rr(res)
    assert q['Q_y'] == pytest.approx(0.5, rel=1e-12) and q['Q_tau'] == pytest.approx(1.0, rel=1e-12)
    assert q['Q_T'] == pytest.approx(0.5, rel=1e-12)
    # the shared random term: 1^T C_r 1 over the range, lowering the data error
    assert q['shared_random_var_y'] == pytest.approx(np.sum(Cr), rel=1e-12)
    assert q['Q_y_err_data_without_shared'] > q['Q_y_err_data']
    # its value by hand
    top, bot = rows[('mstar-bin2of3', 'sham', 'tau')]['_sums'], rows[('mstar-bin0of3', 'sham', 'tau')]['_sums']
    rv = top['Vyd'] / top['yd']**2 + bot['Vyd'] / bot['yd']**2 - 2 * np.sum(Cr) / (top['yd'] * bot['yd'])
    assert q['Q_y_err_data'] == pytest.approx(0.5 * np.sqrt(rv), rel=1e-10)
    # outputs, the companion's data-like tau used (it matches), the tail set listed as missing
    assert {r['tau_source'] for r in res['rows']} == {'tau', 'tau_ksz_v300', 'datalike_recon_paper'}
    assert rows[('full', 'sham', 'datalike_recon_paper')]['tau_sum_ratio'] == pytest.approx(1 / 0.9, rel=1e-12)
    assert any('set tail' in m and 'does not exist' in m for m in res['missing'])
    for name in ('rows', 'ratio_of_ratios', 'thirds'):
        assert os.path.exists(tmp_path / 'out' / f'{name}.csv') and os.path.exists(tmp_path / 'out' / f'{name}.md')
    assert os.path.exists(tmp_path / 'out' / 'figures' / 'mass_tail_thirds_S.png')
    assert os.path.exists(tmp_path / 'out' / 'missing.md') and os.path.exists(tmp_path / 'out' / 'README.md')
    sim_th = [t for t in res['thirds'] if t['side'] == 'simulation' and t['variant'] == 'sham']
    assert [t['n_third'] for t in sim_th] == [int(a['n_halo'][0, i]) for i in (1, 2, 3)]


def test_uniform_deficit_is_flat(tmp_path, monkeypatch):
    fy = {s: 0.35 for s in SEL_LIST}
    ft = {s: 1.2 for s in SEL_LIST}
    cfg, *_ = _setup(tmp_path, monkeypatch, fy, ft)
    res = M.run(cfg)
    for q in res['ratio_of_ratios']:
        assert q['Q_y'] == pytest.approx(1.0, rel=1e-12) and q['Q_tau'] == pytest.approx(1.0, rel=1e-12)
        assert q['Q_T'] == pytest.approx(1.0, rel=1e-12) and abs(q['Q_y_nsigma_from_1']) < 1e-9
    r = next(r for r in res['rows'] if r['selection'] == 'mstar-bin1of3' and r['tau_source'] == 'tau')
    assert r['y_sum_ratio'] == pytest.approx(0.35) and r['tau_sum_ratio'] == pytest.approx(1.2)


def test_companion_mismatch_skips_its_tau(tmp_path, monkeypatch):
    fy = {s: 0.5 for s in SEL_LIST}
    cfg, *_ = _setup(tmp_path, monkeypatch, fy, {s: 1. for s in SEL_LIST}, companion='differ')
    res = M.run(cfg)
    assert {r['tau_source'] for r in res['rows']} == {'tau', 'tau_ksz_v300'}
    assert any('companion' in m and 'differs' in m for m in res['missing'])
    assert any('datalike_recon_paper skipped' in m for m in res['missing'])


def test_another_samples_calibrated_variant_refused(tmp_path, monkeypatch):
    cfg, *_ = _setup(tmp_path, monkeypatch, {s: 1. for s in SEL_LIST}, {s: 1. for s in SEL_LIST})
    cfg['sims']['sample_target']['S2'] = 'T'
    cfg['sims']['sets'][0]['variants'] = {'S': ['sham', 'lensfit_S2'], 'S2': ['sham', 'lensfit_S2']}
    with pytest.raises(ValueError, match="S lists another sample's calibrated variants"):
        M.run(cfg)
    cfg['sims']['sets'][0]['variants'] = {'S': ['sham', 'lensfit'], 'S2': ['sham', 'lensfit']}
    with pytest.raises(ValueError, match="share the target T"):
        M.run(cfg)
    M.check_set_variants({'name': 'x', 'variants': {'A': ['lensfit'], 'B': ['lensfit']}}, {'A': 'T1', 'B': 'T2'})


def test_config_is_valid():
    with open(CONFIG) as f:
        cfg = yaml.safe_load(f)
    cfg['_config_path'] = CONFIG
    dcfg, zv = M.RS.data_config(cfg)
    assert zv == 'subset_mean' and cfg['data']['range'] in [g['name'] for g in dcfg['ranges']]
    M.RS.tau_source_specs(cfg['sims']['tau_sources'], float(dcfg['conversion']['v_los_km_s']))
    v = cfg['sims']['sets'][0]['variants']
    assert set(v) == set(dcfg['samples']) == set(cfg['sims']['sample_target'])
    assert 'lensfit_LRG_z4' not in v['LRG_z3'] and 'lensfit_LRG_z3' not in v['LRG_z4']


def test_low_snr_flags():
    """A near-zero and a negative input are flagged and their n-sigma left empty; a clean one is not."""
    q = M.double_ratio(1.0, 0.01, np.diag([0.01, 0.02**2]), 1.0, 1.0, np.diag([1e-4, 1e-4]))
    assert 'data denominator' in q['flag']
    q = M.double_ratio(1.0, -0.28, np.diag([0.01, 0.53**2]), 1.0, 1.0, np.diag([1e-4, 1e-4]))
    assert 'data denominator = -0.28' in q['flag'] and q['Q'] < 0
    assert M.double_ratio(1.0, 2.0, np.diag([0.01, 0.01]), 1.0, 1.0, np.diag([1e-4, 1e-4]))['flag'] == ''
    rng = np.random.default_rng(5)
    yd, td = np.array([1., 1., 1.]) * 1e-8, np.array([1., -1., 0.05]) * 1e-5   # sum(tau) = 0.05e-5, sigma 0.17e-5
    r = M.sum_temperature(yd, np.diag((0.1 * yd)**2), td, np.diag([1e-12] * 3), 2 * yd,
                          2 * yd * (1 + 0.05 * rng.standard_normal((40, 3))), np.array([1., 1., 1.]) * 1e-5,
                          np.array([1., 1., 1.]) * 1e-5 * (1 + 0.05 * rng.standard_normal((40, 3))))
    assert 'data sum tau' in r['flag']
    # simulated resamples of sum(y)/sum(tau) changing sign: flagged, no log variance
    tb = np.tile([1e-6, -1e-6, 0.], (40, 1)) + 1e-7 * rng.standard_normal((40, 3))
    r = M.sum_temperature(yd, np.diag((0.1 * yd)**2), np.ones(3) * 1e-5, np.diag([1e-14] * 3), 2 * yd,
                          np.tile(2 * yd, (40, 1)), np.array([1e-6, -1e-6, 1e-8]), tb)
    assert 'change sign' in r['flag'] and np.isnan(r['relvar_sim'])


def test_low_snr_end_to_end_and_reproduce_stops(tmp_path, monkeypatch):
    """A bottom third with y near zero: Q_y flagged and its n-sigma empty; the reproduce check stops on a mismatch."""
    fy = {'full': 0.5, 'mstar-bin0of3': 0.01, 'mstar-bin1of3': 0.5, 'mstar-bin2of3': 0.5}
    cfg, a, _ = _setup(tmp_path, monkeypatch, fy, {s: 1. for s in SEL_LIST})
    res = M.run(cfg, figures=False)
    q = _rr(res)
    assert 'data denominator' in q['Q_y_flag'] and q['Q_y_nsigma_from_1'] is None and q['Q_T_nsigma_from_1'] is None
    assert q['Q_tau_flag'] == '' and q['Q_tau_nsigma_from_1'] is not None
    bot = next(r for r in res['rows'] if r['selection'] == 'mstar-bin0of3' and r['tau_source'] == 'tau'
               and r['variant'] == 'sham')
    assert 'data sum y' in bot['low_snr_flag']
    # reproduce: a reference that differs stops the run, one that matches passes, none matched stops
    full = next(r for r in res['rows'] if r['selection'] == 'full' and r['variant'] == 'sham' and r['tau_source'] == 'tau')
    ref = tmp_path / 'ref.csv'
    head = 'sample,selection,map,range,beam,sim,variant,tau_source,A_y,A_tau\n'
    line = lambda ay: (f"S,full,nilc-fid,outer6,beam1.6,{full['sim']},sham,tau,{ay},"
                       f"{M.RS.csv_string(full['A_tau'])}\n")
    ref.write_text(head + line(M.RS.csv_string(full['A_y'])))
    cfg['reproduce'] = {'comparison_csv': str(ref)}
    assert all(r['equal'] for r in M.run(cfg, figures=False)['reproduce'])
    ref.write_text(head + line('0.123'))
    with pytest.raises(ValueError, match='1 differ'):
        M.run(cfg, figures=False)
    ref.write_text(head)
    with pytest.raises(ValueError, match='none matched'):
        M.run(cfg, figures=False)
