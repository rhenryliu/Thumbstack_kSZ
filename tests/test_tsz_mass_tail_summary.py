"""Tests of desi/spec_Y3/tsz_mass_tail_summary.py on synthetic tail stacks, tail_fits/cluster-cut/shares tables and
synthetic data dictionaries (load_data replaced; the data loaders are tested in tests/test_tsz_ksz_ratio_sims.py): the
fit-name mapping, planted data/simulation ratios, the three consistency criteria and the headline range, the per-third
calibration read from the tail stacks' slot 0, missing variants listed, and the cluster and shares tables.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import csv
import json
import os
import sys

import numpy as np
import pytest
import yaml

HERE = os.path.dirname(__file__)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'desi', 'spec_Y3'))
import tsz_mass_tail_summary as MS  # noqa: E402
import test_tsz_ksz_ratio_sims as T  # noqa: E402

CONFIG = os.path.join(HERE, '..', 'desi', 'spec_Y3', 'configs', 'tsz', 'mass_tail_summary.yaml')
VARIANTS = ['base', 'centrals', 'cap1e14', 'mask']
FITS = ['paper', 'lensfit', 'lensfit_comoving', 'lensfit_third0', 'lensfit_third1', 'lensfit_third2']
SELS = ['full', 'mstar-bin0of3', 'mstar-bin1of3', 'mstar-bin2of3']
Y0, TAU0 = np.array([4e-8, 3e-8, 2e-8]), np.array([5e-5, 4e-5, 3e-5])
TAU_FACTOR = {'base': 1., 'centrals': 1., 'cap1e14': 2., 'mask': 1.}
Y_FACTOR = {'base': 1., 'centrals': 0.7, 'cap1e14': 0.5, 'mask': 0.9}


def test_fit_key_mapping():
    assert MS.fit_key('paper', 'S', ['S']) == ''
    assert MS.fit_key('lensfit', 'S', ['S']) == 'primary'
    assert MS.fit_key('lensfit_comoving', 'S', ['S']) == 'comoving_matched'
    assert MS.fit_key('lensfit_third2', 'S', ['S']) == 'mstar-bin2of3'
    two = ['LRG_z3', 'LRG_z4']
    assert MS.fit_key('lensfit_LRG_z3', 'LRG_z3', two) == 'primary'
    assert MS.fit_key('lensfit_LRG_z4', 'LRG_z3', two) is None      # never another sample's fit
    assert MS.fit_key('lensfit_comoving_LRG_z4', 'LRG_z4', two) == 'comoving_matched'
    assert MS.short_fit('lensfit_comoving_LRG_z4', 'LRG_z4', two) == 'lensfit_comoving'
    assert MS.tau_within(1.0, 0.1, 1.05, 0.5, 'data') and not MS.tau_within(1.0, 0.1, 1.2, 0.5, 'data')
    assert MS.tau_within(1.0, 0.1, 1.2, 0.5, 'combined')


def _tail_npz(path):
    nv, nf, ns, nb = len(VARIANTS), len(FITS), len(SELS), 20
    rng = np.random.default_rng(1)
    y = np.full((nv, nf, ns, 3), np.nan)
    tau = np.full((nv, nf, ns, 3), np.nan)
    nh = np.zeros((nv, nf, ns), int)
    for i, v in enumerate(VARIANTS):
        for j, f in enumerate(FITS):
            for k, s in enumerate(SELS):
                if f.startswith('lensfit_third') and k != 0:
                    continue   # third fits: slot 0 only
                th = 3. if f.startswith('lensfit_third') else 1.   # marks the third-calibrated values
                y[i, j, k], tau[i, j, k] = Y_FACTOR[v] * Y0 * (1 + 0.2 * k) * th, TAU_FACTOR[v] * TAU0 * (1 + 0.1 * k)
                nh[i, j, k] = 1000 + 10 * i + k
    yb = y[:, :, :, None, :] * (1 + 0.02 * rng.standard_normal((nv, nf, ns, nb, 3)))
    tb = tau[:, :, :, None, :] * (1 + 0.02 * rng.standard_normal((nv, nf, ns, nb, 3)))
    np.savez(path, R_arcmin=T.RADII, variants=np.array(VARIANTS), fits=np.array(FITS), selections=np.array(SELS),
             y=y, y_boot=yb, tau=tau, tau_boot=tb, n_halo=nh, density=np.full((nv, nf), 5e-4), y_sum=y.sum(-1),
             tau_sum=tau.sum(-1), sum_mask_R0_min=np.float64(2.875), beam=np.array('beam1.6'))


def _write_csv(path, rows):
    keys = list(rows[0])
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def _setup(tmp_path, monkeypatch, y_data=0.4):
    data_cfg, *_ = T._build_data(tmp_path)
    root = tmp_path / 'tail'
    os.makedirs(root / 'stacks' / 'T')
    _tail_npz(root / 'stacks' / 'T' / 'FLAMINGO_L1_m9_1.npz')
    fam = {'base': {'cap': True, 'centrals': True, 'mask': True}, 'centrals': {'centrals': False},
           'cap1e14': {'cap': True}, 'mask': {'mask': True}}
    fits = []
    for v in VARIANTS:
        for fk in ('primary', 'comoving_matched', 'mstar-bin0of3', 'mstar-bin1of3', 'mstar-bin2of3'):
            fits.append({'sample': 'S', 'sim': 'FLAMINGO_L1_m9_1', 'variant': v, 'fit': fk, 'n_best': 1e-3,
                         'n_lo': 9e-4, 'n_hi': 1.1e-3, 'chi2': 4.0, 'dof': 5, 'pte': 0.5,
                         'calibrated': str(v != 'mask'), 'within_dchi2_1': json.dumps(fam[v]), 'n_halo': 1000,
                         'sat_frac': 0.25, 'fof_mean_log10': 13.0, 'fof_log10_mean': 13.3, 'fof_p90_log10': 13.7,
                         'fof_p99_log10': 14.3, 'm500c_mean_log10': 12.8, 'm500c_log10_mean': 13.0,
                         'm500c_p90_log10': 13.4, 'm500c_p99_log10': 14.0})
    os.makedirs(root / 'summary')
    _write_csv(root / 'summary' / 'tail_fits.csv', fits)
    _write_csv(root / 'summary' / 'tail_cluster_cut.csv', [
        {'target': 'T', 'sim': 'FLAMINGO_L1_m9_1', 'selection': 'paper', 'radius_arcmin': 5.0,
         'm500c_min_msun': 2.3e14, 'kept_fraction': 0.98, 'y_ratio': 0.7, 'y_ratio_boot_std': 0.03, 'tau_ratio': 0.9,
         'tau_ratio_boot_std': 0.01}])
    _write_csv(root / 'summary' / 'tail_shares.csv', [
        {'target': 'T', 'sim': 'FLAMINGO_L1_m9_1', 'selection': 'paper', 'signal': s, 'mass': 'fof',
         'log10_m_half': m, 'total': 1., 'check_pass': True} for s, m in (('y', 14.1), ('tau', 13.4), ('ds', 13.3))])
    dsum = tmp_path / 'noclusters_summary.csv'
    _write_csv(dsum, [{'sample': 'S', 'selection': 'nocl-all-dz0.1-r10', 'fraction_removed_data': 0.01,
                       'y_kept_over_all (nilc-fid-cb1.6-t8400-11400)': 0.97, 'y_err': 0.004,
                       'tau_kept_over_all (catalogue_mean)': 0.95, 'tau_err (catalogue_mean)': 0.02,
                       'tau_kept_over_all (subset_mean)': 0.96, 'tau_err (subset_mean)': 0.02}])
    # data: y = y_data x the base 'lensfit' simulation (full and thirds), tau = the base simulation's
    data = {}
    for k, s in enumerate(SELS):
        ys, ts = Y0 * (1 + 0.2 * k), TAU0 * (1 + 0.1 * k)
        y, tau = y_data * ys, ts.copy()
        data[('S', s, 'nilc-fid')] = {'y': y, 'Cy': T._cov(3, 0.05 * ys, rho=0.3), 'n_y': 100, 'tau': tau,
                                      'Ct': T._cov(3, 0.05 * ts, rho=0.2), 'n_tau': 10000, 'radii': T.RADII.copy()}
    monkeypatch.setattr(MS.RS, 'load_data', lambda *a, **kw: (data, {}))
    with open(CONFIG) as f:
        cfg = yaml.safe_load(f)
    cfg['output'].update(out_dir=str(tmp_path / 'out'), figure_copy_dir=None)
    cfg['data'].update(config=data_cfg, maps=['nilc-fid'], clusters_summary=str(dsum))
    cfg['sims'].update(sample_target={'S': 'T'}, labels={'T': ['FLAMINGO_L1_m9_1', 'FLAMINGO_fgas-8sigma_1']},
                       stacks=str(root / 'stacks' / '{target}' / '{sim_label}.npz'),
                       fits_csv=str(root / 'summary' / 'tail_fits.csv'),
                       cluster_cut_csv=str(root / 'summary' / 'tail_cluster_cut.csv'),
                       shares_csv=str(root / 'summary' / 'tail_shares.csv'))
    cfg['headline'].update(also_map=None, sims=['FLAMINGO_L1_m9'],
                           variants=['base', 'centrals', 'cap1e14', 'mask', 'mask_x2'])
    cfg['thirds_samples'] = ['S']
    cfg['_config_path'] = 'test'
    return cfg


def test_summary_end_to_end(tmp_path, monkeypatch):
    cfg = _setup(tmp_path, monkeypatch)
    res = MS.run(cfg)
    by = {(r['variant'], r['fit']): r for r in res['rows']}
    assert len(res['rows']) == len(VARIANTS) * 3      # paper, lensfit, lensfit_comoving; third fits elsewhere
    for v in VARIANTS:
        r = by[(v, 'lensfit')]
        assert r['y_ratio'] == pytest.approx(0.4 / Y_FACTOR[v], rel=1e-12)
        assert r['tau_ratio'] == pytest.approx(1 / TAU_FACTOR[v], rel=1e-12)
        assert r['sim_y_over_base'] == pytest.approx(Y_FACTOR[v], rel=1e-12)
        assert r['sim_tau_over_base'] == pytest.approx(TAU_FACTOR[v], rel=1e-12)
        assert r['n_best'] == 1e-3 and r['sat_frac'] == 0.25 and r['chi2'] == 4.0
    # the criteria: base passes; centrals fails its family flag; cap1e14 fails tau; mask is not calibrated
    assert by[('base', 'lensfit')]['consistent'] is True
    assert by[('centrals', 'lensfit')]['lens_flag_all'] is False and not by[('centrals', 'lensfit')]['consistent']
    assert by[('cap1e14', 'lensfit')]['tau_within'] is False and not by[('cap1e14', 'lensfit')]['consistent']
    assert by[('mask', 'lensfit')]['calibrated'] is False and not by[('mask', 'lensfit')]['consistent']
    assert by[('base', 'paper')]['consistent'] is False and by[('base', 'paper')]['calibrated'] is None
    rng = res['headline_range'][0]
    assert rng['n_consistent'] == 1 and rng['consistent_variants'] == 'base'
    assert rng['y_ratio_min'] == rng['y_ratio_max'] == pytest.approx(0.4, rel=1e-12)
    # the lensing criteria alone: base and cap1e14 (centrals fails its family, mask is not calibrated)
    assert rng['n_lensing_only'] == 2 and rng['lensing_only_variants'] == 'base cap1e14'
    assert rng['y_ratio_max_lensing_only'] == pytest.approx(0.4 / 0.5, rel=1e-12)
    assert any('headline variant mask_x2' in m for m in res['missing'])
    # a headline variant absent from the files: listed as missing in the headline; the absent simulation file listed
    hm = next(h for h in res['headline'] if h['variant'] == 'mask_x2')
    assert hm['status'] == 'missing' and hm['y_ratio'] is None
    assert any('FLAMINGO_fgas-8sigma_1' in m and 'missing' in m for m in res['missing'])
    # thirds: the full-sample calibration's third k and the third-calibrated sample's slot 0
    th = {(r['variant'], r['third']): r for r in res['thirds']}
    for k, sel in enumerate(MS.THIRDS):
        r = th[('base', sel)]
        assert r['y_ratio_fullcal'] == pytest.approx(0.4, rel=1e-12)
        # the slot-0 profile is 3 x the 'full' selection's (1 + 0.2 * 0) of the fixture against the data third's
        assert r['y_ratio_thirdcal'] == pytest.approx(0.4 * (1 + 0.2 * (k + 1)) / 3., rel=1e-12)
        assert r['n_halo_thirdcal'] == 1000 and r['n_best_third'] == 1e-3
    # cluster cut and shares
    sides = {r['side'].split()[0] for r in res['cluster_cut']}
    assert sides == {'data', 'simulation'}
    d = next(r for r in res['cluster_cut'] if r['side'].startswith('data'))
    assert d['radius_arcmin'] == 10. and d['y_kept_over_all'] == 0.97 and d['tau_kept_over_all_subset_mean'] == 0.96
    s = next(r for r in res['cluster_cut'] if r['side'].startswith('simulation'))
    assert s['fraction_removed'] == pytest.approx(0.02) and s['sample'] == 'S'
    assert res['shares'] == [{'target': 'T', 'sim': 'FLAMINGO_L1_m9_1', 'selection': 'paper', 'mass': 'fof',
                              'log10_m_half_y': 14.1, 'log10_m_half_tau': 13.4, 'log10_m_half_ds': 13.3}]
    for name in ('rows', 'headline', 'headline_range', 'thirds', 'cluster_cut', 'shares'):
        assert os.path.exists(tmp_path / 'out' / f'{name}.csv')
    assert os.path.exists(tmp_path / 'out' / 'figures' / 'mass_tail_summary_S.png')


def test_tau_within_combined_mode(tmp_path, monkeypatch):
    cfg = _setup(tmp_path, monkeypatch)
    cfg['headline']['tau_within'] = 'combined'
    res = MS.run(cfg, figures=False)
    r = next(x for x in res['rows'] if x['variant'] == 'cap1e14' and x['fit'] == 'lensfit')
    assert r['tau_within'] is False   # 0.5 against errors of a few per cent: fails either way


def test_config_is_valid():
    with open(CONFIG) as f:
        cfg = yaml.safe_load(f)
    assert cfg['headline']['map'] in cfg['data']['maps'] and cfg['headline']['also_map'] in cfg['data']['maps']
    assert set(cfg['sims']['sample_target']) == {'LRG_z1', 'LRG_z2', 'LRG_z3', 'LRG_z4', 'BGS'}
    assert cfg['headline']['tau_within'] in ('data', 'combined')
