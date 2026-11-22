"""Tests of tsz_planck_dust_sims.py (the data's 5' CAP y against the simulations) on synthetic files of the real layouts:
data = 0.4 x simulation (the y maps 0.4 and 0.3 x) is recovered by the per-aperture ratios, the sum ratio, the R = 15'
ratio and the GLS amplitude, with every error computed independently here; mismatched or absent filter records raise;
missing and empty inputs are skipped and listed; key sources on their own radii (the explicit-CMB export) are placed by
radius and checked for length. Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import csv
import json
import os
import sys

import numpy as np
import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), '..')
SPEC = os.path.join(ROOT, 'desi', 'spec_Y3')
sys.path.insert(0, ROOT)
sys.path.insert(0, SPEC)

import tsz_planck_dust_sims as PDS  # noqa: E402

RADII = np.array([5., 7., 9., 11., 13., 15.])
DEF = ("ThumbStack 'diskring' ...: on a 0.25' CEA stamp centred on the object; disk r <= R, ring R < r <= sqrt(2) R")
SIM_Y = np.array([2., 4., 6., 7.5, 8.5, 9.]) * 1e-12     # y x sr
N_BOOT = 400
H6, H5 = (200 - 6 - 2) / 199, (200 - 5 - 2) / 199     # Hartlap factors for 6 and 5 bins, 200 patches
CIB = 'nilc-cib_b1.6_T24.0-cb5-t8400-11400'


def write_sim(path, y=SIM_Y, beam_text="5.0' FWHM Gaussian exp(-l^2 sigma^2 / 2) on the unbeamed fields",
              filter_type='diskring', radii=RADII, empty=('lensfit_comoving',), seed=0,
              units='y: Compton-y x sr; tau: optical depth x sr', definition=DEF, drop=()):
    rng = np.random.default_rng(seed)
    variants = ['sham', 'lensfit', 'lensfit_comoving']
    sels = ['full', 'mstar-bin0of3']
    nv, ns, nR = len(variants), len(sels), len(radii)
    Y = np.zeros((nv, 1, ns, nR))
    Y[0, 0, :] = y
    Y[1, 0, :] = 2. * y                                  # the lensing-calibrated variant: twice the paper density
    yb = Y[:, :, :, None, :] * (1. + 0.05 * rng.standard_normal((nv, 1, ns, N_BOOT, 1)))
    yb += 0.02 * y.max() * rng.standard_normal(yb.shape)
    n_halo = np.full((nv, ns), 500)
    for v in empty:
        i = variants.index(v)
        Y[i] = np.nan
        yb[i] = np.nan
        n_halo[i] = 0
    arrays = dict(R_arcmin=np.asarray(radii, float), variants=np.array(variants), beams=np.array(['beam5.0']),
                  selections=np.array(sels), y=Y, tau=Y * 1e3, y_boot=yb, tau_boot=yb * 1e3, n_halo=n_halo,
                  mean_log10_mstar=np.full((nv, ns), 11.), mean_log10_mparent=np.full((nv, ns), 13.),
                  log10_mean_mparent=np.full((nv, ns), 13.2), filter_type=np.array(filter_type),
                  filter_definition=np.array(definition), beam=np.array(beam_text), units=np.array(units),
                  z_used=np.array(0.5), stamp_n_disk=np.arange(nR), stamp_n_ring=np.arange(nR))
    for k in drop:
        arrays.pop(k)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, **arrays)
    side = {'settings': {'variants': [{'name': 'sham'}, {'name': 'lensfit', 'lensfit': {'calibrated': True}},
                                      {'name': 'lensfit_comoving', 'lensfit': {'calibrated': False}}]}}
    with open(os.path.splitext(path)[0] + '.json', 'w') as f:
        json.dump(side, f)
    return yb[0, 0, 0]                                   # the sham / full resamples, as written


def data_cov(scale):
    n = len(scale)
    sig = 0.05 * scale
    C = np.diag(sig**2)
    for i in range(n - 1):
        C[i, i + 1] = C[i + 1, i] = 0.6 * sig[i] * sig[i + 1]
    return C


def write_data(path, factor=0.4, cmb=False):
    """Six-band y = factor x SIM_Y, y maps factor and 0.75 factor x SIM_Y; cov_joint blocks C, 1.5 C, 2 C, so a wrong
    slice or swapped tags changes the errors; with cmb an export on the 7-15' radii as y_sixband_cmb."""
    y = factor * SIM_Y
    y2 = 0.75 * y
    n = len(RADII)
    C = data_cov(y)
    cj = np.zeros((3 * n, 3 * n))
    cj[:n, :n], cj[n:2 * n, n:2 * n], cj[2 * n:, 2 * n:] = C, 1.5 * C, 2. * C
    arrays = dict(radii_arcmin=RADII, y_sixband=y, cov_y_sixband_fixed_beta_Td=C, cov_joint=cj,
                  cov_y_sixband_marginal_fisher=2. * C,
                  ymap_tags=np.array(['nilc-fid-cb5-t8400-11400', CIB]),
                  joint_order=np.array(['y_sixband', 'nilc-fid-cb5-t8400-11400', CIB]),
                  y_maps=np.stack([y, y2]), filter_type=np.array('diskring'), filter_definition=np.array(DEF),
                  beam=np.array("Every map reconvolved to B_out = G_5(l) T(l): a 5.0' FWHM Gaussian ..."),
                  units=np.array('y and y maps: Compton-y x sr'),
                  covariance=np.array('cov_jk over 200 patches (tsz_stack), no Hartlap factor'))
    if cmb:
        arrays.update(y_sixband_cmb=0.5 * SIM_Y[1:], cov_y_sixband_cmb_fixed_beta_Td=data_cov(0.5 * SIM_Y[1:]),
                      cov_y_sixband_cmb_marginal_fisher=3. * data_cov(0.5 * SIM_Y[1:]),
                      y_sixband_cmb_radii_arcmin=RADII[1:])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, **arrays)
    return y, C


def config(tmp_path, samples=('LRG_z1',)):
    with open(os.path.join(SPEC, 'configs', 'tsz', 'planck_dust_sims.yaml')) as f:
        cfg = yaml.safe_load(f)
    cfg['output'].update(root=str(tmp_path), figure_copy_root=str(tmp_path / 'copy'))
    cfg['paths']['tsz_root'] = str(tmp_path)
    cfg['samples'] = list(samples)
    cfg['sims']['labels'] = {'LRG_z1': ['SimA', 'SimMissing'], 'LRG_z2': ['SimB'], 'LRG_z34': ['SimC'], 'BGS': ['SimD']}
    cfg['_path'] = 'test'
    return cfg


def rows_of(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


def amp_boot(d, M, C):
    """The GLS amplitude on each resample, written out: m_k^T W d / m_k^T W m_k."""
    W = np.linalg.inv(C)
    return np.einsum('ki,ij,j->k', M, W, d) / np.einsum('ki,ij,kj->k', M, W, M)


def test_known_answer_and_skipping(tmp_path):
    cfg = config(tmp_path, samples=('LRG_z1', 'LRG_z2'))
    yb = write_sim(str(tmp_path / 'sims/stacks_cap5/LRG_z1/SimA.npz'))
    y, C = write_data(str(tmp_path / 'planck_dust/cap5_data_LRG_z1.npz'))        # LRG_z2 has no data file
    res = PDS.run(cfg)
    out = tmp_path / 'planck_dust' / 'sims'
    summ = rows_of(out / 'summary.csv')
    get = {(r['data_source'], r['variant'], r['range']): r for r in summ}
    want = {'six': 0.4, 'six_marg': 0.4, 'nilc-fid': 0.4, 'nilc-cib_b1.6_T24.0': 0.3}
    assert {k[0] for k in get} == set(want)
    one = np.ones(6)
    for src, val in want.items():
        r = get[(src, 'sham', 'all')]
        for k in ('sum_ratio', 'ratio_Rmax', 'A_gls'):
            assert abs(float(r[k]) - val) < 1e-9, (src, k, r[k])
        assert float(r['chi2_datacov']) < 1e-12 and r['flag_gls_vs_sum'] == ''
    # data errors of each source from its own covariance block: six C, six_marg 2 C, fid 1.5 C, cib 2 C
    scale = {'six': 1., 'six_marg': 2., 'nilc-fid': 1.5, 'nilc-cib_b1.6_T24.0': 2.}
    for src, sc in scale.items():
        r = get[(src, 'sham', 'all')]
        assert np.isclose(float(r['sum_ratio_err_data']), np.sqrt(sc * (one @ C @ one)) / SIM_Y.sum())
        assert np.isclose(float(r['ratio_Rmax_err_data']), np.sqrt(sc * C[-1, -1]) / SIM_Y[-1])
        assert np.isclose(float(r['A_err_data']), 1. / np.sqrt(SIM_Y @ np.linalg.inv(sc * C / H6) @ SIM_Y))
    six = get[('six', 'sham', 'all')]
    assert np.isclose(float(six['hartlap']), H6)
    # simulation errors from the resamples as written
    assert np.isclose(float(six['sum_ratio_err_sim']), np.std(y.sum() / yb.sum(1), ddof=1))
    assert np.isclose(float(six['ratio_Rmax_err_sim']), np.std(y[-1] / yb[:, -1], ddof=1))
    assert np.isclose(float(six['A_err_sim']), np.std(amp_boot(y, yb, C / H6), ddof=1))
    assert np.isclose(float(six['A_err']), np.hypot(float(six['A_err_data']), float(six['A_err_sim'])))
    Cs = np.cov(yb, rowvar=False)
    r = y - 0.4 * SIM_Y
    assert np.isclose(float(six['chi2_with_simcov']), r @ np.linalg.solve(C / H6 + 0.16 * Cs, r), atol=1e-12)
    # the 7-15' range: five bins, their own Hartlap factor and errors
    r7 = get[('six', 'sham', 'r7')]
    assert r7['R_arcmin'] == '7 9 11 13 15' and int(r7['n_bins']) == 5 and np.isclose(float(r7['hartlap']), H5)
    assert np.isclose(float(r7['sum_ratio_err_data']), np.sqrt(np.ones(5) @ C[1:, 1:] @ np.ones(5)) / SIM_Y[1:].sum())
    assert np.isclose(float(r7['A_err_data']), 1. / np.sqrt(SIM_Y[1:] @ np.linalg.inv(C[1:, 1:] / H5) @ SIM_Y[1:]))
    assert np.isclose(float(r7['sum_ratio_err_sim']), np.std(y[1:].sum() / yb[:, 1:].sum(1), ddof=1))
    # the calibrated variant is twice the paper density: 0.2; the empty one is skipped
    lf = get[('six', 'lensfit', 'all')]
    assert abs(float(lf['A_gls']) - 0.2) < 1e-9 and lf['calibrated'] == 'True'
    assert not [k for k in get if k[1] == 'lensfit_comoving']
    # per aperture, errors kept separate
    ap = [r for r in rows_of(out / 'per_aperture.csv') if r['variant'] == 'sham' and r['data_source'] == 'six']
    assert len(ap) == 6 and all(abs(float(r['ratio']) - 0.4) < 1e-12 for r in ap)
    assert np.allclose([float(r['ratio_err_data']) for r in ap], np.sqrt(np.diag(C)) / SIM_Y)
    assert np.allclose([float(r['ratio_err_sim']) for r in ap], np.std(y[None, :] / yb, axis=0, ddof=1))
    assert np.allclose([float(r['y_sim_err_boot']) for r in ap], np.std(yb, axis=0, ddof=1))
    # skipped and listed: the missing simulation file, the missing data file, the empty variant, the optional sources
    miss = '\n'.join(res['missing'])
    assert 'SimMissing' in miss and 'data LRG_z2' in miss and 'lensfit_comoving' in miss and 'six_cmb' in miss
    assert 'SimMissing' in (out / 'missing.md').read_text()
    assert (out / 'figures' / 'planck_dust_sims_LRG_z1.png').is_file()
    assert list((tmp_path / 'copy').rglob('planck_dust_sims_LRG_z1.png'))


def test_key_source_on_its_own_radii(tmp_path):
    cfg = config(tmp_path)
    yb = write_sim(str(tmp_path / 'sims/stacks_cap5/LRG_z1/SimA.npz'))
    write_data(str(tmp_path / 'planck_dust/cap5_data_LRG_z1.npz'), cmb=True)
    PDS.run(cfg, figures=True)
    summ = rows_of(tmp_path / 'planck_dust' / 'sims' / 'summary.csv')
    r = next(x for x in summ if x['data_source'] == 'six_cmb' and x['variant'] == 'sham' and x['range'] == 'all')
    assert r['R_arcmin'] == '7 9 11 13 15' and abs(float(r['A_gls']) - 0.5) < 1e-9
    assert np.isclose(float(r['sum_ratio_err_sim']), np.std(0.5 * SIM_Y[1:].sum() / yb[:, 1:].sum(1), ddof=1))
    m = next(x for x in summ if x['data_source'] == 'six_cmb_marg' and x['variant'] == 'sham' and x['range'] == 'r7')
    assert np.isclose(float(m['sum_ratio_err_data']),
                      np.sqrt(3. * (np.ones(5) @ data_cov(0.5 * SIM_Y[1:]) @ np.ones(5))) / SIM_Y[1:].sum())


def test_key_source_length_mismatch_raises(tmp_path):
    write_data(str(tmp_path / 'd.npz'), cmb=True)
    data = PDS.load_data(str(tmp_path / 'd.npz'))
    spec = {'kind': 'key', 'key': 'y_sixband_cmb', 'cov_key': 'cov_y_sixband_cmb_fixed_beta_Td'}   # no radii_key
    with pytest.raises(ValueError):
        PDS.data_source(data, spec)
    spec['radii_key'] = 'y_sixband_cmb_radii_arcmin'
    assert len(PDS.data_source(data, spec)['radii']) == 5
    bad = dict(data, joint_order=np.array(['y_sixband', CIB, 'nilc-fid-cb5-t8400-11400']))
    with pytest.raises(ValueError):
        PDS.data_source(bad, {'kind': 'ymap', 'tag': CIB})


@pytest.mark.parametrize('kw', [{'filter_type': 'DSigma_lensing'}, {'beam_text': "1.6' FWHM Gaussian"},
                                {'units': 'y: Compton-y x arcmin^2'}, {'definition': "ThumbStack 'diskring' on 0.5' pixels"},
                                {'drop': ('beam',)}, {'drop': ('filter_type',)}, {'drop': ('units',)}])
def test_mismatched_or_absent_filter_records_raise(tmp_path, kw):
    cfg = config(tmp_path)
    write_sim(str(tmp_path / 'sims/stacks_cap5/LRG_z1/SimA.npz'), **kw)
    write_data(str(tmp_path / 'planck_dust/cap5_data_LRG_z1.npz'))
    with pytest.raises(ValueError, match='disagree'):
        PDS.run(cfg, figures=False)


def test_radii_mismatch_is_refused_by_the_loader(tmp_path):
    cfg = config(tmp_path)
    write_sim(str(tmp_path / 'sims/stacks_cap5/LRG_z1/SimA.npz'), radii=RADII + 1.)
    write_data(str(tmp_path / 'planck_dust/cap5_data_LRG_z1.npz'))
    with pytest.raises(ValueError, match='R_arcmin'):
        PDS.run(cfg, figures=False)


def test_n_patch_must_agree(tmp_path):
    write_data(str(tmp_path / 'd.npz'))
    data = PDS.load_data(str(tmp_path / 'd.npz'))
    assert PDS.n_patch_of(data) == 200 and PDS.n_patch_of(data, 200) == 200
    with pytest.raises(ValueError):
        PDS.n_patch_of(data, 100)


def test_flag_when_gls_and_sum_disagree():
    A = {'A': 0.03, 'err': 0.05}
    S = {'value': 0.98, 'err': 0.05}
    assert PDS.disagreement_flag(A, S, 2., 0.2)
    assert PDS.disagreement_flag({'A': 0.41, 'err': 0.05}, {'value': 0.40, 'err': 0.05}, 2., 0.2) == ''


def test_dry_run_with_nothing_present(tmp_path):
    cfg = config(tmp_path)
    out = PDS.run(cfg, dry_run=True)
    assert out['plan']['data']['LRG_z1'].endswith('cap5_data_LRG_z1.npz')


def test_write_table_quotes_only_fields_that_need_it(tmp_path):
    from tsz_pilot_summary import write_table
    plain = [{'a': 'x', 'b': 1.5, 'c': None}, {'a': 'y z', 'b': 2}]
    write_table(plain, str(tmp_path / 'plain'), str(tmp_path))
    # the formula before quoting existed, byte for byte
    keys = ['a', 'b', 'c']
    fmt = lambda v: v if isinstance(v, str) else ('' if v is None else f"{v:.6g}")  # noqa: E731
    old = ','.join(keys) + '\n' + ''.join(','.join(fmt(r.get(k)) for k in keys) + '\n' for r in plain)
    assert (tmp_path / 'plain.csv').read_text() == old
    tricky = [{'case': 'free beta, T_d = 20 K', 'note': 'say "hi"', 'v': 0.25},
              {'case': 'fixed (beta, T_d), applied', 'note': 'two\nlines', 'v': 1}]
    write_table(tricky, str(tmp_path / 'tricky'), str(tmp_path))
    with open(tmp_path / 'tricky.csv', newline='') as f:
        rows = list(csv.DictReader(f))
    assert [r['case'] for r in rows] == ['free beta, T_d = 20 K', 'fixed (beta, T_d), applied']
    assert rows[0]['note'] == 'say "hi"' and rows[1]['note'] == 'two\nlines' and rows[0]['v'] == '0.25'
    assert all(None not in r for r in rows)


def test_j2_tables_parse(tmp_path):
    cfg = config(tmp_path)
    write_sim(str(tmp_path / 'sims/stacks_cap5/LRG_z1/SimA.npz'))
    write_data(str(tmp_path / 'planck_dust/cap5_data_LRG_z1.npz'))
    PDS.run(cfg, figures=False)
    for name in ('summary', 'per_aperture'):
        with open(tmp_path / 'planck_dust' / 'sims' / f'{name}.csv', newline='') as f:
            reader = csv.reader(f)
            header = next(reader)
            body = list(reader)
        assert body and all(len(r) == len(header) for r in body)
