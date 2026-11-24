"""Tests of the "Planck only for the dust spectrum" options of tsz_planck_dust.py (config
planck_dust_spectrum_only.yaml): the dust4 / dust3 band sets, the r_max_arcmin aperture bound, the inner / outer split
(split_rows), the spectra fed into the ACT-resolution refit (act.spectrum_variants) and the beta gradient section.

- dust4 (f220 + Planck 353/545/857, tSZ term kept) and dust3 (Planck 353/545/857) recover a planted spectrum exactly
  without noise (delta bands and the real bandpasses), dust4 within its errors with noise.
- r_max_arcmin selects the inner apertures; without it the selection is the one before the option.
- End to end on fake stacks: two planted spectra (inner 5-9', outer 11-15') are recovered by the inner and outer
  variants of six and dust4, the joint two-spectrum test prefers two spectra, the ACT refit runs per spectrum, and the
  beta-gradient tables are written.
- Default outputs unchanged: planck_dust_fit.yaml on fake stacks writes none of the new tables, and the ACT-refit
  tables keep their columns and case labels exactly.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import csv
import json
import os
import sys

import numpy as np
import pytest
from scipy import stats

ROOT = os.path.join(os.path.dirname(__file__), '..')
SPEC = os.path.join(ROOT, 'desi', 'spec_Y3')
sys.path.insert(0, ROOT)
sys.path.insert(0, SPEC)

import tsz_planck  # noqa: E402
import tsz_sed  # noqa: E402

CONST = tsz_sed.get_constants('codata')
HAVE_BANDS = os.path.isfile(tsz_planck.RIMO_PATH) and os.path.isdir(tsz_sed.PASSBAND_DIR)
CFG = os.path.join(SPEC, 'configs', 'tsz')
DUST4 = ('f220', 'f353', 'f545', 'f857')
DUST3 = ('f353', 'f545', 'f857')
RADII5 = np.array([5., 7., 9., 11., 13., 15.])


def _delta_bands():
    return {b: {'nu': float(b[1:]) * 1e9} for b in ('f090', 'f150', 'f220', 'f353', 'f545', 'f857')}


def _profiles(bands, order, spectra, y, D):
    """Band profiles (nb, n) with aperture i's dust spectrum spectra[i] = (beta, T_d)."""
    import tsz_planck_dust as pd
    a = tsz_planck.coefficients(bands, order, 1.5, 15., CONST)[0]
    gm = np.array([tsz_planck.coefficients(bands, order, b, t, CONST)[1] for b, t in spectra]).T
    return (tsz_sed.level1_design_perbin(a, gm) @ np.concatenate([y, D])).reshape(len(order), len(y)), pd


def _cov(d, frac=0.03, corr=0.5):
    nb, n = d.shape
    sig = np.concatenate([np.full(n, frac * np.sqrt(np.mean(d[b]**2))) for b in range(nb)])
    C = np.diag(sig**2)
    for i in range(len(sig) - 1):
        if (i + 1) % n:
            C[i, i + 1] = C[i + 1, i] = corr * sig[i] * sig[i + 1]
    return C


Y6 = np.array([3., 2.5, 2., 1.5, 1., 0.8]) * 1e-6
D6 = np.array([1.0, 0.8, 0.6, 0.5, 0.4, 0.3])
BG, TG = np.arange(0.5, 3.5001, 0.05), np.arange(6., 40.001, 0.5)


##################################################################################
# dust4 and dust3

@pytest.mark.parametrize('order', [DUST4, DUST3])
def test_dust_only_band_sets_recover_a_planted_spectrum(order):
    import tsz_planck_dust as pd
    bands = _delta_bands()
    d, _ = _profiles(bands, order, [(1.65, 17.)] * 6, Y6, D6)
    fit = pd.nband_fit(d, _cov(d), bands, order, CONST, BG, TG)
    assert abs(fit['beta'] - 1.65) < 2e-3 and abs(fit['T_d'] - 17.) < 3e-2
    assert np.allclose(fit['D'], D6, rtol=1e-3)
    assert fit['chi2'] < 1e-4 and fit['dof'] == len(order) * 6 - 2 * 6 - 2 and not fit['at_edge']
    # the tSZ term is kept: a_220 is not zero in a passband sense, a_353 > 0 and the y of the fit is the planted one
    assert fit['a'][list(order).index('f353')] > 0
    assert np.allclose(fit['y'], Y6, rtol=1e-2, atol=1e-2 * Y6.max())


def test_dust4_with_noise_is_within_its_errors():
    import tsz_planck_dust as pd
    bands = _delta_bands()
    d0, _ = _profiles(bands, DUST4, [(1.8, 15.)] * 6, Y6, D6)
    C = _cov(d0, frac=0.02)
    rng = np.random.default_rng(5)
    d = d0 + (np.linalg.cholesky(C) @ rng.standard_normal(24)).reshape(4, 6)
    fit = pd.nband_fit(d, C, bands, DUST4, CONST, BG, TG)
    assert abs(fit['beta'] - 1.8) < 4 * fit['beta_err_fisher'] and abs(fit['T_d'] - 15.) < 4 * fit['T_d_err_fisher']
    assert 0.001 < fit['pte'] < 0.999


@pytest.mark.skipif(not HAVE_BANDS, reason='bandpasses not on disk')
def test_dust4_with_the_real_bandpasses_recovers_a_planted_spectrum():
    import tsz_planck_dust as pd
    bands = pd.make_bands({'passband_dir': tsz_sed.PASSBAND_DIR, 'passband_convention': 'rj'}, CONST)
    d, _ = _profiles(bands, DUST4, [(1.8, 13.)] * 6, Y6, D6)
    fit = pd.nband_fit(d, _cov(d), bands, DUST4, CONST, BG, TG)
    assert abs(fit['beta'] - 1.8) < 2e-3 and abs(fit['T_d'] - 13.) < 2e-2


##################################################################################
# r_max_arcmin

def test_r_max_selects_the_inner_apertures_and_its_absence_changes_nothing():
    import tsz_planck_dust as pd
    sed = {'passband_convention': 'rj'}
    bands = _delta_bands()
    _, _, sel = pd.variant_setup({'name': 'x', 'bands': list(DUST4), 'r_max_arcmin': 9.}, bands, sed, CONST, {}, RADII5)
    assert np.array_equal(RADII5[sel], [5., 7., 9.])
    _, _, sel = pd.variant_setup({'name': 'x', 'bands': list(DUST4), 'r_min_arcmin': 11.}, bands, sed, CONST, {}, RADII5)
    assert np.array_equal(RADII5[sel], [11., 13., 15.])
    _, _, sel = pd.variant_setup({'name': 'x', 'bands': list(DUST4), 'r_min_arcmin': 7.}, bands, sed, CONST, {}, RADII5)
    assert np.array_equal(sel, RADII5 >= 7. - 1e-9)          # the rule before the option
    _, _, sel = pd.variant_setup({'name': 'x', 'bands': list(DUST4)}, bands, sed, CONST, {}, RADII5)
    assert sel.all()
    with pytest.raises(ValueError):
        pd.variant_setup({'name': 'x', 'bands': list(DUST4), 'r_max_arcmin': 5.}, bands, sed, CONST, {}, RADII5)


##################################################################################
# end to end on fake stacks

def _fake_stack(tmp, tag, cat, maps, radii, profile, cov, n_patch=200):
    """A stack config and its data-minus-random outputs in tmp (tsz_stack's file layout; as test_tsz_planck_dust)."""
    cfg = {'stack_tag': tag, 'output': {'root': str(tmp)},
           'paths': {'tsz_root': str(tmp), 'filtering_template': '{tsz_root}/f/{map_tag}/{positions}/{cat_name}.npz',
                     'output_dir': '{tsz_root}/stacks/{stack_tag}'},
           'data': {'filterType': 'diskring', 'mask_tag': 'm', 'field': 'full', 'filter_cut': 'c', 'cat_names': [cat],
                    'positions': ['data', 'random-s1', 'random-s1+s2'],
                    'differences': [['data', 'random-s1'], ['data', 'random-s1+s2']]},
           'maps': [{'tag': t, 'route': 'S', 'unit': 'uK'} for t in maps],
           'selection': {'outlier': ['none'], 'multi_map': ['per_map']}}
    import tsz_stack
    res = tsz_stack.resolve(cfg)
    for _, out in res['differences'].items():
        os.makedirs(os.path.dirname(out['npz']), exist_ok=True)
        np.savez(out['npz'], profile=profile, cov_jk=cov, cov_boot=cov, RApArcmin=np.asarray(radii, float),
                 map_tags=np.array(maps), filterType=np.array('diskring'), meta=np.array(json.dumps({'n_patch': n_patch})))
    return cfg


def _setup(tmp_path, config, spectra):
    """The config with fake 5' and ACT-resolution stacks: the 5' bands with spectra[i] at aperture i, the y maps 1 and
    1.25 times the planted y; the ACT trio with beta 1.6 at T_d = 20 K."""
    import yaml
    import tsz_planck_dust as pd
    with open(os.path.join(CFG, config)) as f:
        cfg = yaml.safe_load(f)
    cfg['output']['root'] = str(tmp_path)
    cfg['paths'].update(tsz_root=str(tmp_path))
    cfg['paths'].pop('figure_copy_root', None)
    cfg['sed'].update(beta_grid={'start': 0.8, 'stop': 3.0, 'step': 0.05}, td_grid={'start': 8., 'stop': 30., 'step': 0.5})
    if cfg.get('beta_gradient'):
        cfg['beta_gradient'].update(beta_grid={'start': 0.5, 'stop': 3.5, 'step': 0.05},
                                    linear_beta_grid={'start': 0.5, 'stop': 3.5, 'step': 0.05},
                                    slope_grid={'start': -0.5, 'stop': 0.5, 'step': 0.05})
    bands = pd.make_bands(cfg['sed'], CONST)
    n = len(RADII5)
    y = Y6 * 1e-7
    D = D6 * 1e-7
    d6, _ = _profiles(bands, pd.SIX_BANDS, spectra, y, D)
    prof = np.vstack([d6, y, 1.25 * y])
    tags = [cfg['cap5']['bands'][b] for b in pd.SIX_BANDS] + list(cfg['cap5']['ymaps'])
    sig = np.concatenate([np.full(n, 0.03 * np.sqrt(np.mean(p**2))) for p in prof])
    st5 = _fake_stack(tmp_path, 'cap5', 'DESIY3_LRG_z1', tags, RADII5, prof, np.diag(sig**2))
    r9 = np.linspace(1., 6., 9)
    y9 = np.linspace(1., 3., 9) * 1e-8
    D9 = np.linspace(0.4, 0.1, 9)
    act = {b: bands[b] for b in pd.ACT_BANDS}
    a, g = tsz_sed.band_coefficients(act, 1.6, 20., CONST)
    d3 = np.outer(a, y9) + np.outer(g, D9)
    tags9 = [cfg['act']['bands'][b] for b in pd.ACT_BANDS] + list(cfg['act']['ymaps'])
    prof9 = np.vstack([d3, y9, y9])
    sig9 = np.concatenate([np.full(9, 0.03 * np.sqrt(np.mean(p**2))) for p in prof9])
    st9 = _fake_stack(tmp_path, 'act', 'DESIY3_LRG_z1', tags9, r9, prof9, np.diag(sig9**2))
    for name, st in (('s5.yaml', st5), ('s9.yaml', st9)):
        with open(tmp_path / name, 'w') as f:
            yaml.safe_dump(st, f)
    cfg['samples'] = {'LRG_z1': {'cap5_stack': str(tmp_path / 's5.yaml'), 'act_stack': str(tmp_path / 's9.yaml')}}
    cfg['_path'], cfg['_base'] = 'test', str(tmp_path)
    return cfg


def _rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


@pytest.mark.skipif(not HAVE_BANDS, reason='bandpasses not on disk')
def test_spectrum_only_end_to_end_recovers_two_planted_spectra(tmp_path):
    import tsz_planck_dust as pd
    inner, outer = (1.4, 20.), (2.2, 12.)
    cfg = _setup(tmp_path, 'planck_dust_spectrum_only.yaml', [inner] * 3 + [outer] * 3)
    pd.run(cfg, figures=False)
    out = tmp_path / 'planck_dust_spectrum_only'
    summ = {r['variant']: r for r in _rows(out / 'fit_summary.csv')}
    assert set(summ) == {'six', 'dust4', 'dust3', 'six_inner', 'six_outer', 'dust4_inner', 'dust4_outer'}
    for v in ('six_inner', 'dust4_inner'):
        assert abs(float(summ[v]['beta']) - inner[0]) < 3e-3 and abs(float(summ[v]['T_d_obs']) - inner[1]) < 5e-2
        assert summ[v]['apertures'] == '5 7 9'
    for v in ('six_outer', 'dust4_outer'):
        assert abs(float(summ[v]['beta']) - outer[0]) < 3e-3 and abs(float(summ[v]['T_d_obs']) - outer[1]) < 5e-2
        assert summ[v]['apertures'] == '11 13 15'
    assert summ['dust4']['bands'] == 'f220 f353 f545 f857' and summ['dust3']['bands'] == 'f353 f545 f857'
    split = {r['base']: r for r in _rows(out / 'spectrum_split.csv')}
    assert set(split) == {'six', 'dust4'}
    for r in split.values():
        assert float(r['chi2_two_spectra']) < 1e-3 * float(r['chi2_one_spectrum'])
        assert float(r['dchi2_two_vs_one']) > 25. and float(r['pte_two_vs_one']) < 1e-5
        assert float(r['dchi2_inner_at_other']) > 4. and float(r['dchi2_outer_at_other']) > 4.
        q = [float(v) for v in r['two_spectra_fit'].split()]
        assert np.allclose(q, [*inner, *outer], rtol=5e-3)
        # the test's degrees of freedom and PTE, exactly (to the CSV's 6 significant digits of dchi2)
        assert int(r['ddof']) == 2
        assert np.isclose(float(r['pte_two_vs_one']), stats.chi2.sf(float(r['dchi2_two_vs_one']), 2), rtol=1e-4,
                          atol=1e-300)
        assert int(r['n_starts']) == 4 and r['extra_starts_changed_min'] in ('0', '1')
        assert float(r['cov_corr_cond']) >= 1. and int(r['n_data']) == len(r['bands'].split()) * 6
    spectra = _rows(out / 'act_refit_spectra.csv')
    assert all(r['interval'] in ('two-sided', 'one-sided (Delta chi2 = 1 not reached inside the grid)') and
               r['at_grid_edge'] in ('0', '1') for r in spectra)
    assert [r['spectrum'] for r in spectra] == ['free beta, T_d = 20 K', 'six', 'dust4', 'dust3', 'six_inner',
                                                 'six_outer', 'dust4_inner', 'dust4_outer']
    amp = _rows(out / 'act_refit_amplitude.csv')
    assert any(r['case'] == 'fixed best (dust4)' and r['spectrum_bands'] == 'f220 f353 f545 f857' for r in amp)
    bg = {r['model']: r for r in _rows(out / 'beta_gradient' / 'beta_gradient_summary.csv')}
    assert all(float(r['cov_corr_cond']) >= 1. for r in bg.values())
    assert (out / 'beta_gradient' / 'beta_gradient_summary_raw.csv').is_file()
    readme = (out / 'README.md').read_text()
    assert '- dust3: bands f353 f545 f857; all apertures' in readme and "- six_inner: bands" in readme
    assert 'five_no857' not in readme
    assert set(bg) == {'one beta', 'split', 'linear', 'inner bins alone', 'outer bins alone'}
    # one planted beta at ACT resolution: every model finds it, and the outer y sum does not move
    for m in ('one beta', 'split', 'linear', 'inner bins alone', 'outer bins alone'):
        assert abs(float(bg[m]['p0']) - 1.6) < 3e-3
        if bg[m]['y_outer_sum']:
            assert abs(float(bg[m]['y_outer_sum_over_one_beta']) - 1.) < 1e-3
    assert abs(float(bg['split']['p1']) - 1.6) < 3e-3 and abs(float(bg['linear']['p1'])) < 2e-3
    assert 'Planck used only to constrain the dust spectrum' in (out / 'README.md').read_text()


@pytest.mark.skipif(not HAVE_BANDS, reason='bandpasses not on disk')
def test_default_config_writes_no_new_tables_and_keeps_its_columns(tmp_path):
    import tsz_planck_dust as pd
    cfg = _setup(tmp_path, 'planck_dust_fit.yaml', [(1.6, 15.)] * 6)
    assert 'beta_gradient' not in cfg and 'spectrum_variants' not in cfg['act'] and 'split_pairs' not in cfg['cap5']
    assert all('r_max_arcmin' not in v for v in cfg['variants'])
    pd.run(cfg, figures=False)
    out = tmp_path / 'planck_dust'
    for f in ('spectrum_split.csv', 'act_refit_spectra.csv', 'beta_gradient'):
        assert not (out / f).exists()
    with open(out / 'act_refit_amplitude.csv') as f:
        assert f.readline().strip() == ('sample,case,beta,T_d,reference_map,bins,s_gls,s_err_stat_fixed_beta,'
                                        'act_passband_convention,assumption,sum_ratio,sum_ratio_err,chi2_level1,'
                                        'dof_level1')
    with open(out / 'act_refit_LRG_z1.csv') as f:
        assert f.readline().strip() == 'sample,case,beta,T_d,R0_arcmin,y,y_err,chi2,dof,act_passband_convention,assumption'
    cases = {r['case'] for r in _rows(out / 'act_refit_amplitude.csv')}
    assert cases <= {'free beta, T_d = 20 K', 'fixed best (six-band)', 'fixed beta-1sigma (six-band)',
                     'fixed beta+1sigma (six-band)'} and 'fixed best (six-band)' in cases
    assert all(r['assumption'] in (pd.ONE_SPECTRUM, 'beta fitted to the 1-6 arcmin profile itself')
               for r in _rows(out / 'act_refit_amplitude.csv'))
    assert 'This folder' not in (out / 'README.md').read_text()


def test_ratio_of_sums_error_against_a_monte_carlo():
    import tsz_planck_dust as pd
    rng = np.random.default_rng(2)
    x = rng.normal(1., 0.05, 12)
    A = rng.normal(size=(12, 12))
    C = 1e-3 * (A @ A.T / 12 + np.eye(12))
    w, wr = rng.uniform(0.5, 1.5, 12), np.r_[np.ones(6), np.zeros(6)]
    r, e = pd.ratio_of_sums(w, wr, x, C)
    assert np.isclose(r, (w @ x) / (wr @ x))
    draws = rng.multivariate_normal(x, C, size=40000)
    mc = (draws @ w) / (draws @ wr)
    assert abs(np.std(mc) / e - 1.) < 0.05
    assert pd.ratio_of_sums(wr, wr, x, C) == (1., 0.)


@pytest.mark.skipif(not HAVE_BANDS, reason='bandpasses not on disk')
def test_unreliable_joint_beta_gradient_rows_are_blanked_in_the_summary(tmp_path, monkeypatch):
    import tsz_planck_dust as pd
    monkeypatch.setattr(pd, 'JOINT_UNRELIABLE_COND', 0.)        # every joint split / linear row flagged
    cfg = _setup(tmp_path, 'planck_dust_spectrum_only.yaml', [(1.6, 15.)] * 6)
    cfg['variants'] = [v for v in cfg['variants'] if v['name'] in ('six', 'six_inner', 'six_outer')]
    cfg['cap5'].update(amplitude_variants=['six'], split_pairs={'six': ['six_inner', 'six_outer']})
    cfg['act']['spectrum_variants'] = ['six']
    pd.run(cfg, figures=False)
    bdir = tmp_path / 'planck_dust_spectrum_only' / 'beta_gradient'
    clean = {r['model']: r for r in _rows(bdir / 'beta_gradient_summary.csv')}
    raw = {r['model']: r for r in _rows(bdir / 'beta_gradient_summary_raw.csv')}
    for m in ('split', 'linear'):
        assert clean[m]['joint_unreliable'] == '1'
        assert clean[m]['dchi2_vs_one_beta'] == 'nan' and clean[m]['p0_lo'] == 'nan'
        assert raw[m]['dchi2_vs_one_beta'] not in ('', 'nan')
        assert clean[m]['p0'] == raw[m]['p0']                  # the best fits stay
    for m in ('one beta', 'inner bins alone', 'outer bins alone'):
        assert clean[m]['joint_unreliable'] == '0' and clean[m] == raw[m]
    with open(bdir / 'beta_gradient_summary.md') as f:
        assert 'are not reliable' in f.readline()
