"""Tests of the decision-test comparisons (desi/spec_Y3/tsz_compare.py), on synthetic inputs.

Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import json
import os
import sys

import numpy as np
import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))

import tsz_compare as tc  # noqa: E402
import tsz_sed  # noqa: E402
import tsz_stack as ts  # noqa: E402

FT = 'DSigma_lensing'
NRAP = 9
RADII = np.linspace(1., 6., NRAP)
BANDS = ('f090', 'f150', 'f220')


def random_cov(m, rng, scale=1.):
    A = rng.normal(size=(m, m))
    return scale**2 * (A @ A.T / m + np.eye(m))


def test_amplitude_ratio_exact_and_error_by_monte_carlo():
    rng = np.random.default_rng(0)
    x0 = 3. * np.exp(-RADII / 3.)
    C = random_cov(2 * NRAP, rng, 0.05)
    s, _ = tc.amplitude_ratio(x0, 1.1 * x0, C)
    assert s == pytest.approx(1.1, rel=1e-12)
    s0, err = tc.amplitude_ratio(x0, 1.1 * x0, C)
    L = np.linalg.cholesky(C)
    draws = []
    for _ in range(4000):
        z = np.concatenate([x0, 1.1 * x0]) + L @ rng.normal(size=2 * NRAP)
        draws.append(tc.amplitude_ratio(z[:NRAP], z[NRAP:], C)[0])
    assert np.std(draws) == pytest.approx(err, rel=0.1)


def _jv_from_samples(samples, entries):
    n_s = len(samples)
    prof = samples.mean(axis=0)
    return {'vec': prof, 'cov': {'boot': ts.sample_covariance(samples)}, 'n': {'boot': n_s, 'jk': None},
            'index': {e: k for k, e in enumerate(entries)}, 'radii': RADII, 'tags': list(entries),
            'units': {e: 'uK' for e in entries}, 'boot_samples': samples}


def test_pair_stats_match_the_samples():
    rng = np.random.default_rng(1)
    base = rng.normal(size=(3000, 1, NRAP))
    samples = np.concatenate([base + 1., 0.98 * base + 1.02 + 0.1 * rng.normal(size=(3000, 1, NRAP))], axis=1)
    jv = _jv_from_samples(samples, ['x', 'xp'])
    r = tc.pair_stats(jv, 'x', 'xp')['boot']
    d_s = samples[:, 1] - samples[:, 0]
    np.testing.assert_allclose(r['d'], samples[:, 1].mean(0) - samples[:, 0].mean(0), rtol=1e-12)
    np.testing.assert_allclose(r['cov_d'], np.cov(d_s, rowvar=False), rtol=1e-8, atol=1e-14)
    # the difference error is much smaller than either stack's own error (shared noise)
    assert np.all(r['d_err'] < 0.2 * r['own_err'])
    assert r['crit2'] == bool(np.any(np.abs(r['d']) > r['own_err']))


def _band_samples(rng, n_s, y, D, beta, T_d, noise, shared):
    """Band profiles (n_s, 3, n) of a y + dust model with a CMB-like noise shared across bands."""
    const, bands = tsz_sed.get_constants(), tsz_sed.make_bands('nominal')
    a, g = tsz_sed.band_coefficients(bands, beta, T_d, const)
    truth = np.outer(a, y) + np.outer(g, D)
    return truth[None] + shared[:, None, :] + noise * rng.normal(size=(n_s, 3, NRAP)), truth


def test_variant_y_difference_by_linear_propagation():
    rng = np.random.default_rng(2)
    y, D = 2e-7 * np.exp(-RADII / 2.), 0.3 * np.exp(-RADII / 3.)
    n_s = 2000
    shared = 0.05 * rng.normal(size=(n_s, NRAP))
    s_def, _ = _band_samples(rng, n_s, y, D, 1.6, 20., 0.01, shared)
    s_alt = s_def * np.array([1.05, 1., 1.])[None, :, None] + 0.005 * rng.normal(size=s_def.shape)
    samples = np.concatenate([s_def, s_alt], axis=1)          # (n_s, 6, n)
    entries = [f'def-{b}' for b in BANDS] + [f'alt-{b}' for b in BANDS]
    jv = _jv_from_samples(samples, entries)
    sed = {'constants': 'codata', 'coefficient_sets': ['nominal'], 'T_d_grid': [20.], 'hartlap': True,
           'level0': {'r_min': 3., 'beta_grid': {'start': 0.5, 'stop': 3., 'step': 0.02}},
           'level1': {'r_min': 0., 'beta_grid': {'start': 0.5, 'stop': 3., 'step': 0.02}}}
    variants = {'def': {b: f'def-{b}' for b in BANDS}, 'alt': {b: f'alt-{b}' for b in BANDS}}
    vf = tc.variant_fits(jv, variants, sed, 'boot')[('nominal', 20.)]
    dd = vf['diffs']['alt']
    # bookkeeping: the propagated covariance is that of G_alt d_alt - G_def d_def over the samples
    const, bands = tsz_sed.get_constants(), tsz_sed.make_bands('nominal')
    C = jv['cov']['boot']
    m = 3 * NRAP
    G = {}
    for v, sl in (('def', slice(0, m)), ('alt', slice(m, 2 * m))):
        Gv, idx = tsz_sed.level1_operator(C[sl, sl], bands, const, 20., vf['fits'][v]['L1']['beta'])
        G[v] = Gv[:NRAP]
    dy_s = (np.einsum('ij,bj->bi', G['alt'], samples[:, 3:].reshape(n_s, -1))
            - np.einsum('ij,bj->bi', G['def'], samples[:, :3].reshape(n_s, -1)))
    h1 = ts.hartlap(n_s, 3 * NRAP)   # the level 1 errors carry 1/h, as the fit's own sigma_y
    np.testing.assert_allclose(dd['dy1_err'], dy_s.std(axis=0, ddof=1) / np.sqrt(h1), rtol=1e-6)
    np.testing.assert_allclose(dd['dy1'], dy_s.mean(axis=0), rtol=1e-6, atol=1e-14)
    f_def = vf['fits']['def']['L1']
    np.testing.assert_allclose(np.diag(f_def['cov_y']) * h1, np.diag(G['def'] @ C[:m, :m] @ G['def'].T), rtol=1e-8)
    # level 0: Delta y of the f090 and f150 corrected profiles, against the samples and deprojected_profiles
    L = {v: tsz_sed.level0_operator(vf['fits'][v]['L0']['beta'], bands, const, 20., NRAP) for v in ('def', 'alt')}
    dy0_s = (np.einsum('ij,bj->bi', L['alt'], samples[:, 3:].reshape(n_s, -1))
             - np.einsum('ij,bj->bi', L['def'], samples[:, :3].reshape(n_s, -1)))
    np.testing.assert_allclose(dd['dy0'], dy0_s.mean(axis=0), rtol=1e-6, atol=1e-14)
    np.testing.assert_allclose(dd['dy0_err'], dy0_s.std(axis=0, ddof=1), rtol=1e-6)
    for v, sl in (('def', slice(0, m)), ('alt', slice(m, 2 * m))):
        y_ref, c_ref = tsz_sed.deprojected_profiles(vf['fits'][v]['L0']['beta'], jv['vec'][sl.start // NRAP:sl.stop // NRAP],
                                                    C[sl, sl], vf['fits'][v]['L0']['a'],
                                                    lambda b_: tsz_sed.band_coefficients(bands, b_, 20., const)[1])
        np.testing.assert_allclose(vf['fits'][v]['L0']['y'], y_ref, rtol=1e-12)
        np.testing.assert_allclose(L[v] @ C[sl, sl] @ L[v].T, c_ref, rtol=1e-10)
    # identical variants: no difference at all
    vf2 = tc.variant_fits(jv, {'def': variants['def'], 'same': variants['def']}, sed, 'boot')[('nominal', 20.)]
    assert vf2['diffs']['same']['dbeta1'] == 0. and np.all(vf2['diffs']['same']['dy1'] == 0.)
    assert not vf2['diffs']['same']['crit3']


def _write_filtering(path, fmap, meta):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, filtmap=fmap, filtmask=np.zeros(fmap.shape, np.float32), RApArcmin=RADII,
             RApEdgesArcmin=np.linspace(0.7, 6.3, NRAP + 1), meta=np.array(json.dumps(meta)))


def test_per_object_fraction_and_contribution(tmp_path):
    rng = np.random.default_rng(3)
    n = 5000
    x0 = rng.normal(size=(n, NRAP)) + 0.2
    x0[7, 2] = 80.                                 # an outlier, cut by 'thumbstack' in both maps
    x1 = x0.copy()
    hit = rng.random(n) < 0.03
    hit[7] = False
    x1[hit] += 5. * np.exp(-RADII)                 # a "subtracted source"
    x1 += 1e-13 * rng.normal(size=x1.shape)        # rounding-level noise everywhere
    p0, p1 = str(tmp_path / 'a.npz'), str(tmp_path / 'b.npz')
    meta = {'n_obj': n, 'map_unit': 'uK', 'filterType': FT}
    _write_filtering(p0, x0, meta)
    _write_filtering(p1, x1, meta)
    own = np.full(NRAP, 0.5)
    po = tc.per_object_stats(p0, p1, [0., 1e-9, 1e-6, 1e-2], 1e-6, own_err=own)
    assert po['n_obj'] == n and po['fraction'][0.] == 1.
    assert po['fraction'][1e-6] == pytest.approx(hit.mean(), abs=1e-12)
    assert po['n_affected'] == hit.sum()
    np.testing.assert_allclose(po['contrib'], (x1 - x0)[hit].sum(0) / n, rtol=1e-12)
    np.testing.assert_allclose(po['contrib'], po['d_same_objects'], rtol=1e-8)
    np.testing.assert_allclose(po['contrib_over_err'], po['contrib'] / own, rtol=1e-12)
    # the stack's masks: 'thumbstack' drops the outlier, so it is not among the objects
    pt = tc.per_object_stats(p0, p1, [1e-6], 1e-6, outlier='thumbstack', multi_map='per_map')
    assert pt['n_obj'] == n - 1
    keep = np.arange(n) % 2 == 0
    ps_ = tc.per_object_stats(p0, p1, [1e-6], 1e-6, keep=keep)
    assert ps_['n_obj'] == keep.sum()


def test_identical(tmp_path):
    a, b = str(tmp_path / 'a.npz'), str(tmp_path / 'b.npz')
    np.savez(a, x=np.arange(3.), meta=np.array('1'))
    np.savez(b, x=np.arange(3.), meta=np.array('2'))
    assert tc.identical(a, b) == []
    np.savez(b, x=np.nextafter(np.arange(3.), 10.), meta=np.array("2"))   # one ulp up
    assert tc.identical(a, b) == ['x']


def test_compare_end_to_end(tmp_path):
    """Two map variants (the alternative's f090 x 1.1) and a nested selection, through tsz_stack and tsz_compare."""
    rng = np.random.default_rng(4)
    n = 3000
    root = str(tmp_path)
    const = tsz_sed.get_constants()
    a, g = tsz_sed.band_coefficients(tsz_sed.make_bands('nominal'), 1.6, 20., const)
    y, D = 2e-7 * np.exp(-RADII / 2.), 0.3 * np.exp(-RADII / 3.)
    cat = np.zeros((n, 24))
    cat[:, 0], cat[:, 1], cat[:, 2], cat[:, 20] = rng.uniform(0, 40, n), rng.uniform(-10, 10, n), 0.5, 2e13
    cpath = os.path.join(root, 'cat.txt')
    np.savetxt(cpath, cat)
    cmb = rng.normal(size=(n, NRAP))
    maps = []
    for var, f090 in (('def', 1.), ('alt', 1.1)):
        for b, band in enumerate(BANDS):
            tag = f'sf-{var}-{band}'
            maps.append({'tag': tag, 'route': 'S', 'unit': 'uK', 'band': band})
            scale = f090 if band == 'f090' else 1.
            fmap = scale * (a[b] * y + g[b] * D) + cmb + 0.3 * rng.normal(size=(n, NRAP))
            _write_filtering(os.path.join(root, 'spec_Y3_' + FT, tag, 'kszmask', 'data', 'full_cut', 'CAT',
                                          FT + '_filtering.npz'), fmap,
                             {'n_obj': n, 'catalogue_file': cpath, 'map_tag': tag, 'map_unit': 'uK', 'filterType': FT})
    keep = rng.random(n) < 0.5
    sp = os.path.join(root, 'selections', 'data', 'full_cut', 'CAT', 'half.npz')
    os.makedirs(os.path.dirname(sp))
    np.savez(sp, keep=keep, meta=np.array(json.dumps({'n_keep': int(keep.sum())})))
    with open(os.path.join(ROOT, 'desi', 'spec_Y3', 'configs', 'tsz', 'stack_tests_T7T8T9_LRG_z1.yaml')) as f:
        cfg = yaml.safe_load(f)
    cfg['output']['root'] = root
    cfg['paths']['tsz_root'] = root
    cfg['data'].update(cat_names=['CAT'], field='full', filter_cut='cut', catalogue={'data': cpath})
    cfg['maps'] = maps
    cfg['selection'].update(outlier=['none'], extra=[None, 'half'], differences=[[None, 'half']])
    cfg['errors'].update(n_boot=300, nproc=1)
    cfg['errors']['jackknife'].update(n_patch=40, n_sample=2000, n_iter=10)
    cfg.pop('nulling')
    cfg['sed'].update(coefficient_sets=['nominal'], T_d_grid=[20.])
    cfg['sed']['level0']['beta_grid'] = {'start': 0.5, 'stop': 3., 'step': 0.05}
    cfg['sed']['level1']['beta_grid'] = {'start': 0.5, 'stop': 3., 'step': 0.05}
    trio = lambda v: {band: f'sf-{v}-{band}' for band in BANDS}
    cfg['compare'] = {'covariance': 'jk', 'cat_name': 'CAT', 'positions': 'data', 'tests': [
        {'name': 'Tmaps', 'kind': 'maps', 'selection': None,
         'pairs': [[f'sf-def-{b}', f'sf-alt-{b}'] for b in BANDS],
         'variants': {'def': trio('def'), 'alt': trio('alt')}, 'per_object': True},
        {'name': 'Tsel', 'kind': 'selections', 'pair': [None, 'half'], 'maps': 'all', 'trio': trio('def')}]}
    res = ts.run(cfg)
    assert res['missing'] == []
    specs = tc.run(cfg)
    md = open(specs['Tmaps']['stem'] + '.md').read()
    assert 'Per-object differences' in md and 'SED fits per variant' in md
    for p in specs['Tmaps']['outputs'] + specs['Tsel']['outputs']:
        assert os.path.exists(p)
    # the f090 pair: s near 1.1 within its error, and criterion 1 fires
    jv = tc.joint_from_stack(res['outputs'][('CAT', 'data', None, 'none')]['npz'])
    r = tc.pair_stats(jv, 'sf-def-f090', 'sf-alt-f090')['jk']
    assert abs(r['s'] - 1.1) < 4 * r['s_err'] and r['crit1']
    r150 = tc.pair_stats(jv, 'sf-def-f150', 'sf-alt-f150')['jk']
    assert abs(r150['s'] - 1.) < 4 * r150['s_err']
    # the nested selection: same maps, so s near 1, and the joint covariance is used
    jvs = tc.joint_from_sel_difference(res['sel_differences'][('CAT', 'data', None, 'half', 'none')]['npz'], None, 'half')
    rs = tc.pair_stats(jvs, (None, 'sf-def-f090'), ('half', 'sf-def-f090'))['jk']
    assert abs(rs['s'] - 1.) < 4 * rs['s_err']
    with np.load(res['sel_differences'][('CAT', 'data', None, 'half', 'none')]['npz']) as f:
        k = 0   # map sf-def-f090: the compare's C_d from the joint (a, b) covariance equals the stack's own
        np.testing.assert_allclose(rs['d'], f['profile'][k], rtol=1e-12)
        np.testing.assert_allclose(rs['cov_d'], f['cov_jk'][k * NRAP:(k + 1) * NRAP, k * NRAP:(k + 1) * NRAP],
                                   rtol=1e-8, atol=1e-14)
