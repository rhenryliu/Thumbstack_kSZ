"""Tests of the offline tSZ stacking (desi/spec_Y3/tsz_stack.py) and the pilot summary.

All inputs are synthetic (pytest tmp_path). The object mask is compared with the unchanged
ThumbStack.catalogMask, called unbound on a minimal stand-in object that carries only the
attributes the method reads (Catalog.RA/Mvir/Z, overlapFlag, filtMap, filtMask, mMin, mMax).
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import json
import os
import sys
import types

import numpy as np
import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))

import tsz_stack as ts  # noqa: E402

FT = 'DSigma_lensing'
NRAP = 9


def synthetic_filtering(n, k=1, seed=0, n_outliers=5, n_ps=20):
    """filtmap (k, n, NRAP) with a few outliers per map, last-aperture filtmask (k, n)."""
    rng = np.random.default_rng(seed)
    fmap = rng.normal(size=(k, n, NRAP)) * np.linspace(1., 3., NRAP)
    ps = np.zeros((k, n))
    for j in range(k):
        out = rng.choice(n, n_outliers, replace=False)
        fmap[j, out, rng.integers(NRAP, size=n_outliers)] += 40. * rng.choice([-1, 1], n_outliers)
        ps[j, rng.choice(n, n_ps, replace=False)] = rng.integers(1, 30, n_ps)
    return fmap, ps


def thumbstack_mask(fmap, ps_last, mvir, z, outlier):
    TS = pytest.importorskip('thumbstack').ThumbStack
    n = len(ps_last)
    filtmask = np.zeros((n, NRAP), dtype=np.float32)
    filtmask[:, -1] = ps_last
    st = types.SimpleNamespace(Catalog=types.SimpleNamespace(RA=np.zeros(n), Mvir=mvir, Z=z),
                               overlapFlag=np.ones(n, dtype=np.float32), filtMap={FT: fmap},
                               filtMask={FT: filtmask}, mMin=0., mMax=np.inf)
    # the arguments of computeStackedProfile's call (thumbstack.py:1220)
    return TS.catalogMask(st, overlap=True, psMask=True, filterType=FT, mVir=[st.mMin, st.mMax],
                          z=[0., 100.], outlierReject=outlier)


@pytest.mark.parametrize('outlier', ['none', 'thumbstack'])
def test_mask_equals_catalogmask(outlier):
    n = 3000
    fmap, ps = synthetic_filtering(n)
    rng = np.random.default_rng(1)
    mvir = np.full(n, 2.e13)
    z = rng.uniform(0.4, 0.6, n)
    z[:3] = [-0.1, 150., np.nan]   # cut by z_range [0, 100] in both
    ref = thumbstack_mask(fmap[0], ps[0], mvir, z, outlier == 'thumbstack')
    mine = ts.object_mask(ps[0].astype(np.float32), fmap[0], outlier, mvir=mvir,
                          mvir_range=[0., np.inf], z=z, z_range=[0., 100.])
    np.testing.assert_array_equal(mine, ref)
    if outlier == 'thumbstack':
        assert ref.sum() < ts.object_mask(ps[0], fmap[0], 'none').sum() - 3   # the cut did something


def test_union_and_per_map_on_a_hand_built_case():
    """60 objects, 2 maps, 2 apertures; values +-1 except two outliers and one masked object.

    map 0: object 3 has 1000 in aperture 1 (an outlier: 59 objects, sigma ~ 129, cut ~ 5.7 sigma)
    and object 5 fails the point-source test; map 1: object 7 has -1000 in aperture 0.
    """
    n = 60
    j = np.arange(n)
    fmap = np.stack([np.column_stack([(-1.)**j, (-1.)**(j + 1)])] * 2)
    fmap[0, 3, 1] = 1000.
    fmap[1, 7, 0] = -1000.
    ps = np.zeros((2, n))
    ps[0, 5] = 2.

    def keep_all_but(*drop):
        m = np.ones(n, bool)
        m[list(drop)] = False
        return m

    np.testing.assert_array_equal(ts.map_masks(ps, fmap, 'none'),
                                  np.stack([keep_all_but(5), keep_all_but()]))
    np.testing.assert_array_equal(ts.map_masks(ps, fmap, 'thumbstack', 'per_map'),
                                  np.stack([keep_all_but(3, 5), keep_all_but(7)]))
    np.testing.assert_array_equal(ts.map_masks(ps, fmap, 'thumbstack', 'union'),
                                  np.stack([keep_all_but(3, 5, 7), keep_all_but(3, 7)]))


def gaussian_maps(n, rho, seed):
    """Two maps x 3 bins, unit variance, correlation rho between the maps in each bin."""
    rng = np.random.default_rng(seed)
    a, b = rng.normal(size=(2, n, 3))
    return np.stack([a, rho * a + np.sqrt(1 - rho**2) * b])


def test_bootstrap_matches_analytic_and_recovers_correlation():
    n, rho, n_boot = 4000, 0.6, 3000
    fmap = gaussian_maps(n, rho, 0)
    masks = np.ones((2, n), bool)
    X, W, _ = ts.masked_values(fmap, masks)
    boot = ts.bootstrap(X, W, n_boot, seed=3, nproc=1, batch=16)
    cov_b = ts.sample_covariance(boot)
    # analytic covariance of the mean of this sample: the sample covariance (ddof 0) over n
    cov_a = np.cov(X, rowvar=False, ddof=0) / n
    tol = 4 * np.sqrt(2. / n_boot)   # relative sampling error of a bootstrap variance, x 4
    np.testing.assert_allclose(np.diag(cov_b), np.diag(cov_a), rtol=tol)
    corr = cov_b / np.sqrt(np.outer(np.diag(cov_b), np.diag(cov_b)))
    for i in range(3):
        assert abs(corr[i, 3 + i] - rho) < 0.05     # injected cross-map correlation
        assert abs(corr[i, (i + 1) % 3]) < 0.08     # independent bins


def test_bootstrap_identical_for_any_nproc_and_equals_index_resampling():
    n = 500
    fmap, ps = synthetic_filtering(n, k=2, seed=7)
    masks = ts.map_masks(ps, fmap, 'thumbstack', 'per_map')   # different masks per map
    X, W, idx = ts.masked_values(fmap, masks)
    runs = [ts.bootstrap(X, W, 37, seed=11, nproc=p, batch=8) for p in (1, 2, 3)]
    np.testing.assert_array_equal(runs[0], runs[1])
    np.testing.assert_array_equal(runs[0], runs[2])
    # resample 5 equals the ratio estimator on explicitly drawn indices
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(11, spawn_key=(5,))))
    j = idx[rng.integers(0, len(idx), size=len(idx))]
    for k in range(2):
        m = masks[k, j]
        np.testing.assert_allclose(runs[0][5, k], fmap[k, j][m].mean(axis=0), rtol=1e-12)


def test_profile_is_masked_mean():
    fmap, ps = synthetic_filtering(800, k=2, seed=2)
    masks = ts.map_masks(ps, fmap, 'thumbstack', 'per_map')
    X, W, _ = ts.masked_values(fmap, masks)
    prof = ts.ratio_means(X.sum(axis=0), W.sum(axis=0), NRAP)
    for k in range(2):
        np.testing.assert_allclose(prof[k], fmap[k][masks[k]].mean(axis=0), rtol=1e-12)


def test_jackknife_sanity():
    n, n_patch = 6000, 40
    rng = np.random.default_rng(5)
    ra, dec = rng.uniform(0, 60, n), np.degrees(np.arcsin(rng.uniform(-0.5, 0.5, n)))
    labels, centres = ts.kmeans_patches(ra, dec, n_patch, seed=2, n_iter=20, n_sample=3000)
    labels2, _ = ts.kmeans_patches(ra, dec, n_patch, seed=2, n_iter=20, n_sample=3000)
    np.testing.assert_array_equal(labels, labels2)                     # deterministic
    np.testing.assert_array_equal(ts.kmeans_patches(ra, dec, n_patch, centres=centres)[0], labels)
    assert len(np.unique(labels)) == n_patch
    fmap = gaussian_maps(n, 0.3, 6)
    X, W, _ = ts.masked_values(fmap, np.ones((2, n), bool))
    jk = ts.jackknife(X, W, labels, n_patch)
    keep = labels != 7
    np.testing.assert_allclose(jk[7].ravel(), X[keep].mean(axis=0), rtol=1e-12)
    var_jk = np.diag(ts.jackknife_covariance(jk))
    var_a = X.var(axis=0) / n
    # iid data: jackknife variance within a few x sqrt(2 / n_patch) of the analytic one
    np.testing.assert_allclose(var_jk, var_a, rtol=4 * np.sqrt(2. / n_patch))


def test_significance_and_hartlap():
    cov = np.diag([1., 4., 9.])
    d = np.array([1., 2., 3.])
    s = ts.significance(d, cov, None)
    assert s['chi2'] == pytest.approx(3.) and s['dof'] == 3
    np.testing.assert_allclose(s['snr_bin'], [1., 1., 1.])
    s = ts.significance(d, cov, 100)
    assert s['chi2'] == pytest.approx(3. * 95. / 99.)
    with pytest.raises(ValueError):
        ts.hartlap(5, 3)


def test_outlier_threshold():
    # n erfc(c / sqrt 2) = erfc(5 / sqrt 2): a single object gets the 5 sigma threshold
    assert ts.outlier_nsigma(1) == pytest.approx(5., abs=1e-9)
    assert ts.outlier_nsigma(10**6) > 5.


##################################################################################
# End to end on synthetic files, then the summary

MAPS = [{'tag': 'nilc-fid', 'route': 'N', 'unit': 'y'},
        {'tag': 'sf-a-f090', 'route': 'S', 'unit': 'uK', 'band': 'f090'},
        {'tag': 'sf-a-f150', 'route': 'S', 'unit': 'uK', 'band': 'f150'},
        {'tag': 'sf-a-f220', 'route': 'S', 'unit': 'uK', 'band': 'f220'}]
RADII = np.linspace(1., 6., NRAP)
Y_TRUE = 2e-7 * np.exp(-RADII / 2.)
DUST_TRUE = 0.3 * np.exp(-RADII / 3.)   # uK at a monochromatic 220 GHz
BETA_TRUE, T_TRUE = 1.6, 20.


def true_profiles():
    """Injected profile per map: y for the y map, a_b y + g_b D in uK for the bands (nominal)."""
    import tsz_sed
    a, g = tsz_sed.band_coefficients(tsz_sed.make_bands('nominal'), BETA_TRUE, T_TRUE, tsz_sed.get_constants())
    return np.stack([Y_TRUE] + [a[b] * Y_TRUE + g[b] * DUST_TRUE for b in range(3)])


def write_inputs(root, n, seed):
    """Synthetic filtering for MAPS on data and random positions, and 24-column catalogues."""
    truth = true_profiles()
    rng = np.random.default_rng(seed)
    cfg_paths = {}
    for pos, amp in (('data', 1.), ('random-s1', 0.)):
        cat = np.zeros((n, 24))
        cat[:, 0], cat[:, 1], cat[:, 2], cat[:, 20] = rng.uniform(0, 40, n), rng.uniform(-10, 10, n), 0.5, 2e13
        cpath = os.path.join(root, 'cat', pos, 'catalog.txt')
        os.makedirs(os.path.dirname(cpath))
        np.savetxt(cpath, cat)
        cfg_paths[pos] = cpath
        cmb = rng.normal(size=(n, NRAP))   # common to the three bands
        for k, m in enumerate(MAPS):
            if m['unit'] == 'y':
                fmap = amp * truth[k] + 1e-6 * rng.normal(size=(n, NRAP))
            else:
                fmap = amp * truth[k] + cmb + 0.3 * rng.normal(size=(n, NRAP))
            fmask = np.zeros((n, NRAP), np.float32)
            fmask[:5, -1] = 3.
            path = os.path.join(root, 'spec_Y3_' + FT, m['tag'], 'kszmask', pos, 'full_cut', 'CAT', FT + '_filtering.npz')
            os.makedirs(os.path.dirname(path))
            meta = {'n_obj': n, 'catalogue_file': cpath, 'map_tag': m['tag'], 'map_unit': m['unit'],
                    'filterType': FT}
            np.savez(path, filtmap=fmap, filtmask=fmask, RApArcmin=RADII,
                     RApEdgesArcmin=np.linspace(0.7, 6.3, NRAP + 1), meta=np.array(json.dumps(meta)))
    return cfg_paths


def make_config(root, cat_paths, n_boot=200):
    with open(os.path.join(ROOT, 'desi', 'spec_Y3', 'configs', 'tsz', 'stack_pilot_LRG_z1.yaml')) as f:
        cfg = yaml.safe_load(f)
    cfg['output']['root'] = str(root)
    cfg['paths']['tsz_root'] = str(root)
    cfg['data'].update(cat_names=['CAT'], field='full', filter_cut='cut',
                       catalogue={'data': cat_paths['data'], 'random-s1': cat_paths['random-s1']})
    cfg['maps'] = MAPS
    cfg['errors'].update(n_boot=n_boot, nproc=2)
    cfg['errors']['jackknife'].update(n_patch=8, n_sample=1000, n_iter=10)
    cfg['selection']['multi_map'] = ['per_map']   # fewer figures: the summary is slow to draw
    cfg['sed'].update(coefficient_sets=['nominal', 'nilc_nominal'], T_d_grid=[10.7, T_TRUE])
    cfg['sed']['level0']['beta_grid'] = {'start': 0.5, 'stop': 3., 'step': 0.05}
    cfg['sed']['level1']['beta_grid'] = {'start': 0.5, 'stop': 3., 'step': 0.05}
    return cfg


def test_end_to_end_stack_and_summary(tmp_path):
    n = 2000
    cat_paths = write_inputs(str(tmp_path), n, seed=9)
    cfg = make_config(tmp_path, cat_paths)
    res = ts.run(cfg, dry_run=True)
    assert all(os.path.exists(p) for paths in res['inputs'].values() for p in paths)
    res = ts.run(cfg)
    assert res['missing'] == []
    out = res['outputs'][('CAT', 'data', None, 'none')]
    with np.load(out['npz']) as f:
        assert f['profile'].shape == (len(MAPS), NRAP)
        assert f['cov_boot'].shape == (len(MAPS) * NRAP,) * 2
        assert 'cov_jk' in f.files and np.all(f['counts'] == n - 5)
        assert str(f['filterType']) == FT and list(f['map_units']) == [m['unit'] for m in MAPS]
        assert f['err_ratio_jk_boot'].shape == (len(MAPS), NRAP)
        meta = json.loads(str(f['meta']))
    assert meta['n_boot'] == 200 and meta['cuts_applied']['z'] and meta['filterType'] == FT
    for csv in out['csv']:
        assert os.path.exists(csv)
    # data minus random against the injected truth, within 5 sigma per bin (bootstrap errors)
    diff = res['differences'][('CAT', 'data', 'random-s1', None, 'none')]
    with np.load(diff['npz']) as f:
        assert f['chi2_boot'].shape == (len(MAPS),) and 'chi2_jk' in f.files
        err = np.sqrt(np.diag(f['cov_boot'])).reshape(len(MAPS), NRAP)
        assert np.all(np.abs(f['profile'] - true_profiles()) < 5 * err)
    # outputs are replaced, never left as temporaries
    assert not [p for p in os.listdir(res['out_dir']) if '.tmp' in p]

    import tsz_pilot_summary as summary
    cfg['summary']['cap_comparison'] = None
    out_dir = summary.run(cfg)
    files = os.listdir(out_dir)
    for stem in ('snr_CAT', 'sed_CAT'):
        assert stem + '.csv' in files and stem + '.md' in files
    with open(os.path.join(out_dir, 'sed_CAT.csv')) as f:
        # positions (data, random, difference) x selections x sets x T_d x (L0 joint, L0 indep., L1)
        assert len(f.readlines()) == 1 + 3 * 2 * 2 * 2 * 3
    with open(os.path.join(out_dir, 'snr_CAT.csv')) as f:
        header = f.readline().strip().split(',')
    assert {'chi2_boot', 'chi2_jk', 'snr_total_jk', 'errratio_R1.00'} <= set(header)
    assert 'profiles_CAT_none.png' in files and 'profiles_CAT_none.pdf' in files
    assert 'sed_CAT_data_none.png' in files and 'routes_CAT_data_none.pdf' in files
    assert 'bands_CAT_data_none.png' in files and 'outlier_CAT_data.png' in files
    # level 0 and level 1 on data minus random at the injected T_d, against the injected y
    with np.load(os.path.join(out_dir, 'sed_CAT_data-minus-random-s1_none.npz')) as f:
        stem = f"nominal_T{T_TRUE}"
        y1, c1 = f[f"L1_{stem}_joint_y"], f[f"L1_{stem}_joint_cov_y"]
        assert np.all(np.abs(y1 - Y_TRUE) < 5 * np.sqrt(np.diag(c1)))
        # the injected beta lies inside the 3 sigma profile-likelihood interval (delta chi2 < 9)
        grid, curve = f[f"L1_{stem}_joint_beta_grid"], f[f"L1_{stem}_joint_chi2_curve"]
        assert np.interp(BETA_TRUE, grid, curve) - curve.min() < 9.
        y0, c0 = f[f"L0_{stem}_joint_y"], f[f"L0_{stem}_joint_cov_y"]
        for b in range(2):   # f090 and f150 corrected; a_220 = 0 assumed (a 0.7 % effect here)
            assert np.all(np.abs(y0[b] - Y_TRUE) < 5 * np.sqrt(np.diag(c0))[b * NRAP:(b + 1) * NRAP])


def test_writes_outside_output_root_are_refused(tmp_path):
    cat_paths = write_inputs(str(tmp_path), 200, seed=1)
    cfg = make_config(tmp_path, cat_paths, n_boot=20)
    cfg['output']['root'] = str(tmp_path / 'elsewhere')
    with pytest.raises(ValueError, match='outside the output root'):
        ts.run(cfg)
    assert not os.path.exists(os.path.join(str(tmp_path), 'stacks'))
    import tsz_pilot_summary as summary
    with pytest.raises(ValueError, match='outside the output root'):
        summary.run(cfg)
    assert not os.path.exists(os.path.join(str(tmp_path), 'pilot'))
    with pytest.raises(ValueError, match='outside the output root'):
        ts.save_text_atomic(str(tmp_path / 'x.csv'), str(tmp_path / 'elsewhere'), 'x')
    assert not os.path.exists(str(tmp_path / 'x.csv'))
    del cfg['output']
    with pytest.raises(ValueError, match='output.root'):
        ts.run(cfg)


def test_missing_random_input_writes_data_and_exits_nonzero(tmp_path):
    cat_paths = write_inputs(str(tmp_path), 200, seed=2)
    cfg = make_config(tmp_path, cat_paths, n_boot=20)
    cfg['data']['positions'] = ['data', 'random-s2']   # no filtering exists for random-s2
    cfg['data']['differences'] = [['data', 'random-s2']]
    cfg['errors']['jackknife']['enabled'] = False
    cfg['selection']['outlier'] = ['none']
    res = ts.run(cfg)
    assert res['missing'] == [('CAT', 'random-s2')]
    assert os.path.exists(res['outputs'][('CAT', 'data', None, 'none')]['npz'])
    assert not os.path.exists(res['outputs'][('CAT', 'random-s2', None, 'none')]['npz'])
    assert not os.path.exists(res['differences'][('CAT', 'data', 'random-s2', None, 'none')]['npz'])
    path = str(tmp_path / 'cfg.yaml')
    with open(path, 'w') as f:
        yaml.safe_dump(cfg, f)
    with pytest.raises(SystemExit) as e:
        ts.main(['-p', path])
    assert e.value.code == 1


def test_nonfinite_rows_dropped_or_poison():
    fmap, ps = synthetic_filtering(1000, k=1, seed=8)
    fmap[0, 10, 3] = np.nan
    for outlier in ('none', 'thumbstack'):
        m = ts.map_masks(ps, fmap, outlier)
        assert not m[0, 10] and m[0].sum() > 900
        np.testing.assert_array_equal(m[0], ts.object_mask(ps[0], fmap[0], outlier,
                                                            extra=np.isfinite(fmap[0]).all(axis=1)))
    # literal catalogMask behaviour: a NaN sigma rejects every object
    assert ts.map_masks(ps, fmap, 'thumbstack', drop_nonfinite=False).sum() == 0


def test_reader_checks_meta_tag_unit_filter_and_alignment(tmp_path):
    def write(name, n, meta):
        path = str(tmp_path / f"{name}.npz")
        np.savez(path, filtmap=np.zeros((n, NRAP)), filtmask=np.zeros((n, NRAP), np.float32),
                 RApArcmin=np.arange(NRAP, dtype=float), meta=np.array(json.dumps(dict(n_obj=n, **meta))))
        return path
    good = {'map_unit': 'y', 'filterType': FT}
    a, b = write('a', 50, dict(map_tag='a', **good)), write('b', 50, dict(map_tag='b', **good))
    c = write('c', 49, dict(map_tag='c', **good))
    ts.load_maps([a, b], [{'tag': 'a', 'unit': 'y'}, {'tag': 'b', 'unit': 'y'}], FT)
    with pytest.raises(ValueError, match='map_tag'):
        ts.load_maps([a, b], [{'tag': 'a'}, {'tag': 'x'}])
    with pytest.raises(ValueError, match='map_unit'):
        ts.load_maps([a], [{'tag': 'a', 'unit': 'uK'}])
    with pytest.raises(ValueError, match='filterType'):
        ts.load_maps([a], [{'tag': 'a', 'unit': 'y'}], 'diskring')
    with pytest.raises(ValueError, match='row aligned'):
        ts.load_maps([a, b, c])
    for missing in ('map_unit', 'filterType'):
        meta = dict(map_tag='d', **good)
        del meta[missing]
        with pytest.raises(ValueError, match=f'no {missing}'):
            ts.load_maps([write('d' + missing, 50, meta)])


def test_summary_units_and_no_sed_for_diskring(capsys):
    import tsz_pilot_summary as summary
    assert summary.sed_fits({'filterType': 'diskring'}, {}) == {}
    assert 'SED fit skipped' in capsys.readouterr().out
    scale, label, unit = summary.display_unit('y', 'diskring')
    assert scale == pytest.approx((180. * 60. / np.pi)**2) and unit == 'y sr' and 'arcmin' in label
    assert summary.display_unit('uK', 'diskring')[2] == 'uK sr'
    assert summary.display_unit('uK', FT)[:1] == (1.,) and summary.display_unit('y', 'DSigma')[2] == 'y'


##################################################################################
# Phase 1: selections, the unchanged default path, point-source nulling

PRE_SELECTION_COMMIT = '960ef3d'   # tsz_stack.py before selection.extra (the pilot's code)


def write_selection(root, pos, name, keep, cat_path=None):
    path = os.path.join(root, 'selections', pos, 'full_cut', 'CAT', name + '.npz')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    meta = {'sel_name': name, 'definition': 'synthetic', 'n_obj': len(keep), 'n_keep': int(keep.sum()),
            'catalogue_file': cat_path}
    np.savez(path, keep=keep, meta=np.array(json.dumps(meta)))
    return path


def _npz_files(d):
    return sorted(f for f in os.listdir(d) if f.endswith('.npz'))


def test_no_extra_reproduces_the_pre_selection_code(tmp_path):
    """Without selection.extra every array (all but meta) equals the pilot's code bit for bit."""
    import subprocess
    import importlib.util
    try:
        src = subprocess.check_output(['git', '-C', ROOT, 'show', f'{PRE_SELECTION_COMMIT}:desi/spec_Y3/tsz_stack.py'],
                                      stderr=subprocess.DEVNULL).decode()
    except Exception:
        pytest.skip('git history not available')
    old_path = tmp_path / 'old' / 'tsz_stack_old.py'
    old_path.parent.mkdir()
    old_path.write_text(src)
    spec = importlib.util.spec_from_file_location('tsz_stack_old', str(old_path))
    old = importlib.util.module_from_spec(spec)
    sys.modules['tsz_stack_old'] = old   # the forked bootstrap workers find _boot_batch by name
    spec.loader.exec_module(old)
    import tsz_compare
    cat_paths = write_inputs(str(tmp_path), 700, seed=3)
    cfg = make_config(tmp_path, cat_paths, n_boot=40)
    cfg['selection']['multi_map'] = ['per_map', 'union']
    cfg_old = json.loads(json.dumps(cfg))
    cfg_old['paths']['output_dir'] = '{tsz_root}/stacks_old/{stack_tag}'
    res_new, res_old = ts.run(cfg), old.run(cfg_old)
    files = _npz_files(res_new['out_dir'])
    assert files == _npz_files(res_old['out_dir']) and len(files) == 9
    for f in files:
        assert tsz_compare.identical(os.path.join(res_new['out_dir'], f), os.path.join(res_old['out_dir'], f)) == []
    # and with selection.extra = [null, ...] the full-sample files are still the same
    keep = np.random.default_rng(0).random(700) < 0.6
    for pos in ('data', 'random-s1'):
        write_selection(str(tmp_path), pos, 'sel-a', keep)
    cfg_sel = json.loads(json.dumps(cfg))
    cfg_sel['paths']['output_dir'] = '{tsz_root}/stacks_sel/{stack_tag}'
    cfg_sel['selection']['extra'] = [None, 'sel-a']
    res_sel = ts.run(cfg_sel)
    for f in files:
        assert tsz_compare.identical(os.path.join(res_sel['out_dir'], f), os.path.join(res_old['out_dir'], f)) == []


def test_selection_profiles_and_nested_difference(tmp_path):
    n = 3000
    cat_paths = write_inputs(str(tmp_path), n, seed=5)
    rng = np.random.default_rng(1)
    keep = rng.random(n) < 0.2
    for pos in ('data', 'random-s1'):
        write_selection(str(tmp_path), pos, 'sel-a', keep, cat_paths[pos])
    cfg = make_config(tmp_path, cat_paths, n_boot=400)
    cfg['selection'].update(extra=[None, 'sel-a'], differences=[[None, 'sel-a']], multi_map=['per_map'])
    cfg['errors']['jackknife'].update(n_patch=60)
    res = ts.run(cfg)
    assert res['missing'] == []
    for lab, outlier in (('none', 'none'), ('thumbstack-per_map', 'thumbstack')):
        with np.load(res['outputs'][('CAT', 'data', 'sel-a', lab)]['npz']) as f:
            prof, boot_s, meta = f['profile'], f['boot_samples'], json.loads(str(f['meta']))
        assert meta['sel_name'] == 'sel-a'
        with np.load(res['outputs'][('CAT', 'data', None, lab)]['npz']) as f:
            boot_full = f['boot_samples']
        # the selection enters before the outlier sigma, as catalogMask's extraSelection
        for k, m in enumerate(MAPS):
            fl = ts.load_filtering(res['inputs'][('CAT', 'data')][k])
            mk = ts.object_mask(fl['filtmask'][:, -1], fl['filtmap'], outlier,
                                extra=keep & np.isfinite(fl['filtmap']).all(axis=1),
                                mvir=np.full(n, 2e13), mvir_range=[0., np.inf], z=np.full(n, 0.5), z_range=[0., 100.])
            np.testing.assert_allclose(prof[k], fl['filtmap'][mk].mean(axis=0), rtol=1e-12)
        with np.load(res['sel_differences'][('CAT', 'data', None, 'sel-a', lab)]['npz']) as f:
            d, cov_b, cov_bj = f['profile'], f['cov_boot'], f['cov_boot_joint']
            np.testing.assert_allclose(d, prof - f['profile_a'], rtol=1e-12, atol=1e-30)
        # joint resampling over the parent: the difference covariance is that of the joint samples
        np.testing.assert_allclose(cov_b, ts.sample_covariance(boot_s - boot_full), rtol=1e-10)
        K9 = len(MAPS) * NRAP
        np.testing.assert_allclose(cov_b, cov_bj[K9:, K9:] + cov_bj[:K9, :K9] - cov_bj[:K9, K9:] - cov_bj[K9:, :K9],
                                   rtol=1e-8, atol=1e-12 * np.abs(cov_b).max())
    # nested iid samples: var(mean_S - mean_N) = s^2 (1/n_S - 1/N), not s^2 (1/n_S + 1/N)
    fl = ts.load_filtering(res['inputs'][('CAT', 'data')][1])
    mk = ts.object_mask(fl['filtmask'][:, -1], fl['filtmap'], 'none')
    s2 = fl['filtmap'][mk].var(axis=0)
    expect = s2 * (1. / (mk & keep).sum() - 1. / mk.sum())
    with np.load(res['sel_differences'][('CAT', 'data', None, 'sel-a', 'none')]['npz']) as f:
        var_b = np.diag(f['cov_boot'])[NRAP:2 * NRAP]
        var_j = np.diag(f['cov_jk'])[NRAP:2 * NRAP]
    expect_indep = s2 * (1. / (mk & keep).sum() + 1. / mk.sum())   # what C1 + C2 would give
    assert expect_indep.mean() / expect.mean() > 1.45               # keep fraction 0.2: (5 + 1) / (5 - 1)
    # mean over the 9 independent bins: scatter ~ sqrt(2 / n) / 3
    assert abs(np.mean(var_b / expect) - 1) < 4 * np.sqrt(2. / 400) / 3
    assert abs(np.mean(var_j / expect) - 1) < 4 * np.sqrt(2. / 59) / 3
    assert abs(np.mean(var_j / expect_indep) - 1) > 4 * np.sqrt(2. / 59) / 3
    # a selection file of the wrong length is refused
    bad = write_selection(str(tmp_path), 'data', 'bad', keep[:-1])
    with pytest.raises(ValueError, match='shape'):
        ts.load_selection(bad, n, {})


def test_point_source_nulling_cancels_an_injected_source():
    rng = np.random.default_rng(2)
    n = NRAP
    A = rng.normal(size=(n, n))
    C = A @ A.T / n + np.eye(n)
    import tsz_sed  # noqa: F401
    sys.path.insert(0, ROOT)
    from dsigma_lensing import bins_from_geomean_monotonic
    edges = bins_from_geomean_monotonic(RADII, pick='geom')[0]
    p = ts.point_source_response({'source': 'gaussian', 'fwhm': 1.4, 'sampling': 'continuous'}, RADII, edges)
    x = rng.normal(size=n)
    for k in (0, 4, -1):
        M, rows = ts.nulling_matrix(p, k)
        np.testing.assert_allclose(M @ (x + 37.5 * p), M @ x, rtol=0, atol=1e-12 * np.abs(37.5 * p).max())
        np.testing.assert_allclose(M @ p, 0., atol=1e-15 * np.abs(p).max())
    m0, m1 = ts.marginalise_point_source(x, C, p), ts.marginalise_point_source(x + 37.5 * p, C, p)
    np.testing.assert_allclose(m1['x'], m0['x'], atol=1e-11)
    assert m1['amp'] - m0['amp'] == pytest.approx(37.5, rel=1e-12)
    assert m1['chi2'] == pytest.approx(m0['chi2'], rel=1e-10)
    # the per-map arrays of a stack: an injected point source leaves the nulled profiles unchanged
    prof = rng.normal(size=(2, n))
    covs = {'boot': np.kron(np.eye(2), C), 'jk': np.kron(np.eye(2), 2 * C)}
    a0 = ts.nulling_arrays(prof, covs, {'boot': 1000, 'jk': 100}, [p, None], -1, 'jk')
    a1 = ts.nulling_arrays(prof + np.outer([5., 0.], p), covs, {'boot': 1000, 'jk': 100}, [p, None], -1, 'jk')
    np.testing.assert_allclose(a1['null_x'][0], a0['null_x'][0], atol=1e-12)
    np.testing.assert_allclose(a1['marg_x'][0], a0['marg_x'][0], atol=1e-11)
    assert np.all(np.isnan(a0['null_x'][1]))


def test_nulling_outputs_in_a_run(tmp_path):
    cat_paths = write_inputs(str(tmp_path), 500, seed=4)
    cfg = make_config(tmp_path, cat_paths, n_boot=40)
    cfg['selection'].update(outlier=['none'])
    cfg['nulling'] = {'ref_bin': -1, 'weight_cov': 'jk', 'responses': {
        'by_route': {'N': {'source': 'gaussian', 'fwhm': 1.6, 'sampling': 'continuous'},
                     'S': {'source': 'gaussian', 'fwhm': 1.4, 'sampling': 'continuous'}}}}
    res = ts.run(cfg)
    path = res['nulling'][('outputs', 'CAT', 'data', None, 'none')]
    with np.load(path) as f:
        assert f['null_x'].shape == (len(MAPS), NRAP - 1) and np.all(np.isfinite(f['null_x']))
        assert f['null_cov_jk'].shape == (len(MAPS), NRAP - 1, NRAP - 1)
    assert os.path.exists(res['nulling'][('differences', 'CAT', 'data', 'random-s1', None, 'none')])


def test_singular_covariance_and_empty_patches(tmp_path, capsys):
    # a singular covariance gives nan and a message, never a silent number
    C = np.ones((3, 3))
    sg = ts.significance(np.ones(3), C, None)
    assert np.isnan(sg['chi2']) and 'singular' in sg['message']
    assert np.isnan(ts.significance(np.ones(3), np.diag([1., 1., 1e-15]), None)['chi2'])
    assert ts.significance(np.ones(3), np.eye(3), 3)['message']   # n <= p + 2
    # a selection confined to a small region leaves most jackknife patches empty: counted and left out
    n = 1500
    cat_paths = write_inputs(str(tmp_path), n, seed=6)
    ra = np.loadtxt(cat_paths['data'], usecols=0)
    keep = ra < 6.
    for pos in ('data', 'random-s1'):
        write_selection(str(tmp_path), pos, 'west', keep)
    cfg = make_config(tmp_path, cat_paths, n_boot=40)
    cfg['selection'].update(extra=[None, 'west'], differences=[[None, 'west']], outlier=['none'])
    cfg['errors']['jackknife'].update(n_patch=20)
    res = ts.run(cfg)
    with np.load(res['outputs'][('CAT', 'data', 'west', 'none')]['npz']) as f:
        meta = json.loads(str(f['meta']))
    assert meta['jk_n_patch_empty'] > 0 and meta['n_patch'] == 20 - meta['jk_n_patch_empty']
    assert 'jackknife patches are empty' in capsys.readouterr().out
    # the nested difference uses every patch with objects in either sample, i.e. here every patch of the
    # full sample: none is empty
    with np.load(res['sel_differences'][('CAT', 'data', None, 'west', 'none')]['npz']) as f:
        assert json.loads(str(f['meta']))['jk_n_patch_empty'] == 0


def test_response_labels_and_day_night_warning():
    cfg = {'nulling': {'responses': {
        'by_tag': {'sf-actplanck-night-f090-srcfree-coadd': {'source': 'beam_npz', 'key': 'p_day_ratio_pa5_f090_daydeep'}},
        'by_band': {'f090': {'source': 'beam_npz', 'key': 'p_night_pa5_f090'}},
        'by_route': {'N': {'source': 'gaussian', 'fwhm': 1.6}}}}}
    dn = {'tag': 'sf-actplanck-daynight-f090-srcfree-coadd', 'band': 'f090', 'route': 'S'}
    nt = {'tag': 'sf-actplanck-night-f090-srcfree-coadd', 'band': 'f090', 'route': 'S'}
    y = {'tag': 'nilc-fid', 'route': 'N'}
    sp, lab = ts.response_spec(cfg, dn)
    assert lab.startswith('by_band[f090]') and 'night' in ts.response_warning(dn['tag'], sp)
    sp, lab = ts.response_spec(cfg, nt)
    assert lab.startswith('by_tag[') and 'daytime' in ts.response_warning(nt['tag'], sp)
    sp, lab = ts.response_spec(cfg, y)
    assert lab.startswith('by_route[N] -> gaussian:1.6') and ts.response_warning(y['tag'], sp) == ''
    assert ts.response_spec(cfg, {'tag': 'x', 'route': 'S'}) == (None, 'none')


##################################################################################
# Phase 1: sidecar responses, data-only selections, double differences

def test_sidecar_response_matches_gaussian(tmp_path):
    sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3', 'checks'))
    import tsz_beam_day_night as bc
    ell = np.arange(30001)
    path = str(tmp_path / 'g_beam.txt')
    with open(path, 'w') as f:
        f.write('# {"tag": "synthetic"}\n# columns: ell, B_out, ...\n')
        np.savetxt(f, np.column_stack([ell, bc.gaussian_bl(1.6, 30000), np.ones(len(ell))]))
    p_side = ts.point_source_response({'source': 'sidecar', 'path': path, 'pixwin': True}, RADII)
    p_gaus = ts.point_source_response({'source': 'gaussian', 'fwhm': 1.6, 'sampling': 'stamp', 'pixwin': True}, RADII)
    np.testing.assert_allclose(p_side, p_gaus, rtol=1e-6)
    # a beam tapered to zero before the end of the file: no tail fit, no error
    b = bc.gaussian_bl(1.4, 12000) * np.clip((11400 - np.arange(12001)) / 3000., 0., 1.)
    path0 = str(tmp_path / 't_beam.txt')
    np.savetxt(path0, np.column_stack([np.arange(12001), b]), header='{"tag": "tapered"}')
    p0 = ts.point_source_response({'source': 'sidecar', 'path': path0}, RADII)
    assert np.all(np.isfinite(p0)) and p0[-1] > 0
    sp, lab = ts.response_spec({'nulling': {'responses': {'by_tag': {'x-daynight-f090': {'source': 'sidecar', 'path': path}}}}},
                               {'tag': 'x-daynight-f090', 'route': 'S'})
    assert lab.startswith('by_tag[x-daynight-f090] -> sidecar:g_beam.txt') and ts.response_warning('-daynight-', sp) == ''
    # a sidecar reconvolved from the night input beam carries approximation A1 for a daynight map
    path_n = str(tmp_path / 'n_beam.txt')
    np.savetxt(path_n, np.column_stack([np.arange(100), np.ones(100)]),
               header=json.dumps({'tag': 'n', 'beam_in': {'kind': 'night', 'array': 'pa5'}}))
    spn = {'source': 'sidecar', 'path': path_n}
    assert 'approximation A1' in ts.response_warning('sf-actplanck-daynight-f150-srcfree-coadd-cbf090', spn)
    assert ts.response_warning('sf-actplanck-night-f150-srcfree-coadd-cbf090', spn) == ''


def test_data_only_selection_and_double_differences(tmp_path):
    n = 1500
    cat_paths = write_inputs(str(tmp_path), n, seed=12)
    rng = np.random.default_rng(3)
    keep_a, keep_m = rng.random(n) < 0.6, rng.random(n) < 0.4
    for pos in ('data', 'random-s1'):
        write_selection(str(tmp_path), pos, 'sel-a', keep_a)
    write_selection(str(tmp_path), 'data', 'mass', keep_m)          # no random counterpart
    cfg = make_config(tmp_path, cat_paths, n_boot=60)
    cfg['selection'].update(outlier=['none'], extra=[None, 'sel-a', 'mass'], positions={'mass': ['data']},
                            differences=[[None, 'sel-a'], [None, 'mass']])
    cfg['errors']['jackknife'].update(n_patch=15)
    res = ts.run(cfg)
    assert res['missing'] == []
    assert ('CAT', 'random-s1', 'mass', 'none') not in res['outputs']
    assert os.path.exists(res['outputs'][('CAT', 'data', 'mass', 'none')]['npz'])
    assert ('CAT', 'data', 'random-s1', 'mass', 'none') not in res['differences']
    assert ('CAT', 'random-s1', None, 'mass', 'none') not in res['sel_differences']
    assert list(res['dd_differences']) == [('CAT', 'data', 'random-s1', None, 'sel-a', 'none')]
    with np.load(res['dd_differences'][('CAT', 'data', 'random-s1', None, 'sel-a', 'none')]['npz']) as f:
        dd, cov_b, cov_j, cov_jj, pa, pb = (f['profile'], f['cov_boot'], f['cov_jk'], f['cov_jk_joint'],
                                            f['profile_a'], f['profile_b'])
    get = lambda grp, key, k: np.load(res[grp][key]['npz'])[k]
    np.testing.assert_allclose(pb, get('differences', ('CAT', 'data', 'random-s1', 'sel-a', 'none'), 'profile'), rtol=1e-12)
    np.testing.assert_allclose(pa, get('differences', ('CAT', 'data', 'random-s1', None, 'none'), 'profile'), rtol=1e-12)
    np.testing.assert_allclose(dd, pb - pa, rtol=1e-10, atol=1e-30)
    np.testing.assert_allclose(cov_b, get('sel_differences', ('CAT', 'data', None, 'sel-a', 'none'), 'cov_boot')
                               + get('sel_differences', ('CAT', 'random-s1', None, 'sel-a', 'none'), 'cov_boot'), rtol=1e-12)
    m = len(MAPS) * NRAP
    np.testing.assert_allclose(cov_j, cov_jj[m:, m:] + cov_jj[:m, :m] - cov_jj[:m, m:] - cov_jj[m:, :m],
                               rtol=1e-8, atol=1e-12 * np.abs(cov_j).max())


def _replay_jackknife(cfg, res, pos, sels, keeps, centres=None):
    """Independent replay of the run's patches and leave-one-patch-out samples at one position."""
    jk_cfg = cfg['errors']['jackknife']
    m = ts.load_maps(res['inputs'][('CAT', pos)], cfg['maps'], FT)
    cat = ts.read_catalogue(cfg['data']['catalogue'][pos])
    cuts = dict(mvir=cat['mvir'], mvir_range=[0., np.inf], z=cat['z'], z_range=[0., 100.])
    masks = np.stack([ts.map_masks(m['ps'], m['filtmap'], 'none', keep=keeps.get(s), **cuts) for s in sels])
    X, W, idx = ts.masked_values(m['filtmap'], masks)
    lab, centres = ts.kmeans_patches(cat['ra'][idx], cat['dec'][idx], jk_cfg['n_patch'], seed=jk_cfg['seed'],
                                     n_iter=jk_cfg['n_iter'], n_sample=jk_cfg['n_sample'], centres=centres)
    jk = ts.jackknife(X, W, lab, jk_cfg['n_patch'])
    counts = np.array([np.bincount(lab[W[:, j * len(MAPS)] > 0], minlength=jk_cfg['n_patch']) for j in range(len(sels))])
    return jk, counts, centres


def test_double_difference_jackknife_against_an_independent_replay(tmp_path):
    n = 1500
    cat_paths = write_inputs(str(tmp_path), n, seed=21)
    rng = np.random.default_rng(4)
    keep = {pos: rng.random(n) < 0.6 for pos in ('data', 'random-s1')}
    for pos in keep:
        write_selection(str(tmp_path), pos, 'sel-a', keep[pos])
    cfg = make_config(tmp_path, cat_paths, n_boot=40)
    cfg['selection'].update(outlier=['none'], extra=[None, 'sel-a'], differences=[[None, 'sel-a']])
    cfg['errors']['jackknife'].update(n_patch=15)
    res = ts.run(cfg)
    K = len(MAPS)
    jd, cd, centres = _replay_jackknife(cfg, res, 'data', [None, 'sel-a'], {'sel-a': keep['data']})
    jr, cr, _ = _replay_jackknife(cfg, res, 'random-s1', [None, 'sel-a'], {'sel-a': keep['random-s1']}, centres)
    ne = (cd.sum(axis=0) > 0) | (cr.sum(axis=0) > 0)
    samples = (jd[:, K:] - jd[:, :K]) - (jr[:, K:] - jr[:, :K])
    cov_ref = ts.jackknife_covariance(samples[ne])
    with np.load(res['dd_differences'][('CAT', 'data', 'random-s1', None, 'sel-a', 'none')]['npz']) as f:
        cov_j = f['cov_jk']
    np.testing.assert_allclose(cov_j, cov_ref, rtol=1e-8, atol=1e-12 * np.abs(cov_ref).max())
    # random patches misaligned by one: a different covariance, which the comparison must catch
    shifted = (jd[:, K:] - jd[:, :K]) - np.roll(jr[:, K:] - jr[:, :K], 1, axis=0)
    assert not np.allclose(ts.jackknife_covariance(shifted[ne]), cov_j, rtol=1e-3)


def test_empty_random_patch_against_the_pre_selection_code(tmp_path):
    """A patch empty at the random positions: what changes relative to 960ef3d, exactly.

    960ef3d kept every patch; the empty patch's leave-one-out sample is the full mean, which adds a
    zero-information sample to the random stack's jackknife (and its Hartlap n). Now it is left out:
    the random stack's jackknife arrays differ, nothing else. The data stack has no empty patch, and
    the data-minus-random difference uses the patches with objects in either catalogue (all of
    them), so both are unchanged bit for bit.
    """
    import subprocess
    import importlib.util
    try:
        src = subprocess.check_output(['git', '-C', ROOT, 'show', f'{PRE_SELECTION_COMMIT}:desi/spec_Y3/tsz_stack.py'],
                                      stderr=subprocess.DEVNULL).decode()
    except Exception:
        pytest.skip('git history not available')
    old_path = tmp_path / 'old2' / 'tsz_stack_old2.py'
    old_path.parent.mkdir()
    old_path.write_text(src)
    spec = importlib.util.spec_from_file_location('tsz_stack_old2', str(old_path))
    old = importlib.util.module_from_spec(spec)
    sys.modules['tsz_stack_old2'] = old
    spec.loader.exec_module(old)
    import tsz_compare
    cat_paths = write_inputs(str(tmp_path), 800, seed=8)
    cat = np.loadtxt(cat_paths['random-s1'])
    cat[cat[:, 0] < 16., 0] += 20.           # no random position west of RA = 16 deg
    np.savetxt(cat_paths['random-s1'], cat)
    cfg = make_config(tmp_path, cat_paths, n_boot=30)
    cfg['selection'].update(outlier=['none'])
    cfg['errors']['jackknife'].update(n_patch=12)
    cfg_old = json.loads(json.dumps(cfg))
    cfg_old['paths']['output_dir'] = '{tsz_root}/stacks_old/{stack_tag}'
    res_new, res_old = ts.run(cfg), old.run(cfg_old)
    with np.load(res_new['outputs'][('CAT', 'random-s1', None, 'none')]['npz']) as f:
        assert json.loads(str(f['meta']))['jk_n_patch_empty'] > 0
    jk_arrays = {'cov_jk', 'chi2_jk', 'pte_jk', 'snr_bin_jk', 'snr_total_jk', 'snr_excess_jk', 'hartlap_jk',
                 'err_ratio_jk_boot'}
    for name in _npz_files(res_old['out_dir']):
        bad = set(tsz_compare.identical(os.path.join(res_new['out_dir'], name), os.path.join(res_old['out_dir'], name)))
        if name.startswith('CAT_random-s1_'):
            assert bad and bad <= jk_arrays, (name, bad)
        else:
            assert bad == set(), (name, bad)
