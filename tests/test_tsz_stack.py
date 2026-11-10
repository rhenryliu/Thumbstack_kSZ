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
    out = res['outputs'][('CAT', 'data', 'none')]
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
    diff = res['differences'][('CAT', 'data', 'random-s1', 'none')]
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
    assert os.path.exists(res['outputs'][('CAT', 'data', 'none')]['npz'])
    assert not os.path.exists(res['outputs'][('CAT', 'random-s2', 'none')]['npz'])
    assert not os.path.exists(res['differences'][('CAT', 'data', 'random-s2', 'none')]['npz'])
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
