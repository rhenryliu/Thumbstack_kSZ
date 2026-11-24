"""Tests of the central-hole v2 filter (`DSigma_lensing_hole`) in the tSZ filtering driver
(desi/spec_Y3/make_tsz_stacks_yaml.py) and the offline stack (desi/spec_Y3/tsz_stack.py).

Driver: the config keys (holeEdgeIndices, alsoStandard and its '_smoke' root), the instance names
and their folders, one pass writing one .npz per filter with valid_bins / r_hole_arcmin /
hole_edge_index, the v2 filter's (`DSigma_lensing`) block bit-identical to a plain v2-filter run, the
dry run listing every output, and --skip-existing all or nothing over the outputs of a pass. Stack:
a hole .npz keeps only its valid bins, and every output (profiles, bootstrap, jackknife, selections,
a union of random sets, data minus random) equals bit for bit that of the same values written as a
plain filter on the valid bins alone; the hole keys are checked; nulling is refused.
Synthetic inputs only, on the set-up of tests/test_tsz_driver.py.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import copy
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))
sys.path.insert(0, os.path.dirname(__file__))

import dsigma_lensing as dl  # noqa: E402
import dsigma_lensing_hole as dh  # noqa: E402
import tsz_maps  # noqa: E402
import tsz_stack as ts  # noqa: E402
from test_tsz_driver import (DEC0, FWHM, RA0, gaussian_map, load_npz, run_driver,  # noqa: E402
                             write_inputs)

R0S = np.linspace(1.0, 6.0, 9)
EDGES = dl.bins_from_geomean_monotonic(R0S, pick='geom')[0]
H196, H259 = 'DSigma_lensing_hole1.96', 'DSigma_lensing_hole2.59'


@pytest.fixture(scope='module')
def driver():
    pytest.importorskip('thumbstack')
    pytest.importorskip('sharedmem')
    import make_tsz_stacks_yaml
    return make_tsz_stacks_yaml


def hole_cfg(tmp_path, also=False, root_name='out', mask_hole=False):
    from pixell import enmap
    cfg = write_inputs(tmp_path, {'gauss': (gaussian_map(50.), 'uK', 'uK')})
    if mask_hole:   # masked pixels 1' from the second object: inside both holes
        mask = enmap.read_map(cfg['mask']['path'])
        pix = enmap.sky2pix(mask.shape, mask.wcs, np.array([DEC0[1], RA0[1] + 1. / 60]) * np.pi / 180)
        mask[int(round(pix[0])), int(round(pix[1]))] = 0.
        enmap.write_map(cfg['mask']['path'], mask)
    root = tmp_path / root_name
    cfg['output'] = {'root': str(root), 'workdir': str(root / 'cwd')}
    cfg['data']['fig_dir'] = str(root / 'figs') + '/'
    cfg['stack'] = {'filterType': 'DSigma_lensing_hole', 'holeEdgeIndices': [2, 3], 'nproc': 1}
    if also:
        cfg['stack']['alsoStandard'] = True
    return cfg


def out_file(cfg, name, limit=None):
    d = tsz_maps.output_dir(cfg['output']['root'], name, 'gauss', 'ones', 'data', 'full', 'cut', limit)
    return tsz_maps.filtering_path(d, 'TOY', name)


##################################################################################
# driver

def test_hole_config_keys_and_names(driver, tmp_path):
    cfg = driver.check_config(hole_cfg(tmp_path))
    got = driver.filter_names(cfg)
    assert [f['name'] for f in got] == [H196, H259]
    assert [f['hole_edge_index'] for f in got] == [2, 3]
    assert [f['r_hole_arcmin'] for f in got] == [EDGES[2], EDGES[3]]       # the exact edges
    cfg2 = driver.check_config(hole_cfg(tmp_path, also=True, root_name='out_smoke'))
    assert [f['name'] for f in driver.filter_names(cfg2)] == ['DSigma_lensing', H196, H259]
    # the plan: one entry per (map, catalogue), one output per filter, each in its own folder
    (e,) = driver.build_plan(cfg2)
    assert [f['output_file'] for f in e['filters']] == [out_file(cfg2, n) for n in ('DSigma_lensing', H196, H259)]
    assert e['output_file'] == out_file(cfg2, 'DSigma_lensing')
    assert '/spec_Y3_DSigma_lensing_hole1.96/gauss/' in e['filters'][1]['output_file']
    # an aperture grid of its own: the names follow its edges
    cfg3 = hole_cfg(tmp_path)
    cfg3['stack'].update(rApMinArcmin=1., rApMaxArcmin=9.75, nRAp=15, holeEdgeIndices=[2])
    e3 = dl.bins_from_geomean_monotonic(np.linspace(1., 9.75, 15), pick='geom')[0]
    assert driver.filter_names(driver.check_config(cfg3))[0]['name'] == f'DSigma_lensing_hole{e3[2]:.2f}'


@pytest.mark.parametrize('change', [
    {'holeEdgeIndices': None}, {'holeEdgeIndices': []}, {'holeEdgeIndices': [2, 2]}, {'holeEdgeIndices': [9]},
    {'holeEdgeIndices': [-1]}, {'holeEdgeIndices': [True]}, {'holeEdgeIndices': 2}, {'holeEdgeIndices': [2.0]},
    {'alsoStandard': 'yes'}, {'alsoStandard': True},                   # True: the root does not end in _smoke
    {'filterType': 'DSigma_lensing'},                                  # holeEdgeIndices on another filter
    {'filterType': 'DSigma_lensing_hole1.96'},                         # instance names are not config values
])
def test_hole_config_refusals(driver, tmp_path, change):
    cfg = hole_cfg(tmp_path)
    cfg['stack'].update(change)
    with pytest.raises(ValueError):
        driver.check_config(cfg)


def test_also_standard_refused_under_the_production_root(driver, tmp_path):
    cfg = hole_cfg(tmp_path, also=True)
    for root in (driver.PRODUCTION_ROOT, driver.PRODUCTION_ROOT + '/', str(tmp_path / 'out')):
        cfg['output'] = {'root': root, 'workdir': root.rstrip('/') + '/cwd'}
        cfg['data']['fig_dir'] = root.rstrip('/') + '/figs/'
        with pytest.raises(ValueError, match='_smoke'):
            driver.check_config(copy.deepcopy(cfg))
    cfg2 = hole_cfg(tmp_path)
    cfg2['stack'] = {'filterType': 'DSigma_lensing', 'alsoStandard': True}
    with pytest.raises(ValueError, match='alsoStandard'):
        driver.check_config(cfg2)


def test_one_pass_end_to_end(driver, tmp_path, monkeypatch):
    """One pass writes three files: the v2 filter's equals a plain v2-filter run of the driver bit for
    bit; the hole files carry their keys, the v2 filter's filtmask, zeros inside the hole, and the
    Gaussian's answer at the width broadened by the stamp's bilinear interpolation."""
    cfg = hole_cfg(tmp_path, also=True, root_name='out_smoke', mask_hole=True)
    run_driver(driver, cfg, monkeypatch, tmp_path)
    std = load_npz(out_file(cfg, 'DSigma_lensing'))
    # a plain v2-filter run of the same inputs, in another root
    plain = copy.deepcopy(cfg)
    plain['stack'] = {'filterType': 'DSigma_lensing', 'nproc': 1}
    plain['output'] = {'root': str(tmp_path / 'plain'), 'workdir': str(tmp_path / 'plain' / 'cwd')}
    plain['data']['fig_dir'] = str(tmp_path / 'plain' / 'figs') + '/'
    run_driver(driver, plain, monkeypatch, tmp_path)
    ref = load_npz(out_file(plain, 'DSigma_lensing'))
    assert set(std) == set(ref) == {'filtmap', 'filtmask', 'RApArcmin', 'RApEdgesArcmin', 'filtarea', 'meta'}
    for k in ('filtmap', 'filtmask', 'RApArcmin', 'RApEdgesArcmin', 'filtarea'):
        np.testing.assert_array_equal(std[k], ref[k])
        assert std[k].dtype == ref[k].dtype
    assert std['meta']['filterType'] == 'DSigma_lensing' and std['meta']['filter_pass'] == ['DSigma_lensing', H196, H259]
    assert std['filtmask'][1, -1] > 0 and std['filtmask'][0, -1] == 0
    s = FWHM / np.sqrt(8 * np.log(2))
    s_eff = np.sqrt(s**2 + 0.5**2 / 6.)
    for name, i0 in ((H196, 2), (H259, 3)):
        d = load_npz(out_file(cfg, name))
        assert set(d) == {'filtmap', 'filtmask', 'RApArcmin', 'RApEdgesArcmin', 'filtarea', 'meta', 'valid_bins',
                          'r_hole_arcmin', 'hole_edge_index'}
        valid = np.arange(9) >= i0
        np.testing.assert_array_equal(d['valid_bins'], valid)
        assert d['valid_bins'].dtype == bool and d['r_hole_arcmin'] == EDGES[i0] and d['hole_edge_index'] == i0
        meta = d['meta']
        assert (meta['filterType'], meta['hole_edge_index'], meta['r_hole_arcmin']) == (name, i0, EDGES[i0])
        assert meta['valid_bins'] == valid.tolist() and meta['config']['stack']['holeEdgeIndices'] == [2, 3]
        np.testing.assert_array_equal(d['filtmask'], std['filtmask'])      # the same objects masked
        np.testing.assert_array_equal(d['filtarea'], std['filtarea'])
        np.testing.assert_array_equal(d['RApEdgesArcmin'], std['RApEdgesArcmin'])
        assert np.all(d['filtmap'][:, ~valid] == 0.)
        exact = 50. * dh.gaussian_lensing_hole_bin_profile(EDGES, R0S, s_eff, EDGES[i0]) / (np.pi * R0S**2)
        # the residual depends on the object's position within the map's pixels, since the outer bins
        # see only the Gaussian's tail: measured within -2.2 / +5.0% in the first valid bin and +2.8%
        # beyond (2.59', object 0)
        tol = np.where(np.arange(9) == i0, 0.06, 0.035)
        rows = [0, 2]   # object 1 has the masked pixel (the map is not masked, only the count)
        assert np.all(np.abs(d['filtmap'][rows][:, valid] / exact[None, valid] - 1) < tol[None, valid])


def test_dry_run_lists_every_output_and_skip_is_all_or_none(driver, tmp_path, monkeypatch, capsys):
    cfg = hole_cfg(tmp_path)
    monkeypatch.chdir(tmp_path)
    assert driver.run(driver.check_config(copy.deepcopy(cfg)), nproc=1, dry_run=True) == 0
    out = capsys.readouterr().out
    for name in (H196, H259):
        assert f"[new] output gauss TOY {name}: {out_file(cfg, name)}" in out
    assert '1 filtering runs, 2 outputs' in out and 'spec_Y3_DSigma_lensing_hole1.96' in out
    assert not (tmp_path / 'out').exists()
    run_driver(driver, cfg, monkeypatch, tmp_path)
    paths = [out_file(cfg, n) for n in (H196, H259)]
    t0 = [os.stat(p).st_mtime_ns for p in paths]
    run_driver(driver, cfg, monkeypatch, tmp_path, skip_existing=True)
    assert [os.stat(p).st_mtime_ns for p in paths] == t0                 # all there: kept
    os.replace(paths[1], paths[1] + '.moved')                            # one output of the pass gone
    run_driver(driver, cfg, monkeypatch, tmp_path, skip_existing=True)
    assert os.path.isfile(paths[1]) and os.stat(paths[0]).st_mtime_ns != t0[0]   # the whole pass redone
    t1 = [os.stat(p).st_mtime_ns for p in paths]
    # an output for another hole edge does not match
    with np.load(paths[1]) as f:
        arrays = {k: f[k] for k in f.files}
    meta = json.loads(str(arrays['meta']))
    meta['hole_edge_index'] = 4
    arrays['meta'] = np.array(json.dumps(meta))
    with open(paths[1], 'wb') as f:
        np.savez(f, **arrays)
    run_driver(driver, cfg, monkeypatch, tmp_path, skip_existing=True)
    assert all(os.stat(p).st_mtime_ns != t for p, t in zip(paths, t1))
    assert load_npz(paths[1])['meta']['hole_edge_index'] == 3


##################################################################################
# offline stack

MAPS = [{'tag': 'ya', 'route': 'N', 'unit': 'y'}, {'tag': 'fb', 'route': 'S', 'unit': 'uK', 'band': 'f150'}]
UNION = 'random-s1+s2'


def write_hole_inputs(root, ft, n=(500, 300, 700), seed=3):
    """data, random-s1, random-s2 filterings of MAPS for one filter name: a hole name writes the
    nine bins with zeros inside the hole and the hole keys; 'PLAIN7' writes the same valid bins as
    a plain filter. Returns the catalogue paths."""
    rng = np.random.default_rng(seed)
    i0 = 2
    valid = np.arange(9) >= i0
    cats = {}
    for pos, n_obj, amp in zip(('data', 'random-s1', 'random-s2'), n, (1., 0., 0.)):
        cat = np.zeros((n_obj, 24))
        cat[:, 0], cat[:, 1], cat[:, 2], cat[:, 20] = rng.uniform(0, 40, n_obj), rng.uniform(-10, 10, n_obj), 0.5, 2e13
        cpath = os.path.join(root, 'cat', pos, 'catalog.txt')
        os.makedirs(os.path.dirname(cpath), exist_ok=True)
        np.savetxt(cpath, cat)
        cats[pos] = cpath
        keep = rng.random(n_obj) < 0.6
        path = os.path.join(root, 'selections', pos, 'full_cut', 'CAT', 'sel-a.npz')
        os.makedirs(os.path.dirname(path), exist_ok=True)
        np.savez(path, keep=keep, meta=np.array(json.dumps({'sel_name': 'sel-a', 'n_obj': n_obj,
                                                             'catalogue_file': cpath})))
        for m in MAPS:
            scale = 1e-6 if m['unit'] == 'y' else 0.5
            fmap = np.zeros((n_obj, 9))
            fmap[:, valid] = scale * (amp * np.linspace(2., 0.5, valid.sum()) + rng.normal(size=(n_obj, valid.sum())))
            fmap[rng.integers(n_obj), -1] = 300. * scale                       # an outlier
            fmask = np.zeros((n_obj, 9), np.float32)
            fmask[rng.choice(n_obj, 3, replace=False), :] = 2.
            for name in (ft, 'PLAIN7'):
                meta = {'n_obj': n_obj, 'catalogue_file': cpath, 'map_tag': m['tag'], 'map_unit': m['unit'],
                        'filterType': name}
                if name == 'PLAIN7':
                    arrays = dict(filtmap=fmap[:, valid], filtmask=fmask[:, valid], RApArcmin=R0S[valid],
                                  RApEdgesArcmin=EDGES[i0:])
                else:
                    meta.update(valid_bins=valid.tolist(), r_hole_arcmin=float(EDGES[i0]), hole_edge_index=i0)
                    arrays = dict(filtmap=fmap, filtmask=fmask, RApArcmin=R0S, RApEdgesArcmin=EDGES,
                                  valid_bins=valid, r_hole_arcmin=np.float64(EDGES[i0]), hole_edge_index=np.int64(i0))
                path = os.path.join(root, f'spec_Y3_{name}', m['tag'], 'kszmask', pos, 'full_cut', 'CAT',
                                    f'{name}_filtering.npz')
                os.makedirs(os.path.dirname(path), exist_ok=True)
                np.savez(path, meta=np.array(json.dumps(meta)), **arrays)
    return cats


def stack_cfg(root, ft, cats, tag):
    return {'stack_tag': tag, 'output': {'root': root},
            'paths': {'tsz_root': root,
                      'filtering_template': '{tsz_root}/spec_Y3_{filterType}/{map_tag}/{mask_tag}/{positions}/'
                                            '{field}_{filter_cut}/{cat_name}/{filterType}_filtering.npz',
                      'output_dir': '{tsz_root}/stacks/{stack_tag}'},
            'data': {'filterType': ft, 'mask_tag': 'kszmask', 'field': 'full', 'filter_cut': 'cut',
                     'cat_names': ['CAT'], 'positions': ['data', UNION],
                     'unions': {UNION: ['random-s1', 'random-s2']}, 'differences': [['data', UNION]],
                     'catalogue': dict(cats)},
            'maps': MAPS,
            'selection': {'outlier': ['none', 'thumbstack'], 'multi_map': ['per_map'], 'extra': [None, 'sel-a'],
                          'differences': [[None, 'sel-a']]},
            'errors': {'n_boot': 50, 'seed': 5, 'nproc': 1,
                       'jackknife': {'enabled': True, 'method': 'kmeans', 'n_patch': 12, 'seed': 1, 'n_iter': 10,
                                     'n_sample': 1000}}}


def test_stack_keeps_only_the_valid_bins(tmp_path):
    root = str(tmp_path)
    cats = write_hole_inputs(root, H196)
    res_h = ts.run(stack_cfg(root, H196, cats, 'hole'))
    res_p = ts.run(stack_cfg(root, 'PLAIN7', cats, 'plain'))
    assert res_h['missing'] == [] and res_p['missing'] == []
    n_files = 0
    for group in ('outputs', 'differences', 'sel_differences', 'dd_differences', 'rc_differences'):
        for key, out in res_h[group].items():
            other = res_p[group][key]
            with np.load(out['npz']) as a, np.load(other['npz']) as b:
                assert set(a.files) == set(b.files) | {'r_hole_arcmin', 'hole_edge_index', 'valid_bins'}
                for k in b.files:
                    if k in ('meta', 'filterType'):
                        continue
                    np.testing.assert_array_equal(a[k], b[k], err_msg=f"{group} {key} {k}")
                np.testing.assert_array_equal(a['RApArcmin'], R0S[2:])
                assert a['r_hole_arcmin'] == EDGES[2] and a['hole_edge_index'] == 2
                np.testing.assert_array_equal(a['valid_bins'], np.arange(9) >= 2)
                meta = json.loads(str(a['meta']))
                assert meta['r_hole_arcmin'] == EDGES[2] and meta['hole_edge_index'] == 2
                if 'RApEdgesArcmin' in b.files:
                    np.testing.assert_array_equal(a['RApEdgesArcmin'], EDGES[2:])
            assert [open(p, 'rb').read() for p in out['csv']] == [open(p, 'rb').read() for p in other['csv']]
            n_files += 1
    assert n_files == 2 * 2 * 2 + 2 * 2 + 2 * 2 + 2   # outputs, differences, sel_differences, dd_differences (x 2 labels)


def test_stack_hole_checks_and_nulling_refused(tmp_path):
    root = str(tmp_path)
    cats = write_hole_inputs(root, H196, n=(200, 100, 150))
    path = os.path.join(root, f'spec_Y3_{H196}', 'ya', 'kszmask', 'data', 'full_cut', 'CAT', f'{H196}_filtering.npz')
    d = ts.load_filtering(path)
    assert d['filtmap'].shape == (200, 7) and d['filtmask'].shape == (200, 7)
    np.testing.assert_array_equal(d['RApArcmin'], R0S[2:])
    np.testing.assert_array_equal(d['RApEdgesArcmin'], EDGES[2:])
    cfg = stack_cfg(root, H196, cats, 'hole')
    cfg['nulling'] = {'ref_bin': 0, 'responses': {'by_route': {'N': {'source': 'gaussian', 'fwhm': 1.6,
                                                                       'sampling': 'continuous'}}}}
    with pytest.raises(ValueError, match='nulling is not available'):
        ts.run(cfg)
    with np.load(path) as f:
        good = {k: f[k] for k in f.files}

    def broken(**change):
        arrays = dict(good)
        meta = json.loads(str(arrays['meta']))
        for k, v in change.items():
            if k.startswith('meta_'):
                meta[k[5:]] = v
            elif v is None:
                arrays.pop(k)
            else:
                arrays[k] = v
        arrays['meta'] = np.array(json.dumps(meta))
        bad = os.path.join(root, 'bad.npz')
        np.savez(bad, **arrays)
        return bad

    nonzero = good['filtmap'].copy()
    nonzero[0, 0] = 1.
    shifted = good['valid_bins'].copy()
    shifted[2] = False
    for change in ({'filtmap': nonzero}, {'valid_bins': None}, {'meta_valid_bins': [True] * 9},
                   {'meta_r_hole_arcmin': 1.96}, {'hole_edge_index': np.int64(3)},
                   {'valid_bins': shifted, 'meta_valid_bins': shifted.tolist()},
                   {'meta_filterType': 'DSigma_lensing'}, {'RApEdgesArcmin': None}):
        with pytest.raises(ValueError):
            ts.load_filtering(broken(**change))


def test_base_thumbstack_text_output_with_hole_names(driver, tmp_path, monkeypatch):
    """ThumbStack itself (text saveFiltering, loadFiltering, the variance and catalogMask that follow) runs with a
    list of DSigma_lensing-family names, and its text files equal the driver's .npz of the same pass."""
    from thumbstack import ThumbStack
    from universe import UnivMariana
    from mass_conversion import MassConversionKravtsov14
    from catalog import Catalog
    cfg = hole_cfg(tmp_path, also=True, root_name='out_smoke', mask_hole=True)
    run_driver(driver, cfg, monkeypatch, tmp_path)
    monkeypatch.chdir(tmp_path)
    c = Catalog(UnivMariana(), MassConversionKravtsov14(), name='TOY', nameLong='TOY', out_dir=cfg['data']['cat_dir'],
                save=False, fig_dir=str(tmp_path / 'figs') + '/', cat_fn='catalog_full_cut.txt')
    for col in ('Mstellar', 'Mvir', 'integratedY', 'integratedKSZ', 'integratedTau'):
        setattr(c, col, np.zeros_like(c.RA))
    names = ['DSigma_lensing', H196, H259]
    ts_ = ThumbStack(UnivMariana(), c, driver.read_map_intensity(cfg['maps'][0]['path']),
                     driver.read_mask(cfg['mask']['path']), None, name='TOY', nameLong='TOY', save=True, nProc=1,
                     filterTypes=names, doOnlyFiltering=True, Obs='tsz', output_dir=str(tmp_path / 'text'))
    for name in names:
        base = tmp_path / 'text' / 'TOY' / name
        npz = load_npz(out_file(cfg, name))
        np.testing.assert_allclose(np.genfromtxt(f'{base}_filtmap.txt'), npz['filtmap'], rtol=1e-15, atol=0)
        np.testing.assert_array_equal(ts_.filtMask[name], npz['filtmask'])
        # object 1 has the masked pixel, for every name (no outlier cut: with two near-identical toy objects it
        # rejects both, since it compares |x| with 5 sigma of their tiny scatter); the default call runs too
        assert ts_.catalogMask(filterType=name, outlierReject=False).tolist() == [True, False, True]
        assert ts_.catalogMask(filterType=name).shape == (3,)
        assert ts_.filtVarTrue[name].shape == (3, 9)


def test_smoke_root_guard_nested_and_linked(driver, tmp_path, monkeypatch):
    """alsoStandard's root: '_smoke' as given and after resolving links, and never in or under a spec_Y3_* folder
    of the production root."""
    prod = tmp_path / 'prod'
    (prod / 'spec_Y3_DSigma_lensing' / 'x').mkdir(parents=True)
    ok = driver.smoke_root_ok
    assert ok(str(prod / 'hole_smoke'), str(prod))                                   # $TSZ/hole_smoke
    assert ok(str(tmp_path / 'elsewhere' / 'a_smoke'), str(prod))
    assert ok(str(prod / 'stacks' / 'b_smoke'), str(prod))
    assert not ok(str(prod), str(prod))
    assert not ok(str(prod / 'hole'), str(prod))
    for bad in ('spec_Y3_DSigma_lensing/a_smoke', 'spec_Y3_DSigma_lensing/x/y/a_smoke', 'spec_Y3_foo_smoke',
                'spec_Y3_DSigma_lensing_hole1.96/c_smoke'):
        assert not ok(str(prod / bad), str(prod)), bad
    link = tmp_path / 'link_smoke'
    os.symlink(str(prod), str(link))                                                  # a link to the production root
    assert not ok(str(link), str(prod))
    link2 = tmp_path / 'link2_smoke'
    os.symlink(str(prod / 'spec_Y3_DSigma_lensing' / 'x'), str(link2))
    assert not ok(str(link2), str(prod))
    monkeypatch.setattr(driver, 'PRODUCTION_ROOT', str(prod))
    cfg = hole_cfg(tmp_path, also=True, root_name='prod/spec_Y3_DSigma_lensing/z_smoke')
    with pytest.raises(ValueError, match='spec_Y3_'):
        driver.check_config(cfg)
    driver.check_config(hole_cfg(tmp_path, also=True, root_name='prod/hole_smoke'))


def test_nonfinite_stamp_does_not_abort(driver, tmp_path, monkeypatch):
    """A NaN map pixel near an object makes its row non-finite (0 x NaN inside the hole); the pass still writes
    every file, and the other rows keep exact zeros inside the hole."""
    from pixell import enmap
    cfg = hole_cfg(tmp_path)
    m = enmap.read_map(cfg['maps'][0]['path'])
    pix = enmap.sky2pix(m.shape, m.wcs, np.array([DEC0[1], RA0[1]]) * np.pi / 180)
    m[int(round(pix[0])), int(round(pix[1]))] = np.nan
    enmap.write_map(cfg['maps'][0]['path'], m, extra={'BUNIT': 'uK'})
    run_driver(driver, cfg, monkeypatch, tmp_path)
    for name, i0 in ((H196, 2), (H259, 3)):
        d = load_npz(out_file(cfg, name))
        finite = np.all(np.isfinite(d['filtmap']), axis=1)
        assert finite.tolist() == [True, False, True]
        assert np.all(d['filtmap'][finite][:, :i0] == 0.)
