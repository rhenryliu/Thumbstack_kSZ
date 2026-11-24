"""Tests of the central-hole CAP (`diskring_hole`) in the tSZ filtering driver (desi/spec_Y3/make_tsz_stacks_yaml.py).

Driver: the config keys (holeEdgeIndices on the lensing grid of the v2 filter whatever the run's grid, alsoStandard
allowed in the production root), the instance names and their folders, one pass writing one .npz per filter with
r_hole_arcmin / hole_lensing_edge_index / filtmask_radius, the CAP's (`diskring`) block bit-identical to a plain CAP
run of the driver, the hole files' CAP filtmask and annulus area, the Gaussian's answer, a single hole name with its
own ring's filtmask, the dry run listing every output, --skip-existing all or nothing, and the overwrite rule (an
existing output of another run is refused; the same pass may be redone). The configs of configs/tsz/wide_hole_*.yaml.
Synthetic inputs only, on the set-up of tests/test_tsz_driver.py.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import copy
import os
import sys

import numpy as np
import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))
sys.path.insert(0, os.path.dirname(__file__))

import dsigma_lensing as dl  # noqa: E402
import tsz_maps  # noqa: E402
from test_tsz_driver import FWHM, gaussian_map, load_npz, run_driver, write_inputs  # noqa: E402

EDGES = dl.bins_from_geomean_monotonic(np.linspace(1.0, 6.0, 9), pick='geom')[0]
C196, C259 = 'diskring_hole1.96', 'diskring_hole2.59'
GRID = {'rApMinArcmin': 5., 'rApMaxArcmin': 15., 'nRAp': 6}
RWIDE = np.linspace(5., 15., 6)
ARCMIN = np.pi / 180. / 60.
CONFIGS = os.path.join(ROOT, 'desi', 'spec_Y3', 'configs', 'tsz')


@pytest.fixture(scope='module')
def driver():
    pytest.importorskip('thumbstack')
    pytest.importorskip('sharedmem')
    import make_tsz_stacks_yaml
    return make_tsz_stacks_yaml


def wide_cfg(tmp_path, also=True, idx=(2, 3), root_name='out', amp=50.):
    cfg = write_inputs(tmp_path, {'gauss': (gaussian_map(amp), 'uK', 'uK')})
    root = tmp_path / root_name
    cfg['output'] = {'root': str(root), 'workdir': str(root / 'cwd')}
    cfg['data']['fig_dir'] = str(root / 'figs') + '/'
    cfg['stack'] = dict(filterType='diskring_hole', holeEdgeIndices=list(idx), nproc=1, **GRID)
    if also:
        cfg['stack']['alsoStandard'] = True
    return cfg


def out_file(cfg, name, limit=None):
    d = tsz_maps.output_dir(cfg['output']['root'], name, 'gauss', 'ones', 'data', 'full', 'cut', limit, grid='r5-15-n6')
    return tsz_maps.filtering_path(d, 'TOY', name)


##################################################################################
# config

def test_names_follow_the_lensing_grid(driver, tmp_path):
    cfg = driver.check_config(wide_cfg(tmp_path))
    got = driver.filter_names(cfg)
    assert [f['name'] for f in got] == ['diskring', C196, C259]
    assert [f['r_hole_arcmin'] for f in got] == [None, EDGES[2], EDGES[3]]          # the exact edges
    assert [f['hole_lensing_edge_index'] for f in got] == [None, 2, 3]
    assert all(f['hole_edge_index'] is None for f in got)
    (e,) = driver.build_plan(cfg)
    assert [f['output_file'] for f in e['filters']] == [out_file(cfg, n) for n in ('diskring', C196, C259)]
    assert '/spec_Y3_diskring_hole1.96_r5-15-n6/gauss/' in e['filters'][1]['output_file']
    cfg2 = driver.check_config(wide_cfg(tmp_path, also=False, idx=(3,)))
    assert [f['name'] for f in driver.filter_names(cfg2)] == [C259]


@pytest.mark.parametrize('change', [
    {'holeEdgeIndices': None}, {'holeEdgeIndices': []}, {'holeEdgeIndices': [2, 2]}, {'holeEdgeIndices': [10]},
    {'holeEdgeIndices': [-1]}, {'holeEdgeIndices': [True]}, {'holeEdgeIndices': 2}, {'holeEdgeIndices': [2.0]},
    {'holeEdgeIndices': [8]},                                  # 5.69' is not inside the 5' aperture
    {'rApMinArcmin': None, 'rApMaxArcmin': None, 'nRAp': None},   # ThumbStack's 1-6' CAP grid: 1.96' > 1'
    {'alsoStandard': 'yes'}, {'filterType': 'diskring_hole1.96'},
    {'filterType': 'diskring'},                                # holeEdgeIndices on another filter
])
def test_config_refusals(driver, tmp_path, change):
    cfg = wide_cfg(tmp_path)
    cfg['stack'].update(change)
    for k in [k for k, v in cfg['stack'].items() if v is None and k != 'holeEdgeIndices']:
        del cfg['stack'][k]
    with pytest.raises(ValueError):
        driver.check_config(cfg)


def test_also_standard_allowed_in_the_production_root(driver, tmp_path):
    cfg = wide_cfg(tmp_path)
    root = driver.PRODUCTION_ROOT
    cfg['output'] = {'root': root, 'workdir': root + '/wide_hole/thumbstack_cwd'}
    cfg['data']['fig_dir'] = root + '/wide_hole/figs/'
    assert [f['name'] for f in driver.filter_names(driver.check_config(cfg))] == ['diskring', C196, C259]


def test_repo_configs(driver):
    """configs/tsz/wide_hole_*.yaml: the planck_dust grid and objects, the hole_*.yaml maps, three filters per pass."""
    names = ['wide_hole_BGS.yaml', 'wide_hole_LRG.yaml', 'wide_hole_random_BGS.yaml', 'wide_hole_random_LRG.yaml',
             'wide_hole_smoke_LRG.yaml']
    for n in names:
        cfg = driver.load_config(os.path.join(CONFIGS, n))
        assert [f['name'] for f in driver.filter_names(cfg)] == ['diskring', C196, C259]
        assert tsz_maps.aperture_grid_tag(cfg['stack']) == 'r5-15-n6'
        if 'smoke' in n:
            assert cfg['output']['root'].endswith('/wide_hole_smoke')
            continue
        sample = 'BGS' if 'BGS' in n else 'LRG'
        rnd = 'random_' if 'random' in n else ''
        with open(os.path.join(CONFIGS, f'hole_{rnd}{sample}.yaml')) as f:
            hole = yaml.safe_load(f)
        with open(os.path.join(CONFIGS, f'planck_dust_{rnd}{sample}.yaml')) as f:
            pd = yaml.safe_load(f)
        assert cfg['maps'] == hole['maps'] and cfg['map_defaults'] == hole['map_defaults']
        for key in ('cat_names', 'cat_dir', 'cat_fn', 'field', 'filter_cut'):
            assert cfg['data'][key] == pd['data'][key] == hole['data'][key]
        assert cfg['mask'] == pd['mask'] and cfg['positions'] == pd['positions']
        assert cfg['output']['root'] == driver.PRODUCTION_ROOT
        assert {k: cfg['stack'][k] for k in GRID} == {k: pd['stack'][k] for k in GRID}


##################################################################################
# runs

def test_one_pass_end_to_end(driver, tmp_path, monkeypatch):
    """One pass writes three files: the CAP's equals a plain CAP run of the driver on the same grid bit for bit; the
    hole files carry their keys, the CAP's filtmask, the annulus area, and the Gaussian's answer at the width
    broadened by the stamp's bilinear interpolation."""
    from pixell import enmap
    cfg = wide_cfg(tmp_path)
    mask = enmap.read_map(cfg['mask']['path'])                       # a masked pixel 3' from the second object
    pix = enmap.sky2pix(mask.shape, mask.wcs, np.array([0.0113, 0.0123 + 3. / 60]) * np.pi / 180)
    mask[int(round(pix[0])), int(round(pix[1]))] = 0.
    enmap.write_map(cfg['mask']['path'], mask)
    run_driver(driver, cfg, monkeypatch, tmp_path)
    std = load_npz(out_file(cfg, 'diskring'))
    plain = copy.deepcopy(cfg)
    plain['stack'] = dict(filterType='diskring', nproc=1, **GRID)
    plain['output'] = {'root': str(tmp_path / 'plain'), 'workdir': str(tmp_path / 'plain' / 'cwd')}
    plain['data']['fig_dir'] = str(tmp_path / 'plain' / 'figs') + '/'
    run_driver(driver, plain, monkeypatch, tmp_path)
    ref = load_npz(out_file(plain, 'diskring'))
    assert set(std) == set(ref) == {'filtmap', 'filtmask', 'RApArcmin', 'filtarea', 'meta'}
    for k in ('filtmap', 'filtmask', 'RApArcmin', 'filtarea'):
        np.testing.assert_array_equal(std[k], ref[k])
        assert std[k].dtype == ref[k].dtype
    assert std['meta']['filter_pass'] == ['diskring', C196, C259]
    assert std['meta']['filtmask_radius'].startswith('sqrt(2) R') and 'filtmask_radius' not in ref['meta']
    assert std['filtmask'][1, 0] > 0 and std['filtmask'][0, -1] == 0
    s = FWHM / np.sqrt(8 * np.log(2))
    s_eff = np.sqrt(s**2 + 0.5**2 / 6.)
    for name, i in ((C196, 2), (C259, 3)):
        d = load_npz(out_file(cfg, name))
        assert set(d) == {'filtmap', 'filtmask', 'RApArcmin', 'filtarea', 'meta', 'r_hole_arcmin',
                          'hole_lensing_edge_index'}
        assert d['r_hole_arcmin'] == EDGES[i] and d['hole_lensing_edge_index'] == i
        meta = d['meta']
        assert (meta['filterType'], meta['hole_lensing_edge_index'], meta['r_hole_arcmin']) == (name, i, EDGES[i])
        assert meta['filtmask_radius'].startswith('sqrt(2) R') and meta['hole_reference_edges_arcmin'] == EDGES.tolist()
        np.testing.assert_array_equal(d['filtmask'], std['filtmask'])          # the same objects masked
        np.testing.assert_allclose(d['filtarea'] / ARCMIN**2, np.pi * (RWIDE**2 - EDGES[i]**2), rtol=0.02)
        assert np.all(d['filtarea'] < std['filtarea'])
        h, a = EDGES[i]**2 / (2 * s_eff**2), RWIDE**2 / (2 * s_eff**2)
        exact = 50. * ARCMIN**2 * np.exp(-h) * (1. - np.exp(h - a))**2
        # the holes leave only the tail of this 2.3' Gaussian (13% of its flux beyond 1.96'), so the pixelised hole
        # edge on the 0.25' stamp shows: measured 3.5-5.3% low, the same at every R (the tail is all in the annulus)
        assert np.all(np.abs(d['filtmap'] / exact[None, :] - 1) < 0.07)
        assert np.ptp(d['filtmap'] / exact[None, :], axis=1).max() < 1e-3


def test_single_hole_keeps_its_own_ring(driver, tmp_path, monkeypatch):
    """A single hole name (no alsoStandard, one edge) is not a pass: its filtmask counts its own ring."""
    cfg = wide_cfg(tmp_path, also=False, idx=(2,))
    run_driver(driver, cfg, monkeypatch, tmp_path)
    d = load_npz(out_file(cfg, C196))
    assert d['meta']['filtmask_radius'].startswith('sqrt(2 R^2 - r_h^2)') and 'filter_pass' not in d['meta']
    two = wide_cfg(tmp_path, also=True, root_name='out2')
    run_driver(driver, two, monkeypatch, tmp_path)
    d2 = load_npz(out_file(two, C196))
    np.testing.assert_array_equal(d['filtmap'], d2['filtmap'])
    np.testing.assert_array_equal(d['filtarea'], d2['filtarea'])


def test_dry_run_skip_existing_and_overwrite_rule(driver, tmp_path, monkeypatch, capsys):
    cfg = wide_cfg(tmp_path)
    monkeypatch.chdir(tmp_path)
    assert driver.run(driver.check_config(copy.deepcopy(cfg)), nproc=1, dry_run=True) == 0
    out = capsys.readouterr().out
    for name in ('diskring', C196, C259):
        assert f"[new] output gauss TOY {name}: {out_file(cfg, name)}" in out
    assert '1 filtering runs, 3 outputs' in out and 'lensing bin edge 2' in out
    assert not (tmp_path / 'out').exists()
    # a CAP output of another run at the target path: refused in the dry run and in the run
    plain = copy.deepcopy(cfg)
    plain['stack'] = dict(filterType='diskring', nproc=1, **GRID)
    run_driver(driver, plain, monkeypatch, tmp_path)
    foreign = out_file(cfg, 'diskring')
    t_foreign = os.stat(foreign).st_mtime_ns
    assert driver.run(driver.check_config(copy.deepcopy(cfg)), nproc=1, dry_run=True) == 1
    assert 'REFUSED: written by another run: filter_pass' in capsys.readouterr().out
    for skip in (False, True):
        with pytest.raises(ValueError, match='refusing to overwrite'):
            driver.run(driver.check_config(copy.deepcopy(cfg)), nproc=1, skip_existing=skip)
    assert os.stat(foreign).st_mtime_ns == t_foreign and not os.path.exists(out_file(cfg, C196))
    # in a clean root: the pass, then --skip-existing keeps it, and a rerun of the same pass may replace it
    cfg = wide_cfg(tmp_path, root_name='clean')
    run_driver(driver, cfg, monkeypatch, tmp_path)
    paths = [out_file(cfg, n) for n in ('diskring', C196, C259)]
    t0 = [os.stat(p).st_mtime_ns for p in paths]
    run_driver(driver, cfg, monkeypatch, tmp_path, skip_existing=True)
    assert [os.stat(p).st_mtime_ns for p in paths] == t0
    os.replace(paths[2], paths[2] + '.moved')                            # one output of the pass gone
    run_driver(driver, cfg, monkeypatch, tmp_path, skip_existing=True)
    assert os.path.isfile(paths[2]) and os.stat(paths[0]).st_mtime_ns != t0[0]   # the whole pass redone
    capsys.readouterr()
    assert driver.run(driver.check_config(copy.deepcopy(cfg)), nproc=1, dry_run=True) == 0
    assert capsys.readouterr().out.count('exists, same pass') == 3
    # the pass with one hole only is another pass: its existing files are refused
    one = copy.deepcopy(cfg)
    one['stack']['holeEdgeIndices'] = [2]
    with pytest.raises(ValueError, match='refusing to overwrite'):
        driver.run(driver.check_config(one), nproc=1)



def test_map_and_mask_identity_and_plain_cap_guard(driver, tmp_path, monkeypatch, capsys):
    """A pass records the map's size and mtime and the mask's path, size and mtime; a map rewritten at the same path
    (or a replaced mask) makes --skip-existing redo nothing silently: the existing outputs are refused. A later plain CAP
    (diskring) run at the same map tag and grid refuses to overwrite the pass's CAP file. Existing filters' meta keys
    are unchanged (no map_size in a plain run's meta)."""
    cfg = wide_cfg(tmp_path)
    run_driver(driver, cfg, monkeypatch, tmp_path)
    paths = [out_file(cfg, n) for n in ('diskring', C196, C259)]
    meta = load_npz(paths[1])['meta']
    st = os.stat(cfg['maps'][0]['path'])
    sk = os.stat(cfg['mask']['path'])
    assert (meta['map_size'], meta['map_mtime']) == (st.st_size, st.st_mtime)
    assert (meta['mask_path'], meta['mask_size'], meta['mask_mtime']) == (cfg['mask']['path'], sk.st_size, sk.st_mtime)
    t0 = [os.stat(p).st_mtime_ns for p in paths]
    run_driver(driver, cfg, monkeypatch, tmp_path, skip_existing=True)
    assert [os.stat(p).st_mtime_ns for p in paths] == t0
    # the map rewritten at the same path (new mtime): neither kept as matching nor overwritten
    os.utime(cfg['maps'][0]['path'], ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
    for skip in (False, True):
        with pytest.raises(ValueError, match='refusing to overwrite.*map_mtime'):
            driver.run(driver.check_config(copy.deepcopy(cfg)), nproc=1, skip_existing=skip)
    assert [os.stat(p).st_mtime_ns for p in paths] == t0
    os.utime(cfg['maps'][0]['path'], ns=(st.st_atime_ns, st.st_mtime_ns))
    run_driver(driver, cfg, monkeypatch, tmp_path, skip_existing=True)
    assert [os.stat(p).st_mtime_ns for p in paths] == t0                   # back to matching: kept
    # a replaced mask (another path): refused
    other = copy.deepcopy(cfg)
    alt = str(tmp_path / 'mask2.fits')
    with open(cfg['mask']['path'], 'rb') as a, open(alt, 'wb') as b:
        b.write(a.read())
    other['mask']['path'] = alt
    with pytest.raises(ValueError, match='refusing to overwrite.*mask_path'):
        driver.run(driver.check_config(other), nproc=1, skip_existing=True)
    # a plain CAP run at the same tag and grid: refused, the pass's file kept
    plain = copy.deepcopy(cfg)
    plain['stack'] = dict(filterType='diskring', nproc=1, **GRID)
    capsys.readouterr()
    assert driver.run(driver.check_config(copy.deepcopy(plain)), nproc=1, dry_run=True) == 1
    assert 'REFUSED: written by the central-hole CAP pass' in capsys.readouterr().out
    with pytest.raises(ValueError, match='refusing to overwrite'):
        driver.run(driver.check_config(copy.deepcopy(plain)), nproc=1)
    assert [os.stat(p).st_mtime_ns for p in paths] == t0
    # a plain CAP run elsewhere writes no new meta keys
    plain['output'] = {'root': str(tmp_path / 'plainroot'), 'workdir': str(tmp_path / 'plainroot' / 'cwd')}
    plain['data']['fig_dir'] = str(tmp_path / 'plainroot' / 'figs') + '/'
    run_driver(driver, plain, monkeypatch, tmp_path)
    pm = load_npz(out_file(plain, 'diskring'))['meta']
    assert not {'map_size', 'map_mtime', 'mask_size', 'mask_mtime', 'filtmask_radius'} & set(pm)
