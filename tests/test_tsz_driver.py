"""Tests of the tSZ per-object filtering driver (desi/spec_Y3/make_tsz_stacks_yaml.py, tsz_maps.py and
make_tsz_random_catalog.py).

Map tags and paths for every pilot default and the alternatives; a Gaussian known answer end to end
through the driver and TszThumbStack, in y and in uK, as tests/test_dsigma_lensing.py does for the
library; the .npz equal to ThumbStack's own text output on the same tiny case; IQU input read as
Stokes I; the seeded random subsample. Synthetic maps only (a few hundred pixels a side).
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))

import dsigma_lensing as dl  # noqa: E402
import tsz_maps  # noqa: E402
import make_tsz_random_catalog as mrc  # noqa: E402

R0S = np.linspace(1.0, 6.0, 9)
EDGES = dl.bins_from_geomean_monotonic(R0S, pick='geom')[0]
ARCMIN = np.pi / 180. / 60.
DR6 = '/global/cfs/cdirs/cmb/data/act_dr6/dr6.02'
NROOT, SROOT = DR6 + '/nilc/published', DR6 + '/maps/published'

PILOT_N = [
    ({'deproj': 'none'}, 'act-planck_dr6.02_nilc_ComptonY.fits', 'nilc-fid'),
    ({'deproj': 'cib', 'beta': 1.6, 'T': 10.7}, 'act-planck_dr6.02_nilc_ComptonY_deproj_cib_1.6_10.7.fits',
     'nilc-cib_b1.6_T10.7'),
    ({'deproj': 'cib', 'beta': 1.6, 'T': 24.0}, 'act-planck_dr6.02_nilc_ComptonY_deproj_cib_1.6_24.0.fits',
     'nilc-cib_b1.6_T24.0'),
    ({'deproj': 'cib-dbeta', 'beta': 1.6, 'T': 10.7},
     'act-planck_dr6.02_nilc_ComptonY_deproj_cib_cibdBeta_1.6_10.7.fits', 'nilc-cib-dbeta_b1.6_T10.7'),
    ({'deproj': 'cib-dbeta', 'beta': 1.6, 'T': 24.0},
     'act-planck_dr6.02_nilc_ComptonY_deproj_cib_cibdBeta_1.6_24.0.fits', 'nilc-cib-dbeta_b1.6_T24.0'),
]
PILOT_S = [({'data': 'act-planck', 'time': 'daynight', 'freq': f, 'sources': 'map_srcfree', 'granularity': 'coadd'},
            f'act-planck_dr6.02_coadd_AA_daynight_{f}_map_srcfree.fits', f'sf-actplanck-daynight-{f}-srcfree-coadd')
           for f in ('f090', 'f150', 'f220')]
ALT_N = [
    ({'deproj': 'cib-dT', 'beta': 1.6, 'T': 10.7}, 'act-planck_dr6.02_nilc_ComptonY_deproj_cib_cibdT_1.6_10.7.fits',
     'nilc-cib-dT_b1.6_T10.7'),
    ({'deproj': 'cib-dbeta-dT', 'beta': 1.6, 'T': 10.7},
     'act-planck_dr6.02_nilc_ComptonY_deproj_cib_cibdBeta_cibdT_1.6_10.7.fits', 'nilc-cib-dbeta-dT_b1.6_T10.7'),
    ({'deproj': 'cib', 'beta': 1, 'T': 24}, 'act-planck_dr6.02_nilc_ComptonY_deproj_cib_1.0_24.0.fits',
     'nilc-cib_b1.0_T24.0'),
]
ALT_S = [
    ({'data': 'act', 'time': 'night', 'freq': 'f150', 'sources': 'map', 'granularity': 'coadd'},
     'act_dr6.02_coadd_AA_night_f150_map.fits', 'sf-act-night-f150-map-coadd'),
    ({'data': 'act_dr4dr6', 'time': 'daynight', 'freq': 'f090', 'sources': 'map_srcfree', 'granularity': 'coadd'},
     'act_dr4dr6_coadd_AA_daynight_f090_map_srcfree.fits', 'sf-actdr4dr6-daynight-f090-srcfree-coadd'),
    ({'data': 'act-planck_dr4dr6', 'time': 'night', 'freq': 'f150', 'sources': 'map', 'granularity': 'coadd'},
     'act-planck_dr4dr6_coadd_AA_night_f150_map.fits', 'sf-actplanckdr4dr6-night-f150-map-coadd'),
    ({'data': 'act', 'time': 'night', 'freq': 'f150', 'sources': 'map', 'granularity': 'array', 'array': 'pa5'},
     'act_dr6.02_std_AA_night_pa5_f150_4way_coadd_map.fits', 'sf-act-night-f150-map-pa5'),
    ({'data': 'act', 'time': 'day', 'freq': 'f220', 'sources': 'map_srcfree', 'granularity': 'array', 'array': 'pa4'},
     'act_dr6.02_std_AA_day_pa4_f220_4way_coadd_map_srcfree.fits', 'sf-act-day-f220-srcfree-pa4'),
]


def exact_bin_mean(a, b, s):
    """Lensing-bin mean of DeltaSigma for a unit-flux Gaussian (pi R0^2 removed) [arcmin^-2]."""
    r0 = np.sqrt(a * b)
    return dl.gaussian_lensing_bin_profile(np.array([a, b]), np.array([r0]), s)[0] / (np.pi * r0**2)


def gaussian(r, s):
    return np.exp(-r**2 / (2 * s**2)) / (2 * np.pi * s**2)


##################################################################################
# tags and paths

@pytest.mark.parametrize('keys, fname, tag', PILOT_N + ALT_N)
def test_route_n_tags(keys, fname, tag):
    got = tsz_maps.resolve_map(dict(keys, route='N', root=NROOT), check_exists=False)
    assert got == (os.path.join(NROOT, fname), 'y', tag)


@pytest.mark.parametrize('keys, fname, tag', PILOT_S + ALT_S)
def test_route_s_tags(keys, fname, tag):
    got = tsz_maps.resolve_map(dict(keys, route='S', root=SROOT), check_exists=False)
    assert got == (os.path.join(SROOT, fname), 'uK', tag)
    assert tsz_maps.map_nu_hz(dict(keys, route='S')) == float(keys['freq'][1:]) * 1e9


@pytest.mark.skipif(not os.path.isdir(DR6), reason='ACT DR6.02 not on this machine')
def test_pilot_and_alternative_files_exist():
    for keys, _, tag in PILOT_N + ALT_N[:2]:
        assert tsz_maps.resolve_map(dict(keys, route='N', root=NROOT))[2] == tag
    for keys, _, tag in PILOT_S + ALT_S:
        assert tsz_maps.resolve_map(dict(keys, route='S', root=SROOT))[2] == tag
    with pytest.raises(FileNotFoundError):  # no ACT DR4+DR6 f220 coadd
        tsz_maps.resolve_map({'route': 'S', 'root': SROOT, 'data': 'act_dr4dr6', 'time': 'night',
                              'freq': 'f220', 'sources': 'map', 'granularity': 'coadd'})
    with pytest.raises(FileNotFoundError):  # the cibdBeta_cibdT maps are at T = 10.7 K only
        tsz_maps.resolve_map({'route': 'N', 'root': NROOT, 'deproj': 'cib-dbeta-dT', 'beta': 1.6, 'T': 24.0})


def test_override_and_missing_file(tmp_path):
    p = tmp_path / 'm.fits'
    with pytest.raises(FileNotFoundError):
        tsz_maps.resolve_map({'path': str(p), 'tag': 'mine', 'unit': 'uK'})
    p.write_bytes(b'')
    assert tsz_maps.resolve_map({'path': str(p), 'tag': 'mine', 'unit': 'uK'}) == (str(p), 'uK', 'mine')
    with pytest.raises(FileNotFoundError):
        tsz_maps.resolve_map({'route': 'N', 'root': str(tmp_path), 'deproj': 'none'})


@pytest.mark.parametrize('cfg', [
    {'route': 'N', 'root': '/r', 'deproj': 'none', 'beta': 1.6},              # fid takes no beta
    {'route': 'N', 'root': '/r', 'deproj': 'cib', 'beta': 1.6},               # no T
    {'route': 'N', 'root': '/r', 'deproj': 'cmb', 'beta': 1.6, 'T': 10.7},    # unknown deprojection
    {'route': 'N', 'deproj': 'none'},                                          # no root
    {'route': 'N', 'root': '/r', 'deproj': 'none', 'freq': 'f090'},          # key of route S
    {'route': 'S', 'root': '/r', 'data': 'act', 'time': 'night', 'freq': 'f150', 'sources': 'map',
     'granularity': 'coadd', 'array': 'pa5'},                                  # array on a coadd
    {'route': 'S', 'root': '/r', 'data': 'act', 'time': 'daynight', 'freq': 'f150', 'sources': 'map',
     'granularity': 'array', 'array': 'pa5'},                                  # no daynight per array
    {'route': 'S', 'root': '/r', 'data': 'act-planck', 'time': 'night', 'freq': 'f150', 'sources': 'map',
     'granularity': 'array', 'array': 'pa5'},                                  # per array is ACT only
    {'route': 'S', 'root': '/r', 'data': 'act', 'time': 'day', 'freq': 'f150', 'sources': 'map',
     'granularity': 'coadd'},                                                  # no day coadd
    {'route': 'S', 'root': '/r', 'data': 'act', 'time': 'night', 'freq': 'f145', 'sources': 'map',
     'granularity': 'coadd'},
    {'route': 'S', 'root': '/r', 'data': 'act', 'time': 'night', 'freq': 'f150', 'sources': 'srcfree',
     'granularity': 'coadd'},
    {'path': '/r/m.fits', 'tag': 'm'},                                         # override without unit
    {'path': '/r/m.fits', 'tag': 'm', 'unit': 'K'},
    {'path': '/r/m.fits', 'tag': 'a/b', 'unit': 'uK'},
    {'deproj': 'none', 'root': '/r'},                                          # no route
])
def test_inconsistent_keys_raise(cfg):
    with pytest.raises(ValueError):
        tsz_maps.resolve_map(cfg, check_exists=False)


def test_output_layout_and_root_guard(tmp_path):
    d = tsz_maps.output_dir('/T', 'DSigma_lensing', 'nilc-fid', 'kszmask', 'data', 'full', 'no_src_with_cluster_mask')
    assert d == '/T/spec_Y3_DSigma_lensing/nilc-fid/kszmask/data/full_no_src_with_cluster_mask'
    d = tsz_maps.output_dir('/T', 'diskring', 'sf-act-night-f150-map-pa5', 'kszmask', 'random-s3', 'NGC', 'nopairs',
                            limit=20000)
    assert d == '/T/spec_Y3_diskring/sf-act-night-f150-map-pa5/kszmask/random-s3/NGC_nopairs_limit20000'
    assert tsz_maps.filtering_path(d, 'X', 'diskring') == d + '/X/diskring_filtering.npz'
    assert tsz_maps.positions_tag({'type': 'random', 'seed': 7}) == 'random-s7'
    assert tsz_maps.random_catalogue_dir('/T', 7) == '/T/catalogues/random-s7/'
    for bad in ({'type': 'random'}, {'type': 'random', 'seed': 1.5}, {'type': 'shuffled'}):
        with pytest.raises(ValueError):
            tsz_maps.positions_tag(bad)
    tsz_maps.check_inside(str(tmp_path / 'a' / 'b.npz'), str(tmp_path))
    for bad in (str(tmp_path / '..' / 'x.npz'), str(tmp_path), str(tmp_path) + 'x/y.npz'):
        with pytest.raises(ValueError):
            tsz_maps.check_inside(bad, str(tmp_path))


##################################################################################
# random subsample

def test_random_subsample(tmp_path):
    src = tmp_path / 'src' / 'C' / 'cat.txt'
    src.parent.mkdir(parents=True)
    lines = [f"{i} {i * 0.5:.3f} 0.4\n" for i in range(50)]
    src.write_text(''.join(lines))
    data = tmp_path / 'data' / 'C' / 'cat.txt'
    data.parent.mkdir(parents=True)
    data.write_text('1 2 3\n' * 20)
    assert mrc.count_lines(str(src)) == 50
    root = tmp_path / 'out'
    cfg = {'output': {'root': str(root)},
           'data': {'field': 'full', 'filter_cut': 'x', 'cat_fn': 'cat.txt', 'cat_names': ['C'],
                    'cat_dir': str(tmp_path / 'data')},
           'positions': {'type': 'random', 'seed': 3, 'n_random': None, 'source_cat_dir': str(tmp_path / 'src')}}
    (entry,) = mrc.random_plan(cfg)
    assert entry['target_file'] == str(root / 'catalogues' / 'random-s3' / 'C' / 'cat.txt')
    meta = mrc.make_random_catalogue(entry, str(root))
    got = open(entry['target_file']).readlines()
    assert len(got) == meta['n_random'] == meta['n_data_rows'] == 20 and meta['n_source_rows'] == 50
    idx = [lines.index(g) for g in got]
    assert idx == sorted(idx) and len(set(idx)) == 20          # verbatim rows, in file order
    assert idx == list(mrc.draw_rows(50, 20, 3))                 # reproducible from the seed
    assert idx != list(mrc.draw_rows(50, 20, 4))
    assert mrc.sidecar_matches(entry)
    np.testing.assert_array_equal(np.load(entry['target_file'] + '.rows.npy'), idx)   # the draw is on disk
    with pytest.raises(ValueError):
        mrc.sidecar_matches(dict(entry, seed=4))
    os.utime(src, (1.e9, 1.e9))                                  # a rewritten source is not the same draw
    with pytest.raises(ValueError, match='drawn as'):
        mrc.sidecar_matches(entry)
    with pytest.raises(ValueError):
        mrc.draw_rows(10, 11, 0)
    assert mrc.random_plan({'positions': {'type': 'data'}}) == []


##################################################################################
# end to end through the driver


@pytest.fixture(scope='module')
def driver():
    """The driver imports ThumbStack (rhliu_tSZ environment); skip only the tests that use it."""
    pytest.importorskip('thumbstack')
    pytest.importorskip('sharedmem')
    import make_tsz_stacks_yaml
    return make_tsz_stacks_yaml


# three objects off the pixel grid, 1 deg apart (stamps are 17.25' wide)
RA0 = np.array([-1.0071, 0.0123, 0.9944])
DEC0 = np.array([-0.0071, 0.0113, 0.0042])
FWHM = 2.3


def gaussian_map(amp, ncomp=None, junk=1.e3):
    """0.5' CAR map with a 2.3'-FWHM Gaussian of integrated flux amp [unit arcmin^2] at each object."""
    from pixell import enmap
    shape, wcs = enmap.geometry(pos=np.array([[-0.6, -1.6], [0.6, 1.6]]) * np.pi / 180, res=0.5 * ARCMIN, proj='car')
    pos = enmap.posmap(shape, wcs)
    s = FWHM / np.sqrt(8 * np.log(2))
    m = np.zeros(shape)
    for ra, dec in zip(RA0, DEC0):
        r = np.hypot((pos[1] - ra * np.pi / 180) * np.cos(dec * np.pi / 180), pos[0] - dec * np.pi / 180) / ARCMIN
        m += amp * gaussian(r, s)
    if ncomp is None:
        return enmap.ndmap(m.astype(np.float32), wcs)
    iqu = np.full((ncomp,) + shape, junk, dtype=np.float32)
    iqu[0] = m
    return enmap.ndmap(iqu, wcs)


def write_inputs(tmp_path, maps, nobj=3):
    """Mask, catalogue (ThumbStack's 24 columns) and config of a tiny run; maps: {name: (enmap, unit, bunit)}."""
    from pixell import enmap
    any_map = next(iter(maps.values()))[0]
    mask = enmap.ones(any_map.shape[-2:], any_map.wcs)
    enmap.write_map(str(tmp_path / 'mask.fits'), mask)
    cat_dir = tmp_path / 'cats'
    (cat_dir / 'TOY').mkdir(parents=True, exist_ok=True)
    cat = np.zeros((nobj, 24))
    cat[:, 0], cat[:, 1], cat[:, 2] = RA0[:nobj], DEC0[:nobj], 0.5
    cat[:, 15] = [100., -200., 300.][:nobj]
    np.savetxt(cat_dir / 'TOY' / 'catalog_full_cut.txt', cat)
    map_cfgs = []
    for name, (m, unit, bunit) in maps.items():
        path = str(tmp_path / f'{name}.fits')
        enmap.write_map(path, m, extra={'BUNIT': bunit} if bunit else {})
        map_cfgs.append({'path': path, 'tag': name, 'unit': unit})
    root = tmp_path / 'out'
    cfg = {'output': {'root': str(root), 'workdir': str(root / 'cwd')},
           'stack': {'filterType': 'DSigma_lensing', 'nproc': 1},
           'mask': {'path': str(tmp_path / 'mask.fits'), 'tag': 'ones'},
           'data': {'cat_type': 'LRG', 'field': 'full', 'filter_cut': 'cut', 'cat_names': ['TOY'],
                    'cat_dir': str(cat_dir) + '/', 'cat_fn': 'catalog_{field}_{filter_cut}.txt',
                    'fig_dir': str(root / 'figs') + '/'},
           'positions': {'type': 'data'},
           'maps': map_cfgs}
    return cfg


def load_npz(path):
    with np.load(path) as d:
        out = {k: d[k] for k in d.files}
    out['meta'] = json.loads(str(out['meta']))
    return out


def run_driver(driver, cfg, monkeypatch, tmp_path, **kw):
    import copy
    monkeypatch.chdir(tmp_path)
    cfg = driver.check_config(copy.deepcopy(cfg))
    assert driver.run(cfg, nproc=kw.pop('nproc', 1), **kw) == 0


@pytest.mark.parametrize('unit, bunit, amp', [('y', 'Compton-y', 1.e-6), ('uK', 'uK', 50.)])
def test_gaussian_known_answer_end_to_end(driver, tmp_path, monkeypatch, unit, bunit, amp):
    """A Gaussian of integrated flux amp at each object: filtmap = amp x the exact lensing-bin mean,
    within the tolerances of test_dsigma_lensing.py::test_analyze_object_end_to_end (same map
    pixels, Gaussian and stamp), in the map's own unit."""
    cfg = write_inputs(tmp_path, {'gauss': (gaussian_map(amp), unit, bunit)})
    run_driver(driver, cfg, monkeypatch, tmp_path)
    out_dir = tsz_maps.output_dir(cfg['output']['root'], 'DSigma_lensing', 'gauss', 'ones', 'data', 'full', 'cut')
    d = load_npz(tsz_maps.filtering_path(out_dir, 'TOY', 'DSigma_lensing'))
    s = FWHM / np.sqrt(8 * np.log(2))
    exact = amp * np.array([exact_bin_mean(a, b, s) for a, b in zip(EDGES[:-1], EDGES[1:])])
    assert d['filtmap'].shape == (3, 9) and d['filtmap'].dtype == np.float64
    assert d['filtmask'].dtype == np.float32 and np.all(d['filtmask'] == 0)
    tol = np.array([0.10, 0.08, 0.05, 0.03] + [0.02] * 5)
    assert np.all(np.abs(d['filtmap'] / exact[None, :] - 1) < tol[None, :])
    np.testing.assert_allclose(d['RApArcmin'], R0S, rtol=1e-12)
    np.testing.assert_allclose(d['RApEdgesArcmin'], EDGES, rtol=1e-12)
    meta = d['meta']
    assert (meta['map_unit'], meta['map_bunit'], meta['map_tag'], meta['n_obj']) == (unit, bunit, 'gauss', 3)
    assert meta['catalogue_file'].endswith('cats/TOY/catalog_full_cut.txt') and meta['limit'] is None
    assert meta['positions'] == 'data' and meta['mask_tag'] == 'ones' and meta['filterType'] == 'DSigma_lensing'
    # nothing written outside the output root (the cwd during the run is output.workdir)
    assert not (tmp_path / 'figures').exists()
    assert (tmp_path / 'out' / 'cwd' / 'figures' / 'thumbstack' / 'TOY').is_dir()


def test_npz_equals_thumbstack_text_output(driver, tmp_path, monkeypatch):
    """ThumbStack's own saveFiltering (text) and TszThumbStack's (.npz) on the same tiny case agree
    to the last digit, and loadFiltering gives back the same four arrays; also with --limit 2, and
    with a 2-process pool."""
    from pixell import enmap
    from thumbstack import ThumbStack
    cfg = write_inputs(tmp_path, {'gauss': (gaussian_map(50.), 'uK', 'uK')})
    # a masked hole near the second object, so filtmask is not all zero
    mask = enmap.read_map(cfg['mask']['path'])
    pix = enmap.sky2pix(mask.shape, mask.wcs, np.array([DEC0[1], RA0[1] + 0.05]) * np.pi / 180).astype(int)
    mask[pix[0] - 2:pix[0] + 3, pix[1] - 2:pix[1] + 3] = 0.
    enmap.write_map(cfg['mask']['path'], mask)
    run_driver(driver, cfg, monkeypatch, tmp_path, nproc=2)
    run_driver(driver, cfg, monkeypatch, tmp_path, limit=2)
    out_dir = tsz_maps.output_dir(cfg['output']['root'], 'DSigma_lensing', 'gauss', 'ones', 'data', 'full', 'cut')
    d = load_npz(tsz_maps.filtering_path(out_dir, 'TOY', 'DSigma_lensing'))
    dl2 = load_npz(tsz_maps.filtering_path(out_dir + '_limit2', 'TOY', 'DSigma_lensing'))
    assert dl2['meta']['n_obj'] == 2 and dl2['meta']['limit'] == 2
    np.testing.assert_array_equal(dl2['filtmap'], d['filtmap'][:2])
    assert d['filtmask'][1, -1] > 0 and d['filtmask'][0, -1] == 0

    # the base class, same inputs, text output in another folder
    from universe import UnivMariana
    from mass_conversion import MassConversionKravtsov14
    from catalog import Catalog
    u, mc = UnivMariana(), MassConversionKravtsov14()

    def catalogue():
        c = Catalog(u, mc, name='TOY', nameLong='TOY', out_dir=cfg['data']['cat_dir'], save=False,
                    fig_dir=str(tmp_path / 'figs') + '/', cat_fn='catalog_full_cut.txt')
        for col in ('Mstellar', 'Mvir', 'integratedY', 'integratedKSZ', 'integratedTau'):
            setattr(c, col, np.zeros_like(c.RA))
        return c
    cmap = driver.read_map_intensity(cfg['maps'][0]['path'])
    cmask = driver.read_mask(cfg['mask']['path'])
    kw = dict(name='TOY', nameLong='TOY', save=True, nProc=1, filterTypes='DSigma_lensing', doOnlyFiltering=True,
              Obs='tsz')
    ts = ThumbStack(u, catalogue(), cmap, cmask, None, output_dir=str(tmp_path / 'text'), **kw)
    base = tmp_path / 'text' / 'TOY' / 'DSigma_lensing'
    np.testing.assert_allclose(d['filtmap'], np.genfromtxt(f'{base}_filtmap.txt'), rtol=1e-15, atol=0)
    np.testing.assert_array_equal(d['filtmask'], np.genfromtxt(f'{base}_filtmask.txt'))
    np.testing.assert_allclose(np.broadcast_to(d['filtarea'], (3, 9)), np.genfromtxt(f'{base}_filtarea.txt'),
                               rtol=1e-15, atol=0)
    assert np.all(np.genfromtxt(f'{base}_filtnoisestddev.txt') == 0)

    # TszThumbStack.loadFiltering reproduces ThumbStack.loadFiltering's arrays
    ts2 = driver.TszThumbStack(u, catalogue(), cmap, cmask, None, output_dir=str(tmp_path / 'npz'),
                               tszOutputRoot=str(tmp_path / 'npz'), tszMeta={'x': 1}, **kw)
    for attr in ('filtMap', 'filtMask', 'filtHitNoiseStdDev', 'filtArea'):
        np.testing.assert_allclose(getattr(ts2, attr)['DSigma_lensing'], getattr(ts, attr)['DSigma_lensing'],
                                   rtol=1e-15, atol=0)
    np.testing.assert_array_equal(ts2.filtVarTrue['DSigma_lensing'], ts.filtVarTrue['DSigma_lensing'])
    np.testing.assert_array_equal(ts2.catalogMask(filterType='DSigma_lensing'), ts.catalogMask(filterType='DSigma_lensing'))
    with pytest.raises(ValueError):  # writing outside the output root is refused
        driver.TszThumbStack(u, catalogue(), cmap, cmask, None, output_dir=str(tmp_path / 'elsewhere'),
                             tszOutputRoot=str(tmp_path / 'npz'), **kw)


def test_iqu_reads_stokes_i(driver, tmp_path, monkeypatch):
    """An IQU file gives the same filtering as its I plane alone (Q and U are junk here)."""
    cfg = write_inputs(tmp_path, {'iqu': (gaussian_map(50., ncomp=3), 'uK', 'uK'),
                                  'i': (gaussian_map(50.), 'uK', 'uK')})
    m = driver.read_map_intensity(cfg['maps'][0]['path'])
    assert m.ndim == 2 and m.dtype == np.float32 and np.max(np.abs(m)) < 1.e2
    run_driver(driver, cfg, monkeypatch, tmp_path)
    out = [tsz_maps.output_dir(cfg['output']['root'], 'DSigma_lensing', t, 'ones', 'data', 'full', 'cut')
           for t in ('iqu', 'i')]
    a, b = (load_npz(tsz_maps.filtering_path(o, 'TOY', 'DSigma_lensing')) for o in out)
    np.testing.assert_array_equal(a['filtmap'], b['filtmap'])


def test_unit_mismatch_and_dry_run(driver, tmp_path, monkeypatch, capsys):
    cfg = write_inputs(tmp_path, {'gauss': (gaussian_map(50.), 'y', 'uK')})
    monkeypatch.chdir(tmp_path)
    assert driver.run(driver.check_config(cfg), nproc=1, dry_run=True) == 0
    assert '[EXISTS] map gauss (y)' in capsys.readouterr().out
    assert not (tmp_path / 'out').exists()           # a dry run writes nothing
    with pytest.raises(ValueError, match='BUNIT'):
        driver.run(dict(cfg), nproc=1)
    assert not (tmp_path / 'out').exists()           # the unit check comes before anything is read or made
    cfg['mask']['path'] = str(tmp_path / 'nomask.fits')
    assert driver.run(dict(cfg), nproc=1, dry_run=True) == 1


def test_random_positions_end_to_end(driver, tmp_path, monkeypatch):
    """Random positions: the seeded subsample is filtered under random-s{seed}, its rows are the
    drawn source rows, and the draw is recorded in meta."""
    cfg = write_inputs(tmp_path, {'gauss': (gaussian_map(50.), 'uK', 'uK')})
    cfg['positions'] = {'type': 'random', 'seed': 0, 'n_random': 2, 'source_cat_dir': cfg['data']['cat_dir']}
    with pytest.raises(FileNotFoundError, match='make_tsz_random_catalog'):
        run_driver(driver, cfg, monkeypatch, tmp_path)
    (entry,) = mrc.random_plan(cfg)
    mrc.make_random_catalogue(entry, cfg['output']['root'])
    run_driver(driver, cfg, monkeypatch, tmp_path)
    out_dir = tsz_maps.output_dir(cfg['output']['root'], 'DSigma_lensing', 'gauss', 'ones', 'random-s0', 'full', 'cut')
    d = load_npz(tsz_maps.filtering_path(out_dir, 'TOY', 'DSigma_lensing'))
    rows = mrc.draw_rows(3, 2, 0)
    assert d['filtmap'].shape == (2, 9) and d['meta']['positions'] == 'random-s0'
    assert d['meta']['random']['seed'] == 0 and d['meta']['random']['n_source_rows'] == 3
    # the same rows of a data-positions run on the full toy catalogue
    cfg['positions'] = {'type': 'data'}
    run_driver(driver, cfg, monkeypatch, tmp_path)
    data = load_npz(tsz_maps.filtering_path(out_dir.replace('random-s0', 'data'), 'TOY', 'DSigma_lensing'))
    np.testing.assert_array_equal(d['filtmap'], data['filtmap'][rows])


def test_check_config_trailing_slash_and_map_defaults(driver, tmp_path):
    """cat_dir, fig_dir and source_cat_dir end with exactly one '/' (Catalog builds out_dir + name),
    and map_defaults fill route keys without overriding a map's own."""
    cfg = write_inputs(tmp_path, {'gauss': (gaussian_map(50.), 'uK', 'uK')})
    cfg['data']['cat_dir'] = cfg['data']['cat_dir'].rstrip('/')
    cfg['data']['fig_dir'] = cfg['data']['fig_dir'] + '//'
    cfg['positions'] = {'type': 'random', 'seed': 0, 'source_cat_dir': '/a/b'}
    cfg = driver.check_config(cfg)
    assert cfg['data']['cat_dir'] == str(tmp_path / 'cats') + '/'
    assert cfg['data']['fig_dir'] == str(tmp_path / 'out' / 'figs') + '/'
    assert cfg['positions']['source_cat_dir'] == '/a/b/'
    cfg['map_defaults'] = {'N': {'root': '/n'}, 'S': {'root': '/s', 'time': 'night'}}
    cfg['maps'] = [{'route': 'N', 'deproj': 'none'},
                   {'route': 'S', 'data': 'act', 'freq': 'f150', 'sources': 'map', 'granularity': 'coadd'},
                   {'route': 'S', 'root': '/x', 'data': 'act', 'time': 'daynight', 'freq': 'f150', 'sources': 'map',
                    'granularity': 'coadd'},
                   {'path': '/p.fits', 'tag': 'p', 'unit': 'y'}]
    got = [tsz_maps.resolve_map(m, check_exists=False) for m in driver.map_configs(cfg)]
    assert got == [('/n/act-planck_dr6.02_nilc_ComptonY.fits', 'y', 'nilc-fid'),
                   ('/s/act_dr6.02_coadd_AA_night_f150_map.fits', 'uK', 'sf-act-night-f150-map-coadd'),
                   ('/x/act_dr6.02_coadd_AA_daynight_f150_map.fits', 'uK', 'sf-act-daynight-f150-map-coadd'),
                   ('/p.fits', 'y', 'p')]


def test_skip_existing_and_absent_bunit(driver, tmp_path, monkeypatch):
    """--skip-existing keeps an output written for the same map, catalogue file (size, mtime) and
    limit, and redoes it otherwise; a map without BUNIT is accepted and recorded as None."""
    cfg = write_inputs(tmp_path, {'gauss': (gaussian_map(50.), 'uK', None)})
    run_driver(driver, cfg, monkeypatch, tmp_path)
    out_dir = tsz_maps.output_dir(cfg['output']['root'], 'DSigma_lensing', 'gauss', 'ones', 'data', 'full', 'cut')
    path = tsz_maps.filtering_path(out_dir, 'TOY', 'DSigma_lensing')
    meta = load_npz(path)['meta']
    assert meta['map_bunit'] is None
    cat = os.path.join(cfg['data']['cat_dir'], 'TOY', 'catalog_full_cut.txt')
    assert (meta['catalogue_size'], meta['catalogue_mtime']) == (os.stat(cat).st_size, os.stat(cat).st_mtime)
    t0 = os.stat(path).st_mtime_ns
    run_driver(driver, cfg, monkeypatch, tmp_path, skip_existing=True)
    assert os.stat(path).st_mtime_ns == t0                       # kept
    os.utime(cat, (1.e9, 1.e9))                                  # the catalogue was rewritten
    run_driver(driver, cfg, monkeypatch, tmp_path, skip_existing=True)
    t1 = os.stat(path).st_mtime_ns
    assert t1 != t0 and load_npz(path)['meta']['catalogue_mtime'] == 1.e9
    run_driver(driver, cfg, monkeypatch, tmp_path, skip_existing=True)
    assert os.stat(path).st_mtime_ns == t1                       # kept again
    # the folders ThumbStack and Catalog would race on are made before them
    assert (tmp_path / 'out' / 'cwd' / 'figures' / 'thumbstack' / 'TOY' / 'tests').is_dir()
    assert (tmp_path / 'out' / 'figs' / 'TOY').is_dir()


##################################################################################
# common-beam maps (route S key common_beam; make_tsz_common_beam_maps.py writes them)

CBROOT = '/scratch/cb'
S_DN = {'route': 'S', 'root': SROOT, 'data': 'act-planck', 'time': 'daynight', 'sources': 'map_srcfree',
        'granularity': 'coadd'}
CB_TAGS = [
    ('f090', {'target': 'gauss', 'fwhm': 1.6}, 'sf-actplanck-daynight-f090-srcfree-coadd-cb1.6-t8400-11400'),
    ('f220', {'target': 'gauss', 'fwhm': 1.6, 'lmax': 11400, 'taper': [8400, 11400]},
     'sf-actplanck-daynight-f220-srcfree-coadd-cb1.6-t8400-11400'),           # the defaults, written out
    ('f150', {'target': 'band', 'band': 'f090'}, 'sf-actplanck-daynight-f150-srcfree-coadd-cbf090'),
    ('f150', {'target': 'gauss', 'fwhm': 2}, 'sf-actplanck-daynight-f150-srcfree-coadd-cb2-t8400-11400'),
    ('f150', {'target': 'gauss', 'fwhm': 1.6, 'lmax': 12000},
     'sf-actplanck-daynight-f150-srcfree-coadd-cb1.6-t8400-11400-l12000'),     # l_max beyond the taper end
    ('f090', {'target': 'gauss', 'fwhm': 1.6, 'lmax': 13000, 'taper': [10000, 13000]},
     'sf-actplanck-daynight-f090-srcfree-coadd-cb1.6-t10000-13000'),
    ('f090', {'target': 'gauss', 'fwhm': 1.6, 'taper': None},
     'sf-actplanck-daynight-f090-srcfree-coadd-cb1.6-tnone-l11400'),
    ('f220', {'target': 'band', 'band': 'f090', 'lmax': 11400}, 'sf-actplanck-daynight-f220-srcfree-coadd-cbf090-l11400'),
    ('f090', {'target': 'band', 'band': 'f090', 'taper': [100, 200]},
     'sf-actplanck-daynight-f090-srcfree-coadd-cbf090-t100-200'),            # a taper: not the native map
    ('f150', {'target': 'gauss', 'fwhm': 1.6, 'beam_in': {'kind': 'day', 'region': 'daywide'}},
     'sf-actplanck-daynight-f150-srcfree-coadd-cb1.6-t8400-11400-bin-day-daywide-ratio'),
    ('f150', {'target': 'gauss', 'fwhm': 1.6, 'beam_in': {'kind': 'night', 'array': 'pa6'}},
     'sf-actplanck-daynight-f150-srcfree-coadd-cb1.6-t8400-11400-bin-night-pa6'),
    ('f150', {'target': 'gauss', 'fwhm': 1.6, 'beam_in': 'night'},
     'sf-actplanck-daynight-f150-srcfree-coadd-cb1.6-t8400-11400'),
]


@pytest.mark.parametrize('freq, cbk, tag', CB_TAGS)
def test_common_beam_tags_and_paths(freq, cbk, tag):
    m = dict(S_DN, freq=freq, common_beam=dict(cbk, root=CBROOT, beam_root='/b'))
    assert tsz_maps.resolve_map(m, check_exists=False) == (os.path.join(CBROOT, tag + '.fits'), 'uK', tag)
    assert not tsz_maps.common_beam_spec(m)['identity']
    assert tsz_maps.common_beam_sidecar(m) == os.path.join(CBROOT, tag + '_beam.txt')
    if cbk['target'] == 'gauss':        # no Gaussian-target tag reads as a plain Gaussian beam
        assert '-t' in tag.split('-cb')[1]


def test_common_beam_identity_is_the_native_map():
    """f090 to the f090 beam without a taper is f090 left as is: the native file and tag."""
    native = tsz_maps.resolve_map(dict(S_DN, freq='f090'), check_exists=False)
    for cbk in ({'target': 'band', 'band': 'f090'}, {'target': 'band', 'band': 'f090', 'lmax': 9000}):
        m = dict(S_DN, freq='f090', common_beam=dict(cbk, root=CBROOT))
        assert tsz_maps.common_beam_spec(m)['identity']
        assert tsz_maps.resolve_map(m, check_exists=False) == native
        assert tsz_maps.common_beam_sidecar(m) is None
    # a per-array pa6 map is not the pa5 coadd beam: reconvolved
    arr = {'route': 'S', 'root': SROOT, 'data': 'act', 'time': 'night', 'freq': 'f090', 'sources': 'map',
           'granularity': 'array', 'array': 'pa6', 'common_beam': {'root': CBROOT, 'target': 'band', 'band': 'f090'}}
    assert tsz_maps.resolve_map(arr, check_exists=False)[2] == 'sf-act-night-f090-map-pa6-cbf090'
    assert tsz_maps.common_beam_spec(arr)['beam_in'] == {'kind': 'night', 'array': 'pa6'}


@pytest.mark.parametrize('keys', PILOT_S + ALT_S)
def test_common_beam_absent_or_null_unchanged(keys):
    k, fname, tag = keys
    got = tsz_maps.resolve_map(dict(k, route='S', root=SROOT), check_exists=False)
    assert tsz_maps.resolve_map(dict(k, route='S', root=SROOT, common_beam=None), check_exists=False) == got
    assert tsz_maps.common_beam_sidecar(dict(k, route='S', root=SROOT)) is None
    assert got == (os.path.join(SROOT, fname), 'uK', tag)


@pytest.mark.parametrize('cbk', [
    {'target': 'gauss'},                                             # no fwhm
    {'target': 'gauss', 'fwhm': -1.},
    {'target': 'gauss', 'fwhm': 1.6, 'band': 'f090'},                # band with a Gaussian
    {'target': 'band', 'band': 'f090', 'fwhm': 1.6},                 # fwhm with a band
    {'target': 'band', 'band': 'f145'},
    {'target': 'airy', 'fwhm': 1.6},
    {'target': 'gauss', 'fwhm': 1.6, 'lmax': 10000},                 # default taper ends at 11400 > lmax
    {'target': 'gauss', 'fwhm': 1.6, 'taper': [9000, 9000]},
    {'target': 'gauss', 'fwhm': 1.6, 'taper': [9000]},
    {'target': 'gauss', 'fwhm': 1.6, 'lmax': 1.5e4 + 0.5},
    {'target': 'gauss', 'fwhm': 1.6, 'lmax': 0},
    {'target': 'gauss', 'fwhm': 1.6, 'beam_in': {'kind': 'day'}},    # no region
    {'target': 'gauss', 'fwhm': 1.6, 'beam_in': {'kind': 'day', 'region': 'daywide', 'variant': 'raw'}},
    {'target': 'gauss', 'fwhm': 1.6, 'beam_in': {'kind': 'night', 'region': 'daywide'}},
    {'target': 'gauss', 'fwhm': 1.6, 'beam_in': {'kind': 'evening'}},
    {'target': 'gauss', 'fwhm': 1.6, 'beam_in': {'array': 'pa7'}},
    {'target': 'gauss', 'fwhm': 1.6, 'beam': 'night'},               # unknown key
    {'target': 'gauss', 'fwhm': 1.6, 'root': None},                  # no output folder
])
def test_common_beam_inconsistent_keys_raise(cbk):
    cbk = dict({'root': CBROOT}, **cbk)
    with pytest.raises(ValueError):
        tsz_maps.resolve_map(dict(S_DN, freq='f150', common_beam=cbk), check_exists=False)


def test_common_beam_route_n_input_beam_and_missing_file():
    # route N takes common_beam since 2026-11-19 (tests/test_tsz_common_beam_ymaps.py), but only a
    # Gaussian input beam: no ACT night or day beam, no array
    for beam_in in ('night', {'kind': 'day', 'region': 'daywide'}, {'kind': 'gauss', 'array': 'pa5'}):
        with pytest.raises(ValueError, match='route N'):
            tsz_maps.resolve_map({'route': 'N', 'root': NROOT, 'deproj': 'none',
                                  'common_beam': {'root': CBROOT, 'target': 'gauss', 'fwhm': 1.6, 'beam_in': beam_in}},
                                 check_exists=False)
    with pytest.raises(FileNotFoundError):     # not made yet
        tsz_maps.resolve_map(dict(S_DN, freq='f150', common_beam={'root': '/nonexistent', 'target': 'gauss', 'fwhm': 1.6}))


def test_driver_plan_with_common_beam_maps(driver, tmp_path, capsys):
    """map_defaults can carry common_beam; the driver resolves the reconvolved maps (and reports
    them MISSING before they are made) and the native f090 of the f090-beam variant."""
    cfg = write_inputs(tmp_path, {'gauss': (gaussian_map(50.), 'uK', 'uK')})
    cb = {'root': str(tmp_path / 'cb'), 'target': 'band', 'band': 'f090'}
    cfg['map_defaults'] = {'S': dict(S_DN, common_beam=cb)}
    cfg['maps'] = [{'route': 'S', 'freq': f} for f in ('f090', 'f150', 'f220')]
    cfg = driver.check_config(cfg)
    plan = driver.build_plan(cfg)
    assert [e['map_tag'] for e in plan] == ['sf-actplanck-daynight-f090-srcfree-coadd',
                                            'sf-actplanck-daynight-f150-srcfree-coadd-cbf090',
                                            'sf-actplanck-daynight-f220-srcfree-coadd-cbf090']
    assert plan[1]['map_path'] == str(tmp_path / 'cb' / 'sf-actplanck-daynight-f150-srcfree-coadd-cbf090.fits')
    assert plan[1]['out_dir'] == tsz_maps.output_dir(cfg['output']['root'], 'DSigma_lensing', plan[1]['map_tag'],
                                                     'ones', 'data', 'full', 'cut')
    assert driver.print_plan(cfg, plan) >= 2
    out = capsys.readouterr().out
    assert '[MISSING] map sf-actplanck-daynight-f150-srcfree-coadd-cbf090' in out
