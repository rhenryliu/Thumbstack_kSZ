"""Tests of the central-hole v2 filter (`DSigma_lensing_hole`) inside ThumbStack (thumbstack.py).

Name parsing and snapping to a bin edge; the constructor's list of filter names; one pass over the
stamps with the v2 filter (`DSigma_lensing`) and two hole radii, which must give the v2 filter's
filtMap and filtMask bit for bit and the v2 filter's filtMask for the hole names; ThumbStack's own
extractStamp and analyzeObject for a hole name against the weights applied directly and against the
exact Gaussian answer (as tests/test_dsigma_lensing.py::test_analyze_object_end_to_end does for the
v2 filter). Synthetic maps only.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import os
import sys
import types

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

import dsigma_lensing as dl  # noqa: E402
import dsigma_lensing_hole as dh  # noqa: E402

R0S = np.linspace(1.0, 6.0, 9)
EDGES = dl.bins_from_geomean_monotonic(R0S, pick='geom')[0]
ARCMIN = np.pi / 180. / 60.
H196, H259 = 'DSigma_lensing_hole1.96', 'DSigma_lensing_hole2.59'
FAMILY = ['DSigma_lensing', H196, H259]


@pytest.fixture(scope='module')
def thumbstack():
    """thumbstack needs the rhliu_tSZ environment; skip only the tests that use it."""
    return pytest.importorskip('thumbstack')


def gaussian(r, s):
    return np.exp(-r**2 / (2 * s**2)) / (2 * np.pi * s**2)


##################################################################################
# names

def test_edges_of_the_two_hole_radii():
    """The primary and strict hole radii are the lensing bin edges 2 and 3 (1.96' and 2.59')."""
    np.testing.assert_allclose(EDGES[[2, 3]], [1.955567, 2.588763], atol=1e-6)


def test_name_parsing_and_snapping(thumbstack):
    ts = thumbstack
    assert ts.holeFilterName(EDGES[2]) == H196 and ts.holeFilterName(EDGES[3]) == H259
    for name, i in ((H196, 2), (H259, 3), ('DSigma_lensing_hole1.9556', 2), ('DSigma_lensing_hole1.951', 2),
                    ('DSigma_lensing_hole0.74', 0)):
        r, j = ts.parseHoleFilterName(name, EDGES)
        assert j == i and r == EDGES[i]                       # snapped to the exact edge
    for bad in ('DSigma_lensing_hole1.9', 'DSigma_lensing_hole2.0', 'DSigma_lensing_hole', 'DSigma_lensing_holeX',
                'DSigma_lensing_hole6.34',                     # the outer edge: no valid bin
                'DSigma_lensing_holenan', 'DSigma_lensing', 'DSigma'):
        with pytest.raises(ValueError):
            ts.parseHoleFilterName(bad, EDGES)
    assert ts.isDSigmaLensingHole(H196) and ts.isDSigmaLensingHole(np.str_(H196))
    assert not ts.isDSigmaLensingHole('DSigma_lensing') and ts.isDSigmaLensingFamily('DSigma_lensing')
    assert not ts.isDSigmaLensingFamily('DSigma') and not ts.isDSigmaLensingFamily('diskring')


@pytest.mark.parametrize('bad', [['DSigma_lensing', 'diskring'], ['DSigma'], [], [H196, H196],
                                 ('DSigma_lensing', 'DSigma'), np.array(['diskring', H196])])
def test_constructor_refuses_bad_lists(thumbstack, bad):
    """A list of names is for the DSigma_lensing family only (checked before anything is read or made)."""
    with pytest.raises(ValueError, match='filterTypes'):
        thumbstack.ThumbStack(None, None, None, None, filterTypes=bad)


def test_family_shares_the_grid(thumbstack):
    load = thumbstack.ThumbStack.loadAPRadii
    for names in ([H196], FAMILY, [H259, 'DSigma_lensing']):
        st = types.SimpleNamespace()
        load(st, np.array(names))
        np.testing.assert_allclose(st.RApArcmin, R0S)
    st = types.SimpleNamespace()
    load(st, np.array([H196]), rApMinArcmin=1.0, rApMaxArcmin=9.75, nRAp=15)
    np.testing.assert_allclose(st.RApArcmin, np.linspace(1.0, 9.75, 15))


##################################################################################
# analyzeObject

def make_stack(ts_module, names, ra, dec, cmap, cmask):
    """A minimal ThumbStack-like object with the methods analyzeObject uses."""
    TS = ts_module.ThumbStack
    st = types.SimpleNamespace(resCutoutArcmin=0.25, projCutout='cea', cmbHit=None,
                               filterTypes=np.array(names), overlapFlag=np.ones(len(ra)))
    TS.loadAPRadii(st, st.filterTypes)
    for name in ('cutoutGeometry', 'extractStamp', 'aperturePhotometryFilter', 'loadDSigmaLensingWeights',
                 'loadDSigmaLensingHoleWeights'):
        setattr(st, name, types.MethodType(getattr(TS, name), st))
    st.loadDSigmaLensingWeights()
    if any(ts_module.isDSigmaLensingHole(f) for f in names):
        st.loadDSigmaLensingHoleWeights()
    st.cmbMap, st.cmbMask = cmap, cmask
    st.Catalog = types.SimpleNamespace(RA=np.asarray(ra), DEC=np.asarray(dec), Z=np.full(len(ra), 0.5))
    return st


def gaussian_map(ras, decs, fwhm=2.3, noise=0., seed=0):
    from pixell import enmap
    shape, wcs = enmap.geometry(pos=np.array([[-0.6, -0.6], [0.6, 0.6]]) * np.pi / 180, res=0.5 * ARCMIN, proj='car')
    pos = enmap.posmap(shape, wcs)
    s = fwhm / np.sqrt(8 * np.log(2))
    m = np.zeros(shape)
    for ra0, dec0 in zip(ras, decs):
        r = np.hypot((pos[1] - ra0 * np.pi / 180) * np.cos(dec0 * np.pi / 180), pos[0] - dec0 * np.pi / 180) / ARCMIN
        m += gaussian(r, s)
    m += noise * np.random.default_rng(seed).normal(size=shape)
    return enmap.ndmap(m, wcs), s


@pytest.mark.parametrize('order', [FAMILY, [H259, 'DSigma_lensing', H196]])
@pytest.mark.parametrize('hit', [False, True])
def test_one_pass_gives_the_v2_filter_bit_for_bit(thumbstack, order, hit):
    """['DSigma_lensing', hole1.96, hole2.59] in one pass (analyzeObject's fast path for several
    DSigma_lensing-family names), in any order and with or without a hit map: every block is
    bit-identical to a run with that name alone (the unchanged path), the v2 filter's included; the
    hole names have the v2 filter's filtMask (masked pixels anywhere within the bin's outer edge,
    the hole included) and filtArea; bins inside the hole are exactly 0."""
    from pixell import enmap
    ra = np.array([-0.3071, 0.0123, 0.2944])
    dec = np.array([-0.2071, 0.0113, 0.2042])
    cmap, _ = gaussian_map(ra, dec, noise=1.0)
    cmask = enmap.ones(cmap.shape, cmap.wcs)
    # masked pixels 1' from the second object (inside both holes) and 4' from the third
    for k, (dra, ddec) in ((1, (1. / 60, 0.)), (2, (0., 4. / 60))):
        pix = enmap.sky2pix(cmask.shape, cmask.wcs, np.array([dec[k] + ddec, ra[k] + dra]) * np.pi / 180)
        cmask[int(round(pix[0])), int(round(pix[1]))] = 0.
    single = make_stack(thumbstack, ['DSigma_lensing'], ra, dec, cmap, cmask)
    multi = make_stack(thumbstack, order, ra, dec, cmap, cmask)
    alone = {h: make_stack(thumbstack, [h], ra, dec, cmap, cmask) for h in (H196, H259)}
    if hit:
        hmap = enmap.ndmap(1. + np.random.default_rng(5).random(cmap.shape), cmap.wcs)
        for st in [single, multi] + list(alone.values()):
            st.cmbHit = hmap
    for st in (single, multi):
        np.testing.assert_array_equal(st.RApEdgesArcmin, EDGES)
    np.testing.assert_array_equal(multi.DSigmaLensingWeights, single.DSigmaLensingWeights)
    assert multi.DSigmaLensingHoleRadius == {H196: EDGES[2], H259: EDGES[3]}
    assert multi.DSigmaLensingHoleEdgeIndex == {H196: 2, H259: 3}
    np.testing.assert_array_equal(multi.DSigmaLensingHoleValid[H196], np.arange(9) >= 2)
    np.testing.assert_array_equal(multi.DSigmaLensingHoleValid[H259], np.arange(9) >= 3)
    TS = thumbstack.ThumbStack
    masked = np.zeros(3, bool)
    for i in range(3):
        a = TS.analyzeObject(single, i)
        b = TS.analyzeObject(multi, i)
        for q in range(4):                                     # filtMap, filtMask, noise, area
            np.testing.assert_array_equal(b[q]['DSigma_lensing'], a[q]['DSigma_lensing'])
        for h, i0 in ((H196, 2), (H259, 3)):
            c = TS.analyzeObject(alone[h], i)
            for q in range(4):
                np.testing.assert_array_equal(b[q][h], c[q][h])
            np.testing.assert_array_equal(b[1][h], a[1]['DSigma_lensing'])
            np.testing.assert_array_equal(b[3][h], a[3]['DSigma_lensing'])
            assert np.all(b[0][h][:i0] == 0.) and np.all(b[0][h][i0:] != 0.)
            assert np.all(b[2][h] == 0.) if not hit else np.all(b[2][h][i0:] > 0.)
        masked[i] = b[1][H196][-1] > 0
    assert masked.tolist() == [False, True, True]
    # the mask 1' from object 1 is inside both holes, but counts in every bin's filtMask
    assert np.all(TS.analyzeObject(multi, 1)[1][H259] > 0)


def test_analyze_object_end_to_end_hole(thumbstack):
    """A hole name through ThumbStack's own extractStamp and analyzeObject equals the hole weights
    applied directly to the same stamp, and is close to the exact Gaussian answer; the theory
    profile is that exact answer (NaN inside the hole)."""
    from pixell import enmap
    TS = thumbstack.ThumbStack
    ra0, dec0 = 0.0123, -0.0071
    cmap, s = gaussian_map([ra0], [dec0])
    st = make_stack(thumbstack, [H196, H259], [ra0], [dec0], cmap, enmap.ones(cmap.shape, cmap.wcs))
    out = TS.analyzeObject(st, 0)[0]
    opos, stamp, _, _ = st.extractStamp(ra0, dec0)
    area = float(opos[1].area() / opos[1].size) / ARCMIN**2
    np.testing.assert_allclose(area, st.resCutoutArcmin**2, rtol=1e-8)
    for h, rh in ((H196, EDGES[2]), (H259, EDGES[3])):
        W, valid = dh.delta_sigma_lensing_hole_weights(34, 0.25, EDGES, rh)
        np.testing.assert_array_equal(st.DSigmaLensingHoleWeights[h], W)
        direct = np.tensordot(W, np.asarray(stamp) * area, axes=([1, 2], [0, 1]))
        np.testing.assert_allclose(out[h][valid], direct[valid], rtol=1e-10)
        assert np.all(out[h][~valid] == 0.)
        exact = dh.gaussian_lensing_hole_bin_profile(EDGES, R0S, s, rh) / (np.pi * R0S**2)
        # The outer bins see only the flux outside r_h (13% of this Gaussian at 1.96'), so the
        # smoothing by the bilinear interpolation of the 0.5' map onto the stamp (extractStamp, order
        # 1: about a tent of variance 0.5^2 / 6 arcmin^2 per axis) shows: +9% (1.96') and +17% (2.59')
        # against the exact answer at the map's own width. Against the exact answer at the broadened
        # width the pipeline reads -1.2% / +4.1% in the first valid bin and within 1.1% beyond.
        s_eff = np.sqrt(s**2 + 0.5**2 / 6.)
        exact_eff = dh.gaussian_lensing_hole_bin_profile(EDGES, R0S, s_eff, rh) / (np.pi * R0S**2)
        tol = np.where(np.arange(9) == np.argmax(valid), 0.06, 0.02)
        assert np.all(np.abs(out[h][valid] / exact_eff[valid] - 1) < tol[valid])
        assert np.all(out[h][valid][2:] / exact[valid][2:] - 1 > 0.05)   # the smoothing, at the map's width
        theory = TS.ftheoryGaussianProfile(st, s, filterType=h)
        np.testing.assert_allclose(theory[valid] * ARCMIN**2, exact[valid], rtol=1e-12)
        assert np.all(np.isnan(theory[~valid]))


PRE_HOLE_COMMIT = '8947ed4'   # thumbstack.py before the central-hole v2 filter was added to it


class _Stop(Exception):
    pass


def _parsed_filter_types(TS, filterTypes, tmp_path, monkeypatch):
    """self.filterTypes as the constructor parses filterTypes (stopped at loadAPRadii), or the exception type."""
    monkeypatch.chdir(tmp_path)
    got = {}

    def stop(self, *args, **kwargs):
        got['ft'] = self.filterTypes
        raise _Stop

    monkeypatch.setattr(TS, 'loadAPRadii', stop)
    try:
        TS(None, None, None, None, filterTypes=filterTypes, output_dir=str(tmp_path / 'out'))
    except _Stop:
        return ('ok', got['ft'].tolist())
    except Exception as e:   # noqa: BLE001
        return ('raises', type(e).__name__)
    return ('no stop', None)


@pytest.mark.parametrize('name', ['diskring', 'DSigma', 'DSigma_lensing', 'upsilon', 'meanring', 'disk', 'ring', 'all',
                                  'nonsense'])
@pytest.mark.parametrize('form', ['str', 'array', 'list', 'tuple'])
def test_constructor_single_names_as_before_the_hole_filter(thumbstack, tmp_path, monkeypatch, name, form):
    """Every existing name, as a string or a one-element array, list or tuple, parses as in thumbstack.py before
    the central-hole v2 filter (commit 8947ed4): the same self.filterTypes, or the same failure. Only one-element
    sequences of DSigma_lensing-family names are new (a list ['DSigma_lensing'] is now a one-filter pass)."""
    import importlib.util
    import subprocess
    try:
        src = subprocess.check_output(['git', '-C', os.path.join(os.path.dirname(__file__), '..'), 'show',
                                       f'{PRE_HOLE_COMMIT}:thumbstack.py'], stderr=subprocess.DEVNULL).decode()
    except Exception:   # noqa: BLE001
        pytest.skip('git history not available')
    path = tmp_path / 'old_code' / 'thumbstack_pre_hole.py'
    path.parent.mkdir()
    path.write_text(src)
    spec = importlib.util.spec_from_file_location('thumbstack_pre_hole', str(path))
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    value = {'str': name, 'array': np.array([name]), 'list': [name], 'tuple': (name,)}[form]
    new_r = _parsed_filter_types(thumbstack.ThumbStack, value, tmp_path, monkeypatch)
    old_r = _parsed_filter_types(old.ThumbStack, value, tmp_path, monkeypatch)
    if name == 'DSigma_lensing' and form in ('list', 'tuple'):
        assert old_r == ('raises', 'ValueError') and new_r == ('ok', ['DSigma_lensing'])
    else:
        assert new_r == old_r
    if form == 'array' and name != 'nonsense':
        assert new_r == _parsed_filter_types(thumbstack.ThumbStack, name, tmp_path, monkeypatch)


def test_two_names_on_one_edge_and_ambiguous_names(thumbstack):
    """Two names of a pass that snap to the same edge are refused; so is a radius within the tolerance of two
    edges (possible on a fine grid)."""
    st = types.SimpleNamespace(resCutoutArcmin=0.25, projCutout='cea', RApEdgesArcmin=EDGES, rApMaxArcmin=6.,
                               filterTypes=np.array([H196, 'DSigma_lensing_hole1.958']))
    st.cutoutGeometry = types.MethodType(thumbstack.ThumbStack.cutoutGeometry, st)
    with pytest.raises(ValueError, match='same bin edge'):
        thumbstack.ThumbStack.loadDSigmaLensingHoleWeights(st)
    with pytest.raises(ValueError, match='several bin edges'):
        thumbstack.parseHoleFilterName('DSigma_lensing_hole1.000', np.array([0.996, 1.004, 2.0]))
