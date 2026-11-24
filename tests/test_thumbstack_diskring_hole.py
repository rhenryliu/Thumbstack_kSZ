"""Tests of the central-hole CAP (`diskring_hole`) inside ThumbStack (thumbstack.py), and bit-identity of the
existing filters with thumbstack.py before it was added.

The central-hole CAP is the ring-ring filter of the older tSZ analysis (ThumbStack_new/src/thumbstack.py,
filterType 'ringring2'): weight 1 on the annulus r_h < r <= R, minus the ring R < r <= sqrt(2 R^2 - r_h^2) rescaled
to the annulus's pixel count. Covered: name parsing and snapping to a lensing bin edge of the v2 filter's grid; the
constructor's lists; the grid; the definition against the fork's arithmetic and against an independent
implementation; compensation and the zero weight inside the hole; one pass with the CAP (`diskring`) and two hole
radii (the CAP bit for bit, the holes equal to a direct evaluation, the CAP's filtMask); the exact Gaussian answer;
and analyzeObject / the constructor's parsing for every existing filter bit for bit against PRE_UNIT_COMMIT.
Synthetic maps only.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import importlib.util
import os
import subprocess
import sys
import types

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

import dsigma_lensing as dl  # noqa: E402

PRE_UNIT_COMMIT = 'a28c917'   # HEAD at the time of this unit: thumbstack.py before the central-hole CAP (unchanged since 0b5499a)
R0S = np.linspace(1.0, 6.0, 9)
EDGES = dl.bins_from_geomean_monotonic(R0S, pick='geom')[0]
ARCMIN = np.pi / 180. / 60.
C196, C259 = 'diskring_hole1.96', 'diskring_hole2.59'
H196, H259 = 'DSigma_lensing_hole1.96', 'DSigma_lensing_hole2.59'
WIDE = dict(rApMinArcmin=5., rApMaxArcmin=15., nRAp=6)
RWIDE = np.linspace(5., 15., 6)


@pytest.fixture(scope='module')
def thumbstack():
    """thumbstack needs the rhliu_tSZ environment; skip only the tests that use it."""
    return pytest.importorskip('thumbstack')


@pytest.fixture(scope='module')
def old_thumbstack(tmp_path_factory):
    """thumbstack.py at PRE_UNIT_COMMIT (git show, read only), imported under another module name."""
    pytest.importorskip('thumbstack')
    try:
        src = subprocess.check_output(['git', '-C', os.path.join(os.path.dirname(__file__), '..'), 'show',
                                       f'{PRE_UNIT_COMMIT}:thumbstack.py'], stderr=subprocess.DEVNULL).decode()
    except Exception:   # noqa: BLE001
        pytest.skip('git history not available')
    path = tmp_path_factory.mktemp('old_code') / 'thumbstack_pre_diskring_hole.py'
    path.write_text(src)
    spec = importlib.util.spec_from_file_location('thumbstack_pre_diskring_hole', str(path))
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    assert not hasattr(old, 'isDiskringHole')
    return old


def gaussian(r, s):
    return np.exp(-r**2 / (2 * s**2)) / (2 * np.pi * s**2)


def gaussian_map(ras, decs, fwhm=2.3, noise=0., seed=0, half_deg=0.9, res_arcmin=0.5):
    """CAR map with unit-flux Gaussians [1/arcmin^2] at (ra, dec) [deg], plus white noise."""
    from pixell import enmap
    shape, wcs = enmap.geometry(pos=np.array([[-half_deg, -half_deg], [half_deg, half_deg]]) * np.pi / 180,
                                res=res_arcmin * ARCMIN, proj='car')
    pos = enmap.posmap(shape, wcs)
    s = fwhm / np.sqrt(8 * np.log(2))
    m = np.zeros(shape)
    for ra0, dec0 in zip(ras, decs):
        r = np.hypot((pos[1] - ra0 * np.pi / 180) * np.cos(dec0 * np.pi / 180), pos[0] - dec0 * np.pi / 180) / ARCMIN
        m += gaussian(r, s)
    m += noise * np.random.default_rng(seed).normal(size=shape)
    return enmap.ndmap(m, wcs), s


def make_stack(ts_module, names, ra, dec, cmap, cmask, grid=None, hit=None):
    """A minimal ThumbStack-like object with the methods analyzeObject uses, set up as the constructor does."""
    TS = ts_module.ThumbStack
    st = types.SimpleNamespace(resCutoutArcmin=0.25, projCutout='cea', cmbHit=hit,
                               filterTypes=np.array(names), overlapFlag=np.ones(len(ra)))
    TS.loadAPRadii(st, st.filterTypes, **(grid or {}))
    for name in ('cutoutGeometry', 'extractStamp', 'aperturePhotometryFilter', 'loadDSigmaLensingWeights',
                 'loadDSigmaLensingHoleWeights', 'loadDiskringHoleWeights'):
        if hasattr(TS, name):
            setattr(st, name, types.MethodType(getattr(TS, name), st))
    if any(ts_module.isDSigmaLensingFamily(f) for f in st.filterTypes):
        st.loadDSigmaLensingWeights()
    if any(ts_module.isDSigmaLensingHole(f) for f in st.filterTypes):
        st.loadDSigmaLensingHoleWeights()
    if hasattr(ts_module, 'isDiskringHole') and any(ts_module.isDiskringHole(f) for f in st.filterTypes):
        st.loadDiskringHoleWeights()
    st.cmbMap, st.cmbMask = cmap, cmask
    st.Catalog = types.SimpleNamespace(RA=np.asarray(ra), DEC=np.asarray(dec), Z=np.full(len(ra), 0.5))
    return st


RA3 = np.array([-0.3071, 0.0123, 0.2944])
DEC3 = np.array([-0.2071, 0.0113, 0.2042])


def mask_with_pixels(cmap, offsets):
    """Mask of ones with one pixel set to 0 at each (object index, dra, ddec) [deg] of RA3/DEC3."""
    from pixell import enmap
    cmask = enmap.ones(cmap.shape, cmap.wcs)
    for k, dra, ddec in offsets:
        pix = enmap.sky2pix(cmask.shape, cmask.wcs, np.array([DEC3[k] + ddec, RA3[k] + dra]) * np.pi / 180)
        cmask[int(round(pix[0])), int(round(pix[1]))] = 0.
    return cmask


##################################################################################
# names and grid

def test_reference_edges_are_the_v2_filter_hole_radii(thumbstack):
    """The allowed hole radii are the lensing bin edges of the v2 filter's 1-6', 9-radius grid: 1.96' and 2.59' are
    edges 2 and 3, the radii of the central-hole v2 filter (`DSigma_lensing_hole`)."""
    np.testing.assert_array_equal(thumbstack.diskringHoleReferenceEdges(), EDGES)
    assert thumbstack.diskringHoleFilterName(EDGES[2]) == C196 and thumbstack.diskringHoleFilterName(EDGES[3]) == C259


def test_name_parsing_and_snapping(thumbstack):
    ts = thumbstack
    for name, i in ((C196, 2), (C259, 3), ('diskring_hole1.9556', 2), ('diskring_hole1.951', 2),
                    ('diskring_hole0.74', 0)):
        r, j = ts.parseDiskringHoleFilterName(name, rApMinArcmin=5.)
        assert j == i and r == EDGES[i]
    r, j = ts.parseDiskringHoleFilterName('diskring_hole6.34')          # the outer edge: allowed without a grid
    assert j == 9 and r == EDGES[9]
    for bad in ('diskring_hole1.9', 'diskring_hole2.0', 'diskring_hole', 'diskring_holeX', 'diskring_holenan',
                'diskring', 'DSigma_lensing_hole1.96'):
        with pytest.raises(ValueError):
            ts.parseDiskringHoleFilterName(bad)
    with pytest.raises(ValueError, match='not smaller than the smallest aperture radius'):
        ts.parseDiskringHoleFilterName(C196, rApMinArcmin=1.0)
    with pytest.raises(ValueError, match='not smaller'):
        ts.parseDiskringHoleFilterName(C196, rApMinArcmin=EDGES[2])
    assert ts.isDiskringHole(C196) and ts.isDiskringHole(np.str_(C259)) and not ts.isDiskringHole('diskring')
    assert ts.isDiskringFamily('diskring') and ts.isDiskringFamily(C196) and not ts.isDiskringFamily(H196)
    assert not ts.isDiskringFamily('DSigma') and not ts.isDiskringHole(['diskring_hole1.96'])
    assert not ts.isDSigmaLensingFamily(C196) and not ts.isDSigmaLensingHole(C196)


@pytest.mark.parametrize('bad', [['diskring', H196], ['diskring', 'DSigma'], [C196, 'DSigma_lensing'], [C196, C196],
                                 ('diskring', 'diskring'), np.array(['diskring', 'meanring']), [C196, 'disk']])
def test_constructor_refuses_mixed_lists(thumbstack, bad):
    """A list of names is one family: DSigma_lensing / DSigma_lensing_hole*, or diskring / diskring_hole*."""
    with pytest.raises(ValueError, match='filterTypes'):
        thumbstack.ThumbStack(None, None, None, None, filterTypes=bad)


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
                                  H196, 'nonsense', ('DSigma_lensing', H196, H259), (H259, 'DSigma_lensing'),
                                  ('diskring', 'disk')])
@pytest.mark.parametrize('form', ['str', 'array', 'list', 'tuple'])
def test_constructor_parses_existing_names_as_before(thumbstack, old_thumbstack, tmp_path, monkeypatch, name, form):
    """Every existing name or pass, as a string or as an array, list or tuple, parses as in thumbstack.py at
    PRE_UNIT_COMMIT: the same self.filterTypes, or the same failure."""
    if isinstance(name, tuple):
        if form == 'str':
            pytest.skip('a pass is a sequence')
        value = {'array': np.array(name), 'list': list(name), 'tuple': tuple(name)}[form]
    else:
        value = {'str': name, 'array': np.array([name]), 'list': [name], 'tuple': (name,)}[form]
    new_r = _parsed_filter_types(thumbstack.ThumbStack, value, tmp_path, monkeypatch)
    old_r = _parsed_filter_types(old_thumbstack.ThumbStack, value, tmp_path, monkeypatch)
    assert new_r == old_r


@pytest.mark.parametrize('value, want', [(C196, [C196]), ([C196], [C196]), (np.array([C259]), [C259]),
                                         (['diskring', C196, C259], ['diskring', C196, C259]),
                                         ((C259, 'diskring'), [C259, 'diskring']), ([C196, C259], [C196, C259])])
def test_constructor_accepts_diskring_family(thumbstack, tmp_path, monkeypatch, value, want):
    assert _parsed_filter_types(thumbstack.ThumbStack, value, tmp_path, monkeypatch) == ('ok', want)


def test_hole_names_share_the_cap_grid(thumbstack, old_thumbstack):
    """diskring_hole* names take the CAP's grid (hard-coded 1-6', 9 radii, or the override); the grids of every
    existing filter are those of PRE_UNIT_COMMIT."""
    load = thumbstack.ThumbStack.loadAPRadii
    for names in ([C196], ['diskring', C196, C259], [C259, 'diskring']):
        st = types.SimpleNamespace()
        load(st, np.array(names))
        np.testing.assert_array_equal(st.RApArcmin, R0S)
        st = types.SimpleNamespace()
        load(st, np.array(names), **WIDE)
        np.testing.assert_array_equal(st.RApArcmin, RWIDE)
    for names in (['diskring'], ['DSigma'], ['DSigma_lensing'], ['meanring'], ['upsilon'], [H196],
                  ['DSigma_lensing', H196, H259]):
        for grid in ({}, WIDE):
            new, old = types.SimpleNamespace(), types.SimpleNamespace()
            try:
                old_thumbstack.ThumbStack.loadAPRadii(old, np.array(names), **grid)
            except ValueError:
                with pytest.raises(ValueError):
                    load(new, np.array(names), **grid)
                continue
            load(new, np.array(names), **grid)
            assert vars(new).keys() == vars(old).keys()
            for k in vars(old):
                np.testing.assert_array_equal(getattr(new, k), getattr(old, k))


def test_hole_must_be_inside_the_smallest_aperture(thumbstack):
    from pixell import enmap
    cmap, _ = gaussian_map([0.], [0.], half_deg=0.3)
    with pytest.raises(ValueError, match='not smaller'):
        make_stack(thumbstack, [C259], [0.], [0.], cmap, enmap.ones(cmap.shape, cmap.wcs),
                   grid=dict(rApMinArcmin=2., rApMaxArcmin=6., nRAp=5))
    st = types.SimpleNamespace(resCutoutArcmin=0.25, projCutout='cea', rApMaxArcmin=15., RApArcmin=RWIDE, nRAp=6,
                               filterTypes=np.array([C196, 'diskring_hole1.958']))
    st.cutoutGeometry = types.MethodType(thumbstack.ThumbStack.cutoutGeometry, st)
    with pytest.raises(ValueError, match='same lensing bin edge'):
        thumbstack.ThumbStack.loadDiskringHoleWeights(st)


##################################################################################
# the definition

def _stamp_radius(st):
    opos = st.cutoutGeometry().posmap()
    return opos, np.sqrt(opos[1, :, :]**2 + opos[0, :, :]**2), float(opos[1].area() / opos[1].size)


def ringring2_fork(opos, stampMap, stampMask, r0, rr):
    """The fork's 'ringring2' arithmetic (ThumbStack_new/src/thumbstack.py lines 415-432), transcribed in its order
    of operations: filtMap, and the filter weights."""
    dec = opos[0, :, :]
    ra = opos[1, :, :]
    radius = np.sqrt(ra**2 + dec**2)
    pixArea = ra.area() / len(ra.flatten())
    innerRing = 1.*(radius > rr)*(radius <= r0)
    r1 = np.sqrt(2*r0**2 - rr**2)
    inRing = 1.*(radius > r0)*(radius <= r1)
    inRing *= np.sum(innerRing) / np.sum(inRing)
    filterW = innerRing - inRing
    return np.sum(pixArea * filterW * stampMap), filterW


def independent_hole_cap(radius_arcmin, stamp, pixarea, r_h, R):
    """An independent evaluation of the definition: annulus mean minus outer-ring mean times the annulus area, with
    the outer radius from the equal-area condition, written without ThumbStack's expressions."""
    r_out = np.sqrt(2 * R**2 - r_h**2)
    ann = (radius_arcmin > r_h) & (radius_arcmin <= R)
    ring = (radius_arcmin > R) & (radius_arcmin <= r_out)
    n_ann, n_ring = int(ann.sum()), int(ring.sum())
    value = pixarea * (stamp[ann].sum() - n_ann / n_ring * stamp[ring].sum())
    return value, n_ann, n_ring


@pytest.mark.parametrize('names', [[C196, C259], ['diskring', C196, C259]])
def test_weights_definition_compensation_and_hole(thumbstack, names):
    """The precomputed weights are the fork's ringring2 weights exactly; they sum to zero, vanish inside the hole
    and beyond sqrt(2 R^2 - r_h^2), are 1 on the annulus, and the outer ring reaches beyond R but not to sqrt(2) R
    everywhere; the area is the annulus's."""
    from pixell import enmap
    cmap, _ = gaussian_map([0.], [0.], half_deg=0.5)
    st = make_stack(thumbstack, names, [0.], [0.], cmap, enmap.ones(cmap.shape, cmap.wcs), grid=WIDE)
    opos, radius, pixarea = _stamp_radius(st)
    assert radius.shape == (173, 173)
    for h, rh in ((C196, EDGES[2]), (C259, EDGES[3])):
        assert st.DiskringHoleRadius[h] == rh
        for i, R in enumerate(RWIDE):
            W = st.DiskringHoleWeights[h][i]
            _, Wf = ringring2_fork(opos, np.zeros(radius.shape), None, R * ARCMIN, rh * ARCMIN)
            np.testing.assert_array_equal(W, Wf)
            ra = radius / ARCMIN
            assert np.all(W[ra <= rh] == 0.) and np.all(W[ra > np.sqrt(2 * R**2 - rh**2)] == 0.)
            assert np.all(W[(ra > rh) & (ra <= R)] == 1.)
            assert np.all(W[(ra > R) & (ra <= np.sqrt(2 * R**2 - rh**2))] < 0.)
            assert abs(W.sum()) < 1e-9 * np.sum(W > 0)
            n_ann = np.sum((ra > rh) & (ra <= R))
            np.testing.assert_allclose(st.DiskringHoleArea[h][i], n_ann * pixarea, rtol=1e-15)
            np.testing.assert_allclose(st.DiskringHoleArea[h][i] / ARCMIN**2, np.pi * (R**2 - rh**2), rtol=0.02)   # pixelisation


@pytest.mark.parametrize('order', [['diskring', C196, C259], [C259, 'diskring', C196], [C196, C259]])
@pytest.mark.parametrize('hit', [False, True])
def test_one_pass_against_direct_and_fork(thumbstack, order, hit):
    """['diskring', hole1.96, hole2.59] in one pass (analyzeObject's diskring-family fast path), in any order and with
    or without a hit map, and the two holes without the CAP: the CAP block is bit-identical to a run with 'diskring'
    alone; each hole's filtMap, noise and filtArea are bit-identical to that name alone (aperturePhotometryFilter on
    the same stamp), its filtMap equals the fork's ringring2 arithmetic exactly and an independent implementation to
    1e-12; its filtMask in the pass is the CAP's (within sqrt(2) R), alone its own ring's (within
    sqrt(2 R^2 - r_h^2); test_filtmask_radius tells the two apart)."""
    from pixell import enmap
    cmap, _ = gaussian_map(RA3, DEC3, noise=1.0)
    # masked pixels: 1' from object 1 (inside both holes), 4' from object 2 (in the 5' annulus), 21.1' from object 0
    cmask = mask_with_pixels(cmap, [(1, 1. / 60, 0.), (2, 0., 4. / 60), (0, 0., 21.1 / 60)])
    hmap = enmap.ndmap(1. + np.random.default_rng(5).random(cmap.shape), cmap.wcs) if hit else None
    single = make_stack(thumbstack, ['diskring'], RA3, DEC3, cmap, cmask, grid=WIDE, hit=hmap)
    multi = make_stack(thumbstack, order, RA3, DEC3, cmap, cmask, grid=WIDE, hit=hmap)
    alone = {h: make_stack(thumbstack, [h], RA3, DEC3, cmap, cmask, grid=WIDE, hit=hmap) for h in (C196, C259)}
    TS = thumbstack.ThumbStack
    own_minus_cap = []
    for i in range(3):
        a = TS.analyzeObject(single, i)
        b = TS.analyzeObject(multi, i)
        if 'diskring' in order:
            for q in range(4):                                     # filtMap, filtMask, noise, area
                np.testing.assert_array_equal(b[q]['diskring'], a[q]['diskring'])
        opos, stamp, smask, _ = multi.extractStamp(RA3[i], DEC3[i])
        _, radius, pixarea = _stamp_radius(multi)
        for h, rh in ((C196, EDGES[2]), (C259, EDGES[3])):
            c = TS.analyzeObject(alone[h], i)
            for q in (0, 2, 3):
                np.testing.assert_array_equal(b[q][h], c[q][h])
            np.testing.assert_array_equal(b[1][h], a[1]['diskring'])          # the CAP's filtMask in the pass
            for k, R in enumerate(RWIDE):
                fork, _ = ringring2_fork(opos, stamp, smask, R * ARCMIN, rh * ARCMIN)
                assert b[0][h][k] == fork
                ind, n_ann, _ = independent_hole_cap(radius / ARCMIN, np.asarray(stamp), pixarea, rh, R)
                np.testing.assert_allclose(b[0][h][k], ind, rtol=1e-12, atol=0)
                assert b[3][h][k] == n_ann * pixarea
                own = np.sum((radius <= np.sqrt(2. * (R * ARCMIN)**2 - (rh * ARCMIN)**2)) * (1 - smask))
                assert c[1][h][k] == own                                       # alone: its own ring's
            assert np.all(b[2][h] == 0.) if not hit else np.all(b[2][h] > 0.)
            own_minus_cap.append(b[1][h] - c[1][h])
    assert np.all(np.array(own_minus_cap) >= 0.)        # the CAP's radius is the larger
    assert TS.analyzeObject(multi, 1)[1][C196][0] > 0 and TS.analyzeObject(multi, 2)[1][C259][0] > 0


def test_filtmask_radius(thumbstack):
    """On a stamp whose masked pixels lie between sqrt(2 R^2 - r_h^2) and sqrt(2) R of the largest aperture (stamp
    coordinates, extractStamp replaced): in a pass, every hole name counts them (the CAP's filtMask, whether or not the
    CAP is in the pass); alone, a hole name does not (its own ring); the CAP counts them."""
    from pixell import enmap
    cmap, _ = gaussian_map([0.], [0.], half_deg=0.5)
    ones = enmap.ones(cmap.shape, cmap.wcs)
    stacks = {tuple(n): make_stack(thumbstack, n, [0.], [0.], cmap, ones, grid=WIDE)
              for n in (['diskring', C196, C259], [C196, C259], ['diskring'], [C196], [C259])}
    st0 = stacks[('diskring',)]
    opos, radius, _ = _stamp_radius(st0)
    ra = radius / ARCMIN
    band = (ra > np.sqrt(2 * 15.**2 - EDGES[2]**2)) & (ra <= np.sqrt(2.) * 15.)
    n_band = int(band.sum())
    assert n_band > 0
    stamp = enmap.ndmap(np.random.default_rng(3).normal(size=radius.shape), opos.wcs)
    smask = enmap.ndmap(1. - band, opos.wcs)
    for st in stacks.values():
        st.extractStamp = lambda ra_, dec_, test=False: (opos, stamp, smask, smask)
    TS = thumbstack.ThumbStack
    cap = TS.analyzeObject(stacks[('diskring',)], 0)[1]['diskring']
    assert cap[-1] == n_band and np.all(cap[:-1] == 0.)
    for names in (('diskring', C196, C259), (C196, C259)):
        out = TS.analyzeObject(stacks[names], 0)[1]
        for h in (C196, C259):
            np.testing.assert_array_equal(out[h], cap)
    for h in (C196, C259):
        assert np.all(TS.analyzeObject(stacks[(h,)], 0)[1][h] == 0.)


def test_constant_map_gives_zero(thumbstack):
    """Compensation on a stamp: a constant map gives 0 to rounding in every aperture."""
    from pixell import enmap
    cmap = enmap.ones(*gaussian_map([0.], [0.])[0].geometry) * 3.7
    st = make_stack(thumbstack, ['diskring', C196, C259], [0.01], [0.02], cmap, enmap.ones(cmap.shape, cmap.wcs),
                    grid=WIDE)
    out = thumbstack.ThumbStack.analyzeObject(st, 0)
    for h in (C196, C259):
        flux = 3.7 * out[3][h]                                    # annulus flux, map unit x sr
        assert np.all(np.abs(out[0][h]) < 1e-12 * flux)


##################################################################################
# Gaussian known answer

def test_gaussian_known_answer(thumbstack):
    """ftheoryGaussianProfile for the central-hole CAP is exp(-h) (1 - exp(h - a))^2 (fraction of a unit flux, as for
    'diskring'), which equals the flux in the annulus minus the flux in the outer ring by quadrature, reduces to the
    CAP's at r_h = 0, and matches ThumbStack's analyzeObject on a Gaussian at the width broadened by the bilinear
    interpolation."""
    from pixell import enmap
    from scipy import integrate
    TS = thumbstack.ThumbStack
    ra0, dec0 = 0.0123, -0.0071
    fwhm = 6.0
    cmap, s = gaussian_map([ra0], [dec0], fwhm=fwhm, res_arcmin=0.25)
    st = make_stack(thumbstack, ['diskring', C196, C259], [ra0], [dec0], cmap, enmap.ones(cmap.shape, cmap.wcs),
                    grid=WIDE)
    out = TS.analyzeObject(st, 0)[0]
    for h, rh in ((C196, EDGES[2]), (C259, EDGES[3])):
        theory = TS.ftheoryGaussianProfile(st, s, filterType=h)
        for R, t in zip(RWIDE, theory):
            flux = lambda a, b: integrate.quad(lambda r: 2 * np.pi * r * gaussian(r, s), a, b, epsabs=0, epsrel=1e-13)[0]  # noqa: E731
            quad = flux(rh, R) - flux(R, np.sqrt(2 * R**2 - rh**2))
            np.testing.assert_allclose(t, quad, rtol=1e-10)
        # the map is in 1/arcmin^2: filtMap [map unit x sr] / ARCMIN^2 is the flux fraction
        s_eff = np.sqrt(s**2 + 0.25**2 / 6.)
        # 0.7% low at large R for the 2.59' hole: the pixelised hole edge on the 0.25' stamp
        np.testing.assert_allclose(out[h] / ARCMIN**2, TS.ftheoryGaussianProfile(st, s_eff, filterType=h), rtol=0.02)
    st.DiskringHoleRadius = {'diskring_hole0': 0.}
    np.testing.assert_allclose(TS.ftheoryGaussianProfile(st, s, filterType='diskring_hole0'),
                               TS.ftheoryGaussianProfile(st, s, filterType='diskring'), rtol=1e-14)


##################################################################################
# existing filters bit for bit against PRE_UNIT_COMMIT

@pytest.mark.parametrize('names, grid', [(['diskring'], None), (['diskring'], WIDE), (['DSigma'], None),
                                         (['DSigma_lensing'], None), (['meanring'], None), ([H196], None),
                                         ([H259], None), (['DSigma_lensing', H196, H259], None),
                                         ([H259, 'DSigma_lensing', H196], None), ([H196, H259], None)])
@pytest.mark.parametrize('hit', [False, True])
def test_existing_filters_bit_for_bit(thumbstack, old_thumbstack, names, grid, hit):
    """analyzeObject of every existing filter (single names and DSigma_lensing-family passes, with and without a hit
    map, a noisy map and masked pixels) is byte-identical to thumbstack.py at PRE_UNIT_COMMIT."""
    from pixell import enmap
    cmap, _ = gaussian_map(RA3, DEC3, noise=1.0)
    cmask = mask_with_pixels(cmap, [(1, 1. / 60, 0.), (2, 0., 4. / 60), (0, 0., 21.1 / 60)])
    hmap = enmap.ndmap(1. + np.random.default_rng(5).random(cmap.shape), cmap.wcs) if hit else None
    new = make_stack(thumbstack, names, RA3, DEC3, cmap, cmask, grid=grid, hit=hmap)
    old = make_stack(old_thumbstack, names, RA3, DEC3, cmap, cmask, grid=grid, hit=hmap)
    for i in range(3):
        a = thumbstack.ThumbStack.analyzeObject(new, i)
        b = old_thumbstack.ThumbStack.analyzeObject(old, i)
        for q in range(4):
            assert a[q].keys() == b[q].keys()
            for f in a[q]:
                assert a[q][f].dtype == b[q][f].dtype and a[q][f].tobytes() == b[q][f].tobytes(), (names, i, q, f)
