"""Tests of the common-beam maps (desi/spec_Y3/make_tsz_common_beam_maps.py).

The transforms (exact Fejer-1 quadrature in place of pixell 0.17.2's ring matching, which fails on
the ACT header), the identity on a band-limited full-sky map, point sources and Gaussian blobs with
the input beam coming out with the target beam (profile on the sphere and flux), the taper acting
on the harmonic coefficients as it says, the filter built from ACT-format beam files, and the map
maker end to end (FITS header, sidecar, driver reader, tsz_maps path) plus its bright-source
validation, all on small full-ring CAR maps (4' to 8' pixels, a few seconds each). Physical beams
are scaled with the pixels (beam / pixel and l_max / pixel Nyquist as for the 0.5' maps).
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

pytest.importorskip('pixell')
from pixell import curvedsky, enmap, sharp, wcsutils  # noqa: E402

import tsz_maps  # noqa: E402
import make_tsz_common_beam_maps as cb  # noqa: E402

ARCMIN = np.pi / 180. / 60.
DR6_BEAMS = '/global/cfs/cdirs/cmb/data/act_dr6/dr6.02/beams'
SCALE = 8                       # test pixel = 0.5' x SCALE
TAPER = (8400 // SCALE, 11400 // SCALE)


def gauss_bl(fwhm_arcmin, lmax):
    s = fwhm_arcmin / np.sqrt(8 * np.log(2)) * ARCMIN
    ell = np.arange(lmax + 1)
    return np.exp(-0.5 * ell * (ell + 1) * s**2)


def random_alm(lmax, seed):
    ainfo = sharp.alm_info(lmax)
    rng = np.random.default_rng(seed)
    alm = rng.standard_normal(ainfo.nelem) + 1j * rng.standard_normal(ainfo.nelem)
    alm[:lmax + 1] = alm[:lmax + 1].real          # m = 0 real
    return alm


def act_header_geometry(cdelt, rows):
    """Rows of the ACT DR6.02 0.5' geometry (its header values), full rings."""
    w = wcsutils.WCS(naxis=2)
    w.wcs.ctype = ['RA---CAR', 'DEC--CAR']
    w.wcs.cdelt = [-cdelt, cdelt]
    w.wcs.crval = [0., 0.]
    w.wcs.crpix = [21601., 7560.5]
    return enmap.slice_geometry((10320, 43200), w, (slice(*rows), slice(None)))


##################################################################################
# transforms

@pytest.mark.parametrize('pix, dec_range', [(8., (-30, 30)), (8., (-63, 23)), (4., (-20, 10))])
def test_map2alm_equals_pixell_where_pixell_works(pix, dec_range):
    shape, wcs = cb.car_band_geometry(pix, dec_range)
    m = enmap.enmap(np.random.default_rng(0).standard_normal(shape), wcs)
    ref = curvedsky.map2alm(m, lmax=500, spin=0)
    np.testing.assert_allclose(cb.map2alm(m, 500), ref, rtol=0, atol=1e-13 * np.abs(ref).max())


def test_map2alm_on_the_act_header_geometry():
    """pixell 0.17.2 raises on ACT's 16-digit CDELT; ours equals pixell on the same rows with an
    exact 1/120 deg CDELT (the ring positions agree to 1e-11 pixel)."""
    shape, wcs = act_header_geometry(0.0083333333333333, (7550, 7562))
    m = enmap.enmap(np.random.default_rng(1).standard_normal(shape), wcs)
    with pytest.raises(curvedsky.ShapeError):
        curvedsky.map2alm(m, lmax=200, spin=0)
    shape2, wcs2 = act_header_geometry(1 / 120., (7550, 7562))
    ref = curvedsky.map2alm(enmap.enmap(np.asarray(m), wcs2), lmax=200, spin=0)
    got = cb.map2alm(m, 200)
    np.testing.assert_allclose(got, ref, rtol=0, atol=1e-9 * np.abs(ref).max())


def test_quadrature_minfo_rejects_partial_rings_and_wrong_rows():
    shape, wcs = cb.car_band_geometry(8., (-10, 10))
    with pytest.raises(ValueError, match='full rings'):
        cb.quadrature_minfo(*enmap.slice_geometry(shape, wcs, (slice(None), slice(0, 100))))
    w = wcs.deepcopy()
    w.wcs.crpix[1] += 0.25                         # rows a quarter pixel off any ring set
    fshape, fwcs = enmap.slice_geometry(shape, w, (slice(None, None, -1), slice(None, None, -1)))
    with pytest.raises(ValueError, match='neither'):
        cb.quadrature_minfo(fshape, fwcs)


def test_identity_on_a_band_limited_full_sky_map():
    shape, wcs = cb.car_band_geometry(8., (-90, 90))
    lmax = 600
    m = cb.alm2map(random_alm(lmax, 2), shape, wcs, out_dtype=np.float64)
    out = cb.reconvolve(m, np.ones(lmax + 1), lmax, out_dtype=np.float64)
    assert np.max(np.abs(out - m)) < 1e-10 * np.max(np.abs(m))


def test_taper_on_the_harmonic_coefficients():
    """F = T: the output's a_lm are T(l) a_lm, zero from l_end on (full sky, band-limited)."""
    shape, wcs = cb.car_band_geometry(8., (-90, 90))
    lmax, taper = 600, (300, 500)
    alm = random_alm(lmax, 3)
    m = cb.alm2map(alm, shape, wcs, out_dtype=np.float64)
    T = cb.cos_taper(lmax, taper)
    assert T[300] == 1 and T[500] == 0 and np.all(T[:301] == 1) and np.all(T[500:] == 0)
    assert abs(T[400] - 0.5) < 1e-12 and np.all(np.diff(T) <= 0)
    out = cb.reconvolve(m, T, lmax, out_dtype=np.float64)
    got = cb.map2alm(out, lmax)
    ainfo = sharp.alm_info(lmax)
    np.testing.assert_allclose(got, ainfo.lmul(alm, T), rtol=0, atol=1e-9 * np.abs(alm).max())


@pytest.mark.parametrize('fwhm_in, blob', [(2.1, 0.), (1.0, 0.), (2.1, 3.0)])
def test_source_and_blob_come_out_with_the_target_beam(fwhm_in, blob):
    """A point source (blob = 0) or a Gaussian blob of FWHM blob, convolved with a Gaussian input
    beam (sharpened from 2.1' or degraded from 1.0'), comes out as the blob convolved with
    B_out = Gaussian 1.6' x taper: profile on the sphere at every pixel and flux. Physical sizes are
    in arcmin of the 0.5' map (x SCALE on the test map)."""
    pix = 0.5 * SCALE
    shape, wcs = cb.car_band_geometry(pix, (-20, 20))
    lmax = TAPER[1]
    L = 3000
    b_blob = gauss_bl(blob * SCALE, L) if blob else np.ones(L + 1)
    b_in = gauss_bl(fwhm_in * SCALE, L) * b_blob
    T = cb.cos_taper(lmax, TAPER)
    b_t = gauss_bl(1.6 * SCALE, lmax)
    F = b_t * T / gauss_bl(fwhm_in * SCALE, lmax)
    dec = enmap.pix2sky(shape, wcs, [np.arange(shape[0]), np.zeros(shape[0])])[0]
    ra = enmap.pix2sky(shape, wcs, [np.zeros(shape[1]), np.arange(shape[1])])[1]
    dist = cb.angular_distance(dec[:, None], ra[None, :], 0.37 * pix * ARCMIN, np.pi + 0.21 * pix * ARCMIN)
    m = enmap.enmap(cb.profile_on_sphere(b_in, dist), wcs)
    exp = cb.profile_on_sphere(b_blob[:lmax + 1] * b_t * T, dist)
    out = cb.reconvolve(m, F, lmax, out_dtype=np.float64)
    assert np.max(np.abs(out - exp)) < 2e-5 * exp.max()
    area = enmap.pixsizemap(shape, wcs)
    # 1.2e-5 for the 1.0' input: its beam has power up to the pixel scale, aliased by the quadrature
    assert abs(np.sum(out * area) / np.sum(exp * area) - 1) < 3e-5
    # and the sampled input itself carries unit flux (to the band's pixel sum)
    assert abs(np.sum(m * area) - 1) < 1e-4


@pytest.mark.skipif(not os.path.isdir(DR6_BEAMS), reason='ACT DR6.02 beams not on this machine')
def test_real_f090_beam_sharpened_to_the_default_target():
    """The pa5 f090 night beam (scaled) to Gaussian 1.6' with the default taper, as the
    --synthetic-report runs it: the source matches the B_out profile."""
    spec = tsz_maps.common_beam_spec({'route': 'S', 'freq': 'f090', 'granularity': 'coadd', 'common_beam':
                                      {'root': '/x', 'beam_root': DR6_BEAMS, 'target': 'gauss', 'fwhm': 1.6}})
    assert spec['lmax'] == 11400 and spec['taper'] == (8400, 11400)
    filt = cb.harmonic_filter(spec)
    assert filt['divides_extrapolated'] is None          # the taper ends where the beam file ends
    lmax = int(np.ceil(spec['lmax'] / SCALE))
    F = cb.scaled(filt['F'], SCALE, lmax)
    b_in = cb.scaled(cb._extended_beam(filt['B_in'], 30000), SCALE, 30000 // SCALE)
    b_out = cb.scaled(filt['B_out'], SCALE, lmax)
    shape, wcs = cb.car_band_geometry(0.5 * SCALE, (-20, 20))
    dec = enmap.pix2sky(shape, wcs, [np.arange(shape[0]), np.zeros(shape[0])])[0]
    ra = enmap.pix2sky(shape, wcs, [np.zeros(shape[1]), np.arange(shape[1])])[1]
    dist = cb.angular_distance(dec[:, None], ra[None, :], 0.0012, np.pi + 0.0007)
    out = cb.reconvolve(enmap.enmap(cb.profile_on_sphere(b_in, dist), wcs), F, lmax, out_dtype=np.float64)
    exp = cb.profile_on_sphere(b_out, dist)
    assert np.max(np.abs(out - exp)) < 1e-4 * exp.max()


def test_effective_fwhm():
    import tsz_beam_day_night as bd
    assert cb.effective_fwhm(bd.gaussian_bl(1.6, 30000)) == pytest.approx(1.6, abs=2e-3)
    assert cb.effective_fwhm(bd.gaussian_bl(12.8, 3000)) == pytest.approx(12.8, abs=1e-2)
    tapered = bd.gaussian_bl(1.6, 11400) * cb.cos_taper(11400, (8400, 11400))
    assert 1.8 < cb.effective_fwhm(tapered) < 2.0          # the default target is not a 1.6' beam


@pytest.mark.parametrize('rows', [None, (60, 260)])
def test_off_equator_round_trip_on_the_real_geometry(rows):
    """Point sources at high |dec| and next to RA = +-180 deg on the ACT DR6.02 geometry downgraded
    x16 (8' pixels), on the full map and on a declination strip: the output peaks on the source's
    pixel and matches the sampled B_out profile."""
    s = 16
    shape, wcs = act_header_geometry(0.0083333333333333, (0, 10320))
    shape, wcs = enmap.downgrade_geometry(shape, wcs, s)
    if rows is not None:
        shape, wcs = enmap.slice_geometry(shape, wcs, (slice(*rows), slice(None)))
    pix = 0.5 * s
    lmax = 11400 // s
    T = cb.cos_taper(lmax, (8400 // s, 11400 // s))
    b_in = gauss_bl(2.1 * s, 2000)
    b_out = gauss_bl(1.6 * s, lmax) * T
    F = b_out / b_in[:lmax + 1]
    dec = enmap.pix2sky(shape, wcs, [np.arange(shape[0]), np.zeros(shape[0])])[0]
    ra = enmap.pix2sky(shape, wcs, [np.zeros(shape[1]), np.arange(shape[1])])[1]
    # sources 0.2 pixel off pixel centres, next to RA = +180 and -180 and in the middle, at these decs
    decs = (-55., 15., -40.) if rows is None else (-50., -45., -35.)
    srcs = []
    for dd, x in zip(decs, (2, shape[1] - 3, shape[1] // 2)):
        y = int(np.round(enmap.sky2pix(shape, wcs, [np.deg2rad(dd), 0.])[0]))
        d0, r0 = enmap.pix2sky(shape, wcs, [y + 0.2, x + 0.2])
        srcs.append((y, x, d0, r0))
    assert max(abs(np.rad2deg(r)) for _, _, _, r in srcs[:2]) > 179.
    assert min(np.rad2deg(d) for _, _, d, _ in srcs) < -45.
    m = np.zeros(shape)
    exp = np.zeros(shape)
    for _, _, d0, r0 in srcs:
        dist = cb.angular_distance(dec[:, None], ra[None, :], d0, r0)
        m += cb.profile_on_sphere(b_in, dist)
        exp += cb.profile_on_sphere(b_out, dist)
    out = cb.reconvolve(enmap.enmap(m, wcs), F, lmax, out_dtype=np.float64)
    for y, x, d0, r0 in srcs:
        win = (slice(y - 5, y + 6), np.arange(x - 5, x + 6) % shape[1])
        loc = np.unravel_index(np.argmax(out[win[0]][:, win[1]]), (11, 11))
        assert (loc[0] - 5, loc[1] - 5) == (0, 0)
    near = np.zeros(shape, bool)
    for y, x, _, _ in srcs:
        near[max(y - 15, 0):y + 16][:, np.arange(x - 30, x + 31) % shape[1]] = True
    assert np.max(np.abs(out - exp)[near]) < 1e-4 * exp.max()


##################################################################################
# beams and filters from ACT-format files

def write_beam(path, fwhm_arcmin, lmax, omega_nsr=100.):
    """An ACT 'tform' file: ell, B_ell (2 pi B_0 = Omega), two error modes, a header line."""
    b = gauss_bl(fwhm_arcmin, lmax) * omega_nsr * 1e-9 / (2 * np.pi)
    cols = np.column_stack([np.arange(lmax + 1), b, 1e-3 * b, -1e-3 * b])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savetxt(path, cols, fmt=['%5d'] + ['%.6e'] * 3, header=f'solid angle = {omega_nsr} +/- 1 nsr', comments='# ')


def fake_beam_root(tmp_path, fwhms, lmax=3000):
    root = str(tmp_path / 'beams')
    for (array, freq), fwhm in fwhms.items():
        write_beam(cb.night_beam_path(root, array, freq), fwhm, lmax)
    return root


def test_harmonic_filter_from_beam_files(tmp_path):
    root = fake_beam_root(tmp_path, {('pa5', 'f090'): 16.8, ('pa5', 'f150'): 11.2, ('pa4', 'f220'): 8.0}, lmax=2000)
    base = {'route': 'S', 'granularity': 'coadd'}
    spec = tsz_maps.common_beam_spec(dict(base, freq='f090', common_beam={
        'root': '/x', 'beam_root': root, 'target': 'gauss', 'fwhm': 12.8, 'lmax': 1425, 'taper': [1050, 1425]}))
    f = cb.harmonic_filter(spec)
    T = cb.cos_taper(1425, (1050, 1425))
    np.testing.assert_allclose(f['B_in'], gauss_bl(16.8, 1425), rtol=1e-5)
    np.testing.assert_allclose(f['F'], cb.bd.gaussian_bl(12.8, 1425) * T / f['B_in'], rtol=1e-12)
    assert f['divides_extrapolated'] is None and f['F'][-1] == 0
    # band target, lmax beyond the files: the Gaussian tail of tsz_beam_day_night.extend
    spec = tsz_maps.common_beam_spec(dict(base, freq='f150', common_beam={
        'root': '/x', 'beam_root': root, 'target': 'band', 'band': 'f090', 'lmax': 2500}))
    f = cb.harmonic_filter(spec)
    assert f['divides_extrapolated'] == [2001, 2500] and f['target_extrapolated'] == [2001, 2500]
    np.testing.assert_allclose(f['F'][:2001], gauss_bl(16.8, 2000) / gauss_bl(11.2, 2000), rtol=1e-5)
    np.testing.assert_allclose(f['F'][2001:], gauss_bl(16.8, 2500)[2001:] / gauss_bl(11.2, 2500)[2001:], rtol=2e-2)
    with pytest.raises(FileNotFoundError):
        cb.harmonic_filter(tsz_maps.common_beam_spec(dict(base, freq='f150', common_beam={
            'root': '/x', 'beam_root': root, 'target': 'gauss', 'fwhm': 1., 'beam_in': {'array': 'pa6'}})))


@pytest.mark.skipif(not os.path.isdir(DR6_BEAMS), reason='ACT DR6.02 beams not on this machine')
def test_night_reader_equals_the_check_script_and_day_beam():
    import tsz_beam_day_night as bd
    ell, b, head = cb.read_beam_file(cb.night_beam_path(DR6_BEAMS, 'pa5', 'f090'))
    e2, b2, _, h2 = bd.read_night('pa5_f090')
    assert np.array_equal(ell, e2) and np.array_equal(b, b2) and head == h2
    base = {'route': 'S', 'freq': 'f150', 'granularity': 'coadd'}
    night = cb.harmonic_filter(tsz_maps.common_beam_spec(dict(base, common_beam={
        'root': '/x', 'beam_root': DR6_BEAMS, 'target': 'gauss', 'fwhm': 1.6})))
    day = cb.harmonic_filter(tsz_maps.common_beam_spec(dict(base, common_beam={
        'root': '/x', 'beam_root': DR6_BEAMS, 'target': 'gauss', 'fwhm': 1.6,
        'beam_in': {'kind': 'day', 'region': 'daywide'}})))
    assert day['beam_in']['day_file'].endswith('beam_full_pa5_f150_daywide_beam.txt')
    assert np.all(np.isfinite(day['F'])) and day['B_in'][0] == pytest.approx(1.)
    np.testing.assert_allclose(day['B_in'][:1000], night['B_in'][:1000], rtol=1e-12)   # 'ratio': R = 1 below 1000


##################################################################################
# the map maker end to end

def synthetic_inputs(tmp_path, with_zero_hole=True):
    """A fake DR6 maps folder (one IQU night f090 and f150 coadd at 4' on full rings, |dec| < 20),
    Gaussian ACT-format beams scaled by SCALE, and a config with three maps."""
    pix = 0.5 * SCALE
    shape, wcs = cb.car_band_geometry(pix, (-20, 20))
    dec = enmap.pix2sky(shape, wcs, [np.arange(shape[0]), np.zeros(shape[0])])[0]
    ra = enmap.pix2sky(shape, wcs, [np.zeros(shape[1]), np.arange(shape[1])])[1]
    srcs = [(0.02, np.pi + 0.013, 5000.), (-0.1, 1.0, 3000.), (0.15, 4.0, 2000.)]   # (dec, ra, flux)
    fwhm = {'f090': 2.1, 'f150': 1.4}
    maps_dir = tmp_path / 'maps'
    maps_dir.mkdir()
    truth = {}
    pw = cb.bd.pixel_window(3000, pix_arcmin=pix)
    rng = np.random.default_rng(4)
    for freq, f in fwhm.items():
        bl = gauss_bl(f * SCALE, 3000) * pw
        m = np.zeros(shape)
        for d0, r0, flux in srcs:
            m += flux * cb.profile_on_sphere(bl, cb.angular_distance(dec[:, None], ra[None, :], d0, r0))
        m += rng.standard_normal(shape)                                   # 1 uK white noise
        if with_zero_hole:
            m[:20, :400] = 0.                                             # an unobserved corner
        iqu = np.stack([m, np.full(shape, 7.), np.full(shape, -7.)]).astype(np.float32)
        path = str(maps_dir / f'act-planck_dr6.02_coadd_AA_night_{freq}_map_srcfree.fits')
        enmap.write_map(path, enmap.enmap(iqu, wcs), extra={'BUNIT': 'uK', 'FREQ': freq})
        truth[freq] = m
    beam_root = fake_beam_root(tmp_path, {('pa5', 'f090'): 2.1 * SCALE, ('pa5', 'f150'): 1.4 * SCALE})
    out_root = str(tmp_path / 'out')
    cfg = {'output': {'root': out_root},
           'map_defaults': {'S': {'root': str(maps_dir), 'data': 'act-planck', 'time': 'night',
                                  'sources': 'map_srcfree', 'granularity': 'coadd'}},
           'common_beam_defaults': {'root': out_root + '/maps/common_beam', 'beam_root': beam_root,
                                    'lmax': TAPER[1], 'taper': list(TAPER)},
           'maps': [{'route': 'S', 'freq': 'f090', 'common_beam': {'target': 'gauss', 'fwhm': 1.6 * SCALE}},
                    {'route': 'S', 'freq': 'f150', 'common_beam': {'target': 'band', 'band': 'f090', 'taper': None,
                                                                   'lmax': 2000}},
                    {'route': 'S', 'freq': 'f090', 'common_beam': {'target': 'band', 'band': 'f090', 'taper': None,
                                                                   'lmax': 2000}}],
           'validate': {'n_sources': 10, 'min_peak_uK': 50., 'isolation_arcmin': 60., 'edge_arcmin': 80.,
                        'stamp_arcmin': 64., 'annulus_arcmin': [52., 64.], 'aperture_arcmin': [16., 32., 48.],
                        'fit_radius_arcmin': 20., 'bin_arcmin': 4., 'max_resid_frac': 0.2,
                        'mask': None}}
    cfg_path = str(tmp_path / 'cb.yaml')
    with open(cfg_path, 'w') as f:
        yaml.safe_dump(cfg, f)
    return cfg, cfg_path, truth, srcs


def test_map_maker_end_to_end(tmp_path, capsys):
    cfg, cfg_path, truth, _ = synthetic_inputs(tmp_path)
    assert cb.main(['-p', cfg_path, '--dry-run']) == 0
    assert 'identity' in capsys.readouterr().out
    assert cb.main(['-p', cfg_path]) == 0
    plan = cb.build_plan(cb.load_config(cfg_path))
    assert [e['out_tag'] for e in plan] == ['sf-actplanck-night-f090-srcfree-coadd-cb12.8-t1050-1425',
                                            'sf-actplanck-night-f150-srcfree-coadd-cbf090-l2000',
                                            'sf-actplanck-night-f090-srcfree-coadd']
    assert plan[2]['spec']['identity'] and plan[2]['out_path'] == plan[2]['in_path']
    for e, freq in zip(plan[:2], ('f090', 'f150')):
        # tsz_maps names the same file, and it now exists
        assert tsz_maps.resolve_map(e['map_cfg']) == (e['out_path'], 'uK', e['out_tag'])
        shape, wcs = enmap.read_map_geometry(e['out_path'])
        m = enmap.read_map(e['out_path'])
        assert m.ndim == 2 and m.dtype == np.dtype('>f4') or m.dtype == np.float32
        hdr = cb.fits.getheader(e['out_path'])
        assert hdr['BUNIT'] == 'uK' and hdr['FREQ'] == freq and hdr['CBTAG'] == e['out_tag']
        assert hdr['CBLMAX'] == e['spec']['lmax'] and hdr['CBBINKND'] == 'night' and hdr['CBNZERO'] == 20 * 400
        assert hdr['CBINMAP'] == e['in_path'] and hdr['CBBEAM'] == os.path.basename(e['beam_path'])
        assert e['beam_path'] == tsz_maps.common_beam_sidecar(e['map_cfg'])
        fwhm_eff = cb.effective_fwhm(cb.harmonic_filter(e['spec'])['B_out'])
        assert hdr['CBFWHMEF'] == pytest.approx(fwhm_eff, abs=1e-4)
        assert wcsutils.equal(wcs, enmap.read_map_geometry(e['in_path'])[1])
        # the expected map: the same transform of the Stokes I plane, unobserved pixels back to 0
        inp = enmap.read_map(e['in_path'], sel=np.s_[0])
        exp = cb.reconvolve(inp, cb.harmonic_filter(e['spec'])['F'], e['spec']['lmax'])
        exp[np.asarray(inp) == 0] = 0
        np.testing.assert_array_equal(np.asarray(m), np.asarray(exp))
        assert np.all(np.asarray(m)[:20, :400] == 0)
        side = np.loadtxt(e['beam_path'])
        f = cb.harmonic_filter(e['spec'])
        np.testing.assert_allclose(side[:, 1], f['B_out'], rtol=1e-9, atol=1e-300)
        with open(e['beam_path']) as fh:
            meta = json.loads(fh.readline()[2:])
        assert meta['tag'] == e['out_tag'] and meta['spec']['lmax'] == e['spec']['lmax']
        assert meta['fwhm_eff_arcmin'] == pytest.approx(fwhm_eff, rel=1e-12)
    # the driver reads it as a 2-D map in uK
    drv = pytest.importorskip('make_tsz_stacks_yaml')
    assert drv.read_map_intensity(plan[0]['out_path']).ndim == 2
    assert drv.check_unit(plan[0]['out_path'], 'uK') == 'uK'
    # --skip-existing writes nothing new
    mtime = os.stat(plan[0]['out_path']).st_mtime
    assert cb.main(['-p', cfg_path, '--skip-existing']) == 0
    assert os.stat(plan[0]['out_path']).st_mtime == mtime
    assert not any(n.startswith('sf-') and '.tmp-' in n for n in os.listdir(os.path.dirname(plan[0]['out_path'])))


def test_validation_mode_on_synthetic_sources(tmp_path):
    """Three bright sources with the input beam x pixel window: found, fitted, the native profile
    matches the B_in model, the output matches the B_out model, flux out / in = 1."""
    cfg, cfg_path, _, srcs = synthetic_inputs(tmp_path, with_zero_hole=False)
    plan = cb.build_plan(cb.load_config(cfg_path), [0])
    assert cb.main(['-p', cfg_path, '--map-index', '0']) == 0
    res = cb.validate(plan[0], cb.load_config(cfg_path))
    assert res['n_found'] == 3 and res['n_kept'] == 3
    assert abs(res['flux_ratio_median'] - 1) < 2e-3
    # fitted flux in uK arcmin^2, injected in uK sr
    assert np.allclose(sorted(res['flux_in'] * ARCMIN**2), sorted(s[2] for s in srcs), rtol=2e-3)
    inner = res['edges'][1:] <= 40.
    for a, b in (('median_prof_in', 'median_model_in'), ('median_prof_out', 'median_model_out')):
        diff = np.abs(res[a] - res[b])[inner]
        assert np.max(diff) < 5e-3 * np.max(res[b])
    np.testing.assert_allclose(res['ap_ratio_over_model_median'], 1., atol=2e-3)
    assert np.all(np.abs(res['fit_ratio_quartiles'] - 1) < 5e-3)
    stem = os.path.join(os.path.dirname(plan[0]['out_path']), 'validation', plan[0]['out_tag'])
    assert os.path.isfile(stem + '.npz') and os.path.isfile(stem + '.md')
