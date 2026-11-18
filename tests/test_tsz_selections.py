"""Tests of the radio cross-match (desi/spec_Y3/tsz_radio.py) and of the row-aligned selection
files (desi/spec_Y3/tsz_selections.py).

The KD-tree cross-match is checked against a brute-force match (every object against every
source, separations by the Vincenty formula) on a small synthetic sky that includes the RA wrap and
both poles; the selection files by a round trip and the checks a reader makes.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))

import tsz_radio  # noqa: E402
import tsz_selections as ts  # noqa: E402

RADII = [1.0, 2.1, 2.7, 6.34]


##################################################################################
# Synthetic sky

def offset_positions(ra, dec, sep_arcmin, pa_rad):
    """Positions at separation *sep_arcmin* and position angle *pa_rad* from (ra, dec), exactly on the sphere."""
    ra, dec = np.radians(ra), np.radians(dec)
    d = np.radians(sep_arcmin / 60.)
    dec2 = np.arcsin(np.sin(dec) * np.cos(d) + np.cos(dec) * np.sin(d) * np.cos(pa_rad))
    ra2 = ra + np.arctan2(np.sin(pa_rad) * np.sin(d) * np.cos(dec), np.cos(d) - np.sin(dec) * np.sin(dec2))
    return np.degrees(ra2) % 360., np.degrees(dec2)


def synthetic_sky(seed=3, n_obj=600):
    """Objects spread over the sphere plus clumps at the RA wrap and at both poles; sources at
    0-9 arcmin from many objects (several per object for some), plus a uniform background."""
    rng = np.random.default_rng(seed)
    n_u = n_obj - 150
    ra = list(rng.uniform(0., 360., n_u))
    dec = list(np.degrees(np.arcsin(rng.uniform(-1., 1., n_u))))
    # RA wrap: objects on both sides of 0 / 360
    ra += list(np.concatenate([rng.uniform(359.9, 360., 25) % 360., rng.uniform(0., 0.1, 25)]))
    dec += list(rng.uniform(-0.1, 0.1, 50))
    # poles: every RA, within 0.1 deg of each pole
    for sign in (1., -1.):
        ra += list(rng.uniform(0., 360., 50))
        dec += list(sign * (90. - rng.uniform(0., 0.1, 50)))
    ra, dec = np.array(ra), np.array(dec)
    s_ra, s_dec = [], []
    host = rng.choice(ra.size, ra.size // 2, replace=False)
    for h in host:
        k = rng.integers(1, 7)
        r_, d_ = offset_positions(np.full(k, ra[h]), np.full(k, dec[h]), rng.uniform(0., 9., k),
                                  rng.uniform(0., 2 * np.pi, k))
        s_ra += list(r_)
        s_dec += list(d_)
    s_ra += list(rng.uniform(0., 360., 3000))
    s_dec += list(np.degrees(np.arcsin(rng.uniform(-1., 1., 3000))))
    s_ra, s_dec = np.array(s_ra) % 360., np.array(s_dec)
    flux = rng.uniform(2., 500., s_ra.size)
    return ra, dec, s_ra, s_dec, flux


def brute_force(ra, dec, s_ra, s_dec, flux, radii):
    sep = tsz_radio.angular_separation_arcmin(ra[:, None], dec[:, None], s_ra[None, :], s_dec[None, :])
    i = np.argmin(sep, axis=1)
    n = np.stack([(sep <= r).sum(axis=1) for r in radii], axis=1)
    f = np.stack([np.where(sep <= r, flux[None, :], 0.).sum(axis=1) for r in radii], axis=1)
    return sep[np.arange(ra.size), i], flux[i], n, f


##################################################################################
# Names and geometry

def test_radius_names():
    assert [tsz_radio.format_number(r) for r in RADII] == ['1.0', '2.1', '2.7', '6.34']
    assert tsz_radio.format_number(3) == '3.0'
    assert tsz_radio.sel_name('clean', 2.1) == 'radio-clean_nvss_r2.1'
    assert tsz_radio.sel_name('matched', 1.0) == 'radio-matched_nvss_r1.0'
    assert tsz_radio.sel_name('clean', 6.34, 10.) == 'radio-clean_nvss_r6.34_smin10.0mJy'
    with pytest.raises(ValueError):
        tsz_radio.format_number(2.125)
    with pytest.raises(ValueError):
        tsz_radio.sel_name('dirty', 1.0)


def test_chord_round_trip_and_vincenty():
    r = np.array([1.e-4, 0.5, 1., 2.1, 6.34, 60., 5400., 10800.])
    assert np.allclose(tsz_radio.chord_to_arcmin(tsz_radio.arcmin_to_chord(r)), r, rtol=1.e-10, atol=1.e-9)
    ra, dec, s_ra, s_dec, _ = synthetic_sky(n_obj=200)
    xyz1 = tsz_radio.radec_to_xyz(ra, dec)
    xyz2 = tsz_radio.radec_to_xyz(s_ra[:200], s_dec[:200])
    chord = np.linalg.norm(xyz1 - xyz2, axis=1)
    assert np.allclose(tsz_radio.chord_to_arcmin(chord),
                       tsz_radio.angular_separation_arcmin(ra, dec, s_ra[:200], s_dec[:200]), rtol=1.e-9, atol=1.e-7)


##################################################################################
# Cross-match

@pytest.mark.parametrize('k_start,chunk', [(16, 500000), (1, 37)])
def test_crossmatch_against_brute_force(k_start, chunk):
    """Nearest source, counts and summed flux within each radius equal the brute force, also at the
    RA wrap and the poles, and when the neighbour list has to grow (k_start=1) in small chunks."""
    ra, dec, s_ra, s_dec, flux = synthetic_sky()
    m = tsz_radio.RadioMatcher(s_ra, s_dec, flux)
    res = m.match(ra, dec, RADII, k_start=k_start, workers=1, chunk=chunk)
    sep, fl, n, f = brute_force(ra, dec, s_ra, s_dec, flux, RADII)
    assert np.allclose(res['sep_arcmin'], sep, rtol=0., atol=1.e-6)
    assert np.allclose(res['nearest_flux_mjy'], fl)
    assert np.array_equal(res['n_within'], n)
    assert np.allclose(res['flux_within_mjy'], f, rtol=1.e-12, atol=1.e-9)
    assert np.array_equal(res['radii_arcmin'], np.array(RADII))
    # the synthetic sky does exercise the cases: matches at the wrap, at both poles, several per object
    wrap = (ra > 359.) | (ra < 1.)
    assert n[wrap, -1].max() >= 1 and n[dec > 89.9, -1].max() >= 1 and n[dec < -89.9, -1].max() >= 1
    assert n[:, -1].max() >= 3


def test_crossmatch_source_across_the_wrap_and_pole():
    """Hand-made pairs: a source on the other side of RA = 0 and one across the pole."""
    s_ra, s_dec = np.array([359.99, 180., 100.]), np.array([0., 89.99, 0.])
    m = tsz_radio.RadioMatcher(s_ra, s_dec, np.array([5., 7., 9.]))
    res = m.match(np.array([0.01, 0.]), np.array([0., 89.99]), [1.0, 2.1], workers=1)
    assert np.allclose(res['sep_arcmin'], [1.2, 1.2], atol=1.e-6)  # 0.02 deg; 2 x 0.01 deg over the pole
    assert np.array_equal(res['n_within'], [[0, 1], [0, 1]])
    assert np.allclose(res['flux_within_mjy'][:, 1], [5., 7.])


def test_radio_keep_and_coverage():
    n = np.array([0, 1, 0, 3])
    covered = tsz_radio.coverage(np.array([0., 0., -39.99, -50.]), 2.1, -40.)
    assert covered.tolist() == [True, True, False, False]
    clean = tsz_radio.radio_keep(n, covered, 'clean')
    matched = tsz_radio.radio_keep(n, covered, 'matched')
    assert clean.tolist() == [True, False, False, False]
    assert matched.tolist() == [False, True, False, True]
    full = tsz_radio.radio_keep(n, np.ones(4, bool), 'clean')
    assert np.array_equal(full, ~matched)  # complements where NVSS covers the disk


##################################################################################
# NVSS listing reader

LISTING = """NRAO/VLA Sky Survey (NVSS) Catalog search, ver 2.17
Catalog made on 2004-02-03 (dd/mm/yy) with 1810672 entries

   RA(2000)  Dec(2000) Dist(") Flux  Major Minor  PA  Res P_Flux P_ang  Field    X_pix  Y_pix
 h  m    s    d  m   s   Ori     mJy   "     "     deg       mJy  deg
00 00  0.09 -34 07  9.5 99999    2.7 <59.8 <52.4            0.77 -61.1 C0000M36  511.92  964.28
       0.48         6.7  -180    0.5                        0.43  11.2
00 00  0.39 +00 41  0.0  2460  149.5  45.4  35.7   9.0 S*  10.68  85.8 C0000P00  511.60  676.99
       0.03         0.6     0    5.3   1.4   1.6   2.3  90  1.38   1.5
 NVSS catalog list page number      2
   RA(2000)  Dec(2000) Dist(") Flux  Major Minor  PA  Res P_Flux P_ang  Field    X_pix  Y_pix
 h  m    s    d  m   s   Ori     mJy   "     "     deg       mJy  deg
12 30 45.50 -00 12 34.5 9999912345.6 <18.5 <16.4           0.34   9.9 C1230M00  511.84  502.17
       0.03         0.6  -180  123.4                        0.47  27.0
Found         3 entries
"""


def test_parse_nvss_listing(tmp_path):
    p = tmp_path / 'listing.txt'
    p.write_text(LISTING)
    cat = tsz_radio.parse_nvss_listing(str(p))
    assert np.allclose(cat['ra_deg'], [15. * 0.09 / 3600., 15. * 0.39 / 3600., 15. * (12.5 + 45.5 / 3600.)])
    assert np.allclose(cat['dec_deg'], [-(34 + 7 / 60. + 9.5 / 3600.), 41. / 60., -(12 / 60. + 34.5 / 3600.)])
    assert np.allclose(cat['flux_mjy'], [2.7, 149.5, 12345.6])
    assert np.allclose(cat['flux_err_mjy'], [0.5, 5.3, 123.4])
    assert cat['header'][0].startswith('NRAO/VLA Sky Survey')
    p.write_text(LISTING.replace('Found         3', 'Found         4'))
    with pytest.raises(ValueError):
        tsz_radio.parse_nvss_listing(str(p))


@pytest.mark.parametrize('bad', ['*******', '  12.34', '   12  '])
def test_parse_nvss_listing_refuses_a_broken_flux_field(tmp_path, bad):
    """An overflowed ('*******') or shifted flux field raises instead of giving a truncated number."""
    line = '00 00  0.39 +00 41  0.0  2460  149.5  45.4'
    p = tmp_path / 'listing.txt'
    p.write_text(LISTING.replace(line, line[:29] + bad + line[36:]))
    with pytest.raises(ValueError, match='flux'):
        tsz_radio.parse_nvss_listing(str(p))


def test_parse_nvss_listing_flux_of_100_jy_and_more(tmp_path):
    """Fluxes of 100 Jy or more are listed without the decimal digit ('324323.')."""
    line = '00 00  0.39 +00 41  0.0  2460  149.5  45.4'
    p = tmp_path / 'listing.txt'
    p.write_text(LISTING.replace(line, line[:24] + '99999324323.' + line[36:]))
    assert np.allclose(tsz_radio.parse_nvss_listing(str(p))['flux_mjy'], [2.7, 324323., 12345.6])


def test_check_npz_source(tmp_path):
    p = tmp_path / 'listing.txt'
    p.write_text(LISTING)
    out = str(tmp_path / 'nvss.npz')
    tsz_radio.build_nvss_npz(str(p), out, str(tmp_path))
    assert tsz_radio.check_npz_source(out, str(p))['n_sources'] == 3
    p.write_text(LISTING.replace('149.5', '149.6'))  # same size, different content
    with pytest.raises(ValueError):
        tsz_radio.check_npz_source(out, str(p))
    with pytest.raises(FileNotFoundError):
        tsz_radio.check_npz_source(out, str(tmp_path / 'missing.txt'))


def test_build_and_load_nvss_npz(tmp_path):
    p = tmp_path / 'listing.txt'
    p.write_text(LISTING)
    out = tmp_path / 'nvss' / 'nvss.npz'
    meta = tsz_radio.build_nvss_npz(str(p), str(out), str(tmp_path))
    assert meta['n_sources'] == 3 and len(meta['source_file']['sha256']) == 64
    cat = tsz_radio.load_nvss(str(out), min_flux_mjy=100.)
    assert np.allclose(cat['flux_mjy'], [149.5, 12345.6])
    with pytest.raises(ValueError):
        tsz_radio.build_nvss_npz(str(p), str(tmp_path.parent / 'outside.npz'), str(tmp_path))


##################################################################################
# Selection files

def write_txt_catalogue(path, ra, dec):
    """A ThumbStack-like .txt: RA, Dec, z and zero placeholder columns."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    data = np.zeros((ra.size, 6))
    data[:, 0], data[:, 1], data[:, 2] = ra, dec, 0.5
    np.savetxt(path, data)


def test_selection_round_trip_and_checks(tmp_path):
    root = str(tmp_path)
    cat = os.path.join(root, 'cat', 'X', 'catalog_full_cut.txt')
    rng = np.random.default_rng(0)
    ra, dec = rng.uniform(0, 360, 50), rng.uniform(-20, 20, 50)
    write_txt_catalogue(cat, ra, dec)
    r2, d2 = ts.read_catalogue_radec(cat)
    assert np.array_equal(r2, ra) and np.array_equal(d2, dec)
    keep = rng.random(50) < 0.3
    path = ts.selection_path(root, 'data', 'full', 'cut', 'X', 'field-NGC')
    assert path == os.path.join(root, 'selections', 'data', 'full_cut', 'X', 'field-NGC.npz')
    meta = dict(ts.catalogue_stat(cat), sel_name='field-NGC', definition='test')
    ts.write_selection(path, root, keep, meta, sep_arcmin=np.arange(50.))
    k, m, extras = ts.load_selection(path, catalogue_file=cat, n_obj=50)
    assert np.array_equal(k, keep) and k.dtype == bool
    assert m['n_obj'] == 50 and m['n_keep'] == int(keep.sum()) and m['sel_name'] == 'field-NGC'
    assert m['catalogue_size'] == os.path.getsize(cat) and 'git_commit' in m and 'timestamp' in m
    assert np.array_equal(extras['sep_arcmin'], np.arange(50.))
    assert not any(f.endswith('.tmp') or '.tmp-' in f for f in os.listdir(os.path.dirname(path)))
    with pytest.raises(ValueError):  # wrong N
        ts.load_selection(path, n_obj=49)
    with pytest.raises(ValueError):  # another catalogue
        ts.load_selection(path, catalogue_file=os.path.join(root, 'other.txt'), check_stat=False)
    os.utime(cat, (1.e9, 1.e9))
    with pytest.raises(ValueError):  # the catalogue was rewritten
        ts.load_selection(path, catalogue_file=cat)
    with pytest.raises(ValueError):  # not bool
        ts.write_selection(path, root, keep.astype(int), meta)
    with pytest.raises(ValueError):  # missing meta key
        ts.write_selection(path, root, keep, {'sel_name': 'x'})
    with pytest.raises(ValueError):  # extra array of the wrong length
        ts.write_selection(path, root, keep, meta, sep_arcmin=np.arange(3.))
    with pytest.raises(ValueError):  # outside the root
        ts.write_selection(os.path.join(str(tmp_path.parent), 'x.npz'), root, keep, meta)


def test_check_alignment():
    ra, dec = np.array([1., 2.]), np.array([3., 4.])
    assert ts.check_alignment(ra + 1.e-12, dec, ra, dec, 'x') <= 1.e-11
    with pytest.raises(ValueError):
        ts.check_alignment(ra + 1.e-6, dec, ra, dec, 'x')
    with pytest.raises(ValueError):
        ts.check_alignment(ra[:1], dec[:1], ra, dec, 'x')


def test_ngc_at_the_galactic_poles():
    # north and south Galactic poles (ICRS), and points either side of the plane at l = 0
    ra = np.array([192.85948, 12.85948, 266.40499, 266.40499])
    dec = np.array([27.12825, -27.12825, -28.93617 + 1., -28.93617 - 1.])
    b = ts.galactic_latitude(ra, dec)
    assert b[0] > 89.99 and b[1] < -89.99
    assert ts.ngc_mask(ra, dec).tolist() == [True, False, b[2] > 0, b[3] > 0]
    with pytest.raises(ValueError):
        ts.ngc_mask(ra, dec, method='ra_cut')


def test_des_footprint_on_a_synthetic_healpix_map(tmp_path):
    healpy = pytest.importorskip('healpy')
    nside = 8
    hp_map = np.zeros(healpy.nside2npix(nside))
    hp_map[[10, 300, 700]] = 1.
    path = str(tmp_path / 'mask.fits')
    healpy.write_map(path, hp_map, overwrite=True, dtype=np.float64)
    m = ts.read_healpix_mask(path)
    lon, lat = healpy.pix2ang(nside, np.arange(hp_map.size), lonlat=True)
    inside = ts.in_footprint(lon, lat, m)
    assert np.flatnonzero(inside).tolist() == [10, 300, 700]


def test_des_footprint_on_a_nest_ordered_mask(tmp_path):
    """A NEST-ordered file is read as RING (healpy converts by the ORDERING keyword), so the same
    sky pixels are inside as for the RING-ordered file."""
    healpy = pytest.importorskip('healpy')
    nside = 8
    ring = np.zeros(healpy.nside2npix(nside))
    ring[[10, 300, 700]] = 1.
    path = str(tmp_path / 'mask_nest.fits')
    healpy.write_map(path, healpy.reorder(ring, r2n=True), nest=True, overwrite=True, dtype=np.float64)
    m = ts.read_healpix_mask(path)
    assert np.array_equal(m, ring)
    lon, lat = healpy.pix2ang(nside, np.arange(ring.size), lonlat=True)
    assert np.flatnonzero(ts.in_footprint(lon, lat, m)).tolist() == [10, 300, 700]


def test_resolve_path():
    assert ts.resolve_path('/abs/x.fits') == '/abs/x.fits' and ts.resolve_path(None) is None
    rel = ts.resolve_path('catalogue/masks/mask_desy3_footprint.fits')
    assert rel == os.path.join(os.path.dirname(os.path.abspath(ts.__file__)), 'catalogue', 'masks',
                               'mask_desy3_footprint.fits')


def test_chance_fraction():
    assert np.isclose(tsz_radio.cap_area_deg2(-90.), 4. * np.pi * (180. / np.pi) ** 2)
    assert np.isclose(tsz_radio.cap_area_deg2(0.), 2. * np.pi * (180. / np.pi) ** 2)
    n = tsz_radio.mean_density_per_deg2(1000, -90.)
    assert np.isclose(n, 1000. / (4. * np.pi * (180. / np.pi) ** 2))
    assert np.isclose(tsz_radio.chance_fraction(3600. / np.pi, 1.), 1. - np.exp(-1.))  # one source per pi arcmin^2


def test_compare_with_catalogue(tmp_path):
    rng = np.random.default_rng(1)
    ra, dec = rng.uniform(0, 360, 40), rng.uniform(-20, 20, 40)
    keep = np.zeros(40, bool)
    keep[:15] = True
    split = str(tmp_path / 'split.txt')
    write_txt_catalogue(split, ra[keep][::-1], dec[keep][::-1])  # order does not matter
    assert ts.compare_with_catalogue(ra, dec, keep, split)['exact']
    write_txt_catalogue(split, np.append(ra[:14], ra[20]), np.append(dec[:14], dec[20]))
    out = ts.compare_with_catalogue(ra, dec, keep, split)
    assert not out['exact'] and out['n_keep_not_in_split'] == 1 and out['n_split_not_in_keep'] == 1


def test_mass_bins_match_the_ksz_mass_filter():
    from mass_filter_utils import compute_mass_mask
    rng = np.random.default_rng(2)
    lm = rng.normal(11., 0.3, 1000)
    lm[:37] = 0.
    keeps = []
    for i in range(3):
        keep, edges = ts.mass_keep(lm, 3, i, True)
        ref = compute_mass_mask(lm, {'strategy': 'percentile_bins', 'n_bins': 3, 'bin_idx': i, 'drop_zero_mass': True})
        assert np.array_equal(keep, ref) and len(edges) == 4
        keeps.append(keep)
    keeps = np.array(keeps)
    assert np.all(keeps.sum(axis=0)[37:] == 1) and not keeps[:, :37].any()  # a partition of the non-zero masses
    assert ts.mass_sel_name(3, 0) == 'mstar-bin0of3' and ts.mass_sel_name(3, 2, False) == 'mstar-bin2of3-withzero'
    with pytest.raises(ValueError):
        ts.mass_sel_name(3, 3)


##################################################################################
# End to end through the CLI on a tiny synthetic set-up

def make_setup(tmp_path, n=400, n_random=300):
    """Catalogue, row-aligned CSV, an NGC split file, a random catalogue, a DES-like HEALPix mask,
    a synthetic NVSS .npz (recorded as built from a dummy listing) and the config."""
    healpy = pytest.importorskip('healpy')
    root = str(tmp_path / 'tsz')
    os.makedirs(root)
    rng = np.random.default_rng(4)
    ra = rng.uniform(0., 360., n)
    dec = np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(-30.)), np.sin(np.radians(30.)), n)))
    cat_dir = str(tmp_path / 'cats' / 'LRG_catalogues') + '/'
    cat = os.path.join(cat_dir, 'DESIY3_LRG_z1', 'catalog_full_cut.txt')
    write_txt_catalogue(cat, ra, dec)
    lm = rng.normal(11., 0.3, n)
    lm[:5] = 0.
    ngc = ts.ngc_mask(ra, dec)
    pd.DataFrame({'RA': ra, 'DEC': dec, 'GC': np.where(ngc, 'NGC', 'SGC'), 'LOGMSTAR': lm}).to_csv(
        os.path.join(cat_dir, 'full_zbin1_cut.csv'), index=False)
    write_txt_catalogue(os.path.join(cat_dir, 'DESIY3_LRG_z1', 'catalog_NGC_cut.txt'), ra[ngc], dec[ngc])
    r_ra = rng.uniform(0., 360., n_random)
    r_dec = np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(-30.)), np.sin(np.radians(30.)), n_random)))
    rand_dir = str(tmp_path / 'random-s1') + '/'
    rand = os.path.join(rand_dir, 'DESIY3_LRG_z1', 'catalog_full_cut.txt')
    write_txt_catalogue(rand, r_ra, r_dec)
    nside = 4
    lon, lat = healpy.pix2ang(nside, np.arange(healpy.nside2npix(nside)), lonlat=True)
    mask_path = str(tmp_path / 'des_mask.fits')
    healpy.write_map(mask_path, ((lat < 0) & (lon < 90.)).astype(float), overwrite=True, dtype=np.float64)
    s_ra, s_dec = offset_positions(ra[:100], dec[:100], rng.uniform(0., 5., 100), rng.uniform(0, 2 * np.pi, 100))
    s_ra, s_dec = np.append(s_ra, rng.uniform(0, 360, 200)), np.append(s_dec, rng.uniform(-30, 30, 200))
    listing = str(tmp_path / 'listing.txt')
    with open(listing, 'w') as f:
        f.write('dummy listing\n')
    npz = os.path.join(root, 'external', 'nvss', 'nvss.npz')
    tsz_radio.write_npz_atomic(npz, root, ra_deg=s_ra, dec_deg=s_dec, flux_mjy=rng.uniform(2, 50, s_ra.size),
                               meta=json.dumps({'source_file': tsz_radio.file_info(listing, checksum=True)}))
    cfg = {'output': {'root': root},
           'data': {'cat_type': 'LRG', 'field': 'full', 'filter_cut': 'cut', 'cat_names': ['DESIY3_LRG_z1'],
                    'cat_dir': str(tmp_path / 'cats' / '{cat_type}_catalogues') + '/', 'cat_fn': 'catalog_{field}_{filter_cut}.txt'},
           'positions': [{'type': 'data'},
                         {'type': 'random', 'seed': 1, 'cat_dir': rand_dir, 'selections': ['radio', 'field']}],
           'selections': {'radio': {'nvss_npz': npz, 'nvss_listing': listing, 'radii_arcmin': [1.0, 2.1, 30.],
                                    'min_flux_mjy': [None, 10.], 'dec_limit_deg': -40.,
                                    'caveat_chance_above': 0.005},  # the sparse synthetic sky: caveat at 30' only
                          'field': {'method': 'galactic_b', 'gc_csv': True, 'des_mask': mask_path,
                                    'verify_split_fn': {'field-NGC': 'catalog_NGC_{filter_cut}.txt'}},
                          'mass': {'n_bins': [3], 'verify_counts': {'DESIY3_LRG_z1': {'mstar-bin0of3': -1}}}}}
    cfg_path = str(tmp_path / 'sel.yaml')
    with open(cfg_path, 'w') as f:
        yaml.safe_dump(cfg, f)
    return {'root': root, 'cfg_path': cfg_path, 'cat': cat, 'rand': rand, 'ra': ra, 'dec': dec, 'r_ra': r_ra,
            'r_dec': r_dec, 's_ra': s_ra, 's_dec': s_dec, 'n': n, 'n_random': n_random, 'ngc': ngc,
            'listing': listing, 'mask_path': mask_path}


def test_cli_end_to_end(tmp_path):
    S = make_setup(tmp_path)
    root, n = S['root'], S['n']
    rows = ts.run(ts.load_config(S['cfg_path']), S['cfg_path'], positions=['data'], workers=1)
    names = {r['sel_name'] for r in rows}
    radio = {tsz_radio.sel_name(k, r, s) for k in ('clean', 'matched') for r in (1.0, 2.1, 30.) for s in (None, 10.)}
    assert names == radio | {'field-NGC', 'field-SGC', 'des', 'nondes', 'sgc-nondes',
                             'mstar-bin0of3', 'mstar-bin1of3', 'mstar-bin2of3'}
    get = lambda s: ts.load_selection(ts.selection_path(root, 'data', 'full', 'cut', 'DESIY3_LRG_z1', s),
                                      catalogue_file=S['cat'], n_obj=n)
    clean, mc, ex = get('radio-clean_nvss_r2.1')
    matched, _, _ = get('radio-matched_nvss_r2.1')
    assert np.array_equal(clean, ~matched)
    sep, _, nw, _ = brute_force(S['ra'], S['dec'], S['s_ra'], S['s_dec'], np.ones(S['s_ra'].size), [2.1])
    assert np.array_equal(matched, nw[:, 0] > 0) and np.allclose(ex['sep_arcmin'], sep, atol=1.e-4)
    # chance expectation from the source count over the sky north of -40 deg; caveat only where it is large
    dens = S['s_ra'].size / tsz_radio.cap_area_deg2(-40.)
    assert np.isclose(mc['chance_expected_frac'], 1. - np.exp(-dens * np.pi * (2.1 / 60.) ** 2))
    assert mc['frac_with_source_within_R'] == np.mean(matched) and 'caveat' not in mc
    assert 'background' in get('radio-clean_nvss_r30.0')[1]['caveat']
    # provenance: the code and the config by checksum
    code = mc['code']
    assert set(code) >= {'tsz_radio.py', 'tsz_selections.py', 'config', 'git_commit'}
    assert code['config']['sha256'] == tsz_radio.file_info(S['cfg_path'], checksum=True)['sha256']
    assert code['tsz_selections.py']['path'] == os.path.realpath(ts.__file__)
    ngc_k, mn, _ = get('field-NGC')
    assert np.array_equal(ngc_k, S['ngc'])
    assert mn['verification']['field-NGC']['exact'] and mn['verification']['gc_column']['n_mismatch'] == 0
    assert mn['verification']['status'] == 'exact'
    assert get('des')[1]['verification']['status'].startswith('no reference')
    bins = np.array([get(f'mstar-bin{i}of3')[0] for i in range(3)])
    assert np.all(bins.sum(axis=0)[5:] == 1) and not bins[:, :5].any()
    assert get('mstar-bin0of3')[1]['verification']['status'] == 'MISMATCH'  # a wrong expected count is reported
    assert get('mstar-bin1of3')[1]['verification']['status'].startswith('no reference')
    mt = np.load(ts.match_path(root, 'data', 'full', 'cut', 'DESIY3_LRG_z1'))
    assert mt['n_within'].shape == (n, 3) and np.array_equal(mt['n_within'][:, 1] > 0, matched)
    summary = pd.read_csv(os.path.join(root, 'selections', 'summary', 'sel_partial.csv'))
    assert len(summary) == len(rows) and summary['verify_status'].notna().all()


def test_cli_random_positions(tmp_path):
    """The random path: radio and field selections only, on the random catalogue's rows, no
    verification against the data's split files, the match table under random-s1."""
    S = make_setup(tmp_path)
    root = S['root']
    rows = ts.run(ts.load_config(S['cfg_path']), S['cfg_path'], positions=['random-s1'], workers=1)
    assert {r['positions'] for r in rows} == {'random-s1'}
    assert not any(r['sel_name'].startswith('mstar') for r in rows)
    assert all(r['verify_status'].startswith('no reference') for r in rows)
    get = lambda s: ts.load_selection(ts.selection_path(root, 'random-s1', 'full', 'cut', 'DESIY3_LRG_z1', s),
                                      catalogue_file=S['rand'], n_obj=S['n_random'])
    keep, meta, _ = get('field-NGC')
    assert np.array_equal(keep, ts.ngc_mask(S['r_ra'], S['r_dec']))
    assert meta['catalogue_file'] == S['rand'] and 'field-NGC' not in meta['verification']
    m, _, _ = get('radio-matched_nvss_r1.0')
    _, _, nw, _ = brute_force(S['r_ra'], S['r_dec'], S['s_ra'], S['s_dec'], np.ones(S['s_ra'].size), [1.0])
    assert np.array_equal(m, nw[:, 0] > 0)
    assert os.path.isfile(ts.match_path(root, 'random-s1', 'full', 'cut', 'DESIY3_LRG_z1'))
    assert not os.path.exists(ts.selection_dir(root, 'data', 'full', 'cut', 'DESIY3_LRG_z1'))


def test_cli_refuses_a_stale_nvss_npz(tmp_path):
    S = make_setup(tmp_path)
    with open(S['listing'], 'w') as f:
        f.write('another listing\n')
    with pytest.raises(ValueError):
        ts.run(ts.load_config(S['cfg_path']), S['cfg_path'], only=['radio'], workers=1)


##################################################################################
# The objects of the HSC lensing measurement (kind 'lensing')

def write_precompute(path, ra, dec, sum1):
    """A dsigma-like precompute table: ra, dec and 'sum 1' (N, 9)."""
    import fitsio
    t = np.zeros(ra.size, dtype=[('ra', 'f8'), ('dec', 'f8'), ('sum 1', 'i8', (9,))])
    t['ra'], t['dec'], t['sum 1'] = ra, dec, sum1
    fitsio.write(path, t, clobber=True)


def make_lensing_setup(tmp_path, n=300, n_extra=200, seed=5):
    """A catalogue, two source-bin tables (shuffled, with extra rows), a lensing config, a filtering file
    with a point-source mask and a product header; returns the paths and the true pair counts."""
    import fitsio
    rng = np.random.default_rng(seed)
    ra, dec = rng.uniform(0., 360., n), rng.uniform(-60., 60., n)
    ra[:3] = [359.9999, 0.0001, 180.]          # across the RA wrap
    root = str(tmp_path / 'root')
    cat = os.path.join(root, 'cat', 'C', 'catalog_full_cut.txt')
    write_txt_catalogue(cat, ra, dec)
    ra, dec = ts.read_catalogue_radec(cat)     # as the selection reads them
    tables, total = [], np.zeros(n, dtype=np.int64)
    for h in (3, 4):
        pairs = rng.integers(0, 3, (n, 9)) * (rng.random((n, 1)) < 0.4)
        total += pairs.sum(axis=1)
        x_ra, x_dec = rng.uniform(0., 360., n_extra), rng.uniform(-60., 60., n_extra)
        order = rng.permutation(n + n_extra)
        t_ra, t_dec = np.r_[ra, x_ra][order], np.r_[dec, x_dec][order]
        t_pairs = np.r_[pairs, rng.integers(0, 3, (n_extra, 9))][order]
        path = str(tmp_path / f'pre_bin{h}_L_bin_2.fits')
        write_precompute(path, t_ra, t_dec, t_pairs)
        tables.append(path)
    lcfg = str(tmp_path / 'lensing.yaml')
    with open(lcfg, 'w') as f:
        yaml.safe_dump({'desi': {'desi_bins': [1, 2]}, 'hsc': {'z_bins': [[2, 3, 4], [3, 4]]}}, f)
    ps = rng.random(n) < 0.8
    fpath = os.path.join(root, 'filt', 'data', 'C.npz')
    os.makedirs(os.path.dirname(fpath), exist_ok=True)
    np.savez(fpath, filtmask=np.where(ps, 0., 2.)[:, None] * np.ones((1, 9)))
    product = str(tmp_path / 'product_bin2.fits')
    fitsio.write(product, np.zeros(1, dtype=[('x', 'f8')]), header={'SM_NLP': int(np.sum((total > 0) & ps))}, clobber=True)
    cfg = {'output': {'root': root},
           'data': {'cat_type': 'L', 'field': 'full', 'filter_cut': 'cut', 'cat_names': ['C'],
                    'cat_dir': os.path.join(root, 'cat') + '/', 'cat_fn': 'catalog_{field}_{filter_cut}.txt'},
           'positions': [{'type': 'data', 'selections': ['lensing']}],
           'selections': {'lensing': {'sel_name': 'hsc-paired', 'lensing_config': lcfg, 'lens_bin': {'C': 2},
                                      'precompute_dir': str(tmp_path), 'table_fn': {'data': 'pre_bin{hsc_bin}_L_bin_{bin}.fits',
                                                                                    'random': 'unused_{hsc_bin}_{bin}.fits'},
                                      'match_tol_arcsec': 0.01,
                                      'verify': {'filtering': os.path.join(root, 'filt', '{positions}', '{cat_name}.npz'),
                                                 'product': str(tmp_path / 'product_bin{bin}.fits')}}}}
    cfg_path = str(tmp_path / 'sel.yaml')
    with open(cfg_path, 'w') as f:
        yaml.safe_dump(cfg, f)
    return {'cfg_path': cfg_path, 'root': root, 'total': total, 'ps': ps, 'tables': tables, 'ra': ra, 'dec': dec}


def test_hsc_bins_from_lensing_config(tmp_path):
    path = str(tmp_path / 'l.yaml')
    with open(path, 'w') as f:
        yaml.safe_dump({'desi': {'desi_bins': [0]}, 'hsc': {'z_bins': [[2, 3, 4]]}}, f)
    assert ts.hsc_bins_from_lensing_config(path, 0) == [2, 3, 4]
    with pytest.raises(ValueError):
        ts.hsc_bins_from_lensing_config(path, 1)


def test_pair_counts_by_position_unaligned_tables(tmp_path):
    """Pairs are summed over shuffled tables with extra rows, whatever the chunk size."""
    S = make_lensing_setup(tmp_path)
    for chunk in (7, 10 ** 6):
        n_pairs, max_sep = ts.pair_counts_by_position(S['ra'], S['dec'], S['tables'], 0.01, chunk=chunk)
        np.testing.assert_array_equal(n_pairs, S['total'])
        assert max_sep < 0.01


def test_pair_counts_by_position_refuses_unmatched_and_duplicate_rows(tmp_path):
    S = make_lensing_setup(tmp_path)
    with pytest.raises(ValueError, match='unmatched'):   # a catalogue row with no table row
        ts.pair_counts_by_position(np.r_[S['ra'], 10.], np.r_[S['dec'], 89.], S['tables'], 0.01)
    dup = str(tmp_path / 'dup.fits')
    write_precompute(dup, np.r_[S['ra'], S['ra'][0]], np.r_[S['dec'], S['dec'][0]], np.ones((S['ra'].size + 1, 9), int))
    with pytest.raises(ValueError, match='more than once'):
        ts.pair_counts_by_position(S['ra'], S['dec'], [dup], 0.01)


def test_lensing_selection_end_to_end(tmp_path):
    """keep = pairs > 0, the pair counts stored, and the verification after the point-source cut exact."""
    S = make_lensing_setup(tmp_path)
    rows = ts.run(ts.load_config(S['cfg_path']), S['cfg_path'], workers=1)
    assert len(rows) == 1 and rows[0]['verify_status'] == 'exact'
    cat = os.path.join(S['root'], 'cat', 'C', 'catalog_full_cut.txt')
    keep, meta, extras = ts.load_selection(ts.selection_path(S['root'], 'data', 'full', 'cut', 'C', 'hsc-paired'), cat)
    np.testing.assert_array_equal(keep, S['total'] > 0)
    np.testing.assert_array_equal(extras['n_pairs'], S['total'])
    assert meta['parameters']['hsc_bins'] == [3, 4] and meta['kind'] == 'lensing'
    assert meta['verification']['n_keep_and_ps_cut'] == int(np.sum((S['total'] > 0) & S['ps']))


def test_lensing_selection_reports_a_mismatch(tmp_path):
    import fitsio
    S = make_lensing_setup(tmp_path)
    fitsio.write(str(tmp_path / 'product_bin2.fits'), np.zeros(1, dtype=[('x', 'f8')]), header={'SM_NLP': 1},
                 clobber=True)
    with pytest.raises(ValueError, match='verification failed'):   # stops the run; the file is kept for diagnosis
        ts.run(ts.load_config(S['cfg_path']), S['cfg_path'], workers=1)
    path = ts.selection_path(S['root'], 'data', 'full', 'cut', 'C', 'hsc-paired')
    assert ts.load_selection(path)[1]['verification']['status'] == 'MISMATCH'


def test_lensing_selection_expect_all_random(tmp_path):
    """verify.expect_all_random: random positions that all have pairs pass; one without pairs stops the run."""
    S = make_lensing_setup(tmp_path)
    cfg = ts.load_config(S['cfg_path'])
    cfg['positions'] = [{'type': 'random', 'seed': 1, 'label': 'lenshsc', 'selections': ['lensing'],
                         'cat_dir': os.path.join(S['root'], 'cat') + '/'}]
    lc = cfg['selections']['lensing']
    lc['table_fn']['random'] = lc['table_fn']['data']
    lc['verify'] = {'expect_all_random': True}
    with pytest.raises(ValueError, match='verification failed'):   # some catalogue rows have no pairs
        ts.run(cfg, S['cfg_path'], workers=1)
    for path in S['tables']:   # give every row pairs
        import fitsio
        t = fitsio.read(path)
        t['sum 1'][:, 0] += 1
        fitsio.write(path, t, clobber=True)
    rows = ts.run(cfg, S['cfg_path'], workers=1)
    assert rows[0]['verify_status'] == 'exact' and rows[0]['positions'] == 'random-lenshsc-s1'


def test_positions_tag_label():
    import tsz_maps
    assert ts.positions_tag({'type': 'random', 'seed': 1}) == 'random-s1'
    assert ts.positions_tag({'type': 'random', 'seed': 1, 'label': 'lenshsc'}) == 'random-lenshsc-s1'
    assert tsz_maps.positions_tag({'type': 'random', 'seed': 1, 'label': 'lenshsc'}) == 'random-lenshsc-s1'
    assert tsz_maps.random_catalogue_dir('/T', 1, 'lenshsc') == '/T/catalogues/random-lenshsc-s1/'
    assert tsz_maps.random_catalogue_dir('/T', 1) == '/T/catalogues/random-s1/'
    for bad in ('Lens', 'lens-hsc', 3):
        with pytest.raises(ValueError):
            tsz_maps.positions_tag({'type': 'random', 'seed': 1, 'label': bad})


def test_lensing_random_source_helpers(tmp_path):
    """make_tsz_lensing_random_source.py: row-aligned pair sums, list membership and the catalogue rows."""
    import make_tsz_lensing_random_source as mrs
    rng = np.random.default_rng(1)
    ra, dec = rng.uniform(0., 360., 50), rng.uniform(-60., 60., 50)
    p1, p2 = rng.integers(0, 2, (50, 9)), rng.integers(0, 2, (50, 9))
    t1, t2 = str(tmp_path / 't1.fits'), str(tmp_path / 't2.fits')
    write_precompute(t1, ra, dec, p1)
    write_precompute(t2, ra, dec, p2)
    np.testing.assert_array_equal(mrs.paired_rows(ra, dec, [t1, t2], chunk=7), (p1 + p2).sum(axis=1))
    write_precompute(t2, ra[::-1], dec[::-1], p2)
    with pytest.raises(ValueError, match='differ'):
        mrs.paired_rows(ra, dec, [t2])
    member, found = mrs.in_list(ra, dec, ra[[3, 7, 9]], dec[[3, 7, 9]])
    assert found == 3 and np.flatnonzero(member).tolist() == [3, 7, 9]
    rows = mrs.catalogue_rows(ra[:2], dec[:2], np.array([0.1, 0.2]), {18: 2.5e11, 20: 2e13})
    assert rows.shape == (2, 24) and rows[0, 18] == 2.5e11 and rows[1, 2] == 0.2 and rows[0, 3] == 0.
    with pytest.raises(ValueError):
        mrs.catalogue_rows(ra[:2], dec[:2], np.zeros(2), {1: 0.})


def test_lensing_random_source_up_to_date(tmp_path):
    """An existing source catalogue is kept only if its sidecar is exact and records the same inputs."""
    import make_tsz_lensing_random_source as mrs
    target = str(tmp_path / 'cat.txt')
    inputs = {'random_file': {'path': '/r', 'size': 1, 'mtime': 2.}, 'hsc_bins': [2, 3, 4]}
    assert not mrs.up_to_date(target, inputs)                     # nothing there
    open(target, 'w').write('1 2 3\n')
    with open(target + '.json', 'w') as f:
        json.dump(dict(inputs, status='exact'), f)
    assert mrs.up_to_date(target, inputs)
    assert not mrs.up_to_date(target, dict(inputs, hsc_bins=[3, 4]))
    with open(target + '.json', 'w') as f:
        json.dump(dict(inputs, status='MISMATCH'), f)
    assert not mrs.up_to_date(target, inputs)


def test_lensing_selection_explicit_bins_and_expected_count(tmp_path):
    """source_bins per catalogue (no lensing config) and verify.expected_n_keep_and_ps_cut as the reference."""
    S = make_lensing_setup(tmp_path)
    cfg = ts.load_config(S['cfg_path'])
    lc = cfg['selections']['lensing']
    lc.pop('lensing_config')
    lc.update(source_bins={'C': [4]}, survey='DES', sel_name='des-paired')
    n4 = ts.pair_counts_by_position(S['ra'], S['dec'], [S['tables'][1]], 0.01)[0]
    expected = int(np.sum((n4 > 0) & S['ps']))
    lc['verify'] = {'filtering': lc['verify']['filtering'], 'expected_n_keep_and_ps_cut': {'C': expected}}
    rows = ts.run(cfg, S['cfg_path'], workers=1)
    assert rows[0]['verify_status'] == 'exact' and rows[0]['sel_name'] == 'des-paired'
    keep, meta, _ = ts.load_selection(ts.selection_path(S['root'], 'data', 'full', 'cut', 'C', 'des-paired'))
    np.testing.assert_array_equal(keep, n4 > 0)
    assert meta['parameters']['source_bins'] == [4] and meta['parameters']['survey'] == 'DES'
    assert meta['parameters']['lensing_config'] is None and 'DES source pair' in meta['definition']
    lc['verify']['expected_n_keep_and_ps_cut'] = {'C': expected + 1}
    with pytest.raises(ValueError, match='verification failed'):
        ts.run(cfg, S['cfg_path'], workers=1)


def test_lensing_random_source_without_product(tmp_path):
    """make_tsz_lensing_random_source.run with explicit source bins and no product: status unchecked, rows =
    list members with pairs, and an unchecked sidecar counts as up to date."""
    import fitsio
    import make_tsz_lensing_random_source as mrs
    rng = np.random.default_rng(2)
    n = 60
    ra, dec, z = rng.uniform(0., 360., n), rng.uniform(-60., 60., n), rng.uniform(0., 0.4, n)
    rfile = str(tmp_path / 'ran.fits')
    fitsio.write(rfile, np.rec.fromarrays([ra, dec, z], names='RA,DEC,Z'), clobber=True)
    member = rng.random(n) < 0.5
    lfile = str(tmp_path / 'list.fits')
    fitsio.write(lfile, np.rec.fromarrays([ra[member], dec[member]], names='RA,DEC'), clobber=True)
    p3, p4 = rng.integers(0, 2, (n, 9)) * (rng.random((n, 1)) < 0.5), np.zeros((n, 9), int)
    write_precompute(str(tmp_path / 'pre_bin3_ran.fits'), ra, dec, p3)
    write_precompute(str(tmp_path / 'pre_bin4_ran.fits'), ra, dec, p4)
    root = str(tmp_path / 'root')
    os.makedirs(root)
    target = os.path.join(root, 'source', 'cat.txt')
    cfg = {'output': {'root': root}, 'source': {'random_file': rfile, 'stacked_list': lfile, 'source_bins': [3, 4],
           'lens_bin': 0, 'precompute_dir': str(tmp_path), 'table_fn': 'pre_bin{hsc_bin}_ran.fits', 'product': None,
           'placeholders': {20: 2e13}, 'target_file': target}}
    meta = mrs.run(cfg, str(tmp_path / 'cfg.yaml'))
    want = member & (p3.sum(axis=1) > 0)
    assert meta['status'] == 'unchecked' and meta['n_rows'] == int(want.sum())
    np.testing.assert_array_equal(np.load(target + '.rows.npz')['rows'], np.flatnonzero(want))
    again = mrs.run(cfg, str(tmp_path / 'cfg.yaml'))   # kept: same inputs, status unchecked
    assert again['timestamp'] == meta['timestamp']
