"""Tests of the Planck-anchored dust unit (tsz_planck.py, make_tsz_planck_car.py, tsz_planck_dust.py, route P and the
aperture-grid folders of tsz_maps.py and make_tsz_stacks_yaml.py).

- Planck numbers against their sources: the effective FWHM from the solid angle (Planck 2018 III Table 12), the unit
  conversions, tSZ conversions and alpha = 4 colour corrections of the RIMO bandpass against Planck 2013 IX Table 6
  (the 857 GHz deviation of the NPIPE-folder RIMO is pinned at its measured size), and the IRAS-convention bookkeeping
  of the micro-K_CMB maps (a known answer, independent of the bandpass).
- The reprojection: point sources painted on a small HEALPix map in Galactic coordinates land at their equatorial
  positions (astropy) after the harmonic rotation and the CAR synthesis, with the flux conserved; the patch-statistics
  helpers of the validation agree on a smooth map.
- The six-band fit recovers injected (y, D, beta, T_d) exactly without noise and within its errors with noise.
- The aperture grid: its tag, the separate folders, and the dry-run plans of the 1-6' diskring pilot and of the 5-15'
  configs (no shared output path; the pilot's paths unchanged).
- ThumbStack's diskring definition (the one the simulations must reproduce): zero on a constant map, the disk area
  on a top hat filling the disk.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')
SPEC = os.path.join(ROOT, 'desi', 'spec_Y3')
sys.path.insert(0, ROOT)
sys.path.insert(0, SPEC)

pytest.importorskip('pixell')
pytest.importorskip('healpy')
import healpy as hp  # noqa: E402
from pixell import enmap  # noqa: E402

import tsz_maps  # noqa: E402
import tsz_planck  # noqa: E402
import tsz_sed  # noqa: E402

ARCMIN = np.pi / 180. / 60.
CONST = tsz_sed.get_constants('codata')
HAVE_RIMO = os.path.isfile(tsz_planck.RIMO_PATH)
CFG = os.path.join(SPEC, 'configs', 'tsz')


##################################################################################
# Planck numbers against the sources

def test_effective_fwhm_is_the_gaussian_equivalent_of_the_published_solid_angle():
    # Planck 2018 III Table 12: Omega = 27.69, 26.44, 24.37 arcmin^2; FWHM1 = 4.94, 4.83, 4.64 arcmin
    for f, omega in (('f353', 27.69), ('f545', 26.44), ('f857', 24.37)):
        fwhm = np.sqrt(omega / (2 * np.pi)) * np.sqrt(8 * np.log(2))
        assert abs(fwhm - tsz_maps.PLANCK_FWHM_ARCMIN[f]) < 0.005


def test_published_conversion_values_agree_with_their_rounded_copies():
    # PLA wiki values (used) against Planck 2013 IX Table 6 (printed rounded): 287.450, 58.04, 2.27
    assert round(tsz_planck.UC_IRAS_MJY_PER_KCMB['f353'], 2) == 287.45
    assert round(tsz_planck.UC_IRAS_MJY_PER_KCMB['f545'], 2) == 58.04
    assert round(tsz_planck.UC_IRAS_MJY_PER_KCMB['f857'], 2) == 2.27
    assert tsz_planck.map_to_uK_factor('f353') == 1e6
    assert np.isclose(tsz_planck.map_to_uK_factor('f545'), 1e6 / 58.0356)
    assert np.isclose(tsz_planck.map_to_uK_factor('f857'), 1e6 / 2.2681)


def test_rj_conversion_against_table5():
    # Planck 2013 IX Table 5 (K_RJ per MJy/sr, at nu_c): c^2 / (2 k nu_c^2) x 1e-20
    for f, want in tsz_planck.KRJ_PER_MJY.items():
        got = CONST['c']**2 / (2 * CONST['k'] * tsz_planck.NU_C_HZ[f]**2) * 1e-20
        assert abs(got / want - 1) < 1e-5


def test_colour_correction_of_the_iras_reference_spectrum_is_one():
    nu = np.linspace(400e9, 700e9, 3001)
    tau = np.exp(-0.5 * ((nu - 545e9) / 50e9)**2)
    assert np.isclose(tsz_planck.colour_correction(nu, tau, 545e9, lambda x: 1. / x), 1., rtol=1e-12)


@pytest.mark.skipif(not HAVE_RIMO, reason='RIMO not on disk')
def test_bandpass_integrals_against_planck_2013_ix_table6():
    rows = {(r['band'], r['quantity']): r['ratio'] for r in tsz_planck.published_checks(CONST)}
    # 353 and 545 GHz: the bandpass reproduces the printed band averages
    assert abs(rows['f353', 'UC_IRAS'] - 1) < 1e-3
    assert abs(rows['f545', 'UC_IRAS'] - 1) < 1.5e-3
    for f in tsz_planck.PLANCK_FREQS:
        assert abs(rows[f, 'UC_SZ'] - 1) < 2.5e-3
    assert abs(rows['f353', 'CC_alpha4'] - 1) < 2e-4
    assert abs(rows['f545', 'CC_alpha4'] - 1) < 1.5e-3
    # 857 GHz: the NPIPE-folder RIMO (IMO_3_1) is about 1% off the printed values (tsz_planck docstring); pinned so
    # that a different bandpass file is noticed
    assert -0.013 < rows['f857', 'UC_IRAS'] - 1 < -0.009
    assert -0.0125 < rows['f857', 'CC_alpha4'] - 1 < -0.0085


@pytest.mark.skipif(not HAVE_RIMO, reason='RIMO not on disk')
def test_353_unit_conversion_with_the_2013_cmb_temperature():
    nu, tau = tsz_planck.read_bandpass('f353')
    c2 = tsz_sed.get_constants('codata', T_cmb=2.725)
    assert abs(tsz_planck.uc_iras(nu, tau, 353e9, c2) / 287.4517 - 1) < 2e-4


@pytest.mark.skipif(not HAVE_RIMO, reason='RIMO not on disk')
def test_micro_k_map_response_equals_the_iras_bookkeeping():
    """A 545/857 GHz map in MJy/sr (IRAS convention) divided by the published UC_IRAS reads, for a signal of CMB-unit
    spectrum S, exactly band_response(S): checked from the definitions, for the tSZ and a modified blackbody."""
    for f in ('f545', 'f857'):
        band = tsz_planck.planck_band(f, CONST)
        nu, tau, nuc = band['nu'], band['tau'], tsz_planck.NU_C_HZ[f]
        for sed in (lambda x: tsz_sed.f_tsz(x, CONST),
                    lambda x: tsz_sed.dust_sed_cmb(x, 1.6, 15., CONST) / tsz_sed.dust_sed_cmb(545e9, 1.6, 15., CONST)):
            dI = tsz_sed.dB_dT(nu, CONST['T_cmb'], CONST) * sed(nu) * 1e-6           # 1 uK of S, W m^-2 Hz^-1 sr^-1
            map_mjy = 1e20 * np.trapz(tau * dI, nu) / np.trapz(tau * nuc / nu, nu)
            map_uk = map_mjy * tsz_planck.map_to_uK_factor(f)
            assert np.isclose(map_uk, tsz_planck.band_response(sed, band, CONST), rtol=1e-10)


@pytest.mark.skipif(not HAVE_RIMO, reason='RIMO not on disk')
def test_tsz_coefficient_is_the_inverse_of_uc_sz():
    bands = {f: tsz_planck.planck_band(f, CONST) for f in tsz_planck.PLANCK_FREQS}
    a, _ = tsz_planck.coefficients(bands, tsz_planck.PLANCK_FREQS, 1.5, 20., CONST)
    for k, f in enumerate(tsz_planck.PLANCK_FREQS):
        nu, tau = bands[f]['nu'], bands[f]['tau']
        assert np.isclose(a[k], bands[f]['scale'] * 1e6 / tsz_planck.uc_sz(nu, tau, CONST), rtol=1e-12)
        assert abs(a[k] * tsz_planck.UC_SZ_Y_PER_KCMB[f] / 1e6 / bands[f]['scale'] - 1) < 2.5e-3


##################################################################################
# reprojection

def _gal_source_map(nside, ra, dec, fwhm_deg):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame='icrs').galactic
    v = hp.ang2vec(c.l.deg, c.b.deg, lonlat=True)
    pv = np.array(hp.pix2vec(nside, np.arange(hp.nside2npix(nside))))
    d = np.arccos(np.clip(v @ pv, -1, 1))
    return np.exp(-0.5 * d**2 / (np.deg2rad(fwhm_deg) / np.sqrt(8 * np.log(2)))**2)


@pytest.mark.parametrize('ra, dec', [(150., 20.), (30., -40.), (250., -10.), (10., 5.)])
def test_reprojection_puts_a_galactic_point_source_at_its_equatorial_position(ra, dec):
    import make_tsz_planck_car as mpc
    import make_tsz_common_beam_maps as mtcb
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    nside, lmax = 128, 383
    m = _gal_source_map(nside, ra, dec, 2.)
    alm = hp.map2alm(m, lmax=lmax, iter=3)
    shape, wcs = mtcb.car_band_geometry(15., [-70., 70.])
    omap, _ = mpc.reproject_alm(alm, lmax, shape, wcs, out_dtype=np.float64)
    pos = omap.posmap()
    w = np.where(omap > 0.5 * omap.max(), omap, 0.)
    vec = np.array([np.cos(pos[0]) * np.cos(pos[1]), np.cos(pos[0]) * np.sin(pos[1]), np.sin(pos[0])])
    vc = (vec * w).sum((1, 2))
    vc /= np.linalg.norm(vc)
    c = SkyCoord(np.rad2deg(np.arctan2(vc[1], vc[0])) * u.deg, np.rad2deg(np.arcsin(vc[2])) * u.deg)
    assert c.separation(SkyCoord(ra * u.deg, dec * u.deg)).arcmin < 0.5      # pixels of 15'
    # flux: the integral over the sphere of the HEALPix map = the integral over the (whole-source) CAR band
    flux_hp = m.sum() * hp.nside2pixarea(nside)
    flux_car = float(np.sum(omap * enmap.pixsizemap(shape, wcs)))
    assert abs(flux_car / flux_hp - 1) < 2e-3


def test_inverse_rotation_undoes_the_rotation():
    import make_tsz_planck_car as mpc
    lmax = 64
    rng = np.random.default_rng(3)
    alm = (rng.standard_normal(hp.Alm.getsize(lmax)) + 1j * rng.standard_normal(hp.Alm.getsize(lmax)))
    alm[hp.Alm.getidx(lmax, np.arange(lmax + 1), 0)] = alm[hp.Alm.getidx(lmax, np.arange(lmax + 1), 0)].real
    back = mpc.rotate_alm_gal_to_equ(mpc.rotate_alm_gal_to_equ(alm, lmax), lmax, inverse=True)
    assert np.allclose(back, alm, atol=1e-10)


def test_patch_statistics_helpers_agree_on_a_smooth_map():
    import make_tsz_planck_car as mpc
    import make_tsz_common_beam_maps as mtcb
    nside, lmax = 256, 200
    rng = np.random.default_rng(5)
    cl = 1. / (np.arange(lmax + 1) + 10.)**2
    m = hp.synfast(cl, nside, lmax=lmax, verbose=False)
    alm = hp.map2alm(m, lmax=lmax, iter=3)
    shape, wcs = mtcb.car_band_geometry(6., [-60., 40.])
    omap, _ = mpc.reproject_alm(alm, lmax, shape, wcs, out_dtype=np.float64)
    m_bl = hp.alm2map(alm, nside, lmax=lmax, verbose=False)
    for ra, dec in ((30., -5.), (200., 20.)):
        h, c = mpc.healpix_disc_stats(m_bl, ra, dec, 5.), mpc.car_disc_stats(omap, ra, dec, 5.)
        assert abs(c['mean'] - h['mean']) < 0.02 * h['rms']
        assert abs(c['rms'] / h['rms'] - 1) < 0.02
    del rng


##################################################################################
# the six-band fit

def _delta_bands():
    return {b: {'nu': float(b[1:]) * 1e9} for b in ('f090', 'f150', 'f220', 'f353', 'f545', 'f857')}


def _inject(bands, order, beta, td, y, D):
    import tsz_planck_dust as pd
    a, g = tsz_planck.coefficients(bands, order, beta, td, CONST)
    n = len(y)
    return (pd.design(a, g, n) @ np.concatenate([y, D])).reshape(len(order), n), a, g


def _cov(order, n, d0, frac=0.05, corr=0.5):
    """Band-diagonal covariance: per band sigma = frac x the band's rms signal, neighbouring apertures correlated."""
    sig = np.concatenate([np.full(n, frac * np.sqrt(np.mean(d0[b]**2))) for b in range(len(order))])
    C = np.diag(sig**2)
    for i in range(len(sig) - 1):
        if (i + 1) % n:
            C[i, i + 1] = C[i + 1, i] = corr * sig[i] * sig[i + 1]
    return C


def test_six_band_fit_recovers_an_injection_without_noise():
    import tsz_planck_dust as pd
    order = pd.SIX_BANDS
    bands = _delta_bands()
    y = np.array([3., 2.5, 2., 1.5, 1., 0.8]) * 1e-6
    D = np.array([1.0, 0.8, 0.6, 0.5, 0.4, 0.3])
    d0, a, g = _inject(bands, order, 1.55, 14.3, y, D)
    C = _cov(order, 6, d0)
    fit = pd.nband_fit(d0, C, bands, order, CONST, np.arange(0.5, 3.0001, 0.05), np.arange(6., 40.001, 0.5))
    assert abs(fit['beta'] - 1.55) < 2e-3 and abs(fit['T_d'] - 14.3) < 2e-2
    assert np.allclose(fit['y'], y, rtol=1e-3, atol=1e-3 * np.abs(y).max())
    assert np.allclose(fit['D'], D, rtol=1e-3)
    assert fit['chi2'] < 1e-4 and fit['dof'] == 36 - 14 and not fit['at_edge']
    assert np.isfinite(fit['corr_beta_td']) and fit['beta_err_fisher'] > 0


def test_six_band_fit_with_noise_is_within_its_errors():
    import tsz_planck_dust as pd
    order = pd.SIX_BANDS
    bands = _delta_bands()
    y = np.array([3., 2.5, 2., 1.5, 1., 0.8]) * 1e-6
    D = np.array([1.0, 0.8, 0.6, 0.5, 0.4, 0.3])
    d0, _, _ = _inject(bands, order, 1.7, 18., y, D)
    C = _cov(order, 6, d0, frac=0.02)
    rng = np.random.default_rng(11)
    d = d0 + (np.linalg.cholesky(C) @ rng.standard_normal(36)).reshape(6, 6)
    fit = pd.nband_fit(d, C, bands, order, CONST, np.arange(0.5, 3.0001, 0.05), np.arange(6., 40.001, 0.5))
    assert abs(fit['beta'] - 1.7) < 4 * fit['beta_err_fisher']
    assert abs(fit['T_d'] - 18.) < 4 * fit['T_d_err_fisher']
    pull = (fit['y'] - y) / np.sqrt(np.diag(fit['cov_theta_marg'])[:6])
    assert np.all(np.abs(pull) < 4)
    assert 0.001 < fit['pte'] < 0.999


def test_act_only_with_fixed_td_and_the_grid_matches_exact_coefficients():
    import tsz_planck_dust as pd
    bands = _delta_bands()
    order = pd.ACT_BANDS
    bg, tg = np.array([1.2, 1.9]), np.array([12., 25.])
    a, g = pd.coefficient_grid(bands, order, bg, tg, CONST)
    for i, b in enumerate(bg):
        for j, t in enumerate(tg):
            a2, g2 = tsz_planck.coefficients(bands, order, b, t, CONST)
            assert np.allclose(g[i, j], g2, rtol=1e-12) and np.allclose(a, a2)
    y, D = np.array([2., 1.]) * 1e-6, np.array([1., 0.5])
    d0, _, _ = _inject(bands, order, 1.4, 20., y, D)
    fit = pd.nband_fit(d0, _cov(order, 2, d0), bands, order, CONST, np.arange(0.5, 3.0001, 0.02), None, td_fixed=20.)
    assert abs(fit['beta'] - 1.4) < 2e-3 and fit['dof'] == 6 - 4 - 1


@pytest.mark.skipif(not (HAVE_RIMO and os.path.isdir(tsz_sed.PASSBAND_DIR)), reason='bandpasses not on disk')
def test_six_band_fit_with_the_real_bandpasses_recovers_an_injection():
    import tsz_planck_dust as pd
    sed = {'passband_dir': tsz_sed.PASSBAND_DIR, 'passband_convention': 'rj'}
    bands = pd.make_bands(sed, CONST)
    order = pd.SIX_BANDS
    y = np.array([3., 2.5, 2., 1.5, 1., 0.8]) * 1e-6
    D = np.array([1.0, 0.8, 0.6, 0.5, 0.4, 0.3])
    d0, _, _ = _inject(bands, order, 1.8, 13., y, D)
    fit = pd.nband_fit(d0, _cov(order, 6, d0), bands, order, CONST, np.arange(0.5, 3.0001, 0.05),
                       np.arange(6., 40.001, 0.5))
    assert abs(fit['beta'] - 1.8) < 2e-3 and abs(fit['T_d'] - 13.) < 2e-2
    assert np.allclose(fit['y'], y, rtol=1e-3, atol=1e-3 * np.abs(y).max())


##################################################################################
# route P and the aperture-grid folders

def test_route_p_tags_and_common_beam():
    path, unit, tag = tsz_maps.resolve_map({'route': 'P', 'root': '/r', 'freq': 'f545'}, check_exists=False)
    assert (path, unit, tag) == ('/r/planck-pr3-f545.fits', 'uK', 'planck-pr3-f545')
    m = {'route': 'P', 'root': '/r', 'freq': 'f857', 'common_beam': {'root': '/cb', 'target': 'gauss', 'fwhm': 5.0}}
    path, unit, tag = tsz_maps.resolve_map(m, check_exists=False)
    assert tag == 'planck-pr3-f857-cb5-t8400-11400' and path == '/cb/planck-pr3-f857-cb5-t8400-11400.fits'
    spec = tsz_maps.common_beam_spec(m)
    assert spec['beam_in'] == {'kind': 'gauss', 'fwhm': 4.64} and not spec['identity']
    m2 = dict(m, common_beam=dict(m['common_beam'], beam_in={'kind': 'gauss', 'fwhm': 4.5}))
    assert tsz_maps.resolve_map(m2, check_exists=False)[2] == 'planck-pr3-f857-cb5-t8400-11400-bin-gauss4.5'
    assert tsz_maps.map_nu_hz(m) == 857e9
    with pytest.raises(ValueError):
        tsz_maps.resolve_map({'route': 'P', 'root': '/r', 'freq': 'f217'}, check_exists=False)
    with pytest.raises(ValueError):
        tsz_maps.resolve_map({'route': 'P', 'root': '/r', 'freq': 'f353', 'release': 'pr4'}, check_exists=False)


def test_route_p_harmonic_filter_reaches_the_common_beam():
    import make_tsz_common_beam_maps as mtcb
    m = {'route': 'P', 'root': '/r', 'freq': 'f353', 'common_beam': {'root': '/cb', 'target': 'gauss', 'fwhm': 5.0}}
    filt = mtcb.harmonic_filter(tsz_maps.common_beam_spec(m))
    assert np.all(filt['F'] <= 1. + 1e-12)
    assert abs(filt['fwhm_eff_arcmin'] - 5.0) < 0.01
    assert np.allclose(filt['B_in'], mtcb.bd.gaussian_bl(4.94, filt['ell'][-1]))


def test_common_beam_planck_dust_config_plan():
    import make_tsz_common_beam_maps as mtcb
    cfg = mtcb.load_config(os.path.join(CFG, 'common_beam_planck_dust.yaml'))
    tags = [e['out_tag'] for e in mtcb.build_plan(cfg)]
    assert tags == ['planck-pr3-f353-cb5-t8400-11400', 'planck-pr3-f545-cb5-t8400-11400',
                    'planck-pr3-f857-cb5-t8400-11400', 'sf-actplanck-night-f090-srcfree-coadd-cb5-t8400-11400',
                    'sf-actplanck-night-f150-srcfree-coadd-cb5-t8400-11400',
                    'sf-actplanck-night-f220-srcfree-coadd-cb5-t8400-11400', 'nilc-fid-cb5-t8400-11400',
                    'nilc-cib_b1.6_T24.0-cb5-t8400-11400', 'sf-actplanck-night-f090-map-coadd-cb5-t8400-11400',
                    'sf-actplanck-night-f150-map-coadd-cb5-t8400-11400', 'sf-actplanck-night-f220-map-coadd-cb5-t8400-11400']


def test_aperture_grid_tag():
    assert tsz_maps.aperture_grid_tag({'filterType': 'diskring'}) is None
    assert tsz_maps.aperture_grid_tag({'rApMinArcmin': 5., 'rApMaxArcmin': 15., 'nRAp': 6}) == 'r5-15-n6'
    assert tsz_maps.aperture_grid_tag({'rApMinArcmin': 1, 'rApMaxArcmin': 6, 'nRAp': 9}) == 'r1-6-n9'
    for bad in ({'rApMinArcmin': 5.}, {'rApMinArcmin': 5., 'rApMaxArcmin': 15.}, {'rApMinArcmin': 15., 'rApMaxArcmin': 5.,
                                                                                   'nRAp': 6},
                {'rApMinArcmin': 5., 'rApMaxArcmin': 15., 'nRAp': 0}, {'rApMinArcmin': 5., 'rApMaxArcmin': 15., 'nRAp': 2.5}):
        with pytest.raises(ValueError):
            tsz_maps.aperture_grid_tag(bad)
    a = tsz_maps.output_dir('/R', 'diskring', 'm', 'kszmask', 'data', 'full', 'cut')
    b = tsz_maps.output_dir('/R', 'diskring', 'm', 'kszmask', 'data', 'full', 'cut', grid='r5-15-n6')
    assert a == '/R/spec_Y3_diskring/m/kszmask/data/full_cut'
    assert b == '/R/spec_Y3_diskring_r5-15-n6/m/kszmask/data/full_cut'


def test_dry_run_plans_of_the_pilot_and_the_wide_grid_never_share_an_output():
    import make_tsz_stacks_yaml as drv
    pilot = drv.load_config(os.path.join(CFG, 'pilot_diskring_LRG_z1.yaml'))
    p_out = [e['output_file'] for e in drv.build_plan(pilot)]
    root = pilot['output']['root']
    assert p_out == [os.path.join(root, 'spec_Y3_diskring/nilc-fid/kszmask/data/full_no_src_with_cluster_mask/'
                                        'DESIY3_LRG_z1/diskring_filtering.npz')]
    wide = []
    for name in ('planck_dust_LRG', 'planck_dust_BGS', 'planck_dust_random_LRG', 'planck_dust_random_BGS'):
        cfg = drv.load_config(os.path.join(CFG, name + '.yaml'))
        assert tsz_maps.aperture_grid_tag(cfg['stack']) == 'r5-15-n6'
        wide += [e['output_file'] for e in drv.build_plan(cfg)]
    assert len(wide) == len(set(wide)) == 11 * (4 + 1) * 2       # 8 maps and the 3 optional with-sources ones
    assert not set(wide) & set(p_out)
    assert all('/spec_Y3_diskring_r5-15-n6/' in p for p in wide)
    # even the same map tag on the wide grid goes elsewhere than the pilot
    same = dict(pilot, stack=dict(pilot['stack'], rApMinArcmin=5., rApMaxArcmin=15., nRAp=6))
    assert not set(e['output_file'] for e in drv.build_plan(same)) & set(p_out)


##################################################################################
# ThumbStack's diskring (the definition the simulation side reproduces)

def test_thumbstack_diskring_definition():
    from thumbstack import ThumbStack
    ts = object.__new__(ThumbStack)
    ts.resCutoutArcmin, ts.projCutout, ts.cmbHit = 0.25, 'cea', None
    ts.loadAPRadii(np.array(['diskring']), rApMinArcmin=5., rApMaxArcmin=15., nRAp=6)
    assert np.allclose(ts.RApArcmin, [5., 7., 9., 11., 13., 15.])
    stamp = ts.cutoutGeometry()
    assert stamp.shape == (173, 173)            # ceil(2 sqrt(2) 15') = 43' at 0.25'
    opos = stamp.posmap()
    rr = np.hypot(opos[0], opos[1])
    mask = enmap.ones(stamp.shape, stamp.wcs)
    pix_area = opos[1].area() / opos[1].size
    for R in ts.RApArcmin:
        r0 = R * ARCMIN
        const = ts.aperturePhotometryFilter(opos, enmap.ones(stamp.shape, stamp.wcs) * 3.7, mask, None, r0,
                                            r0 * np.sqrt(2.))
        assert abs(const[0]) < 1e-12 * 3.7 * np.pi * r0**2
        tophat = enmap.enmap((rr <= r0).astype(float), stamp.wcs)
        out = ts.aperturePhotometryFilter(opos, tophat, mask, None, r0, r0 * np.sqrt(2.))
        n_disk = np.sum(rr <= r0)
        assert np.isclose(out[0], n_disk * pix_area)                 # map unit x sr
        assert abs(out[0] / (np.pi * r0**2) - 1) < 0.01


##################################################################################
# the fit script end to end on fake stack outputs

def _fake_stack(tmp, tag, cat, maps, radii, profile, cov, n_patch=200):
    """A stack config and its data-minus-random-s1 output in tmp (tsz_stack's file layout)."""
    import json
    cfg = {'stack_tag': tag, 'output': {'root': str(tmp)},
           'paths': {'tsz_root': str(tmp), 'filtering_template': '{tsz_root}/f/{map_tag}/{positions}/{cat_name}.npz',
                     'output_dir': '{tsz_root}/stacks/{stack_tag}'},
           'data': {'filterType': 'diskring', 'mask_tag': 'm', 'field': 'full', 'filter_cut': 'c', 'cat_names': [cat],
                    'positions': ['data', 'random-s1', 'random-s1+s2'],
                    'differences': [['data', 'random-s1'], ['data', 'random-s1+s2']]},
           'maps': [{'tag': t, 'route': 'S', 'unit': 'uK'} for t in maps],
           'selection': {'outlier': ['none'], 'multi_map': ['per_map']}}
    import tsz_stack
    res = tsz_stack.resolve(cfg)
    for (c, a, b, s, lab), out in res['differences'].items():
        os.makedirs(os.path.dirname(out['npz']), exist_ok=True)
        np.savez(out['npz'], profile=profile, cov_jk=cov, cov_boot=cov, RApArcmin=np.asarray(radii, float),
                 map_tags=np.array(maps), filterType=np.array('diskring'), meta=np.array(json.dumps({'n_patch': n_patch})))
    return cfg


@pytest.mark.skipif(not (HAVE_RIMO and os.path.isdir(tsz_sed.PASSBAND_DIR)), reason='bandpasses not on disk')
def test_fit_script_end_to_end_on_fake_stacks(tmp_path):
    import yaml
    import tsz_planck_dust as pd
    with open(os.path.join(CFG, 'planck_dust_fit.yaml')) as f:
        cfg = yaml.safe_load(f)
    cfg['output']['root'] = str(tmp_path)
    cfg['paths'].update(tsz_root=str(tmp_path), figure_copy_root=str(tmp_path / 'copy'))
    cfg['sed'].update(beta_grid={'start': 0.8, 'stop': 2.6, 'step': 0.05}, td_grid={'start': 8., 'stop': 30., 'step': 0.5})
    const = tsz_sed.get_constants('codata')
    bands = pd.make_bands(cfg['sed'], const)
    radii = cfg['cap5']['radii_arcmin']
    n = len(radii)
    y = np.array([4., 3.5, 3., 2.5, 2., 1.6]) * 1e-13         # y x sr
    D = np.array([2., 1.6, 1.3, 1.0, 0.8, 0.6]) * 1e-7         # uK x sr
    d6, _, _ = _inject(bands, pd.SIX_BANDS, 1.6, 15., y, D)
    ym = np.stack([y, 1.25 * y])                                # the y maps: 1 and 1.25 times the injected y
    prof = np.vstack([d6, ym])
    tags = [cfg['cap5']['bands'][b] for b in pd.SIX_BANDS] + list(cfg['cap5']['ymaps'])
    sig = np.concatenate([np.full(n, 0.03 * np.sqrt(np.mean(p**2))) for p in prof])
    cov = np.diag(sig**2)
    st5 = _fake_stack(tmp_path, 'cap5', 'DESIY3_LRG_z1', tags, radii, prof, cov)
    # ACT resolution: the trio with beta 1.6, T_d 15 K, and two y maps equal to the injected y
    r9 = np.linspace(1., 6., 9)
    y9 = np.linspace(1., 3., 9) * 1e-8
    D9 = np.linspace(0.4, 0.1, 9)
    d3, _, _ = _inject({b: bands[b] for b in pd.ACT_BANDS}, pd.ACT_BANDS, 1.6, 15., y9, D9)
    tags9 = [cfg['act']['bands'][b] for b in pd.ACT_BANDS] + list(cfg['act']['ymaps'])
    prof9 = np.vstack([d3, y9, y9])
    sig9 = np.concatenate([np.full(9, 0.03 * np.sqrt(np.mean(p**2))) for p in prof9])
    st9 = _fake_stack(tmp_path, 'act', 'DESIY3_LRG_z1', tags9, r9, prof9, np.diag(sig9**2))
    for name, st in (('s5.yaml', st5), ('s9.yaml', st9)):
        with open(tmp_path / name, 'w') as f:
            yaml.safe_dump(st, f)
    cfg['samples'] = {'LRG_z1': {'cap5_stack': str(tmp_path / 's5.yaml'), 'act_stack': str(tmp_path / 's9.yaml')}}
    cfg['act']['difference'] = ['data', 'random-s1+s2']
    cfg['_path'], cfg['_base'] = 'test', str(tmp_path)
    pd.run(cfg)
    out = tmp_path / 'planck_dust'
    cap = np.load(out / 'cap5_data_LRG_z1.npz')
    assert abs(float(cap['beta']) - 1.6) < 2e-3 and abs(float(cap['T_d_obs']) - 15.) < 2e-2
    assert np.allclose(cap['y_sixband'], y, rtol=1e-3, atol=1e-3 * y.max())
    assert np.allclose(cap['y_maps'][1], 1.25 * y)
    assert cap['cov_joint'].shape == (3 * n, 3 * n) and 'diskring' in str(cap['filter_definition'])
    import csv
    with open(out / 'amplitude_cap5.csv') as f:
        rows = list(csv.DictReader(f))
    s = {r['reference_map']: float(r['s_gls']) for r in rows}
    assert abs(s[cfg['cap5']['ymaps'][0]] - 1.) < 1e-3 and abs(s[cfg['cap5']['ymaps'][1]] - 0.8) < 1e-3
    with open(out / 'act_refit_amplitude.csv') as f:
        act = list(csv.DictReader(f))
    fixed = [r for r in act if r['case'].startswith('fixed best')]
    assert len(fixed) == 2 and all(abs(float(r['s_gls']) - 1.) < 1e-3 for r in fixed)
    with open(out / 'fit_summary.csv') as f:
        summ = {r['variant']: r for r in csv.DictReader(f)}
    assert set(summ) == {'six', 'six_857scaled', 'five_no857', 'act_only', 'act_only_Td20', 'six_r7', 'six_cal_plus',
                         'six_cal_minus', 'six_intensity', 'six_cmb', 'six_cmb_r7'}
    # the explicit-CMB variant: no offset injected, so the same beta / T_d and y; 6 more parameters, 6 fewer dof
    assert int(summ['six_cmb']['dof']) == int(summ['six']['dof']) - 6
    assert abs(float(summ['six_cmb']['beta']) - 1.6) < 2e-3 and summ['six_cmb']['cmb_response'].startswith('1 1 1 1')
    assert summ['six']['cmb_response'] == ''           # the other rows: the new columns empty, their values unchanged
    cap_cmb = np.load(out / 'cap5_data_LRG_z1.npz')
    assert np.allclose(cap_cmb['y_sixband_cmb'], y, rtol=1e-3, atol=1e-3 * y.max())
    assert cap_cmb['cov_y_sixband_cmb_fixed_beta_Td'].shape == (6, 6) and len(cap_cmb['y_sixband_cmb_radii_arcmin']) == 6
    assert np.allclose(cap_cmb['y_sixband_cmb_c_cmb_uK_sr'], 0., atol=1e-6 * np.abs(cap_cmb['band_profiles_uK_sr']).max())
    with open(out / 'cmb_term.csv') as f:
        cmbt = {r['variant']: r for r in csv.DictReader(f)}
    assert set(cmbt) == {'six_cmb', 'six_cmb_r7'} and abs(float(cmbt['six_cmb']['sum_ratio_cmb_over_base']) - 1) < 1e-3
    with open(out / 'y_cap5_LRG_z1.csv') as f:
        yt = list(csv.DictReader(f))
    assert all(abs(float(r['y_six_cmb_over_y_sixband']) - 1.) < 1e-3 for r in yt)
    assert summ['six_r7']['apertures'] == '7 9 11 13 15' and int(summ['six_r7']['dof']) == 6 * 5 - 2 * 5 - 2
    assert summ['six_intensity']['act_passband_convention'] == 'intensity'
    assert summ['six']['act_passband_convention'] == 'rj'
    # a calibration scaling of 545 and 857 together is not degenerate with the dust here: beta and T_d move
    assert summ['six_cal_plus']['beta'] != summ['six']['beta']
    fits_r7 = [r for r in rows if r['fit'] == 'six_r7']
    assert len(fits_r7) == 2 and all(abs(float(r['s_gls']) - s_) < 1e-3 for r, s_ in zip(fits_r7, (1., 0.8)))
    with open(out / 'beam_effects.csv') as f:
        assert len(list(csv.DictReader(f))) == 3 * 3 * 6
    assert (out / 'figures' / 'planck_dust_LRG_z1.png').is_file()
    assert any(p.name == 'planck_dust_LRG_z1.png' for p in (tmp_path / 'copy').rglob('*.png'))


def test_reprojection_validation_end_to_end_on_a_small_band(tmp_path):
    """make_tsz_planck_car.validate on a 4' full-ring band: the patch, large-scale (three rotations) and compact-source
    checks pass for a correct reprojection, and the ACT stand-in is the same sky (sources at known positions)."""
    import make_tsz_planck_car as mpc
    import make_tsz_common_beam_maps as mtcb
    nside, lmax = 256, 767
    rng = np.random.default_rng(2)
    ell = np.arange(lmax + 1)
    cl = 1. / (ell + 20.)**2.5
    m = hp.synfast(cl, nside, lmax=lmax, verbose=False) * 1e3
    srcs = [(20., 5.), (45., -15.), (170., 10.), (200., -25.), (300., 0.)]
    for ra, dec in srcs:
        m += 3000. * _gal_source_map(nside, ra, dec, 0.4)
    alm = hp.map2alm(m, lmax=lmax, iter=3)
    shape, wcs = mtcb.car_band_geometry(4., [-40., 20.])
    omap, alm_eq = mpc.reproject_alm(alm, lmax, shape, wcs, out_dtype=np.float32)
    act = enmap.enmap(np.asarray(omap) + 1e-3 * rng.standard_normal(shape) + 5., wcs)
    act[:15], act[-15:] = 0., 0.            # unobserved edge rows, as the ACT maps outside their footprint
    act_path = str(tmp_path / 'act.fits')
    enmap.write_map(act_path, act)
    val = dict(mpc.DEFAULT_VALIDATE, patches=[[30., -5., 6.], [190., -10., 6.]], smooth_fwhm_arcmin=60.,
               lowres_pix_arcmin=8., act_large_scale_map=act_path, corr_fwhm_arcmin=120., corr_lmax=200, block=15,
               act_sources_map=act_path, n_sources=5, min_abs_b_deg=0., isolation_arcmin=60., match_radius_arcmin=12.,
               stamp_arcmin=60., max_median_offset_arcmin=4.)
    cfg = {'reprojection': {'lmax': lmax}}
    out = mpc.validate({}, cfg, m, alm, alm_eq, omap, val)
    assert out['patches']['pass'], out['patches']
    ls = out['large_scale']
    # the Planck side is smoothed by 120', the ACT stand-in averaged in 1 degree blocks: high, not 1
    assert ls['pass'] and ls['pearson']['G->C (used)'] > 0.8, ls['pearson']
    assert max(abs(ls['pearson']['none']), abs(ls['pearson']['C->G (inverse)'])) < 0.3, ls['pearson']
    src = out['sources']
    assert src['pass'] and src['summary']['n'] == 5 and src['summary']['median_offset_arcmin_strong'] < 4., src['summary']
    found = sorted((round(r['ra']) % 360, round(r['dec'])) for r in src['rows'])
    assert found == sorted((round(ra), round(dec)) for ra, dec in srcs)


##################################################################################
# the reprojection gates on its validation

def _small_reprojection_setup(tmp_path):
    """A tiny nside-32 '353 GHz' file, a 1-degree full-ring CAR band as geometry, and a config writing into tmp."""
    from astropy.io import fits
    import make_tsz_common_beam_maps as mtcb
    nside = 32
    m = hp.synfast(1. / (np.arange(96) + 10.)**2, nside, lmax=95, verbose=False) * 1e-4
    cols = fits.ColDefs([fits.Column(name='I_STOKES', format='E', unit='Kcmb', array=m.astype(np.float32))])
    hdu = fits.BinTableHDU.from_columns(cols)
    for k, v in (('PIXTYPE', 'HEALPIX'), ('ORDERING', 'RING'), ('COORDSYS', 'GALACTIC'), ('NSIDE', nside),
                 ('FIRSTPIX', 0), ('LASTPIX', 12 * nside**2 - 1), ('INDXSCHM', 'IMPLICIT')):
        hdu.header[k] = v
    pdir = tmp_path / 'planck'
    pdir.mkdir()
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(pdir / 'HFI_SkyMap_353_2048_R3.01_full.fits')
    shape, wcs = mtcb.car_band_geometry(60., [-30., 30.])
    geom = str(tmp_path / 'geom.fits')
    enmap.write_map(geom, enmap.zeros(shape, wcs))
    return {'output': {'root': str(tmp_path)}, 'maps_root': '{root}/maps/planck_car',
            'planck': {'dir': str(pdir), 'freqs': ['f353']}, 'geometry': {'from': geom},
            'reprojection': {'lmax': 95, 'nside': nside}, 'validate': {'enabled': True}}


@pytest.mark.skipif(not HAVE_RIMO, reason='RIMO not on disk')
@pytest.mark.parametrize('ok', [True, False])
def test_reprojection_stops_on_a_failed_validation(tmp_path, monkeypatch, ok):
    import json
    import yaml
    import make_tsz_planck_car as mpc
    cfg = _small_reprojection_setup(tmp_path)
    path = tmp_path / 'cfg.yaml'
    with open(path, 'w') as f:
        yaml.safe_dump(cfg, f)
    fake = {'patches': {'pass': True}, 'large_scale': {'pass': True}, 'sources': {'pass': ok}}
    monkeypatch.setattr(mpc, 'validate', lambda *a, **k: fake)
    monkeypatch.setattr(mpc, 'validation_markdown', lambda side: 'md\n')
    rc = mpc.main(['-p', str(path)])
    entry = mpc.build_plan(mpc.load_config(str(path)))[0]
    with open(entry['sidecar']) as f:
        side = json.load(f)
    assert os.path.isfile(entry['out_path'])
    assert side['validation_status'] == ('PASS' if ok else 'FAIL')
    assert rc == (0 if ok else 3)
    assert mpc.can_skip(entry) is ok
    # --skip-existing remakes a map whose sidecar says FAIL (and stops again), skips one that says PASS
    mtime = os.path.getmtime(entry['out_path'])
    rc2 = mpc.main(['-p', str(path), '--skip-existing'])
    assert rc2 == rc
    assert (os.path.getmtime(entry['out_path']) == mtime) is ok


def test_validation_passed_needs_every_check():
    import make_tsz_planck_car as mpc
    assert mpc.validation_passed({'patches': {'pass': True}, 'sources': {'pass': True}})
    assert not mpc.validation_passed({'patches': {'pass': True}, 'large_scale': {'pass': False}})
    assert not mpc.validation_passed({})
    assert not mpc.validation_passed(None)


##################################################################################
# follow-up: covariance inversion, Hartlap, beam effects, response scaling

def test_inverse_via_correlation_reproduces_the_direct_inverse():
    import tsz_planck_dust as pd
    rng = np.random.default_rng(4)
    A = rng.standard_normal((12, 40))
    C = A @ A.T / 40 + 0.5 * np.eye(12)
    assert np.allclose(pd.inverse_via_correlation(C), np.linalg.inv(C), rtol=1e-10, atol=1e-12)
    # badly scaled (bands differing by 1e5): still the inverse
    D = np.diag(np.repeat([1., 1e2, 1e5], 4))
    C2 = D @ C @ D
    assert np.allclose(pd.inverse_via_correlation(C2) @ C2, np.eye(12), atol=1e-8)
    with pytest.raises(ValueError):
        pd.inverse_via_correlation(np.diag([1., 0., 1.]))


def test_hartlap_factor_needs_the_number_of_samples():
    import tsz_planck_dust as pd
    with pytest.raises(ValueError):
        pd.hartlap_factor(None, 36)
    assert np.isclose(pd.hartlap_factor(200, 36), (200 - 36 - 2) / 199)


def test_beam_effects_reproduce_the_review_numbers():
    import tsz_planck_dust as pd
    # the nside-2048 pixel as a Gaussian: sqrt(8 ln 2) x 1.718' / sqrt(12) = 1.168'
    assert abs(pd.PIXWIN_FWHM_NSIDE2048 - 1.168) < 1e-3
    # the Gaussian CAP response: zero for R -> 0, -> 1 (all flux in the disk, none in the ring) for R >> FWHM
    assert abs(pd.cap_point_source(5., np.array([60.]))[0] - 1.) < 1e-12
    rows = pd.beam_effects([5., 7., 9., 11., 13., 15.])
    get = {(r['band'], r['case'][:5], r['R_arcmin']): r['cap_response_change'] for r in rows}
    assert -0.025 < get['f353', 'pixel', 5.] < -0.018                   # about -2% at 5' (review: -2.2%)
    assert 0.045 < get['f857', 'FWHM2', 5.] < 0.055                    # about +5% at 857, core 4.22' (review: up to +5%)
    assert all(abs(r['cap_response_change']) < 0.006 for r in rows if r['R_arcmin'] >= 7.)
    assert all(abs(r['cap_response_change']) < 2e-4 for r in rows if r['R_arcmin'] >= 9.)
    # no change when the true beam is the assumed one
    assert np.isclose(pd.cap_point_source(np.sqrt(25. - 4.94**2 + 4.94**2), np.array([5.]))[0],
                      pd.cap_point_source(5., np.array([5.]))[0])


def test_response_scale_multiplies_a_and_g_and_the_grid_agrees():
    import tsz_planck_dust as pd
    bands = _delta_bands()
    rs = {'f545': 1.01, 'f857': 0.97}
    a0, g0 = tsz_planck.coefficients(bands, pd.SIX_BANDS, 1.6, 15., CONST)
    a1, g1 = tsz_planck.coefficients(bands, pd.SIX_BANDS, 1.6, 15., CONST, response_scale=rs)
    f = np.array([1., 1., 1., 1., 1.01, 0.97])
    assert np.allclose(a1, a0 * f) and np.allclose(g1, g0 * f)
    ag, gg = pd.coefficient_grid(bands, pd.SIX_BANDS, np.array([1.6]), np.array([15.]), CONST, response_scale=rs)
    assert np.allclose(ag, a1) and np.allclose(gg[0, 0], g1)



##################################################################################
# the explicit CMB term

def test_cmb_response_is_one_for_cmb_calibrated_maps():
    import tsz_planck_dust as pd
    r = pd.cmb_response(_delta_bands(), pd.SIX_BANDS, CONST)
    assert np.allclose(r, 1.)


@pytest.mark.skipif(not (HAVE_RIMO and os.path.isdir(tsz_sed.PASSBAND_DIR)), reason='bandpasses not on disk')
def test_cmb_response_of_the_real_bands():
    import tsz_planck_dust as pd
    bands = pd.make_bands({'passband_dir': tsz_sed.PASSBAND_DIR, 'passband_convention': 'rj'}, CONST)
    r = pd.cmb_response(bands, pd.SIX_BANDS, CONST)
    assert np.allclose(r[:4], 1., atol=1e-12)                      # ACT (CMB calibrated) and 353 GHz (K_CMB)
    assert np.allclose(r[4:], [bands['f545']['scale'], bands['f857']['scale']])   # UC_RIMO / UC_published
    assert abs(r[4] - 1.00088) < 2e-5 and abs(r[5] - 0.98890) < 2e-5


def _inject_cmb(bands, order, beta, td, y, D, c):
    import tsz_planck_dust as pd
    a, g = tsz_planck.coefficients(bands, order, beta, td, CONST)
    r = pd.cmb_response(bands, order, CONST)
    n = len(y)
    return (pd.design(a, g, n, r) @ np.concatenate([y, D, c])).reshape(len(order), n)


def test_six_cmb_recovers_an_injected_blackbody_offset():
    import tsz_planck_dust as pd
    order, bands = pd.SIX_BANDS, _delta_bands()
    y = np.array([3., 2.5, 2., 1.5, 1., 0.8]) * 1e-6
    D = np.array([1.0, 0.8, 0.6, 0.5, 0.4, 0.3])
    c = np.array([-0.3, -0.5, 0.2, 0.4, -0.1, 0.6])               # uK x sr, of the order of the 90 GHz signal
    d = _inject_cmb(bands, order, 1.6, 15., y, D, c)
    d0, _, _ = _inject(bands, order, 1.6, 15., y, D)
    C = _cov(order, 6, d0)
    fit = pd.nband_fit(d, C, bands, order, CONST, np.arange(0.5, 3.0001, 0.05), np.arange(6., 40.001, 0.5), cmb=True)
    assert abs(fit['beta'] - 1.6) < 2e-3 and abs(fit['T_d'] - 15.) < 2e-2
    assert np.allclose(fit['y'], y, rtol=1e-3, atol=1e-3 * y.max())
    assert np.allclose(fit['D'], D, rtol=1e-3) and np.allclose(fit['c'], c, rtol=1e-3, atol=1e-4)
    assert fit['dof'] == 36 - 18 - 2 and fit['chi2'] < 1e-4 and fit['cov_theta_marg'].shape == (18, 18)
    # the fit without the term is biased by the offset (and fits badly)
    plain = pd.nband_fit(d, C, bands, order, CONST, np.arange(0.5, 3.0001, 0.05), np.arange(6., 40.001, 0.5))
    assert plain['chi2'] > 10. and not np.allclose(plain['y'], y, rtol=0.05)


def _noisy(seed):
    import tsz_planck_dust as pd
    order, bands = pd.SIX_BANDS, _delta_bands()
    y = np.array([3., 2.5, 2., 1.5, 1., 0.8]) * 1e-6
    D = np.array([1.0, 0.8, 0.6, 0.5, 0.4, 0.3])
    d0, _, _ = _inject(bands, order, 1.7, 18., y, D)
    C = _cov(order, 6, d0, frac=0.02)
    d = d0 + (np.linalg.cholesky(C) @ np.random.default_rng(seed).standard_normal(36)).reshape(6, 6)
    return order, bands, d, C


def test_six_cmb_agrees_with_six_without_an_offset():
    """In the valley of the true spectrum (beta 1.0-2.4, T_d 12-30 K) the two fits agree: the shift of y is within
    the nested-difference error (diagonal of C_cmb - C_six, Fisher) and c is consistent with zero (marginal error)."""
    import tsz_planck_dust as pd
    order, bands, d, C = _noisy(7)
    grids = (np.arange(1.0, 2.4001, 0.05), np.arange(12., 30.001, 0.5))
    f6 = pd.nband_fit(d, C, bands, order, CONST, *grids)
    fc = pd.nband_fit(d, C, bands, order, CONST, *grids, cmb=True)
    dvar = np.diag(fc['cov_theta_marg'])[:6] - np.diag(f6['cov_theta_marg'])[:6]
    assert np.all(dvar > 0)
    assert np.all(np.abs(fc['y'] - f6['y']) < 3. * np.sqrt(dvar))
    # c against its Fisher-marginal error: at fixed (beta, T_d) it is ten times smaller, because c trades off with the
    # dust spectrum (here beta's error grows from 0.06 to 0.6 with the term)
    assert np.all(np.abs(fc['c']) < 3. * np.sqrt(np.diag(fc['cov_theta_marg'])[12:18]))
    assert fc['beta_err_fisher'] > 3. * f6['beta_err_fisher']
    assert fc['chi2'] <= f6['chi2'] + 1e-9                         # nested: more freedom, never a worse fit


def test_six_cmb_has_a_second_valley():
    """Pinned behaviour, reported: with the free blackbody term a cold, steep dust spectrum plus a large CMB term
    also fits the six bands (noise-free: chi2 about 5 at beta 3, T_d 9.9 K for data made at beta 1.7, T_d 18 K); on
    this noise realisation it is the deeper minimum, so a wide grid finds it. cmb_term reports the CMB fit's chi2 at
    the base fit's (beta, T_d) to show it."""
    import tsz_planck_dust as pd
    order, bands, d, C = _noisy(7)
    fc = pd.nband_fit(d, C, bands, order, CONST, np.arange(0.5, 3.0001, 0.05), np.arange(6., 40.001, 0.5), cmb=True)
    assert fc['beta'] > 2.5 and fc['T_d'] < 12.
    assert pd._grid_chi2(fc, 1.7, 18.) > fc['chi2'] + 3.


def test_existing_fit_unchanged_by_the_cmb_option():
    """cmb=False (the default) reproduces the fit exactly as before the option existed: the design matrix and the GLS
    are the old ones (y, D only), checked against a direct GLS at the fitted (beta, T_d)."""
    import tsz_planck_dust as pd
    order, bands = pd.SIX_BANDS, _delta_bands()
    y = np.array([3., 2.5, 2., 1.5, 1., 0.8]) * 1e-6
    D = np.array([1.0, 0.8, 0.6, 0.5, 0.4, 0.3])
    d0, _, _ = _inject(bands, order, 1.7, 18., y, D)
    C = _cov(order, 6, d0, frac=0.02)
    d = d0 + (np.linalg.cholesky(C) @ np.random.default_rng(3).standard_normal(36)).reshape(6, 6)
    f = pd.nband_fit(d, C, bands, order, CONST, np.arange(0.5, 3.0001, 0.05), np.arange(6., 40.001, 0.5), hartlap=0.8)
    a, g = tsz_planck.coefficients(bands, order, f['beta'], f['T_d'], CONST)
    eye = np.eye(6)
    A = np.vstack([np.hstack([a[b] * eye, g[b] * eye]) for b in range(6)])
    W = 0.8 * np.linalg.inv(C)
    th = np.linalg.solve(A.T @ W @ A, A.T @ W @ d.ravel())
    assert np.allclose(f['y'], th[:6]) and np.allclose(f['D'], th[6:]) and f['c'] is None and f['r_cmb'] is None
    assert f['dof'] == 36 - 12 - 2 and f['cov_theta_marg'].shape == (12, 12)


def test_refined_fit_on_the_grid_bound_is_flagged(monkeypatch):
    """A refined (beta, T_d) that lands on a bound of the grid sets at_edge, as a grid minimum on the edge does (the
    real six_cmb fits of LRG bin 2 and BGS end at T_d = 60 K from an interior grid node): the refinement is replaced
    by one that returns the T_d bound."""
    import types
    import tsz_planck_dust as pd
    order, bands = pd.SIX_BANDS, _delta_bands()
    y = np.array([3., 2.5, 2., 1.5, 1., 0.8]) * 1e-6
    D = np.array([1.0, 0.8, 0.6, 0.5, 0.4, 0.3])
    d0, _, _ = _inject(bands, order, 1.7, 18., y, D)
    C = _cov(order, 6, d0)
    grids = (np.arange(0.5, 3.0001, 0.05), np.arange(6., 40.001, 0.5))
    assert not pd.nband_fit(d0, C, bands, order, CONST, *grids)['at_edge']
    monkeypatch.setattr(pd.optimize, 'minimize', lambda f, x0, **kw: types.SimpleNamespace(x=[x0[0], 40.], fun=-1.))
    fit = pd.nband_fit(d0, C, bands, order, CONST, *grids)
    assert fit['T_d'] == 40. and fit['at_edge']
