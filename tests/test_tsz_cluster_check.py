"""Tests of the cluster known-answer test of the tSZ amplitude ("Unit I"): the catalogue conversion
(desi/spec_Y3/make_tsz_cluster_catalog.py), the model chain (tsz_cluster_model.py) and the comparison
(tsz_cluster_check.py). Synthetic inputs only, except the published numbers quoted below.

Known answers:
- Arnaud et al. 2010 (arXiv:0910.1234): I(1) = 0.6145, I(5) = 1.1037 (eq. 24), J(1) = 0.7398 (eq. 27),
  Y500 = 2.925e-5 h(z)^{2/3} [M500 / 3e14]^{5/3} Mpc^2 (eq. 16);
- Hilton et al. 2021 (arXiv:2009.11043) eq. (5): 10^A0 = 4.95e-5 at M_pivot = 3e14 Msun, "equivalent to
  the [A10] scaling relation", so the projected A10 central y at the pivot is 4.95e-5 E(z)^2;
- a Gaussian through the beam and the filter: dsigma_lensing.gaussian_lensing_bin_profile;
- the DESI converter's placeholder columns: the first row of the kSZ catalogue
  LRG_catalogues_zeroV/DESIY3_LRG_z1/catalog_full_no_src_with_cluster_mask.txt (z = 0.4000002425859749966,
  vR = -137.6554581260446355 km/s), copied below.
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import json
import os
import sys

import numpy as np
import pytest
from scipy import integrate

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3', 'checks'))

import tsz_cluster_model as tcm  # noqa: E402
import tsz_cluster_check as tcc  # noqa: E402
import tsz_beam_day_night as bc  # noqa: E402

ARCMIN = np.pi / 180. / 60.


@pytest.fixture(scope='module')
def cosmo():
    return tcm.make_cosmology()


##################################################################################
# Catalogue conversion

DESI_ROW0 = {'z': 4.000002425859749966e-01, 'vR': -1.376554581260446355e+02,
             18: 2.595998851395220947e+11, 19: 1.0, 20: 2.000000001742133984e+13,
             21: 1.871139352986030155e-10, 22: 2.340475857563921459e-07, 23: 2.120627347315505085e-13}


def test_converter_columns_reproduce_the_desi_converter():
    pytest.importorskip('universe')
    import make_tsz_cluster_catalog as mtc
    rows = mtc.converter_columns([10.], [-5.], [DESI_ROW0['z']], vr=[DESI_ROW0['vR']])
    for col in range(18, 24):
        np.testing.assert_allclose(rows[0, col], DESI_ROW0[col], rtol=1e-12)
    assert rows[0, 0] == 10. and rows[0, 1] == -5. and rows[0, 15] == DESI_ROW0['vR']
    assert np.all(rows[0, 3:15] == 0) and np.all(rows[0, 16:18] == 0)
    zero_v = mtc.converter_columns([10.], [-5.], [0.3])
    assert zero_v[0, 15] == 0. and zero_v[0, 22] == 0. and not np.signbit(zero_v[0, 22])


def _toy_fits(path, n=21, seed=3):
    from astropy.io import fits
    rng = np.random.default_rng(seed)
    cols = {'name': np.array([f'ACT-CL J{i:04d}.0+0000' for i in range(n)]),
            'RADeg': rng.uniform(0, 360, n), 'decDeg': rng.uniform(-60, 20, n),
            'SNR': rng.uniform(4, 20, n), 'fixed_SNR': rng.uniform(4, 20, n),
            'y_c': rng.uniform(0.2, 5, n), 'err_y_c': np.full(n, 0.1), 'fixed_y_c': rng.uniform(0.2, 5, n),
            'fixed_err_y_c': np.full(n, 0.1), 'redshift': rng.uniform(0.1, 1.2, n), 'redshiftErr': np.zeros(n),
            'redshiftType': np.array(['spec'] * n), 'M500c': rng.uniform(1, 10, n), 'M500c_errPlus': np.ones(n),
            'M500c_errMinus': np.ones(n), 'M500cUncorr': rng.uniform(1, 10, n), 'M500cUncorr_errPlus': np.ones(n),
            'M500cUncorr_errMinus': np.ones(n), 'M500cCal': rng.uniform(1, 10, n), 'M200m': rng.uniform(1, 10, n)}
    hdu = fits.BinTableHDU.from_columns([fits.Column(name=k, format='20A' if v.dtype.kind == 'U' else 'D', array=v)
                                         for k, v in cols.items()])
    hdu.writeto(path)
    return cols


def test_catalogue_rows_sidecar_and_selections(tmp_path):
    pytest.importorskip('universe')
    import make_tsz_cluster_catalog as mtc
    import tsz_selections
    cols = _toy_fits(tmp_path / 'toy.fits')
    root = tmp_path / 'out'
    cfg = {'output': {'root': str(root)}, 'source': {'fits': str(tmp_path / 'toy.fits')},
           'data': {'cat_name': 'TOYCL', 'field': 'full', 'filter_cut': 'actdr5', 'cat_dir': str(root / 'cats') + '/',
                    'cat_fn': 'catalog_{field}_{filter_cut}.txt'},
           'selections': [{'name': 'snr-gt7', 'snr_column': 'SNR', 'snr_min': 7},
                          {'name': 'lo', 'snr_column': 'SNR', 'snr_min': 7, 'split': {'column': 'M500cUncorr', 'half': 'lo'}},
                          {'name': 'hi', 'snr_column': 'SNR', 'snr_min': 7, 'split': {'column': 'M500cUncorr', 'half': 'hi'}}]}
    summary = mtc.run(cfg, str(tmp_path / 'cfg.yaml'))
    p = mtc.paths(cfg)
    cat = np.loadtxt(p['catalogue'])
    assert cat.shape == (21, 24)
    np.testing.assert_array_equal(cat[:, 0], cols['RADeg'])
    np.testing.assert_array_equal(cat[:, 1], cols['decDeg'])
    np.testing.assert_array_equal(cat[:, 2], cols['redshift'])
    assert np.all(cat[:, 15] == 0.)
    side = mtc.read_sidecar(p['sidecar'])
    assert list(side['name']) == list(cols['name'])
    np.testing.assert_array_equal(side['M500cUncorr'], cols['M500cUncorr'])
    gt7 = cols['SNR'] > 7
    med = np.median(cols['M500cUncorr'][gt7])
    keeps = {}
    for name, expected in (('snr-gt7', gt7), ('lo', gt7 & (cols['M500cUncorr'] <= med)),
                           ('hi', gt7 & (cols['M500cUncorr'] > med))):
        path = tsz_selections.selection_path(str(root), 'data', 'full', 'actdr5', 'TOYCL', name)
        keep, meta, _ = tsz_selections.load_selection(path, catalogue_file=p['catalogue'], n_obj=21)
        np.testing.assert_array_equal(keep, expected)
        assert summary[name] == int(expected.sum()) and meta['n_keep'] == int(expected.sum())
        keeps[name] = keep
    assert not np.any(keeps['lo'] & keeps['hi']) and np.array_equal(keeps['lo'] | keeps['hi'], keeps['snr-gt7'])
    with open(p['meta']) as f:
        assert json.load(f)['n_rows'] == 21
    # a second run keeps the catalogue (same source); another source file is refused
    mtime = os.path.getmtime(p['catalogue'])
    mtc.run(cfg, str(tmp_path / 'cfg.yaml'))
    assert os.path.getmtime(p['catalogue']) == mtime
    _toy_fits(tmp_path / 'other.fits', seed=4)
    with pytest.raises(ValueError, match='another source'):
        mtc.run(dict(cfg, source={'fits': str(tmp_path / 'other.fits')}), str(tmp_path / 'cfg.yaml'))


##################################################################################
# Model chain

def test_gnfw_integrals_match_arnaud2010():
    I = lambda x: integrate.quad(lambda u: 3 * tcm.gnfw(u) * u**2, 0, x, limit=200)[0]  # noqa: E731
    i1, i5 = I(1.), I(5.)
    j1 = i5 - integrate.quad(lambda u: 3 * tcm.gnfw(u) * np.sqrt(u**2 - 1) * u, 1, 5, limit=200)[0]
    # the paper rounds the parameters of eq. (12); 0.1% is the agreement found
    assert abs(i1 / 0.6145 - 1) < 1e-3 and abs(i5 / 1.1037 - 1) < 1e-3 and abs(j1 / 0.7398 - 1) < 1e-3


@pytest.mark.parametrize('b', [1e-6, 0.01, 0.3, 1., 3., 4.9])
def test_los_integral_against_quad(b):
    L = np.sqrt(25. - b * b)
    for ratio in (None, 2.7):
        f = (lambda x: tcm.gnfw(x)) if ratio is None else (lambda x: tcm.gnfw(x) * ratio**(tcm.ALPHA_P + tcm.alpha_p_prime(x)))
        q = 2 * integrate.quad(lambda l: f(np.sqrt(l * l + b * b)), 0, L, limit=400, points=[1e-3, 1e-2, 0.1, 1])[0]
        assert abs(tcm.los_integral(np.array([b]), 5., ratio)[0] / q - 1) < 1e-8
    assert tcm.los_integral(np.array([5.0, 6.0]), 5.)[0] == 0.


def test_projection_integrates_to_the_analytic_y(cosmo):
    """At the pivot mass the alpha_P terms vanish: the cylinder integrals of the projected profile are
    Y500 I(5) (to 5 R500, the whole truncated sphere) and Y500 J(1) (to R500)."""
    z, m = 0.3, 3.e14
    hq = tcm.halo_quantities(m, z, cosmo)
    th = np.linspace(0., 5. * hq['theta500_arcmin'][()], 200001)
    y = tcm.y_profiles(th, [m], [z], cosmo, amplitude='upp', trunc=5.)['y'][0]
    da2 = (ARCMIN * hq['DA_mpc'][()])**2
    y500 = tcm.y500_mpc2(m, z, cosmo)
    i5 = integrate.quad(lambda u: 3 * tcm.gnfw(u) * u**2, 0, 5., limit=200)[0]
    ycyl5 = np.trapz(y * 2 * np.pi * th, th) * da2
    inner = th <= hq['theta500_arcmin']
    ycyl1 = np.trapz(y[inner] * 2 * np.pi * th[inner], th[inner]) * da2
    assert abs(ycyl5 / (y500 * i5) - 1) < 2e-3
    assert abs(ycyl5 / (y500 * 1.1037) - 1) < 3e-3 and abs(ycyl1 / (y500 * 0.7398) - 1) < 3e-3
    # A10 eq. (16): the numerical form of the same Y500
    assert abs(y500 / (2.925e-5 * hq['E']**(2. / 3.)) - 1) < 1e-3


@pytest.mark.parametrize('z', [0.05, 0.5, 1.2])
def test_central_y_at_the_pivot_is_hilton_eq5(cosmo, z):
    ez2 = cosmo.efunc(z)**2
    upp = tcm.y_profiles([0.], [3.e14], [z], cosmo, 'upp', trunc=100.)['y0'][0]
    eq5 = tcm.y_profiles([0.], [3.e14], [z], cosmo, 'hilton_eq5', trunc=100.)['y0'][0]
    assert abs(upp / (4.95e-5 * ez2) - 1) < 1e-3
    assert abs(eq5 / (4.95e-5 * ez2) - 1) < 1e-12
    eq5_m = tcm.y_profiles([0.], [8.e14], [z], cosmo, 'hilton_eq5', trunc=100.)['y0'][0]
    assert abs(eq5_m / (4.95e-5 * ez2 * (8. / 3.)**1.08) - 1) < 1e-12


def test_f_rel_size(cosmo):
    """H21: 'approximately 3% for the median mass' (median M500c of the catalogue 2.4e14 Msun, z 0.52)."""
    m = np.array([1e14, 2.4e14, 1e15])
    fr = tcm.f_rel(m, cosmo.efunc(0.52))
    assert np.all(np.diff(fr) < 0) and np.all(fr < 1)
    assert 0.95 < fr[1] < 0.99


def test_pixel_window_matches_the_beam_check():
    ell = np.arange(0., 60001., 10.)
    np.testing.assert_allclose(tcm.pixel_window_iso(ell, 1), bc.pixel_window()[::10][:len(ell)], rtol=0, atol=1e-14)


@pytest.fixture(scope='module')
def response():
    return tcm.StampResponse(beam_fwhm=1.6, window='none')


@pytest.mark.parametrize('s', [0.6, 1.5])
def test_gaussian_through_beam_and_filter(response, s):
    """A unit-flux Gaussian of width s, convolved with the 1.6' beam: the stamp-sampled Gaussian of
    width sqrt(s^2 + sigma_b^2) (1e-3), and gaussian_lensing_bin_profile within the stamp's
    pixelisation (as test_tsz_driver.py)."""
    sb = 1.6 / np.sqrt(8 * np.log(2))
    st = np.sqrt(s**2 + sb**2)
    g = np.exp(-response.theta**2 / (2 * s * s)) / (2 * np.pi * s * s)
    out = response(g)
    assert np.max(np.abs(out / bc.sampled(st) - 1)) < 1e-3
    exact = bc.gaussian_exact(st * np.sqrt(8 * np.log(2)))
    tol = np.array([0.10, 0.08, 0.05, 0.03] + [0.02] * 5)
    assert np.all(np.abs(out / exact - 1) < tol)


def test_windows_lower_the_inner_bins_only():
    g = np.exp(-np.arange(0., 12.005, 0.01)**2 / 2.) / (2 * np.pi)
    base = tcm.StampResponse(1.6, 'none')(g)
    for w in ('pixwin', 'interp'):
        r = tcm.StampResponse(1.6, w)(g) / base
        assert np.all(r < 1) and np.all(np.diff(r) > 0) and r[-1] > 0.99


##################################################################################
# Comparison

def test_fit_amplitude_recovers_a_known_amplitude(cosmo):
    rng = np.random.default_rng(7)
    n, a_true = 600, 0.83
    m500 = 10**rng.uniform(14.2, 15., n)
    z = rng.uniform(0.1, 1., n)
    resp = tcm.StampResponse(1.6, 'none')
    model = resp(tcm.y_profiles(resp.theta, m500, z, cosmo, 'upp', 5.)['y'])
    noise = 2e-6 * rng.standard_normal((n, 9)) @ np.linalg.cholesky(0.5 * np.eye(9) + 0.5).T
    data = a_true * model + noise
    st = tcc.stack_with_model(data, model, 2000, 11)
    for bins in (np.ones(9, bool), resp.R0 >= 2.875):
        fit = tcc.fit_amplitude(st['d_boot'], st['m_boot'], st['d'], st['m'], bins)
        assert abs(fit['A'] - a_true) < 4 * fit['A_err']
        assert 0 < fit['A_err'] < 0.05 and fit['pte'] > 1e-3


def test_check_end_to_end(tmp_path, cosmo):
    """tsz_cluster_check.run on synthetic files: filtering = 1.1 x the primary model + noise."""
    pytest.importorskip('universe')
    import make_tsz_cluster_catalog as mtc
    import tsz_selections
    import yaml
    rng = np.random.default_rng(5)
    n = 80
    _toy_fits(tmp_path / 'toy.fits', n=n)
    root = tmp_path / 'out'
    ccfg = {'output': {'root': str(root)}, 'source': {'fits': str(tmp_path / 'toy.fits')},
            'data': {'cat_name': 'TOYCL', 'field': 'full', 'filter_cut': 'actdr5', 'cat_dir': str(root / 'cats') + '/',
                     'cat_fn': 'catalog_{field}_{filter_cut}.txt'},
            'selections': [{'name': 'all', 'snr_column': 'SNR', 'snr_min': 0}]}
    mtc.run(ccfg, 'x')
    p = mtc.paths(ccfg)
    mcfg = {'cosmology': {'H0': 70., 'Om0': 0.3}, 'masses': ['M500cUncorr'], 'amplitudes': ['upp', 'hilton_eq5'],
            'truncations': [5.], 'windows': ['none'], 'beam_fwhm': 1.6,
            'grid': {'theta_max': 12., 'dtheta': 0.01, 'ell_max': 60000., 'dell': 10., 'n_nodes': 128}}
    model_path = root / 'cluster_check' / 'model.npz'
    tcm.run({'output': {'root': str(root), 'path': str(model_path)}, 'catalogue': {'sidecar': p['sidecar']},
             'model': mcfg}, 'x')
    with np.load(model_path) as f:
        mod = f['profiles'][0, 0, 0, 0] * f['f_rel'][0][:, None]
    filt = 1.1 * mod + 1e-7 * rng.standard_normal(mod.shape)
    filt[0] = 1.e3      # the cluster that fails the point-source test is not used
    out_dir = root / 'spec_Y3_DSigma_lensing' / 'toymap' / 'toymask' / 'data' / 'full_actdr5' / 'TOYCL'
    out_dir.mkdir(parents=True)
    st = os.stat(p['catalogue'])
    meta = {'catalogue_file': p['catalogue'], 'catalogue_size': st.st_size, 'catalogue_mtime': st.st_mtime, 'n_obj': n}
    fmask = np.zeros((n, 9), np.float32)
    fmask[0, -1] = 3.   # one cluster fails the point-source test
    filt[1] = 0.        # one row ThumbStack did not filter (all zeros) is left out
    np.savez(out_dir / 'DSigma_lensing_filtering.npz', filtmap=filt, filtmask=fmask, RApArcmin=bc.R0,
             RApEdgesArcmin=bc.EDGES, filtarea=np.ones(9), meta=np.array(json.dumps(meta)))
    cfg = {'output': {'root': str(root), 'dir': str(root / 'cluster_check'), 'figure_copy_dir': str(tmp_path / 'figs/{ym}/{md}')},
           'inputs': {'catalogue': p['catalogue'], 'sidecar': p['sidecar'], 'model': str(model_path),
                      'filtering_template': '{tsz_root}/spec_Y3_DSigma_lensing/{map_tag}/{mask_tag}/data/full_actdr5/TOYCL/DSigma_lensing_filtering.npz',
                      'selection_template': '{tsz_root}/selections/data/full_actdr5/TOYCL/{sel}.npz'},
           'runs': [{'map_tag': 'toymap', 'mask_tag': 'toymask'}], 'selections': ['all'], 'min_clusters': 30,
           'primary': {'mass': 'M500cUncorr', 'amplitude': 'upp', 'truncation': 5., 'window': 'none', 'f_rel': True},
           'variants': [{'amplitude': 'hilton_eq5'}], 'fit_ranges': {'all': 0., 'outer': 2.875},
           'errors': {'n_boot': 500, 'seed': 1}}
    import datetime
    res = tcc.run(yaml.safe_load(yaml.safe_dump(cfg)), today=datetime.date(2000, 1, 2))
    prim = [r for r in res['rows'] if r['primary']][0]
    assert prim['n_clusters'] == n - 2
    assert abs(prim['A_all'] - 1.1) < 0.01 and abs(prim['A_outer'] - 1.1) < 0.01
    assert abs(prim['R_all'] - 1.1) < 0.01 and prim['R_err_all'] > 0
    assert 'on 2000-01-02' in (root / 'cluster_check' / 'cluster_check.md').read_text()
    assert (tmp_path / 'figs' / '2000-01' / '01-02' / 'tsz_cluster_check.png').is_file()
    # filtering made with other bin edges is refused
    fpath = out_dir / 'DSigma_lensing_filtering.npz'
    with np.load(fpath) as f:
        arrs = {k: f[k] for k in f.files}
    np.savez(fpath, **dict(arrs, RApEdgesArcmin=arrs['RApEdgesArcmin'] * 1.01))
    with pytest.raises(ValueError, match='bin edges'):
        tcc.run(yaml.safe_load(yaml.safe_dump(cfg)))
    np.savez(fpath, **arrs)
    for f in ('cluster_check_summary.csv', 'cluster_check.md', 'cluster_check_profiles.npz', 'cluster_check.png',
              'cluster_check.pdf'):
        assert (root / 'cluster_check' / f).is_file()
    copies = list((tmp_path / 'figs').rglob('tsz_cluster_check.png'))
    assert len(copies) == 1
    # a selection made on another catalogue is refused
    sel = tsz_selections.selection_path(str(root), 'data', 'full', 'actdr5', 'TOYCL', 'all')
    with np.load(sel) as f:
        keep, smeta = f['keep'], json.loads(str(f['meta']))
    smeta['catalogue_size'] += 1
    np.savez(sel, keep=keep, meta=np.array(json.dumps(smeta)))
    with pytest.raises(ValueError):
        tcc.run(yaml.safe_load(yaml.safe_dump(cfg)))


def test_interp_window_reproduces_the_driver(tmp_path, monkeypatch):
    """24 Gaussians (2' FWHM) sampled at the pixel centres of a 0.5' CAR map, at random sub-pixel
    positions, filtered by make_tsz_stacks_yaml.py: the mean equals StampResponse(window='interp') to
    0.5% in every bin (found: 0.1%), while 'none' is 8% high in the first bin (ThumbStack's bilinear
    interpolation onto the stamp is a tent kernel on average)."""
    pytest.importorskip('thumbstack')
    pytest.importorskip('sharedmem')
    import copy
    import make_tsz_stacks_yaml as drv
    import tsz_maps
    from pixell import enmap
    rng = np.random.default_rng(2)
    ra = ((np.arange(6) - 2.5) * 0.5 + rng.uniform(-0.01, 0.01, (4, 6))).ravel()
    dec = ((np.arange(4)[:, None] - 1.5) * 0.5 + rng.uniform(-0.01, 0.01, (4, 6))).ravel()
    shape, wcs = enmap.geometry(pos=np.array([[-1.4, -2.0], [1.4, 2.0]]) * np.pi / 180, res=0.5 * ARCMIN, proj='car')
    pos = enmap.posmap(shape, wcs)
    s = 2.0 / np.sqrt(8 * np.log(2))
    gauss = lambda r: np.exp(-r**2 / (2 * s * s)) / (2 * np.pi * s * s)  # noqa: E731
    m = np.zeros(shape)
    for a, b in zip(ra, dec):
        m += gauss(np.hypot((pos[1] - a * np.pi / 180) * np.cos(b * np.pi / 180), pos[0] - b * np.pi / 180) / ARCMIN)
    enmap.write_map(str(tmp_path / 'mask.fits'), enmap.ones(shape, wcs))
    enmap.write_map(str(tmp_path / 'g.fits'), enmap.ndmap(m, wcs), extra={'BUNIT': 'Compton-y'})
    (tmp_path / 'cats' / 'TOY').mkdir(parents=True)
    cat = np.zeros((len(ra), 24))
    cat[:, 0], cat[:, 1], cat[:, 2] = ra, dec, 0.5
    np.savetxt(tmp_path / 'cats' / 'TOY' / 'catalog_full_cut.txt', cat)
    root = tmp_path / 'out'
    cfg = {'output': {'root': str(root), 'workdir': str(root / 'cwd')}, 'stack': {'filterType': 'DSigma_lensing', 'nproc': 1},
           'mask': {'path': str(tmp_path / 'mask.fits'), 'tag': 'ones'},
           'data': {'cat_type': 'LRG', 'field': 'full', 'filter_cut': 'cut', 'cat_names': ['TOY'],
                    'cat_dir': str(tmp_path / 'cats') + '/', 'cat_fn': 'catalog_{field}_{filter_cut}.txt',
                    'fig_dir': str(root / 'figs') + '/'},
           'positions': {'type': 'data'}, 'maps': [{'path': str(tmp_path / 'g.fits'), 'tag': 'g', 'unit': 'y'}]}
    monkeypatch.chdir(tmp_path)
    assert drv.run(drv.check_config(copy.deepcopy(cfg)), nproc=1) == 0
    out = tsz_maps.output_dir(str(root), 'DSigma_lensing', 'g', 'ones', 'data', 'full', 'cut')
    with np.load(tsz_maps.filtering_path(out, 'TOY', 'DSigma_lensing')) as f:
        mean = f['filtmap'].mean(axis=0)
    g = gauss(np.arange(0., 12.005, 0.01))
    assert np.all(np.abs(mean / tcm.StampResponse(None, 'interp')(g) - 1) < 5e-3)
    assert mean[0] / tcm.StampResponse(None, 'none')(g)[0] < 0.95


def test_centre_values_and_chance_rate(tmp_path):
    """A scaled int8 CAR flag map (BZERO = -128, as the DR6.02 NILC masks) read at given positions,
    and its chance rate inside a footprint."""
    from astropy.io import fits
    ny, nx = 40, 80
    h = fits.Header()
    h.update(CTYPE1='RA---CAR', CTYPE2='DEC--CAR', CDELT1=-0.5, CDELT2=0.5, CRPIX1=41., CRPIX2=21., CRVAL1=0., CRVAL2=0.)
    flag = np.zeros((ny, nx), np.int16)
    flag[20, 40] = 1                      # RA 0, Dec 0
    flag[:, :20] = 1                      # a quarter of the map
    raw = (flag + 128).astype(np.uint8)   # stored as unsigned with BZERO = -128
    hdu = fits.PrimaryHDU(raw, header=h)
    hdu.header['BZERO'], hdu.header['BSCALE'] = -128, 1
    hdu.writeto(tmp_path / 'flag.fits')
    fp = np.ones((ny, nx), np.float32)
    fits.PrimaryHDU(fp, header=h).writeto(tmp_path / 'fp.fits')
    v = tcc.centre_values(str(tmp_path / 'flag.fits'), np.array([0., 1.0, 0.]), np.array([0., 0., 30.]))
    assert v[0] == 1. and v[1] == 0. and np.isnan(v[2])
    rate, n = tcc.chance_rate(str(tmp_path / 'flag.fits'), str(tmp_path / 'fp.fits'), n=4000, seed=1)
    assert n == 4000 and abs(rate - (flag > 0).mean()) < 0.03


def _driver_gaussians(tmp_path, monkeypatch, dec0, fwhm=2.0):
    """24 Gaussians painted (great-circle distance) at the pixel centres of a 0.5' CAR map around
    dec0, at random sub-pixel positions, filtered by make_tsz_stacks_yaml.py; returns the mean
    filtmap and the input profile on StampResponse's grid."""
    import copy
    import make_tsz_stacks_yaml as drv
    import tsz_maps
    from pixell import enmap
    rng = np.random.default_rng(2)
    dra = 0.5 / np.cos(np.radians(dec0))
    ra = ((np.arange(6) - 2.5) * dra + rng.uniform(-0.01, 0.01, (4, 6))).ravel()
    dec = (dec0 + (np.arange(4)[:, None] - 1.5) * 0.5 + rng.uniform(-0.01, 0.01, (4, 6))).ravel()
    w = 3.5 * dra
    shape, wcs = enmap.geometry(pos=np.array([[dec0 - 1.4, -w], [dec0 + 1.4, w]]) * np.pi / 180, res=0.5 * ARCMIN,
                                proj='car')
    pos = enmap.posmap(shape, wcs)
    s = fwhm / np.sqrt(8 * np.log(2))
    gauss = lambda r: np.exp(-r**2 / (2 * s * s)) / (2 * np.pi * s * s)  # noqa: E731
    m = np.zeros(shape)
    for a, b in zip(ra, dec):
        c = (np.sin(pos[0]) * np.sin(np.radians(b))
             + np.cos(pos[0]) * np.cos(np.radians(b)) * np.cos(pos[1] - np.radians(a)))
        m += gauss(np.arccos(np.clip(c, -1., 1.)) / ARCMIN)
    enmap.write_map(str(tmp_path / 'mask.fits'), enmap.ones(shape, wcs))
    enmap.write_map(str(tmp_path / 'g.fits'), enmap.ndmap(m, wcs), extra={'BUNIT': 'Compton-y'})
    (tmp_path / 'cats' / 'TOY').mkdir(parents=True)
    cat = np.zeros((len(ra), 24))
    cat[:, 0], cat[:, 1], cat[:, 2] = ra % 360., dec, 0.5
    np.savetxt(tmp_path / 'cats' / 'TOY' / 'catalog_full_cut.txt', cat)
    root = tmp_path / 'out'
    cfg = {'output': {'root': str(root), 'workdir': str(root / 'cwd')}, 'stack': {'filterType': 'DSigma_lensing', 'nproc': 1},
           'mask': {'path': str(tmp_path / 'mask.fits'), 'tag': 'ones'},
           'data': {'cat_type': 'LRG', 'field': 'full', 'filter_cut': 'cut', 'cat_names': ['TOY'],
                    'cat_dir': str(tmp_path / 'cats') + '/', 'cat_fn': 'catalog_{field}_{filter_cut}.txt',
                    'fig_dir': str(root / 'figs') + '/'},
           'positions': {'type': 'data'}, 'maps': [{'path': str(tmp_path / 'g.fits'), 'tag': 'g', 'unit': 'y'}]}
    monkeypatch.chdir(tmp_path)
    assert drv.run(drv.check_config(copy.deepcopy(cfg)), nproc=1) == 0
    out = tsz_maps.output_dir(str(root), 'DSigma_lensing', 'g', 'ones', 'data', 'full', 'cut')
    with np.load(tsz_maps.filtering_path(out, 'TOY', 'DSigma_lensing')) as f:
        return f['filtmap'].mean(axis=0), gauss(np.arange(0., 12.005, 0.01))


def test_interp_window_off_the_equator(tmp_path, monkeypatch):
    """At dec -50 deg the CAR pixel is cos(50 deg) = 0.64 times narrower in RA than the square 0.5'
    pixel the model assumes, so the driver smooths less: found 2.7% above the `interp` model in the
    1' bin, 0.2% at 2.875', under 0.05% beyond (0.1% everywhere at the equator)."""
    pytest.importorskip('thumbstack')
    pytest.importorskip('sharedmem')
    mean, g = _driver_gaussians(tmp_path, monkeypatch, -50.)
    r = mean / tcm.StampResponse(None, 'interp')(g) - 1
    assert 0.015 < r[0] < 0.04
    assert np.all(r >= -1e-3) and np.all(np.diff(r) <= 1e-4)
    assert np.all(np.abs(r[bc.R0 >= 2.875]) < 5e-3)


def _model_and_sidecar(tmp_path, n=12):
    import make_tsz_cluster_catalog as mtc
    _toy_fits(tmp_path / 'toy.fits', n=n)
    root = tmp_path / 'out'
    ccfg = {'output': {'root': str(root)}, 'source': {'fits': str(tmp_path / 'toy.fits')},
            'data': {'cat_name': 'TOYCL', 'field': 'full', 'filter_cut': 'actdr5', 'cat_dir': str(root / 'cats') + '/',
                     'cat_fn': 'catalog_{field}_{filter_cut}.txt'}, 'selections': []}
    mtc.run(ccfg, 'x')
    p = mtc.paths(ccfg)
    mcfg = {'masses': ['M500cUncorr'], 'amplitudes': ['upp'], 'truncations': [5.], 'windows': ['none'],
            'grid': {'n_nodes': 64}}
    path = root / 'model.npz'
    tcm.run({'output': {'root': str(root), 'path': str(path)}, 'catalogue': {'sidecar': p['sidecar']}, 'model': mcfg}, 'x')
    with np.load(path) as f:
        model = {k: f[k] for k in f.files}
    return model, json.loads(str(model['meta'])), p['sidecar'], mtc.read_sidecar(p['sidecar'])


def test_model_provenance(tmp_path):
    pytest.importorskip('universe')
    import shutil
    model, meta, sidecar, clusters = _model_and_sidecar(tmp_path)
    tcc.check_model_provenance(model, meta, sidecar, clusters)
    copy_path = str(tmp_path / 'copy.csv')
    shutil.copy(sidecar, copy_path)
    with pytest.raises(ValueError, match='built on'):
        tcc.check_model_provenance(model, meta, copy_path, clusters)
    swapped = dict(clusters, name=clusters['name'][[1, 0] + list(range(2, len(clusters['name'])))])
    with pytest.raises(ValueError, match='names'):
        tcc.check_model_provenance(model, meta, sidecar, swapped)
    short = dict(clusters, row=clusters['row'][:-1], name=clusters['name'][:-1])
    with pytest.raises(ValueError, match='rows'):
        tcc.check_model_provenance(model, meta, sidecar, short)


def test_fit_amplitude_guards_and_plain_ratio():
    rng = np.random.default_rng(3)
    m = np.linspace(2., 1., 9)
    d_b = 1.2 * m + 0.01 * rng.standard_normal((400, 9))
    m_b = m + 0.001 * rng.standard_normal((400, 9))
    fit = tcc.fit_amplitude(d_b, m_b, d_b.mean(0), m_b.mean(0), np.ones(9, bool))
    assert abs(fit['R'] - d_b.mean(0).sum() / m_b.mean(0).sum()) < 1e-12 and abs(fit['R'] - 1.2) < 0.01
    assert 0 < fit['R_err'] < 0.01
    singular = np.repeat(d_b[:, :1], 9, axis=1)   # identical bins: a singular covariance
    with pytest.raises(ValueError, match='covariance'):
        tcc.fit_amplitude(singular, m_b, singular.mean(0), m_b.mean(0), np.ones(9, bool))


def test_centre_values_off_a_partial_map(tmp_path):
    """A map that does not span 360 deg in RA: positions beyond its RA range are NaN, not wrapped."""
    from astropy.io import fits
    h = fits.Header()
    h.update(CTYPE1='RA---CAR', CTYPE2='DEC--CAR', CDELT1=-0.5, CDELT2=0.5, CRPIX1=41., CRPIX2=21., CRVAL1=0., CRVAL2=0.)
    fits.PrimaryHDU(np.ones((40, 80), np.float32), header=h).writeto(tmp_path / 'm.fits')
    v = tcc.centre_values(str(tmp_path / 'm.fits'), np.array([0., 19., 25., 335.]), np.zeros(4))
    assert v[0] == 1. and v[1] == 1. and np.isnan(v[2]) and np.isnan(v[3])
