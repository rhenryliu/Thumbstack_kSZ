"""Tests of the route N (NILC y map) path of the common-beam maps (make_tsz_common_beam_maps.py, tsz_maps.py).

Tags and paths of the y maps with ``common_beam``; the output beam B_out of a route N map equal, value for value,
to that of the route S night map with the same target (fake ACT-format beams, and the DR6.02 beams where they are
on disk); a Gaussian known answer through the map maker end to end (a 2-D Compton-y map holding Gaussian blobs of
the declared 1.6' input beam comes out with the B_out profile, for the tapered Gaussian and the f090-beam targets);
the guard against replacing a map made with other parameters; and --compare-sidecars. Small full-ring CAR maps
(4' pixels, beams and l_max scaled by SCALE as in tests/test_tsz_common_beam.py).
Run in the rhliu_tSZ environment from the repository root: python -m pytest tests/
"""
import os
import sys

import numpy as np
import pytest
import yaml

ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'desi', 'spec_Y3'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

pytest.importorskip('pixell')
from pixell import enmap  # noqa: E402

import tsz_maps  # noqa: E402
import make_tsz_common_beam_maps as cb  # noqa: E402
from test_tsz_common_beam import DR6_BEAMS, SCALE, TAPER, write_beam  # noqa: E402

ARCMIN = np.pi / 180. / 60.
NROOT = '/nilc'
CBROOT = '/cb'
S_NIGHT = {'route': 'S', 'root': '/maps', 'data': 'act-planck', 'time': 'night', 'sources': 'map_srcfree',
           'granularity': 'coadd'}
N_MAPS = [({'deproj': 'none'}, 'nilc-fid'), ({'deproj': 'cib', 'beta': 1.6, 'T': 24.0}, 'nilc-cib_b1.6_T24.0')]


##################################################################################
# tags and paths

@pytest.mark.parametrize('nkeys, native', N_MAPS)
@pytest.mark.parametrize('cbk, suffix', [
    ({'target': 'gauss', 'fwhm': 1.6}, '-cb1.6-t8400-11400'),
    ({'target': 'band', 'band': 'f090'}, '-cbf090'),
    ({'target': 'band', 'band': 'f090', 'beam_in': 'gauss'}, '-cbf090'),
    ({'target': 'band', 'band': 'f090', 'beam_in': {'kind': 'gauss', 'fwhm': 1.6}}, '-cbf090'),
    ({'target': 'gauss', 'fwhm': 1.6, 'beam_in': {'fwhm': 1.4}}, '-cb1.6-t8400-11400-bin-gauss1.4'),
    ({'target': 'gauss', 'fwhm': 2.0, 'taper': None, 'lmax': 9000}, '-cb2-tnone-l9000'),
    ({'target': 'band', 'band': 'f150', 'lmax': 12000}, '-cbf150-l12000'),
])
def test_route_n_tags_and_paths(nkeys, native, cbk, suffix):
    m = dict({'route': 'N', 'root': NROOT}, **nkeys, common_beam=dict(cbk, root=CBROOT, beam_root='/b'))
    tag = native + suffix
    assert tsz_maps.resolve_map(m, check_exists=False) == (os.path.join(CBROOT, tag + '.fits'), 'y', tag)
    spec = tsz_maps.common_beam_spec(m)
    assert not spec['identity'] and spec['freq'] is None and spec['beam_in']['kind'] == 'gauss'
    given = cbk.get('beam_in') if isinstance(cbk.get('beam_in'), dict) else {}
    assert tsz_maps.CB_N_FWHM_IN == 1.6 and spec['beam_in']['fwhm'] == given.get('fwhm', 1.6)
    assert tsz_maps.common_beam_sidecar(m) == os.path.join(CBROOT, tag + '_beam.txt')


@pytest.mark.parametrize('nkeys, native', N_MAPS)
def test_route_n_without_common_beam_or_as_its_own_target_is_unchanged(nkeys, native):
    m = dict({'route': 'N', 'root': NROOT}, **nkeys)
    got = tsz_maps.resolve_map(m, check_exists=False)
    assert got[1:] == ('y', native) and os.path.dirname(got[0]) == NROOT
    assert tsz_maps.resolve_map(dict(m, common_beam=None), check_exists=False) == got
    assert tsz_maps.common_beam_sidecar(m) is None
    # a Gaussian target of the input FWHM without a taper is the map itself
    own = dict(m, common_beam={'root': CBROOT, 'target': 'gauss', 'fwhm': 1.6, 'taper': None})
    assert tsz_maps.common_beam_spec(own)['identity']
    assert tsz_maps.resolve_map(own, check_exists=False) == got and tsz_maps.common_beam_sidecar(own) is None


def test_route_n_and_route_s_share_the_suffix():
    """The same common_beam keys give the same suffix on both routes (the like-for-like pairing)."""
    for cbk in ({'target': 'gauss', 'fwhm': 1.6}, {'target': 'band', 'band': 'f090'},
                {'target': 'gauss', 'fwhm': 1.6, 'lmax': 12000, 'taper': [9000, 11000]}):
        n = tsz_maps.common_beam_spec({'route': 'N', 'root': NROOT, 'deproj': 'none', 'common_beam': dict(cbk, root=CBROOT)})
        s = tsz_maps.common_beam_spec(dict(S_NIGHT, freq='f150', common_beam=dict(cbk, root=CBROOT)))
        assert n['suffix'] == s['suffix']
        for k in ('target', 'fwhm', 'band', 'target_array', 'lmax', 'taper'):
            assert n[k] == s[k]


@pytest.mark.parametrize('beam_in', ['night', {'kind': 'day', 'region': 'daywide'}, {'kind': 'gauss', 'array': 'pa5'},
                                     {'kind': 'gauss', 'fwhm': 0}, {'kind': 'gauss', 'fwhm': True}, 3])
def test_route_n_input_beam_must_be_gaussian(beam_in):
    with pytest.raises(ValueError, match='route N|Gaussian input beam'):
        tsz_maps.common_beam_spec({'route': 'N', 'root': NROOT, 'deproj': 'none',
                                   'common_beam': {'root': CBROOT, 'target': 'gauss', 'fwhm': 1.6, 'beam_in': beam_in}})


def test_route_s_cannot_take_a_gaussian_input_beam():
    with pytest.raises(ValueError, match="beam_in kind 'gauss'; 'night' or 'day'"):
        tsz_maps.common_beam_spec(dict(S_NIGHT, freq='f090', common_beam={'root': CBROOT, 'target': 'gauss',
                                                                            'fwhm': 1.6, 'beam_in': {'kind': 'gauss'}}))


##################################################################################
# B_out of route N = B_out of the route S night map with the same target

def _pair(cbk, freq, beam_root, fwhm_in=1.6):
    n = tsz_maps.common_beam_spec({'route': 'N', 'root': NROOT, 'deproj': 'none',
                                   'common_beam': dict(cbk, root=CBROOT, beam_root=beam_root,
                                                       beam_in={'kind': 'gauss', 'fwhm': fwhm_in})})
    s = tsz_maps.common_beam_spec(dict(S_NIGHT, freq=freq, common_beam=dict(cbk, root=CBROOT, beam_root=beam_root)))
    return cb.harmonic_filter(n), cb.harmonic_filter(s)


def test_b_out_equals_route_s_with_fake_beams(tmp_path):
    root = str(tmp_path / 'beams')
    for (array, freq), fwhm in {('pa5', 'f090'): 16.6, ('pa5', 'f150'): 11.2, ('pa4', 'f220'): 8.0}.items():
        write_beam(cb.night_beam_path(root, array, freq), fwhm, 2000)
    gauss = {'target': 'gauss', 'fwhm': 12.8, 'lmax': 1425, 'taper': [1050, 1425]}
    band = {'target': 'band', 'band': 'f090', 'lmax': 2500}            # beyond the files: the Gaussian tail
    for freq in ('f090', 'f150', 'f220'):
        fn, fs = _pair(gauss, freq, root, fwhm_in=12.8)     # the input beam at the target's FWHM (scaled)
        assert np.array_equal(fn['B_out'], fs['B_out']) and np.array_equal(fn['T'], fs['T'])
        np.testing.assert_allclose(fn['F'], fn['T'], rtol=0, atol=1e-15)      # F = T for the Gaussian target
        np.testing.assert_array_equal(fn['B_in'], cb.bd.gaussian_bl(12.8, 1425))
        assert fn['divides_extrapolated'] is None and fn['beam_in'] == {'kind': 'gauss', 'fwhm_arcmin': 12.8,
                                                                        'file_ell_max': None}
    for freq in ('f150', 'f220'):
        fn, fs = _pair(band, freq, root)
        assert np.array_equal(fn['B_out'], fs['B_out']) and fn['target_extrapolated'] == [2001, 2500]
        np.testing.assert_allclose(fn['F'], fs['B_out'] / cb.bd.gaussian_bl(1.6, 2500), rtol=1e-14)
    # f090 to the f090 beam is the native night f090 map: B_out is its own beam
    fn, _ = _pair(band, 'f150', root)
    s090 = tsz_maps.common_beam_spec(dict(S_NIGHT, freq='f090', common_beam=dict(band, root=CBROOT, beam_root=root)))
    assert s090['identity']
    assert np.array_equal(fn['B_out'], cb.input_beam(s090, 2500)[0])


@pytest.mark.skipif(not os.path.isdir(DR6_BEAMS), reason='ACT DR6.02 beams not on this machine')
def test_b_out_equals_route_s_with_the_dr6_beams():
    """The production targets (defaults): exactly the B_out of the night tapered trio and of the night f090-beam
    set (native f090, f150 and f220 -cbf090)."""
    for freq in ('f090', 'f150', 'f220'):
        fn, fs = _pair({'target': 'gauss', 'fwhm': 1.6}, freq, DR6_BEAMS)
        assert len(fn['B_out']) == 11401 and np.array_equal(fn['B_out'], fs['B_out'])
        assert cb.effective_fwhm(fn['B_out']) == pytest.approx(1.884, abs=1e-3)
    for freq in ('f150', 'f220'):
        fn, fs = _pair({'target': 'band', 'band': 'f090'}, freq, DR6_BEAMS)
        assert len(fn['B_out']) == 15001 and np.array_equal(fn['B_out'], fs['B_out'])
        assert np.max(fn['F']) <= 1. and fn['divides_extrapolated'] is None    # no sharpening, analytic B_in
    s090 = tsz_maps.common_beam_spec(dict(S_NIGHT, freq='f090', common_beam={'root': CBROOT, 'beam_root': DR6_BEAMS,
                                                                            'target': 'band', 'band': 'f090'}))
    assert s090['identity'] and np.array_equal(fn['B_out'], cb.input_beam(s090, 15000)[0])


##################################################################################
# the map maker end to end on a synthetic y map

FWHM_IN = 1.6 * SCALE          # the y maps' 1.6' Gaussian, in test units
F090 = 2.07 * SCALE            # a fake f090 night beam (Gaussian) for the band target
SRCS = [(0.02, np.pi + 0.013, 3e-5), (-0.1, 1.0, 2e-5), (0.15, 4.0, 1e-5)]   # (dec, ra, integrated y [sr])


def y_inputs(tmp_path, with_s=False):
    """A fake NILC folder with a 2-D Compton-y map (Gaussian blobs of the input beam, no noise), a fake f090 (and
    f150) night beam, and a common-beam config: the y map to the tapered Gaussian and to the f090 beam; with_s also
    puts IQU night f090 and f150 coadds and their reconvolutions in the config (for --compare-sidecars)."""
    pix = 0.5 * SCALE
    shape, wcs = cb.car_band_geometry(pix, (-20, 20))
    dec = enmap.pix2sky(shape, wcs, [np.arange(shape[0]), np.zeros(shape[0])])[0]
    ra = enmap.pix2sky(shape, wcs, [np.zeros(shape[1]), np.arange(shape[1])])[1]
    L = 3000
    b_in = cb.bd.gaussian_bl(FWHM_IN, L)
    y = np.zeros(shape)
    for d0, r0, amp in SRCS:
        y += amp * cb.profile_on_sphere(b_in, cb.angular_distance(dec[:, None], ra[None, :], d0, r0))
    nilc = tmp_path / 'nilc'
    nilc.mkdir()
    enmap.write_map(str(nilc / (tsz_maps.NILC_PREFIX + '.fits')), enmap.enmap(y.astype(np.float32), wcs),
                    extra={'BUNIT': 'Compton-y', 'DEPROJ': '', 'ACTTAGS': 'y,std,night'})
    beam_root = str(tmp_path / 'beams')
    write_beam(cb.night_beam_path(beam_root, 'pa5', 'f090'), F090, L)
    write_beam(cb.night_beam_path(beam_root, 'pa5', 'f150'), 1.4 * SCALE, L)
    out_root = str(tmp_path / 'out')
    gauss = {'target': 'gauss', 'fwhm': 1.6 * SCALE, 'lmax': TAPER[1], 'taper': list(TAPER)}
    band = {'target': 'band', 'band': 'f090', 'taper': None, 'lmax': 2000}
    maps = [{'route': 'N', 'deproj': 'none', 'common_beam': dict(gauss, beam_in={'kind': 'gauss', 'fwhm': FWHM_IN})},
            {'route': 'N', 'deproj': 'none', 'common_beam': dict(band, beam_in={'kind': 'gauss', 'fwhm': FWHM_IN})}]
    cfg = {'output': {'root': out_root},
           'map_defaults': {'N': {'root': str(nilc)}},
           'common_beam_defaults': {'root': out_root + '/maps/common_beam', 'beam_root': beam_root},
           'maps': maps}
    if with_s:
        maps_dir = tmp_path / 'maps'
        maps_dir.mkdir()
        rng = np.random.default_rng(5)
        for freq in ('f090', 'f150'):
            iqu = rng.standard_normal((3,) + shape).astype(np.float32)
            enmap.write_map(str(maps_dir / f'act-planck_dr6.02_coadd_AA_night_{freq}_map_srcfree.fits'),
                            enmap.enmap(iqu, wcs), extra={'BUNIT': 'uK', 'FREQ': freq})
        cfg['map_defaults']['S'] = dict(S_NIGHT, root=str(maps_dir))
        maps += [{'route': 'S', 'freq': 'f090', 'common_beam': dict(gauss)},
                 {'route': 'S', 'freq': 'f150', 'common_beam': dict(gauss)},
                 {'route': 'S', 'freq': 'f150', 'common_beam': dict(band)}]
        cfg['compare'] = {'S': {k: v for k, v in S_NIGHT.items() if k not in ('route', 'root')},
                          'freqs': ['f090', 'f150'], 'b_in_from': dict(gauss), 'rtol_beam_file': 1e-9}
    path = str(tmp_path / 'cb_ymaps.yaml')
    with open(path, 'w') as f:
        yaml.safe_dump(cfg, f)
    return cfg, path, (shape, wcs, dec, ra)


def test_gaussian_known_answer_through_the_route_n_path(tmp_path, capsys):
    """1.6' Gaussian blobs in, the B_out profile out (to 1e-4 of the peak), for both targets; header, sidecar and
    the filtering driver's reader and unit check on the written y maps."""
    cfg, path, (shape, wcs, dec, ra) = y_inputs(tmp_path)
    assert cb.main(['-p', path, '--dry-run']) == 0
    assert cb.main(['-p', path]) == 0
    plan = cb.build_plan(cb.load_config(path))
    # the scaled input FWHM is not the default 1.6', so the tags carry it
    assert [e['out_tag'] for e in plan] == [f'nilc-fid-cb{1.6 * SCALE:g}-t{TAPER[0]}-{TAPER[1]}-bin-gauss{FWHM_IN:g}',
                                            f'nilc-fid-cbf090-l2000-bin-gauss{FWHM_IN:g}']
    T = cb.cos_taper(TAPER[1], TAPER)
    expected_bout = [cb.bd.gaussian_bl(1.6 * SCALE, TAPER[1]) * T,                       # independent of the code
                     (lambda b: b / b[0])(np.loadtxt(cb.night_beam_path(cfg['common_beam_defaults']['beam_root'],
                                                                        'pa5', 'f090'))[:2001, 1])]
    for e, b_exp in zip(plan, expected_bout):
        filt = cb.harmonic_filter(e['spec'])
        np.testing.assert_allclose(filt['B_out'], b_exp, rtol=1e-12, atol=0)
        m = enmap.read_map(e['out_path'])
        assert m.ndim == 2 and m.shape == tuple(shape)
        exp = np.zeros(shape)
        for d0, r0, amp in SRCS:
            exp += amp * cb.profile_on_sphere(filt['B_out'], cb.angular_distance(dec[:, None], ra[None, :], d0, r0))
        assert np.max(np.abs(np.asarray(m) - exp)) < 1e-4 * exp.max()
        area = enmap.pixsizemap(shape, wcs)
        assert abs(np.sum(np.asarray(m) * area) / sum(a for _, _, a in SRCS) - 1) < 3e-4
        hdr = cb.fits.getheader(e['out_path'])
        assert hdr['BUNIT'] == 'Compton-y' and hdr['DEPROJ'] == '' and hdr['CBTAG'] == e['out_tag']
        assert hdr['CBBINKND'] == 'gauss' and hdr['CBBINFWH'] == FWHM_IN and hdr['CBSTOKES'] == 'none'
        assert hdr['CBBINFIL'] == 'none' and hdr['CBBINLMX'] == 'none' and hdr['CBEXTRAP'] == 'none'
        assert 'FREQ' not in hdr and hdr['CBPIXWIN'] == 'unchanged'
        side = cb.read_sidecar(e['beam_path'])
        np.testing.assert_allclose(side[:, 1], filt['B_out'], rtol=1e-9, atol=1e-300)
        np.testing.assert_allclose(side[:, 2], cb.bd.gaussian_bl(FWHM_IN, e['spec']['lmax']), rtol=1e-9)
        assert e['beam_path'] == tsz_maps.common_beam_sidecar(e['map_cfg'])
    drv = pytest.importorskip('make_tsz_stacks_yaml')
    assert drv.read_map_intensity(plan[0]['out_path']).ndim == 2
    assert drv.check_unit(plan[0]['out_path'], 'y') == 'Compton-y'
    with pytest.raises(ValueError):
        drv.check_unit(plan[0]['out_path'], 'uK')


def test_an_existing_map_with_other_parameters_is_not_replaced(tmp_path, capsys):
    _, path, _ = y_inputs(tmp_path)
    assert cb.main(['-p', path, '--map-index', '0']) == 0
    out = cb.build_plan(cb.load_config(path), [0])[0]['out_path']
    mtime = os.stat(out).st_mtime_ns
    # the same parameters: replaced
    capsys.readouterr()
    assert cb.main(['-p', path, '--map-index', '0', '--dry-run']) == 0
    assert 'same parameters, would be replaced' in capsys.readouterr().out
    assert cb.main(['-p', path, '--map-index', '0']) == 0
    assert os.stat(out).st_mtime_ns != mtime
    # other parameters under the same tag (the transforms' precision): refused, the file kept
    cfg = cb.load_config(path)
    cfg['reconvolution'] = {'sht_dtype': 'float32'}
    with open(path, 'w') as f:
        yaml.safe_dump(cfg, f)
    mtime = os.stat(out).st_mtime_ns
    assert cb.main(['-p', path, '--map-index', '0', '--dry-run']) == 0
    assert "would be REFUSED" in capsys.readouterr().out
    with pytest.raises(FileExistsError, match='CBDTYPE'):
        cb.main(['-p', path, '--map-index', '0'])
    assert os.stat(out).st_mtime_ns == mtime
    # --skip-existing does not skip it silently either
    with pytest.raises(FileExistsError, match='CBDTYPE'):
        cb.main(['-p', path, '--map-index', '0', '--skip-existing'])
    assert os.stat(out).st_mtime_ns == mtime


def test_skip_existing_skips_a_route_n_map_of_the_same_parameters(tmp_path, capsys):
    """--skip-existing leaves a route N map of the same parameters alone; the identity check includes the band
    target's beam file (CBTGTFIL)."""
    _, path, _ = y_inputs(tmp_path)
    assert cb.main(['-p', path]) == 0
    plan = cb.build_plan(cb.load_config(path))
    recon = cb.section(cb.load_config(path), 'reconvolution', cb.DEFAULT_RECON)
    assert all(cb.existing_differs(e, recon) == [] for e in plan)
    assert list(cb.identity_values(plan[1], recon)) == list(cb.IDENTITY_CARDS)
    assert cb.identity_values(plan[1], recon)['CBTGTFIL'] == cb.fits.getheader(plan[1]['out_path'])['CBTGTFIL'] != 'none'
    assert cb.identity_values(plan[0], recon)['CBTGTFIL'] == 'none'
    mtimes = [os.stat(e['out_path']).st_mtime_ns for e in plan]
    capsys.readouterr()
    assert cb.main(['-p', path, '--skip-existing']) == 0
    assert capsys.readouterr().out.count('skip ') == 2
    assert [os.stat(e['out_path']).st_mtime_ns for e in plan] == mtimes
    # a band target read from another beam file is a different map
    cfg = cb.load_config(path)
    other = os.path.join(os.path.dirname(cfg['common_beam_defaults']['beam_root']), 'beams2')
    os.symlink(cfg['common_beam_defaults']['beam_root'], other)
    cfg['maps'][1]['common_beam']['beam_root'] = other
    with open(path, 'w') as f:
        yaml.safe_dump(cfg, f)
    with pytest.raises(FileExistsError, match='CBTGTFIL'):
        cb.main(['-p', path, '--map-index', '1', '--skip-existing'])
    # the written comment of CBPIXWIN fits its card
    card = str(cb.fits.getheader(plan[0]['out_path']).cards['CBPIXWIN'])
    assert len(card) <= 80 and card.rstrip().endswith('(README silent)')


def test_compare_sidecars(tmp_path, capsys):
    """Route N and route S maps of the same targets: every comparison exact; a changed B_out fails."""
    cfg, path, _ = y_inputs(tmp_path, with_s=True)
    assert cb.main(['-p', path]) == 0
    capsys.readouterr()
    assert cb.main(['-p', path, '--compare-sidecars']) == 0
    text = capsys.readouterr().out
    assert '0 failures' in text and 'FAIL' not in text.replace('0 failures', '')
    # N gauss against S f090 and f150 (B_out); N band against the f090 beam file and the f090 sidecar's B_in, and
    # against S f150 -cbf090 (B_out)
    rows = [r for r in text.splitlines() if r.startswith('| nilc-fid')]
    assert len(rows) == 5 and all(r.endswith('| ok |') for r in rows)
    report = os.path.join(cfg['common_beam_defaults']['root'], 'reports', 'cb_ymaps_sidecars.md')
    assert os.path.isfile(report)
    # a sidecar whose B_out differs in one value
    side = cb.build_plan(cb.load_config(path), [0])[0]['beam_path']
    with open(side) as f:
        lines = f.readlines()
    i = next(k for k, ln in enumerate(lines) if ln.startswith('100 '))
    cols = lines[i].split()
    cols[1] = f"{float(cols[1]) * (1 + 1e-6):.10e}"
    lines[i] = ' '.join(cols) + '\n'
    with open(side, 'w') as f:
        f.writelines(lines)
    assert cb.main(['-p', path, '--compare-sidecars']) == 1
    assert 'FAIL' in capsys.readouterr().out
