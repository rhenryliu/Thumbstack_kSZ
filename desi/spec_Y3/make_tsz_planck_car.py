"""
make_tsz_planck_car.py
Reproject the Planck PR3 HFI 353/545/857 GHz maps (HEALPix, Galactic) onto the ACT DR6 0.5' CAR geometry in micro-K_CMB.

    python -u make_tsz_planck_car.py -p configs/tsz/planck_car.yaml [--freq f353 ...] [--dry-run] [--skip-existing]
        [--no-validate]

Method, per band (rhliu_tSZ environment: healpy 1.14 and pixell 0.17.2 with libsharp; the cosmodesi DR1
venv has both too, with ducc0, but the rest of this pipeline runs in rhliu_tSZ):

1. Read Stokes I of ``HFI_SkyMap_{nu}_2048_R3.01_full.fits`` (healpy.read_map: NESTED -> RING), after
   checking the header (COORDSYS 'GALACTIC', NSIDE 2048, TUNIT1 'Kcmb' or 'MJy/sr' as
   tsz_planck.MAP_UNIT). Bad pixels (UNSEEN or non-finite) are counted; more than
   ``reprojection.max_bad_pixels`` stops the run (none is expected in the full-mission maps).
2. Convert to micro-K_CMB with tsz_planck.map_to_uK_factor: 1e6 at 353 GHz, 1e6 / UC_IRAS at 545 and 857
   GHz (UC_IRAS = 58.0356 and 2.2681 MJy/sr per K_CMB, the 'avg' rows of Planck 2013 IX Table 6 as given
   by the PLA wiki; source in the header card PLCONVSR).
3. Spherical harmonic transform to l_max = ``reprojection.lmax`` (default 3 nside - 1 = 6143),
   healpy.map2alm with ``iter`` Jacobi iterations; no pixel-window deconvolution: the HEALPix pixel window
   stays in the map, as it is in the effective beam whose FWHM (tsz_maps.PLANCK_FWHM_ARCMIN, Planck 2018
   III Table 12, FWHM1) the common-beam step divides out.
4. Rotate the alm from Galactic to equatorial (ICRS-like 'C' of healpy): healpy.Rotator(coord=['G', 'C'])
   .rotate_alm. tests/test_tsz_planck_dust.py checks the sense on a point source against astropy.
5. Synthesise on the geometry of ``geometry.from`` (an ACT DR6.02 coadd: 0.5' CAR, full rings, Fejer-1
   rows) with the exact-quadrature libsharp synthesis of make_tsz_common_beam_maps.alm2map. The output is
   band-limited at l_max (no power above it; the beam there is below 1e-3 of its peak).

Harmonic rather than pixel-space interpolation: interpolating the 1.7' HEALPix pixels onto 0.5' pixels
would add a smoothing kernel of about the HEALPix pixel size to a 4.6-4.9' beam, which a 5.0' common beam
cannot absorb; the harmonic route keeps the map's own beam. Its cost is band-limit ringing around the
Galactic plane at the level B(l_max) ~ 1e-3 of the local amplitude, further suppressed by the 5' common
beam.

Output: ``{maps_root}/planck-pr3-{freq}.fits`` (2-D float32, BUNIT 'uK', the input WCS of the ACT
geometry, every parameter in PL* header cards), a JSON sidecar ``planck-pr3-{freq}.json`` (parameters,
timings, peak memory, validation), temp-then-replace. The Planck and ACT files are only read.

Validation (in the job, ``validate`` section; written into the sidecar and ``validation/{tag}.md``). A failed check
stops the run with exit code 3 after writing the map and a sidecar with ``validation_status`` 'FAIL' (an exception in
the validation: 'ERROR'); ``--skip-existing`` accepts only a map whose sidecar says 'PASS' (with ``--no-validate``,
also one never validated, 'not run'). The launcher runs f353 alone first, so a failure stops f545 and f857.

- patches: mean and rms in discs (``patches``: RA, Dec, radius [deg]) of the CAR map against the HEALPix
  pixels whose centres fall in the same disc; raw (the CAR map is band-limited, so its rms can be lower
  where pixel-scale noise matters) and after a ``smooth_fwhm_arcmin`` Gaussian on both sides (HEALPix:
  the unrotated alm; CAR: the rotated alm on a ``lowres_pix_arcmin`` full-ring CAR band), where they
  must agree.
- large-scale pattern: the Pearson correlation, over 30' blocks fully observed by ACT, of the ACT f220
  coadd (``act_large_scale_map``, block means) with the Planck alm smoothed by ``corr_fwhm_arcmin`` and
  synthesised on the same blocks for three rotations: G -> C (used), none, C -> G. Only the first should
  correlate.
- compact sources: the ``n_sources`` brightest isolated peaks of the reprojected map at |b| >
  ``min_abs_b_deg`` inside the ACT footprint, their centroid in the CAR map and the brightest pixel of
  the ACT ``act_sources_map`` (with sources; smoothed by a 1' Gaussian) within ``match_radius_arcmin``:
  the offsets, for the peaks whose ACT counterpart stands out by more than 5 (median and 1.4826 MAD of the stamp
  beyond twice the match radius). A coordinate flip or rotation error leaves no counterparts at the right places.
"""

import argparse
import copy
import datetime
import json
import os
import resource
import socket
import sys
import time
from typing import Dict, Optional

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(HERE, 'checks'))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import yaml  # noqa: E402
from astropy.io import fits  # noqa: E402
from pixell import enmap, utils as putils  # noqa: E402

import tsz_maps  # noqa: E402
import tsz_planck  # noqa: E402
import make_tsz_common_beam_maps as mtcb  # noqa: E402

ARCMIN = np.pi / 180. / 60.
DEFAULT_REPRO = {'lmax': 6143, 'iter': 3, 'sht_dtype': 'float64', 'max_bad_pixels': 0, 'release': 'pr3', 'nside': 2048}
DEFAULT_VALIDATE = {'enabled': True, 'patches': [[30., -5., 3.], [150., 2., 3.], [355., -45., 3.], [60., -30., 3.]],
                    'smooth_fwhm_arcmin': 10., 'lowres_pix_arcmin': 2., 'max_rel_diff_smoothed': 0.01,
                    'act_large_scale_map': None, 'corr_fwhm_arcmin': 60., 'corr_lmax': 600, 'block': 60,
                    'act_sources_map': None, 'n_sources': 40, 'min_abs_b_deg': 30., 'isolation_arcmin': 15.,
                    'match_radius_arcmin': 3., 'stamp_arcmin': 8., 'max_median_offset_arcmin': 1.}


##################################################################################
# config and plan

def load_config(path: str) -> Dict:
    """Read and check the config (sections output, planck, geometry, maps_root)."""
    with open(path) as f:
        cfg = yaml.safe_load(f)
    for key in ('output', 'planck', 'geometry', 'maps_root'):
        if key not in cfg:
            raise ValueError(f"{path}: no '{key}'")
    if not os.path.isabs(cfg['output']['root']):
        raise ValueError("output.root must be absolute")
    return cfg


def section(cfg: Dict, name: str, defaults: Dict) -> Dict:
    """A config section with its defaults filled; unknown keys raise."""
    got = cfg.get(name) or {}
    extra = set(got) - set(defaults)
    if extra:
        raise ValueError(f"section '{name}' has unknown keys {sorted(extra)}")
    out = copy.deepcopy(defaults)
    out.update(got)
    return out


def build_plan(cfg: Dict, freqs=None) -> list:
    """One entry per band: input file, output map and sidecar (checked inside output.root), map config."""
    root = cfg['output']['root']
    rep = section(cfg, 'reprojection', DEFAULT_REPRO)
    all_freqs = list(cfg['planck'].get('freqs', tsz_planck.PLANCK_FREQS))
    for f in all_freqs:
        if f not in tsz_planck.PLANCK_FREQS:
            raise ValueError(f"unknown Planck band {f!r}")
    if freqs is not None:
        bad = [f for f in freqs if f not in all_freqs]
        if bad:
            raise ValueError(f"--freq {bad}: not in the config's planck.freqs {all_freqs}")
        all_freqs = list(freqs)
    maps_root = cfg['maps_root'].format(root=root)
    out = []
    for f in all_freqs:
        mcfg = {'route': 'P', 'root': maps_root, 'freq': f, 'release': rep['release']}
        path, unit, tag = tsz_maps.resolve_map(mcfg, check_exists=False)
        tsz_maps.check_inside(path, root)
        in_path = os.path.join(cfg['planck'].get('dir', tsz_planck.PR3_DIR),
                               cfg['planck'].get('file', tsz_planck.PR3_FILE).format(f=f[1:]))
        out.append({'freq': f, 'tag': tag, 'unit': unit, 'map_cfg': mcfg, 'in_path': in_path, 'out_path': path,
                    'sidecar': path[:-len('.fits')] + '.json',
                    'validation_md': os.path.join(maps_root, 'validation', tag + '.md')})
    return out


def print_plan(cfg: Dict, plan: list) -> int:
    """Print inputs and outputs with EXISTS/MISSING; returns the number of missing inputs."""
    n_missing = 0
    geom = cfg['geometry']['from']
    st = 'EXISTS' if os.path.isfile(geom) else 'MISSING'
    n_missing += st == 'MISSING'
    print(f"[{st}] geometry {geom}")
    if st == 'EXISTS':
        shape, wcs = enmap.read_map_geometry(geom)
        print(f"    shape {tuple(shape)}, {wcs}")
    val = section(cfg, 'validate', DEFAULT_VALIDATE)
    for key in ('act_large_scale_map', 'act_sources_map'):
        if val['enabled'] and val[key]:
            st = 'EXISTS' if os.path.isfile(val[key]) else 'MISSING'
            n_missing += st == 'MISSING'
            print(f"[{st}] validation {key} {val[key]}")
    rep = section(cfg, 'reprojection', DEFAULT_REPRO)
    for e in plan:
        st = 'EXISTS' if os.path.isfile(e['in_path']) else 'MISSING'
        n_missing += st == 'MISSING'
        print(f"[{st}] input {e['freq']}: {e['in_path']}")
        if st == 'EXISTS':
            h = fits.getheader(e['in_path'], 1)
            print(f"    COORDSYS {h.get('COORDSYS')}, ORDERING {h.get('ORDERING')}, NSIDE {h.get('NSIDE')}, "
                  f"TUNIT1 {h.get('TUNIT1')!r}")
        print(f"    to micro-K_CMB x {tsz_planck.map_to_uK_factor(e['freq']):.8g}; lmax {rep['lmax']}, iter "
              f"{rep['iter']}; beam (common-beam step) Gaussian {tsz_maps.PLANCK_FWHM_ARCMIN[e['freq']]}'")
        st = 'exists, would be replaced' if os.path.isfile(e['out_path']) else 'new'
        print(f"    [{st}] output {e['tag']}: {e['out_path']}")
    print(f"{len(plan)} maps, {n_missing} missing inputs")
    return n_missing


##################################################################################
# reprojection

class ValidationFailed(RuntimeError):
    """A reprojected map failed its validation (the map and a sidecar saying FAIL are left on disk)."""


def validation_passed(validation: Optional[Dict]) -> bool:
    """True if every check that ran (patches, large_scale, sources) passed; False if none ran or one failed."""
    if not validation:
        return False
    checks = [v for k, v in validation.items() if isinstance(v, dict) and 'pass' in v]
    return bool(checks) and all(bool(v['pass']) for v in checks)


def can_skip(entry: Dict, require_validation: bool = True) -> bool:
    """--skip-existing: the map and its sidecar exist and the sidecar records a passed validation (or, with
    require_validation False, at least no failed or interrupted one)."""
    if not (os.path.isfile(entry['out_path']) and os.path.isfile(entry['sidecar'])):
        return False
    with open(entry['sidecar']) as f:
        side = json.load(f)
    if side.get('validation_status') == 'PASS':
        return True
    return not require_validation and side.get('validation_status') in (None, 'not run')


def check_header(path: str, freq: str, nside: int = 2048) -> Dict:
    """The HEALPix header cards the reprojection relies on; raises on a mismatch."""
    h = fits.getheader(path, 1)
    want = {'COORDSYS': 'GALACTIC', 'NSIDE': int(nside), 'TUNIT1': tsz_planck.MAP_UNIT[freq]}
    got = {k: (h.get(k).strip() if isinstance(h.get(k), str) else h.get(k)) for k in want}
    if got != want:
        raise ValueError(f"{path}: header {got}, expected {want}")
    return {**got, 'ORDERING': h.get('ORDERING'), 'FILENAME': h.get('FILENAME'), 'PROCVER': h.get('PROCVER')}


def rotate_alm_gal_to_equ(alm: np.ndarray, lmax: int, inverse: bool = False) -> np.ndarray:
    """alm of a Galactic map -> alm of the same sky in equatorial coordinates (healpy Rotator
    coord=['G', 'C']); inverse=True rotates the other way (a control)."""
    import healpy as hp
    rot = hp.Rotator(coord=['C', 'G'] if inverse else ['G', 'C'])
    return rot.rotate_alm(np.asarray(alm, dtype=np.complex128), lmax=lmax)


def reproject_alm(alm_gal: np.ndarray, lmax: int, shape, wcs, sht_dtype=np.float64, out_dtype=np.float32):
    """Rotate Galactic alm to equatorial and synthesise them on a full-ring CAR geometry."""
    alm_eq = rotate_alm_gal_to_equ(alm_gal, lmax)
    return mtcb.alm2map(alm_eq, shape, wcs, sht_dtype=sht_dtype, out_dtype=out_dtype), alm_eq


def gaussian_fl(fwhm_arcmin: float, lmax: int) -> np.ndarray:
    """exp(-l^2 sigma^2 / 2), as the Gaussian beams of the common-beam step."""
    sig = fwhm_arcmin * ARCMIN / np.sqrt(8. * np.log(2.))
    ell = np.arange(lmax + 1, dtype=float)
    return np.exp(-0.5 * ell**2 * sig**2)


def write_fits_atomic(path: str, root: str, omap, cards: list) -> None:
    """2-D float32 map with extra header cards, through a temp file in the same folder."""
    tsz_maps.check_inside(path, root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    header = omap.wcs.to_header(relax=True)
    for key, value, comment in cards:
        header[key] = (value, comment)
    hdu = fits.PrimaryHDU(np.asarray(omap, dtype=np.float32), header)
    tmp = f"{path}.tmp-{os.getpid()}"
    with open(tmp, 'wb') as f:
        hdu.writeto(f)
    os.replace(tmp, path)


def write_text_atomic(path: str, root: str, text: str) -> None:
    """Text through a temp file in the same folder (inside root)."""
    tsz_maps.check_inside(path, root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.tmp-{os.getpid()}"
    with open(tmp, 'w') as f:
        f.write(text)
    os.replace(tmp, path)


def peak_rss_gb() -> float:
    """Peak resident memory of this process [GB] (ru_maxrss is in kB on Linux)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


def process(entry: Dict, cfg: Dict, config_path: Optional[str] = None, validate_maps: bool = True) -> Dict:
    """Reproject one band, write it with its sidecar, validate; returns the sidecar dict."""
    import healpy as hp
    rep = section(cfg, 'reprojection', DEFAULT_REPRO)
    root = cfg['output']['root']
    lmax, sht_dtype = int(rep['lmax']), np.dtype(rep['sht_dtype'])
    t0 = time.time()
    hdr = check_header(entry['in_path'], entry['freq'], rep['nside'])
    st = os.stat(entry['in_path'])
    m = hp.read_map(entry['in_path'], field=0, dtype=np.float64, verbose=False)
    nside = hp.npix2nside(m.size)
    bad = ~np.isfinite(m) | (m == hp.UNSEEN) | (m < -1e30)
    n_bad = int(bad.sum())
    if n_bad > int(rep['max_bad_pixels']):
        raise ValueError(f"{entry['in_path']}: {n_bad} bad pixels > max_bad_pixels {rep['max_bad_pixels']}")
    m[bad] = 0.
    factor = tsz_planck.map_to_uK_factor(entry['freq'])
    m *= factor
    t_read = time.time() - t0
    print(f"{entry['freq']}: read nside {nside} in {t_read:.1f} s; {n_bad} bad pixels; x {factor:.8g} -> uK_CMB; "
          f"mean {m.mean():.6g}, rms {m.std():.6g} uK; peak RSS {peak_rss_gb():.2f} GB")
    t1 = time.time()
    alm = hp.map2alm(m, lmax=lmax, iter=int(rep['iter']), verbose=False)
    t_ana = time.time() - t1
    print(f"  map2alm lmax {lmax} iter {rep['iter']}: {t_ana:.1f} s; peak RSS {peak_rss_gb():.2f} GB")
    shape, wcs = enmap.read_map_geometry(cfg['geometry']['from'])
    shape = tuple(shape[-2:])
    t2 = time.time()
    alm_eq = rotate_alm_gal_to_equ(alm, lmax)
    t_rot = time.time() - t2
    print(f"  rotate_alm G -> C: {t_rot:.1f} s; peak RSS {peak_rss_gb():.2f} GB")
    t3 = time.time()
    omap = mtcb.alm2map(alm_eq, shape, wcs, sht_dtype=sht_dtype, out_dtype=np.float32)
    t_syn = time.time() - t3
    print(f"  alm2map on {shape}: {t_syn:.1f} s; peak RSS {peak_rss_gb():.2f} GB")
    commit, dirty = mtcb._driver().git_state()
    uc_rimo = None
    try:
        import tsz_sed
        uc_rimo = tsz_planck.planck_band(entry['freq'], tsz_sed.get_constants('codata'))['uc_iras_rimo']
    except (OSError, KeyError) as e:
        print(f"  (RIMO unit conversion not computed: {e})")
    conv_src = ('K_CMB -> uK' if tsz_planck.MAP_UNIT[entry['freq']] == 'Kcmb' else
                f"1e6 / {tsz_planck.UC_IRAS_MJY_PER_KCMB[entry['freq']]} MJy/sr per K_CMB")
    cards = [
        ('BUNIT', 'uK', 'micro-K_CMB'),
        ('PLFREQ', entry['freq'], 'Planck HFI band'),
        ('PLINMAP', entry['in_path'], ''),
        ('PLINSIZE', int(st.st_size), 'input file size [bytes]'),
        ('PLINMTIM', float(st.st_mtime), 'input file mtime [s]'),
        ('PLPROCV', str(hdr.get('PROCVER')), 'input PROCVER'),
        ('PLUNITIN', tsz_planck.MAP_UNIT[entry['freq']], 'input unit (TUNIT1)'),
        ('PLCONV', factor, 'uK_CMB per input unit, applied'),
        ('PLCONVSR', conv_src, ''),
        ('PLCONVRF', 'Planck 2013 IX Table 6 / PLA wiki UC CC Table 1 avg', 'source of UC_IRAS'),
        ('PLCONVRI', 'none' if uc_rimo is None else float(uc_rimo), 'UC_IRAS from the RIMO bandpass'),
        ('PLNBAD', n_bad, 'bad input pixels (set to 0)'),
        ('PLLMAX', lmax, 'band limit of the reprojection'),
        ('PLITER', int(rep['iter']), 'healpy map2alm iterations'),
        ('PLPIXWIN', 'kept', 'HEALPix pixel window not deconvolved'),
        ('PLROT', 'healpy Rotator G->C', 'Galactic to equatorial on the alm'),
        ('PLSYNTH', 'pixell 0.17.2 libsharp, exact Fejer-1 weights', 'CAR synthesis'),
        ('PLGEOM', cfg['geometry']['from'], 'geometry of this map'),
        ('PLFWHM', tsz_maps.PLANCK_FWHM_ARCMIN[entry['freq']], 'effective FWHM [arcmin], 2018 III T12 FWHM1'),
        ('PLSCRIPT', os.path.basename(__file__), ''),
        ('PLCONFIG', str(config_path), ''),
        ('PLGIT', str(commit), ''),
        ('PLDIRTY', str(dirty), 'worktree had uncommitted changes'),
        ('PLHOST', socket.gethostname(), ''),
        ('PLDATE', datetime.datetime.utcnow().isoformat() + 'Z', 'UTC'),
    ]
    write_fits_atomic(entry['out_path'], root, omap, cards)
    t_total = time.time() - t0
    side = {'tag': entry['tag'], 'freq': entry['freq'], 'input': entry['in_path'], 'input_header': hdr,
            'n_bad_pixels': n_bad, 'to_uK_factor': factor, 'conversion_source': tsz_planck.UC_IRAS_SOURCE,
            'uc_iras_published': tsz_planck.UC_IRAS_MJY_PER_KCMB[entry['freq']], 'uc_iras_rimo': uc_rimo,
            'reprojection': rep, 'geometry': cfg['geometry']['from'], 'shape': list(shape),
            'fwhm_arcmin': tsz_maps.PLANCK_FWHM_ARCMIN[entry['freq']], 'fwhm_source': tsz_maps.PLANCK_FWHM_SOURCE,
            'pixel_window': 'HEALPix nside 2048 pixel window kept (part of the effective beam)',
            'timing_s': {'read': t_read, 'map2alm': t_ana, 'rotate': t_rot, 'alm2map': t_syn, 'total_write': t_total},
            'peak_rss_gb_after_write': peak_rss_gb(), 'omp_num_threads': os.environ.get('OMP_NUM_THREADS'),
            'git_commit': commit, 'git_dirty': dirty, 'config': config_path}
    print(f"wrote {entry['out_path']}: total {t_total:.1f} s, peak RSS {peak_rss_gb():.2f} GB, "
          f"OMP_NUM_THREADS={os.environ.get('OMP_NUM_THREADS')}")
    val = section(cfg, 'validate', DEFAULT_VALIDATE)
    # the sidecar is written before the validation too, so that a failed validation leaves a complete map product
    # (--skip-existing needs both files); it is rewritten with the validation, or with the error
    run_val = validate_maps and val['enabled']
    side['validation_status'] = 'pending' if run_val else 'not run'
    write_text_atomic(entry['sidecar'], root, json.dumps(side, indent=1, default=_json_default) + '\n')
    if run_val:
        tv = time.time()
        try:
            side['validation'] = validate(entry, cfg, m, alm, alm_eq, omap, val)
        except Exception as e:
            side['validation_error'] = repr(e)
            side['validation_status'] = 'ERROR'
            write_text_atomic(entry['sidecar'], root, json.dumps(side, indent=1, default=_json_default) + '\n')
            raise
        side['timing_s']['validate'] = time.time() - tv
        side['peak_rss_gb'] = peak_rss_gb()
        side['validation_status'] = 'PASS' if validation_passed(side['validation']) else 'FAIL'
        write_text_atomic(entry['validation_md'], root, validation_markdown(side))
        write_text_atomic(entry['sidecar'], root, json.dumps(side, indent=1, default=_json_default) + '\n')
        print(f"  validation {side['validation_status']}: " + ', '.join(
            f"{k} {'pass' if v['pass'] else 'FAIL'}" for k, v in side['validation'].items() if isinstance(v, dict)))
        if side['validation_status'] != 'PASS':
            raise ValidationFailed(f"{entry['tag']}: validation FAILED (see {entry['validation_md']}); the map is on "
                                   "disk but its sidecar says FAIL, so --skip-existing will not accept it")
    print(f"wrote {entry['sidecar']}; peak RSS {peak_rss_gb():.2f} GB")
    return side


def _json_default(x):
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.bool_,)):
        return bool(x)
    raise TypeError(type(x))


##################################################################################
# validation

def car_disc_stats(omap, ra_deg: float, dec_deg: float, r_deg: float) -> Dict:
    """Area-weighted mean and rms of a CAR map in a disc (pixel centres within r)."""
    pad = r_deg + 0.5
    box = np.deg2rad([[dec_deg - pad, ra_deg + pad / max(np.cos(np.deg2rad(dec_deg)), 0.1)],
                      [dec_deg + pad, ra_deg - pad / max(np.cos(np.deg2rad(dec_deg)), 0.1)]])
    sub = enmap.submap(omap, box)
    dec, ra = sub.posmap()
    d = mtcb.angular_distance(dec, ra, np.deg2rad(dec_deg), np.deg2rad(ra_deg))
    sel = d < np.deg2rad(r_deg)
    w = np.cos(dec)[sel]
    v = np.asarray(sub)[sel].astype(np.float64)
    mean = float(np.sum(w * v) / np.sum(w))
    return {'mean': mean, 'rms': float(np.sqrt(np.sum(w * (v - mean)**2) / np.sum(w))), 'n': int(sel.sum())}


def healpix_disc_stats(m: np.ndarray, ra_deg: float, dec_deg: float, r_deg: float) -> Dict:
    """Mean and rms of the HEALPix (RING, Galactic) pixels whose centres lie in an equatorial disc."""
    import healpy as hp
    nside = hp.npix2nside(m.size)
    rot = hp.Rotator(coord=['C', 'G'])
    th, ph = rot(np.pi / 2 - np.deg2rad(dec_deg), np.deg2rad(ra_deg))
    ipix = hp.query_disc(nside, hp.ang2vec(th, ph), np.deg2rad(r_deg), inclusive=False)
    v = m[ipix]
    return {'mean': float(v.mean()), 'rms': float(v.std()), 'n': int(ipix.size)}


def act_footprint_blocks(path: str, block: int):
    """Block means of an ACT coadd (Stokes I) and the blocks whose pixels are all observed."""
    drv = mtcb._driver()
    a = drv.read_map_intensity(path)
    obs = enmap.downgrade((a != 0).astype(np.float32), block)
    am = enmap.downgrade(a, block)
    del a
    return am, np.asarray(obs) > 0.999


def validate(entry: Dict, cfg: Dict, m_hp: np.ndarray, alm: np.ndarray, alm_eq: np.ndarray, omap, val: Dict) -> Dict:
    """Patch statistics, large-scale correlation with ACT and compact-source offsets (module docstring)."""
    import healpy as hp
    lmax = int(section(cfg, 'reprojection', DEFAULT_REPRO)['lmax'])
    out = {}
    nside = hp.npix2nside(m_hp.size)
    # 1. patches, raw and smoothed
    fl = gaussian_fl(val['smooth_fwhm_arcmin'], lmax)
    m_s = hp.alm2map(hp.almxfl(alm, fl), nside, lmax=lmax, verbose=False)
    dec_rng = [float(np.rad2deg(enmap.pix2sky(omap.shape, omap.wcs, [[0], [0]])[0][0])),
               float(np.rad2deg(enmap.pix2sky(omap.shape, omap.wcs, [[omap.shape[0] - 1], [0]])[0][0]))]
    lshape, lwcs = mtcb.car_band_geometry(float(val['lowres_pix_arcmin']), sorted(dec_rng))
    lo = mtcb.alm2map(hp.almxfl(alm_eq, fl), lshape, lwcs, out_dtype=np.float64)
    rows = []
    for ra, dec, r in val['patches']:
        hraw, craw = healpix_disc_stats(m_hp, ra, dec, r), car_disc_stats(omap, ra, dec, r)
        hs, cs = healpix_disc_stats(m_s, ra, dec, r), car_disc_stats(lo, ra, dec, r)
        rows.append({'ra': ra, 'dec': dec, 'r_deg': r, 'healpix_raw': hraw, 'car_raw': craw,
                     'healpix_smoothed': hs, 'car_smoothed': cs,
                     'rel_diff_rms_smoothed': cs['rms'] / hs['rms'] - 1.,
                     'diff_mean_smoothed_over_rms': (cs['mean'] - hs['mean']) / hs['rms'],
                     'rel_diff_rms_raw': craw['rms'] / hraw['rms'] - 1.,
                     'diff_mean_raw_over_rms': (craw['mean'] - hraw['mean']) / hraw['rms']})
    ok = all(abs(r_['rel_diff_rms_smoothed']) < val['max_rel_diff_smoothed']
             and abs(r_['diff_mean_smoothed_over_rms']) < val['max_rel_diff_smoothed'] for r_ in rows)
    out['patches'] = {'rows': rows, 'smooth_fwhm_arcmin': val['smooth_fwhm_arcmin'], 'pass': bool(ok)}
    del m_s, lo
    print(f"  validation patches: {'pass' if ok else 'FAIL'}")
    # 2. large-scale pattern against ACT, three rotations
    if val['act_large_scale_map']:
        am, obs = act_footprint_blocks(val['act_large_scale_map'], int(val['block']))
        L = int(val['corr_lmax'])
        alm_lo = hp.almxfl(alm, gaussian_fl(val['corr_fwhm_arcmin'], lmax))
        alm_lo = _truncate(alm_lo, lmax, L)
        dec_b, ra_b = am.posmap()
        gl = hp.Rotator(coord=['C', 'G'])
        corr = {}
        for name, a_rot in (('G->C (used)', rotate_alm_gal_to_equ(alm_lo, L)),
                            ('none', alm_lo),
                            ('C->G (inverse)', rotate_alm_gal_to_equ(alm_lo, L, inverse=True))):
            pm = mtcb.alm2map(a_rot, am.shape, am.wcs, out_dtype=np.float64)
            x, y = np.asarray(pm)[obs], np.asarray(am)[obs]
            corr[name] = float(np.corrcoef(x, y)[0, 1])
            th, ph = gl(np.pi / 2 - dec_b[obs], ra_b[obs])
            hb = np.abs(90. - np.rad2deg(th)) > val['min_abs_b_deg']
            corr[name + f", |b| > {val['min_abs_b_deg']:g}"] = float(np.corrcoef(x[hb], y[hb])[0, 1])
        out['large_scale'] = {'act_map': val['act_large_scale_map'], 'block_arcmin': abs(omap.wcs.wcs.cdelt[1]) * 60. * val['block'],
                              'corr_fwhm_arcmin': val['corr_fwhm_arcmin'], 'n_blocks': int(obs.sum()), 'pearson': corr,
                              'pass': bool(corr['G->C (used)'] > max(corr['none'], corr['C->G (inverse)']) + 0.3)}
        print(f"  validation large scale: {corr}")
    # 3. compact sources against the ACT map with sources
    if val['act_sources_map']:
        out['sources'] = source_offsets(omap, val)
        print(f"  validation sources: {out['sources']['summary']}")
    return out


def _truncate(alm: np.ndarray, lmax: int, L: int) -> np.ndarray:
    """alm (healpy order) of l_max lmax cut to l_max L."""
    import healpy as hp
    out = np.zeros(hp.Alm.getsize(L), dtype=np.complex128)
    for mm in range(L + 1):
        out[hp.Alm.getidx(L, np.arange(mm, L + 1), mm)] = alm[hp.Alm.getidx(lmax, np.arange(mm, L + 1), mm)]
    return out


def source_offsets(omap, val: Dict, act=None) -> Dict:
    """Offsets between bright isolated peaks of the reprojected map and the ACT map (module docstring); ``act``
    (same geometry) is read from val['act_sources_map'] if not given."""
    import healpy as hp
    from scipy import ndimage
    if act is None:
        act = mtcb._driver().read_map_intensity(val['act_sources_map'])
    pix = abs(omap.wcs.wcs.cdelt[1]) * 60.
    a = np.asarray(omap)
    hp_ = a - ndimage.uniform_filter(a, size=int(round(20. / pix)), mode='wrap')   # remove scales > 20'
    iso = int(round(val['isolation_arcmin'] / pix))
    mx = ndimage.maximum_filter(hp_, size=2 * iso + 1, mode='wrap')
    cand = (hp_ == mx)
    obs = ndimage.minimum_filter((np.asarray(act) != 0).astype(np.uint8), size=2 * iso + 1, mode='wrap').astype(bool)
    cand &= obs
    iy, ix = np.nonzero(cand)
    dec, ra = enmap.pix2sky(omap.shape, omap.wcs, [iy, ix])
    th, _ = hp.Rotator(coord=['C', 'G'])(np.pi / 2 - dec, ra)
    hb = np.abs(90. - np.rad2deg(th)) > val['min_abs_b_deg']
    iy, ix = iy[hb], ix[hb]
    order = np.argsort(hp_[iy, ix])[::-1][:int(val['n_sources'])]
    iy, ix = iy[order], ix[order]
    del hp_, mx, cand, obs
    h = int(np.ceil(val['stamp_arcmin'] / pix))
    rows = []
    for y, x in zip(iy, ix):
        ys, xs = slice(max(y - h, 0), y + h + 1), np.arange(x - h, x + h + 1) % a.shape[1]
        sp = a[ys][:, xs].astype(np.float64)
        sa = ndimage.gaussian_filter(np.asarray(act)[ys][:, xs].astype(np.float64), 1. / pix / 2.3548)
        yy, xx = np.mgrid[ys.start:ys.start + sp.shape[0], 0:sp.shape[1]]
        # Planck centroid over pixels above half the peak (background: stamp median)
        b = sp - np.median(sp)
        w = np.where(b > 0.5 * b.max(), b, 0.)
        cy, cx = (w * yy).sum() / w.sum(), (w * (xx - h)).sum() / w.sum() + x
        d0 = np.asarray(enmap.pix2sky(omap.shape, omap.wcs, [[cy], [cx]]))[:, 0]          # radians (dec, ra)
        # ACT: brightest pixel within the match radius of the Planck centroid
        pdec, pra = enmap.pix2sky(omap.shape, omap.wcs, [yy.ravel(), (xx.ravel() - h + x)])
        dist = mtcb.angular_distance(pdec, pra, d0[0], d0[1]) / ARCMIN
        inr = dist < val['match_radius_arcmin']
        k = np.argmax(np.where(inr, sa.ravel(), -np.inf))
        off = float(mtcb.angular_distance(pdec[k], pra[k], d0[0], d0[1]) / ARCMIN)
        # contrast of the ACT peak over the stamp beyond twice the match radius (median, 1.4826 MAD)
        outer = sa.ravel()[dist > 2. * val['match_radius_arcmin']]
        med = float(np.median(outer)) if outer.size else float(np.median(sa))
        mad = 1.4826 * float(np.median(np.abs(outer - med))) if outer.size else float(np.std(sa))
        contrast = float((sa.ravel()[k] - med) / (mad + 1e-30))
        rows.append({'ra': float(np.rad2deg(d0[1])), 'dec': float(np.rad2deg(d0[0])), 'offset_arcmin': off,
                     'act_contrast_sigma': contrast, 'planck_peak_uK': float(b.max())})
    del act
    offs = np.array([r['offset_arcmin'] for r in rows])
    con = np.array([r['act_contrast_sigma'] for r in rows])
    strong = con > 5.
    summ = {'n': len(rows), 'n_act_above_5sigma': int(strong.sum()),
            'median_offset_arcmin_strong': float(np.median(offs[strong])) if strong.any() else None,
            'p90_offset_arcmin_strong': float(np.percentile(offs[strong], 90)) if strong.any() else None,
            'frac_strong_within_1arcmin': float(np.mean(offs[strong] < 1.)) if strong.any() else None}
    return {'rows': rows, 'summary': summ, 'act_map': val.get('act_sources_map'),
            'pass': bool(strong.sum() >= 0.5 * len(rows) and summ['median_offset_arcmin_strong'] is not None
                         and summ['median_offset_arcmin_strong'] < val['max_median_offset_arcmin'])}


def validation_markdown(side: Dict) -> str:
    """The validation of one band as markdown."""
    v = side.get('validation', {})
    L = [f"# Reprojection of {side['tag']}\n", f"input {side['input']}; x {side['to_uK_factor']:.8g} -> uK_CMB; "
         f"lmax {side['reprojection']['lmax']}; timings {json.dumps(side['timing_s'], default=_json_default)}; "
         f"peak RSS {side.get('peak_rss_gb', side['peak_rss_gb_after_write']):.2f} GB\n"]
    if 'patches' in v:
        p = v['patches']
        L.append(f"## Patches (discs), HEALPix against CAR; smoothed: {p['smooth_fwhm_arcmin']}' Gaussian on both "
                 f"sides; {'PASS' if p['pass'] else 'FAIL'}\n")
        L.append("| RA | Dec | r [deg] | mean HEALPix raw | mean CAR raw | rms HEALPix raw | rms CAR raw | "
                 "rms rel. diff smoothed | mean diff / rms smoothed |\n|---|---|---|---|---|---|---|---|---|")
        for r in p['rows']:
            L.append(f"| {r['ra']} | {r['dec']} | {r['r_deg']} | {r['healpix_raw']['mean']:.6g} | "
                     f"{r['car_raw']['mean']:.6g} | {r['healpix_raw']['rms']:.6g} | {r['car_raw']['rms']:.6g} | "
                     f"{r['rel_diff_rms_smoothed']:+.2e} | {r['diff_mean_smoothed_over_rms']:+.2e} |")
    if 'large_scale' in v:
        s = v['large_scale']
        L.append(f"\n## Large-scale pattern against {s['act_map']} ({s['block_arcmin']}' blocks, {s['n_blocks']} "
                 f"observed; Planck smoothed {s['corr_fwhm_arcmin']}'): {'PASS' if s['pass'] else 'FAIL'}\n")
        for k, c in s['pearson'].items():
            L.append(f"- rotation {k}: Pearson r = {c:.4f}")
    if 'sources' in v:
        s = v['sources']
        L.append(f"\n## Compact sources against {s['act_map']}: {json.dumps(s['summary'])}; "
                 f"{'PASS' if s['pass'] else 'FAIL'}\n")
        L.append("| RA | Dec | offset ['] | ACT contrast [sigma] | Planck peak [uK] |\n|---|---|---|---|---|")
        for r in s['rows']:
            L.append(f"| {r['ra']:.4f} | {r['dec']:.4f} | {r['offset_arcmin']:.2f} | {r['act_contrast_sigma']:.1f} | "
                     f"{r['planck_peak_uK']:.4g} |")
    return '\n'.join(L) + '\n'


##################################################################################
# main

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    parser.add_argument('-p', '--path2config', required=True, help='configs/tsz/planck_car.yaml')
    parser.add_argument('--freq', nargs='+', default=None, help='only these bands (f353 f545 f857)')
    parser.add_argument('--dry-run', action='store_true', help='print inputs and outputs and exit')
    parser.add_argument('--skip-existing', action='store_true', help='skip bands whose map and sidecar exist')
    parser.add_argument('--no-validate', action='store_true', help='skip the validation')
    args = parser.parse_args(argv)
    path = os.path.abspath(args.path2config)
    cfg = load_config(path)
    print(f"config {path}; arguments {vars(args)}")
    plan = build_plan(cfg, args.freq)
    n_missing = print_plan(cfg, plan)
    if args.dry_run:
        return 1 if n_missing else 0
    if n_missing:
        raise FileNotFoundError(f"{n_missing} missing inputs (see above)")
    for e in plan:
        if args.skip_existing and can_skip(e, require_validation=not args.no_validate):
            print(f"skip {e['out_path']}: exists with a sidecar saying validation PASS")
            continue
        if args.skip_existing and os.path.isfile(e['sidecar']):
            print(f"not skipped: {e['sidecar']} does not record a passed validation; remaking {e['tag']}")
        try:
            process(e, cfg, config_path=path, validate_maps=not args.no_validate)
        except ValidationFailed as err:
            print(f"ERROR: {err}", file=sys.stderr)
            return 3
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
