"""
make_tsz_common_beam_maps.py
Reconvolve single-frequency ACT DR6.02 maps (Stokes I), NILC y maps and reprojected Planck maps from their own beam to a common target beam.

    python -u make_tsz_common_beam_maps.py -p configs/tsz/common_beam_pilot.yaml [--map-index i ...]
        [--dry-run] [--skip-existing]                      # make the maps (one srun step per map)
    python -u make_tsz_common_beam_maps.py -p CONFIG --report             # beam tables (login node)
    python -u make_tsz_common_beam_maps.py -p CONFIG --synthetic-report   # 2-D ringing test (login node)
    python -u make_tsz_common_beam_maps.py -p CONFIG --map-index i --validate   # bright sources (job)

Method (NOTES/tsz/design_phase1.md, component B). On the curved sky,
``a_lm -> a_lm F_l`` with ``F_l = B_out(l) / B_in(l)`` and ``B_out(l) = B_target(l) T(l)``:

- ``B_in``: the map's own beam, the ACT ``jitter_cmb`` night beam of its array (pa5 for the f090
  and f150 coadds, pa4 for f220; ``beam_in`` in tsz_maps.common_beam_spec selects a day beam
  instead), normalised to 1 at l = 0, extended beyond the file's l_max by the Gaussian tail of
  checks/tsz_beam_day_night.py (``extend``). Day beams are built by that script's ``day_beams``
  ('ratio' variant).
- Route N (the DR6.02 NILC y maps, 2-D, unit Compton-y, the same 0.5' full-ring geometry as the
  coadds): ``B_in`` is a Gaussian, ``tsz_maps.CB_N_FWHM_IN`` = 1.6' by default (``beam_in: {kind:
  gauss, fwhm}``), ``exp(-l^2 sigma^2 / 2)`` as the Gaussian target; ``B_target`` and ``T`` are the
  route S ones, so a route N map and a route S map with the same target have the same ``B_out``
  (for the default Gaussian target F = T; for the f090 band target F = B_f090 / G_1.6). The
  output's pixel window is whatever the y map carries (the DR6.02 NILC README does not say); an
  existing output with other parameters (header ``CB*`` cards) is not replaced.
- Route P (the Planck PR3 HFI maps on the ACT geometry, make_tsz_planck_car.py; 2-D, micro-K_CMB): as
  route N, with a Gaussian ``B_in`` of the band's effective FWHM (``tsz_maps.PLANCK_FWHM_ARCMIN``,
  Planck 2018 III Table 12). The reprojected maps are band-limited at their reprojection l_max (6143):
  above it they carry no power, so their B_out is B_target T there only nominally (header ``PLLMAX``).
  Their pixel window is the HEALPix one, part of the effective beam (``CBPIXWIN``).
- ``B_target``: a Gaussian of the given FWHM, or another band's night beam (same reader).
- ``T``: a cosine roll-off from 1 at l_start to 0 at l_end (or none), the SAME for every band, so
  that all bands end with the same beam ``B_out``; ``B_out`` is written next to each map
  (``{tag}_beam.txt``). With the default Gaussian target, ``B_out`` is not a 1.6' Gaussian: use
  the sidecar, not the nominal FWHM, for anything that needs the beam (``--report`` gives the size
  of the difference for the v2 filter).
- The pixel window: the beam files exclude it and the ratio does not touch it, so the output keeps
  the 0.5' CAR pixel window of the input, as the y maps and the kSZ map do.
- Power above l_max is not computed (alm truncated); with the default filters ``B_out`` is zero or
  below 1e-4 there, so the cut makes no ringing of its own.
- Edges: no apodisation and no extension. The map is zero outside its rows and its footprint, and
  is transformed as it is; unobserved (exactly zero) and non-finite pixels are set to zero before
  the transform and back to zero after it (``reconvolution.rezero_unobserved``). ``--report`` and
  ``--synthetic-report`` give how far an edge or a bright source rings.

pixell 0.17.2 (as installed in rhliu_tSZ): libsharp SHTs (``pixell.sharp``, OpenMP threads from
``OMP_NUM_THREADS``; no ducc0). ``curvedsky.map2alm`` needs quadrature weights and finds them with
``match_predefined_minfo``, which fails on the ACT geometry (the poles fall on pixel edges and its
rounding tries 21601-21603 rings, not the 21600 Fejer-1 rings the map is on; it raises
ShapeError unless ``tweak=True``, which shifts the rings by up to 0.85 pixel). This script builds
the exact Fejer-1 / Clenshaw-Curtis ``map_info`` itself (quadrature_minfo) and calls
``curvedsky.map2alm_raw`` / ``alm2map_raw`` with it; the map must cover full rings in RA.

Config keys (configs/tsz/common_beam_*.yaml):

- ``output.root``: every file written lies inside it (``$TSZ``).
- ``map_defaults``: keys merged into every map of a route (as in make_tsz_stacks_yaml.py).
- ``common_beam_defaults``: keys merged into every map's ``common_beam`` (map keys win), e.g.
  ``root`` (the folder of the reconvolved maps) and ``beam_root`` (the DR6.02 ``beams/`` folder).
- ``maps``: route S or route N map configs, each with a ``common_beam`` (tsz_maps.common_beam_spec).
- ``reconvolution``: ``sht_dtype`` (float64), ``rezero_unobserved`` (true).
- ``report``: ``tapers`` (list of [l_start, l_end] compared for a Gaussian target),
  ``noise_ratios`` (F values whose l is listed).
- ``synthetic``: ``scale`` (pixel = 0.5' x scale), ``dec_range_deg``, ``seed``.
- ``validate``: ``n_sources``, ``min_peak_uK``, ``isolation_arcmin``, ``edge_arcmin``,
  ``stamp_arcmin``, ``fit_radius_arcmin``, ``bin_arcmin``, ``max_resid_frac``, optional
  ``mask: {path, min}``.

Output per map: ``{common_beam.root}/{tag}.fits`` (2-D Stokes I, float32, input WCS, every
parameter in the header, ``CB*`` keys) and ``{tag}_beam.txt`` (ell, B_out, B_in, B_target, T, F),
temp-then-replace. The input maps are only read.

    python -u make_tsz_common_beam_maps.py -p CONFIG --compare-sidecars   # route N against route S (login node)

compares the written sidecars of the route-N maps of CONFIG with those of the route-S night maps
of the same target (``compare_sidecars``): B_out must be equal.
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
from typing import Optional

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(HERE, 'checks'))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import yaml  # noqa: E402
from astropy.io import fits  # noqa: E402
from pixell import curvedsky, enmap, sharp, utils as putils, wcsutils  # noqa: E402

import tsz_maps  # noqa: E402
import tsz_beam_day_night as bd  # noqa: E402  (beam readers, Gaussian tail, Hankel transform)

ARCMIN = np.pi / 180. / 60.
KEEP_CARDS = ('TELESCOP', 'INSTRUME', 'RELEASE', 'SEASON', 'PATCH', 'FREQ', 'ACTTAGS', 'BUNIT')
KEEP_CARDS_N = ('DEPROJ',)   # also kept for route N (the NILC deprojection); the coadds have no DEPROJ
# also kept for route P: the reprojection's cards (make_tsz_planck_car.py)
KEEP_CARDS_P = ('PLFREQ', 'PLINMAP', 'PLUNITIN', 'PLCONV', 'PLCONVRI', 'PLLMAX', 'PLITER', 'PLROT', 'PLFWHM')
# header cards that identify a written map: an existing output whose cards differ is not replaced
# (route N, process); CBINMTIM is compared to 1 ms
IDENTITY_CARDS = ('CBTAG', 'CBINMAP', 'CBINSIZE', 'CBINMTIM', 'CBTARGET', 'CBFWHM', 'CBBAND', 'CBTGTFIL', 'CBLMAX',
                  'CBTAPLO', 'CBTAPHI', 'CBBINKND', 'CBBINFWH', 'CBDTYPE', 'CBREZERO')
DEFAULT_COMPARE = {'S': {'data': 'act-planck', 'time': 'night', 'sources': 'map_srcfree', 'granularity': 'coadd'},
                   'freqs': ['f090', 'f150', 'f220'], 'b_in_from': {'target': 'gauss', 'fwhm': 1.6},
                   'rtol_beam_file': 1e-9}
DEFAULT_RECON = {'sht_dtype': 'float64', 'rezero_unobserved': True}
DEFAULT_REPORT = {'tapers': [[6400, 11400], [8400, 11400], [9400, 11400], [10000, 13000], [12000, 15000]],
                  'noise_ratios': [2, 5, 10, 50]}
DEFAULT_SYNTH = {'scale': 8, 'dec_range_deg': [-30., 30.], 'seed': 1}
DEFAULT_VALIDATE = {'n_sources': 300, 'min_peak_uK': 1000., 'isolation_arcmin': 10., 'edge_arcmin': 20.,
                    'stamp_arcmin': 12., 'annulus_arcmin': [10., 12.], 'aperture_arcmin': [2., 4., 6., 8.], 'fit_radius_arcmin': 3., 'bin_arcmin': 0.25, 'max_resid_frac': 0.2,
                    'mask': None}


##################################################################################
# beams

def night_beam_path(beam_root: str, array: str, freq: str) -> str:
    """The DR6.02 night ``jitter_cmb`` coadd beam of an array and band."""
    return os.path.join(beam_root, 'main_beams', 'nominal', f'coadd_{array}_{freq}_night_beam_tform_jitter_cmb.txt')


def day_beam_path(beam_root: str, array: str, freq: str, region: str) -> str:
    """The DR6.02 daytime beam file of an array, band and region."""
    return os.path.join(beam_root, 'daytime_beams', f'beam_full_{array}_{freq}_{region}_beam.txt')


def read_beam_file(path: str):
    """An ACT harmonic beam file: (ell, B_ell, first header line). Same columns as
    checks/tsz_beam_day_night.read_night (ell, B, error modes)."""
    if not os.path.isfile(path):
        raise FileNotFoundError(f"no beam file {path}")
    d = np.loadtxt(path, ndmin=2)
    with open(path) as f:
        head = f.readline().strip()
    if d[0, 0] != 0 or np.any(np.diff(d[:, 0]) != 1):
        raise ValueError(f"{path}: ell must run 0, 1, 2, ...")
    return d[:, 0], d[:, 1], head


def _extended(ell: np.ndarray, b: np.ndarray, lmax: int) -> np.ndarray:
    """b / b[0] on 0..lmax, with the Gaussian tail of tsz_beam_day_night.extend beyond the file."""
    return bd.extend(ell, b / b[0], max(int(lmax), int(ell[-1])))[:int(lmax) + 1]


def input_beam(spec: dict, lmax: int):
    """The map's own beam B_in on 0..lmax and a description (file, its ell_max, kind).

    A route N map's Gaussian input beam (kind 'gauss') is ``exp(-l^2 sigma^2 / 2)``, as the
    Gaussian target (target_beam); it has no file, so ``file_ell_max`` is None.
    """
    bi = spec['beam_in']
    if bi['kind'] == 'gauss':
        return bd.gaussian_bl(bi['fwhm'], lmax), {'kind': 'gauss', 'fwhm_arcmin': bi['fwhm'], 'file_ell_max': None}
    path = night_beam_path(spec['beam_root'], bi['array'], spec['freq'])
    ell, b, head = read_beam_file(path)
    info = {'kind': bi['kind'], 'array': bi['array'], 'night_file': path, 'night_header': head,
            'file_ell_max': int(ell[-1])}
    if bi['kind'] == 'night':
        return _extended(ell, b, lmax), info
    dpath = day_beam_path(spec['beam_root'], bi['array'], spec['freq'], bi['region'])
    day, dhead = bd.read_day_file(dpath)
    if day is None:
        raise FileNotFoundError(f"no day beam file {dpath}")
    if lmax > bd.ELL_EXT:
        raise ValueError(f"lmax {lmax} > {bd.ELL_EXT}, the range of tsz_beam_day_night.day_beams")
    beams, _ = bd.day_beams(ell, b, day)
    info.update(region=bi['region'], variant=bi['variant'], day_file=dpath, day_header=dhead,
                file_ell_max=int(min(ell[-1], day[-1, 0])))
    return beams[bi['variant']][:lmax + 1], info


def target_beam(spec: dict, lmax: int):
    """B_target on 0..lmax and a description.

    The Gaussian is ``exp(-l^2 sigma^2 / 2)`` (l squared, as tsz_beam_day_night.gaussian_bl),
    not ``exp(-l (l + 1) sigma^2 / 2)``; for 1.6' the two differ by 2.2e-4 (relative) at
    l = 11400, less below.
    """
    if spec['target'] == 'gauss':
        return bd.gaussian_bl(spec['fwhm'], lmax), {'kind': 'gauss', 'fwhm_arcmin': spec['fwhm']}
    path = night_beam_path(spec['beam_root'], spec['target_array'], spec['band'])
    ell, b, head = read_beam_file(path)
    return _extended(ell, b, lmax), {'kind': 'band', 'band': spec['band'], 'array': spec['target_array'],
                                     'file': path, 'header': head, 'file_ell_max': int(ell[-1])}


def effective_fwhm(bl: np.ndarray, r_max: float = 6., dr: float = 0.002) -> float:
    """FWHM [arcmin] of the real-space profile of a beam B_l (flat-sky Hankel transform of
    tsz_beam_day_night, no pixel window), by linear interpolation at half the peak."""
    for _ in range(6):
        r = np.arange(0., r_max, dr)
        prof = bd.hankel(np.asarray(bl)[None, :], r_arcmin=r)[0]
        i = int(np.argmax(prof < 0.5 * prof[0]))
        if i > 0:
            return float(2 * np.interp(0.5 * prof[0], [prof[i], prof[i - 1]], [r[i], r[i - 1]]))
        r_max, dr = 4 * r_max, 4 * dr
    raise ValueError("the beam profile does not fall to half its peak")


def cos_taper(lmax: int, taper) -> np.ndarray:
    """1 up to l_start, 0.5 (1 + cos(pi (l - l_start) / (l_end - l_start))) between, 0 from l_end."""
    ell = np.arange(lmax + 1, dtype=float)
    if taper is None:
        return np.ones(lmax + 1)
    a, b = taper
    x = np.clip((ell - a) / (b - a), 0., 1.)
    return 0.5 * (1. + np.cos(np.pi * x))


def harmonic_filter(spec: dict) -> dict:
    """F_l = B_target T / B_in on 0..lmax, with B_in, B_target, T, B_out and a description.

    Raises:
        ValueError: If B_in is not positive where F is needed.
    """
    lmax = spec['lmax']
    b_in, in_info = input_beam(spec, lmax)
    b_t, t_info = target_beam(spec, lmax)
    T = cos_taper(lmax, spec['taper'])
    b_out = b_t * T
    need = b_out != 0
    if np.any(b_in[need] <= 0):
        raise ValueError("the input beam is not positive where the target is not zero")
    F = np.zeros(lmax + 1)
    F[need] = b_out[need] / b_in[need]
    if in_info['file_ell_max'] is None:                     # an analytic (Gaussian) input beam
        extrap = []
    else:
        extrap = np.nonzero(need & (np.arange(lmax + 1) > in_info['file_ell_max']))[0]
    if spec['target'] == 'band' and t_info['file_ell_max'] < lmax:
        t_extrap = [t_info['file_ell_max'] + 1, lmax]
    else:
        t_extrap = None
    return {'ell': np.arange(lmax + 1), 'F': F, 'B_in': b_in, 'B_target': b_t, 'T': T, 'B_out': b_out,
            'fwhm_eff_arcmin': effective_fwhm(b_out),
            'beam_in': in_info, 'target': t_info,
            'divides_extrapolated': None if len(extrap) == 0 else [int(extrap[0]), int(extrap[-1])],
            'target_extrapolated': t_extrap}


##################################################################################
# spherical harmonic transforms on full-ring CAR maps

def quadrature_minfo(shape, wcs):
    """libsharp map_info with exact quadrature weights for a CAR geometry whose rows run north to
    south and whose columns run west to east (increasing RA) over full rings.

    Replaces pixell 0.17.2's curvedsky.match_predefined_minfo, which miscounts the rings when the
    poles fall on pixel edges (module docstring). The rows must sit on the Fejer-1 rings (poles on
    pixel edges, as ACT DR6) or on the Clenshaw-Curtis rings (poles on pixel centres) of the
    full sky to 1e-6 pixel.

    Raises:
        ValueError: For a non-CAR geometry, partial rings or rows on neither ring set.
    """
    if not wcsutils.is_cyl(wcs):
        raise ValueError("quadrature_minfo needs a cylindrical (CAR) geometry")
    ntheta, nphi = shape[-2:]
    dphi, dtheta = np.abs(wcs.wcs.cdelt) * np.pi / 180.
    if putils.nint(2 * np.pi / dphi) != nphi or not np.isclose(nphi * dphi, 2 * np.pi, rtol=1e-9):
        raise ValueError(f"the map must cover full rings in RA: {nphi} pixels of {dphi / ARCMIN:.6g}'")
    if wcs.wcs.cdelt[0] < 0 or wcs.wcs.cdelt[1] > 0:
        raise ValueError("quadrature_minfo needs rows north to south and RA increasing (flip first)")
    theta = np.pi / 2 - enmap.pix2sky(shape, wcs, [np.arange(ntheta), np.zeros(ntheta)])[0]
    phi0 = enmap.pix2sky(shape, wcs, [0, 0])[1]
    ny = putils.nint(np.pi / dtheta)
    for full in (sharp.map_info_fejer1(ny, nphi, phi0), sharp.map_info_clenshaw_curtis(ny + 1, nphi, phi0)):
        i1 = int(np.argmin(np.abs(full.theta - theta[0])))
        if i1 + ntheta > full.theta.size:
            continue
        if np.max(np.abs(full.theta[i1:i1 + ntheta] - theta)) < 1e-6 * dtheta:
            i2 = i1 + ntheta
            return sharp.map_info(full.theta[i1:i2], full.nphi[i1:i2], full.phi0[i1:i2],
                                  full.offsets[i1:i2] - full.offsets[i1], full.stride[i1:i2], full.weight[i1:i2])
    raise ValueError("the rows are on neither the Fejer-1 nor the Clenshaw-Curtis rings of the full sky")


def sharp_layout(shape, wcs):
    """(slice that orders a map north to south and west to east, its map_info)."""
    sl = (slice(None, None, -1) if wcs.wcs.cdelt[1] > 0 else slice(None),
          slice(None, None, -1) if wcs.wcs.cdelt[0] < 0 else slice(None))
    fshape, fwcs = enmap.slice_geometry(shape[-2:], wcs, sl)
    return sl, quadrature_minfo(fshape, fwcs)


def map2alm(imap, lmax: int, sht_dtype=np.float64) -> np.ndarray:
    """alm (lmax, complex) of a 2-D full-ring CAR map, with exact quadrature (quadrature_minfo)."""
    sl, minfo = sharp_layout(imap.shape, imap.wcs)
    tmap = np.ascontiguousarray(np.asarray(imap)[sl], dtype=sht_dtype)
    ainfo = sharp.alm_info(int(lmax))
    alm = np.zeros(ainfo.nelem, np.result_type(sht_dtype, 1j))
    curvedsky.map2alm_raw(tmap, alm, minfo, ainfo, spin=0)
    return alm


def alm2map(alm: np.ndarray, shape, wcs, sht_dtype=np.float64, out_dtype=np.float32):
    """Map of the geometry (shape, wcs) from alm (inverse of map2alm)."""
    sl, minfo = sharp_layout(shape, wcs)
    ainfo = sharp.alm_info(nalm=alm.shape[-1])
    tmap = np.zeros(tuple(shape[-2:]), sht_dtype)
    curvedsky.alm2map_raw(alm, tmap, ainfo, minfo, spin=0)
    out = enmap.empty(tuple(shape[-2:]), wcs, out_dtype)
    out[sl] = tmap
    return out


def reconvolve(imap, lfilter: np.ndarray, lmax: int, sht_dtype=np.float64, out_dtype=np.float32):
    """alm2map(F_l map2alm(imap)) on the curved sky, alm up to lmax; one map-sized work buffer.

    Args:
        imap: 2-D enmap on full rings (CAR).
        lfilter: F_l on 0..lmax (or longer; truncated).
        lmax: Highest multipole kept.
        sht_dtype: Precision of the transforms (float64 or float32).
        out_dtype: dtype of the returned map.
    """
    lmax = int(lmax)
    if len(lfilter) < lmax + 1:
        raise ValueError(f"filter of length {len(lfilter)} for lmax {lmax}")
    sl, minfo = sharp_layout(imap.shape, imap.wcs)
    tmap = np.ascontiguousarray(np.asarray(imap)[sl], dtype=sht_dtype)
    ainfo = sharp.alm_info(lmax)
    alm = np.zeros(ainfo.nelem, np.result_type(sht_dtype, 1j))
    curvedsky.map2alm_raw(tmap, alm, minfo, ainfo, spin=0)
    ainfo.lmul(alm, np.ascontiguousarray(lfilter[:lmax + 1], dtype=np.float64), alm)   # in place
    curvedsky.alm2map_raw(alm, tmap, ainfo, minfo, spin=0)
    del alm
    out = enmap.empty(imap.shape[-2:], imap.wcs, out_dtype)
    out[sl] = tmap
    return out


def memory_estimate_gb(npix: int, lmax: int, sht_dtype=np.float64) -> dict:
    """Arrays held at the peak of one map (bytes / 1e9): float32 input, the work buffer, alm,
    float32 output, the unobserved-pixel mask. Not included: libsharp's buffers, the interpreter
    (about 0.25 GB in the strip tests) and transient copies made by the FITS reader."""
    itm = np.dtype(sht_dtype).itemsize
    nalm = (lmax + 1) * (lmax + 2) // 2
    parts = {'input_f32': 4 * npix, 'work': itm * npix, 'alm': 2 * itm * nalm, 'output_f32': 4 * npix,
             'mask': npix}
    parts = {k: v / 1e9 for k, v in parts.items()}
    parts['total'] = sum(parts.values())
    return parts


##################################################################################
# config and plan

def load_config(path: str) -> dict:
    """Read and check a common-beam config."""
    with open(path) as f:
        cfg = yaml.safe_load(f)
    for section in ('output', 'maps'):
        if section not in cfg:
            raise ValueError(f"{path}: no '{section}' section")
    if not os.path.isabs(cfg['output']['root']):
        raise ValueError(f"output.root must be absolute, got {cfg['output']['root']}")
    return cfg


def section(cfg: dict, name: str, defaults: dict) -> dict:
    """A config section with its defaults filled; unknown keys raise."""
    got = cfg.get(name) or {}
    extra = set(got) - set(defaults)
    if extra:
        raise ValueError(f"section '{name}' has unknown keys {sorted(extra)}")
    out = copy.deepcopy(defaults)
    out.update(got)
    return out


def map_configs(cfg: dict) -> list:
    """Map configs with ``map_defaults`` of their route and ``common_beam_defaults`` merged in."""
    defaults = cfg.get('map_defaults', {}) or {}
    cb_defaults = cfg.get('common_beam_defaults', {}) or {}
    out = []
    for m in cfg['maps']:
        merged = dict(defaults.get(m.get('route'), {}) or {})
        merged.update(m)
        if merged.get('route') not in ('S', 'N', 'P') or not isinstance(merged.get('common_beam'), dict):
            raise ValueError(f"every map needs route S, N or P and a common_beam dict: {m}")
        cb = dict(cb_defaults)
        cb.update(merged['common_beam'])
        merged['common_beam'] = cb
        out.append(merged)
    return out


def build_plan(cfg: dict, map_indices=None) -> list:
    """One entry per map: input and output paths and tags, the resolved common_beam.

    Raises:
        ValueError: On duplicate output tags, an unknown index, or an output outside output.root.
    """
    entries = []
    for i, m in enumerate(map_configs(cfg)):
        native = {k: v for k, v in m.items() if k != 'common_beam'}
        in_path, unit, in_tag = tsz_maps.resolve_map(native, check_exists=False)
        out_path, _, out_tag = tsz_maps.resolve_map(m, check_exists=False)
        spec = tsz_maps.common_beam_spec(m)
        if not spec['identity']:
            if spec['beam_root'] is None:
                raise ValueError(f"map {i} ({out_tag}): common_beam needs beam_root")
            tsz_maps.check_inside(out_path, cfg['output']['root'])
            if os.path.realpath(out_path) == os.path.realpath(in_path):
                raise ValueError(f"map {i}: output {out_path} is the input")
        entries.append(dict(index=i, map_cfg=m, in_path=in_path, in_tag=in_tag, unit=unit, out_path=out_path,
                            out_tag=out_tag, spec=spec,
                            beam_path=tsz_maps.common_beam_sidecar(m)))
    tags = [e['out_tag'] for e in entries]
    if len(set(tags)) != len(tags):
        raise ValueError(f"duplicate output tags in the config: {tags}")
    if map_indices is not None:
        bad = [i for i in map_indices if not 0 <= i < len(entries)]
        if bad:
            raise ValueError(f"--map-index {bad}: the config has {len(entries)} maps")
        entries = [entries[i] for i in map_indices]
    return entries


def beam_files(entry: dict) -> list:
    """The beam files a map reads."""
    spec = entry['spec']
    bi = spec['beam_in']
    out = [] if bi['kind'] == 'gauss' else [night_beam_path(spec['beam_root'], bi['array'], spec['freq'])]
    if bi['kind'] == 'day':
        out.append(day_beam_path(spec['beam_root'], bi['array'], spec['freq'], bi['region']))
    if spec['target'] == 'band':
        out.append(night_beam_path(spec['beam_root'], spec['target_array'], spec['band']))
    return out


def print_plan(cfg: dict, entries: list) -> int:
    """Print every input and output with EXISTS/MISSING; returns the number of missing inputs."""
    def status(path):
        return 'EXISTS' if os.path.isfile(path) else 'MISSING'
    n_missing = 0
    print(f"output root: {cfg['output']['root']}")
    for e in entries:
        spec = e['spec']
        s = status(e['in_path'])
        n_missing += s == 'MISSING'
        print(f"map {e['index']}: [{s}] input {e['in_tag']}: {e['in_path']}")
        if spec['identity']:
            print(f"    identity: {e['out_tag']} is the native map (target = its own beam, no taper); nothing to write")
            continue
        for path in beam_files(e):
            s = status(path)
            n_missing += s == 'MISSING'
            print(f"    [{s}] beam {path}")
        params = {k: spec[k] for k in ('target', 'fwhm', 'band', 'lmax', 'taper', 'beam_in')}
        print(f"    {json.dumps(params)}")
        if all(os.path.isfile(p) for p in beam_files(e)):
            print(f"    output beam B_target T: FWHM {harmonic_filter(spec)['fwhm_eff_arcmin']:.3f}' "
                  f"(no pixel window; sidecar {os.path.basename(e['beam_path'])})")
        if os.path.isfile(e['in_path']):
            shape, _ = enmap.read_map_geometry(e['in_path'])
            mem = memory_estimate_gb(int(np.prod(shape[-2:])), spec['lmax'])
            print(f"    input shape {tuple(shape)}; arrays at the peak {mem['total']:.1f} GB "
                  f"(+ libsharp buffers; float64 transforms)")
        st = 'exists, would be replaced' if os.path.isfile(e['out_path']) else 'new'
        if st != 'new' and spec['beam_in']['kind'] == 'gauss':
            diff = existing_differs(e, section(cfg, 'reconvolution', DEFAULT_RECON))
            st = (f"exists with other parameters {diff}: would be REFUSED" if diff else
                  'exists with the same parameters, would be replaced')
        print(f"    [{st}] output {e['out_tag']}: {e['out_path']}")
        print(f"    [{'exists' if os.path.isfile(e['beam_path']) else 'new'}] beam sidecar {e['beam_path']}")
    print(f"{len(entries)} maps, {sum(not e['spec']['identity'] for e in entries)} to write, {n_missing} missing inputs")
    return n_missing


##################################################################################
# writing

def write_fits_atomic(path: str, root: str, omap, cards: list) -> None:
    """Write a 2-D map with extra header cards through a temp file in the same folder."""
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


def write_beam_sidecar(path: str, root: str, filt: dict, meta: dict) -> None:
    """``ell B_out B_in B_target T F`` with the metadata as a JSON header line."""
    tsz_maps.check_inside(path, root)
    cols = np.column_stack([filt['ell'], filt['B_out'], filt['B_in'], filt['B_target'], filt['T'], filt['F']])
    head = (json.dumps(meta) + '\ncolumns: ell, B_out = B_target T (the beam of the output map, normalised to 1 '
            'at ell = 0, no pixel window), B_in, B_target, T, F = B_out / B_in')
    tmp = f"{path}.tmp-{os.getpid()}"
    with open(tmp, 'w') as f:
        np.savetxt(f, cols, fmt=['%d'] + ['%.10e'] * 5, header=head)
    os.replace(tmp, path)


def header_cards(entry: dict, filt: dict, recon: dict, extra: dict) -> list:
    """FITS cards (key, value, comment) with every parameter of the reconvolution."""
    spec = entry['spec']
    bi = spec['beam_in']
    taper = spec['taper']
    ext = filt['divides_extrapolated']
    text = lambda v: 'none' if v is None else str(v)  # noqa: E731
    gauss_in = bi['kind'] == 'gauss'                      # route N: a 2-D y map with a Gaussian beam
    cards = [
        ('CBTAG', entry['out_tag'], ''),
        ('CBINTAG', entry['in_tag'], ''),
        ('CBINMAP', entry['in_path'], ''),
        ('CBINSIZE', extra['in_size'], 'input file size [bytes]'),
        ('CBINMTIM', extra['in_mtime'], 'input file mtime [s]'),
        ('CBSTOKES', 'none', '2-D map (no Stokes axis)') if gauss_in else ('CBSTOKES', 'I', 'Stokes I only'),
        ('CBTARGET', spec['target'], 'target beam: gauss or band'),
        ('CBFWHM', text(spec['fwhm']), 'Gaussian target FWHM [arcmin]'),
        ('CBFWHMEF', round(filt['fwhm_eff_arcmin'], 4), 'FWHM of B_out [arcmin], no pixel window'),
        ('CBBAND', text(spec['band']), 'band whose night beam is the target'),
        ('CBTARRAY', text(spec['target_array']), 'array of the target beam'),
        ('CBTGTFIL', text(filt['target'].get('file')), ''),
        ('CBLMAX', spec['lmax'], 'highest multipole kept'),
        ('CBTAPER', 'cosine' if taper is not None else 'none', 'taper of B_out = B_target T'),
        ('CBTAPLO', text(None if taper is None else taper[0]), 'taper: T = 1 up to this ell'),
        ('CBTAPHI', text(None if taper is None else taper[1]), 'taper: T = 0 from this ell'),
        ('CBBINKND', bi['kind'], 'input beam: Gaussian' if gauss_in else 'input beam: night or day'),
        ('CBBINARR', text(bi.get('array')), 'array of the input beam'),
        ('CBBINREG', text(bi.get('region')), 'day beam region'),
        ('CBBINVAR', text(bi.get('variant')), 'day beam variant (checks/tsz_beam_day_night)'),
        ('CBBINFIL', 'none' if gauss_in else filt['beam_in'].get('day_file', filt['beam_in']['night_file']), ''),
        ('CBBINLMX', text(filt['beam_in']['file_ell_max']) if gauss_in else filt['beam_in']['file_ell_max'],
         'ell_max of the input beam file'),
        ('CBEXTRAP', 'none' if ext is None else f"{ext[0]}-{ext[1]}", 'ell where F divides by the Gaussian-tail beam'),
        ('CBTEXTRP', 'none' if filt['target_extrapolated'] is None else
         '{}-{}'.format(*filt['target_extrapolated']), 'ell where the band target is the Gaussian tail'),
        ('CBBEAM', os.path.basename(entry['beam_path']), ''),
        (('CBPIXWIN', 'unchanged', 'HEALPix 2048 pixwin, part of the effective beam')
         if entry['map_cfg'].get('route') == 'P' else
         ('CBPIXWIN', 'unchanged', "the y map's own (README silent)")) if gauss_in else
        ('CBPIXWIN', 'unchanged', 'the input pixel window stays (beams exclude it)'),
        ('CBDTYPE', recon['sht_dtype'], 'precision of the transforms'),
        ('CBREZERO', bool(recon['rezero_unobserved']), 'unobserved input pixels set to 0 in the output'),
        ('CBNBAD', extra['n_nonfinite'], 'non-finite input pixels (set to 0)'),
        ('CBNZERO', extra['n_unobserved'], 'unobserved (0 or non-finite) input pixels'),
        ('CBSHT', 'pixell 0.17.2 libsharp, exact Fejer-1/CC weights', ''),
        ('CBSCRIPT', os.path.basename(__file__), ''),
        ('CBCONFIG', text(extra.get('config_path')), ''),
        ('CBGIT', text(extra.get('git_commit')), ''),
        ('CBDIRTY', text(extra.get('git_dirty')), 'worktree had uncommitted changes'),
        ('CBHOST', socket.gethostname(), ''),
        ('CBDATE', extra['timestamp'], 'UTC'),
        ('CBELAPS', round(extra['elapsed_s'], 1), 'wall time of read + transforms [s]'),
    ]
    if gauss_in:
        i = [c[0] for c in cards].index('CBBINLMX') + 1
        cards.insert(i, ('CBBINFWH', bi['fwhm'], 'FWHM of the Gaussian input beam [arcmin]'))
    return cards


def identity_values(entry: dict, recon: dict) -> dict:
    """The values of IDENTITY_CARDS, in that order, that a map written now would carry (no map is read)."""
    spec = entry['spec']
    taper = spec['taper']
    st = os.stat(entry['in_path'])
    text = lambda v: 'none' if v is None else str(v)  # noqa: E731
    target_file = (night_beam_path(spec['beam_root'], spec['target_array'], spec['band'])
                   if spec['target'] == 'band' else None)               # target_beam's 'file'
    values = {'CBTAG': entry['out_tag'], 'CBINMAP': entry['in_path'], 'CBINSIZE': int(st.st_size),
              'CBINMTIM': float(st.st_mtime), 'CBTARGET': spec['target'], 'CBFWHM': text(spec['fwhm']),
              'CBBAND': text(spec['band']), 'CBTGTFIL': text(target_file), 'CBLMAX': spec['lmax'],
              'CBTAPLO': text(None if taper is None else taper[0]), 'CBTAPHI': text(None if taper is None else taper[1]),
              'CBBINKND': spec['beam_in']['kind'], 'CBBINFWH': spec['beam_in'].get('fwhm'),
              'CBDTYPE': recon['sht_dtype'], 'CBREZERO': bool(recon['rezero_unobserved'])}
    return {k: values[k] for k in IDENTITY_CARDS}


def existing_differs(entry: dict, recon: dict) -> list:
    """IDENTITY_CARDS where the existing output's header differs from a map written now ([] if
    they agree; ['not a common-beam map'] if the file has no CBTAG card)."""
    hdr = fits.getheader(entry['out_path'])
    if 'CBTAG' not in hdr:
        return ['not a common-beam map']
    out = []
    values = identity_values(entry, recon)
    for key in IDENTITY_CARDS:
        want, got = values[key], hdr.get(key)
        if key == 'CBINMTIM':
            same = got is not None and abs(float(got) - want) < 1e-3
        elif want is None:
            same = got is None
        elif isinstance(want, float) and not isinstance(want, bool):
            same = got is not None and not isinstance(got, (bool, str)) and float(got) == want
        else:
            same = got == want
        if not same:
            out.append(key)
    return out


##################################################################################
# run

def _driver():
    """make_tsz_stacks_yaml (map reader, unit check, git state), imported on first use."""
    import make_tsz_stacks_yaml
    return make_tsz_stacks_yaml


def process(entry: dict, cfg: dict, recon: dict, config_path: Optional[str] = None) -> dict:
    """Reconvolve one map and write it; returns timings and memory."""
    drv = _driver()
    spec = entry['spec']
    root = cfg['output']['root']
    tsz_maps.check_inside(entry['out_path'], root)
    gauss_in = spec['beam_in']['kind'] == 'gauss'
    if gauss_in and os.path.isfile(entry['out_path']):
        diff = existing_differs(entry, recon)
        if diff:
            raise FileExistsError(f"{entry['out_path']} exists with other parameters (header cards {diff}): "
                                  "not replaced")
    t0 = time.time()
    drv.check_unit(entry['in_path'], entry['unit'])
    st = os.stat(entry['in_path'])
    imap = drv.read_map_intensity(entry['in_path'])
    t_read = time.time() - t0
    bad = ~np.isfinite(imap)
    n_bad = int(np.count_nonzero(bad))
    imap[bad] = 0.
    unobserved = imap == 0
    n_unobs = int(np.count_nonzero(unobserved))
    print(f"read {entry['in_tag']} {imap.shape} {imap.dtype} in {t_read:.1f} s; {n_bad} non-finite, "
          f"{n_unobs} unobserved pixels")
    filt = harmonic_filter(spec)
    if filt['divides_extrapolated'] is not None:
        print(f"WARNING: F divides by the Gaussian-tail extension of the input beam at ell "
              f"{filt['divides_extrapolated']}")
    t1 = time.time()
    omap = reconvolve(imap, filt['F'], spec['lmax'], sht_dtype=np.dtype(recon['sht_dtype']))
    t_sht = time.time() - t1
    del imap
    if recon['rezero_unobserved']:
        omap[unobserved] = 0.
    del unobserved
    commit, dirty = drv.git_state()
    in_header = fits.getheader(entry['in_path'])
    keep = KEEP_CARDS + (KEEP_CARDS_N if gauss_in else ()) + (KEEP_CARDS_P if entry['map_cfg'].get('route') == 'P' else ())
    kept = [(k, in_header[k], in_header.comments[k]) for k in keep if k in in_header]
    extra = dict(in_size=int(st.st_size), in_mtime=float(st.st_mtime), n_nonfinite=n_bad, n_unobserved=n_unobs,
                 config_path=config_path, git_commit=commit, git_dirty=dirty,
                 timestamp=datetime.datetime.utcnow().isoformat() + 'Z', elapsed_s=time.time() - t0)
    write_fits_atomic(entry['out_path'], root, omap, kept + header_cards(entry, filt, recon, extra))
    meta = dict(tag=entry['out_tag'], fwhm_eff_arcmin=filt['fwhm_eff_arcmin'],
                map=os.path.basename(entry['out_path']), input=entry['in_path'],
                spec={k: spec[k] for k in ('target', 'fwhm', 'band', 'target_array', 'lmax', 'taper', 'beam_in')},
                beam_in=filt['beam_in'], target=filt['target'], divides_extrapolated=filt['divides_extrapolated'],
                git_commit=commit)
    write_beam_sidecar(entry['beam_path'], root, filt, meta)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    print(f"wrote {entry['out_path']} and {os.path.basename(entry['beam_path'])}: transforms {t_sht:.1f} s, "
          f"total {time.time() - t0:.1f} s, peak RSS {rss:.2f} GB, OMP_NUM_THREADS={os.environ.get('OMP_NUM_THREADS')}")
    return dict(t_read=t_read, t_sht=t_sht, t_total=time.time() - t0, peak_rss_gb=rss)


##################################################################################
# reports (beam files only)

def filter_weights_harmonic(lmax: int, dr: float = 0.001) -> np.ndarray:
    """W_i(l) = int 2 pi r w_i(r) J0(l r) dr of the v2-filter weights (tsz_beam_day_night.w_radial),
    shape (nbin, lmax + 1); midpoint rule on a dr [arcmin] grid."""
    from scipy.special import j0
    r = np.arange(0.5 * dr, bd.EDGES[-1], dr)
    w = bd.w_radial(r) * 2 * np.pi * r * dr
    ell = np.arange(lmax + 1, dtype=float)
    out = np.zeros((len(bd.R0), lmax + 1))
    for s in range(0, lmax + 1, 2000):
        out[:, s:s + 2000] = w @ j0(np.outer(r * ARCMIN, ell[s:s + 2000]))
    return out


def first_ell_above(F: np.ndarray, value: float):
    """Lowest ell with F > value, or None."""
    idx = np.nonzero(F > value)[0]
    return int(idx[0]) if len(idx) else None


def reach(prof: np.ndarray, r: np.ndarray, frac: float) -> float:
    """Largest r where |prof| > frac |prof(0)| (prof[0] at r = 0)."""
    big = np.nonzero(np.abs(prof) > frac * np.abs(prof[0]))[0]
    return float(r[big[-1]]) if len(big) else 0.


def beam_report(cfg: dict, entries: list) -> str:
    """Markdown tables, from the beam files only, for every map to write (see --report)."""
    rep = section(cfg, 'report', DEFAULT_REPORT)
    lines = []
    P = lines.append
    L = 30000
    W = filter_weights_harmonic(L)
    w2 = 2 * np.arange(L + 1.) + 1
    pw = bd.pixel_window(L)
    r_far = np.concatenate([[0.], np.arange(0.5, 10., 0.05), np.arange(10., 120.01, 0.25)])
    hdr = '| | ' + ' | '.join(f"{r:.3g}'" for r in bd.R0) + ' |\n|---|' + '---|' * len(bd.R0)
    P("# Common-beam maps: filters, noise and ringing from the beam files\n")
    P("White noise; the v2 filter (option C, `DSigma_lensing`, 9 radii 1-6') on ThumbStack's 0.25' stamp "
      "(tsz_beam_day_night.response_grid) with the 0.5' pixel window; noise per bin = sqrt(sum (2l+1) "
      "W_i^2 F^2 / sum (2l+1) W_i^2). Profiles are flat-sky Hankel transforms.\n")
    done = set()
    for e in entries:
        spec = e['spec']
        if spec['identity']:
            continue
        key = json.dumps({k: spec[k] for k in ('freq', 'target', 'fwhm', 'band', 'lmax', 'taper', 'beam_in')}, sort_keys=True)
        if key in done:
            continue
        done.add(key)
        filt = harmonic_filter(spec)
        lmax = spec['lmax']
        # the untapered ratio to L, for the thresholds
        full = dict(spec, lmax=L, taper=None)
        ff = harmonic_filter(full)
        F_full = ff['B_target'] / ff['B_in']
        F = np.zeros(L + 1)
        F[:lmax + 1] = filt['F']
        B_out = np.zeros(L + 1)
        B_out[:lmax + 1] = filt['B_out']
        B_in = ff['B_in']
        noise = np.sqrt((w2 * W**2 * F**2).sum(1) / (w2 * W**2).sum(1))
        pmap = np.sqrt((w2 * F**2).sum() / w2[:21601].sum())
        profs = bd.hankel(np.array([ff['B_target'] * pw, B_out * pw, B_in * pw]))
        p_t, p_out, p_in = bd.response_grid(profs)
        far = bd.hankel(np.array([B_out, F, B_in]), r_arcmin=r_far)
        P(f"## {e['in_tag']} -> {e['out_tag']}\n")
        in_name = (f"Gaussian {filt['beam_in']['fwhm_arcmin']:g}'" if filt['beam_in']['kind'] == 'gauss' else
                   filt['beam_in'].get('day_file', filt['beam_in']['night_file']))
        P(f"- input beam {in_name} (file ell_max "
          f"{filt['beam_in']['file_ell_max']}); target {json.dumps(filt['target'])}; lmax {lmax}; taper {spec['taper']}")
        P(f"- F = B_target / B_in (no taper) first exceeds " + ', '.join(
            f"{v}: ell {first_ell_above(F_full, v)}" for v in rep['noise_ratios'])
          + f" (input beam measured to ell {filt['beam_in']['file_ell_max']}, Gaussian tail beyond)")
        P(f"- with the taper: max F = {F.max():.3g} at ell {int(F.argmax())}; F divides by the extrapolated "
          f"input beam at ell {filt['divides_extrapolated']}; map-level white-noise rms ratio (output / "
          f"input to ell 21600) {pmap:.3f}")
        P(f"- reach of |profile| / peak > 1e-3, 1e-4, 1e-5 [arcmin]: output beam (a bright source) "
          + ', '.join(f"{reach(far[0], r_far, t):.1f}" for t in (1e-3, 1e-4, 1e-5))
          + "; input beam " + ', '.join(f"{reach(far[2], r_far, t):.1f}" for t in (1e-3, 1e-4, 1e-5))
          + "; kernel F (a hard data edge or one pixel) " + ', '.join(f"{reach(far[1], r_far, t):.1f}" for t in (1e-3, 1e-4, 1e-5)))
        P("")
        P(hdr)
        P("| noise amplification per bin (white) | " + ' | '.join(f"{v:.3g}" for v in noise) + ' |')
        P("| p_i(B_out) / p_i(B_target) - 1 | " + ' | '.join(f"{v:+.2%}" for v in p_out / p_t - 1) + ' |')
        P("| p_i(B_out) / p_i(B_in) (point-source signal) | " + ' | '.join(f"{v:.3f}" for v in p_out / p_in) + ' |')
        P("")
        if spec['target'] == 'gauss' and rep['tapers']:
            P(f"Taper comparison for this map (Gaussian {spec['fwhm']}' target, B_out = B_target T; lmax = l_end):\n")
            P("| taper | max F T (ell) | divides extrapolated B_in | noise per bin (min-max) | max abs(p_i(B_out)/p_i(B_target) - 1) | "
              "B_out reach 1e-4 ['] | kernel reach 1e-4 ['] |\n|---|---|---|---|---|---|---|")
            for a, b in rep['tapers']:
                s2 = dict(spec, lmax=int(b), taper=(int(a), int(b)))
                f2 = harmonic_filter(s2)
                F2 = np.zeros(L + 1)
                F2[:b + 1] = f2['F']
                Bo2 = np.zeros(L + 1)
                Bo2[:b + 1] = f2['B_out']
                n2 = np.sqrt((w2 * W**2 * F2**2).sum(1) / (w2 * W**2).sum(1))
                pr2 = bd.hankel(np.array([Bo2 * pw]))
                po2 = bd.response_grid(pr2)[0]
                fr2 = bd.hankel(np.array([Bo2, F2]), r_arcmin=r_far)
                P(f"| {a}-{b} | {F2.max():.3g} ({int(F2.argmax())}) | {f2['divides_extrapolated']} | "
                  f"{n2.min():.2f}-{n2.max():.2f} | {np.max(np.abs(po2 / p_t - 1)):.1%} | "
                  f"{reach(fr2[0], r_far, 1e-4):.1f} | {reach(fr2[1], r_far, 1e-4):.1f} |")
            P("")
    return '\n'.join(lines) + '\n'


##################################################################################
# synthetic 2-D test (login node)

def car_band_geometry(pix_arcmin: float, dec_range_deg):
    """Full-ring CAR geometry with ACT's conventions (RA decreasing with x, dec increasing with y,
    poles on pixel edges: Fejer-1 rows), between two declinations."""
    nx = putils.nint(360. * 60. / pix_arcmin)
    d = pix_arcmin / 60.
    y1 = int(np.floor(dec_range_deg[0] / d))
    y2 = int(np.ceil(dec_range_deg[1] / d))
    wcs = wcsutils.WCS(naxis=2)
    wcs.wcs.ctype = ['RA---CAR', 'DEC--CAR']
    wcs.wcs.cdelt = [-d, d]
    wcs.wcs.crval = [0., 0.]
    wcs.wcs.crpix = [nx / 2 + 1, -y1 + 0.5]
    return (y2 - y1, nx), wcs


def angular_distance(dec1, ra1, dec2, ra2):
    """Great-circle distance [rad] (haversine)."""
    s = np.sin((dec2 - dec1) / 2)**2 + np.cos(dec1) * np.cos(dec2) * np.sin((ra2 - ra1) / 2)**2
    return 2 * np.arcsin(np.sqrt(np.clip(s, 0., 1.)))


def scaled(b: np.ndarray, s: float, lmax: int) -> np.ndarray:
    """B_test(l) = B(s l) on 0..lmax (a beam for pixels s times larger)."""
    return np.interp(np.arange(lmax + 1) * s, np.arange(len(b)), b, right=0.)


def profile_on_sphere(bl: np.ndarray, dist: np.ndarray, n_grid: int = 200001) -> np.ndarray:
    """sum (2l+1)/4pi B_l P_l(cos r) at the distances dist [rad]: pixell harm2profile (exact on the
    sphere) on a fine radial grid, interpolated linearly."""
    grid = np.linspace(0., float(dist.max()), n_grid)
    return np.interp(dist, grid, curvedsky.harm2profile(bl, grid))


def _v2_kernels(pix_arcmin: float, bins=(0, 8)) -> list:
    """The v2-filter weights w_i(r) * pixel area on a square grid of pix_arcmin pixels (flat sky)."""
    half = int(np.ceil(bd.EDGES[-1] / pix_arcmin)) + 1
    x = (np.arange(2 * half + 1) - half) * pix_arcmin
    rr = np.hypot(*np.meshgrid(x, x, indexing='ij'))
    w = bd.w_radial(rr.ravel()).reshape((len(bd.R0),) + rr.shape) * pix_arcmin**2
    return [w[i] for i in bins]


def synthetic_report(cfg: dict, entries: list) -> str:
    """Hard edge, bright source and white noise through the first Gaussian-target f090 filter of
    the config, on a full-ring CAR band at 0.5' x scale with every ell divided by scale; distances
    are reported in arcmin of the real map. The v2-filter rows convolve the ringing with the
    filter's weights (bins R0 = 1' and 6', flat sky near the equator, 0.5'-equivalent pixels)."""
    from scipy.signal import fftconvolve
    syn = section(cfg, 'synthetic', DEFAULT_SYNTH)
    cand = [e for e in entries if e['spec']['target'] == 'gauss' and e['spec']['freq'] == 'f090']
    if not cand:
        raise ValueError("--synthetic-report needs a map with an f090 input and a Gaussian target")
    e = cand[0]
    s = float(syn['scale'])
    filt = harmonic_filter(e['spec'])
    lmax = int(np.ceil(e['spec']['lmax'] / s))
    F = scaled(filt['F'], s, lmax)
    B_in = scaled(_extended_beam(filt['B_in'], 30000), s, 30000 // int(s))
    B_out = scaled(filt['B_out'], s, lmax)
    shape, wcs = car_band_geometry(0.5 * s, syn['dec_range_deg'])
    dec = enmap.pix2sky(shape, wcs, [np.arange(shape[0]), np.zeros(shape[0])])[0]
    ra = enmap.pix2sky(shape, wcs, [np.zeros(shape[1]), np.arange(shape[1])])[1]
    kern = _v2_kernels(0.5)
    to_real = 1. / (ARCMIN * s)
    lines = []
    P = lines.append
    P(f"# Synthetic 2-D test of {e['in_tag']} -> {e['out_tag']}\n")
    P(f"Pixels 0.5' x {s:g} = {0.5 * s:g}', every ell / {s:g} (lmax {lmax}), map {shape}, dec "
      f"{syn['dec_range_deg']} deg; distances are in arcmin of the real map (test distance / {s:g}).\n")
    t0 = time.time()
    bins = [1, 2, 3, 5, 7, 10, 15, 20, 30, 45, 60, 90, 120]
    head = ' | '.join(str(b) for b in bins) + ' |\n|---|' + '---|' * len(bins)

    def row(name, values, mask_of):
        vals = []
        for b in bins:
            sel = mask_of(b)
            vals.append(f"{np.max(np.abs(values[sel])):.1e}" if np.any(sel) else 'n/a')
        return f"| {name} | " + ' | '.join(vals) + ' |'

    # 1. hard edge: 1 where observed, 0 in a hole (RA 0-60 deg, |dec| < 10 deg) and beyond the band
    hdec, hra = np.deg2rad(10.), np.deg2rad(60.)
    ra_w = (ra + np.pi) % (2 * np.pi) - np.pi
    hole = (np.abs(dec)[:, None] < hdec) & (ra_w[None, :] >= 0) & (ra_w[None, :] < hra)
    m = enmap.ones(shape, wcs)
    m[hole] = 0.
    out = reconvolve(m, F, lmax, out_dtype=np.float64)
    ddec = np.maximum(np.abs(dec) - hdec, 0.)[:, None]
    dra = (np.maximum(np.maximum(-ra_w, ra_w - hra), 0.)[None, :] * np.cos(dec)[:, None])
    d_out = np.hypot(ddec, dra) * to_real                                  # observed pixel -> hole
    d_in = np.minimum((hdec - np.abs(dec))[:, None], np.minimum(ra_w[None, :], hra - ra_w[None, :])
                      * np.cos(dec)[:, None]) * to_real                    # hole pixel -> its edge
    d_band = (np.minimum(dec - dec[0], dec[-1] - dec) * to_real)[:, None] + 0. * d_out
    obs = ~hole
    P("## 1. Hard data edge (map = 1 where observed, 0 in a hole and beyond the band)\n")
    P("| distance from the edge more than [arcmin] | " + head)
    P(row("max abs(out - 1), observed, from the hole or the band edge", out - 1,
          lambda b: obs & (np.minimum(d_out, d_band) > b)))
    P(row("max abs(out), inside the hole", out, lambda b: hole & (d_in > b)))
    ring = np.where(obs, out - 1., 0.)
    central = d_band > 130.
    for k, name in zip(kern, ('R0 = 1\'', 'R0 = 6\'')):
        fr = fftconvolve(ring, k, mode='same')
        P(row(f"v2 filter {name} of the ringing, observed (per unit step)", fr,
              lambda b: obs & central & (d_out > b)))
    # 2. bright source with the sampled input beam; known answer: the sampled B_out profile
    dec0, ra0 = 0.3 * s * ARCMIN, np.deg2rad(180.) + 0.37 * s * ARCMIN
    dist = angular_distance(dec[:, None], ra[None, :], dec0, ra0)
    src_in = enmap.enmap(profile_on_sphere(B_in, dist), wcs)
    exp = profile_on_sphere(B_out, dist)
    src_out = reconvolve(src_in, F, lmax, out_dtype=np.float64)
    peak = exp.max()
    r_real = dist * to_real
    P("\n## 2. Bright point source (input beam sampled at the pixel centres, whole band)\n")
    P("| distance more than [arcmin] | " + head)
    P(row("max abs(out - B_out profile) / peak", (src_out - exp) / peak, lambda b: r_real > b))
    P(row("max abs(out) / peak", src_out / peak, lambda b: r_real > b))
    P(row("native: max abs(input) / its peak", src_in / src_in.max(), lambda b: r_real > b))
    for k, name in zip(kern, ('R0 = 1\'', 'R0 = 6\'')):
        fo, fi = fftconvolve(src_out, k, mode='same'), fftconvolve(src_in, k, mode='same')
        c = np.unravel_index(np.argmin(dist), dist.shape)
        P(row(f"v2 filter {name}: output / its value on the source", fo / fo[c], lambda b: r_real > b))
        P(row(f"v2 filter {name}: native / its value on the source", fi / fi[c], lambda b: r_real > b))
    area = enmap.pixsizemap(shape, wcs)
    flux_in, flux_out, flux_exp = (float(np.sum(x * area)) for x in (src_in, src_out, exp))
    P(f"\nflux (sum x pixel area over the band, unit flux on the sphere): input {flux_in:.6f}, output "
      f"{flux_out:.6f}, sampled B_out profile {flux_exp:.6f}; output / B_out profile {flux_out / flux_exp:.7f}; "
      f"peak out / B_out peak {src_out.max() / peak:.6f}")
    # 3. white noise
    rng = np.random.default_rng(syn['seed'])
    noise = enmap.enmap(rng.standard_normal(shape), wcs)
    nout = reconvolve(noise, F, lmax, out_dtype=np.float64)
    inner = np.abs(dec) < np.deg2rad(5.)
    pred = np.sqrt(np.sum((2 * np.arange(lmax + 1) + 1) * F**2) / (4 * np.pi) * float(np.median(area[inner])))
    P(f"\n## 3. White noise (unit rms per pixel)\n\noutput rms (|dec| < 5 deg) {np.std(nout[inner]):.4f}; "
      f"prediction sqrt(sum (2l+1) F_l^2 / 4 pi x pixel area) {pred:.4f}")
    P(f"\n{time.time() - t0:.1f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f} GB")
    return '\n'.join(lines) + '\n'


def _extended_beam(b: np.ndarray, lmax: int) -> np.ndarray:
    """b on 0..lmax, continued beyond its end by tsz_beam_day_night.extend's Gaussian tail."""
    if len(b) - 1 >= lmax:
        return b[:lmax + 1]
    return bd.extend(np.arange(len(b), dtype=float), b, lmax)


##################################################################################
# validation on real data (bright compact sources)

def _stamp(m, iy: int, ix: int, hy: int, hx: int):
    """Rows iy-hy..iy+hy (clipped) and columns ix-hx..ix+hx (wrapped in RA) of a full-ring map."""
    rows = np.arange(max(iy - hy, 0), min(iy + hy + 1, m.shape[0]))
    cols = np.arange(ix - hx, ix + hx + 1) % m.shape[1]
    return np.asarray(m)[np.ix_(rows, cols)], rows, cols


def find_sources(m, vcfg: dict, valid=None):
    """Brightest local maxima: the maximum within isolation_arcmin, above min_peak_uK, at least
    edge_arcmin from unobserved pixels (and where valid). Returns (iy, ix) of up to n_sources."""
    from scipy import ndimage
    pix = np.abs(m.wcs.wcs.cdelt[1]) * 60.
    iso = max(int(np.ceil(vcfg['isolation_arcmin'] / pix)), 1)
    edge = max(int(np.ceil(vcfg['edge_arcmin'] / pix)), 1)
    a = np.asarray(m)
    mx = ndimage.maximum_filter(a, size=2 * iso + 1, mode='wrap')
    cand = (a == mx) & (a > vcfg['min_peak_uK'])
    obs = ndimage.minimum_filter((a != 0).astype(np.uint8), size=2 * edge + 1, mode='wrap').astype(bool)
    cand &= obs
    if valid is not None:
        cand &= valid
    iy, ix = np.nonzero(cand)
    order = np.argsort(a[iy, ix])[::-1][:int(vcfg['n_sources'])]
    return iy[order], ix[order]


def validate(entry: dict, cfg: dict, in_map=None, out_map=None, write: bool = True) -> dict:
    """Azimuthally averaged profiles of the brightest compact sources in the native and the
    reconvolved map against the Hankel transforms of B_in and B_out (each times the pixel window).

    For every source: fit amplitude (flux, uK arcmin^2), centre and offset of the B_in profile to
    the native map within fit_radius_arcmin; fit amplitude and offset of the B_out profile to the
    output map at the same centre. Profiles in bin_arcmin annuli are divided by the native flux.
    Expected: native profile = B_in model (tests the input beam, e.g. night beam on a daynight
    coadd), output profile = B_out model (tests the reconvolution), flux ratio out / in = 1.

    The fitted amplitudes are biased by a local background that is not flat within the fit radius
    (peaks selected on a positive background, mostly the faint ones: on the DR6 f090 `map` coadds
    the fit ratio is 0.91 in the faintest quartile and 0.99-1.00 in the brightest half). So also:
    aperture fluxes within aperture_arcmin with the median of annulus_arcmin as background, whose
    ratio out / in is compared, per source, with the same estimator applied to B_out and B_in sampled
    on the same pixels (B_out has no wings, B_in has), profiles with that background (for all sources and the brighter half), and the fit
    ratio per flux quartile. Fluxes in map units x arcmin^2.
    """
    from scipy.optimize import least_squares
    vcfg = section(cfg, 'validate', DEFAULT_VALIDATE)
    drv = _driver()
    if in_map is None:
        in_map = drv.read_map_intensity(entry['in_path'])
    if out_map is None:
        out_map = drv.read_map_intensity(entry['out_path'])
    filt = harmonic_filter(entry['spec'])
    pix = np.abs(in_map.wcs.wcs.cdelt[1]) * 60.
    L = max(30000, entry['spec']['lmax'])
    pw = bd.pixel_window(L, pix_arcmin=pix)
    b_in = input_beam(entry['spec'], L)[0]
    b_out = np.zeros(L + 1)
    b_out[:len(filt['B_out'])] = filt['B_out']
    r_mod = np.arange(0., 1.5 * vcfg["stamp_arcmin"], pix / 50.)
    prof_in, prof_out = bd.hankel(np.array([b_in * pw, b_out * pw]), r_arcmin=r_mod)
    valid = None
    if vcfg['mask'] is not None:
        mk = drv.read_mask(vcfg['mask']['path'])
        valid = np.asarray(mk) >= vcfg['mask']['min']
    iy, ix = find_sources(in_map, vcfg, valid)
    ann = vcfg['annulus_arcmin']
    if ann[1] > vcfg['stamp_arcmin']:
        raise ValueError(f"annulus {ann} beyond the stamp ({vcfg['stamp_arcmin']}')")
    R_ap = np.asarray(vcfg['aperture_arcmin'], dtype=float)
    edges = np.arange(0., vcfg['stamp_arcmin'] + 1e-9, vcfg['bin_arcmin'])
    nb = len(edges) - 1
    hy = int(np.ceil(vcfg['stamp_arcmin'] / pix)) + 1
    dec_all = enmap.pix2sky(in_map.shape, in_map.wcs, [np.arange(in_map.shape[0]), np.zeros(in_map.shape[0])])[0]
    ra_all = enmap.pix2sky(in_map.shape, in_map.wcs, [np.zeros(in_map.shape[1]), np.arange(in_map.shape[1])])[1]
    rows_out = []
    for y, x in zip(iy, ix):
        hx = int(np.ceil(hy / max(np.cos(dec_all[y]), 0.05)))
        s_in, rr, cc = _stamp(in_map, y, x, hy, hx)
        s_out, _, _ = _stamp(out_map, y, x, hy, hx)
        if np.any(s_in == 0) or np.any(s_out == 0):
            continue
        dec, ra = dec_all[rr][:, None], ra_all[cc][None, :]

        def dist_of(d0, r0):
            return angular_distance(dec, ra, d0, r0) / ARCMIN

        d_pk = dist_of(dec_all[y], ra_all[x])
        fit_sel = d_pk < vcfg['fit_radius_arcmin']

        def resid(p):
            d = dist_of(p[1], p[2])
            return (p[0] * np.interp(d, r_mod, prof_in) + p[3] - s_in)[fit_sel]
        p0 = [s_in[d_pk == 0][0] / prof_in[0], dec_all[y], ra_all[x], 0.]
        fit = least_squares(resid, p0, x_scale=[abs(p0[0]), pix * ARCMIN, pix * ARCMIN, 100.])
        amp, d0, r0, c_in = fit.x
        d = dist_of(d0, r0)
        if amp <= 0 or d.min() > pix:
            continue
        frac = np.sqrt(np.mean(fit.fun**2)) / (amp * prof_in[0])
        g_out = np.interp(d, r_mod, prof_out)
        A = np.column_stack([g_out[fit_sel], np.ones(fit_sel.sum())])
        amp_out, c_out = np.linalg.lstsq(A, s_out[fit_sel], rcond=None)[0]
        which = np.digitize(d.ravel(), edges) - 1
        ok = (which >= 0) & (which < nb)
        cnt = np.bincount(which[ok], minlength=nb)
        in_ann = (d > ann[0]) & (d < ann[1])
        bkg_in, bkg_out = float(np.median(s_in[in_ann])), float(np.median(s_out[in_ann]))
        area = pix**2 * np.cos(dec) * np.ones_like(d)                  # arcmin^2 per pixel
        def aperture(m):  # the same estimator for data and for the models sampled on these pixels
            return np.array([np.sum(((m - np.median(m[in_ann])) * area)[d < R]) for R in R_ap])
        ap_in, ap_out = aperture(s_in), aperture(s_out)
        ap_model = aperture(np.interp(d, r_mod, prof_out)) / aperture(np.interp(d, r_mod, prof_in))
        row = dict(iy=int(y), ix=int(x), dec=float(np.rad2deg(d0)), ra=float(np.rad2deg(r0)), flux_in=float(amp),
                   flux_out=float(amp_out), offset_in=float(c_in), offset_out=float(c_out), resid_frac=float(frac),
                   ap_in=ap_in, ap_out=ap_out, ap_model=ap_model)
        for name, arr in (('prof_in', (s_in - c_in) / amp), ('prof_out', (s_out - c_out) / amp),
                          ('prof_in_ann', (s_in - bkg_in) / amp), ('prof_out_ann', (s_out - bkg_out) / amp),
                          ('model_in', np.interp(d, r_mod, prof_in)), ('model_out', g_out)):
            row[name] = np.bincount(which[ok], weights=arr.ravel()[ok], minlength=nb) / np.maximum(cnt, 1)
        rows_out.append(row)
    keep = [r for r in rows_out if r['resid_frac'] <= vcfg['max_resid_frac']]
    res = dict(n_found=int(len(iy)), n_fitted=len(rows_out), n_kept=len(keep), edges=edges, vcfg=vcfg,
               aperture_arcmin=R_ap)
    if keep:
        names = ('prof_in', 'prof_out', 'model_in', 'model_out', 'prof_in_ann', 'prof_out_ann')
        stack = {k: np.array([r[k] for r in keep]) for k in names}
        ratio = np.array([r['flux_out'] / r['flux_in'] for r in keep])
        flux = np.array([r['flux_in'] for r in keep])
        bright = flux > np.median(flux)
        q = np.quantile(flux, [0., .25, .5, .75, 1.])
        res.update({f"median_{k}": np.median(v, axis=0) for k, v in stack.items()})
        res.update({f"bright_median_{k}": np.median(v[bright], axis=0) for k, v in stack.items()})
        ap_ratio = np.array([r['ap_out'] / r['ap_in'] for r in keep])
        res.update(ap_in=np.array([r['ap_in'] for r in keep]), ap_out=np.array([r['ap_out'] for r in keep]),
                   ap_ratio_median=np.median(ap_ratio, axis=0),
                   model_ap_ratio=np.median([r['ap_model'] for r in keep], axis=0),
                   ap_ratio_over_model_median=np.median(ap_ratio / np.array([r['ap_model'] for r in keep]), axis=0),
                   fit_ratio_quartiles=np.array([np.median(ratio[(flux >= q[j]) & (flux <= q[j + 1])])
                                                 for j in range(4)]))
        res.update(flux_ratio_median=float(np.median(ratio)), flux_ratio_mad=float(np.median(np.abs(ratio - np.median(ratio)))),
                   flux_in=np.array([r['flux_in'] for r in keep]), flux_ratio=ratio,
                   dec=np.array([r['dec'] for r in keep]), ra=np.array([r['ra'] for r in keep]),
                   resid_frac=np.array([r['resid_frac'] for r in keep]))
    if write:
        _write_validation(entry, cfg, res)
    return res


def _write_validation(entry: dict, cfg: dict, res: dict) -> None:
    root = cfg['output']['root']
    stem = os.path.join(os.path.dirname(entry['out_path']), 'validation', entry['out_tag'])
    tsz_maps.check_inside(stem + '.npz', root)
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    lines = [f"# Bright-source validation of {entry['out_tag']}\n",
             f"input {entry['in_path']}; settings {json.dumps(res['vcfg'])}\n",
             f"{res['n_found']} peaks found, {res['n_fitted']} fitted, {res['n_kept']} kept (fit residual rms "
             f"<= max_resid_frac of the peak)\n"]
    if res['n_kept']:
        lines.append(f"fitted flux out / in: median {res['flux_ratio_median']:.4f}, MAD {res['flux_ratio_mad']:.4f}; "
                     f"per flux quartile (faint to bright) " + ', '.join(f"{v:.4f}" for v in res['fit_ratio_quartiles'])
                     + " (biased low by a local background; read the aperture ratios)\n")
        lines.append("aperture flux out / in, background = median of the annulus "
                     f"{res['vcfg']['annulus_arcmin']}': " + ', '.join(
                         f"R = {R:g}': {v:.4f} (models {m:.4f}; per-source data / model {q:.4f})" for R, v, m, q in
                         zip(res['aperture_arcmin'], res['ap_ratio_median'], res['model_ap_ratio'],
                             res['ap_ratio_over_model_median']))
                     + " (models: the same estimator on B_in and B_out sampled on each stamp; expected 1 per source)\n")
        lines.append("Profiles / native fitted flux [arcmin^-2]; models include the pixel window. 'c': fitted offset as "
                     "background; 'ann': annulus background; 'bright': the brighter half.\n")
        lines.append("| r ['] | native c | native ann | native ann bright | B_in model | output c | output ann | "
                     "output ann bright | B_out model |\n|---|---|---|---|---|---|---|---|---|")
        e = res['edges']
        for i in range(len(e) - 1):
            lines.append(f"| {e[i]:.2f}-{e[i + 1]:.2f} | {res['median_prof_in'][i]:.4g} | {res['median_prof_in_ann'][i]:.4g} | "
                         f"{res['bright_median_prof_in_ann'][i]:.4g} | {res['median_model_in'][i]:.4g} | "
                         f"{res['median_prof_out'][i]:.4g} | {res['median_prof_out_ann'][i]:.4g} | "
                         f"{res['bright_median_prof_out_ann'][i]:.4g} | {res['median_model_out'][i]:.4g} |")
    text = '\n'.join(lines) + '\n'
    print(text)
    arrays = {k: (np.array(json.dumps(v)) if isinstance(v, dict) else v) for k, v in res.items()}
    tmp = f"{stem}.npz.tmp-{os.getpid()}"
    with open(tmp, 'wb') as f:
        np.savez(f, **arrays)
    os.replace(tmp, stem + '.npz')
    tmp = f"{stem}.md.tmp-{os.getpid()}"
    with open(tmp, 'w') as f:
        f.write(text)
    os.replace(tmp, stem + '.md')
    print(f"wrote {stem}.npz/.md")


##################################################################################
# route N against route S: the written sidecars (login node)

def read_sidecar(path: str) -> np.ndarray:
    """The columns (ell, B_out, B_in, B_target, T, F) of a written ``{tag}_beam.txt``."""
    return np.loadtxt(path, comments='#', ndmin=2)


def _compare(a: np.ndarray, b: np.ndarray) -> tuple:
    """(n compared, max |a - b|, max |a - b| / max |b|, exactly equal) on the common ell range."""
    n = min(len(a), len(b))
    d = np.abs(a[:n] - b[:n])
    scale = np.max(np.abs(b[:n])) if n else 0.
    return n, float(d.max()) if n else np.nan, float(d.max() / scale) if n and scale else np.nan, bool(np.all(d == 0))


def compare_sidecars(cfg: dict, entries: list) -> tuple:
    """Compare the written sidecars of the route N maps with the route S night maps of the same
    target (config section ``compare``, DEFAULT_COMPARE): markdown text and the number of failures.

    For each route N map and each band of ``compare.freqs``, the route S map ``compare.S`` of that
    band with the same ``common_beam`` (without ``beam_in``):

    - if it is reconvolved: its sidecar's B_out must equal the route N sidecar's B_out exactly
      (same length, every value);
    - if it is the native map (the f090 band target for f090): the route N B_out must equal the
      night beam read from the beam file (input_beam, extended as the band target is) to
      ``compare.rtol_beam_file`` (the sidecar text keeps 11 digits), and, on their common ell range,
      the B_in column of the sidecar of the same band reconvolved to ``compare.b_in_from`` exactly.

    A missing sidecar is reported as missing and counted as a failure.
    """
    cmp_cfg = section(cfg, 'compare', DEFAULT_COMPARE)
    lines = ["# Route N against route S: output beams from the written sidecars\n",
             "| route N map | reference | column | ell compared | max abs diff | max rel diff | result |",
             "|---|---|---|---|---|---|---|"]
    n_fail = 0

    def row(n_tag, ref, col, res, ok):
        n, d, r, _ = res
        lines.append(f"| {n_tag} | {ref} | {col} | 0-{n - 1} | {d:.3g} | {r:.3g} | {'ok' if ok else 'FAIL'} |")

    for e in entries:
        if e['spec']['beam_in']['kind'] != 'gauss' or e['spec']['identity']:
            continue
        if not os.path.isfile(e['beam_path']):
            lines.append(f"| {e['out_tag']} | | | | | | MISSING {e['beam_path']} |")
            n_fail += 1
            continue
        b_n = read_sidecar(e['beam_path'])[:, 1]
        cb_keys = {k: v for k, v in e['map_cfg']['common_beam'].items() if k != 'beam_in'}
        for freq in cmp_cfg['freqs']:
            s_cfg = dict(cmp_cfg['S'], route='S', freq=freq, root='/unused', common_beam=cb_keys)
            s_spec = tsz_maps.common_beam_spec(s_cfg)
            if not s_spec['identity']:
                path = tsz_maps.common_beam_sidecar(s_cfg)
                ref = os.path.basename(path)
                if not os.path.isfile(path):
                    lines.append(f"| {e['out_tag']} | {ref} | B_out | | | | MISSING |")
                    n_fail += 1
                    continue
                b_s = read_sidecar(path)[:, 1]
                res = _compare(b_n, b_s)
                ok = res[3] and len(b_n) == len(b_s)
                row(e['out_tag'], ref, 'B_out', res, ok)
                n_fail += not ok
                continue
            # the native map: its own beam, from the beam file and from another sidecar's B_in
            b_file = input_beam(s_spec, len(b_n) - 1)[0]
            res = _compare(b_n, b_file)
            ok = len(b_n) == len(b_file) and res[2] <= float(cmp_cfg['rtol_beam_file'])
            row(e['out_tag'], f"night beam file of {freq} ({s_spec['beam_in']['array']}), extended", 'B_in', res, ok)
            n_fail += not ok
            o_cfg = dict(s_cfg, common_beam=dict({k: v for k, v in cb_keys.items() if k in ('root', 'beam_root')},
                                                 **cmp_cfg['b_in_from']))
            path = tsz_maps.common_beam_sidecar(o_cfg)
            ref = os.path.basename(path)
            if not os.path.isfile(path):
                lines.append(f"| {e['out_tag']} | {ref} | B_in | | | | MISSING |")
                n_fail += 1
                continue
            res = _compare(b_n, read_sidecar(path)[:, 2])
            row(e['out_tag'], ref, 'B_in', res, res[3])
            n_fail += not res[3]
    lines.append(f"\n{n_fail} failures. 'ok' for B_out: equal at every ell and the same ell range; for a beam "
                 f"file: relative difference <= {cmp_cfg['rtol_beam_file']:g}; for another sidecar's B_in: equal "
                 "on the common ell range.")
    return '\n'.join(lines) + '\n', n_fail


##################################################################################
# main

def _write_text(path: str, root: str, text: str) -> None:
    tsz_maps.check_inside(path, root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.tmp-{os.getpid()}"
    with open(tmp, 'w') as f:
        f.write(text)
    os.replace(tmp, path)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    parser.add_argument('-p', '--path2config', required=True, help='configs/tsz/common_beam_*.yaml')
    parser.add_argument('--map-index', type=int, nargs='+', default=None, help='only these maps (0-based)')
    parser.add_argument('--dry-run', action='store_true', help='print inputs and outputs and exit')
    parser.add_argument('--skip-existing', action='store_true', help='skip maps whose output and sidecar exist')
    parser.add_argument('--report', action='store_true', help='beam, noise and ringing tables (beam files only)')
    parser.add_argument('--synthetic-report', action='store_true', help='2-D ringing test at coarse resolution')
    parser.add_argument('--validate', action='store_true', help='bright-source profiles of written maps')
    parser.add_argument('--compare-sidecars', action='store_true',
                        help='route N output beams against the route S night sidecars (written maps)')
    args = parser.parse_args(argv)
    path = os.path.abspath(args.path2config)
    cfg = load_config(path)
    recon = section(cfg, 'reconvolution', DEFAULT_RECON)
    print(f"config {path}; arguments {vars(args)}")
    entries = build_plan(cfg, args.map_index)
    n_missing = print_plan(cfg, entries)
    if args.dry_run:
        return 1 if n_missing else 0
    stem = os.path.splitext(os.path.basename(path))[0]
    todo = [e for e in entries if not e['spec']['identity']]
    if args.compare_sidecars:
        text, n_fail = compare_sidecars(cfg, todo)
        print(text)
        _write_text(os.path.join(todo[0]['spec']['root'], 'reports', f"{stem}_sidecars.md"), cfg['output']['root'], text)
        return 1 if n_fail else 0
    if args.report or args.synthetic_report:
        cb_root = todo[0]['spec']['root']
        if args.report:
            text = beam_report(cfg, todo)
            print(text)
            _write_text(os.path.join(cb_root, 'reports', f"{stem}_beams.md"), cfg['output']['root'], text)
        if args.synthetic_report:
            text = synthetic_report(cfg, todo)
            print(text)
            _write_text(os.path.join(cb_root, 'reports', f"{stem}_synthetic.md"), cfg['output']['root'], text)
        return 0
    if args.validate:
        for e in todo:
            validate(e, cfg)
        return 0
    if n_missing:
        raise FileNotFoundError(f"{n_missing} missing inputs (see above)")
    for e in todo:
        if args.skip_existing and os.path.isfile(e['out_path']) and os.path.isfile(e['beam_path']):
            if e['spec']['beam_in']['kind'] == 'gauss':        # route N: skip only a map of the same parameters
                diff = existing_differs(e, recon)
                if diff:
                    raise FileExistsError(f"{e['out_path']} exists with other parameters (header cards {diff}): "
                                          "not skipped as made, not replaced")
            print(f"skip {e['out_path']}: exists")
            continue
        process(e, cfg, recon, config_path=path)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
