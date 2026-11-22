"""
tsz_maps.py
Map, tag and output-path resolution for the tSZ per-object filtering (make_tsz_stacks_yaml.py).

Pure functions: nothing here reads a map. A map is named by its config keys, and its tag is built
only from those keys, so two runs with the same keys write to the same place and a tag says which
map it came from (NOTES/tsz/design.md, "Map tags and output layout"):

- route N, the ACT DR6.02 NILC Compton-y maps (unit 'y'):
  ``{route: N, root, deproj: none}`` -> ``nilc-fid``;
  ``{route: N, root, deproj, beta, T}`` with deproj in ``cib``, ``cib-dbeta``, ``cib-dT``,
  ``cib-dbeta-dT`` -> e.g. ``nilc-cib-dbeta_b1.6_T24.0``.
- route S, the single-frequency maps (unit 'uK'; IQU files, the reader keeps Stokes I):
  ``{route: S, root, data, time, freq, sources, granularity[, array]}`` ->
  ``sf-{data}-{time}-{freq}-{sources}-{coadd or array name}``, e.g.
  ``sf-actplanck-daynight-f090-srcfree-coadd``, ``sf-act-night-f150-map-pa5``.
- route P, the Planck PR3 HFI maps reprojected onto the ACT 0.5' CAR geometry by
  make_tsz_planck_car.py (unit 'uK', micro-K_CMB; 2-D): ``{route: P, root, freq[, release: pr3]}`` with
  freq in ``f353``, ``f545``, ``f857`` -> ``planck-pr3-f353``, file ``{root}/planck-pr3-f353.fits``.
- anything else: ``{path, tag, unit}`` given explicitly.

The file names are those of the DR6.02 release on CFS (``$DR6/nilc/published/`` and
``$DR6/maps/published/``); the directory is the config key ``root``.

Common-beam maps (route S, NOTES/tsz/design_phase1.md component B; and route N, below): the optional key
``common_beam`` names the map reconvolved by make_tsz_common_beam_maps.py from its own beam to a
target beam, ``{common_beam.root}/{tag}.fits``, with a suffix on the tag of the native map:

- ``{target: gauss, fwhm: 1.6}`` -> ``-cb1.6`` + taper (below); ``{target: band, band: f090}`` -> ``-cbf090`` (the
  night ``jitter_cmb`` beam of that band's coadd array, COADD_ARRAYS);
- ``lmax`` and ``taper`` (``[l_start, l_end]`` of a cosine roll-off, or null for none) default to
  CB_DEFAULTS of the target. A Gaussian target ALWAYS carries its taper in the tag, so that no tag
  reads as a plain Gaussian beam: ``-cb1.6-t8400-11400`` (the default), plus ``-l{lmax}`` where
  l_max is not the taper's end, or ``-tnone-l{lmax}``. A band target adds ``-l{lmax}`` /
  ``-t{l_start}-{l_end}`` / ``-tnone`` only where they differ from its defaults;
- ``beam_in`` (the input beam): ``night`` (default: the night ``jitter_cmb`` beam of the map's array,
  COADD_ARRAYS for a coadd) or ``{kind: day, region: daydeep|daywide, variant: ratio}`` (the
  'ratio' day beam of checks/tsz_beam_day_night.py), optionally with ``array``; a non-default input
  beam adds ``-bin-{kind}[-{array}][-{region}-{variant}]``;
- ``beam_root`` (the DR6.02 ``beams/`` folder) is read by the map maker only, not by the tag.

A band target equal to the map's own band and beam, without a taper, is the native map itself: it
resolves to the native file and tag (the "f090 left as is" of the f090-beam variant).

Route N (the y maps) takes the same ``common_beam`` keys and targets, with the same defaults and
tag suffixes (``nilc-fid-cb1.6-t8400-11400``, ``nilc-cib_b1.6_T24.0-cbf090``), so that a route-N map
and a route-S map with the same target end with the same output beam. Its input beam is a
Gaussian: ``beam_in`` is ``gauss`` (default) or ``{kind: gauss, fwhm: F}``, with F = 1.6 arcmin by
default (CB_N_FWHM_IN: "The maps have a 1.6 arcmin Gaussian beam applied to them", DR6.02
``nilc/README_nilc.txt``); a non-default FWHM adds ``-bin-gauss{F}``. A Gaussian target of the
input FWHM without a taper is the native map itself. The same README gives an effective l_max of
about 17000 for most y maps, about 11000 with two deprojections (``cib-dbeta``, ``cib-dT``) and about
4000 with three (``cib-dbeta-dT``): the default l_max (11400 tapered, 15000 for a band target) is
beyond the band limit of the last two kinds, which nothing here checks. make_tsz_common_beam_maps.py
``--validate`` (bright compact sources in uK) is for the single-frequency maps, not the y maps.

Route P (the Planck maps) takes the same ``common_beam`` keys as route N: its input beam is a Gaussian
of the band's effective FWHM, PLANCK_FWHM_ARCMIN (default; ``beam_in: {kind: gauss, fwhm: F}`` with
another F adds ``-bin-gauss{F}``), e.g. ``planck-pr3-f545-cb5-t8400-11400``. The reprojected maps are
band-limited at the l_max of the reprojection (3 nside - 1 = 6143 by default): above it B_out of a
route P map is zero, not B_target T (for a 5' target, B_target(6143) = 7.5e-4).

Aperture grid (``aperture_grid_tag``): a filtering run whose ``stack`` section sets the aperture radii
(``rApMinArcmin``, ``rApMaxArcmin``, ``nRAp``; all three, or none) writes under
``spec_Y3_{filterType}_r{min}-{max}-n{n}/`` instead of ``spec_Y3_{filterType}/``, so that it cannot
collide with a run on ThumbStack's hard-coded radii (e.g. the 1-6' diskring pilot). Runs without the
keys keep their folders.
"""

import os
from typing import Optional, Tuple

# route N: deprojection key -> token in the DR6.02 NILC file name
NILC_DEPROJ = {
    'cib': 'cib',
    'cib-dbeta': 'cib_cibdBeta',
    'cib-dT': 'cib_cibdT',
    'cib-dbeta-dT': 'cib_cibdBeta_cibdT',
}
NILC_PREFIX = 'act-planck_dr6.02_nilc_ComptonY'

# route S: data key -> (file prefix of the frequency coadds, token in the tag)
SF_DATA = {
    'act': ('act_dr6.02', 'act'),
    'act-planck': ('act-planck_dr6.02', 'actplanck'),
    'act_dr4dr6': ('act_dr4dr6', 'actdr4dr6'),
    'act-planck_dr4dr6': ('act-planck_dr4dr6', 'actplanckdr4dr6'),
}
SF_SOURCES = {'map': 'map', 'map_srcfree': 'srcfree'}
SF_FREQS = ('f090', 'f150', 'f220')
SF_COADD_TIMES = ('night', 'daynight')
SF_ARRAY_TIMES = ('night', 'day')  # the per-array maps have no daynight version
SF_ARRAYS = ('pa4', 'pa5', 'pa6')

# map unit -> FITS BUNIT of the DR6.02 files (checked against the header when the map is read)
UNIT_BUNIT = {'y': 'Compton-y', 'uK': 'uK'}

N_KEYS = {'route', 'root', 'deproj', 'beta', 'T', 'common_beam'}
S_KEYS = {'route', 'root', 'data', 'time', 'freq', 'sources', 'granularity', 'array', 'common_beam'}
P_KEYS = {'route', 'root', 'freq', 'release', 'common_beam'}

# route P: the Planck PR3 HFI bands reprojected by make_tsz_planck_car.py
PLANCK_FREQS = ('f353', 'f545', 'f857')
PLANCK_RELEASES = ('pr3',)
# Effective beam FWHM [arcmin] of the Planck 2018 (PR3, R3.01) HFI full-mission maps: Planck 2018
# results III (arXiv:1807.06207), Table 12 "Main characteristics of HFI full-mission maps", row
# "Effective beam FWHM1 [arcmin]": 4.94, 4.83, 4.64 at 353, 545, 857 GHz. FWHM1 is the Gaussian
# equivalent of the effective beam solid angle of the same table (27.69, 26.44, 24.37 arcmin^2:
# Omega = 2 pi sigma^2 gives 4.944, 4.830, 4.638'; tests/test_tsz_planck_dust.py). The same table's
# FWHM2 (4.92, 4.67, 4.22) and the FEBeCoP mean FWHM of the PLA wiki "Effective Beams" page (4.818,
# 4.682, 4.325) are smaller, most at 857 GHz: the choice is reported, not settled
# (docs and make_tsz_planck_car.py). Definitions (Planck 2018 III Table 12 notes, LaTeX source of arXiv:1807.06207):
# b4 "FWHM of the Gaussian whose solid angle is equivalent to that of the effective beams", b5 "Mean FWHM of the
# elliptical Gaussian fit"; the values are "identical to those provided in table 3 of" Planck 2015 VII. The effective
# beam is "the overall angular response to the sky in a map pixel, which results from the combination of the scanning
# beam, the scanning strategy, and the mapmaking" (2018 III, subsubsection 'Beams'); FEBeCoP averages the scanning beam over the
# pointings that fall in each pixel (Planck 2013 VII, B_ij = sum_t A_ti P(r_j, p_t) / sum_t A_ti), and the PLA wiki
# "Effective Beams" page says the tabulated parameters are "representative of the DPC Nside 1024 and 2048 HEALPix maps
# (including the pixel window function)". So FWHM1 includes the HEALPix pixel window, as the reprojected maps do.
# tsz_planck_dust.beam_effects gives the CAP response change per aperture if it did not, or if the core (FWHM2) is
# the better Gaussian.
PLANCK_FWHM_ARCMIN = {'f353': 4.94, 'f545': 4.83, 'f857': 4.64}
PLANCK_FWHM_SOURCE = ("Planck 2018 results III (arXiv:1807.06207) Table 12, 'Effective beam FWHM1' "
                      "(Gaussian equivalent of the effective beam solid angle)")
# aperture-grid keys of a stack section (aperture_grid_tag)
GRID_KEYS = ('rApMinArcmin', 'rApMaxArcmin', 'nRAp')
OVERRIDE_KEYS = {'path', 'tag', 'unit'}

# common-beam maps (module docstring): the beam a coadd carries per band (LAMBDA's map notes)
COADD_ARRAYS = {'f090': 'pa5', 'f150': 'pa5', 'f220': 'pa4'}
CB_TARGETS = ('gauss', 'band')
CB_KEYS = {'root', 'beam_root', 'target', 'fwhm', 'band', 'lmax', 'taper', 'beam_in'}
# defaults per target (docs: make_tsz_common_beam_maps.py). gauss: the cosine roll-off ends at
# the end of the pa5 f090 night beam file (ell 11400), so no band divides by an extrapolated
# beam; band: no taper, l_max where the extrapolated f090 beam is below 1e-4 of B_0
CB_DEFAULTS = {'gauss': {'lmax': 11400, 'taper': (8400, 11400)},
               'band': {'lmax': 15000, 'taper': None}}
CB_DAY_REGIONS = ('daydeep', 'daywide')
# only 'ratio' of checks/tsz_beam_day_night.day_beams: 'direct' and 'raw' keep the day map-making
# transfer function at low ell, which a division by B_in would undo
CB_DAY_VARIANTS = ('ratio',)
# route N: the Gaussian beam of the DR6.02 NILC maps [arcmin] (nilc/README_nilc.txt)
CB_N_FWHM_IN = 1.6


def _require(map_cfg: dict, keys) -> None:
    missing = [k for k in keys if map_cfg.get(k) is None]
    if missing:
        raise ValueError(f"map config {map_cfg} misses {missing}")


def _check_keys(map_cfg: dict, allowed: set) -> None:
    extra = set(map_cfg) - allowed
    if extra:
        raise ValueError(f"map config {map_cfg} has keys {sorted(extra)} that do not apply")


def _check_tag(tag: str) -> None:
    if not isinstance(tag, str) or not tag or '/' in tag or tag.startswith('.'):
        raise ValueError(f"bad map tag {tag!r}")


def _resolve_nilc(map_cfg: dict) -> Tuple[str, str, str]:
    _check_keys(map_cfg, N_KEYS)
    _require(map_cfg, ['root', 'deproj'])
    deproj = map_cfg['deproj']
    if deproj == 'none':
        if map_cfg.get('beta') is not None or map_cfg.get('T') is not None:
            raise ValueError(f"the fiducial NILC map takes no beta or T: {map_cfg}")
        path, tag = os.path.join(map_cfg['root'], NILC_PREFIX + '.fits'), 'nilc-fid'
    else:
        if deproj not in NILC_DEPROJ:
            raise ValueError(f"unknown NILC deprojection {deproj!r}; one of 'none', {sorted(NILC_DEPROJ)}")
        _require(map_cfg, ['beta', 'T'])
        beta, temp = float(map_cfg['beta']), float(map_cfg['T'])
        fname = f"{NILC_PREFIX}_deproj_{NILC_DEPROJ[deproj]}_{beta:.1f}_{temp:.1f}.fits"
        path, tag = os.path.join(map_cfg['root'], fname), f"nilc-{deproj}_b{beta:.1f}_T{temp:.1f}"
    if map_cfg.get('common_beam') is not None:
        spec = common_beam_spec(map_cfg)
        if not spec['identity']:
            tag += spec['suffix']
            path = os.path.join(spec['root'], tag + '.fits')
    return path, 'y', tag


def _resolve_single_frequency(map_cfg: dict) -> Tuple[str, str, str]:
    _check_keys(map_cfg, S_KEYS)
    _require(map_cfg, ['root', 'data', 'time', 'freq', 'sources', 'granularity'])
    data, time, freq = map_cfg['data'], map_cfg['time'], map_cfg['freq']
    sources, granularity = map_cfg['sources'], map_cfg['granularity']
    if data not in SF_DATA:
        raise ValueError(f"unknown data {data!r}; one of {sorted(SF_DATA)}")
    if freq not in SF_FREQS:
        raise ValueError(f"unknown freq {freq!r}; one of {SF_FREQS}")
    if sources not in SF_SOURCES:
        raise ValueError(f"unknown sources {sources!r}; one of {sorted(SF_SOURCES)}")
    prefix, data_tag = SF_DATA[data]
    if granularity == 'coadd':
        if map_cfg.get('array') is not None:
            raise ValueError(f"granularity 'coadd' takes no array: {map_cfg}")
        if time not in SF_COADD_TIMES:
            raise ValueError(f"coadd time {time!r}; one of {SF_COADD_TIMES}")
        fname = f"{prefix}_coadd_AA_{time}_{freq}_{sources}.fits"
        last = 'coadd'
    elif granularity == 'array':
        _require(map_cfg, ['array'])
        array = map_cfg['array']
        if data != 'act':
            raise ValueError(f"per-array maps are ACT DR6.02 only (data 'act'), got {data!r}")
        if array not in SF_ARRAYS:
            raise ValueError(f"unknown array {array!r}; one of {SF_ARRAYS}")
        if time not in SF_ARRAY_TIMES:
            raise ValueError(f"per-array time {time!r}; one of {SF_ARRAY_TIMES}")
        fname = f"act_dr6.02_std_AA_{time}_{array}_{freq}_4way_coadd_{sources}.fits"
        last = array
    else:
        raise ValueError(f"unknown granularity {granularity!r}; 'coadd' or 'array'")
    tag = f"sf-{data_tag}-{time}-{freq}-{SF_SOURCES[sources]}-{last}"
    path = os.path.join(map_cfg['root'], fname)
    if map_cfg.get('common_beam') is not None:
        spec = common_beam_spec(map_cfg)
        if not spec['identity']:
            tag += spec['suffix']
            path = os.path.join(spec['root'], tag + '.fits')
    return path, 'uK', tag


def _resolve_planck(map_cfg: dict) -> Tuple[str, str, str]:
    _check_keys(map_cfg, P_KEYS)
    _require(map_cfg, ['root', 'freq'])
    freq, release = map_cfg['freq'], map_cfg.get('release', 'pr3')
    if freq not in PLANCK_FREQS:
        raise ValueError(f"unknown Planck freq {freq!r}; one of {PLANCK_FREQS}")
    if release not in PLANCK_RELEASES:
        raise ValueError(f"unknown Planck release {release!r}; one of {PLANCK_RELEASES}")
    tag = f"planck-{release}-{freq}"
    path = os.path.join(map_cfg['root'], tag + '.fits')
    if map_cfg.get('common_beam') is not None:
        spec = common_beam_spec(map_cfg)
        if not spec['identity']:
            tag += spec['suffix']
            path = os.path.join(spec['root'], tag + '.fits')
    return path, 'uK', tag


def aperture_grid_tag(stack_cfg: dict) -> Optional[str]:
    """Tag of the aperture grid set in a filtering config's ``stack`` section, None without one.

    ``r{rApMinArcmin:g}-{rApMaxArcmin:g}-n{nRAp}``, e.g. 'r5-15-n6' (module docstring). Without the
    keys ThumbStack keeps its hard-coded radii and the output folders are those of earlier runs.

    Raises:
        ValueError: If only some of the three keys are given, or they are not a valid grid.
    """
    given = [k for k in GRID_KEYS if stack_cfg.get(k) is not None]
    if not given:
        return None
    if len(given) != len(GRID_KEYS):
        raise ValueError(f"stack sets {given}: give all of {GRID_KEYS} (the aperture grid is in the output folder)")
    rmin, rmax, n = stack_cfg['rApMinArcmin'], stack_cfg['rApMaxArcmin'], stack_cfg['nRAp']
    if isinstance(n, bool) or not float(n).is_integer() or int(n) < 1:
        raise ValueError(f"nRAp must be a positive integer, got {n!r}")
    rmin, rmax, n = float(rmin), float(rmax), int(n)
    if not 0. < rmin <= rmax or (n > 1 and rmin == rmax) or (n == 1 and rmin != rmax):
        raise ValueError(f"bad aperture grid {rmin}-{rmax} arcmin with {n} radii")
    return f"r{rmin:g}-{rmax:g}-n{n}"


def _int_key(value, name: str) -> int:
    if isinstance(value, bool) or not float(value).is_integer() or int(value) <= 0:
        raise ValueError(f"common_beam {name} must be a positive integer, got {value!r}")
    return int(value)


def _beam_in(beam_in, map_array: str) -> dict:
    """The input-beam choice with its defaults filled (common_beam_spec)."""
    if beam_in is None or beam_in == 'night':
        beam_in = {'kind': 'night'}
    if not isinstance(beam_in, dict):
        raise ValueError(f"common_beam beam_in must be 'night' or a dict, got {beam_in!r}")
    extra = set(beam_in) - {'kind', 'array', 'region', 'variant'}
    if extra:
        raise ValueError(f"common_beam beam_in has keys {sorted(extra)} that do not apply")
    kind = beam_in.get('kind', 'night')
    out = {'kind': kind, 'array': beam_in.get('array') or map_array}
    if out['array'] not in SF_ARRAYS:
        raise ValueError(f"common_beam beam_in array {out['array']!r}; one of {SF_ARRAYS}")
    if kind == 'night':
        if beam_in.get('region') is not None or beam_in.get('variant') is not None:
            raise ValueError(f"a night input beam takes no region or variant: {beam_in}")
    elif kind == 'day':
        out['region'] = beam_in.get('region')
        out['variant'] = beam_in.get('variant', 'ratio')
        if out['region'] not in CB_DAY_REGIONS:
            raise ValueError(f"day input beam region {out['region']!r}; one of {CB_DAY_REGIONS}")
        if out['variant'] not in CB_DAY_VARIANTS:
            raise ValueError(f"day input beam variant {out['variant']!r}; one of {CB_DAY_VARIANTS}")
    else:
        raise ValueError(f"common_beam beam_in kind {kind!r}; 'night' or 'day'")
    return out


def _beam_in_gauss(beam_in, default_fwhm: float = CB_N_FWHM_IN) -> dict:
    """The Gaussian input beam of a route N (or P) map with its default filled (common_beam_spec)."""
    if beam_in is None or beam_in == 'gauss':
        beam_in = {'kind': 'gauss'}
    if not isinstance(beam_in, dict):
        raise ValueError(f"a route N common_beam beam_in must be 'gauss' or a dict, got {beam_in!r}")
    extra = set(beam_in) - {'kind', 'fwhm'}
    if extra:
        raise ValueError(f"a route N common_beam beam_in has keys {sorted(extra)} that do not apply")
    if beam_in.get('kind', 'gauss') != 'gauss':
        raise ValueError(f"a route N input beam is a Gaussian (kind 'gauss'), got {beam_in!r}")
    fwhm = beam_in.get('fwhm', default_fwhm)
    if isinstance(fwhm, bool) or not isinstance(fwhm, (int, float)) or not fwhm > 0:
        raise ValueError(f"a Gaussian input beam needs a positive fwhm [arcmin], got {fwhm!r}")
    return {'kind': 'gauss', 'fwhm': float(fwhm)}


def common_beam_spec(map_cfg: dict) -> dict:
    """The resolved ``common_beam`` of a route S or route N map config (module docstring),
    defaults filled.

    Args:
        map_cfg: A route S or route N map config with a ``common_beam`` dict.

    Returns:
        Dict with ``root``, ``beam_root`` (None if absent), ``target``, ``fwhm`` (arcmin, gauss),
        ``band`` and ``target_array`` (band), ``lmax``, ``taper`` ((l_start, l_end) or None),
        ``beam_in`` (dict: ``kind``, ``array`` and for day beams ``region``, ``variant``; for
        route N ``kind`` 'gauss' and ``fwhm``), ``freq`` (None for route N), ``suffix`` (appended
        to the native tag) and ``identity`` (True if the map is its own target: no
        reconvolution, the native file and tag).

    Raises:
        ValueError: On a missing or inconsistent key (e.g. fwhm with a band target, a taper that
            ends above lmax, an unknown target or band).
    """
    cb = map_cfg.get('common_beam')
    if not isinstance(cb, dict):
        raise ValueError(f"common_beam must be a dict, got {cb!r}")
    extra = set(cb) - CB_KEYS
    if extra:
        raise ValueError(f"common_beam {cb} has keys {sorted(extra)} that do not apply")
    if not cb.get('root'):
        raise ValueError(f"common_beam {cb} needs root (the folder of the reconvolved maps)")
    target = cb.get('target')
    if target not in CB_TARGETS:
        raise ValueError(f"common_beam target {target!r}; one of {CB_TARGETS}")
    route_n = map_cfg.get('route') in ('N', 'P')   # a Gaussian input beam (route P: the Planck band's)
    if map_cfg.get('route') == 'P':
        if map_cfg.get('freq') not in PLANCK_FREQS:
            raise ValueError(f"unknown Planck freq {map_cfg.get('freq')!r}; one of {PLANCK_FREQS}")
        freq, map_array = None, None
        default_fwhm_in = PLANCK_FWHM_ARCMIN[map_cfg['freq']]
    elif route_n:
        freq, map_array = None, None
        default_fwhm_in = CB_N_FWHM_IN
    else:
        freq = map_cfg['freq']
        map_array = map_cfg['array'] if map_cfg.get('granularity') == 'array' else COADD_ARRAYS[freq]
    spec = {'root': cb['root'], 'beam_root': cb.get('beam_root'), 'target': target, 'fwhm': None,
            'band': None, 'target_array': None, 'freq': freq}
    if target == 'gauss':
        if cb.get('band') is not None:
            raise ValueError(f"a Gaussian target takes no band: {cb}")
        fwhm = cb.get('fwhm')
        if isinstance(fwhm, bool) or not isinstance(fwhm, (int, float)) or not fwhm > 0:
            raise ValueError(f"a Gaussian target needs a positive fwhm [arcmin], got {fwhm!r}")
        spec['fwhm'] = float(fwhm)
        suffix = f"-cb{float(fwhm):g}"
    else:
        if cb.get('fwhm') is not None:
            raise ValueError(f"a band target takes no fwhm: {cb}")
        band = cb.get('band')
        if band not in SF_FREQS:
            raise ValueError(f"common_beam band {band!r}; one of {SF_FREQS}")
        spec.update(band=band, target_array=COADD_ARRAYS[band])
        suffix = f"-cb{band}"
    defaults = CB_DEFAULTS[target]
    lmax = _int_key(cb.get('lmax', defaults['lmax']), 'lmax')
    taper = cb['taper'] if 'taper' in cb else defaults['taper']
    if taper is not None:
        if len(taper) != 2:
            raise ValueError(f"common_beam taper must be [l_start, l_end] or null, got {taper!r}")
        taper = (_int_key(taper[0], 'taper start'), _int_key(taper[1], 'taper end'))
        if not taper[0] < taper[1] <= lmax:
            raise ValueError(f"common_beam taper {taper} must have l_start < l_end <= lmax = {lmax}")
    if target == 'gauss':
        # always the taper (the output beam is B_target T, not a plain Gaussian), then l_max where
        # it is not the taper's end
        if taper is None:
            suffix += f"-tnone-l{lmax}"
        else:
            suffix += f"-t{taper[0]}-{taper[1]}" + (f"-l{lmax}" if lmax != taper[1] else '')
    else:
        if lmax != defaults['lmax']:
            suffix += f"-l{lmax}"
        if taper != defaults['taper']:
            suffix += '-tnone' if taper is None else f"-t{taper[0]}-{taper[1]}"
    if route_n:
        beam_in = _beam_in_gauss(cb.get('beam_in'), default_fwhm_in)
        if beam_in['fwhm'] != default_fwhm_in:
            suffix += f"-bin-gauss{beam_in['fwhm']:g}"
        identity = target == 'gauss' and taper is None and spec['fwhm'] == beam_in['fwhm']
        spec.update(lmax=lmax, taper=taper, beam_in=beam_in, suffix=suffix, identity=identity)
        return spec
    beam_in = _beam_in(cb.get('beam_in'), map_array)
    if beam_in['kind'] != 'night' or beam_in['array'] != map_array:
        parts = [beam_in['kind']] + ([beam_in['array']] if beam_in['array'] != map_array else [])
        if beam_in['kind'] == 'day':
            parts += [beam_in['region'], beam_in['variant']]
        suffix += '-bin-' + '-'.join(parts)
    identity = (target == 'band' and spec['band'] == freq and taper is None and beam_in['kind'] == 'night'
                and beam_in['array'] == spec['target_array'])
    spec.update(lmax=lmax, taper=taper, beam_in=beam_in, suffix=suffix, identity=identity)
    return spec


def resolve_map(map_cfg: dict, check_exists: bool = True) -> Tuple[str, str, str]:
    """Path, unit and tag of the map described by *map_cfg*.

    Args:
        map_cfg: Map keys (module docstring): ``route`` 'N', 'S' or 'P' with their keys and ``root``,
            or an explicit ``path``, ``tag`` and ``unit`` ('y' or 'uK') for any other map. A
            route S, N or P map with ``common_beam`` resolves to the reconvolved map (common_beam_spec).
        check_exists: Raise if the file is not on disk.

    Returns:
        (path, unit, tag); unit is 'y' or 'uK', the map's own unit.

    Raises:
        ValueError: On a missing or inconsistent key (e.g. beta for the fiducial NILC map, an
            array for a coadd, 'daynight' for a per-array map).
        FileNotFoundError: If check_exists and the file does not exist.
    """
    map_cfg = dict(map_cfg)
    if 'path' in map_cfg:
        _check_keys(map_cfg, OVERRIDE_KEYS)
        _require(map_cfg, ['path', 'tag', 'unit'])
        path, unit, tag = map_cfg['path'], map_cfg['unit'], map_cfg['tag']
        if unit not in UNIT_BUNIT:
            raise ValueError(f"unknown unit {unit!r}; one of {sorted(UNIT_BUNIT)}")
    elif map_cfg.get('route') == 'N':
        path, unit, tag = _resolve_nilc(map_cfg)
    elif map_cfg.get('route') == 'S':
        path, unit, tag = _resolve_single_frequency(map_cfg)
    elif map_cfg.get('route') == 'P':
        path, unit, tag = _resolve_planck(map_cfg)
    else:
        raise ValueError(f"map config needs route 'N', 'S' or 'P', or path, tag and unit: {map_cfg}")
    _check_tag(tag)
    if check_exists and not os.path.isfile(path):
        raise FileNotFoundError(f"map {tag}: no file {path}")
    return path, unit, tag


def common_beam_sidecar(map_cfg: dict) -> Optional[str]:
    """Path of the output-beam sidecar ``{tag}_beam.txt`` of a reconvolved map, None for a map
    without ``common_beam`` or one that resolves to its native file.

    The sidecar (written by make_tsz_common_beam_maps.py) has one '#' JSON line (tag, spec, the
    effective FWHM ``fwhm_eff_arcmin``, beam files, ...), a '#' line naming the columns, then the
    columns ell, B_out (the beam of the map, B_target T, normalised to 1 at ell = 0, without the
    pixel window), B_in, B_target, T, F = B_out / B_in, for ell = 0..lmax.
    """
    if map_cfg.get('route') not in ('S', 'N', 'P') or map_cfg.get('common_beam') is None:
        return None
    if common_beam_spec(map_cfg)['identity']:
        return None
    path = resolve_map(map_cfg, check_exists=False)[0]
    return path[:-len('.fits')] + '_beam.txt'


def map_nu_hz(map_cfg: dict) -> Optional[float]:
    """Nominal frequency [Hz] of a route S or P map (e.g. 'f090' -> 9e10), None otherwise.

    Only ThumbStack's ``cmbNu`` label; the filtering does not use it.
    """
    freq = map_cfg.get('freq')
    if (map_cfg.get('route') == 'S' and freq in SF_FREQS) or (map_cfg.get('route') == 'P' and freq in PLANCK_FREQS):
        return float(freq[1:]) * 1.e9
    return None


def positions_tag(positions_cfg: dict) -> str:
    """'data', or 'random-s{seed}' for random positions ('random-{label}-s{seed}' with the optional
    ``label`` key, for random sets drawn from another source catalogue).

    Raises:
        ValueError: On an unknown positions type, a random set without an integer seed or a label
            that is not lower-case letters and digits.
    """
    kind = positions_cfg.get('type', 'data')
    if kind == 'data':
        return 'data'
    if kind == 'random':
        seed = positions_cfg.get('seed')
        if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
            raise ValueError(f"random positions need a non-negative integer seed, got {seed!r}")
        label = positions_cfg.get('label')
        if label is None:
            return f'random-s{seed}'
        if not (isinstance(label, str) and label.isalnum() and label.islower()):
            raise ValueError(f"random positions label must be lower-case letters and digits, got {label!r}")
        return f'random-{label}-s{seed}'
    raise ValueError(f"unknown positions type {kind!r}; 'data' or 'random'")


def output_dir(root: str, filter_type: str, map_tag: str, mask_tag: str, positions: str,
               field: str, filter_cut: str, limit: Optional[int] = None, grid: Optional[str] = None) -> str:
    """Folder holding one ThumbStack folder per catalogue (``{cat_name}/``).

    ``{root}/spec_Y3_{filter_type}[_{grid}]/{map_tag}/{mask_tag}/{positions}/{field}_{filter_cut}[_limit{N}]``;
    a truncated catalogue (``--limit N``) goes to its own ``_limit{N}`` folder, and a run on its own
    aperture grid (``grid``, aperture_grid_tag) to its own ``spec_Y3_{filter_type}_{grid}`` folder.
    """
    for name, value in (('map_tag', map_tag), ('mask_tag', mask_tag), ('positions', positions)):
        if not value or '/' in value:
            raise ValueError(f"bad {name} {value!r}")
    if grid is not None and (not grid or '/' in grid or grid.startswith('.')):
        raise ValueError(f"bad aperture grid tag {grid!r}")
    leaf = f"{field}_{filter_cut}"
    if limit is not None:
        if int(limit) <= 0:
            raise ValueError(f"limit must be positive, got {limit}")
        leaf += f"_limit{int(limit)}"
    folder = f"spec_Y3_{filter_type}" + ('' if grid is None else f"_{grid}")
    return os.path.join(root, folder, map_tag, mask_tag, positions, leaf)


def filtering_path(out_dir: str, cat_name: str, filter_type: str) -> str:
    """Per-object filtering file of one catalogue: ``{out_dir}/{cat_name}/{filter_type}_filtering.npz``."""
    return os.path.join(out_dir, cat_name, f"{filter_type}_filtering.npz")


def random_catalogue_dir(root: str, seed: int, label: Optional[str] = None) -> str:
    """ThumbStack ``cat_dir`` of the random subsample: ``{root}/catalogues/random-s{seed}/``
    (``random-{label}-s{seed}`` with a label).

    The catalogue itself is ``{cat_dir}{cat_name}/{cat_fn}``, as for the data.
    """
    return os.path.join(root, 'catalogues', positions_tag({'type': 'random', 'seed': seed, 'label': label})) + '/'


def check_inside(path: str, root: str) -> str:
    """Return the real path of *path*, after checking it lies inside *root*.

    Raises:
        ValueError: If *path* is not strictly inside *root* (symbolic links resolved).
    """
    real, real_root = os.path.realpath(path), os.path.realpath(root)
    if not real.startswith(real_root.rstrip(os.sep) + os.sep):
        raise ValueError(f"refusing to write {path}: outside the output root {root}")
    return real
