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
- anything else: ``{path, tag, unit}`` given explicitly.

The file names are those of the DR6.02 release on CFS (``$DR6/nilc/published/`` and
``$DR6/maps/published/``); the directory is the config key ``root``.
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

N_KEYS = {'route', 'root', 'deproj', 'beta', 'T'}
S_KEYS = {'route', 'root', 'data', 'time', 'freq', 'sources', 'granularity', 'array'}
OVERRIDE_KEYS = {'path', 'tag', 'unit'}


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
        return os.path.join(map_cfg['root'], NILC_PREFIX + '.fits'), 'y', 'nilc-fid'
    if deproj not in NILC_DEPROJ:
        raise ValueError(f"unknown NILC deprojection {deproj!r}; one of 'none', {sorted(NILC_DEPROJ)}")
    _require(map_cfg, ['beta', 'T'])
    beta, temp = float(map_cfg['beta']), float(map_cfg['T'])
    fname = f"{NILC_PREFIX}_deproj_{NILC_DEPROJ[deproj]}_{beta:.1f}_{temp:.1f}.fits"
    return os.path.join(map_cfg['root'], fname), 'y', f"nilc-{deproj}_b{beta:.1f}_T{temp:.1f}"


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
    return os.path.join(map_cfg['root'], fname), 'uK', tag


def resolve_map(map_cfg: dict, check_exists: bool = True) -> Tuple[str, str, str]:
    """Path, unit and tag of the map described by *map_cfg*.

    Args:
        map_cfg: Map keys (module docstring): ``route`` 'N' or 'S' with their keys and ``root``,
            or an explicit ``path``, ``tag`` and ``unit`` ('y' or 'uK') for any other map.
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
    else:
        raise ValueError(f"map config needs route 'N' or 'S', or path, tag and unit: {map_cfg}")
    _check_tag(tag)
    if check_exists and not os.path.isfile(path):
        raise FileNotFoundError(f"map {tag}: no file {path}")
    return path, unit, tag


def map_nu_hz(map_cfg: dict) -> Optional[float]:
    """Nominal frequency [Hz] of a route S map (e.g. 'f090' -> 9e10), None otherwise.

    Only ThumbStack's ``cmbNu`` label; the filtering does not use it.
    """
    freq = map_cfg.get('freq')
    if map_cfg.get('route') == 'S' and freq in SF_FREQS:
        return float(freq[1:]) * 1.e9
    return None


def positions_tag(positions_cfg: dict) -> str:
    """'data', or 'random-s{seed}' for random positions.

    Raises:
        ValueError: On an unknown positions type or a random set without an integer seed.
    """
    kind = positions_cfg.get('type', 'data')
    if kind == 'data':
        return 'data'
    if kind == 'random':
        seed = positions_cfg.get('seed')
        if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
            raise ValueError(f"random positions need a non-negative integer seed, got {seed!r}")
        return f'random-s{seed}'
    raise ValueError(f"unknown positions type {kind!r}; 'data' or 'random'")


def output_dir(root: str, filter_type: str, map_tag: str, mask_tag: str, positions: str,
               field: str, filter_cut: str, limit: Optional[int] = None) -> str:
    """Folder holding one ThumbStack folder per catalogue (``{cat_name}/``).

    ``{root}/spec_Y3_{filter_type}/{map_tag}/{mask_tag}/{positions}/{field}_{filter_cut}[_limit{N}]``;
    a truncated catalogue (``--limit N``) goes to its own ``_limit{N}`` folder.
    """
    for name, value in (('map_tag', map_tag), ('mask_tag', mask_tag), ('positions', positions)):
        if not value or '/' in value:
            raise ValueError(f"bad {name} {value!r}")
    leaf = f"{field}_{filter_cut}"
    if limit is not None:
        if int(limit) <= 0:
            raise ValueError(f"limit must be positive, got {limit}")
        leaf += f"_limit{int(limit)}"
    return os.path.join(root, f"spec_Y3_{filter_type}", map_tag, mask_tag, positions, leaf)


def filtering_path(out_dir: str, cat_name: str, filter_type: str) -> str:
    """Per-object filtering file of one catalogue: ``{out_dir}/{cat_name}/{filter_type}_filtering.npz``."""
    return os.path.join(out_dir, cat_name, f"{filter_type}_filtering.npz")


def random_catalogue_dir(root: str, seed: int) -> str:
    """ThumbStack ``cat_dir`` of the random subsample: ``{root}/catalogues/random-s{seed}/``.

    The catalogue itself is ``{cat_dir}{cat_name}/{cat_fn}``, as for the data.
    """
    return os.path.join(root, 'catalogues', positions_tag({'type': 'random', 'seed': seed})) + '/'


def check_inside(path: str, root: str) -> str:
    """Return the real path of *path*, after checking it lies inside *root*.

    Raises:
        ValueError: If *path* is not strictly inside *root* (symbolic links resolved).
    """
    real, real_root = os.path.realpath(path), os.path.realpath(root)
    if not real.startswith(real_root.rstrip(os.sep) + os.sep):
        raise ValueError(f"refusing to write {path}: outside the output root {root}")
    return real
