"""
tsz_selections.py
Row-aligned sub-sample selections of the tSZ catalogues (NOTES/tsz/design_phase1.md, "Shared
interface: selection files"): radio-clean / radio-matched (NVSS, tsz_radio.py), NGC / SGC,
DES / non-DES, stellar-mass bins and the objects of the HSC lensing measurement. Each is a boolean
``keep`` over the rows of the ThumbStack ``.txt`` catalogue that was filtered, applied offline by
the stacking (no refiltering).

    python -u tsz_selections.py -p configs/tsz/selections_LRG.yaml [--cat-names ...]
        [--positions data random-s1] [--only radio field mass lensing] [--workers 4] [--dry-run]

Output: ``{root}/selections/{positions}/{field}_{filter_cut}/{cat_name}/{sel_name}.npz`` with
``keep`` (N,) bool, ``meta`` (a JSON string: sel_name, definition, parameters, source files,
catalogue_file, catalogue_size, catalogue_mtime, n_obj, n_keep, git commit, timestamp, and the
verification against the existing kSZ split catalogues where there is one) and extra arrays
(``sep_arcmin`` and ``flux_mjy`` of the nearest NVSS source for the radio selections, ``logmstar``
for the mass bins). The per-radius NVSS counts go to ``{root}/external/nvss/matches/{positions}/
{field}_{filter_cut}/{cat_name}/nvss_match.npz``, and a summary of every selection to
``{root}/selections/summary/{config stem}.csv`` and ``.json``.

Definitions, as in the existing kSZ pipeline:

- ``field-NGC`` / ``field-SGC``: the Galactic cap, Galactic latitude b > 0 / b < 0. The pipeline
  takes NGC and SGC from the DESI LSS files of each cap (``desi/spec_Y3/catalogue/
  prepare_catalogue_yaml.py``, column ``GC`` of the intermediate CSVs); b > 0 reproduces that column.
- ``des`` / ``nondes``: ``des`` is SGC and inside the DES Y3 footprint (HEALPix map
  ``desi/spec_Y3/catalogue/masks/mask_desy3_footprint.fits``, value > 0 at ``ang2pix(nside, RA,
  Dec, lonlat=True)``), as the ``SGC_DES`` catalogues of ``prepare_catalogue_DES.py``; ``nondes``
  is the rest of the catalogue (NGC + SGC outside DES), as its ``full_nonDES`` catalogues.
  ``sgc-nondes`` is SGC outside DES (its ``SGC_nonDES``).
- ``mstar-bin{i}of{n}``: ``mass_filter_utils.compute_mass_mask`` with ``strategy:
  percentile_bins``, ``n_bins: n``, ``bin_idx: i`` (0-based, as the kSZ ``mbin{i}of{n}`` folders)
  on the ``LOGMSTAR`` column of the intermediate CSV that is row aligned with the catalogue
  (``mass_filter_utils.get_csv_path``); with ``drop_zero_mass`` (the default, as in every v2-filter
  mass config) LOGMSTAR <= 0 is no mass and in no bin. Otherwise the name ends in ``-withzero``.
- ``radio-clean_nvss_r{R}`` / ``radio-matched_nvss_r{R}``: tsz_radio.py.
- ``hsc-paired`` (the name is a config key): objects with at least one HSC source pair in any
  radial bin of any HSC source bin the lensing combines for the sample, i.e. the objects that enter
  the DESIxHSC-Lensing ΔΣ. Pair counts (``sum 1``) from its precompute tables, the lens tables at
  data positions and the random tables at random positions (the tSZ randoms are rows of the
  lensing's random files), matched to the catalogue by position (every catalogue row exactly once
  per table, within ``match_tol_arcsec``); the source bins from the lensing config's
  ``hsc.z_bins``. The lensing additionally keeps only objects that pass ThumbStack's point-source
  cut, which the stacking applies too; the verification applies that cut from a filtering file
  and compares with the lensing product's ``SM_NLP`` header (stacked-set lenses with pairs).

Every selection's meta also holds ``code`` (path, size, SHA-256 of tsz_radio.py, tsz_selections.py
and the config, and the git state) and ``verification`` with a ``status`` (``exact``, ``MISMATCH``
or why there is no reference); the radio ones the chance-alignment expectation 1 - exp(-n pi R^2)
for the mean NVSS density n next to the measured fraction, and a ``caveat`` where it exceeds
``caveat_chance_above``. Relative config paths (``des_mask``) are resolved against desi/spec_Y3/.
"""

import argparse
import datetime
import json
import os
import subprocess
import sys
import time
from typing import Dict, List, Optional, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

import tsz_radio  # noqa: E402
from tsz_maps import check_inside, positions_tag as tsz_maps_positions_tag  # noqa: E402

# RA, DEC [deg] of a CSV must equal the catalogue's to this tolerance to count as row aligned
POSITION_TOLERANCE = 1.e-8
FIELD_METHODS = ('galactic_b',)


##################################################################################
# Paths, files and metadata

def positions_tag(pos_cfg: dict) -> str:
    """``data``, ``random-s{seed}`` or ``random-{label}-s{seed}`` (tsz_maps.positions_tag)."""
    if pos_cfg.get('type') in ('data', 'random'):
        return tsz_maps_positions_tag(pos_cfg)
    raise ValueError(f"positions type must be 'data' or 'random', got {pos_cfg!r}")


def selection_dir(root: str, positions: str, field: str, filter_cut: str, cat_name: str) -> str:
    """``{root}/selections/{positions}/{field}_{filter_cut}/{cat_name}``."""
    return os.path.join(root, 'selections', positions, f"{field}_{filter_cut}", cat_name)


def selection_path(root: str, positions: str, field: str, filter_cut: str, cat_name: str, sel_name: str) -> str:
    """``{root}/selections/{positions}/{field}_{filter_cut}/{cat_name}/{sel_name}.npz``."""
    return os.path.join(selection_dir(root, positions, field, filter_cut, cat_name), f"{sel_name}.npz")


def match_path(root: str, positions: str, field: str, filter_cut: str, cat_name: str) -> str:
    """Per-object NVSS match table: ``{root}/external/nvss/matches/{positions}/{field}_{filter_cut}/{cat_name}/nvss_match.npz``."""
    return os.path.join(root, 'external', 'nvss', 'matches', positions, f"{field}_{filter_cut}", cat_name,
                        'nvss_match.npz')


def catalogue_stat(path: str) -> dict:
    """``catalogue_file``, ``catalogue_size`` [bytes] and ``catalogue_mtime``, as in the filtering ``.npz``."""
    st = os.stat(path)
    return {'catalogue_file': path, 'catalogue_size': int(st.st_size), 'catalogue_mtime': float(st.st_mtime)}


def git_state() -> Tuple[Optional[str], Optional[bool]]:
    """(commit, dirty) of the worktree this script lives in; (None, None) if git fails."""
    try:
        commit = subprocess.run(['git', '-C', REPO, 'rev-parse', 'HEAD'], capture_output=True,
                                text=True, check=True).stdout.strip()
        dirty = subprocess.run(['git', '-C', REPO, 'status', '--porcelain'],
                               capture_output=True, text=True, check=True).stdout.strip() != ''
        return commit, dirty
    except (OSError, subprocess.CalledProcessError):
        return None, None


def resolve_path(path: Optional[str]) -> Optional[str]:
    """A config path: absolute as given, relative to this script's folder (desi/spec_Y3/) otherwise."""
    if path is None or os.path.isabs(path):
        return path
    return os.path.normpath(os.path.join(HERE, path))


def code_provenance(config_path: Optional[str] = None) -> dict:
    """Path, size, mtime and SHA-256 of the code that writes the selections (and of the config),
    so a selection identifies what made it whatever the git state."""
    files = {'tsz_radio.py': tsz_radio.__file__, 'tsz_selections.py': os.path.abspath(__file__)}
    if config_path is not None:
        files['config'] = config_path
    out = {k: tsz_radio.file_info(v, checksum=True) for k, v in files.items()}
    out['git_commit'], out['git_dirty'] = git_state()
    return out


def write_selection(path: str, root: str, keep: np.ndarray, meta: dict, provenance: Optional[dict] = None,
                    **extras) -> dict:
    """Write one selection file (temp-then-replace, inside *root*).

    Args:
        path: Output path (selection_path).
        root: Every output lies inside this folder.
        keep: (N,) boolean, one entry per catalogue row.
        meta: Must hold ``sel_name``, ``definition``, ``catalogue_file``, ``catalogue_size`` and
            ``catalogue_mtime``; ``n_obj``, ``n_keep``, the git state and a timestamp are added.
        provenance: Stored as ``meta['code']`` (code_provenance).
        **extras: Optional (N,) arrays stored next to ``keep``.

    Returns:
        The metadata written.
    """
    keep = np.asarray(keep)
    if keep.dtype != bool or keep.ndim != 1:
        raise ValueError(f"keep must be a 1-D bool array, got {keep.dtype} {keep.shape}")
    for key in ('sel_name', 'definition', 'catalogue_file', 'catalogue_size', 'catalogue_mtime'):
        if key not in meta:
            raise ValueError(f"selection meta needs {key!r}")
    for k, v in extras.items():
        if np.shape(v)[0] != keep.size:
            raise ValueError(f"extra array {k!r} has {np.shape(v)[0]} rows, keep has {keep.size}")
    commit, dirty = git_state()
    meta = dict(meta, n_obj=int(keep.size), n_keep=int(keep.sum()), git_commit=commit, git_dirty=dirty,
                timestamp=datetime.datetime.utcnow().isoformat() + 'Z')
    if provenance is not None:
        meta['code'] = provenance
    tsz_radio.write_npz_atomic(path, root, keep=keep, meta=json.dumps(meta), **extras)
    return meta


def load_selection(path: str, catalogue_file: Optional[str] = None, n_obj: Optional[int] = None,
                   check_stat: bool = True) -> Tuple[np.ndarray, dict, Dict[str, np.ndarray]]:
    """Read a selection file and check it belongs to the catalogue.

    Args:
        path: Selection ``.npz``.
        catalogue_file: If given, the selection's catalogue must be this file and (with
            *check_stat*) still have the recorded size and mtime.
        n_obj: If given, the number of rows must equal it (e.g. the filtering's N).
        check_stat: Compare size and mtime of *catalogue_file* with the recorded ones.

    Returns:
        ``(keep, meta, extras)``.

    Raises:
        ValueError: On a length, catalogue, size or mtime mismatch.
    """
    with np.load(path) as d:
        keep = d['keep']
        meta = json.loads(str(d['meta']))
        extras = {k: d[k] for k in d.files if k not in ('keep', 'meta')}
    if keep.size != meta['n_obj']:
        raise ValueError(f"{path}: {keep.size} rows, meta says {meta['n_obj']}")
    if n_obj is not None and keep.size != int(n_obj):
        raise ValueError(f"{path}: {keep.size} rows, expected {n_obj}")
    if catalogue_file is not None:
        if os.path.realpath(catalogue_file) != os.path.realpath(meta['catalogue_file']):
            raise ValueError(f"{path} was made for {meta['catalogue_file']}, not {catalogue_file}")
        if check_stat:
            st = catalogue_stat(catalogue_file)
            if (st['catalogue_size'], st['catalogue_mtime']) != (meta['catalogue_size'], meta['catalogue_mtime']):
                raise ValueError(f"{catalogue_file} changed since {path} was made (size or mtime)")
    return keep, meta, extras


##################################################################################
# Readers

def read_catalogue_radec(path: str) -> Tuple[np.ndarray, np.ndarray]:
    """RA, Dec [deg] of a ThumbStack ``.txt`` catalogue (columns 0 and 1), read column-wise."""
    # round_trip: the values equal np.loadtxt's (pandas' default parser can differ in the last bit)
    df = pd.read_csv(path, delim_whitespace=True, header=None, usecols=[0, 1], dtype=np.float64,
                     float_precision='round_trip')
    return df[0].values, df[1].values


def read_csv_columns(path: str, columns: List[str]) -> pd.DataFrame:
    """*columns* of an intermediate CSV, in file order."""
    return pd.read_csv(path, usecols=columns)[columns]


def check_alignment(csv_ra: np.ndarray, csv_dec: np.ndarray, ra: np.ndarray, dec: np.ndarray, what: str) -> float:
    """Check that a CSV is row aligned with the catalogue (same length, RA and Dec within POSITION_TOLERANCE).

    Returns:
        The largest RA or Dec difference [deg].
    """
    if csv_ra.size != ra.size:
        raise ValueError(f"{what}: {csv_ra.size} rows, the catalogue has {ra.size}")
    diff = float(max(np.max(np.abs(csv_ra - ra)), np.max(np.abs(csv_dec - dec)))) if ra.size else 0.
    if not diff <= POSITION_TOLERANCE:
        raise ValueError(f"{what}: RA or Dec differs from the catalogue by up to {diff} deg")
    return diff


##################################################################################
# Definitions

def galactic_latitude(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    """Galactic latitude b [deg] of ICRS RA, Dec [deg] (astropy)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    return SkyCoord(ra=np.asarray(ra_deg) * u.deg, dec=np.asarray(dec_deg) * u.deg, frame='icrs').galactic.b.deg


def ngc_mask(ra_deg: np.ndarray, dec_deg: np.ndarray, method: str = 'galactic_b') -> np.ndarray:
    """True in the north Galactic cap (b > 0)."""
    if method != 'galactic_b':
        raise ValueError(f"field method must be one of {FIELD_METHODS}, got {method!r}")
    return galactic_latitude(ra_deg, dec_deg) > 0.


def read_healpix_mask(path: str) -> np.ndarray:
    """A HEALPix map in RING order, read as ``prepare_catalogue_DES.py`` does (healpy.read_map defaults)."""
    import healpy
    try:
        return healpy.read_map(path, verbose=False)
    except TypeError:  # newer healpy has no verbose
        return healpy.read_map(path)


def in_footprint(ra_deg: np.ndarray, dec_deg: np.ndarray, hp_map: np.ndarray, threshold: float = 0.) -> np.ndarray:
    """True where the HEALPix map (RING) at RA, Dec is above *threshold*."""
    import healpy
    nside = healpy.npix2nside(hp_map.size)
    return hp_map[healpy.ang2pix(nside, np.asarray(ra_deg), np.asarray(dec_deg), lonlat=True)] > threshold


def mass_sel_name(n_bins: int, bin_idx: int, drop_zero_mass: bool = True) -> str:
    """``mstar-bin{i}of{n}`` (0-based i), with ``-withzero`` when LOGMSTAR <= 0 is kept as a mass."""
    if not 0 <= int(bin_idx) < int(n_bins):
        raise ValueError(f"bin_idx {bin_idx} outside 0..{int(n_bins) - 1}")
    return f"mstar-bin{int(bin_idx)}of{int(n_bins)}" + ('' if drop_zero_mass else '-withzero')


def mass_keep(logmstar: np.ndarray, n_bins: int, bin_idx: int, drop_zero_mass: bool = True) -> Tuple[np.ndarray, list]:
    """The kSZ pipeline's percentile mass bin, and the bin edges [log10 M*] it implies."""
    from mass_filter_utils import compute_mass_mask
    cfg = {'strategy': 'percentile_bins', 'n_bins': int(n_bins), 'bin_idx': int(bin_idx),
           'drop_zero_mass': bool(drop_zero_mass)}
    keep = compute_mass_mask(logmstar, cfg)
    lm = np.asarray(logmstar, dtype=float)
    if drop_zero_mass:
        lm = np.where(lm <= 0, np.nan, lm)
    edges = np.nanpercentile(lm, np.linspace(0, 100, int(n_bins) + 1))
    return np.asarray(keep, dtype=bool), [float(e) for e in edges]


##################################################################################
# Verification against the existing split catalogues

def compare_with_catalogue(ra: np.ndarray, dec: np.ndarray, keep: np.ndarray, split_file: str) -> dict:
    """Compare the kept rows with an existing split catalogue by exact (RA, Dec) values.

    Returns:
        ``n_keep``, ``n_split`` (rows of the split file), ``n_keep_not_in_split``,
        ``n_split_not_in_keep`` and ``exact`` (all three agree).
    """
    s_ra, s_dec = read_catalogue_radec(split_file)
    a = ra[keep] + 1j * dec[keep]
    b = s_ra + 1j * s_dec
    out = {'split_file': split_file, 'n_keep': int(a.size), 'n_split': int(b.size),
           'n_keep_not_in_split': int(np.sum(~np.isin(a, b))), 'n_split_not_in_keep': int(np.sum(~np.isin(b, a)))}
    out['exact'] = out['n_keep'] == out['n_split'] and out['n_keep_not_in_split'] == 0 and out['n_split_not_in_keep'] == 0
    return out


##################################################################################
# Config

def load_config(path: str) -> dict:
    with open(path) as f:
        cfg = yaml.safe_load(f)
    for key in ('output', 'data', 'positions', 'selections'):
        if key not in cfg:
            raise ValueError(f"{path}: missing section {key!r}")
    return cfg


def catalogue_file(cfg: dict, pos_cfg: dict, cat_name: str) -> str:
    """The ThumbStack ``.txt`` of one catalogue at these positions."""
    data = cfg['data']
    cat_dir = pos_cfg.get('cat_dir', data['cat_dir']).format(cat_type=data['cat_type'])
    cat_fn = data['cat_fn'].format(field=data['field'], filter_cut=data['filter_cut'])
    return os.path.join(cat_dir, cat_name, cat_fn)


def plan(cfg: dict, cat_names=None, positions=None, only=None) -> List[dict]:
    """One entry per (positions, catalogue): the catalogue file and the selection kinds to make."""
    out = []
    for pos_cfg in cfg['positions']:
        ptag = positions_tag(pos_cfg)
        if positions and ptag not in positions:
            continue
        kinds = [k for k in pos_cfg.get('selections', ['radio', 'field', 'mass']) if k in cfg['selections']]
        if only:
            kinds = [k for k in kinds if k in only]
        names = pos_cfg.get('cat_names', cfg['data']['cat_names'])
        for name in names:
            if cat_names and name not in cat_names:
                continue
            out.append({'positions': ptag, 'pos_cfg': pos_cfg, 'cat_name': name, 'kinds': kinds,
                        'catalogue_file': catalogue_file(cfg, pos_cfg, name)})
    return out


##################################################################################
# Selections of one catalogue

def radio_selections(entry: dict, cfg: dict, matcher: 'tsz_radio.RadioMatcher', nvss_meta: dict,
                     ra: np.ndarray, dec: np.ndarray, cstat: dict, workers: int) -> List[dict]:
    """Cross-match with NVSS, write the match table and the clean / matched selections."""
    root, data = cfg['output']['root'], cfg['data']
    rcfg = cfg['selections']['radio']
    radii = [float(r) for r in rcfg.get('radii_arcmin', tsz_radio.DEFAULT_RADII_ARCMIN)]
    dec_limit = float(rcfg.get('dec_limit_deg', -40.))
    kinds = rcfg.get('kinds', ['clean', 'matched'])
    caveat_above = float(rcfg.get('caveat_chance_above', 0.5))
    prov = cfg.get('_provenance')
    rows = []
    for smin in rcfg.get('min_flux_mjy', [None]):
        m = matcher if smin is None else matcher.subset(smin)
        res = m.match(ra, dec, radii, workers=workers)
        density = tsz_radio.mean_density_per_deg2(m.n_sources, dec_limit)
        print(f"[radio] {entry['positions']}/{entry['cat_name']}: {ra.size} objects matched to {m.n_sources} "
              f"sources (smin={smin}) in {res['seconds']:.1f} s (tree built in {m.build_seconds:.1f} s)")
        if smin is None:
            mpath = match_path(root, entry['positions'], data['field'], data['filter_cut'], entry['cat_name'])
            mmeta = dict(cstat, radii_arcmin=list(res['radii_arcmin']), nvss=nvss_meta, n_obj=int(ra.size), code=prov,
                         seconds=res['seconds'], timestamp=datetime.datetime.utcnow().isoformat() + 'Z')
            tsz_radio.write_npz_atomic(mpath, root, sep_arcmin=res['sep_arcmin'],
                                       nearest_flux_mjy=res['nearest_flux_mjy'], nearest_index=res['nearest_index'],
                                       radii_arcmin=res['radii_arcmin'], n_within=res['n_within'],
                                       flux_within_mjy=res['flux_within_mjy'], meta=json.dumps(mmeta))
        for j, r in enumerate(res['radii_arcmin']):
            covered = tsz_radio.coverage(dec, r, dec_limit)
            frac = float(np.mean(res['n_within'][:, j] > 0))
            chance = tsz_radio.chance_fraction(density, r)
            caveat = None
            if chance > caveat_above:
                caveat = (f"the cut is decided mostly by unrelated background sources: the chance-alignment "
                          f"expectation within {r} arcmin is {chance:.3f} against {frac:.3f} measured, and the "
                          f"clean selection keeps {1. - frac:.1%} of the objects")
            for kind in kinds:
                name = tsz_radio.sel_name(kind, r, smin)
                keep = tsz_radio.radio_keep(res['n_within'][:, j], covered, kind)
                definition = (f"{'no' if kind == 'clean' else 'at least one'} NVSS source "
                              f"{'' if smin is None else f'of >= {smin} mJy '}within {r} arcmin "
                              f"(separation <= R){' and the disk inside NVSS (dec - R >= ' + str(dec_limit) + ' deg)' if kind == 'clean' else ''}")
                meta = dict(cstat, sel_name=name, definition=definition, kind=f'radio-{kind}',
                            parameters={'catalogue': 'nvss', 'radius_arcmin': r, 'min_flux_mjy': smin,
                                        'dec_limit_deg': dec_limit, 'inclusive': True},
                            sources=[nvss_meta['source_file'], nvss_meta['npz_file']],
                            n_outside_coverage=int(np.sum(~covered)), frac_with_source_within_R=frac,
                            chance_expected_frac=chance,
                            chance_expected_definition=('1 - exp(-n pi R^2), n = NVSS sources used / area of '
                                                        f'the sky north of {dec_limit} deg'),
                            nvss_mean_density_per_deg2=density, nvss_area_deg2=tsz_radio.cap_area_deg2(dec_limit),
                            verification={'status': 'no reference: a new selection'})
                if caveat:
                    meta['caveat'] = caveat
                path = selection_path(root, entry['positions'], data['field'], data['filter_cut'], entry['cat_name'], name)
                meta = write_selection(path, root, keep, meta, prov, sep_arcmin=res['sep_arcmin'].astype(np.float32),
                                       flux_mjy=res['nearest_flux_mjy'].astype(np.float32),
                                       n_within=res['n_within'][:, j].astype(np.int16))
                rows.append(summary_row(entry, meta, path, radius_arcmin=r, min_flux_mjy=smin,
                                        frac_with_source_within_R=frac, chance_expected_frac=chance,
                                        verify_status='no reference: a new selection', caveat=caveat))
    return rows


def field_selections(entry: dict, cfg: dict, ra: np.ndarray, dec: np.ndarray, cstat: dict) -> List[dict]:
    """field-NGC / field-SGC, and with a DES mask des / nondes / sgc-nondes; verified against the
    existing split catalogues and the CSV ``GC`` column where the config names them."""
    root, data = cfg['output']['root'], cfg['data']
    fcfg = cfg['selections']['field']
    method = fcfg.get('method', 'galactic_b')
    ngc = ngc_mask(ra, dec, method)
    sels = {'field-NGC': (ngc, f"north Galactic cap, Galactic latitude b > 0 ({method})"),
            'field-SGC': (~ngc, f"south Galactic cap, Galactic latitude b < 0 ({method})")}
    sources = []
    des_mask = resolve_path(fcfg.get('des_mask'))
    if des_mask:
        hp_map = read_healpix_mask(des_mask)
        des_in = in_footprint(ra, dec, hp_map, float(fcfg.get('des_threshold', 0.)))
        sources.append(tsz_radio.file_info(des_mask, checksum=True))
        des = ~ngc & des_in
        dtxt = f"DES Y3 footprint map {os.path.basename(des_mask)} > {fcfg.get('des_threshold', 0.)}"
        sels.update({'des': (des, f"SGC (b < 0) and inside the {dtxt} (the SGC_DES catalogues)"),
                     'nondes': (~des, f"not des: NGC, and SGC outside the {dtxt} (the full_nonDES catalogues)"),
                     'sgc-nondes': (~ngc & ~des_in, f"SGC (b < 0) outside the {dtxt} (the SGC_nonDES catalogues)")})
    verify = {}
    if entry['positions'] == 'data':
        # the CSV GC column (the pipeline's own NGC / SGC label), row aligned with the catalogue
        gc_csv = fcfg.get('gc_csv')
        if gc_csv:
            from mass_filter_utils import get_csv_path
            path = get_csv_path(entry['cat_name'], data['cat_type'], data['cat_dir'].format(cat_type=data['cat_type']),
                                data['field'], data['filter_cut'])
            df = read_csv_columns(path, ['RA', 'DEC', 'GC'])
            dmax = check_alignment(df['RA'].values, df['DEC'].values, ra, dec, path)
            gc = df['GC'].values.astype(str)
            n_mis = int(np.sum((gc == 'NGC') != ngc)) + int(np.sum(~np.isin(gc, ['NGC', 'SGC'])))
            verify['gc_column'] = {'csv': path, 'max_position_diff_deg': dmax, 'n_mismatch': n_mis,
                                   'n_NGC_csv': int(np.sum(gc == 'NGC')), 'n_SGC_csv': int(np.sum(gc == 'SGC'))}
            print(f"[field] {entry['cat_name']}: GC column of {os.path.basename(path)} vs b > 0: {n_mis} mismatches")
        for sname, split_fn in (fcfg.get('verify_split_fn') or {}).items():
            if sname not in sels:
                continue
            split = os.path.join(os.path.dirname(entry['catalogue_file']),
                                 split_fn.format(filter_cut=data['filter_cut']))
            if not os.path.isfile(split):
                verify[sname] = {'split_file': split, 'missing': True}
                print(f"[field] {entry['cat_name']}: no split catalogue {split}")
                continue
            verify[sname] = compare_with_catalogue(ra, dec, sels[sname][0], split)
            print(f"[field] {entry['cat_name']} {sname}: {json.dumps(verify[sname])}")
    rows = []
    for name, (keep, definition) in sels.items():
        meta = dict(cstat, sel_name=name, definition=definition, kind='field',
                    parameters={'method': method, 'des_mask': des_mask, 'des_mask_config': fcfg.get('des_mask'),
                                'des_threshold': fcfg.get('des_threshold', 0.)},
                    sources=sources if name not in ('field-NGC', 'field-SGC') else [],
                    verification={k: v for k, v in verify.items() if k in (name, 'gc_column')})
        if entry['positions'] != 'data':
            status = 'no reference: random positions'
        elif name in verify and not verify[name].get('missing'):
            status = 'exact' if verify[name]['exact'] else 'MISMATCH'
        else:
            status = 'no reference: no split catalogue of this selection for this catalogue'
        meta['verification']['status'] = status
        path = selection_path(root, entry['positions'], data['field'], data['filter_cut'], entry['cat_name'], name)
        meta = write_selection(path, root, keep, meta, cfg.get('_provenance'))
        row = summary_row(entry, meta, path, verify_status=status)
        if name in verify and not verify[name].get('missing'):
            row.update(verify_n_split=verify[name]['n_split'], verify_exact=verify[name]['exact'],
                       verify_keep_not_in_split=verify[name]['n_keep_not_in_split'],
                       verify_split_not_in_keep=verify[name]['n_split_not_in_keep'])
        if 'gc_column' in verify:
            row.update(verify_gc_column_mismatches=verify['gc_column']['n_mismatch'])
        rows.append(row)
    return rows


def mass_selections(entry: dict, cfg: dict, ra: np.ndarray, dec: np.ndarray, cstat: dict) -> List[dict]:
    """mstar-bin{i}of{n} from the row-aligned intermediate CSV, as make_stacks_yaml.py's mass filter."""
    from mass_filter_utils import get_csv_path
    root, data = cfg['output']['root'], cfg['data']
    mcfg = cfg['selections']['mass']
    col = mcfg.get('col', 'LOGMSTAR')
    drop = bool(mcfg.get('drop_zero_mass', True))
    path = get_csv_path(entry['cat_name'], data['cat_type'], data['cat_dir'].format(cat_type=data['cat_type']),
                        data['field'], data['filter_cut'])
    df = read_csv_columns(path, ['RA', 'DEC', col])
    dmax = check_alignment(df['RA'].values, df['DEC'].values, ra, dec, path)
    lm = df[col].values.astype(np.float64)
    n_zero, n_nan = int(np.sum(lm <= 0)), int(np.sum(~np.isfinite(lm)))
    print(f"[mass] {entry['cat_name']}: {col} from {path} (row aligned, max |dRA|,|dDec| = {dmax:g} deg); "
          f"{n_zero} entries <= 0, {n_nan} not finite")
    expected = (mcfg.get('verify_counts') or {}).get(entry['cat_name'], {})
    rows = []
    for n in mcfg.get('n_bins', [3]):
        for i in range(int(n)):
            name = mass_sel_name(n, i, drop)
            keep, edges = mass_keep(lm, n, i, drop)
            definition = (f"stellar-mass bin {i} (0-based, lowest first) of {n} equal-count bins of {col} "
                          f"(mass_filter_utils.compute_mass_mask, percentile_bins"
                          f"{', drop_zero_mass: entries <= 0 are in no bin' if drop else ''})")
            meta = dict(cstat, sel_name=name, definition=definition, kind='mass',
                        parameters={'col': col, 'strategy': 'percentile_bins', 'n_bins': int(n), 'bin_idx': i,
                                    'drop_zero_mass': drop, 'edges': edges},
                        sources=[tsz_radio.file_info(path)], n_zero_mass=n_zero, n_nonfinite_mass=n_nan,
                        csv_max_position_diff_deg=dmax)
            if name in expected:
                exact = int(expected[name]) == int(keep.sum())
                meta['verification'] = {'expected_n_keep': int(expected[name]), 'source': mcfg.get('verify_source'),
                                        'exact': exact, 'status': 'exact' if exact else 'MISMATCH'}
            else:
                meta['verification'] = {'expected_n_keep': None, 'status': 'no reference: no kSZ count of this '
                                        'mass bin for this catalogue (no kSZ mass-bin run on it)'}
            spath = selection_path(root, entry['positions'], data['field'], data['filter_cut'], entry['cat_name'], name)
            meta = write_selection(spath, root, keep, meta, cfg.get('_provenance'), logmstar=lm.astype(np.float32))
            row = summary_row(entry, meta, spath, verify_status=meta['verification']['status'])
            if meta['verification']['expected_n_keep'] is not None:
                row.update(verify_expected=meta['verification']['expected_n_keep'],
                           verify_exact=meta['verification']['exact'])
            rows.append(row)
    return rows


def hsc_bins_from_lensing_config(path: str, lens_bin: int) -> List[int]:
    """HSC source bins the lensing combines for one DESI bin: ``hsc.z_bins`` parallel to ``desi.desi_bins``."""
    with open(path) as f:
        lcfg = yaml.safe_load(f)
    desi_bins = list(lcfg['desi']['desi_bins'])
    if int(lens_bin) not in desi_bins:
        raise ValueError(f"{path}: DESI bin {lens_bin} not in desi.desi_bins {desi_bins}")
    return [int(b) for b in lcfg['hsc']['z_bins'][desi_bins.index(int(lens_bin))]]


def pair_counts_by_position(ra: np.ndarray, dec: np.ndarray, tables: List[str], tol_arcsec: float,
                            chunk: int = 2000000, workers: int = 1) -> Tuple[np.ndarray, np.ndarray]:
    """Total source pairs per catalogue row, summed over precompute tables matched by position.

    The KD-tree is built on the catalogue and each table is streamed in chunks of rows (the random
    tables are up to 23 GB), so nothing assumes the table rows are aligned with the catalogue.

    Args:
        ra, dec: Catalogue positions [deg].
        tables: dsigma precompute tables (columns ``ra``, ``dec`` [deg], ``sum 1`` per radial bin).
        tol_arcsec: A table row matches the nearest catalogue row within this separation.
        chunk: Table rows read at a time.
        workers: KD-tree query threads.

    Returns:
        ``(n_pairs, max_sep_arcsec)``: (N,) int64 pairs summed over the radial bins and tables, and
        the largest separation of a match.

    Raises:
        ValueError: If a catalogue row is matched by no row or by more than one row of a table.
    """
    import fitsio
    from scipy.spatial import cKDTree
    tree = cKDTree(tsz_radio.radec_to_xyz(ra, dec))
    tol = 2. * np.sin(np.radians(tol_arcsec / 3600.) / 2.)
    n_pairs = np.zeros(ra.size, dtype=np.int64)
    max_sep = 0.
    for path in tables:
        n_match = np.zeros(ra.size, dtype=np.int64)
        with fitsio.FITS(path) as f:
            n_rows = f[1].get_nrows()
            for start in range(0, n_rows, chunk):
                t = f[1].read(columns=['ra', 'dec', 'sum 1'], rows=np.arange(start, min(start + chunk, n_rows)))
                d, i = tree.query(tsz_radio.radec_to_xyz(t['ra'], t['dec']), distance_upper_bound=tol,
                                  workers=workers)
                hit = np.isfinite(d)
                if hit.any():
                    np.add.at(n_match, i[hit], 1)
                    np.add.at(n_pairs, i[hit], t['sum 1'][hit].sum(axis=1).astype(np.int64))
                    max_sep = max(max_sep, float(np.degrees(2. * np.arcsin(d[hit].max() / 2.)) * 3600.))
        if np.any(n_match != 1):
            raise ValueError(f"{path}: {int(np.sum(n_match == 0))} catalogue rows unmatched and "
                             f"{int(np.sum(n_match > 1))} matched more than once within {tol_arcsec} arcsec")
        print(f"[lensing] {os.path.basename(path)}: {n_rows} rows, every catalogue row matched once")
    return n_pairs, max_sep


def lensing_selections(entry: dict, cfg: dict, ra: np.ndarray, dec: np.ndarray, cstat: dict,
                       workers: int = 1) -> List[dict]:
    """The objects of a lensing measurement (see the module docstring), verified after ThumbStack's
    point-source cut against the lensing product's count or an explicit expected count.

    The source bins are ``source_bins[cat_name]`` when given (e.g. DES, which has no lensing config here),
    otherwise ``hsc.z_bins`` of ``lensing_config``; ``survey`` (default HSC) only labels the definition.
    The reference count is the product header (``verify.product``, ``verify.header_key``) or
    ``verify.expected_n_keep_and_ps_cut[cat_name]``.
    """
    root, data = cfg['output']['root'], cfg['data']
    lcfg = cfg['selections']['lensing']
    name, cat = lcfg.get('sel_name', 'hsc-paired'), entry['cat_name']
    survey = lcfg.get('survey', 'HSC')
    lens_bin = int(lcfg['lens_bin'][cat])
    if lcfg.get('source_bins'):
        hsc_bins = [int(b) for b in lcfg['source_bins'][cat]]
    else:
        hsc_bins = hsc_bins_from_lensing_config(lcfg['lensing_config'], lens_bin)
    kind = 'data' if entry['positions'] == 'data' else 'random'
    tables = [os.path.join(lcfg['precompute_dir'], lcfg['table_fn'][kind].format(hsc_bin=h, bin=lens_bin))
              for h in hsc_bins]
    tol = float(lcfg.get('match_tol_arcsec', 0.01))
    t0 = time.time()
    n_pairs, max_sep = pair_counts_by_position(ra, dec, tables, tol, workers=workers)
    keep = n_pairs > 0
    print(f"[lensing] {entry['positions']}/{cat}: {int(keep.sum())} of {keep.size} rows with {survey} pairs "
          f"(source bins {hsc_bins}; max match separation {max_sep:.2g} arcsec; {time.time() - t0:.0f} s)")
    definition = (f"at least one {survey} source pair in any radial bin of {survey} source bins {hsc_bins} "
                  f"(sum 1 > 0 in the precompute tables of DESI bin {lens_bin}, {kind} positions)")
    verify = {}
    vcfg = lcfg.get('verify') or {}
    fpath = vcfg.get('filtering')
    if fpath:
        fpath = fpath.format(tsz_root=root, positions=entry['positions'], field=data['field'],
                             filter_cut=data['filter_cut'], cat_name=cat)
        with np.load(fpath) as f:
            ps = np.abs(f['filtmask'][:, -1]) < 1   # tsz_stack.object_mask's point-source test
        if ps.size != keep.size:
            raise ValueError(f"{fpath}: {ps.size} rows, the catalogue has {keep.size}")
        verify.update(filtering=fpath, n_pass_ps_cut=int(ps.sum()), n_keep_and_ps_cut=int(np.sum(keep & ps)),
                      frac_keep_among_ps=float(np.sum(keep & ps) / max(1, ps.sum())))
    if vcfg.get('expected_n_keep_and_ps_cut') and vcfg.get('product'):
        raise ValueError("verify: give product or expected_n_keep_and_ps_cut, not both")
    expected_cfg = (vcfg.get('expected_n_keep_and_ps_cut') or {}).get(cat)
    if kind == 'data' and expected_cfg is not None and fpath:
        expected = int(expected_cfg)
        verify.update(expected_n_keep_and_ps_cut=expected, expected_source=vcfg.get('expected_source'),
                      exact=expected == verify['n_keep_and_ps_cut'])
        verify['status'] = 'exact' if verify['exact'] else 'MISMATCH'
        print(f"[lensing] {cat}: {verify['n_keep_and_ps_cut']} pass the point-source cut, expected {expected}: "
              f"{verify['status']}")
    elif kind == 'data' and vcfg.get('product') and fpath:
        import fitsio
        ppath = vcfg['product'].format(bin=lens_bin)
        expected = int(fitsio.read_header(ppath, 1)[vcfg.get('header_key', 'SM_NLP')])
        verify.update(product=ppath, header_key=vcfg.get('header_key', 'SM_NLP'), expected_n_keep_and_ps_cut=expected,
                      exact=expected == verify['n_keep_and_ps_cut'])
        verify['status'] = 'exact' if verify['exact'] else 'MISMATCH'
        print(f"[lensing] {cat}: {verify['n_keep_and_ps_cut']} pass the point-source cut, the lensing product "
              f"has {expected}: {verify['status']}")
    else:
        verify['status'] = ('no reference: random positions (the lensing count is over its own random file)'
                            if kind == 'random' else 'no reference: verify.product, verify.expected_n_keep_and_ps_cut '
                            'or verify.filtering not set')
    if kind == 'random' and vcfg.get('expect_all_random'):
        verify['all_random_rows_kept'] = bool(keep.all())
        verify['status'] = 'exact' if keep.all() else 'MISMATCH'
        print(f"[lensing] {cat}: {int(keep.sum())} of {keep.size} random rows kept, all expected: {verify['status']}")
    meta = dict(cstat, sel_name=name, definition=definition, kind='lensing',
                parameters={'lens_bin': lens_bin, 'survey': survey, 'source_bins': hsc_bins, 'hsc_bins': hsc_bins,
                            'lensing_config': lcfg.get('lensing_config'), 'match_tol_arcsec': tol,
                            'max_match_sep_arcsec': max_sep, 'tables': tables},
                sources=[tsz_radio.file_info(p) for p in tables + ([lcfg['lensing_config']] if lcfg.get('lensing_config')
                                                                   else [])], verification=verify)
    spath = selection_path(root, entry['positions'], data['field'], data['filter_cut'], cat, name)
    meta = write_selection(spath, root, keep, meta, cfg.get('_provenance'), n_pairs=n_pairs)
    row = summary_row(entry, meta, spath, verify_status=verify['status'])
    row.update({k: verify[k] for k in ('n_keep_and_ps_cut', 'expected_n_keep_and_ps_cut', 'frac_keep_among_ps')
                if k in verify})
    if verify['status'] == 'MISMATCH':   # written for diagnosis, but nothing downstream may use it
        raise ValueError(f"[lensing] {entry['positions']}/{cat}: verification failed ({json.dumps(verify)}); "
                         f"selection written to {spath}")
    return [row]


def summary_row(entry: dict, meta: dict, path: str, **kw) -> dict:
    row = {'positions': entry['positions'], 'cat_name': entry['cat_name'], 'sel_name': meta['sel_name'],
           'n_obj': meta['n_obj'], 'n_keep': meta['n_keep'], 'frac_keep': meta['n_keep'] / max(1, meta['n_obj']),
           'path': path}
    row.update(kw)
    return row


##################################################################################
# CLI

def run(cfg: dict, config_path: str, cat_names=None, positions=None, only=None, workers: int = 4,
        dry_run: bool = False) -> List[dict]:
    root = cfg['output']['root']
    entries = plan(cfg, cat_names, positions, only)
    for e in entries:
        exists = os.path.isfile(e['catalogue_file'])
        print(f"[plan] {e['positions']}/{e['cat_name']}: {e['kinds']} on {e['catalogue_file']}"
              f"{'' if exists else '  (MISSING)'}")
        for k in e['kinds']:
            print(f"        -> {selection_dir(root, e['positions'], cfg['data']['field'], cfg['data']['filter_cut'], e['cat_name'])}/ ({k})")
    if dry_run:
        return []
    cfg['_provenance'] = code_provenance(config_path)
    matcher, nvss_meta = None, None
    if any('radio' in e['kinds'] for e in entries):
        ncfg = cfg['selections']['radio']
        npz = ncfg['nvss_npz']
        if not os.path.isfile(npz):
            print(f"[radio] building {npz} from {ncfg['nvss_listing']}")
            tsz_radio.build_nvss_npz(ncfg['nvss_listing'], npz, root)
        # reuse the .npz only if it was built from the listing as it is now (size and SHA-256)
        tsz_radio.check_npz_source(npz, ncfg['nvss_listing'])
        cat = tsz_radio.load_nvss(npz)
        nvss_meta = {'source_file': cat['meta']['source_file'], 'npz_file': tsz_radio.file_info(npz),
                     'n_sources': int(cat['ra_deg'].size)}
        matcher = SubsettableMatcher(cat['ra_deg'], cat['dec_deg'], cat['flux_mjy'])
        print(f"[radio] KD-tree of {matcher.n_sources} NVSS sources built in {matcher.build_seconds:.1f} s")
    rows = []
    for e in entries:
        if not os.path.isfile(e['catalogue_file']):
            if e['positions'] == 'data':
                raise FileNotFoundError(f"no catalogue {e['catalogue_file']}")
            print(f"[skip] {e['positions']}/{e['cat_name']}: no catalogue {e['catalogue_file']}")
            continue
        t0 = time.time()
        ra, dec = read_catalogue_radec(e['catalogue_file'])
        cstat = catalogue_stat(e['catalogue_file'])
        print(f"[read] {e['positions']}/{e['cat_name']}: {ra.size} rows in {time.time() - t0:.1f} s")
        if 'radio' in e['kinds']:
            rows += radio_selections(e, cfg, matcher, nvss_meta, ra, dec, cstat, workers)
        if 'field' in e['kinds']:
            rows += field_selections(e, cfg, ra, dec, cstat)
        if 'mass' in e['kinds']:
            rows += mass_selections(e, cfg, ra, dec, cstat)
        if 'lensing' in e['kinds']:
            rows += lensing_selections(e, cfg, ra, dec, cstat, workers)
        del ra, dec
    write_summary(rows, root, config_path, cat_names, positions, only)
    return rows


class SubsettableMatcher(tsz_radio.RadioMatcher):
    """RadioMatcher that can make (and cache) a matcher over the sources above a flux threshold."""

    def __init__(self, ra_deg, dec_deg, flux_mjy):
        super().__init__(ra_deg, dec_deg, flux_mjy)
        self._radec = (np.asarray(ra_deg), np.asarray(dec_deg))
        self._subsets = {}

    def subset(self, min_flux_mjy: float) -> 'tsz_radio.RadioMatcher':
        key = float(min_flux_mjy)
        if key not in self._subsets:
            sel = self.flux >= key
            self._subsets[key] = tsz_radio.RadioMatcher(self._radec[0][sel], self._radec[1][sel], self.flux[sel])
        return self._subsets[key]


def write_summary(rows: List[dict], root: str, config_path: str, cat_names, positions, only) -> None:
    """``{root}/selections/summary/{config stem}[_partial].csv`` and ``.json`` (temp-then-replace)."""
    if not rows:
        return
    stem = os.path.splitext(os.path.basename(config_path))[0]
    if cat_names or positions or only:
        stem += '_partial'
    base = os.path.join(root, 'selections', 'summary', stem)
    check_inside(base + '.csv', root)
    os.makedirs(os.path.dirname(base), exist_ok=True)
    df = pd.DataFrame(rows)
    tmp = f"{base}.csv.tmp-{os.getpid()}"
    df.to_csv(tmp, index=False)
    os.replace(tmp, base + '.csv')
    tmp = f"{base}.json.tmp-{os.getpid()}"
    with open(tmp, 'w') as f:
        json.dump({'config': os.path.abspath(config_path), 'git_commit': git_state()[0],
                   'timestamp': datetime.datetime.utcnow().isoformat() + 'Z', 'rows': rows}, f, indent=1, default=str)
    os.replace(tmp, base + '.json')
    print(f"[summary] {len(rows)} selections -> {base}.csv")


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description='Write the row-aligned selection files of the tSZ catalogues.')
    p.add_argument('-p', '--path2config', required=True)
    p.add_argument('--cat-names', nargs='+', default=None)
    p.add_argument('--positions', nargs='+', default=None, help="e.g. 'data' 'random-s1'")
    p.add_argument('--only', nargs='+', default=None, choices=['radio', 'field', 'mass', 'lensing'])
    p.add_argument('--workers', type=int, default=4, help='KD-tree query threads (at most 4 on a login node)')
    p.add_argument('--dry-run', action='store_true')
    args = p.parse_args(argv)
    cfg = load_config(args.path2config)
    run(cfg, args.path2config, args.cat_names, args.positions, args.only, args.workers, args.dry_run)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
