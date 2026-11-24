"""
make_tsz_extra_selections.py
More row-aligned selection files for the tSZ stacks, in the format of tsz_selections.py (read by
tsz_stack.py through ``selection.extra``, unchanged):

1. ``mstar-pct{lo}-{hi}``: stellar-mass bins between unequal percentiles of LOGMSTAR (config
   ``mass_pct.percentiles``, e.g. 0-20-40-60-80-90-100), on the same objects and with the same rule as
   the existing thirds ``mstar-bin{i}of3`` (tsz_selections.mass_keep, i.e. mass_filter_utils'
   ``percentile_bins``): LOGMSTAR <= 0 is no mass and in no bin; the edges are ``np.nanpercentile``
   (linear interpolation) of the valid LOGMSTAR; bin i keeps ``edge_i <= LOGMSTAR < edge_{i+1}``, the last
   bin also its upper edge. The bins are value thresholds, so tied values always share a bin and the counts
   can differ from the target fractions by a little more than one object (the thirds of LRG bin 1 are
   198636 / 198635 / 198638). The run checks that the same function with ``np.linspace(0, 100, 4)``
   reproduces the existing thirds bit for bit, that the new bins are disjoint and that their union equals
   the union of the thirds. A self-describing record of the edges, counts, mean and median LOGMSTAR and
   mean redshift per bin goes to ``{root}/selections/summary/extra/mass_pct_{cat_name}.json`` (for reuse
   by the kSZ, lensing and simulation pipelines; the JSON holds the edges at full precision, the csv / md
   table over the samples rounds them to 6 significant digits).

2. ``dust-{proxy}[-{tag}]-q{k}of{n}`` (LRG only; a catalogue whose intermediate CSV has no TARGETID, the
   BGS one, is skipped with a message): splits on a per-galaxy dust or star-formation proxy from the DESI
   DR2 FastSpecFit VAC (loa v2.0, main survey, dark programme), matched on TARGETID. Proxies (config
   ``dust.proxies``; definitions in PROXIES): ``w3w1`` = FLUX_W3 / FLUX_W1 (observed-frame WISE fluxes as
   in the VAC, no Galactic-extinction correction), ``dn4000`` = DN4000 (measured on the
   emission-line-subtracted spectrum), ``dn4000model`` = DN4000_MODEL (of the best-fitting continuum
   model). Within cells of (``n_mass`` equal-count LOGMSTAR slices x ``n_z`` equal-count redshift slices
   inside each), built by rank on the objects being split, the proxy is ranked and cut into n equal groups
   (q0 = lowest proxy), so every group has the same stellar-mass and redshift distribution up to the
   spread inside a cell. ``dust.cells`` lists one or more cell sets; a set's ``tag`` enters the names (empty:
   the plain names). LOGMSTAR here is the catalogue's (intermediate CSV), not FastSpecFit's. Ties (in
   LOGMSTAR, z or the proxy) are broken by the catalogue row, so the split is deterministic. Halves are
   unions of quartiles exactly (``r * 2 // m == (r * 4 // m) // 2``). Objects without a valid LOGMSTAR,
   without a VAC entry, with a VAC redshift that differs from the catalogue's by more than
   ``dust.z_check_tol`` (applied at the select stage to the stored ``dz``), or with an invalid proxy
   (PROXIES) are in no group of that proxy. No signal-to-noise cut is made (it would select on the proxy's
   noise); the W3 S/N distribution is recorded instead. Ranking on the noisy W3/W1 ratio dilutes the split
   and also makes a sky / depth selection: the shallowest WISE sky (larger sigma_W3, low Galactic latitude)
   scatters into both extreme quartiles, while the halves are nearly symmetric. The group tables carry the
   median sigma_W3, |Galactic b|, the fraction with |b| < 30 deg, |ecliptic latitude| and the NGC fraction
   (b > 0) to show it.

   Extras of a dust selection: ``proxy`` (NaN where the object is in no group of the proxy),
   ``proxy_err``, ``cell`` (-1 where in no group) and ``logmstar``. The files written on 2026-11-23 before
   this masking carry ``proxy`` for every object with a valid proxy: mask them with ``cell >= 0``.

The FastSpecFit columns are read once, for the TARGETIDs of all catalogues of the config (stage
``extract``), into a slim table row aligned with each catalogue:
``{root}/external/fastspecfit_loa_v2.0_slim/{positions}/{field}_{filter_cut}/{cat_name}/fastspec_slim.npz``
(``meta`` a JSON string with the column descriptions, units, the match and duplicate statistics and the
provenance). Files are opened read-only and only the needed columns of the matched rows are read. The
extract stage reads ~100 GB with 4 processes (5 min): run it in an interactive-QOS job, not on a login node.
The select stage also writes, next to each slim table, a per-object table for a later regression
(REGRESSION_FN, columns REGRESSION_COLUMNS).

    python -u make_tsz_extra_selections.py -p configs/tsz/extra_selections_LRG.yaml
        [--stage extract select] [--only mass dust] [--cat-names ...] [--root ROOT] [--workers 4]
        [--skip-existing] [--dry-run]

``--root`` sends the selections, regression tables and summaries (not the slim table) to another root,
for a rehearsal. Selections, slim tables and regression tables are never overwritten: an existing one stops
the run, unless ``--skip-existing``, which instead requires the existing selection's ``keep`` (or the
regression table's arrays) to equal the new ones. The summary tables, the README table and the
``mass_pct_{cat_name}.json`` records are replaced atomically on every run.
Row alignment: the intermediate CSV must have the catalogue's RA, Dec and Z to POSITION_TOLERANCE
(tsz_selections.check_alignment), and the slim table the CSV's TARGETIDs; the run stops otherwise.
"""

import argparse
import datetime
import glob
import json
import os
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

import tsz_radio  # noqa: E402
import tsz_selections as tsel  # noqa: E402
from tsz_maps import check_inside  # noqa: E402

SLIM_FN = 'fastspec_slim.npz'

# FastSpecFit columns carried into the slim table: (HDU, column) -> description [units]. The FITS
# headers have no TUNIT keywords; units from the FastSpecFit data model (fastspecfit.readthedocs.io).
VAC_COLUMNS = {
    'METADATA': {
        'SURVEY': 'survey', 'PROGRAM': 'programme', 'Z': 'redshift',
        'ZWARN': 'redshift warning bits', 'DELTACHI2': 'redrock delta chi2',
        'FLUX_G': 'g flux [nanomaggies]', 'FLUX_R': 'r flux [nanomaggies]', 'FLUX_Z': 'z flux [nanomaggies]',
        'FLUX_W1': 'WISE W1 flux [nanomaggies]', 'FLUX_W2': 'WISE W2 flux [nanomaggies]',
        'FLUX_W3': 'WISE W3 flux [nanomaggies]', 'FLUX_W4': 'WISE W4 flux [nanomaggies]',
        'FLUX_IVAR_G': '[nanomaggies^-2]', 'FLUX_IVAR_R': '[nanomaggies^-2]', 'FLUX_IVAR_Z': '[nanomaggies^-2]',
        'FLUX_IVAR_W1': '[nanomaggies^-2]', 'FLUX_IVAR_W2': '[nanomaggies^-2]',
        'FLUX_IVAR_W3': '[nanomaggies^-2]', 'FLUX_IVAR_W4': '[nanomaggies^-2]',
        'MW_TRANSMISSION_W1': 'Galactic transmission', 'MW_TRANSMISSION_W2': 'Galactic transmission',
        'MW_TRANSMISSION_W3': 'Galactic transmission', 'MW_TRANSMISSION_W4': 'Galactic transmission',
    },
    'SPECPHOT': {
        'LOGMSTAR': 'FastSpecFit log10 stellar mass [Msun] (h=1, Chabrier); NOT the catalogue LOGMSTAR of '
                    'the mass bins and cells (median offset about -0.2 dex)', 'LOGMSTAR_IVAR': '[dex^-2]',
        'SFR': 'SFR over the last 100 Myr [Msun/yr] (h=1, Chabrier)', 'SFR_IVAR': '[(Msun/yr)^-2]',
        'DN4000': 'narrow 4000 A break, emission-line-subtracted spectrum',
        'DN4000_OBS': 'narrow 4000 A break, observed spectrum',
        'DN4000_IVAR': 'inverse variance of DN4000 and DN4000_OBS',
        'DN4000_MODEL': 'narrow 4000 A break of the best-fitting continuum model',
        'DN4000_MODEL_IVAR': 'inverse variance of DN4000_MODEL',
    },
    'FASTSPEC': {
        'OII_3726_FLUX': '[OII] 3726 flux [1e-17 erg/s/cm2]', 'OII_3726_FLUX_IVAR': '[1e34 cm4 s2 / erg2]',
        'OII_3729_FLUX': '[OII] 3729 flux [1e-17 erg/s/cm2]', 'OII_3729_FLUX_IVAR': '[1e34 cm4 s2 / erg2]',
    },
}
STRING_COLUMNS = ('SURVEY', 'PROGRAM')


def _stat(func, a: np.ndarray) -> Optional[float]:
    """``func(a)`` as a float, None for an empty array (no empty-set warnings or errors)."""
    a = np.asarray(a, dtype=np.float64)
    return float(func(a)) if a.size else None


def now_utc() -> str:
    """The current UTC time as ISO 8601 with a trailing Z."""
    return datetime.datetime.now(datetime.timezone.utc).replace(tzinfo=None).isoformat() + 'Z'


##################################################################################
# Proxies: (value, uncertainty, valid) from the slim table (dict of row-aligned arrays)

def proxy_w3w1(t: Dict[str, np.ndarray]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """FLUX_W3 / FLUX_W1; valid where both fluxes were measured (ivar > 0) and FLUX_W1 > 0. W3 may be negative."""
    w1, w3 = t['FLUX_W1'].astype(np.float64), t['FLUX_W3'].astype(np.float64)
    i1, i3 = t['FLUX_IVAR_W1'].astype(np.float64), t['FLUX_IVAR_W3'].astype(np.float64)
    valid = np.isfinite(w1) & np.isfinite(w3) & (w1 > 0) & (i1 > 0) & (i3 > 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        r = np.where(valid, w3 / w1, np.nan)
        err = np.where(valid, np.sqrt(1. / i3 + r ** 2 / i1) / w1, np.nan)
    return r, err, valid & np.isfinite(r)


def proxy_dn4000(t: Dict[str, np.ndarray]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """DN4000 (emission-line-subtracted); valid where DN4000 > 0, finite and DN4000_IVAR > 0."""
    v, iv = t['DN4000'].astype(np.float64), t['DN4000_IVAR'].astype(np.float64)
    valid = np.isfinite(v) & (v > 0) & np.isfinite(iv) & (iv > 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(valid, v, np.nan), np.where(valid, 1. / np.sqrt(iv), np.nan), valid


def proxy_dn4000model(t: Dict[str, np.ndarray]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """DN4000_MODEL (continuum model); valid where DN4000_MODEL > 0, finite and DN4000_MODEL_IVAR > 0."""
    v, iv = t['DN4000_MODEL'].astype(np.float64), t['DN4000_MODEL_IVAR'].astype(np.float64)
    valid = np.isfinite(v) & (v > 0) & np.isfinite(iv) & (iv > 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(valid, v, np.nan), np.where(valid, 1. / np.sqrt(iv), np.nan), valid


PROXIES = {
    'w3w1': (proxy_w3w1, 'FLUX_W3 / FLUX_W1 (observed-frame WISE fluxes, no Galactic-extinction correction); '
             'invalid where FLUX_W1 <= 0, either flux not finite or either FLUX_IVAR = 0'),
    'dn4000': (proxy_dn4000, 'DN4000 (narrow 4000 A break of the emission-line-subtracted spectrum); invalid '
               'where DN4000 <= 0, not finite or DN4000_IVAR = 0'),
    'dn4000model': (proxy_dn4000model, 'DN4000_MODEL (narrow 4000 A break of the best-fitting continuum model); '
                    'invalid where DN4000_MODEL <= 0, not finite or DN4000_MODEL_IVAR = 0'),
}


##################################################################################
# Pure selection functions

def pct_label(p: float) -> str:
    """A percentile in a selection name: ``20``, ``33.3333`` (``%g``)."""
    return f"{float(p):g}"


def pct_sel_name(lo: float, hi: float) -> str:
    """``mstar-pct{lo}-{hi}``."""
    return f"mstar-pct{pct_label(lo)}-{pct_label(hi)}"


def percentile_keeps(logmstar: np.ndarray, percentiles: Sequence[float],
                     drop_zero_mass: bool = True) -> Tuple[List[np.ndarray], np.ndarray]:
    """Stellar-mass bins between percentiles, with the rule of mass_filter_utils' ``percentile_bins``.

    Args:
        logmstar: (N,) log10 M*; NaN is in no bin, and with *drop_zero_mass* neither is LOGMSTAR <= 0.
        percentiles: Increasing, from 0 to 100 (e.g. ``[0, 20, 40, 60, 80, 90, 100]``).
        drop_zero_mass: Treat LOGMSTAR <= 0 as no mass (the CIGALE / catalogue sentinel).

    Returns:
        ``(keeps, edges)``: one (N,) bool per bin (``edge_i <= LOGMSTAR < edge_{i+1}``; the last bin also
        keeps its upper edge) and the edges (``np.nanpercentile``, linear interpolation).

    Raises:
        ValueError: If the percentiles do not run increasingly from 0 to 100.
    """
    p = np.asarray(percentiles, dtype=np.float64)
    if p.size < 2 or p[0] != 0. or p[-1] != 100. or np.any(np.diff(p) <= 0):
        raise ValueError(f"percentiles must increase from 0 to 100, got {list(percentiles)}")
    lm = np.asarray(logmstar, dtype=np.float64)
    if drop_zero_mass:
        lm = np.where(lm <= 0, np.nan, lm)
    finite = np.isfinite(lm)
    edges = np.nanpercentile(lm, p)
    with np.errstate(invalid='ignore'):
        keeps = [finite & (lm >= edges[i]) & (lm < edges[i + 1]) for i in range(p.size - 2)]
        keeps.append(finite & (lm >= edges[-2]))
    return keeps, edges


def matched_groups(proxy: np.ndarray, logmstar: np.ndarray, z: np.ndarray, valid: np.ndarray,
                   n_mass: int = 10, n_z: int = 5, n_groups: int = 2) -> Tuple[np.ndarray, np.ndarray]:
    """Quantile groups of a proxy inside (stellar-mass x redshift) cells, matched by construction.

    The valid objects are ranked by LOGMSTAR and cut into *n_mass* equal-count slices; each slice is
    ranked by z and cut into *n_z* equal-count cells; each cell is ranked by the proxy and cut into
    *n_groups* equal-count groups (``group = rank * n_groups // n_cell``; 0 = lowest proxy). Every tie
    is broken by the row index, so the result is deterministic.

    Args:
        proxy, logmstar, z: (N,) values.
        valid: (N,) bool; the other rows get group and cell -1.
        n_mass, n_z, n_groups: Slices and groups.

    Returns:
        ``(group, cell)``: (N,) int, -1 outside *valid*; ``cell = mass_slice * n_z + z_slice``.

    Raises:
        ValueError: If a valid row has a non-finite proxy, LOGMSTAR or z.
    """
    valid = np.asarray(valid, dtype=bool)
    idx = np.flatnonzero(valid)
    proxy, logmstar, z = (np.asarray(a, dtype=np.float64)[idx] for a in (proxy, logmstar, z))
    if not (np.all(np.isfinite(proxy)) and np.all(np.isfinite(logmstar)) and np.all(np.isfinite(z))):
        raise ValueError("matched_groups: a valid row has a non-finite proxy, LOGMSTAR or z")
    group = np.full(valid.size, -1, dtype=np.int64)
    cell = np.full(valid.size, -1, dtype=np.int64)
    n = idx.size
    if n == 0:
        return group, cell
    m_slice = _rank_slices(np.zeros(n, dtype=np.int64), logmstar, idx, n_mass)
    z_slice = _rank_slices(m_slice, z, idx, n_z)
    c = m_slice * n_z + z_slice
    g = _rank_slices(c, proxy, idx, n_groups)
    group[idx], cell[idx] = g, c
    return group, cell


def _rank_slices(block: np.ndarray, value: np.ndarray, tiebreak: np.ndarray, n_slices: int) -> np.ndarray:
    """Within each block, rank by (value, tiebreak) and return ``rank * n_slices // block size``."""
    order = np.lexsort((tiebreak, value, block))
    b = block[order]
    starts = np.flatnonzero(np.r_[True, b[1:] != b[:-1]])
    sizes = np.diff(np.r_[starts, b.size])
    start_of = np.repeat(starts, sizes)
    size_of = np.repeat(sizes, sizes)
    rank = np.arange(b.size) - start_of
    out = np.empty(b.size, dtype=np.int64)
    out[order] = rank * int(n_slices) // size_of
    return out


def resolve_duplicates(targetid: np.ndarray, survey: np.ndarray, program: np.ndarray, file_index: np.ndarray,
                       row: np.ndarray, survey_pref: str = 'main', program_pref: str = 'dark') -> np.ndarray:
    """Indices of one VAC entry per TARGETID: the preferred survey and programme first, then the lowest
    (file index, row). Deterministic whatever the input order.

    Returns:
        Indices into the inputs, sorted by TARGETID.
    """
    tid = np.asarray(targetid, dtype=np.int64)
    pref = ~((np.char.strip(np.asarray(survey).astype(str)) == survey_pref)
             & (np.char.strip(np.asarray(program).astype(str)) == program_pref))
    order = np.lexsort((np.asarray(row), np.asarray(file_index), pref.astype(np.int8), tid))
    t = tid[order]
    first = np.r_[True, t[1:] != t[:-1]]
    return order[first]


def match_targetids(cat_tid: np.ndarray, vac_tid_sorted: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """``(matched, j)``: whether each catalogue TARGETID is in the (unique, sorted) VAC TARGETIDs and where.

    Raises:
        ValueError: If either input is not of integer dtype (a float TARGETID loses digits above 2**53),
            or the VAC TARGETIDs are not unique and sorted.
    """
    for name, a in (('catalogue', cat_tid), ('VAC', vac_tid_sorted)):
        if np.asarray(a).dtype.kind not in 'iu':
            raise ValueError(f"match_targetids: the {name} TARGETIDs must be integers, got {np.asarray(a).dtype}")
    cat_tid = np.asarray(cat_tid, dtype=np.int64)
    vac = np.asarray(vac_tid_sorted, dtype=np.int64)
    if vac.size == 0:
        return np.zeros(cat_tid.size, dtype=bool), np.zeros(cat_tid.size, dtype=np.int64)
    if np.any(np.diff(vac) <= 0):
        raise ValueError("match_targetids: the VAC TARGETIDs must be unique and sorted")
    j = np.clip(np.searchsorted(vac, cat_tid), 0, vac.size - 1)
    return vac[j] == cat_tid, j


##################################################################################
# Config and inputs

def load_config(path: str) -> dict:
    """The extra-selection config, with ``output`` and ``data`` taken from its ``base_config``
    (a tsz_selections config, relative paths resolved against desi/spec_Y3/)."""
    with open(path) as f:
        cfg = yaml.safe_load(f)
    base = tsel.resolve_path(cfg['base_config'])
    bcfg = tsel.load_config(base)
    cfg['_base_config_path'] = base
    cfg['output'], cfg['data'] = bcfg['output'], bcfg['data']
    cfg['_mass_cfg'] = bcfg['selections'].get('mass', {})
    return cfg


def read_catalogue_radecz(path: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """RA, Dec [deg] and Z of a ThumbStack ``.txt`` catalogue (columns 0, 1, 2), as np.loadtxt reads them."""
    df = pd.read_csv(path, delim_whitespace=True, header=None, usecols=[0, 1, 2], dtype=np.float64,
                     float_precision='round_trip')
    return df[0].values, df[1].values, df[2].values


def sample_inputs(cfg: dict, cat_name: str) -> dict:
    """Catalogue and intermediate CSV of one data catalogue, checked to be row aligned (RA, Dec, Z).

    Returns:
        Dict with ``catalogue_file``, ``cstat``, ``csv``, ``ra``, ``dec``, ``z``, ``logmstar`` (float64,
        from the CSV), ``targetid`` (int64, or None when the CSV has none), ``max_diff_deg``, ``max_diff_z``.

    Raises:
        ValueError: On a row-count, position or redshift mismatch.
    """
    from mass_filter_utils import get_csv_path
    data = cfg['data']
    cat_file = tsel.catalogue_file(cfg, {'type': 'data'}, cat_name)
    ra, dec, z = read_catalogue_radecz(cat_file)
    csv = get_csv_path(cat_name, data['cat_type'], data['cat_dir'].format(cat_type=data['cat_type']),
                       data['field'], data['filter_cut'])
    header = pd.read_csv(csv, nrows=0).columns
    col = cfg.get('mass_pct', {}).get('col', cfg['_mass_cfg'].get('col', 'LOGMSTAR'))
    cols = ['RA', 'DEC', 'Z', col] + (['TARGETID'] if 'TARGETID' in header else [])
    # TARGETID as text: a float-formatted value (e.g. 3.96e16 or 39628099867902286.0) has lost or may have lost
    # digits above 2**53, so anything but plain digits stops the run
    df = pd.read_csv(csv, usecols=cols, dtype={'TARGETID': str} if 'TARGETID' in header else None)
    dmax = tsel.check_alignment(df['RA'].values, df['DEC'].values, ra, dec, csv)
    dz = float(np.max(np.abs(df['Z'].values - z))) if z.size else 0.
    if not dz <= tsel.POSITION_TOLERANCE:
        raise ValueError(f"{csv}: Z differs from the catalogue's by up to {dz}")
    tid = None
    if 'TARGETID' in df:
        txt = df['TARGETID'].astype(str).str.strip()
        bad = ~txt.str.fullmatch(r'\d+')
        if bad.any():
            raise ValueError(f"{csv}: {int(bad.sum())} TARGETIDs are not plain integers (e.g. {txt[bad].iloc[0]!r})")
        tid = txt.values.astype(np.int64)
    if tid is not None and np.unique(tid).size != tid.size:
        raise ValueError(f"{csv}: TARGETID is not unique")
    print(f"[read] {cat_name}: {ra.size} rows; CSV {os.path.basename(csv)} row aligned "
          f"(max |dRA|,|dDec| = {dmax:g} deg, max |dZ| = {dz:g}); TARGETID {'present' if tid is not None else 'ABSENT'}")
    return {'catalogue_file': cat_file, 'cstat': tsel.catalogue_stat(cat_file), 'csv': csv, 'ra': ra, 'dec': dec,
            'z': z, 'logmstar': df[col].values.astype(np.float64), 'col': col, 'targetid': tid,
            'max_diff_deg': dmax, 'max_diff_z': dz}


def provenance(config_path: str, cfg: dict) -> dict:
    """tsz_selections.code_provenance plus this script and the base config."""
    prov = tsel.code_provenance(config_path)
    prov['make_tsz_extra_selections.py'] = tsz_radio.file_info(os.path.abspath(__file__), checksum=True)
    prov['base_config'] = tsz_radio.file_info(cfg['_base_config_path'], checksum=True)
    return prov


##################################################################################
# Stage extract: FastSpecFit columns for the catalogue TARGETIDs

def vac_files(dcfg: dict) -> List[str]:
    """The FastSpecFit catalogue files of the config, checked to exist."""
    fs = dcfg['fastspecfit']
    files = [fs['files'].format(hp=h) for h in fs['healpix']]
    missing = [f for f in files if not os.path.isfile(f)]
    if missing:
        raise FileNotFoundError(f"missing FastSpecFit files: {missing}")
    return files


def read_vac_file(args: Tuple[int, str, np.ndarray]) -> dict:
    """The VAC_COLUMNS of the rows of one file whose TARGETID is in *targetids* (read-only, column subset).

    Raises:
        ValueError: If the three HDUs do not list the same TARGETIDs on those rows.
    """
    import fitsio
    file_index, path, targetids = args
    t0 = time.time()
    out = {}
    with fitsio.FITS(path, 'r') as f:
        tid = f['METADATA'].read(columns=['TARGETID'])['TARGETID'].astype(np.int64)
        rows = np.flatnonzero(np.isin(tid, targetids))
        out['TARGETID'] = tid[rows]
        out['_n_rows_file'] = int(tid.size)
        for hdu, cols in VAC_COLUMNS.items():
            if rows.size == 0:
                d = f[hdu].read(columns=['TARGETID'] + list(cols), rows=[0])[:0]
            else:
                d = f[hdu].read(columns=['TARGETID'] + list(cols), rows=rows)
            if not np.array_equal(d['TARGETID'].astype(np.int64), out['TARGETID']):
                raise ValueError(f"{path}: HDU {hdu} lists other TARGETIDs than METADATA on the matched rows")
            for c in cols:
                out[c] = np.char.strip(d[c].astype(str)) if c in STRING_COLUMNS else d[c]
    out['_file_index'] = np.full(rows.size, file_index, dtype=np.int16)
    out['_row'] = rows.astype(np.int64)
    out['_seconds'] = time.time() - t0
    print(f"[extract] {os.path.basename(path)}: {rows.size} of {tid.size} rows matched in {out['_seconds']:.0f} s",
          flush=True)
    return out


def extract(cfg: dict, config_path: str, cat_names: Sequence[str], workers: int, root: str,
            dry_run: bool = False) -> None:
    """Write the slim FastSpecFit table of every catalogue with TARGETIDs (one pass over the VAC files)."""
    from multiprocessing import Pool
    dcfg = cfg['dust']
    data = cfg['data']
    files = vac_files(dcfg)
    inputs, todo = {}, []
    for name in cat_names:
        out = slim_path(cfg, name, root)
        if os.path.exists(out):
            print(f"[extract] {name}: {out} exists, kept (remove it by hand to rebuild)")
            continue
        s = sample_inputs(cfg, name)
        if s['targetid'] is None:
            print(f"[extract] {name}: SKIPPED, its intermediate CSV {s['csv']} has no TARGETID column, so it cannot "
                  f"be matched to FastSpecFit")
            continue
        inputs[name] = s
        todo.append(name)
    if not todo:
        return
    print(f"[extract] {len(files)} files, {sum(os.path.getsize(f) for f in files) / 1e9:.1f} GB, for {todo}")
    if dry_run:
        return
    all_tid = np.unique(np.concatenate([inputs[n]['targetid'] for n in todo]))
    order = sorted(range(len(files)), key=lambda i: -os.path.getsize(files[i]))
    t0 = time.time()
    with Pool(min(int(workers), 4)) as pool:
        parts = list(pool.imap_unordered(read_vac_file, [(i, files[i], all_tid) for i in order]))
    parts.sort(key=lambda p: int(p['_file_index'][0]) if p['_file_index'].size else 99)
    print(f"[extract] read in {time.time() - t0:.0f} s")
    cols = ['TARGETID', '_file_index', '_row'] + [c for cs in VAC_COLUMNS.values() for c in cs]
    vac = {c: np.concatenate([p[c] for p in parts]) for c in cols}
    fs = dcfg['fastspecfit']
    surv_pref, prog_pref = fs.get('survey', 'main'), fs.get('program', 'dark')
    keep = resolve_duplicates(vac['TARGETID'], vac['SURVEY'], vac['PROGRAM'], vac['_file_index'], vac['_row'],
                              surv_pref, prog_pref)
    u, cnt = np.unique(vac['TARGETID'], return_counts=True)
    dup = {'n_entries': int(vac['TARGETID'].size), 'n_targetids': int(u.size),
           'n_targetids_with_duplicates': int(np.sum(cnt > 1)), 'n_extra_entries': int(np.sum(cnt - 1)),
           'surveys': {str(k): int(v) for k, v in zip(*np.unique(vac['SURVEY'], return_counts=True))},
           'programs': {str(k): int(v) for k, v in zip(*np.unique(vac['PROGRAM'], return_counts=True))},
           'rule': (f"one entry per TARGETID: SURVEY == {surv_pref!r} and PROGRAM == {prog_pref!r} first, then "
                    "the lowest (file index in fastspecfit.healpix order, row)")}
    print(f"[extract] {dup['n_entries']} VAC entries for {dup['n_targetids']} TARGETIDs; "
          f"{dup['n_targetids_with_duplicates']} TARGETIDs with duplicates; surveys {dup['surveys']}, "
          f"programmes {dup['programs']}")
    vac = {c: v[keep] for c, v in vac.items()}
    prov = provenance(config_path, cfg)
    for name in todo:
        s = inputs[name]
        matched, j = match_targetids(s['targetid'], vac['TARGETID'])
        t = {}
        for c in cols[1:]:
            v = vac[c][j]
            if c in STRING_COLUMNS:
                t[c] = np.where(matched, v, '').astype('U8')
            elif c in ('_file_index', '_row', 'ZWARN'):
                t[c] = np.where(matched, v, -1).astype(np.int64)
            else:
                t[c] = np.where(matched, v, np.nan).astype(np.float64 if c in ('Z', 'DELTACHI2') else np.float32)
        dz = np.where(matched, t['Z'] - s['z'], np.nan)
        tol = float(dcfg.get('z_check_tol', 1.e-3))
        z_ok = matched & (np.abs(dz) <= tol)
        un = ~matched
        stats = {
            'n_obj': int(matched.size), 'n_matched': int(matched.sum()), 'match_fraction': float(matched.mean()),
            'n_z_mismatch': int(np.sum(matched & ~z_ok)), 'z_check_tol': tol,
            'max_abs_dz_matched': float(np.nanmax(np.abs(dz))) if matched.any() else None,
            'unmatched': describe_rows(s, un), 'matched': describe_rows(s, matched)}
        meta = dict(s['cstat'], cat_name=name, positions='data', field=data['field'], filter_cut=data['filter_cut'],
                    csv=tsz_radio.file_info(s['csv']), vac_files=[tsz_radio.file_info(f) for f in files],
                    vac_checksums=fs.get('checksums'), columns={c: d for cs in VAC_COLUMNS.values() for c, d in cs.items()},
                    extra_columns={'TARGETID': 'catalogue TARGETID (intermediate CSV)', 'matched': 'has a VAC entry',
                                   'z_ok': f'matched and |Z_VAC - Z_catalogue| <= {tol}',
                                   'dz': 'Z_VAC - Z_catalogue', '_file_index': 'index in fastspecfit.healpix',
                                   '_row': 'row in that file (0-based)'},
                    units_note='the FITS headers carry no TUNIT keywords; units from the FastSpecFit data model',
                    duplicates=dup, match=stats, row_aligned_with='catalogue_file (and the intermediate CSV)',
                    code=prov, git_commit=prov['git_commit'], git_dirty=prov['git_dirty'],
                    timestamp=now_utc())
        out = slim_path(cfg, name, root)
        if os.path.exists(out):
            raise FileExistsError(f"{out} appeared during the run; not overwritten")
        tsz_radio.write_npz_atomic(out, root, TARGETID=s['targetid'], matched=matched, z_ok=z_ok,
                                   dz=dz.astype(np.float64), meta=json.dumps(meta, default=str), **t)
        print(f"[extract] {name}: {stats['n_matched']} of {stats['n_obj']} matched ({stats['match_fraction']:.5f}), "
              f"{stats['n_z_mismatch']} with |dz| > {tol}; max |dz| {stats['max_abs_dz_matched']} -> {out}")


def describe_rows(s: dict, sel: np.ndarray) -> dict:
    """Count, z, LOGMSTAR and sky summary of a subset of catalogue rows."""
    if not sel.any():
        return {'n': 0}
    lm = s['logmstar'][sel]
    ngc = tsel.ngc_mask(s['ra'][sel], s['dec'][sel])
    return {'n': int(sel.sum()), 'z_mean': float(np.mean(s['z'][sel])), 'z_median': float(np.median(s['z'][sel])),
            'logmstar_le0_frac': float(np.mean(lm <= 0)),
            'logmstar_mean_valid': float(np.mean(lm[lm > 0])) if np.any(lm > 0) else None,
            'ngc_frac': float(np.mean(ngc)), 'dec_min': float(s['dec'][sel].min()), 'dec_max': float(s['dec'][sel].max())}


def slim_path(cfg: dict, cat_name: str, root: str) -> str:
    """``{root}/{dust.slim_dir}/data/{field}_{filter_cut}/{cat_name}/fastspec_slim.npz``."""
    d = cfg['data']
    return os.path.join(root, cfg['dust']['slim_dir'], 'data', f"{d['field']}_{d['filter_cut']}", cat_name, SLIM_FN)


def load_slim(path: str, catalogue_file: str, n_obj: int) -> Tuple[Dict[str, np.ndarray], dict]:
    """Read a slim table and check it belongs to the catalogue (file, size, mtime, rows)."""
    with np.load(path, allow_pickle=False) as f:
        t = {k: f[k] for k in f.files if k != 'meta'}
        meta = json.loads(str(f['meta']))
    st = tsel.catalogue_stat(catalogue_file)
    if os.path.realpath(meta['catalogue_file']) != os.path.realpath(catalogue_file) or \
            (meta['catalogue_size'], meta['catalogue_mtime']) != (st['catalogue_size'], st['catalogue_mtime']):
        raise ValueError(f"{path} was made for another state of {catalogue_file}")
    if t['matched'].size != n_obj:
        raise ValueError(f"{path}: {t['matched'].size} rows, the catalogue has {n_obj}")
    return t, meta


##################################################################################
# Stage select

def write_or_check(path: str, root: str, keep: np.ndarray, meta: dict, prov: dict, skip_existing: bool,
                   **extras) -> dict:
    """Write a new selection; an existing one stops the run, or with *skip_existing* must have the same keep."""
    if os.path.exists(path):
        if not skip_existing:
            raise FileExistsError(f"{path} exists; not overwritten (--skip-existing checks and keeps it)")
        old, old_meta, _ = tsel.load_selection(path, catalogue_file=meta['catalogue_file'])
        if not np.array_equal(old, keep):
            raise ValueError(f"{path} exists with another keep than this run's")
        print(f"[skip] {path} exists with the same keep")
        return old_meta
    return tsel.write_selection(path, root, keep, meta, prov, **extras)


def mass_pct_selections(cfg: dict, s: dict, cat_name: str, root: str, ref_root: str, prov: dict,
                        skip_existing: bool) -> Tuple[List[dict], dict]:
    """The mstar-pct bins of one catalogue, checked against the existing thirds; returns table rows and the record."""
    mcfg = cfg['mass_pct']
    data = cfg['data']
    pcts = [float(p) for p in mcfg['percentiles']]
    drop = bool(mcfg.get('drop_zero_mass', cfg['_mass_cfg'].get('drop_zero_mass', True)))
    lm, z = s['logmstar'], s['z']
    keeps, edges = percentile_keeps(lm, pcts, drop)
    stack = np.stack(keeps)
    if np.any(stack.sum(axis=0) > 1):
        raise ValueError(f"[mass_pct] {cat_name}: bins overlap")
    union = stack.any(axis=0)
    valid = np.isfinite(lm) & ((lm > 0) if drop else True)
    if not np.array_equal(union, valid):
        raise ValueError(f"[mass_pct] {cat_name}: the union of the bins is not the set of valid masses")
    # the existing thirds: reproduced bit for bit by the same function, and the same union
    n_ref = int(mcfg.get('check_thirds', 3))
    check = {'n_bins': n_ref, 'files': []}
    ref_keeps, _ = percentile_keeps(lm, np.linspace(0, 100, n_ref + 1), drop)
    ref_union = np.zeros(lm.size, dtype=bool)
    for i in range(n_ref):
        rpath = tsel.selection_path(ref_root, 'data', data['field'], data['filter_cut'], cat_name,
                                    tsel.mass_sel_name(n_ref, i, drop))
        old, _, _ = tsel.load_selection(rpath, catalogue_file=s['catalogue_file'], n_obj=lm.size)
        same = bool(np.array_equal(old, ref_keeps[i]))
        check['files'].append({'path': rpath, 'n_keep': int(old.sum()), 'reproduced_bit_for_bit': same})
        if not same:
            raise ValueError(f"[mass_pct] {cat_name}: percentile_keeps does not reproduce {rpath}")
        ref_union |= old
    check['union_equal'] = bool(np.array_equal(ref_union, union))
    check['n_union'] = int(union.sum())
    if not check['union_equal']:
        raise ValueError(f"[mass_pct] {cat_name}: the union of the new bins differs from the union of the thirds")
    print(f"[mass_pct] {cat_name}: thirds reproduced bit for bit, union equal ({check['n_union']} rows), bins disjoint")
    rule = ("bin i keeps edge_i <= LOGMSTAR < edge_{i+1}, the last bin also LOGMSTAR == its upper edge; edges = "
            "np.nanpercentile (linear interpolation) of the valid LOGMSTAR at the percentiles"
            + ("; LOGMSTAR <= 0 or non-finite is no mass and in no bin" if drop else "; non-finite is in no bin")
            + " (mass_filter_utils.compute_mass_mask, percentile_bins, generalised to unequal percentiles)")
    rows, bins = [], []
    n_valid = int(valid.sum())
    for i, keep in enumerate(keeps):
        name = pct_sel_name(pcts[i], pcts[i + 1])
        definition = (f"stellar-mass bin between the {pct_label(pcts[i])}th and {pct_label(pcts[i + 1])}th percentiles "
                      f"of {s['col']} ({rule})")
        b = {'sel_name': name, 'pct_lo': pcts[i], 'pct_hi': pcts[i + 1], 'edge_lo': float(edges[i]),
             'edge_hi': float(edges[i + 1]), 'upper_edge_inclusive': i == len(keeps) - 1, 'n': int(keep.sum()),
             'target_n': (pcts[i + 1] - pcts[i]) / 100. * n_valid,
             'logmstar_mean': _stat(np.mean, lm[keep]), 'logmstar_median': _stat(np.median, lm[keep]),
             'z_mean': _stat(np.mean, z[keep]), 'z_median': _stat(np.median, z[keep])}
        bins.append(b)
        meta = dict(s['cstat'], sel_name=name, definition=definition, kind='mass-pct',
                    parameters={'col': s['col'], 'strategy': 'percentile_range', 'percentiles': pcts, 'bin_idx': i,
                                'drop_zero_mass': drop, 'edges': [float(e) for e in edges]},
                    sources=[tsz_radio.file_info(s['csv'])], csv_max_position_diff_deg=s['max_diff_deg'],
                    n_zero_mass=int(np.sum(lm <= 0)), n_nonfinite_mass=int(np.sum(~np.isfinite(lm))),
                    verification={'status': 'exact' if check['union_equal'] else 'MISMATCH',
                                  'what': 'union of the mstar-pct bins == union of the existing thirds; the thirds '
                                          'reproduced bit for bit by the same function; bins disjoint',
                                  'thirds': check['files']})
        path = tsel.selection_path(root, 'data', data['field'], data['filter_cut'], cat_name, name)
        meta = write_or_check(path, root, keep, meta, prov, skip_existing, logmstar=lm.astype(np.float32))
        rows.append({'cat_name': cat_name, **{k: v for k, v in b.items() if k != 'upper_edge_inclusive'},
                     'path': path})
    record = {'what': f"stellar-mass bins of {cat_name} between percentiles of {s['col']}",
              'cat_name': cat_name, 'cat_type': data['cat_type'], 'positions': 'data', 'field': data['field'],
              'filter_cut': data['filter_cut'], 'catalogue': s['cstat'], 'csv': tsz_radio.file_info(s['csv']),
              'column': s['col'], 'redshift': 'Z of the catalogue (column 2 of the .txt; equal to the CSV Z)',
              'rule': rule, 'drop_zero_mass': drop, 'percentiles': pcts, 'edges': [float(e) for e in edges],
              'n_obj': int(lm.size), 'n_valid_mass': n_valid, 'n_zero_mass': int(np.sum(lm <= 0)),
              'bins': bins, 'check_against_thirds': check,
              'selection_files': [r['path'] for r in rows],
              'git_commit': prov['git_commit'], 'git_dirty': prov['git_dirty'], 'code': prov,
              'date': now_utc()}
    return rows, record


def cell_sets(dcfg: dict) -> List[dict]:
    """The matching cell sets of the config: ``dust.cells`` as one dict or a list of dicts with ``n_mass``,
    ``n_z`` and an optional ``tag`` (it enters the selection names; empty or absent keeps the plain names)."""
    sets = dcfg['cells'] if isinstance(dcfg['cells'], list) else [dcfg['cells']]
    out = [{'n_mass': int(c['n_mass']), 'n_z': int(c['n_z']), 'tag': str(c.get('tag') or '')} for c in sets]
    tags = [c['tag'] for c in out]
    if len(set(tags)) != len(tags):
        raise ValueError(f"dust.cells: the tags {tags} must differ")
    return out


def dust_sel_name(prefix: str, proxy: str, tag: str, k: int, n_groups: int) -> str:
    """``{prefix}{proxy}[-{tag}]-q{k}of{n}``, e.g. ``dust-w3w1-q0of2`` or ``dust-w3w1-m40-q0of2``."""
    return f"{prefix}{proxy}{'-' + tag if tag else ''}-q{int(k)}of{int(n_groups)}"


def group_spread(gm: List[dict], key: str) -> Optional[float]:
    """Largest difference of ``key`` between the groups (None if a group is empty)."""
    v = [r[key] for r in gm]
    return None if any(x is None for x in v) else float(max(v) - min(v))


def sky_coordinates(ra: np.ndarray, dec: np.ndarray) -> Dict[str, np.ndarray]:
    """Galactic latitude b and (barycentric mean) ecliptic latitude [deg] of ICRS RA, Dec [deg]."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(ra=np.asarray(ra) * u.deg, dec=np.asarray(dec) * u.deg, frame='icrs')
    return {'gal_b': c.galactic.b.deg, 'ecl_lat': c.barycentricmeanecliptic.lat.deg}


def dust_selections(cfg: dict, s: dict, cat_name: str, root: str, slim_root: str, prov: dict,
                    skip_existing: bool) -> Tuple[List[dict], List[dict], Dict[str, np.ndarray]]:
    """The dust-{proxy}[-{tag}]-q{k}of{n} selections of one catalogue, for every cell set.

    Returns:
        The group rows, the matching rows, and the per-object regression table (row aligned).

    Raises:
        ValueError: If the slim table's TARGETIDs are not the CSV's (load_slim checks the catalogue).
    """
    dcfg = cfg['dust']
    data = cfg['data']
    t, smeta = load_slim(slim_path(cfg, cat_name, slim_root), s['catalogue_file'], s['ra'].size)
    if s['targetid'] is None or not np.array_equal(t['TARGETID'], s['targetid']):
        raise ValueError(f"{slim_path(cfg, cat_name, slim_root)}: its TARGETIDs are not those of {s['csv']}")
    # z_ok from the stored dz with the config's tolerance (the slim's was fixed at extract time)
    tol = float(dcfg.get('z_check_tol', smeta['match']['z_check_tol']))
    if tol != float(smeta['match']['z_check_tol']):
        print(f"[dust] {cat_name}: z_check_tol {tol} (config) differs from {smeta['match']['z_check_tol']} (slim "
              f"table); z_ok recomputed with {tol}")
    with np.errstate(invalid='ignore'):
        z_ok = t['matched'] & (np.abs(t['dz']) <= tol)
    lm, z = s['logmstar'], s['z']
    mass_ok = np.isfinite(lm) & (lm > 0)
    base_ok = mass_ok & t['matched'] & z_ok
    prefix = dcfg.get('prefix', 'dust-')
    w3_snr = t['FLUX_W3'].astype(np.float64) * np.sqrt(t['FLUX_IVAR_W3'].astype(np.float64))
    with np.errstate(divide='ignore'):
        sigma_w3 = np.where(t['FLUX_IVAR_W3'] > 0, 1. / np.sqrt(t['FLUX_IVAR_W3'].astype(np.float64)), np.nan)
    sky = sky_coordinates(s['ra'], s['dec'])
    reg = regression_table(t, lm, z, base_ok, w3_snr, sigma_w3, sky)
    rows, checks = [], []
    for pname in dcfg['proxies']:
        func, pdef = PROXIES[pname]
        val, err, pvalid = func(t)
        use = base_ok & pvalid
        reg[pname] = np.where(use, val, np.nan)
        counts = {'n_obj': int(lm.size), 'n_no_mass': int(np.sum(~mass_ok)),
                  'n_unmatched_with_mass': int(np.sum(mass_ok & ~t['matched'])),
                  'n_z_mismatch_with_mass': int(np.sum(mass_ok & t['matched'] & ~z_ok)),
                  'n_invalid_proxy': int(np.sum(base_ok & ~pvalid)), 'n_used': int(use.sum())}
        snr_used = w3_snr[use]
        snr = {f"w3_snr_p{p}": _stat(lambda a: np.percentile(a, p), snr_used) for p in (5, 16, 50, 84, 95)}
        snr.update(w3_frac_snr_gt3=_stat(np.mean, snr_used > 3), w3_frac_snr_gt5=_stat(np.mean, snr_used > 5),
                   w3_frac_negative=_stat(np.mean, t['FLUX_W3'][use] < 0))
        print(f"[dust] {cat_name} {pname}: {json.dumps(counts)}; W3 S/N median {snr['w3_snr_p50']}, "
              f"> 3 for {snr['w3_frac_snr_gt3']}")
        for cs in cell_sets(dcfg):
            n_mass, n_z, tag = cs['n_mass'], cs['n_z'], cs['tag']
            for ng in dcfg['n_groups']:
                group, cell = matched_groups(val, lm, z, use, n_mass, n_z, int(ng))
                n_cells = int(cell.max()) + 1 if use.any() else 0
                gm = []
                for k in range(int(ng)):
                    keep = group == k
                    name = dust_sel_name(prefix, pname, tag, k, ng)
                    definition = (f"group {k} (0 = lowest) of {int(ng)} equal-count groups of the proxy {pname} "
                                  f"({pdef}), ranked inside cells of {n_mass} LOGMSTAR slices x {n_z} redshift slices "
                                  f"within each (equal-count, by rank, ties broken by catalogue row), so every group "
                                  f"has the same LOGMSTAR and z distribution up to the spread inside a cell; only "
                                  f"objects with LOGMSTAR > 0, a FastSpecFit loa v2.0 entry (TARGETID), "
                                  f"|Z_VAC - Z| <= {tol} and a valid proxy")
                    meta = dict(s['cstat'], sel_name=name, definition=definition, kind='dust-proxy',
                                parameters={'proxy': pname, 'proxy_definition': pdef, 'n_groups': int(ng), 'group': k,
                                            'n_mass_slices': n_mass, 'n_z_slices_per_mass_slice': n_z,
                                            'cells_tag': tag, 'mass_col': s['col'], 'z_check_tol': tol,
                                            'snr_cut': None},
                                sources=[tsz_radio.file_info(s['csv']),
                                         {'slim_table': slim_path(cfg, cat_name, slim_root),
                                          'vac_files': smeta['vac_files']}],
                                counts=counts, w3_snr_of_used=snr,
                                extras_note="proxy and proxy_err are NaN where the object is in no group",
                                verification={'status': 'no reference: a new selection'})
                    path = tsel.selection_path(root, 'data', data['field'], data['filter_cut'], cat_name, name)
                    write_or_check(path, root, keep, meta, prov, skip_existing,
                                   proxy=np.where(use, val, np.nan).astype(np.float32),
                                   proxy_err=np.where(use, err, np.nan).astype(np.float32),
                                   cell=cell.astype(np.int16), logmstar=lm.astype(np.float32))
                    r = group_row(cat_name, pname, int(ng), k, keep, val, lm, z, t, w3_snr, sigma_w3, sky)
                    r = {'cells_tag': tag or 'deciles', 'n_mass_slices': n_mass, 'n_z_slices': n_z, **r,
                         'n_cells': n_cells, 'path': path}
                    gm.append(r)
                spread = {'max_dmean_logmstar': group_spread(gm, 'logmstar_mean'),
                          'max_dmedian_logmstar': group_spread(gm, 'logmstar_median'),
                          'max_dmean_z': group_spread(gm, 'z_mean')}
                # the share of the lowest mass slice: the spread without it and inside it
                for label, sel in (('without_lowest_mass_slice', use & (cell >= n_z)),
                                   ('in_lowest_mass_slice', use & (cell >= 0) & (cell < n_z))):
                    m_k = [_stat(np.mean, lm[sel & (group == k)]) for k in range(int(ng))]
                    spread[f'max_dmean_logmstar_{label}'] = (None if any(x is None for x in m_k)
                                                             else float(max(m_k) - min(m_k)))
                low = use & (cell >= 0) & (cell < n_z)
                spread['lowest_mass_slice_logmstar_range'] = (f"{lm[low].min():.3f}-{lm[low].max():.3f}"
                                                              if low.any() else '')
                for r in gm:
                    r.update({k: v for k, v in spread.items() if k.startswith('max_dm')})
                rows += gm
                checks.append({'cat_name': cat_name, 'proxy': pname, 'cells_tag': tag or 'deciles',
                               'n_mass_slices': n_mass, 'n_z_slices': n_z, 'n_groups': int(ng),
                               'n_used': counts['n_used'], 'n_cells': n_cells,
                               'group_counts': '/'.join(str(r['n']) for r in gm),
                               'n_min': min(r['n'] for r in gm), 'n_max': max(r['n'] for r in gm), **spread,
                               'proxy_median_lowest': gm[0]['proxy_median'], 'proxy_median_highest': gm[-1]['proxy_median'],
                               'sigma_w3_median_by_group': '/'.join(_fmt(r['sigma_w3_median']) for r in gm),
                               'frac_abs_b_lt30_by_group': '/'.join(_fmt(r['frac_abs_b_lt30']) for r in gm),
                               **{k: v for k, v in counts.items() if k != 'n_used'}, 'z_check_tol': tol, **snr})
                fmt = lambda v: 'None' if v is None else f"{v:.2e}"  # noqa: E731
                print(f"[dust] {cat_name} {pname} cells {tag or 'deciles'} {ng} groups: N {[r['n'] for r in gm]}, "
                      f"max d<logM*> {fmt(spread['max_dmean_logmstar'])} (without the lowest mass slice "
                      f"{fmt(spread['max_dmean_logmstar_without_lowest_mass_slice'])}), max d median logM* "
                      f"{fmt(spread['max_dmedian_logmstar'])}, max d<z> {fmt(spread['max_dmean_z'])}")
    return rows, checks, reg


def _fmt(v: Optional[float]) -> str:
    return '' if v is None else f"{v:.4g}"


# v2 (2026-11-23) adds sigma_w3, gal_b and ecl_lat; the v1 files (proxies_regression.npz) are a subset with the
# same values and are kept, as nothing is overwritten
REGRESSION_FN = 'proxies_regression_v2.npz'


def regression_table(t: Dict[str, np.ndarray], lm: np.ndarray, z: np.ndarray, base_ok: np.ndarray,
                     w3_snr: np.ndarray, sigma_w3: np.ndarray, sky: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
    """Per-object columns for a later regression, row aligned with the catalogue; NaN outside *base_ok*
    (no LOGMSTAR > 0, no VAC entry, or a VAC redshift off by more than the tolerance), except z and the sky
    coordinates. The proxy columns are added by dust_selections, NaN also where the proxy is invalid."""
    f = lambda a: np.where(base_ok, np.asarray(a, dtype=np.float64), np.nan)  # noqa: E731
    oii = t['OII_3726_FLUX'].astype(np.float64) + t['OII_3729_FLUX'].astype(np.float64)
    with np.errstate(divide='ignore'):
        oii_var = 1. / t['OII_3726_FLUX_IVAR'].astype(np.float64) + 1. / t['OII_3729_FLUX_IVAR'].astype(np.float64)
    return {'used_base': np.asarray(base_ok, dtype=bool), 'logmstar': f(np.where(lm > 0, lm, np.nan)),
            'z': np.asarray(z, dtype=np.float64), 'flux_w3': f(t['FLUX_W3']), 'flux_w3_snr': f(w3_snr),
            'sigma_w3': f(sigma_w3), 'sfr': f(t['SFR']), 'sfr_ivar': f(t['SFR_IVAR']), 'oii_flux': f(oii),
            'oii_flux_err': f(np.where(np.isfinite(oii_var), np.sqrt(oii_var), np.nan)),
            'gal_b': np.asarray(sky['gal_b'], dtype=np.float64), 'ecl_lat': np.asarray(sky['ecl_lat'], dtype=np.float64)}


REGRESSION_COLUMNS = {
    'used_base': 'LOGMSTAR > 0, a FastSpecFit entry and |Z_VAC - Z| <= z_check_tol (every other column is NaN '
                 'where this is false, z, gal_b and ecl_lat excepted)',
    'w3w1': 'FLUX_W3 / FLUX_W1 (NaN also where invalid, see PROXIES)', 'dn4000': 'DN4000 (line-subtracted)',
    'dn4000model': 'DN4000_MODEL', 'flux_w3': 'FLUX_W3 [nanomaggies]', 'flux_w3_snr': 'FLUX_W3 * sqrt(FLUX_IVAR_W3)',
    'sigma_w3': '1 / sqrt(FLUX_IVAR_W3) [nanomaggies] (WISE depth)',
    'sfr': 'SFR [Msun/yr] (FastSpecFit, last 100 Myr)', 'sfr_ivar': 'SFR_IVAR [(Msun/yr)^-2]',
    'oii_flux': '[OII] 3726 + 3729 flux [1e-17 erg/s/cm2]', 'oii_flux_err': 'its uncertainty (zero ivar -> NaN)',
    'logmstar': 'LOGMSTAR of the catalogue CSV [log10 Msun] (not FastSpecFit\'s)', 'z': 'Z of the catalogue',
    'gal_b': 'Galactic latitude [deg]', 'ecl_lat': 'barycentric mean ecliptic latitude [deg]'}


def write_regression_table(cfg: dict, s: dict, cat_name: str, root: str, reg: Dict[str, np.ndarray], prov: dict,
                           skip_existing: bool) -> str:
    """``{root}/{dust.slim_dir}/data/{field}_{filter_cut}/{cat_name}/{REGRESSION_FN}`` (new file only; with
    *skip_existing* an existing one must hold the same arrays, NaN equal to NaN)."""
    path = os.path.join(os.path.dirname(slim_path(cfg, cat_name, root)), REGRESSION_FN)
    if os.path.exists(path):
        if not skip_existing:
            raise FileExistsError(f"{path} exists; not overwritten")
        with np.load(path, allow_pickle=False) as f:
            same = set(f.files) - {'meta'} == set(reg) and all(
                np.array_equal(f[k], v, equal_nan=v.dtype.kind == 'f') for k, v in reg.items())
        if not same:
            raise ValueError(f"{path} exists with other columns or values than this run's")
        print(f"[skip] {path} exists with the same values")
        return path
    meta = dict(s['cstat'], cat_name=cat_name, columns={k: REGRESSION_COLUMNS[k] for k in reg},
                row_aligned_with='catalogue_file', slim_table=slim_path(cfg, cat_name, cfg['output']['root']),
                code=prov, git_commit=prov['git_commit'], git_dirty=prov['git_dirty'], timestamp=now_utc())
    tsz_radio.write_npz_atomic(path, root, meta=json.dumps(meta, default=str), **reg)
    print(f"[dust] {cat_name}: regression table -> {path}")
    return path


def group_row(cat_name: str, pname: str, ng: int, k: int, keep: np.ndarray, val: np.ndarray, lm: np.ndarray,
              z: np.ndarray, t: Dict[str, np.ndarray], w3_snr: np.ndarray, sigma_w3: np.ndarray,
              sky: Dict[str, np.ndarray]) -> dict:
    """Table row of one proxy group: N, proxy, LOGMSTAR, z, the fluxes and indices it achieves, and its WISE
    depth and sky position. The W3 and W4 means are dominated by a few extreme fluxes (|W3| up to ~1e8
    nanomaggies), so medians are given too."""
    m = lambda a: _stat(np.nanmean, np.asarray(a, dtype=np.float64)[keep])  # noqa: E731
    md = lambda a: _stat(np.nanmedian, np.asarray(a, dtype=np.float64)[keep])  # noqa: E731
    w3w1 = proxy_w3w1(t)[0]
    dn = np.where(t['DN4000'] > 0, t['DN4000'], np.nan)
    dnm = np.where(t['DN4000_MODEL'] > 0, t['DN4000_MODEL'], np.nan)
    b = np.asarray(sky['gal_b'])
    return {'cat_name': cat_name, 'proxy': pname, 'n_groups': ng, 'group': k, 'n': int(keep.sum()),
            'proxy_mean': m(val), 'proxy_median': md(val),
            'logmstar_mean': m(lm), 'logmstar_median': md(lm), 'z_mean': m(z), 'flux_w1_mean': m(t['FLUX_W1']),
            'flux_w3_mean': m(t['FLUX_W3']), 'flux_w4_mean': m(t['FLUX_W4']), 'flux_w1_median': md(t['FLUX_W1']),
            'flux_w3_median': md(t['FLUX_W3']), 'flux_w4_median': md(t['FLUX_W4']), 'w3w1_median': md(w3w1),
            'dn4000_mean': m(dn), 'dn4000_median': md(dn), 'dn4000_model_mean': m(dnm),
            'sfr_median': md(t['SFR']), 'w3_snr_median': md(w3_snr),
            'sigma_w3_median': md(sigma_w3), 'abs_b_median': md(np.abs(b)), 'frac_abs_b_lt30': m(np.abs(b) < 30.),
            'abs_ecl_lat_median': md(np.abs(sky['ecl_lat'])), 'frac_ngc_b_gt0': m(b > 0.)}


##################################################################################
# CLI


def write_json_atomic(path: str, root: str, obj) -> None:
    """A JSON file inside *root*, temp-then-replace."""
    check_inside(path, root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.tmp-{os.getpid()}"
    with open(tmp, 'w') as f:
        json.dump(obj, f, indent=1, default=str)
    os.replace(tmp, path)


def run(cfg: dict, config_path: str, stages: Sequence[str], only: Sequence[str], cat_names=None,
        root: Optional[str] = None, workers: int = 4, skip_existing: bool = False, dry_run: bool = False) -> None:
    ref_root = cfg['output']['root']
    root = root or ref_root
    names = [n for n in cfg['data']['cat_names'] if not cat_names or n in cat_names]
    summ = os.path.join(root, cfg.get('summary_dir', 'selections/summary/extra'))
    stem = os.path.splitext(os.path.basename(config_path))[0] + ('_partial' if cat_names else '')
    print(f"[plan] {names}: stages {list(stages)}, kinds {list(only)}; selections -> {root}/selections/data/..., "
          f"summaries -> {summ}/")
    if 'dust' in only and 'dust' not in cfg:
        print(f"[dust] SKIPPED for {names}: {config_path} has no dust section (FastSpecFit is matched on TARGETID, "
              f"which a catalogue's intermediate CSV must carry; the BGS CIGALE CSV has none)")
        only = [k for k in only if k != 'dust']
    if 'extract' in stages and 'dust' in only:
        extract(cfg, config_path, names, workers, ref_root, dry_run)
    if 'select' not in stages or dry_run:
        return
    prov = provenance(config_path, cfg)
    mass_rows, dust_rows, dust_checks, z_notes = [], [], [], []
    for name in names:
        s = sample_inputs(cfg, name)
        if 'mass' in only:
            rows, record = mass_pct_selections(cfg, s, name, root, ref_root, prov, skip_existing)
            mass_rows += rows
            write_json_atomic(os.path.join(summ, f"mass_pct_{name}.json"), root, record)
        if 'dust' in only:
            if s['targetid'] is None:
                print(f"[dust] {name}: SKIPPED, its intermediate CSV {s['csv']} has no TARGETID column, so it cannot "
                      f"be matched to FastSpecFit")
            else:
                rows, checks, reg = dust_selections(cfg, s, name, root, ref_root, prov, skip_existing)
                write_regression_table(cfg, s, name, root, reg, prov, skip_existing)
                dust_rows += rows
                dust_checks += checks
                z_notes.append(z_note(cfg, s, name, ref_root))
    from tsz_pilot_summary import write_table  # lazy: it imports matplotlib and tsz_stack
    if mass_rows:
        write_table(mass_rows, os.path.join(summ, f"mass_pct_{stem}"), root,
                    note=f"Stellar-mass bins between percentiles ({config_path}); edges in log10 Msun, rounded here to 6 "
                         f"significant digits; the full-precision edges and the rule are in mass_pct_{{cat_name}}.json")
    if dust_rows:
        write_table(dust_rows, os.path.join(summ, f"dust_groups_{stem}"), root,
                    note=f"Proxy groups matched in LOGMSTAR and z ({config_path}); fluxes in nanomaggies")
        write_table(dust_checks, os.path.join(summ, f"dust_matching_{stem}"), root,
                    note="Matching check per sample, proxy, cell set and grouping: group counts; largest difference "
                         "between groups of mean LOGMSTAR, median LOGMSTAR and mean z; the mean-LOGMSTAR difference "
                         "inside and without the lowest mass slice; exclusions")
    if z_notes:
        write_table(z_notes, os.path.join(summ, f"README_{stem}"), root, note=Z_NOTE)
    print(f"[summary] -> {summ}/")


Z_NOTE = ("# Notes on the dust-proxy selections\n\n"
          "Redshifts: the FastSpecFit (loa v2.0) Z of a matched LRG differs from the stacking catalogue's Z for a "
          "few per cent of the objects, mostly by less than 1e-3; the fractions per sample are in the table below "
          "(frac_dz_gt_1e-6, frac_dz_gt_1e-4, abs_dz_p99). This is recorded, not explained (one guess, unchecked: "
          "the catalogue redshifts come from other spectral coadds than the VAC's healpix coadds). Objects with "
          "|Z_VAC - Z_cat| > z_check_tol are excluded from every proxy selection (n_z_mismatch, among all matched "
          "objects; the dust_matching table counts those with LOGMSTAR > 0).\n\n"
          "Selections: dust-{proxy}[-{tag}]-q{k}of{n}, one name set per entry of dust.cells (an empty tag: the plain "
          "names). W3/W1 ranks a noisy ratio: besides diluting the split, its extreme quartiles collect the shallowest "
          "WISE sky (larger sigma_W3, more low-latitude objects), while the halves are nearly symmetric; see the "
          "sigma_w3 and sky columns of the dust_groups table. The csv/md tables round to 6 significant digits; the "
          "mass_pct_{cat_name}.json records hold the full-precision edges. Per-object columns for a regression: "
          f"{REGRESSION_FN} next to each slim table.")


def z_note(cfg: dict, s: dict, cat_name: str, slim_root: str) -> dict:
    """Redshift agreement between the VAC and the catalogue for one sample (slim table; the config's tolerance)."""
    with np.load(slim_path(cfg, cat_name, slim_root), allow_pickle=False) as f:
        matched, dz = f['matched'], f['dz']
        tol = float(cfg['dust'].get('z_check_tol', json.loads(str(f['meta']))['match']['z_check_tol']))
    a = np.abs(dz[matched])
    return {'cat_name': cat_name, 'n_obj': int(matched.size), 'n_matched': int(matched.sum()),
            'frac_dz_gt_1e-6': _stat(np.mean, a > 1e-6), 'frac_dz_gt_1e-4': _stat(np.mean, a > 1e-4),
            'z_check_tol': tol, 'n_z_mismatch': int(np.sum(a > tol)), 'frac_z_mismatch': _stat(np.mean, a > tol),
            'abs_dz_p99': _stat(lambda x: np.percentile(x, 99), a), 'abs_dz_max': _stat(np.max, a)}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description='Write the percentile mass bins and the dust-proxy splits.')
    p.add_argument('-p', '--path2config', required=True)
    p.add_argument('--stage', nargs='+', default=['extract', 'select'], choices=['extract', 'select'])
    p.add_argument('--only', nargs='+', default=['mass', 'dust'], choices=['mass', 'dust'])
    p.add_argument('--cat-names', nargs='+', default=None)
    p.add_argument('--root', default=None, help='write the selections and summaries here (rehearsal)')
    p.add_argument('--workers', type=int, default=4, help='processes reading the VAC files (at most 4)')
    p.add_argument('--skip-existing', action='store_true')
    p.add_argument('--dry-run', action='store_true')
    args = p.parse_args(argv)
    cfg = load_config(args.path2config)
    run(cfg, args.path2config, args.stage, args.only, args.cat_names, args.root, args.workers, args.skip_existing,
        args.dry_run)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
