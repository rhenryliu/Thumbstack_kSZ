"""
tsz_radio.py
NVSS radio sources around DESI objects: the catalogue reader and the angular cross-match behind
the radio selections of the tSZ stacks (NOTES/tsz/design_phase1.md, component R).

The catalogue is the NRAO VLA Sky Survey (NVSS; 1.4 GHz, 45 arcsec beam, declination > -40 deg) as
distributed by NRAO at ftp://ftp.cv.nrao.edu/pub/nvss/CATALOG/ (see the README.md next to the
download under ``$TSZ/external/nvss/``). Two forms are read:

- ``FullNVSSCat.text``: the NVSSlist (ver 2.17) listing of the whole catalogue, with the flux
  densities corrected for the known biases (Condon et al. 1998). Two lines per source, values then
  errors, in fixed columns; page headers in between. This is the default.
- ``CATALOG41.FIT`` (``CATALOG.FIT``): the raw binary table the listing is made from, used to
  cross-check positions and the row count.

The cross-match works on unit vectors with a KD-tree (scipy cKDTree), so the RA wrap and the poles
need no special care: the chord between two directions separated by theta is 2 sin(theta / 2).
Per object it returns the separation to the nearest source and that source's flux density, and,
for each of a list of radii, the number of sources and their summed flux density within the radius
(separation <= R).

Selection names are built only from the parameters: ``radio-clean_nvss_r{R}`` (no NVSS source
within R arcmin) and its complement ``radio-matched_nvss_r{R}``, with ``_smin{S}mJy`` appended when
only sources of at least S mJy count (sel_name below).
"""

import argparse
import datetime
import hashlib
import json
import os
import re
import time
from typing import Dict, Optional, Sequence

import numpy as np

DEFAULT_RADII_ARCMIN = (1.0, 2.1, 2.7, 6.34)
CATALOGUE_TAG = 'nvss'

# fixed columns of a value line of the NVSSlist listing (0-based, end exclusive), e.g.
# '00 00  0.09 -34 07  9.5 99999    2.7 <59.8 <52.4            0.77 -61.1 C0000M36  511.92  964.28'
_RA_H, _RA_M, _RA_S = slice(0, 2), slice(3, 5), slice(6, 11)
_DEC_SIGN, _DEC_D, _DEC_M, _DEC_S = 12, slice(13, 15), slice(16, 18), slice(19, 23)
_FLUX = slice(29, 36)  # integrated flux density [mJy]; the same columns of the error line hold its error
# what each fixed field must look like; anything else (e.g. '*******' for a Fortran overflow, or a
# shifted layout) is an error, never a silently truncated number
_FIELD_PATTERNS = {
    'RA h': (_RA_H, re.compile(r'\d\d')), 'RA m': (_RA_M, re.compile(r'\d\d')),
    'RA s': (_RA_S, re.compile(r' ?\d?\d\.\d\d')), 'Dec d': (_DEC_D, re.compile(r'\d\d')),
    'Dec m': (_DEC_M, re.compile(r'\d\d')), 'Dec s': (_DEC_S, re.compile(r' ?\d?\d\.\d')),
    'distance': (slice(24, 29), re.compile(r' *\d{1,5}')),
    # 100 Jy and above lose the decimal digit (13 entries in the listing, e.g. '324323.')
    'flux': (_FLUX, re.compile(r' *\d{1,5}\.\d|\d{6}\.')),
}
_ERR_FLUX_PATTERN = re.compile(r' *\d{1,5}\.\d')


##################################################################################
# Names

def format_number(x: float, max_decimals: int = 2) -> str:
    """Shortest decimal form with at least one decimal: 1 -> '1.0', 2.1 -> '2.1', 6.34 -> '6.34'.

    Raises:
        ValueError: If *x* needs more than *max_decimals* decimals (the name would not identify it).
    """
    x = float(x)
    if not np.isfinite(x) or x < 0:
        raise ValueError(f"expected a non-negative finite number, got {x}")
    s = f"{x:.{max_decimals}f}".rstrip('0')
    if s.endswith('.'):
        s += '0'
    if abs(float(s) - x) > 1.e-9 * max(1., abs(x)):
        raise ValueError(f"{x} has more than {max_decimals} decimals; it cannot be written in a selection name")
    return s


def sel_name(kind: str, radius_arcmin: float, min_flux_mjy: Optional[float] = None,
             catalogue: str = CATALOGUE_TAG) -> str:
    """Name of a radio selection, e.g. ``radio-clean_nvss_r2.1`` or ``radio-matched_nvss_r1.0_smin10.0mJy``.

    Args:
        kind: ``'clean'`` (no source within the radius) or ``'matched'`` (at least one).
        radius_arcmin: Radius [arcmin].
        min_flux_mjy: Only sources of at least this flux density [mJy] count; None for all.
        catalogue: Radio catalogue tag.
    """
    if kind not in ('clean', 'matched'):
        raise ValueError(f"kind must be 'clean' or 'matched', got {kind!r}")
    name = f"radio-{kind}_{catalogue}_r{format_number(radius_arcmin)}"
    if min_flux_mjy is not None:
        name += f"_smin{format_number(min_flux_mjy)}mJy"
    return name


##################################################################################
# Geometry

def radec_to_xyz(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    """Unit vectors (N, 3) of RA, Dec [deg]."""
    ra = np.radians(np.asarray(ra_deg, dtype=np.float64))
    dec = np.radians(np.asarray(dec_deg, dtype=np.float64))
    cd = np.cos(dec)
    return np.stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)], axis=-1)


def arcmin_to_chord(r_arcmin):
    """Chord length between two unit vectors separated by *r_arcmin* arcmin."""
    return 2. * np.sin(np.radians(np.asarray(r_arcmin, dtype=np.float64) / 60.) / 2.)


def chord_to_arcmin(chord):
    """Angular separation [arcmin] of a chord length (inf stays inf)."""
    chord = np.asarray(chord, dtype=np.float64)
    with np.errstate(invalid='ignore'):
        out = np.degrees(2. * np.arcsin(np.clip(chord / 2., 0., 1.))) * 60.
    return np.where(np.isfinite(chord), out, np.inf)


def angular_separation_arcmin(ra1, dec1, ra2, dec2):
    """Great-circle separation [arcmin] by the Vincenty formula (broadcasts; reference for tests)."""
    ra1, dec1, ra2, dec2 = (np.radians(np.asarray(a, dtype=np.float64)) for a in (ra1, dec1, ra2, dec2))
    dra = ra2 - ra1
    num = np.hypot(np.cos(dec2) * np.sin(dra),
                   np.cos(dec1) * np.sin(dec2) - np.sin(dec1) * np.cos(dec2) * np.cos(dra))
    den = np.sin(dec1) * np.sin(dec2) + np.cos(dec1) * np.cos(dec2) * np.cos(dra)
    return np.degrees(np.arctan2(num, den)) * 60.


##################################################################################
# NVSS catalogue

def parse_nvss_listing(path: str) -> Dict[str, np.ndarray]:
    """Read the NVSSlist listing of the whole NVSS catalogue (``FullNVSSCat.text``).

    Every source is a value line (RA h m s, Dec d m s, distance, flux density, ...) followed by an
    error line. Page headers are skipped. The count is checked against the listing's last line
    ('Found N entries'). The fields are read from fixed columns, not by splitting on spaces: a flux
    density of 10 Jy or more runs into the distance column (e.g. '9999911534.0').

    Args:
        path: Path to the listing.

    Returns:
        Dict with ``ra_deg``, ``dec_deg`` (J2000), ``flux_mjy`` (integrated flux density [mJy]),
        ``flux_err_mjy`` and ``header`` (the listing's header lines, a list of str).

    Raises:
        ValueError: If a value line is not followed by an error line, a field cannot be read, or
            the number of sources differs from the stated one.
    """
    ra, dec, flux, flux_err = [], [], [], []
    header, n_stated = [], None
    with open(path, 'r') as f:
        lines = f.read().splitlines()
    i, n = 0, len(lines)
    while i < n:
        line = lines[i]
        if len(line) > 36 and line[:2].isdigit() and line[2] == ' ' and line[_DEC_SIGN] in '+-':
            if i + 1 >= n or not lines[i + 1].startswith('      '):
                raise ValueError(f"{path}:{i + 1}: value line without an error line")
            err = lines[i + 1]
            for what, (sl, pat) in _FIELD_PATTERNS.items():
                if not pat.fullmatch(line[sl]):
                    raise ValueError(f"{path}:{i + 1}: the {what} field {line[sl]!r} (columns {sl.start}-{sl.stop - 1}) "
                                     f"does not have the expected fixed-column form: {line!r}")
            if not _ERR_FLUX_PATTERN.fullmatch(err[_FLUX]):
                raise ValueError(f"{path}:{i + 2}: the flux error field {err[_FLUX]!r} does not have the expected "
                                 f"fixed-column form: {err!r}")
            try:
                ra.append(15. * (int(line[_RA_H]) + int(line[_RA_M]) / 60. + float(line[_RA_S]) / 3600.))
                d = int(line[_DEC_D]) + int(line[_DEC_M]) / 60. + float(line[_DEC_S]) / 3600.
                dec.append(-d if line[_DEC_SIGN] == '-' else d)
                flux.append(float(line[_FLUX]))
                flux_err.append(float(err[_FLUX]))
            except ValueError as e:
                raise ValueError(f"{path}:{i + 1}: cannot read {line!r} / {err!r}: {e}") from None
            i += 2
            continue
        if line.startswith('Found') and line.split()[-1] == 'entries':
            n_stated = int(line.split()[1])
        elif not ra and line.strip():
            header.append(line.rstrip())
        i += 1
    if n_stated is None or n_stated != len(ra):
        raise ValueError(f"{path}: read {len(ra)} sources, the listing states {n_stated}")
    return {'ra_deg': np.array(ra), 'dec_deg': np.array(dec), 'flux_mjy': np.array(flux),
            'flux_err_mjy': np.array(flux_err), 'header': header}


def read_nvss_fits(path: str) -> Dict[str, np.ndarray]:
    """Read RA, Dec [deg] and the peak brightness [mJy/beam] of the raw NVSS table (``CATALOG.FIT``).

    The integrated flux densities of the listing are not in this table (they are derived by
    NVSSlist); only the cross-checks use it.
    """
    from astropy.io import fits
    with fits.open(path, memmap=True) as hdul:
        tab = hdul[1].data
        names = {c.name.strip(): c.name for c in hdul[1].columns}
        out = {'ra_deg': np.asarray(tab[names['RA(2000)']], dtype=np.float64),
               'dec_deg': np.asarray(tab[names['DEC(2000)']], dtype=np.float64),
               'peak_mjy_per_beam': 1.e3 * np.asarray(tab[names['PEAK INT']], dtype=np.float64)}
    return out


def file_info(path: str, checksum: bool = False) -> dict:
    """Path, size [bytes], mtime and optionally the SHA-256 of a file."""
    st = os.stat(path)
    info = {'path': os.path.realpath(path), 'size': int(st.st_size), 'mtime': float(st.st_mtime)}
    if checksum:
        h = hashlib.sha256()
        with open(path, 'rb') as f:
            for block in iter(lambda: f.read(1 << 24), b''):
                h.update(block)
        info['sha256'] = h.hexdigest()
    return info


def write_npz_atomic(path: str, root: str, **arrays) -> None:
    """Write *arrays* to *path* (inside *root*) through a temp file in the same folder."""
    from tsz_maps import check_inside
    check_inside(path, root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.tmp-{os.getpid()}"
    with open(tmp, 'wb') as f:
        np.savez(f, **arrays)
    os.replace(tmp, path)


def build_nvss_npz(listing: str, out: str, root: str) -> dict:
    """Parse the NVSSlist listing once and store it as a compact ``.npz`` (temp-then-replace).

    Returns:
        The metadata written (source file, size, mtime, SHA-256, number of sources).
    """
    t0 = time.time()
    cat = parse_nvss_listing(listing)
    meta = {'catalogue': 'NVSS (Condon et al. 1998, AJ 115, 1693), NVSSlist listing',
            'source_file': file_info(listing, checksum=True), 'n_sources': int(cat['ra_deg'].size),
            'listing_header': cat['header'], 'columns': {
                'ra_deg': 'J2000 right ascension [deg]', 'dec_deg': 'J2000 declination [deg]',
                'flux_mjy': 'integrated 1.4 GHz flux density [mJy] (NVSSlist, bias-corrected)',
                'flux_err_mjy': 'its error [mJy]'},
            'written_by': os.path.abspath(__file__), 'parse_seconds': round(time.time() - t0, 1),
            'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
    write_npz_atomic(out, root, ra_deg=cat['ra_deg'], dec_deg=cat['dec_deg'], flux_mjy=cat['flux_mjy'],
                     flux_err_mjy=cat['flux_err_mjy'], meta=json.dumps(meta))
    return meta


def load_nvss(path: str, min_flux_mjy: Optional[float] = None) -> Dict[str, np.ndarray]:
    """Load the ``.npz`` written by build_nvss_npz, optionally keeping sources >= *min_flux_mjy*.

    Returns:
        Dict with ``ra_deg``, ``dec_deg``, ``flux_mjy`` and ``meta`` (dict).
    """
    with np.load(path) as d:
        out = {k: d[k] for k in ('ra_deg', 'dec_deg', 'flux_mjy')}
        out['meta'] = json.loads(str(d['meta']))
    if min_flux_mjy is not None:
        keep = out['flux_mjy'] >= float(min_flux_mjy)
        for k in ('ra_deg', 'dec_deg', 'flux_mjy'):
            out[k] = out[k][keep]
    return out


def compare_listing_with_fits(listing: Dict[str, np.ndarray], fits_cat: Dict[str, np.ndarray],
                              r_arcsec: Sequence[float] = (1., 5., 15.), workers: int = 4) -> dict:
    """Cross-check the listing against the raw table: how many listing sources have a raw entry
    within each radius, and how many raw entries have another raw entry within it (repeated
    detections of one source, e.g. on overlapping images)."""
    from scipy.spatial import cKDTree
    xyz_f = radec_to_xyz(fits_cat['ra_deg'], fits_cat['dec_deg'])
    tree_f = cKDTree(xyz_f)
    d, _ = tree_f.query(radec_to_xyz(listing['ra_deg'], listing['dec_deg']), k=1, workers=workers)
    sep_l = chord_to_arcmin(d) * 60.
    d2, _ = tree_f.query(xyz_f, k=2, workers=workers)
    sep_f = chord_to_arcmin(d2[:, 1]) * 60.
    out = {'n_listing': int(sep_l.size), 'n_fits': int(sep_f.size),
           'fits_dec_min': float(fits_cat['dec_deg'].min()), 'fits_dec_max': float(fits_cat['dec_deg'].max())}
    for r in r_arcsec:
        out[f'listing_with_fits_within_{format_number(r)}arcsec'] = int(np.sum(sep_l <= r))
        out[f'fits_with_other_fits_within_{format_number(r)}arcsec'] = int(np.sum(sep_f <= r))
    out['listing_to_fits_sep_arcsec_percentiles_50_99_100'] = [float(x) for x in np.percentile(sep_l, [50, 99, 100])]
    return out


##################################################################################
# Cross-match

class RadioMatcher:
    """KD-tree over the radio sources, built once and reused for every catalogue.

    Args:
        ra_deg, dec_deg: Source positions [deg].
        flux_mjy: Source flux densities [mJy].
    """

    def __init__(self, ra_deg: np.ndarray, dec_deg: np.ndarray, flux_mjy: np.ndarray):
        from scipy.spatial import cKDTree
        t0 = time.time()
        self.flux = np.asarray(flux_mjy, dtype=np.float64)
        self.tree = cKDTree(radec_to_xyz(ra_deg, dec_deg))
        self.n_sources = int(self.flux.size)
        self.build_seconds = time.time() - t0

    def match(self, ra_deg: np.ndarray, dec_deg: np.ndarray,
              radii_arcmin: Sequence[float] = DEFAULT_RADII_ARCMIN, k_start: int = 16, workers: int = 4,
              chunk: int = 500000) -> Dict[str, np.ndarray]:
        """Nearest source and the sources within each radius, for every object.

        Args:
            ra_deg, dec_deg: Object positions [deg].
            radii_arcmin: Radii [arcmin]; a source counts if its separation is <= R.
            k_start: Neighbours asked for first; doubled for the objects that fill all of them.
            workers: Threads of the KD-tree queries.
            chunk: Objects per query batch (bounds the memory of the (chunk, k) arrays).

        Returns:
            Dict with ``sep_arcmin`` (N,) to the nearest source, ``nearest_flux_mjy`` (N,),
            ``nearest_index`` (N,) into the sources, ``radii_arcmin`` (nR,), ``n_within`` (N, nR)
            int32 and ``flux_within_mjy`` (N, nR), and ``seconds`` (query time).
        """
        t0 = time.time()
        radii = np.asarray(sorted(float(r) for r in radii_arcmin))
        if radii.size == 0 or np.any(radii <= 0):
            raise ValueError(f"radii must be positive, got {list(radii_arcmin)}")
        xyz = radec_to_xyz(ra_deg, dec_deg)
        n = xyz.shape[0]
        d_near, i_near = self.tree.query(xyz, k=1, workers=workers)
        chords = arcmin_to_chord(radii)
        n_within = np.zeros((n, radii.size), dtype=np.int32)
        flux_within = np.zeros((n, radii.size), dtype=np.float64)
        for start in range(0, n, chunk):
            rows = np.arange(start, min(n, start + chunk))
            k = int(k_start)
            while rows.size:
                d, idx = self.tree.query(xyz[rows], k=k, distance_upper_bound=chords[-1], workers=workers)
                d, idx = d.reshape(rows.size, k), idx.reshape(rows.size, k)  # k = 1 returns 1-D arrays
                full = np.isfinite(d[:, -1])  # all k neighbours inside the largest radius: ask for more
                done = rows[~full]
                d, idx = d[~full], idx[~full]
                found = np.isfinite(d)
                fl = np.where(found, self.flux[np.where(found, idx, 0)], 0.)
                for j, c in enumerate(chords):
                    inside = found & (d <= c)
                    n_within[done, j] = inside.sum(axis=1)
                    flux_within[done, j] = np.where(inside, fl, 0.).sum(axis=1)
                rows, k = rows[full], 2 * k
        return {'sep_arcmin': chord_to_arcmin(d_near), 'nearest_flux_mjy': self.flux[i_near],
                'nearest_index': i_near.astype(np.int64), 'radii_arcmin': radii,
                'n_within': n_within, 'flux_within_mjy': flux_within, 'seconds': time.time() - t0}


def cap_area_deg2(dec_limit_deg: float) -> float:
    """Area [deg^2] of the sky north of *dec_limit_deg*: 2 pi (1 - sin(dec_limit)) sr."""
    return float(2. * np.pi * (1. - np.sin(np.radians(dec_limit_deg))) * (180. / np.pi) ** 2)


def mean_density_per_deg2(n_sources: int, dec_limit_deg: float) -> float:
    """Mean surface density [deg^-2] of *n_sources* spread over the sky north of *dec_limit_deg*."""
    return float(n_sources) / cap_area_deg2(dec_limit_deg)


def chance_fraction(density_per_deg2: float, radius_arcmin: float) -> float:
    """Probability of at least one unrelated source within R for Poisson sources: 1 - exp(-n pi R^2)."""
    return float(1. - np.exp(-density_per_deg2 * np.pi * (radius_arcmin / 60.) ** 2))


def check_npz_source(npz: str, listing: str) -> dict:
    """Check that the ``.npz`` was built from *listing* as it is now (size and SHA-256).

    Returns:
        The ``.npz``'s meta.

    Raises:
        FileNotFoundError: If the listing is missing (download it again: README.md).
        ValueError: If the listing's size or SHA-256 differs from the one recorded in the ``.npz``.
    """
    if not os.path.isfile(listing):
        raise FileNotFoundError(f"{listing} is missing: cannot check {npz} (download it again, see README.md)")
    with np.load(npz) as d:
        meta = json.loads(str(d['meta']))
    rec = meta.get('source_file', {})
    now = file_info(listing, checksum=True)
    if rec.get('size') != now['size'] or rec.get('sha256') != now['sha256']:
        raise ValueError(f"{npz} was built from a listing with size {rec.get('size')} and SHA-256 "
                         f"{rec.get('sha256')}; {listing} now has {now['size']} and {now['sha256']}")
    return meta


def coverage(dec_deg: np.ndarray, radius_arcmin: float, dec_limit_deg: float) -> np.ndarray:
    """True where the disk of radius R around an object lies inside the survey's declination range."""
    return np.asarray(dec_deg) - radius_arcmin / 60. >= dec_limit_deg


def radio_keep(n_within_r: np.ndarray, covered: np.ndarray, kind: str) -> np.ndarray:
    """Clean: covered and no source within R; matched: at least one source within R."""
    n_within_r = np.asarray(n_within_r)
    if kind == 'clean':
        return np.asarray(covered, dtype=bool) & (n_within_r == 0)
    if kind == 'matched':
        return n_within_r > 0
    raise ValueError(f"kind must be 'clean' or 'matched', got {kind!r}")


##################################################################################
# CLI: build the .npz from the listing and cross-check it against the raw table

def main(argv=None) -> int:
    p = argparse.ArgumentParser(description='Build the NVSS .npz from the NRAO listing and check it.')
    p.add_argument('--listing', required=True, help='FullNVSSCat.text')
    p.add_argument('--out', required=True, help='output .npz')
    p.add_argument('--root', required=True, help='every output lies inside this folder')
    p.add_argument('--fits', default=None, help='CATALOG.FIT for the cross-check (optional)')
    p.add_argument('--check-out', default=None, help='JSON file for the cross-check result')
    p.add_argument('--workers', type=int, default=4)
    args = p.parse_args(argv)
    meta = build_nvss_npz(args.listing, args.out, args.root)
    cat = load_nvss(args.out)
    print(f"[nvss] {meta['n_sources']} sources -> {args.out} (parsed in {meta['parse_seconds']} s)")
    print(f"[nvss] dec range {cat['dec_deg'].min():.4f} .. {cat['dec_deg'].max():.4f} deg; "
          f"RA range {cat['ra_deg'].min():.5f} .. {cat['ra_deg'].max():.5f} deg; "
          f"flux min {cat['flux_mjy'].min()} mJy, median {np.median(cat['flux_mjy'])} mJy")
    if args.fits:
        res = compare_listing_with_fits(cat, read_nvss_fits(args.fits), workers=args.workers)
        res['fits_file'] = file_info(args.fits, checksum=True)
        print(json.dumps(res, indent=1))
        if args.check_out:
            from tsz_maps import check_inside
            check_inside(args.check_out, args.root)
            tmp = f"{args.check_out}.tmp-{os.getpid()}"
            with open(tmp, 'w') as f:
                json.dump(res, f, indent=1)
            os.replace(tmp, args.check_out)
    return 0


if __name__ == '__main__':
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    raise SystemExit(main())
