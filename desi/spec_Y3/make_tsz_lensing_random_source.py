"""
make_tsz_lensing_random_source.py
The random positions of the HSC lensing measurement as a ThumbStack source catalogue, from which
make_tsz_random_catalog.py draws the random subsample of the tSZ stack on the lensing galaxies
(docs/STATUS.md, "Next", item 6). Needed where the existing tSZ randoms are not rows of the
lensing's random file (BGS: the tSZ randoms come from the general BGS randoms).

The lensing random set of a sample (DESIxHSC-Lensing ``esd.sample_match``): the rows of its random
file (e.g. ``lensing/desi_BGS_ran_0_bin0.fits``) that are in the stacked-set random list
(``lensing/ksz_stacked/*_ksz_stacked.fits``: inside the kSZ catalogue mask and through ThumbStack's
point-source cut; matched by exact RA, Dec) and have at least one HSC source pair in any radial bin
of any HSC source bin the lensing combines (``sum 1`` of its precompute random tables, which are
row aligned with the random file: checked). The number of rows must equal the lensing product's
``SM_NRP`` header where a product is given (a mismatch is an error); without one (e.g. DES, which has
pair tables but no lensing product) the status is ``unchecked``. The source bins are
``source.source_bins`` when given, otherwise ``hsc.z_bins`` of ``source.lensing_config``.

Written as a ThumbStack ``.txt`` catalogue (RA, Dec, Z from the random file; the placeholder columns
of the kSZ catalogues; zeros elsewhere) with a JSON sidecar (``.json`` appended) and the row indices
into the random file (``.rows.npz`` appended), temp-then-replace, inside output.root.

    python -u make_tsz_lensing_random_source.py -p configs/tsz/hsc_lens_random_source_BGS.yaml [--dry-run] [--force]

Run it in a job: the BGS random tables are 23 GB each. An existing catalogue whose sidecar records an exact
check from the same inputs (path, size and mtime of the random file, the list and the tables; the product
path, the source bins and the placeholders) is kept unless --force: rewriting it would change its mtime, and
make_tsz_random_catalog.py --if-needed would then refuse the random subsample drawn from it.
"""

import argparse
import datetime
import json
import os
import sys
import time
from typing import Dict, List, Tuple

import numpy as np
import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tsz_radio  # noqa: E402
from tsz_maps import check_inside  # noqa: E402
from tsz_selections import git_state, hsc_bins_from_lensing_config  # noqa: E402

N_COLUMNS = 24  # columns of a ThumbStack .txt catalogue (catalog.py, writeCatalog)


def paired_rows(ra: np.ndarray, dec: np.ndarray, tables: List[str], chunk: int = 2000000,
                tol_deg: float = 1.e-9) -> np.ndarray:
    """Total source pairs per row of a random file over precompute tables row aligned with it.

    Args:
        ra, dec: Positions of the random file's rows [deg].
        tables: dsigma precompute random tables (columns ``ra``, ``dec``, ``sum 1``).
        chunk: Table rows read at a time.
        tol_deg: Largest RA or Dec difference that still counts as the same row.

    Returns:
        (N,) int64 pairs summed over the radial bins and tables.

    Raises:
        ValueError: If a table has another number of rows or is not row aligned with the file.
    """
    import fitsio
    n_pairs = np.zeros(ra.size, dtype=np.int64)
    for path in tables:
        with fitsio.FITS(path) as f:
            n_rows = f[1].get_nrows()
            if n_rows != ra.size:
                raise ValueError(f"{path}: {n_rows} rows, the random file has {ra.size}")
            for start in range(0, n_rows, chunk):
                stop = min(start + chunk, n_rows)
                t = f[1].read(columns=['ra', 'dec', 'sum 1'], rows=np.arange(start, stop))
                diff = max(np.max(np.abs(t['ra'] - ra[start:stop])), np.max(np.abs(t['dec'] - dec[start:stop])))
                if not diff <= tol_deg:
                    raise ValueError(f"{path}: rows {start}-{stop} differ from the random file by up to {diff} deg")
                n_pairs[start:stop] += t['sum 1'].sum(axis=1).astype(np.int64)
        print(f"[source] {os.path.basename(path)}: {n_rows} rows, row aligned with the random file")
    return n_pairs


def in_list(ra: np.ndarray, dec: np.ndarray, list_ra: np.ndarray, list_dec: np.ndarray) -> Tuple[np.ndarray, int]:
    """Rows whose exact (RA, Dec) is in the list, and the number of list rows found among them."""
    a, b = ra + 1j * dec, list_ra + 1j * list_dec
    return np.isin(a, b), int(np.sum(np.isin(b, a)))


def catalogue_rows(ra: np.ndarray, dec: np.ndarray, z: np.ndarray, placeholders: Dict[int, float]) -> np.ndarray:
    """(N, 24) ThumbStack catalogue rows: RA, Dec, Z, the placeholder columns, zeros elsewhere."""
    rows = np.zeros((ra.size, N_COLUMNS))
    rows[:, 0], rows[:, 1], rows[:, 2] = ra, dec, z
    for col, value in placeholders.items():
        if not 3 <= int(col) < N_COLUMNS:
            raise ValueError(f"placeholder column {col} outside 3..{N_COLUMNS - 1}")
        rows[:, int(col)] = float(value)
    return rows


def up_to_date(target: str, inputs: Dict) -> bool:
    """True if *target* exists with a sidecar of status exact or unchecked whose inputs equal *inputs*."""
    try:
        with open(target + '.json') as f:
            meta = json.load(f)
    except (OSError, ValueError):
        return False
    return (os.path.isfile(target) and meta.get('status') in ('exact', 'unchecked')
            and all(meta.get(k) == v for k, v in inputs.items()))


def run(cfg: Dict, config_path: str, dry_run: bool = False, force: bool = False) -> Dict:
    """Write the source catalogue of one config (module docstring); returns its sidecar metadata."""
    import fitsio
    root, src = cfg['output']['root'], cfg['source']
    target = src['target_file']
    check_inside(target, root)
    if src.get('source_bins'):
        hsc_bins = [int(b) for b in src['source_bins']]   # the key name is kept so existing sidecars still match
    else:
        hsc_bins = hsc_bins_from_lensing_config(src['lensing_config'], int(src['lens_bin']))
    tables = [os.path.join(src['precompute_dir'], src['table_fn'].format(hsc_bin=h, bin=src['lens_bin']))
              for h in hsc_bins]
    print(f"[source] random file {src['random_file']}\n[source] stacked-set list {src['stacked_list']}\n"
          f"[source] tables (source bins {hsc_bins}): {tables}\n[source] -> {target}")
    for p in [src['random_file'], src['stacked_list']] + ([src['product']] if src.get('product') else []) + tables:
        if not os.path.isfile(p):
            raise FileNotFoundError(p)
    inputs = {'random_file': tsz_radio.file_info(src['random_file']), 'stacked_list': tsz_radio.file_info(src['stacked_list']),
              'tables': [tsz_radio.file_info(p) for p in tables], 'hsc_bins': hsc_bins, 'product': src.get('product'),
              'placeholders': {str(k): v for k, v in (src.get('placeholders') or {}).items()}}
    if not force and up_to_date(target, inputs):
        print(f"[source] {target} is up to date (sidecar exact or unchecked, same inputs): kept; --force rewrites it")
        with open(target + '.json') as f:
            return json.load(f)
    if dry_run:
        return {}
    t0 = time.time()
    r = fitsio.read(src['random_file'], columns=['RA', 'DEC', 'Z'])
    ra, dec, z = r['RA'].astype(np.float64), r['DEC'].astype(np.float64), r['Z'].astype(np.float64)
    del r
    n_pairs = paired_rows(ra, dec, tables)
    lst = fitsio.read(src['stacked_list'], columns=['RA', 'DEC'])
    member, n_list_found = in_list(ra, dec, lst['RA'].astype(np.float64), lst['DEC'].astype(np.float64))
    if n_list_found != len(lst):
        raise ValueError(f"{src['stacked_list']}: {len(lst) - n_list_found} of {len(lst)} rows not in the random file")
    keep = member & (n_pairs > 0)
    if src.get('product'):
        expected = int(fitsio.read_header(src['product'], 1)[src.get('header_key', 'SM_NRP')])
        status = 'exact' if int(keep.sum()) == expected else 'MISMATCH'
    else:
        expected, status = None, 'unchecked'
    print(f"[source] {ra.size} random rows, {int(member.sum())} in the stacked-set list, {int(np.sum(n_pairs > 0))} "
          f"with pairs, {int(keep.sum())} both; reference {expected if expected is not None else 'none (no product)'}: {status} "
          f"({time.time() - t0:.0f} s)")
    if status == 'MISMATCH':
        raise ValueError(f"{int(keep.sum())} rows selected, the lensing product's {src.get('header_key', 'SM_NRP')} "
                         f"is {expected}")
    rows = np.flatnonzero(keep)
    data = catalogue_rows(ra[rows], dec[rows], z[rows], src.get('placeholders') or {})
    os.makedirs(os.path.dirname(target), exist_ok=True)
    tmp = f"{target}.tmp-{os.getpid()}"
    np.savetxt(tmp, data, fmt='%.18e')
    os.replace(tmp, target)
    tsz_radio.write_npz_atomic(target + '.rows.npz', root, rows=rows)
    commit, dirty = git_state()
    meta = {'definition': 'rows of the random file in the stacked-set list with at least one source pair '
                          'in any radial bin of the source bins (sum 1 of the precompute random tables)',
            **{k: inputs[k] for k in ('random_file', 'stacked_list', 'tables', 'hsc_bins', 'product')},
            'lens_bin': int(src['lens_bin']), 'lensing_config': src.get('lensing_config'),
            'header_key': src.get('header_key', 'SM_NRP'), 'expected_n_rows': expected, 'status': status,
            'n_random_file': int(ra.size), 'n_in_list': int(member.sum()), 'n_paired': int(np.sum(n_pairs > 0)),
            'n_rows': int(rows.size), 'placeholders': inputs['placeholders'],
            'rows_file': target + '.rows.npz', 'config': os.path.abspath(config_path),
            'git_commit': commit, 'git_dirty': dirty, 'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
    tmp = f"{target}.json.tmp-{os.getpid()}"
    with open(tmp, 'w') as f:
        json.dump(meta, f, indent=1)
    os.replace(tmp, target + '.json')
    print(f"[source] wrote {rows.size} rows to {target}")
    return meta


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description='The lensing random set as a ThumbStack source catalogue.')
    p.add_argument('-p', '--path2config', required=True)
    p.add_argument('--dry-run', action='store_true')
    p.add_argument('--force', action='store_true', help='rewrite an up-to-date catalogue')
    args = p.parse_args(argv)
    with open(args.path2config) as f:
        cfg = yaml.safe_load(f)
    run(cfg, args.path2config, args.dry_run, args.force)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
