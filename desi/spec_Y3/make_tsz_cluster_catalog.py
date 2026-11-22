"""
make_tsz_cluster_catalog.py
The ACT DR5 SZ clusters as a ThumbStack catalogue, for the known-answer test of the tSZ pipeline's
amplitude (docs/STATUS.md; "Unit I"): the v2 filter (`DSigma_lensing`) applied by
make_tsz_stacks_yaml.py at the cluster positions, against the stacked Arnaud et al. (2010) model of
tsz_cluster_model.py, compared in tsz_cluster_check.py.

    python -u make_tsz_cluster_catalog.py -p configs/tsz/clusters_act_dr5_catalog.yaml [--dry-run] [--force]

Reads only the FITS table (``source.fits``, read-only; DR5_cluster-catalog_v1.1.fits, 4,195 rows) and
writes, temp-then-replace and inside ``output.root``:

- the ThumbStack ``.txt`` catalogue ``{cat_dir}{cat_name}/{cat_fn}`` (24 columns, catalog.py's
  layout), one row per FITS row in FITS order: RA, Dec, redshift, zero velocities, and the
  placeholder columns built exactly as the DESI converter builds them
  (catalogue/catalog_utils.make_Catalog: Mstellar = fmVirTomStar(2e13), then Catalog.addHaloMass,
  addIntegratedTau, addIntegratedKSZ and addIntegratedY; so columns 18-20 equal the kSZ
  catalogues' constants and 21-23 follow from z, with vR = 0 making column 22 zero). The driver
  overwrites those model columns with zeros (make_tsz_stacks_yaml.py), so they only keep the format;
- the sidecar ``{catalogue}.clusters.csv``: one line per catalogue row (``row``) with the cluster
  name, position, S/N, y_c, the redshift and the masses (columns listed in SIDECAR_COLUMNS, units
  as in the FITS table: y_c in 1e-4, masses in 1e14 Msun), and ``{catalogue}.json`` (source file
  size, mtime and SHA-256, row count, placeholders, git state);
- row-aligned selection files (tsz_selections.write_selection) under
  ``{root}/selections/data/{field}_{filter_cut}/{cat_name}/{sel}.npz`` for each entry of
  ``selections``: a S/N threshold (``snr_column`` > ``snr_min``, strict), optionally split in
  halves of a column (``split: {column, half: lo|hi}``: lo is value <= the median over the
  thresholded rows, hi is value > it; the median is recorded in the meta).

The cosmology and mass definitions of the catalogue are those of Hilton et al. (2021),
arXiv:2009.11043 (flat, Omega_m = 0.3, H0 = 70; masses in 1e14 Msun; M500cUncorr not corrected for
the mass-function bias); see tsz_cluster_model.py.
"""

import argparse
import datetime
import hashlib
import json
import os
import sys
from typing import Dict, List, Optional, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, REPO)
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import yaml  # noqa: E402

from tsz_maps import check_inside  # noqa: E402
from tsz_selections import catalogue_stat, git_state, selection_path, write_selection  # noqa: E402

N_COLUMNS = 24  # columns of a ThumbStack .txt catalogue (catalog.py, writeCatalog)
# sidecar columns, from the FITS table (units as there)
SIDECAR_COLUMNS = ('name', 'RADeg', 'decDeg', 'SNR', 'fixed_SNR', 'y_c', 'err_y_c', 'fixed_y_c',
                   'fixed_err_y_c', 'redshift', 'redshiftErr', 'redshiftType', 'M500c', 'M500c_errPlus',
                   'M500c_errMinus', 'M500cUncorr', 'M500cUncorr_errPlus', 'M500cUncorr_errMinus',
                   'M500cCal', 'M200m')
MVIR_PLACEHOLDER = 2.e13  # [Msun] catalog_utils.make_Catalog


##################################################################################
# Catalogue rows

def converter_columns(ra: np.ndarray, dec: np.ndarray, z: np.ndarray, vr: Optional[np.ndarray] = None) -> np.ndarray:
    """(N, 24) catalogue rows built as the DESI converter builds them (catalog_utils.make_Catalog).

    Zeros for the positions, displacements and velocities (vR = *vr*, default 0), the placeholder
    stellar mass fmVirTomStar(2e13), then ThumbStack's own Catalog.addHaloMass, addIntegratedTau,
    addIntegratedKSZ and addIntegratedY, in the column order of Catalog.writeCatalog.

    Args:
        ra, dec: Positions [deg].
        z: Redshifts.
        vr: Line-of-sight velocities [km/s]; zeros if None.

    Returns:
        (N, 24) float64 array.
    """
    from universe import UnivMariana
    from mass_conversion import MassConversionKravtsov14
    from catalog import Catalog

    ra, dec, z = (np.asarray(a, dtype=np.float64) for a in (ra, dec, z))
    cat = Catalog.__new__(Catalog)   # the methods only, without Catalog.__init__'s folders and loading
    cat.U, cat.MassConversion = UnivMariana(), MassConversionKravtsov14()
    cat.nObj, cat.RA, cat.DEC, cat.Z = len(ra), ra, dec, z
    cat.vR = np.zeros_like(ra) if vr is None else np.asarray(vr, dtype=np.float64)
    cat.Mstellar = np.ones_like(ra) * cat.MassConversion.fmVirTomStar(MVIR_PLACEHOLDER)
    cat.addHaloMass()
    cat.addIntegratedTau()
    cat.addIntegratedKSZ()
    cat.addIntegratedY()
    out = np.zeros((len(ra), N_COLUMNS))
    out[:, 0], out[:, 1], out[:, 2] = ra, dec, z
    out[:, 15] = cat.vR
    out[:, 18], out[:, 19], out[:, 20] = cat.Mstellar, cat.hasM, cat.Mvir
    # + 0. turns the -0. of -tau * 0 into 0.
    out[:, 21], out[:, 22], out[:, 23] = cat.integratedTau, cat.integratedKSZ + 0., cat.integratedY
    return out


def read_clusters(path: str) -> Dict[str, np.ndarray]:
    """The SIDECAR_COLUMNS of the FITS table, in row order (strings stripped)."""
    from astropy.io import fits
    with fits.open(path, memmap=True) as f:
        d = f[1].data
        out = {}
        for c in SIDECAR_COLUMNS:
            a = np.asarray(d[c])
            out[c] = np.char.strip(a.astype(str)) if a.dtype.kind in 'SU' else a.astype(np.float64)
    return out


##################################################################################
# Selections

def selection_mask(clusters: Dict[str, np.ndarray], spec: dict) -> Tuple[np.ndarray, dict]:
    """Keep mask and description of one selection entry (module docstring).

    Args:
        clusters: Columns of read_clusters (or any dict of row-aligned arrays).
        spec: ``name``, ``snr_column``, ``snr_min``, optional ``split`` {column, half}.

    Returns:
        (keep (N,) bool, meta dict with the definition and parameters).

    Raises:
        ValueError: On an unknown half or a non-finite value in a thresholded row.
    """
    snr = np.asarray(clusters[spec['snr_column']], dtype=np.float64)
    keep = snr > float(spec['snr_min'])
    meta = {'sel_name': spec['name'], 'snr_column': spec['snr_column'], 'snr_min': float(spec['snr_min']),
            'definition': f"{spec['snr_column']} > {float(spec['snr_min']):g}"}
    split = spec.get('split')
    if split:
        col, half = split['column'], split['half']
        v = np.asarray(clusters[col], dtype=np.float64)
        if not np.all(np.isfinite(v[keep])):
            raise ValueError(f"selection {spec['name']}: non-finite {col} in the thresholded rows")
        med = float(np.median(v[keep]))
        if half == 'lo':
            keep = keep & (v <= med)
        elif half == 'hi':
            keep = keep & (v > med)
        else:
            raise ValueError(f"selection {spec['name']}: half must be 'lo' or 'hi', got {half!r}")
        meta.update(split_column=col, split_half=half, split_median=med,
                    definition=meta['definition'] + f" and {col} {'<=' if half == 'lo' else '>'} {med:.6g} "
                                                    f"(the median over the {spec['snr_column']} > "
                                                    f"{float(spec['snr_min']):g} rows)")
    return keep, meta


##################################################################################
# Run

def file_sha256(path: str, chunk: int = 1 << 24) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(chunk), b''):
            h.update(block)
    return h.hexdigest()


def paths(cfg: dict) -> dict:
    """Catalogue, sidecar and metadata paths of a config."""
    d = cfg['data']
    cat_fn = d['cat_fn'].format(field=d['field'], filter_cut=d['filter_cut'])
    target = os.path.join(d['cat_dir'], d['cat_name'], cat_fn)
    return {'catalogue': target, 'sidecar': target + '.clusters.csv', 'meta': target + '.json'}


def write_text_atomic(path: str, root: str, text: str) -> None:
    check_inside(path, root)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.tmp-{os.getpid()}"
    with open(tmp, 'w') as f:
        f.write(text)
    os.replace(tmp, path)


def sidecar_text(clusters: Dict[str, np.ndarray]) -> str:
    """CSV text: ``row`` then SIDECAR_COLUMNS, one line per catalogue row (full float precision)."""
    n = len(clusters['RADeg'])
    lines = [','.join(('row',) + SIDECAR_COLUMNS)]
    for i in range(n):
        vals = [str(i)]
        for c in SIDECAR_COLUMNS:
            v = clusters[c][i]
            vals.append(f'"{v}"' if isinstance(v, str) else repr(float(v)))
        lines.append(','.join(vals))
    return '\n'.join(lines) + '\n'


def read_sidecar(path: str) -> Dict[str, np.ndarray]:
    """The sidecar CSV as columns (``row`` int, strings for name and redshiftType, floats otherwise)."""
    import pandas as pd
    df = pd.read_csv(path, dtype={'name': str, 'redshiftType': str}, float_precision='round_trip')
    out = {c: df[c].to_numpy() for c in df.columns}
    out['row'] = out['row'].astype(int)
    if not np.array_equal(out['row'], np.arange(len(df))):
        raise ValueError(f"{path}: rows are not 0..N-1 in order")
    return out


def run(cfg: dict, config_path: str, dry_run: bool = False, force: bool = False) -> dict:
    """Write the catalogue, its sidecars and the selections of one config (module docstring)."""
    root = cfg['output']['root']
    src = cfg['source']['fits']
    p = paths(cfg)
    for k in ('catalogue', 'sidecar', 'meta'):
        check_inside(p[k], root)
    d = cfg['data']
    sel_paths = {s['name']: selection_path(root, 'data', d['field'], d['filter_cut'], d['cat_name'], s['name'])
                 for s in cfg.get('selections', [])}
    for sp in sel_paths.values():
        check_inside(sp, root)
    print(f"[clusters] source {src}\n[clusters] -> {p['catalogue']}")
    for name, sp in sel_paths.items():
        print(f"[clusters] selection {name} -> {sp}")
    if not os.path.isfile(src):
        raise FileNotFoundError(src)
    if dry_run:
        return {}
    st = os.stat(src)
    source_info = {'path': src, 'size': int(st.st_size), 'mtime': float(st.st_mtime), 'sha256': file_sha256(src)}
    if os.path.isfile(p['catalogue']) and not force:
        with open(p['meta']) as f:
            meta = json.load(f)
        if meta.get('source') != source_info:
            raise ValueError(f"{p['catalogue']} exists from another source file; --force rewrites it")
        print(f"[clusters] {p['catalogue']} exists from the same source: kept (--force rewrites it)")
    else:
        clusters = read_clusters(src)
        rows = converter_columns(clusters['RADeg'], clusters['decDeg'], clusters['redshift'])
        if not np.all(np.isfinite(rows)):
            raise ValueError("non-finite catalogue entries")
        os.makedirs(os.path.dirname(p['catalogue']), exist_ok=True)
        tmp = f"{p['catalogue']}.tmp-{os.getpid()}"
        np.savetxt(tmp, rows, fmt='%.18e')
        os.replace(tmp, p['catalogue'])
        write_text_atomic(p['sidecar'], root, sidecar_text(clusters))
        commit, dirty = git_state()
        meta = {'definition': 'ACT DR5 SZ clusters, one catalogue row per FITS row in FITS order; '
                              'placeholder columns as catalogue/catalog_utils.make_Catalog with vR = 0',
                'source': source_info, 'n_rows': int(len(rows)), 'catalogue': p['catalogue'],
                'sidecar': p['sidecar'], 'sidecar_columns': list(SIDECAR_COLUMNS),
                'config': os.path.abspath(config_path), 'git_commit': commit, 'git_dirty': dirty,
                'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
        write_text_atomic(p['meta'], root, json.dumps(meta, indent=1))
        print(f"[clusters] wrote {len(rows)} rows")
    clusters = read_sidecar(p['sidecar'])
    stat = catalogue_stat(p['catalogue'])
    summary = {}
    for spec in cfg.get('selections', []):
        keep, smeta = selection_mask(clusters, spec)
        smeta.update(stat, source=source_info['path'])
        out = write_selection(sel_paths[spec['name']], root, keep, smeta)
        summary[spec['name']] = out['n_keep']
        print(f"[clusters] {spec['name']}: {out['n_keep']} of {out['n_obj']} ({smeta['definition']})")
    return summary


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('-p', '--path2config', required=True)
    ap.add_argument('--dry-run', action='store_true', help='print the paths and exit')
    ap.add_argument('--force', action='store_true', help='rewrite an existing catalogue')
    args = ap.parse_args(argv)
    with open(args.path2config) as f:
        cfg = yaml.safe_load(f)
    run(cfg, args.path2config, dry_run=args.dry_run, force=args.force)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
