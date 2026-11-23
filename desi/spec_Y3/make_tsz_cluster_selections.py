"""
make_tsz_cluster_selections.py
Row-aligned "far from known clusters" selections of the tSZ and kSZ catalogues ("Unit N", the mass-tail test):
an object is kept if no ACT DR5 cluster of a given set lies within r_excl of it on the sky. Applied at stack time
(tsz_stack.py selection.extra, make_ksz_selection_stacks.py --selection, tsz_cluster_cut_ksz.py) on the existing
per-object filtering; nothing is refiltered.

    python -u make_tsz_cluster_selections.py -p configs/tsz/selections_noclusters.yaml [--samples ...]
        [--positions data random-s1 random-s2] [--dry-run]

Clusters: the sidecar of make_tsz_cluster_catalog.py (ACT DR5 v1.1, all 4,195 rows, the release's own cut
SNR >= 4 at the optimal scale), in sets defined in the config (``cluster_sets``: a column and a strict lower
threshold, e.g. fixed_SNR > 5, the cut at which Hilton et al. 2021 quote their completeness). Each set is used at
any redshift (a pure sky cut) and, with ``dz``, restricted to clusters with redshift within [z_lo - dz, z_hi + dz]
of the sample's redshift range (``samples.*.z_range``, measured from the catalogues). The DR5 redshifts are partly
photometric (``redshiftType``), so the window is soft at its edges.

Geometry: unit vectors and a KD-tree on the clusters (scipy cKDTree); the nearest cluster's chord distance d gives
the separation 2 arcsin(d / 2), exact on the sphere (RA wrap and the poles need no special case). An object is
removed if the separation is <= r_excl (``keep = sep > r_excl``, strict), for each r_excl in ``radii_arcmin``.

Selection names: ``nocl-{set}-r{R}`` (any redshift) and ``nocl-{set}-dz{dz}-r{R}``. Each file is written with
tsz_selections.write_selection to {root}/selections/{positions}/{field}_{filter_cut}/{cat_name}/{name}.npz, with
the extra array ``sep_arcmin`` (the nearest cluster of the set, float32; inf without one). The catalogue each file
belongs to (path, size, mtime, rows) is taken from the meta of a reference per-object filtering file of that
positions set (``reference_filtering``), and the catalogue on disk must still match it: tsz_stack.load_selection
checks the same triple at stack time.

Also written to ``summary_dir``: ``selection_summary.{csv,md}`` (objects and the fraction removed per sample,
positions and selection) and ``cluster_mass_percentiles.{csv,md}`` (the DR5 masses per cluster set and sample
redshift range: N, min, 5th, 25th, 50th percentile, in Msun with H0 = 70, Om = 0.3, as the catalogue).
"""

import argparse
import datetime
import json
import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import yaml  # noqa: E402

from tsz_maps import check_inside  # noqa: E402
from tsz_selections import selection_path, write_selection  # noqa: E402

DEG = np.pi / 180.


##################################################################################
# Geometry

def unit_vectors(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    """(N, 3) unit vectors of positions in degrees."""
    ra, dec = np.asarray(ra_deg, np.float64) * DEG, np.asarray(dec_deg, np.float64) * DEG
    cd = np.cos(dec)
    return np.stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)], axis=1)


def nearest_separation(ra: np.ndarray, dec: np.ndarray, cl_ra: np.ndarray, cl_dec: np.ndarray,
                       chunk: int = 2000000) -> np.ndarray:
    """Angular separation [arcmin] of each position to its nearest cluster (inf if there are none).

    Args:
        ra, dec: Object positions [deg].
        cl_ra, cl_dec: Cluster positions [deg].
        chunk: Objects per KD-tree query.

    Returns:
        (N,) float64 separations in arcmin.
    """
    from scipy.spatial import cKDTree
    n = len(ra)
    out = np.full(n, np.inf)
    if len(cl_ra) == 0 or n == 0:
        return out
    tree = cKDTree(unit_vectors(cl_ra, cl_dec))
    for s in range(0, n, chunk):
        d, _ = tree.query(unit_vectors(ra[s:s + chunk], dec[s:s + chunk]), k=1)
        out[s:s + chunk] = 2. * np.arcsin(np.clip(d / 2., 0., 1.)) / DEG * 60.
    return out


def cluster_set(clusters: Dict[str, np.ndarray], spec: Dict, z_range: Optional[Sequence[float]] = None,
                dz: Optional[float] = None) -> np.ndarray:
    """Boolean over the cluster rows: column > threshold (strict; no cut if column is None), and with dz the
    redshift within [z_range[0] - dz, z_range[1] + dz] (inclusive; the bounds rounded to 1e-10)."""
    n = len(clusters['RADeg'])
    keep = np.ones(n, bool)
    if spec.get('column') is not None:
        keep &= np.asarray(clusters[spec['column']], np.float64) > float(spec['min'])
    if dz is not None:
        z = np.asarray(clusters['redshift'], np.float64)
        lo, hi = round(z_range[0] - dz, 10), round(z_range[1] + dz, 10)   # 0.4 - 0.1 is 0.30000000000000004
        keep &= (z >= lo) & (z <= hi)
    return keep


def selection_name(set_name: str, r_arcmin: float, dz: Optional[float] = None) -> str:
    """``nocl-{set}-r{R}`` or ``nocl-{set}-dz{dz}-r{R}`` (no '+' or '/', which tsz_stack reserves)."""
    return f"nocl-{set_name}" + (f"-dz{dz:g}" if dz is not None else '') + f"-r{r_arcmin:g}"


##################################################################################
# Inputs

def reference_catalogue(path: str) -> Dict:
    """catalogue_file, catalogue_size, catalogue_mtime and n_obj recorded in a filtering .npz's meta, after
    checking the catalogue on disk still has that size and mtime.

    Raises:
        ValueError: If the catalogue changed since the filtering was made.
    """
    with np.load(path, allow_pickle=False) as f:
        meta = json.loads(str(f['meta']))
        n = int(f['filtmap'].shape[0])
    cat = meta['catalogue_file']
    st = os.stat(cat)
    if int(st.st_size) != int(meta['catalogue_size']) or float(st.st_mtime) != float(meta['catalogue_mtime']):
        raise ValueError(f"{cat} changed since {path} was made (size/mtime)")
    return {'catalogue_file': cat, 'catalogue_size': int(st.st_size), 'catalogue_mtime': float(st.st_mtime), 'n_obj': n}


def read_positions(path: str) -> Tuple[np.ndarray, np.ndarray]:
    """RA, Dec [deg] (columns 0, 1) of a ThumbStack .txt catalogue."""
    import pandas as pd
    df = pd.read_csv(path, sep=r'\s+', header=None, usecols=[0, 1], dtype=np.float64, engine='c')
    return df[0].to_numpy(), df[1].to_numpy()


def _fmt(template: str, **kw) -> str:
    return template.format(**kw)


##################################################################################
# Tables

def mass_percentiles(clusters: Dict[str, np.ndarray], cfg: Dict) -> List[Dict]:
    """DR5 masses per cluster set and sample redshift range (with and without dz), for the mass columns."""
    rows = []
    ranges = [('all_z', None)] + [(s, v['z_range']) for s, v in cfg['samples'].items()]
    for set_name, spec in cfg['cluster_sets'].items():
        for sample, zr in ranges:
            for dz in ([None] if zr is None else [None] + list(cfg.get('dz', []))):
                base = cluster_set(clusters, spec)
                if zr is not None:
                    z = np.asarray(clusters['redshift'], np.float64)
                    d = 0. if dz is None else float(dz)
                    base &= (z >= round(zr[0] - d, 10)) & (z <= round(zr[1] + d, 10))
                for mcol in cfg.get('mass_columns', ['M500cCal', 'M500c', 'M500cUncorr']):
                    m = np.asarray(clusters[mcol], np.float64)[base] * 1.e14
                    row = {'cluster_set': set_name, 'sample': sample, 'z_lo': None if zr is None else zr[0] - (dz or 0.),
                           'z_hi': None if zr is None else zr[1] + (dz or 0.), 'dz': 0. if dz is None else float(dz),
                           'mass': mcol, 'n': int(base.sum())}
                    if m.size:
                        row.update(min_Msun=float(m.min()), p5_Msun=float(np.percentile(m, 5)),
                                   p25_Msun=float(np.percentile(m, 25)), p50_Msun=float(np.percentile(m, 50)))
                    rows.append(row)
    return rows


##################################################################################
# Run

def plan(cfg: Dict, samples: Optional[Sequence[str]] = None, positions: Optional[Sequence[str]] = None) -> List[Dict]:
    """One entry per (sample, positions) with the reference filtering and the selection names and paths."""
    root, d = cfg['output']['root'], cfg['data']
    out = []
    for sample, s in cfg['samples'].items():
        if samples and sample not in samples:
            continue
        for pos in cfg['positions']:
            if positions and pos not in positions:
                continue
            ref = _fmt(cfg['reference_filtering'], tsz_root=root, positions=pos, cat_name=s['cat'],
                       field=d['field'], filter_cut=d['filter_cut'])
            names = []
            for set_name in cfg['cluster_sets']:
                for r in cfg['radii_arcmin']:
                    names.append((set_name, float(r), None))
                    for dz in cfg.get('dz', []):
                        names.append((set_name, float(r), float(dz)))
            sels = [{'set': a, 'r': r, 'dz': dz, 'name': selection_name(a, r, dz),
                     'path': selection_path(root, pos, d['field'], d['filter_cut'], s['cat'], selection_name(a, r, dz))}
                    for a, r, dz in names]
            out.append({'sample': sample, 'cat': s['cat'], 'z_range': s['z_range'], 'positions': pos,
                        'reference': ref, 'selections': sels})
    return out


def run(cfg: Dict, config_path: str, samples=None, positions=None, dry_run: bool = False) -> List[Dict]:
    """Write every selection of the config (module docstring); returns the summary rows."""
    from make_tsz_cluster_catalog import read_sidecar
    from tsz_pilot_summary import write_table
    root = cfg['output']['root']
    summary_dir = cfg['output']['summary_dir']
    check_inside(os.path.join(summary_dir, 'x'), root)
    entries = plan(cfg, samples, positions)
    for e in entries:
        for s in e['selections']:
            check_inside(s['path'], root)
        print(f"[nocl] {e['sample']} {e['positions']}: reference {e['reference']}; {len(e['selections'])} selections")
    if dry_run:
        for e in entries:
            print(f"[nocl]   [{'EXISTS' if os.path.isfile(e['reference']) else 'MISSING'}] {e['reference']}")
        return []
    clusters = read_sidecar(cfg['clusters']['sidecar'])
    os.makedirs(summary_dir, exist_ok=True)
    rows = []
    for e in entries:
        ref = reference_catalogue(e['reference'])
        ra, dec = read_positions(ref['catalogue_file'])
        if len(ra) != ref['n_obj']:
            raise ValueError(f"{ref['catalogue_file']}: {len(ra)} rows, the filtering {ref['n_obj']}")
        seps = {}
        for s in e['selections']:
            cl = cluster_set(clusters, cfg['cluster_sets'][s['set']], e['z_range'], s['dz'])
            key = (s['set'], s['dz'])
            if key not in seps:
                seps[key] = nearest_separation(ra, dec, np.asarray(clusters['RADeg'])[cl], np.asarray(clusters['decDeg'])[cl])
            sep = seps[key]
            keep = sep > s['r']
            spec = cfg['cluster_sets'][s['set']]
            meta = {'sel_name': s['name'],
                    'definition': (f"no ACT DR5 cluster of set {s['set']!r} ({spec.get('column') or 'all rows'}"
                                   + (f" > {spec['min']}" if spec.get('column') else '') + ")"
                                   + (f" with redshift in [{e['z_range'][0] - s['dz']:g}, {e['z_range'][1] + s['dz']:g}]"
                                      if s['dz'] is not None else ' at any redshift')
                                   + f" within {s['r']:g} arcmin (kept if the separation > r_excl)"),
                    'catalogue_file': ref['catalogue_file'], 'catalogue_size': ref['catalogue_size'],
                    'catalogue_mtime': ref['catalogue_mtime'], 'reference_filtering': e['reference'],
                    'clusters_sidecar': cfg['clusters']['sidecar'], 'cluster_set': s['set'], 'cluster_spec': spec,
                    'r_excl_arcmin': s['r'], 'dz': s['dz'], 'sample_z_range': list(e['z_range']),
                    'n_clusters': int(cl.sum()), 'config': os.path.abspath(config_path)}
            out = write_selection(s['path'], root, keep, meta, sep_arcmin=sep.astype(np.float32))
            rows.append({'sample': e['sample'], 'positions': e['positions'], 'selection': s['name'],
                         'cluster_set': s['set'], 'r_excl_arcmin': s['r'], 'dz': s['dz'], 'n_clusters': int(cl.sum()),
                         'n_obj': out['n_obj'], 'n_keep': out['n_keep'],
                         'fraction_removed': 1. - out['n_keep'] / out['n_obj']})
            print(f"[nocl] {e['sample']} {e['positions']} {s['name']}: kept {out['n_keep']} of {out['n_obj']} "
                  f"({rows[-1]['fraction_removed']:.4f} removed; {int(cl.sum())} clusters)")
    tag = '' if not (samples or positions) else '_' + '_'.join(list(samples or []) + list(positions or []))
    note = (f"Objects far from ACT DR5 clusters (make_tsz_cluster_selections.py, {datetime.date.today().isoformat()}): "
            "fraction of catalogue rows removed, before ThumbStack's point-source cut. Config "
            f"{os.path.abspath(config_path)}.")
    write_table(rows, os.path.join(summary_dir, f'selection_summary{tag}'), root, note)
    if not tag:
        write_table(mass_percentiles(clusters, cfg), os.path.join(summary_dir, 'cluster_mass_percentiles'), root,
                    "ACT DR5 cluster masses (Hilton et al. 2021; 1e14 Msun in the table, here Msun; flat Om = 0.3, "
                    "H0 = 70, physical masses with no h factor). M500cCal = M500c / 0.71 (the paper's weak-lensing "
                    "factor; the LAMBDA page says 0.69); M500c is corrected for the mass-function bias, M500cUncorr "
                    "is not. The minimum and low percentiles trace the S/N-limited selection, not a mass cut.")
    return rows


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('-p', '--path2config', required=True)
    ap.add_argument('--samples', nargs='+', default=None)
    ap.add_argument('--positions', nargs='+', default=None)
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args(argv)
    with open(a.path2config) as f:
        cfg = yaml.safe_load(f)
    run(cfg, a.path2config, a.samples, a.positions, a.dry_run)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
