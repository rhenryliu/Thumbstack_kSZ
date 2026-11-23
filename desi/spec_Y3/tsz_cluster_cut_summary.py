"""
tsz_cluster_cut_summary.py
Tables and a figure of the mass-tail test on the data side ("Unit N"): how much tSZ and kSZ the DESI samples lose
when objects near ACT DR5 clusters are removed (make_tsz_cluster_selections.py, noclusters_stack_*.yaml,
tsz_cluster_cut_ksz.py).

    python -u tsz_cluster_cut_summary.py -p configs/tsz/noclusters_summary.yaml

tSZ, per sample, map and selection, from the double-difference stacks of tsz_stack.py
(``{cat}_data-minus-random-s1+s2_{sel}-minus-all_none.npz``: profile_a = (data - random) of the full sample,
profile_b = that of the kept objects, cov_jk_joint = their joint jackknife covariance on shared patches):
y kept/all of the sum over R0 >= ``r_min`` and per bin, with errors from cov_jk_joint by linear propagation (the
kept set is a subset: the shared objects are in the joint covariance); the PTE of kept - all (jackknife, all bins);
the random-position null of the kept set (``{cat}_random-s1+s2_{sel}_none.npz``, chi2 against zero, jackknife, with
the Hartlap factor) next to the full sample's. Fractions removed from the selection summary. kSZ rows are copied from
tsz_cluster_cut_ksz.py's table.

Writes to ``output.dir``: ``tsz_noclusters.{csv,md}``, ``noclusters_summary.md`` (both probes' outer-bin ratios side
by side, with the caveats) and ``noclusters.{png,pdf}``, copied to ``output.figure_copy_dir``.
"""

import argparse
import datetime
import json
import os
import shutil
import sys
from typing import Dict, List, Optional, Sequence

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import yaml  # noqa: E402

from tsz_maps import check_inside  # noqa: E402

NOTE = """\
- A sky cut: a cluster at any redshift removes the objects around it, including projections in front of and behind
  the sample. The `-dz0.1` selections use only clusters within +-0.1 of the sample's redshift range; they are closer
  to what one simulation box (a snapshot at the sample's redshift, projected through its own depth, a few hundred
  Mpc or Delta z of about 0.1) can reproduce, since a box has no structures outside its depth. The DR5 redshifts are
  partly photometric, so the window is soft at its edges.
- The DR5 cluster-search area mask is not on NERSC (not used): the DESI samples lie inside the ACT DR6 kSZ mask, but
  where the DR5 search area excludes parts of it, clusters there are missing and their neighbours are kept.
- The cluster catalogue is S/N-limited (DR5: SNR >= 4 at the optimal scale; `snr5`: SNR > 5 at 2.4'); its mass limit
  rises with noise and varies with redshift (cluster_mass_percentiles).
- kSZ: two mean-velocity conventions are carried (decision S34, the user's, open): catalogue_mean (the selection
  driver) and subset_mean (the selection's own mean).
- The data were already masked: both ACT masks have holes of about 6' radius at 88% of the DR5 clusters inside the
  footprint, and ThumbStack drops objects with masked pixels inside the outermost aperture (found 2026-11-22). The
  cut here acts only on what those masks leave.
- The f220 kept/all ratio is not a tSZ quantity (the tSZ is about zero at 220 GHz: the sum is dust or noise), and a
  ratio whose denominator is within a few sigma of zero (f150 for LRG bin 1, the kSZ of LRG bin 2) has no meaningful
  linear error: read those rows as differences, not ratios.
"""


##################################################################################
# tSZ

def ratio_with_error(a: np.ndarray, b: np.ndarray, cov_joint: np.ndarray, k: int, n_maps: int,
                     bins: np.ndarray) -> Dict:
    """sum(b[bins]) / sum(a[bins]) of map k and per bin, errors by linear propagation of the joint covariance.

    Args:
        a, b: (n_maps, nrap) the full-sample and kept profiles.
        cov_joint: (2 n_maps nrap, 2 n_maps nrap) covariance of (a flattened, b flattened), tsz_stack's
            cov_jk_joint layout (a's maps first, then b's; each map's nrap bins together).
        k: Map index.
        n_maps: Number of maps.
        bins: (nrap,) boolean, the bins summed.

    Returns:
        Dict with ratio, ratio_err, ratio_bin (nrap,), ratio_bin_err (nrap,).
    """
    nrap = a.shape[1]
    ia = k * nrap + np.arange(nrap)
    ib = (n_maps + k) * nrap + np.arange(nrap)
    A, B = a[k][bins].sum(), b[k][bins].sum()
    g = np.zeros(cov_joint.shape[0])
    g[ia[bins]] = -B / A**2
    g[ib[bins]] = 1. / A
    out = {'ratio': float(B / A), 'ratio_err': float(np.sqrt(g @ cov_joint @ g))}
    rb, eb = np.empty(nrap), np.empty(nrap)
    for i in range(nrap):
        gi = np.zeros(cov_joint.shape[0])
        gi[ia[i]], gi[ib[i]] = -b[k][i] / a[k][i]**2, 1. / a[k][i]
        rb[i], eb[i] = b[k][i] / a[k][i], np.sqrt(gi @ cov_joint @ gi)
    out.update(ratio_bin=rb, ratio_bin_err=eb)
    return out


def _load(path: str) -> Dict:
    with np.load(path, allow_pickle=False) as f:
        return {k: f[k] for k in f.files}


def tsz_rows(cfg: Dict, fractions: Dict) -> List[Dict]:
    root = cfg['output']['root']
    rows = []
    for sample, spec in cfg['samples'].items():
        sdir = cfg['stack_dir'].format(tsz_root=root, sample=sample)
        full_null = _load(os.path.join(sdir, f"{spec['cat']}_random-s1+s2_none.npz"))
        for sel in cfg['selections']:
            dd = _load(os.path.join(sdir, f"{spec['cat']}_data-minus-random-s1+s2_{sel}-minus-all_none.npz"))
            null = _load(os.path.join(sdir, f"{spec['cat']}_random-s1+s2_{sel}_none.npz"))
            tags = [str(t) for t in dd['map_tags']]
            radii = dd['RApArcmin']
            outer = radii >= float(cfg['r_min']) - 1e-9
            for k, tag in enumerate(tags):
                if tag not in cfg['maps']:
                    continue
                r = ratio_with_error(dd['profile_a'], dd['profile_b'], dd['cov_jk_joint'], k, len(tags), outer)
                rows.append({'sample': sample, 'map': tag, 'selection': sel,
                             'fraction_removed_data': fractions.get((sample, 'data', sel)),
                             'fraction_removed_random_s1': fractions.get((sample, 'random-s1', sel)),
                             'fraction_removed_random_s2': fractions.get((sample, 'random-s2', sel)),
                             'kept_over_all_outer': r['ratio'], 'err': r['ratio_err'],
                             'kept_over_all_by_bin': ' '.join(f"{x:.3f}" for x in r['ratio_bin']),
                             'err_by_bin': ' '.join(f"{x:.3f}" for x in r['ratio_bin_err']),
                             'pte_kept_minus_all_jk': float(dd['pte_jk'][k]),
                             'pte_random_null_kept_jk': float(null['pte_jk'][k]),
                             'pte_random_null_all_jk': float(full_null['pte_jk'][k])})
    return rows


##################################################################################
# Run

def read_csv_rows(path: str) -> List[Dict]:
    import pandas as pd
    return pd.read_csv(path).to_dict('records')


def run(cfg: Dict, today: Optional[datetime.date] = None) -> Dict:
    from tsz_pilot_summary import write_table
    root, out_dir = cfg['output']['root'], cfg['output']['dir']
    check_inside(os.path.join(out_dir, 'x'), root)
    os.makedirs(out_dir, exist_ok=True)
    today = today or datetime.date.today()
    fr = read_csv_rows(cfg['inputs']['selection_summary'])
    fractions = {(r['sample'], r['positions'], r['selection']): float(r['fraction_removed']) for r in fr}
    trows = tsz_rows(cfg, fractions)
    write_table(trows, os.path.join(out_dir, 'tsz_noclusters'), root,
                f"tSZ far from ACT DR5 clusters (tsz_cluster_cut_summary.py, {today.isoformat()}): (data - random-s1+s2) "
                f"of the kept objects over that of the full sample, summed over R0 >= {cfg['r_min']}' and per bin; errors from "
                "the joint jackknife covariance (100 patches) of the two, by linear propagation.")
    krows = read_csv_rows(cfg['inputs']['ksz_table']) if os.path.isfile(cfg['inputs']['ksz_table']) else []
    # side by side: the primary tSZ map and both kSZ conventions
    side = []
    for sample in cfg['samples']:
        for sel in cfg['selections']:
            t = [r for r in trows if r['sample'] == sample and r['selection'] == sel and r['map'] == cfg['maps'][0]]
            row = {'sample': sample, 'selection': sel,
                   'fraction_removed_data': t[0]['fraction_removed_data'] if t else None,
                   f"y_kept_over_all ({cfg['maps'][0]})": t[0]['kept_over_all_outer'] if t else None,
                   'y_err': t[0]['err'] if t else None}
            for c in ('catalogue_mean', 'subset_mean'):
                k = [r for r in krows if r['sample'] == sample and r['selection'] == sel and r['convention'] == c]
                row[f"tau_kept_over_all ({c})"] = float(k[0]['tau_kept_over_all_outer']) if k else None
                row[f"tau_err ({c})"] = float(k[0]['err']) if k else None
            side.append(row)
    write_table(side, os.path.join(out_dir, 'noclusters_summary'), root,
                f"# Data side of the mass-tail test: objects far from ACT DR5 clusters\n\n*{today.isoformat()}; "
                f"tsz_cluster_cut_summary.py. kept/all over R0 >= {cfg['r_min']}'; per-map tSZ in tsz_noclusters.md, kSZ in "
                f"ksz/ksz_noclusters.md, cluster masses in cluster_mass_percentiles.md.*\n\n" + NOTE)
    figure(cfg, side, today)
    return {'tsz': trows, 'side': side}


def figure(cfg: Dict, side: List[Dict], today: datetime.date) -> None:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    root, out_dir = cfg['output']['root'], cfg['output']['dir']
    samples = list(cfg['samples'])
    fig, axes = plt.subplots(1, len(samples), figsize=(3.2 * len(samples), 3.6), sharey=True, squeeze=False)
    keys = [(f"y_kept_over_all ({cfg['maps'][0]})", 'y_err', 'tSZ', 'o'),
            ('tau_kept_over_all (catalogue_mean)', 'tau_err (catalogue_mean)', 'kSZ, catalogue mean', 's'),
            ('tau_kept_over_all (subset_mean)', 'tau_err (subset_mean)', 'kSZ, subset mean', '^')]
    for j, s in enumerate(samples):
        ax = axes[0, j]
        rows = [r for r in side if r['sample'] == s]
        x = np.arange(len(rows))
        for i, (k, e, lab, mk) in enumerate(keys):
            v = np.array([np.nan if r.get(k) is None else r[k] for r in rows], float)
            ev = np.array([np.nan if r.get(e) is None else r[e] for r in rows], float)
            ax.errorbar(x + 0.15 * (i - 1), v, ev, fmt=mk, ms=4, label=lab)
        ax.axhline(1, color='0.5', lw=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels([r['selection'].replace('nocl-', '') for r in rows], rotation=70, fontsize=7)
        ax.set_title(s, fontsize=9)
        if j == 0:
            ax.set_ylabel(f"kept / all, R0 >= {cfg['r_min']}'")
            ax.legend(fontsize=6)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        p = os.path.join(out_dir, f'noclusters.{ext}')
        check_inside(p, root)
        fig.savefig(p, dpi=130)
    plt.close(fig)
    copy_dir = cfg['output'].get('figure_copy_dir')
    if copy_dir:
        copy_dir = copy_dir.format(ym=today.strftime('%Y-%m'), md=today.strftime('%m-%d'))
        os.makedirs(copy_dir, exist_ok=True)
        for f in ('noclusters.png', 'noclusters.pdf', 'noclusters_summary.md'):
            shutil.copy2(os.path.join(out_dir, f), os.path.join(copy_dir, 'tsz_' + f))


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('-p', '--path2config', required=True)
    a = ap.parse_args(argv)
    with open(a.path2config) as f:
        cfg = yaml.safe_load(f)
    run(cfg)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
