"""
tsz_cluster_cut_ksz.py
kSZ (v2 filter `DSigma_lensing`, estimator `ksz_uniformweight`) of the objects far from ACT DR5 clusters ("Unit N",
the mass-tail test), offline on the production per-object filtering (read only), for every selection of
make_tsz_cluster_selections.py and both mean-velocity conventions of the user's open decision S34:

- ``catalogue_mean``: the whole catalogue's mean vR removed (make_ksz_selection_stacks.py, the selection driver);
- ``subset_mean``: the selection's own mean vR removed (as the production mass-bin stacks).

The estimator is checks/tsz_ksz_joint_resampling.ksz_two_conventions (ThumbStack's catalogMask: point-source flag,
the selection, then the outlier cut on the selected set; ksz_uniformweight with r_V = 1), which reproduces the
production and selection-driver stacks to rounding (checks/ksz_mstar_check.py). Here it is checked again: the full
sample against the production profile, and catalogue_mean against each selection-driver run that exists
(``driver`` template), both to 1e-10 relative.

kept / all: the profiles of the kept set and of the full sample come from one joint bootstrap over the objects
stacked by either (the same resampled objects for both, so the shared objects are accounted for; resample b uses
SeedSequence(seed, spawn_key=(b,))), and the ratio of their sums over R0 >= ``r_min`` and per bin is taken resample
by resample: its error is the standard deviation over the resamples. Optical depth: tau = T_kSZ / (r_V T_CMB v_los
/ c) with tsz_ksz_ratio.tau_per_uK and the constants of the config (as tsz_ksz_ratio.py); the ratios do not depend
on it.

    python -u tsz_cluster_cut_ksz.py -p configs/tsz/ksz_noclusters_offline.yaml [--samples ...] [--nproc P]

Writes to ``output.dir``: ``ksz_noclusters_{sample}.npz`` (profiles, bootstrap covariances, ratio samples) and
``ksz_noclusters.{csv,md}`` (write_table).
"""

import argparse
import datetime
import json
import multiprocessing as mp
import os
import sys
from typing import Dict, List, Optional, Sequence

if __name__ == '__main__':
    for _var in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        os.environ.setdefault(_var, '1')

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'checks'))

import numpy as np  # noqa: E402
import yaml  # noqa: E402

import tsz_ksz_joint_resampling as J  # noqa: E402
from tsz_maps import check_inside  # noqa: E402

CONVENTIONS = ('catalogue_mean', 'subset_mean')
_SHARED: Dict = {}


##################################################################################
# Estimators

def stacked_sets(fm: np.ndarray, fk: np.ndarray, vR: np.ndarray, keeps: Dict[str, np.ndarray]) -> Dict:
    """The full sample and every (selection, convention): stacked mask, velocities and profile.

    Args:
        fm, fk: (N, nRAp) per-object filtering and mask values.
        vR: (N,) catalogue velocities [km/s].
        keeps: {selection name: (N,) bool}.

    Returns:
        {'all': {...}, (name, convention): {...}} with 'mask' (N,) bool, 'v' (N,) velocities (-(vR - mean) / c),
        'mean_vR' and 'profile' (nRAp,) [uK].
    """
    m_all = J.ksz_mask(fm, fk)
    v_all = -(vR - np.mean(vR)) / J.C_THUMBSTACK
    out = {'all': {'mask': m_all, 'v': v_all, 'mean_vR': float(np.mean(vR)),
                   'profile': J.ksz_estimator(fm[m_all], v_all[m_all])}}
    for name, keep in keeps.items():
        m, prof, means = J.ksz_two_conventions(fm, fk, vR, keep)
        for conv in CONVENTIONS:
            v = -(vR - means[conv]) / J.C_THUMBSTACK
            out[(name, conv)] = {'mask': m, 'v': v, 'mean_vR': means[conv], 'profile': prof[conv]}
    return out


def _boot_task(task):
    start, stop = task
    sh = _SHARED
    n = sh['n']
    res = np.empty((len(sh['keys']), stop - start, sh['nrap']))
    for i, b in enumerate(range(start, stop)):
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(sh['seed'], spawn_key=(b,))))
        c = np.bincount(rng.integers(0, n, size=n), minlength=n).astype(np.float64)
        for j, k in enumerate(sh['keys']):
            cm = c * sh['m'][j]
            res[j, i] = J.ksz_from_counts(cm[None, :], sh['tv'][j], sh['v'][j])[0]
    return start, res


def joint_bootstrap(fm: np.ndarray, sets: Dict, n_boot: int, seed: int, nproc: int = 1, batch: int = 20) -> Dict:
    """Bootstrap of every stacked set over the objects stacked by any of them, the same counts for all.

    Returns:
        {key: (n_boot, nRAp) resampled profiles} for the keys of *sets*.
    """
    keys = list(sets)
    union = np.zeros(len(fm), bool)
    for k in keys:
        union |= sets[k]['mask']
    idx = np.flatnonzero(union)
    T = fm[idx]
    _SHARED.update(n=len(idx), nrap=fm.shape[1], seed=int(seed), keys=keys,
                   m=[sets[k]['mask'][idx].astype(np.float64) for k in keys],
                   v=[sets[k]['v'][idx] for k in keys],
                   tv=[sets[k]['v'][idx][:, None] * T for k in keys])
    out = np.empty((len(keys), n_boot, fm.shape[1]))
    tasks = [(s, min(s + batch, n_boot)) for s in range(0, n_boot, batch)]
    try:
        if nproc <= 1:
            for start, r in map(_boot_task, tasks):
                out[:, start:start + r.shape[1]] = r
        else:
            with mp.get_context('fork').Pool(nproc) as pool:
                for start, r in pool.imap_unordered(_boot_task, tasks):
                    out[:, start:start + r.shape[1]] = r
    finally:
        _SHARED.clear()
    return {k: out[j] for j, k in enumerate(keys)}


def kept_over_all(kept: np.ndarray, full: np.ndarray, kept_b: np.ndarray, full_b: np.ndarray,
                  outer: np.ndarray) -> Dict:
    """Ratio of the summed outer bins and per bin, with errors from the joint resamples (same resample index)."""
    r_b = kept_b[:, outer].sum(axis=1) / full_b[:, outer].sum(axis=1)
    return {'ratio_outer': float(kept[outer].sum() / full[outer].sum()), 'ratio_outer_err': float(np.std(r_b, ddof=1)),
            'ratio_bin': kept / full, 'ratio_bin_err': np.std(kept_b / full_b, axis=0, ddof=1)}


##################################################################################
# Run

def run(cfg: Dict, samples: Optional[Sequence[str]] = None, nproc: int = 1) -> List[Dict]:
    """Every sample of the config (module docstring); returns the table rows."""
    from tsz_ksz_ratio import tau_per_uK
    from tsz_pilot_summary import write_table
    from tsz_selections import load_selection
    root, out_dir = cfg['output']['root'], cfg['output']['dir']
    check_inside(os.path.join(out_dir, 'x'), root)
    os.makedirs(out_dir, exist_ok=True)
    conv = cfg['conversion']
    rows = []
    for sample, spec in cfg['samples'].items():
        if samples and sample not in samples:
            continue
        kdir = cfg['ksz']['full'].format(ksz_root=cfg['ksz']['root'], sub=spec.get('sub', ''), cat=spec['cat'])
        fm, fk = J.read_ksz_products(kdir)
        vR = J.read_velocities(spec['catalogue'])
        if len(vR) != len(fm):
            raise ValueError(f"{sample}: {len(vR)} catalogue rows, {len(fm)} per-object rows")
        prod = np.loadtxt(os.path.join(kdir, 'DSigma_lensing_ksz_uniformweight_measured.txt'))
        radii = prod[:, 0]
        outer = radii >= float(cfg['r_min']) - 1e-9
        keeps = {}
        for sel in cfg['selections']:
            keeps[sel], _, _ = load_selection(cfg['selection_template'].format(tsz_root=root, cat=spec['cat'], sel=sel),
                                              spec['catalogue'], n_obj=len(fm))
        sets = stacked_sets(fm, fk, vR, keeps)
        dev = float(np.max(np.abs(sets['all']['profile'] / prod[:, 1] - 1)))
        if dev > 1e-10:
            raise ValueError(f"{sample}: the full-sample estimator differs from the production profile by {dev:.3g}")
        driver_dev = {}
        for sel in cfg['selections']:
            p = cfg['driver'].format(ksz_root=cfg['ksz']['root'], sel=sel, sub=spec.get('sub', ''), cat=spec['cat'])
            f = os.path.join(p, 'DSigma_lensing_ksz_uniformweight_measured.txt')
            if os.path.isfile(f):
                drv = np.loadtxt(f)[:, 1]
                driver_dev[sel] = float(np.max(np.abs(sets[(sel, 'catalogue_mean')]['profile'] / drv - 1)))
                if driver_dev[sel] > 1e-10:
                    raise ValueError(f"{sample} {sel}: catalogue_mean differs from the driver run {f} by "
                                     f"{driver_dev[sel]:.3g}")
        boot = joint_bootstrap(fm, sets, int(cfg['n_boot']), int(cfg['seed']), nproc)
        factor = tau_per_uK(float(spec['r_V']), float(conv['T_CMB_K']), float(conv['v_los_km_s']), float(conv['c_km_s']))
        full, full_b = sets['all']['profile'], boot['all']
        arrays = {'R0': radii, 'tau_per_uK': np.array(factor), 'profile_all': full,
                  'cov_all': np.cov(full_b, rowvar=False)}
        n_all = int(sets['all']['mask'].sum())
        for sel in cfg['selections']:
            for c in CONVENTIONS:
                s = sets[(sel, c)]
                r = kept_over_all(s['profile'], full, boot[(sel, c)], full_b, outer)
                tag = f"{sel}__{c}"
                arrays.update({f"profile_{tag}": s['profile'], f"cov_{tag}": np.cov(boot[(sel, c)], rowvar=False),
                               f"ratio_bin_{tag}": r['ratio_bin'], f"ratio_bin_err_{tag}": r['ratio_bin_err']})
                n_k = int(s['mask'].sum())
                rows.append({'sample': sample, 'selection': sel, 'convention': c, 'n_stacked_all': n_all,
                             'n_stacked_kept': n_k, 'fraction_removed_stacked': 1. - n_k / n_all,
                             'mean_vR_removed_km_s': s['mean_vR'], 'mean_vR_catalogue_km_s': sets['all']['mean_vR'],
                             'tau_outer_all': float(full[outer].sum() * factor),
                             'tau_outer_kept': float(s['profile'][outer].sum() * factor),
                             'tau_kept_over_all_outer': r['ratio_outer'], 'err': r['ratio_outer_err'],
                             'driver_max_rel_diff': driver_dev.get(sel) if c == 'catalogue_mean' else None})
                print(f"[ksz] {sample} {sel} {c}: kept/all (R0 >= {cfg['r_min']}) = {r['ratio_outer']:.3f} "
                      f"+- {r['ratio_outer_err']:.3f}; {n_k} of {n_all} stacked")
        meta = {'config': cfg, 'production_max_rel_diff': dev, 'driver_max_rel_diff': driver_dev, 'n_boot': cfg['n_boot'],
                'timestamp': datetime.datetime.utcnow().isoformat() + 'Z'}
        path = os.path.join(out_dir, f'ksz_noclusters_{sample}.npz')
        check_inside(path, root)
        tmp = f"{path}.tmp-{os.getpid()}.npz"
        np.savez(tmp, meta=np.array(json.dumps(meta, default=str)), **arrays)
        os.replace(tmp, path)
    tag = '' if not samples else '_' + '_'.join(samples)
    write_table(rows, os.path.join(out_dir, f'ksz_noclusters{tag}'), root,
                f"kSZ (v2 filter, ksz_uniformweight) far from ACT DR5 clusters (tsz_cluster_cut_ksz.py, "
                f"{datetime.date.today().isoformat()}): kept/all of the summed optical depth over R0 >= {cfg['r_min']}', "
                f"error from a joint bootstrap ({cfg['n_boot']} resamples, the same objects for both). Conventions "
                "(decision S34, open): catalogue_mean = the whole catalogue's mean vR removed (the selection driver); "
                f"subset_mean = the selection's own. tau = T_kSZ / (r_V T_CMB v_los / c), v_los = {conv['v_los_km_s']} km/s.")
    return rows


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[2])
    ap.add_argument('-p', '--path2config', required=True)
    ap.add_argument('--samples', nargs='+', default=None)
    ap.add_argument('--nproc', type=int, default=1)
    a = ap.parse_args(argv)
    with open(a.path2config) as f:
        cfg = yaml.safe_load(f)
    run(cfg, a.samples, a.nproc)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
