"""Checks of the kSZ stacks on the stellar-mass thirds (configs/tsz/ksz_mstar_*.yaml, make_ksz_selection_stacks.py,
slurm/ksz_mstar.sh), kept as the record behind the tSZ/kSZ ratio's thirds.

--preflight (login node, before the job; seconds): every config names one catalogue, reads existing per-object
filtering (the filtmap is there), writes outside the production folders (make_ksz_selection_stacks.check_output_dir)
to its own folder (the 15 are distinct) that holds no profile yet (unless --allow-existing), and its selection
file was made for that catalogue (path, size and mtime: tsz_selections.load_selection) with the catalogue's row
count.

Default (after the job), for every third: both mean-velocity conventions offline
(checks/tsz_ksz_joint_resampling.ksz_two_conventions: production per-object filtering, catalogue velocities, the
selection applied before ThumbStack's outlier cut). PASS criteria, both exact to rounding (max relative difference
< 1e-10):
  (1) subset_mean (the third's own mean vR removed: the production convention, make_stacks_yaml.py applies the
      mass cut before zeroV) against the production masscut stack, where it exists (LRG bin 1 and BGS,
      configs/masscut/{LRG,BGS}_dsigma_lensing_*of3, folders ..._zeroV_mbin{k}of3);
  (2) catalogue_mean (the whole catalogue's mean removed, as make_ksz_selection_stacks.py) against the selection
      run, which must also differ from the full sample's profile (the selection acted).
The selection run is NOT expected to equal the production masscut stack (same objects and bootstrap seeds, a
different mean velocity removed): that difference and the bootstrap error ratio are reported, not failed. The
leakage columns give catalogue_mean minus subset_mean, the monopole term ~ <T> sum(v) / sum(v^2) of a stacked set
with non-zero mean velocity, in uK and over the bootstrap errors (all nine bins and R0 >= 2.875' (the six bins 2.875'-6.0')). (DESIxHSC-Lensing's
ksz_reconstruct rezero=True removes the mean over the stacked objects, after the cuts: a third convention, not
used here.) --no-runs checks (1) and the leakage only (before the job).

Writes ksz_measurements/ACTxDESI/spec_Y3_DSigma_lensing_mstar/check/ksz_mstar_check.csv.
    python checks/ksz_mstar_check.py --preflight [--allow-existing]    (from desi/spec_Y3/, rhliu_tSZ)
    python checks/ksz_mstar_check.py                                   (a few minutes: reads the per-object files)
"""
import argparse
import os
import sys

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = os.path.dirname(HERE)
sys.path.insert(0, SPEC)
sys.path.insert(0, HERE)
import tsz_ksz_joint_resampling as J  # noqa: E402

CFG_DIR = os.path.join(SPEC, 'configs', 'tsz')
TSZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI'
KSZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI'
SEL = TSZ + '/selections/data/full_no_src_with_cluster_mask/{cat}/mstar-bin{k}of3.npz'
PROD_FULL = KSZ + '/spec_Y3_DSigma_lensing/{sub}full_no_src_with_cluster_mask_zeroV/{cat}/'
PROD_MASSCUT = KSZ + '/spec_Y3_DSigma_lensing/{sub}full_no_src_with_cluster_mask_zeroV_mbin{k}of3/{cat}/'
OUT_CSV = KSZ + '/spec_Y3_DSigma_lensing_mstar/check/ksz_mstar_check.csv'
PROFILE = 'DSigma_lensing_ksz_uniformweight_measured.txt'
COV = 'cov_DSigma_lensing_ksz_uniformweight_bootstrap.txt'
SAMPLES = ['LRG_z1', 'LRG_z2', 'LRG_z3', 'LRG_z4', 'BGS']
R_MIN = 2.875   # the six bins 2.875'-6.0'


def configs():
    """(sample, k, config path, config) of the 15 kSZ stacks on the thirds."""
    out = []
    for s in SAMPLES:
        for k in range(3):
            path = os.path.join(CFG_DIR, f'ksz_mstar_{s}_{k}of3.yaml')
            with open(path) as f:
                out.append((s, k, path, yaml.safe_load(f)))
    return out


def stack_dir(cfg: dict) -> str:
    """The folder make_stacks_yaml.py writes the catalogue's profile to (output_dir/extra_str_zeroV/cat/)."""
    d = cfg['data']
    extra = d['extra_str'].format(field=d['field'], filter_cut=d['filter_cut']) + \
        ('_zeroV' if cfg['stack'].get('zeroV') else '')
    return os.path.join(d['output_dir'], extra, d['cat_names'][0]) + '/'


def preflight(allow_existing: bool) -> None:
    import make_ksz_selection_stacks as M
    from tsz_selections import load_selection
    seen = {}
    for s, k, path, cfg in configs():
        cat = cfg['data']['cat_names'][0]
        M.check_output_dir(cfg)
        cpath = M.catalogue_path(cfg)
        fdir = cfg['stack']['filtering_dir'].format(field=cfg['data']['field'], filter_cut=cfg['data']['filter_cut'])
        fmap = os.path.join(fdir, cat, 'DSigma_lensing_filtmap.txt')
        if not os.path.exists(fmap):
            raise FileNotFoundError(f"{path}: no per-object filtering {fmap}")
        keep, meta, _ = load_selection(SEL.format(cat=cat, k=k), cpath)
        if meta['sel_name'] != f'mstar-bin{k}of3':
            raise ValueError(f"{path}: selection {meta['sel_name']}")
        out = os.path.realpath(stack_dir(cfg))
        if out in seen:
            raise ValueError(f"{path} and {seen[out]} write to the same folder {out}")
        seen[out] = path
        if os.path.exists(os.path.join(out, PROFILE)) and not allow_existing:
            raise FileExistsError(f"{path}: {out} already holds a profile (pass --allow-existing to rerun)")
        print(f"[preflight] {os.path.basename(path)}: {int(keep.sum())} of {keep.size} rows selected; "
              f"catalogue {cpath}; out {out}")
    print(f"[preflight] {len(seen)} configs OK")


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--preflight', action='store_true')
    p.add_argument('--allow-existing', action='store_true')
    p.add_argument('--samples', nargs='+', default=SAMPLES)
    p.add_argument('--no-runs', action='store_true',
                   help='before the job: only the production comparison and the leakage, no selection runs needed')
    a = p.parse_args(argv)
    if a.preflight:
        preflight(a.allow_existing)
        return
    import make_ksz_selection_stacks as M
    from tsz_selections import load_selection
    rows, fail = [], []
    cfgs = [c for c in configs() if c[0] in a.samples]
    for s in a.samples:
        group = [c for c in cfgs if c[0] == s]
        if not group:
            continue
        cfg0 = group[0][3]
        cat = cfg0['data']['cat_names'][0]
        sub = 'CIGALE/' if cfg0['data']['cat_type'] == 'BGS' else ''
        fdir = cfg0['stack']['filtering_dir'].format(field=cfg0['data']['field'],
                                                     filter_cut=cfg0['data']['filter_cut'])
        cpath = M.catalogue_path(cfg0)
        fm, fk = J.read_ksz_products(os.path.join(fdir, cat))
        vR = J.read_velocities(cpath)
        full_file = np.loadtxt(PROD_FULL.format(sub=sub, cat=cat) + PROFILE)
        radii, full = full_file[:, 0], full_file[:, 1]
        for _, k, path, cfg in group:
            keep, _, _ = load_selection(SEL.format(cat=cat, k=k), cpath, n_obj=len(fm))
            m, prof, means = J.ksz_two_conventions(fm, fk, vR, keep)
            sel_style, masscut_style = prof['catalogue_mean'], prof['subset_mean']
            leak = sel_style - masscut_style
            d = stack_dir(cfg)
            row = {'sample': s, 'third': f'mstar-bin{k}of3', 'n_selected': int(keep.sum()), 'n_stacked': int(m.sum()),
                   'mean_vR_third_km_s': means['subset_mean'], 'mean_vR_catalogue_km_s': means['catalogue_mean'],
                   'leakage_max_abs_uK': float(np.max(np.abs(leak))), 'stack_dir': d}
            checks_ok, errs = [], None
            # (1) the production convention: offline subset_mean against the production masscut stack (exact)
            pm = PROD_MASSCUT.format(sub=sub, cat=cat, k=k)
            xp = None
            if os.path.exists(pm + PROFILE):
                xp = np.loadtxt(pm + PROFILE)[:, 1]
                ep = np.sqrt(np.diag(np.loadtxt(pm + COV)))
                rel_p = float(np.max(np.abs(masscut_style / xp - 1.)))
                row.update({'prod_masscut_dir': pm, 'offline_subset_mean_vs_prod_max_rel': rel_p})
                checks_ok.append(rel_p < 1e-10)
                if rel_p >= 1e-10:
                    fail.append(f"{s} {k}: offline subset_mean vs production masscut max rel {rel_p:.3g}")
                errs = ep
            # (2) the selection run (catalogue_mean convention) against the offline estimator (exact)
            if os.path.exists(d + PROFILE):
                x = np.loadtxt(d + PROFILE)[:, 1]
                Cx = np.loadtxt(d + COV)
                rel = float(np.max(np.abs(x / sel_style - 1.)))
                same_as_full = bool(np.allclose(x, full, rtol=1e-10, atol=0))
                checks_ok.append(rel < 1e-10 and not same_as_full)
                if not checks_ok[-1]:
                    fail.append(f"{s} {k}: selection run vs offline catalogue_mean max rel {rel:.3g}, "
                                f"equals full {same_as_full}")
                errs = np.sqrt(np.diag(Cx))
                row.update({'run_vs_offline_catalogue_mean_max_rel': rel, 'equals_full_sample': same_as_full})
                if xp is not None:
                    # expected to differ: the mean-velocity convention (not a failure)
                    row.update({'run_minus_prod_max_abs_uK': float(np.max(np.abs(x - xp))),
                                'run_minus_prod_max_over_err': float(np.max(np.abs(x - xp) / ep)),
                                'err_ratio_run_over_prod_min': float(np.min(errs / ep)),
                                'err_ratio_run_over_prod_max': float(np.max(errs / ep))})
            elif not a.no_runs:
                checks_ok.append(False)
                fail.append(f"{s} {k}: no selection-run profile in {d}")
            if errs is not None:
                # the mean-velocity leakage (catalogue_mean minus subset_mean), over the bootstrap errors (the
                # selection run's if it exists, else production's)
                row.update({'leakage_max_over_err': float(np.max(np.abs(leak) / errs)),
                            'leakage_outer6_max_over_err': float(np.max((np.abs(leak) / errs)[radii >= R_MIN - 1e-6]))})
            row['status'] = ('PASS' if checks_ok and all(checks_ok) else ('FAIL' if checks_ok else 'NO REFERENCE'))
            rows.append(row)
            print(f"[mstar-check] {s} mstar-bin{k}of3: {row['status']}; " +
                  ', '.join(f"{c} {row[c]:.3g}" for c in row if isinstance(row[c], float)), flush=True)
    keys = list(dict.fromkeys(c for r in rows for c in r))
    text = ','.join(keys) + '\n' + ''.join(
        ','.join('' if r.get(c) is None else (f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c])) for c in keys)
        + '\n' for r in rows)
    os.makedirs(os.path.dirname(OUT_CSV), exist_ok=True)
    with open(OUT_CSV + '.tmp', 'w') as f:
        f.write(text)
    os.replace(OUT_CSV + '.tmp', OUT_CSV)
    print(f"[mstar-check] wrote {OUT_CSV}")
    if fail:
        print('[mstar-check] FAILED: ' + '; '.join(fail), file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    main()
