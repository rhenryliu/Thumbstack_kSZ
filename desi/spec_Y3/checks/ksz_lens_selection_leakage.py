"""The mean-velocity leakage of the kSZ stacks on the lensing-galaxy selections of 2026-11-17
(make_ksz_selection_stacks.py, configs/tsz/ksz_{des,hsc}_lens_{LRG_z1,BGS}.yaml; folders
ksz_measurements/ACTxDESI/spec_Y3_DSigma_lensing_{deslens,hsclens}/), offline and read only. Check kept as a record.

Those stacks remove the whole catalogue's mean vR (zeroV before the selection: the 'catalogue_mean' convention). A
stack of the selection alone through the production driver would remove the selection's own mean ('subset_mean',
the production masscut convention). The two estimators differ by the monopole leakage of a stacked set with
non-zero mean velocity, ~ std(v) <T> sum(v) / sum(v^2). Per sample and set this script:
- rebuilds both profiles offline (checks/tsz_ksz_joint_resampling.ksz_two_conventions: production per-object
  filtering, catalogue velocities, the selection file checked against the catalogue) and checks the
  catalogue_mean one against the stack on disk (max relative difference; exact to ~1e-13);
- tabulates the leakage (catalogue_mean minus subset_mean) in uK and over the stack's bootstrap errors, the maximum
  over all nine bins and over R0 >= 2.875' (the six bins 2.875'-6.0'), and, for comparison, the first-order monopole term
  std(v) mean(T) sum(v) / sum(v^2) on the stacked objects (catalogue_mean velocities).
Writes $TSZ/ksz_ratio/ksz_lens_selection_leakage.csv (not into the kSZ folders).

    python checks/ksz_lens_selection_leakage.py      (from desi/spec_Y3/, rhliu_tSZ; ~2-3 min on a login node,
                                                      mostly reading BGS's per-object text files)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import tsz_ksz_joint_resampling as J  # noqa: E402

TSZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI'
KSZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI'
CAT = '/pscratch/sd/r/rhliu/projects/Weak_lensing/desi/spec_Y3/'
SAMPLES = {   # cat, ThumbStack sub-folder, catalogue the stacks read
    'LRG_z1': ('DESIY3_LRG_z1', '', CAT + 'LRG_catalogues_zeroV/DESIY3_LRG_z1/catalog_full_no_src_with_cluster_mask.txt'),
    'BGS': ('DESIY3_BGS', 'CIGALE/', CAT + 'BGS_CIGALE/BGS_catalogues/DESIY3_BGS/catalog_full_no_src_with_cluster_mask.txt'),
}
SETS = {'des': 'spec_Y3_DSigma_lensing_deslens', 'hsc': 'spec_Y3_DSigma_lensing_hsclens'}
FILT = KSZ + '/spec_Y3_DSigma_lensing/{sub}full_no_src_with_cluster_mask_zeroV/{cat}/'
STACK = KSZ + '/{folder}/{sub}full_no_src_with_cluster_mask_zeroV/{cat}/'
SEL = TSZ + '/selections/data/full_no_src_with_cluster_mask/{cat}/{set}-paired.npz'
OUT = TSZ + '/ksz_ratio/ksz_lens_selection_leakage.csv'
R_MIN = 2.875


def monopole_term(t: np.ndarray, v: np.ndarray) -> np.ndarray:
    """First-order leakage std(v) mean(T) sum(v) / sum(v^2) of a stacked set with velocities v."""
    return np.std(v) * t.mean(axis=0) * v.sum() / np.sum(v ** 2)


def main() -> None:
    from tsz_selections import load_selection
    rows = []
    for s, (cat, sub, cpath) in SAMPLES.items():
        fm, fk = J.read_ksz_products(FILT.format(sub=sub, cat=cat))
        vR = J.read_velocities(cpath)
        for name, folder in SETS.items():
            spath = SEL.format(cat=cat, set=name)
            keep, _, _ = load_selection(spath, cpath, n_obj=len(fm))
            m, prof, means = J.ksz_two_conventions(fm, fk, vR, keep)
            d = STACK.format(folder=folder, sub=sub, cat=cat)
            ref = np.loadtxt(d + 'DSigma_lensing_ksz_uniformweight_measured.txt')
            radii, x = ref[:, 0], ref[:, 1]
            err = np.sqrt(np.diag(np.loadtxt(d + 'cov_DSigma_lensing_ksz_uniformweight_bootstrap.txt')))
            leak = prof['catalogue_mean'] - prof['subset_mean']
            mono = monopole_term(fm[m], -(vR[m] - means['catalogue_mean']) / J.C_THUMBSTACK)
            outer = radii >= R_MIN - 1e-6
            row = {'sample': s, 'set': f'{name}-paired', 'n_selected': int(keep.sum()), 'n_stacked': int(m.sum()),
                   'mean_vR_catalogue_km_s': means['catalogue_mean'], 'mean_vR_selection_km_s': means['subset_mean'],
                   'mean_vR_stacked_minus_catalogue_km_s': float(vR[m].mean() - means['catalogue_mean']),
                   'stack_vs_offline_catalogue_mean_max_rel': float(np.max(np.abs(x / prof['catalogue_mean'] - 1.))),
                   'leak_max_abs_uK': float(np.max(np.abs(leak))),
                   'leak_max_over_err_all9': float(np.max(np.abs(leak) / err)),
                   'leak_max_over_err_outer6': float(np.max((np.abs(leak) / err)[outer])),
                   'leak_rms_over_err_outer6': float(np.sqrt(np.mean((leak / err)[outer] ** 2))),
                   'monopole_term_max_abs_uK': float(np.max(np.abs(mono))),
                   'leak_per_bin_over_err': ' '.join(f"{z:+.3f}" for z in leak / err),
                   'stack_dir': d, 'selection_file': spath}
            rows.append(row)
            print(f"[leakage] {s} {name}-paired: N {row['n_stacked']}, stacked mean vR - catalogue mean "
                  f"{row['mean_vR_stacked_minus_catalogue_km_s']:+.2f} km/s, selection mean - catalogue mean "
                  f"{means['subset_mean'] - means['catalogue_mean']:+.2f} km/s; leak max {row['leak_max_abs_uK']:.2e} uK "
                  f"= {row['leak_max_over_err_all9']:.3f} sigma (all 9), {row['leak_max_over_err_outer6']:.3f} sigma "
                  f"(R0 >= 2.875'); stack vs offline {row['stack_vs_offline_catalogue_mean_max_rel']:.1e}", flush=True)
    keys = list(rows[0])
    note = ("# Mean-velocity leakage of the kSZ lensing-selection stacks (checks/ksz_lens_selection_leakage.py): "
            "leak = catalogue_mean - subset_mean profile (offline), over the stack's bootstrap errors.\n")
    text = note + ','.join(keys) + '\n' + ''.join(
        ','.join(f"{r[k]:.6g}" if isinstance(r[k], float) else str(r[k]) for k in keys) + '\n' for r in rows)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT + '.tmp', 'w') as f:
        f.write(text)
    os.replace(OUT + '.tmp', OUT)
    print(f"[leakage] wrote {OUT}")


if __name__ == '__main__':
    main()
