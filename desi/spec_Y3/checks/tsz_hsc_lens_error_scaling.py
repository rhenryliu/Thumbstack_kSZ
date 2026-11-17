"""Error scaling of the tSZ stack on the HSC lensing galaxies against the full Phase 1 sample (one-off check, kept as
the record behind docs/tsz_hsc_lens_results.md, "Checks"; stacks of jobs 61449266 and 61108180).

Per sample and map, the mean over the six bins at R0 >= 2.875' of err_hsc / (err_full * sqrt(N_full / N_hsc)), for
the data-minus-random measurement with the jackknife and with the bootstrap covariance, and for the random-position
stack alone with the bootstrap (pure map noise at the positions); and the mean jackknife over bootstrap error ratio of
the measurement, subsample and full sample. A ratio near 1 means the subsample's errors scale as sqrt(N) (the map is
not deeper over HSC). Reads only the stack outputs; runs in seconds on a login node:

    python checks/tsz_hsc_lens_error_scaling.py    (from desi/spec_Y3/, rhliu_tSZ)

Writes $TSZ/hsc_lens/figures/error_scaling.csv (temp-then-replace).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import tsz_stack  # noqa: E402

TSZ = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI'
SAMPLES = {'LRG_z1': 'random-s1', 'LRG_z2': 'random-s1', 'LRG_z3': 'random-s1', 'LRG_z4': 'random-s1',
           'BGS': 'random-lenshsc-s1'}
MAPS = ['nilc-fid', 'nilc-cib_b1.6_T24.0', 'sf-actplanck-night-f090-srcfree-coadd',
        'sf-actplanck-night-f150-srcfree-coadd', 'sf-actplanck-night-f220-srcfree-coadd']
R_MIN = 2.875


def load(path: str) -> dict:
    with np.load(path) as f:
        d = {k: f[k] for k in f.files}
    d['tags'] = [str(t) for t in d['map_tags']]
    return d


def errors(d: dict, k: int, key: str, outer: np.ndarray) -> np.ndarray:
    n = d['profile'].shape[1]
    return np.sqrt(np.diag(d[key])[k * n:(k + 1) * n])[outer]


def main() -> None:
    lines = ['sample,map,n_data_hsc,n_data_full,jk_ratio,boot_ratio,random_boot_ratio,jk_over_boot_hsc,jk_over_boot_full']
    for s, rpos in SAMPLES.items():
        cat = f'DESIY3_{s}'
        hs, fs = f'{TSZ}/stacks/hsc_lens_{s}_DSigma_lensing/{cat}_', f'{TSZ}/stacks/phase1_{s}_DSigma_lensing/{cat}_'
        h, f = load(f'{hs}data-minus-{rpos}_hsc-paired_none.npz'), load(f'{fs}data-minus-random-s1_none.npz')
        hd, fd = load(f'{hs}data_hsc-paired_none.npz'), load(f'{fs}data_none.npz')
        hr, fr = load(f'{hs}{rpos}_hsc-paired_none.npz'), load(f'{fs}random-s1_none.npz')
        outer = h['RApArcmin'] >= R_MIN
        for t in MAPS:
            k, kf = h['tags'].index(t), f['tags'].index(t)
            scale = np.sqrt(fd['counts'][kf] / hd['counts'][k])
            jk = np.mean(errors(h, k, 'cov_jk', outer) / (errors(f, kf, 'cov_jk', outer) * scale))
            bo = np.mean(errors(h, k, 'cov_boot', outer) / (errors(f, kf, 'cov_boot', outer) * scale))
            rscale = np.sqrt(fr['counts'][kf] / hr['counts'][k])
            rb = np.mean(errors(hr, k, 'cov_boot', outer) / (errors(fr, kf, 'cov_boot', outer) * rscale))
            lines.append(f"{s},{t},{int(hd['counts'][k])},{int(fd['counts'][kf])},{jk:.4f},{bo:.4f},{rb:.4f},"
                         f"{np.mean(h['err_ratio_jk_boot'][k][outer]):.4f},{np.mean(f['err_ratio_jk_boot'][kf][outer]):.4f}")
    out = f'{TSZ}/hsc_lens/figures/error_scaling.csv'
    tsz_stack.save_text_atomic(out, TSZ, '\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print(f'wrote {out}')


if __name__ == '__main__':
    main()
