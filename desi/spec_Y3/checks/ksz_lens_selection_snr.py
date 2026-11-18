"""kSZ significance on the lensing-galaxy selections (one-off check, kept as the record behind docs/tsz_des_lens_results.md;
stacks of make_ksz_selection_stacks.py and the production stacks). A selected profile equal to the full one is an
error (the selection did not act, as in the stacks of job 61503858, whose wrapper was undone by a reload).

Per sample (LRG bin 1, BGS) and set (full, HSC, DES):
- counts: objects passing the point-source cut and the selection (n_ps_and_selection); after ThumbStack's outlier cut
  computed on that set (n_stacked: what the stack uses, as make_ksz_selection_stacks.py applies the selection before
  the cut); and outlier_order_differs, the objects on which that differs from the production mask restricted to the
  set (selection after the cut);
- sqrt(chi2) against zero over the nine bins, with the bootstrap and the velocity-shuffle covariance (Hartlap factor
  (n - p - 2)/(n - 1), n the samples);
- the template S/N: the full sample's profile t fitted to the set, a / sigma_a = t^T A x / (t^T A t)^1/2, and its
  expectation at the full sample's amplitude, (t^T A t)^1/2, with the bootstrap covariance. Both are biased high by
  the template's own noise (E[t^T A t] gains tr(A C_full), and Cov(x, t) ~ C_full for a nested set); the *_debiased
  columns subtract tr(A C_full), (t^T A x - b) / (t^T A t - b)^1/2 and (t^T A t - b)^1/2;
- the amplitude relative to the full sample with the two bootstrap covariances treated as independent (conservative
  for a positive amplitude); empty for the full sample itself.
Writes ksz_measurements/ACTxDESI/lens_selection_summary/ksz_lens_selection_snr.csv.

    python checks/ksz_lens_selection_snr.py    (from desi/spec_Y3/, rhliu_tSZ; about a minute on a login node)
"""
import os

import numpy as np
import pandas as pd
from scipy import optimize, special

K = '/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI/'
SETS = {'full': 'spec_Y3_DSigma_lensing/', 'hsc': 'spec_Y3_DSigma_lensing_hsclens/', 'des': 'spec_Y3_DSigma_lensing_deslens/'}
SAMPLES = {'LRG_z1': ('', 'DESIY3_LRG_z1'), 'BGS': ('CIGALE/', 'DESIY3_BGS')}
SEL = '/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/selections/data/full_no_src_with_cluster_mask/'
FILT = K + 'spec_Y3_DSigma_lensing/{sub}full_no_src_with_cluster_mask_zeroV/{cat}/DSigma_lensing_{kind}.txt'
N_BOOT_PRODUCTION = 10000   # the production stacks keep no bootstrap samples; ThumbStack's nSamples


def hartlap(n: int, p: int) -> float:
    return (n - p - 2.) / (n - 1.)


def outlier_keep(fm: np.ndarray, m: np.ndarray) -> np.ndarray:
    """ThumbStack.catalogMask's outlier cut (a 5 sigma PTE for the sample size) applied on top of mask m."""
    n = int(m.sum())
    cut = optimize.brentq(lambda s: n * special.erfc(s / np.sqrt(2.)) - special.erfc(5. / np.sqrt(2.)), 0., 100.)
    sig = np.std(fm[m], axis=0)
    return m & np.all(np.abs(fm) <= cut * sig, axis=1)


def n_samples(path: str) -> int:
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path}: the number of samples is needed for the Hartlap factor")
    with open(path) as f:
        return sum(1 for _ in f)


def main() -> None:
    cols = ['sample', 'set', 'n_ps_and_selection', 'n_stacked', 'outlier_order_differs', 'snr_chi2_boot',
            'snr_chi2_vshuffle', 'snr_template_boot', 'snr_template_vshuffle', 'snr_template_expected_boot',
            'snr_template_debiased_boot', 'snr_template_expected_debiased_boot', 'amp_vs_full', 'amp_err_indep',
            'n_boot', 'n_vshuffle']
    rows = []
    for s, (sub, cat) in SAMPLES.items():
        fm = pd.read_csv(FILT.format(sub=sub, cat=cat, kind='filtmap'), sep=r'\s+', header=None).values
        ps = np.abs(pd.read_csv(FILT.format(sub=sub, cat=cat, kind='filtmask'), sep=r'\s+', header=None).values[:, -1]) < 1
        prod = outlier_keep(fm, ps)
        base = {}
        for name, folder in SETS.items():
            d = K + folder + f'{sub}full_no_src_with_cluster_mask_zeroV/{cat}/'
            x = np.loadtxt(d + 'DSigma_lensing_ksz_uniformweight_measured.txt')[:, 1]
            cb = np.loadtxt(d + 'cov_DSigma_lensing_ksz_uniformweight_bootstrap.txt')
            nb = (N_BOOT_PRODUCTION if name == 'full'
                  else n_samples(d + 'DSigma_lensing_ksz_uniformweight_bootstrap_samples.txt'))
            vfile = d + 'cov_DSigma_lensing_ksz_uniformweight_vshuffle.txt'
            cv = np.loadtxt(vfile) if os.path.exists(vfile) else None
            nv = n_samples(d + 'DSigma_lensing_ksz_uniformweight_vshuffle_samples.txt') if cv is not None else None
            keep = np.ones_like(ps) if name == 'full' else np.load(SEL + f'{cat}/{name}-paired.npz')['keep'].astype(bool)
            stacked = outlier_keep(fm, ps & keep)
            if name == 'full':
                base = {'t': x, 'cb': cb}
            elif np.allclose(x, base['t'], rtol=1e-10, atol=0):
                raise ValueError(f"{s}/{name}: the profile equals the full sample's: the selection did not act")
            t = base['t']
            row = {'sample': s, 'set': name, 'n_ps_and_selection': int((ps & keep).sum()), 'n_stacked': int(stacked.sum()),
                   'outlier_order_differs': int(np.sum(stacked ^ (prod & keep))), 'n_boot': nb, 'n_vshuffle': nv}
            for key, C, ns in (('boot', cb, nb), ('vshuffle', cv, nv)):
                if C is None:
                    continue
                A = hartlap(ns, len(x)) * np.linalg.inv(C)
                row[f'snr_chi2_{key}'] = float(np.sqrt(x @ A @ x))
                row[f'snr_template_{key}'] = float(t @ A @ x / np.sqrt(t @ A @ t))
                if key == 'boot':
                    row['snr_template_expected_boot'] = float(np.sqrt(t @ A @ t))
                    if name != 'full':
                        b = float(np.trace(A @ base['cb']))
                        row['snr_template_debiased_boot'] = float((t @ A @ x - b) / np.sqrt(t @ A @ t - b))
                        row['snr_template_expected_debiased_boot'] = float(np.sqrt(t @ A @ t - b))
            if name != 'full':
                Ab = np.linalg.inv(base['cb'])
                den = t @ Ab @ t
                amp = float(t @ Ab @ x / den)
                g1 = Ab @ t / den
                g0 = (Ab @ x - 2 * amp * Ab @ t) / den
                row.update(amp_vs_full=amp, amp_err_indep=float(np.sqrt(g0 @ base['cb'] @ g0 + g1 @ cb @ g1)))
            rows.append(row)
    fmt = lambda v: '' if v is None or (isinstance(v, float) and not np.isfinite(v)) else (f'{v:.3f}' if isinstance(v, float) else str(v))
    text = ','.join(cols) + '\n' + ''.join(','.join(fmt(r.get(c)) for c in cols) + '\n' for r in rows)
    path = K + 'lens_selection_summary/ksz_lens_selection_snr.csv'
    with open(path + '.tmp', 'w') as f:
        f.write(text)
    os.replace(path + '.tmp', path)
    print(text, end='')


if __name__ == '__main__':
    main()
