"""
tsz_hsc_lens_figures.py
Diagnostic figures and an overview table of the tSZ stack on the HSC lensing galaxies (the
hsc-paired selection, stack_hsc_lens_{sample}.yaml) against the full sample of Phase 1
(stack_phase1_{sample}.yaml), from the tsz_stack outputs. docs/STATUS.md, "Next", item 6.

The measurement is data minus random, with jackknife errors (Hartlap factor where a covariance is
inverted). The HSC subsample's patches lie inside HSC; the full sample's are those of Phase 1.

Overview table (hsc_lens_overview.csv / .md), per sample and map: stacked counts (data, random) of
the subsample and of the full sample; S/N over R0 >= r_min for both, as sqrt(chi2) against zero (as
Phase 1 quotes it; at low S/N it is biased high by the noise, E[chi2] = S/N^2 + dof) and its scaling
expectation S/N_full x sqrt(N_hsc / N_full); the template S/N of the subsample, the amplitude of the
full sample's profile fitted to it, a / sigma_a with a = t^T A x / t^T A t, sigma_a = (t^T A t)^-1/2,
A = h C^-1 (C the subsample's jackknife covariance, h the Hartlap factor, t the full sample's
profile, whose own noise is ignored), and its expectation for amplitude 1, (t^T A t)^1/2 (both biased high
by the template's noise, by tr(A C_full) in t^T A t: about 5% for the kSZ on these sets, see
checks/ksz_lens_selection_snr.py; not biased by the subset's own noise as sqrt(chi2) is); the amplitude of the subsample relative to the full sample over
R0 >= r_min, s = x_f^T A x_h / x_f^T A x_f (A = C_ff^-1, tsz_compare.amplitude_ratio), with the
two stacks treated as independent (the subsample is part of the full sample and shares its map
noise, so the true error of s is smaller: the error given is conservative); the random-position
null (chi2 / PTE over all bins) of the subsample.

Figures (PNG + PDF): sky (positions of the subsample, coloured by k-means patch recomputed on the
objects nilc-fid keeps with the stack's settings, an illustration of the jackknife patches, over the
full sample; random positions of the subsample), profiles (full and subsample data minus random),
ratio (subsample over full per bin, independent errors), snr (template S/N per sample and map, with
its expectation for the full sample's amplitude), nulls (the
subsample's random-position stacks in units of their errors), errors (jackknife over bootstrap
error per bin of the subsample's measurement).

Config keys tag, label and survey (defaults hsc, hsc-paired, HSC) name the subsample in the column names
(n_data_{tag}, ...), the table stem ({tag}_lens_overview), the figure labels and the note, so the same script
serves another lensing survey (e.g. DES: des, des-paired, DES); each sample's subsample stack config is
samples.{name}.sub (or .hsc).

Run from desi/spec_Y3/ in rhliu_tSZ after the stacks:
    python tsz_hsc_lens_figures.py -p configs/tsz/hsc_lens_figures.yaml
"""
import argparse
import os
import sys
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tsz_compare  # noqa: E402
import tsz_stack  # noqa: E402
from tsz_maps import check_inside  # noqa: E402
from tsz_phase1_summary import Sample  # noqa: E402
from tsz_pilot_summary import save_figure, write_table  # noqa: E402


def block(st: Dict, k: int, key: str = 'cov_jk') -> np.ndarray:
    """Covariance block of map k (nRAp x nRAp)."""
    n = st['profile'].shape[1]
    return st[key][k * n:(k + 1) * n, k * n:(k + 1) * n]


def err(st: Dict, k: int, key: str = 'cov_jk') -> np.ndarray:
    """Per-bin error of map k."""
    return np.sqrt(np.diag(block(st, k, key)))


def snr_outer(st: Dict, k: int, outer: np.ndarray) -> float:
    """sqrt(chi2) against zero over the outer bins (jackknife, Hartlap)."""
    C = block(st, k)[np.ix_(outer, outer)]
    return tsz_stack.significance(st['profile'][k][outer], C, st['meta'].get('n_patch'))['snr_total']


def template_snr(t: np.ndarray, x: np.ndarray, C: np.ndarray, n_samples: int) -> Tuple[float, float]:
    """(a / sigma_a, expectation for a = 1) of the template amplitude fit (module docstring)."""
    A = tsz_stack.hartlap(n_samples, len(t)) * np.linalg.inv(C)
    F = t @ A @ t
    return float(t @ A @ x / np.sqrt(F)), float(np.sqrt(F))


def positions(s: Sample, pos: str, ref: str = 'nilc-fid') -> Tuple[np.ndarray, np.ndarray]:
    """RA, Dec [deg] of the objects one map keeps at these positions (selection and point-source cut;
    the configs' mvir and z ranges keep everything and their outlier label is 'none')."""
    tags = [m['tag'] for m in s.cfg['maps']]
    fl = tsz_stack.load_filtering(s.res['inputs'][(s.cat, pos)][tags.index(ref)])
    path = s.res['catalogues'][(s.cat, pos)] or fl['meta'].get('catalogue_file')
    cat = tsz_stack.read_catalogue(path, s.cfg['data'].get('catalogue_columns'))
    keep = None
    if s.sel is not None:
        keep = tsz_stack.load_selection(s.res['selection_files'][(s.cat, pos, s.sel)], len(cat['ra']), fl['meta'])[0]
    sel = s.cfg.get('selection', {})
    m = tsz_stack.map_masks(fl['filtmask'][:, -1][None].astype(float), fl['filtmap'][None], 'none', 'per_map',
                            drop_nonfinite=bool(sel.get('drop_nonfinite', True)), keep=keep)[0]
    return cat['ra'][m], cat['dec'][m]


def wrap(ra: np.ndarray) -> np.ndarray:
    return np.where(ra > 300., ra - 360., ra)


def run(cfg: Dict, base: str) -> str:
    root = cfg['output']['root']
    out_dir = tsz_stack._fmt(cfg['out_dir'], tsz_root=cfg['tsz_root'])
    check_inside(out_dir, root)
    rmin = float(cfg.get('r_min', 2.875))
    maps, pmaps = cfg['maps'], cfg['profile_maps']
    tag, label, survey = cfg.get('tag', 'hsc'), cfg.get('label', 'hsc-paired'), cfg.get('survey', 'HSC')
    S: Dict[str, Dict[str, Sample]] = {}
    for name, spec in cfg['samples'].items():
        h, f = Sample(name, {'stack': spec.get('sub') or spec['hsc']}, base), Sample(name, {'stack': spec['full']}, base)
        if not (h.ok and f.ok and h.rand is not None):
            print(f"[hsc_lens] {name}: outputs missing, skipped")
            continue
        S[name] = {'hsc': h, 'full': f}
    names = list(S)
    rows: List[Dict] = []
    for name in names:
        h, f = S[name]['hsc'], S[name]['full']
        if not np.allclose(h.radii, f.radii):
            raise ValueError(f"[hsc_lens] {name}: the two stacks have different radii")
        outer = h.radii >= rmin
        for t in maps:
            kh, kf = h.meas['tags'].index(t), f.meas['tags'].index(t)
            nh, nf = int(h.data['counts'][kh]), int(f.data['counts'][kf])
            snr_h, snr_f = snr_outer(h.meas, kh, outer), snr_outer(f.meas, kf, outer)
            Cj = np.zeros((2 * outer.sum(),) * 2)
            n = int(outer.sum())
            Cj[:n, :n] = block(f.meas, kf)[np.ix_(outer, outer)]
            Cj[n:, n:] = block(h.meas, kh)[np.ix_(outer, outer)]
            s, es = tsz_compare.amplitude_ratio(f.meas['profile'][kf][outer], h.meas['profile'][kh][outer], Cj)
            ts_, te_ = template_snr(f.meas['profile'][kf][outer], h.meas['profile'][kh][outer],
                                    block(h.meas, kh)[np.ix_(outer, outer)], h.meas['meta'].get('n_patch'))
            rows.append({'sample': name, 'map': t, f'n_data_{tag}': nh, f'n_random_{tag}': int(h.rand['counts'][kh]),
                         'n_data_full': nf, 'frac': nh / nf, f'n_patch_{tag}': h.meas['meta'].get('n_patch'),
                         f'snr_{tag}': snr_h, 'snr_full': snr_f, 'snr_expected': snr_f * np.sqrt(nh / nf),
                         f'snr_template_{tag}': ts_, 'snr_template_expected': te_,
                         f'amp_{tag}_over_full': s, 'amp_err_indep': es,
                         f'null_chi2_{tag}': float(h.rand['chi2_jk'][kh]), f'null_pte_{tag}': float(h.rand['pte_jk'][kh])})
    write_table(rows, os.path.join(out_dir, f'{tag}_lens_overview'), root,
                note=f"tSZ on the {survey} lensing galaxies against the full sample: data minus random, jackknife; S/N over "
                     f"R0 >= {rmin:g}' (Hartlap): snr_* = sqrt(chi2) against zero (biased high at low S/N), "
                     f"snr_expected = snr_full sqrt(n_data_{tag} / n_data_full); snr_template_{tag} = amplitude of the full "
                     f"sample's profile fitted to the subsample over its error, snr_template_expected = the same for "
                     f"amplitude 1 (both a few per cent high from the template's own noise); "
                     f"amp_{tag}_over_full over R0 >= {rmin:g}' with the two stacks treated as independent (conservative "
                     f"error); null over all bins of the subsample's random stack.")
    ns = len(names)
    if not ns:
        return out_dir
    # sky
    fig, axes = plt.subplots(ns, 1, figsize=(11, 2.6 * ns), squeeze=False)
    for j, name in enumerate(names):
        h, f = S[name]['hsc'], S[name]['full']
        ax = axes[j, 0]
        fra, fdec = positions(f, f.data_pos)
        sub = np.random.default_rng(0).choice(fra.size, size=min(int(cfg.get('sky_subsample', 100000)), fra.size),
                                              replace=False)
        ax.scatter(wrap(fra[sub]), fdec[sub], s=0.1, c='0.8', rasterized=True, label='full sample (subsample)')
        rra, rdec = positions(h, h.rand_pos)
        ax.scatter(wrap(rra), rdec, s=0.1, c='k', alpha=0.3, rasterized=True, label=f'{h.rand_pos} ({label})')
        hra, hdec = positions(h, h.data_pos)
        jk = h.cfg['errors']['jackknife']
        lab, _ = tsz_stack.kmeans_patches(hra, hdec, int(jk['n_patch']), seed=int(jk.get('seed', 0)),
                                          n_iter=int(jk.get('n_iter', 50)), n_sample=int(jk.get('n_sample', 200000)))
        ax.scatter(wrap(hra), hdec, s=0.2, c=lab, cmap='tab20', rasterized=True)
        ax.set_title(f"{name}: {label} data ({hra.size}, coloured by jackknife patch) and random positions "
                     f"({rra.size})", fontsize=8)
        ax.set_ylabel('Dec [deg]')
        ax.invert_xaxis()
    axes[-1, 0].set_xlabel('RA [deg] (RA > 300 shown as RA - 360)')
    axes[0, 0].legend(fontsize=6, markerscale=20, loc='upper right')
    save_figure(fig, os.path.join(out_dir, 'sky'), root)
    # profiles and ratios
    fig, axes = plt.subplots(len(pmaps), ns, figsize=(3.6 * ns, 3. * len(pmaps)), squeeze=False)
    fig2, axes2 = plt.subplots(1, ns, figsize=(3.6 * ns, 3.), squeeze=False)
    for j, name in enumerate(names):
        h, f = S[name]['hsc'], S[name]['full']
        r = h.radii
        for i, t in enumerate(pmaps):
            kh, kf = h.meas['tags'].index(t), f.meas['tags'].index(t)
            row = next(x for x in rows if x['sample'] == name and x['map'] == t)
            ax = axes[i, j]
            ax.errorbar(r, f.meas['profile'][kf] * 1e8, err(f.meas, kf) * 1e8, fmt='o-', ms=3, label=f"full, S/N {row['snr_full']:.1f}")
            ax.errorbar(r * 1.02, h.meas['profile'][kh] * 1e8, err(h.meas, kh) * 1e8, fmt='s-', ms=3,
                        label=f"{label}, S/N {row[f'snr_{tag}']:.1f} (exp. {row['snr_expected']:.1f})")
            ax.axhline(0, c='k', lw=0.5)
            ax.set_title(f"{name}: {t}", fontsize=8)
            ax.legend(fontsize=6)
            if j == 0:
                ax.set_ylabel(r'$\langle\Delta y\rangle$ [$10^{-8}$], data $-$ random')
            ax.set_xlabel(r'$R_0$ [arcmin]')
            x_f, x_h = f.meas['profile'][kf], h.meas['profile'][kh]
            e = np.sqrt(err(h.meas, kh)**2 + (x_h / x_f)**2 * err(f.meas, kf)**2) / np.abs(x_f)
            axes2[0, j].errorbar(r * (1 + 0.02 * i), x_h / x_f, e, fmt='o', ms=3,
                                 label=f"{t}: s = {row[f'amp_{tag}_over_full']:.2f} $\\pm$ {row['amp_err_indep']:.2f}")
        axes2[0, j].axhline(1, c='k', lw=0.5)
        axes2[0, j].axvline(rmin - 0.3, c='0.6', ls=':', lw=0.8)
        axes2[0, j].set_ylim(-1, 3)
        axes2[0, j].set_title(f"{name}: {label} / full (data $-$ random)", fontsize=8)
        axes2[0, j].set_xlabel(r'$R_0$ [arcmin]')
        axes2[0, j].legend(fontsize=6)
    fig.tight_layout()
    fig2.tight_layout()
    save_figure(fig, os.path.join(out_dir, 'profiles'), root)
    save_figure(fig2, os.path.join(out_dir, 'ratio'), root)
    # S/N
    fig, ax = plt.subplots(figsize=(1.6 * ns * len(maps) / 3 + 3, 3.5))
    w = 0.8 / len(maps)
    for i, t in enumerate(maps):
        rs = [next(x for x in rows if x['sample'] == n_ and x['map'] == t) for n_ in names]
        xs = np.arange(ns) + (i - (len(maps) - 1) / 2) * w
        ax.bar(xs, [x[f'snr_template_{tag}'] for x in rs], w * 0.9, label=t)
        ax.plot(xs, [x['snr_template_expected'] for x in rs], 'k_', ms=10, mew=2)
    ax.plot([], [], 'k_', ms=10, mew=2, label='expected for the full sample\'s amplitude')
    ax.axhline(0, c='k', lw=0.5)
    ax.set_xticks(np.arange(ns))
    ax.set_xticklabels(names)
    ax.set_ylabel(f"template S/N, {label}, R0 >= {rmin:g}'")
    ax.legend(fontsize=6)
    save_figure(fig, os.path.join(out_dir, 'snr'), root)
    # nulls and error ratios
    fig, axes = plt.subplots(2, ns, figsize=(3.6 * ns, 6.), squeeze=False)
    for j, name in enumerate(names):
        h = S[name]['hsc']
        for t in maps:
            k = h.rand['tags'].index(t)
            row = next(x for x in rows if x['sample'] == name and x['map'] == t)
            axes[0, j].plot(h.radii, h.rand['profile'][k] / err(h.rand, k), 'o-', ms=2, lw=0.8,
                            label=f"{t} (PTE {row[f'null_pte_{tag}']:.2g})")
            axes[1, j].plot(h.radii, h.meas['err_ratio_jk_boot'][h.meas['tags'].index(t)], 'o-', ms=2, lw=0.8, label=t)
        axes[0, j].axhline(0, c='k', lw=0.5)
        axes[0, j].set_title(f"{name}: {label} random stack / jk error", fontsize=8)
        axes[1, j].axhline(1, c='k', lw=0.5)
        axes[1, j].set_title(f"{name}: jk / bootstrap error, data $-$ random", fontsize=8)
        axes[1, j].set_xlabel(r'$R_0$ [arcmin]')
        axes[0, j].legend(fontsize=5)
    axes[1, 0].legend(fontsize=5)
    fig.tight_layout()
    save_figure(fig, os.path.join(out_dir, 'nulls_errors'), root)
    print(f"[hsc_lens] wrote {out_dir}")
    return out_dir


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description='Figures of the tSZ stack on the HSC lensing galaxies')
    ap.add_argument('-p', '--config', required=True)
    args = ap.parse_args(argv)
    with open(args.config) as f:
        run(yaml.safe_load(f), base=os.getcwd())


if __name__ == '__main__':
    main()
