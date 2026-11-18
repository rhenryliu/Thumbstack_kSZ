# tSZ and kSZ on the DES lensing galaxies: results

*2026-11-17. The v2 filter (`DSigma_lensing`) tSZ and kSZ stacks on exactly the galaxies that a DES Y3 lensing
measurement of DESI LRG bin 1 and BGS uses, with the HSC set of `docs/tsz_hsc_lens_results.md` and the full
sample for comparison. Only the DES pair tables exist (no DES ΔΣ). Unweighted. Every number traces to a file under
"Where the numbers are". tSZ profiles are data minus random with jackknife errors (100 patches inside DES); kSZ
profiles are the production velocity-weighted estimator with bootstrap errors (as the kSZ paper). Interpretations
are marked as such.*

## Summary

1. **The DES set** is the stacked set with at least one DES Y3 source pair in the conservative source bins of
   Heydenreich et al. (2025, Table 2): DES bin 4 behind LRG bin 1, bins 3–4 behind BGS. It has **80,879** LRG bin 1
   and **281,899** BGS objects (18.5% and 17.3% of the samples), about twice the HSC set (39,133 and 144,163).
   Adding the less conservative bins changes it by at most 0.25%.
2. **tSZ on the DES set** (fiducial y map, the full sample's profile fitted over R0 ≥ 2.9′; expected at the full
   sample's amplitude in brackets): **4.1σ (5.0)** for LRG bin 1 and **3.6σ (4.4)** for BGS; amplitude relative to
   the full sample 0.76 ± 0.22 and 0.91 ± 0.25. On the β = 1.6, 24 K map 4.4σ (5.6) and 4.0σ (4.5).
3. **kSZ on the DES set** (all nine bins, bootstrap): √χ² **5.3σ** for LRG bin 1 and **5.6σ** for BGS; the template
   S/N 4.5σ (expected 3.9) and 4.1σ (3.0), amplitudes 1.13 ± 0.29 and 1.39 ± 0.41. On the HSC set the kSZ is 2.2σ
   (3.0) and 2.0σ (2.4) by the template, √χ² 3.2σ and 2.9σ. The template S/N and its expectation are both biased
   high by the template's own noise (see the table note); corrected, the DES kSZ is 4.4σ (3.7) and 4.0σ (2.8) and
   the HSC kSZ 2.0σ (2.9) and 1.7σ (2.2).
4. **So on DES both probes are measured at about 4–5σ per sample**, where on HSC the kSZ was 2–3σ. The DES kSZ
   amplitudes are above 1 by 0.5σ and 1σ: my reading, a fluctuation in the favourable direction; the expected
   S/N corrected for the template's noise (3.7σ and 2.8σ) is the number to plan with.
5. **All 56 random-position nulls of the DES tSZ stacks pass** (none with PTE < 0.01, all 28 maps).

| Template S/N, measured (expected) | Full | HSC set | DES set |
|---|---|---|---|
| tSZ, LRG bin 1 | 11.5 | 4.2 (3.8) | 4.1 (5.0) |
| tSZ, BGS | 9.7 | 2.8 (3.2) | 3.6 (4.4) |
| kSZ, LRG bin 1 | 10.0 | 2.2 (3.0) | 4.5 (3.9) |
| kSZ, BGS | 8.0 | 2.0 (2.4) | 4.1 (3.0) |

The full-sample entries are the profile against itself, i.e. √χ² (tSZ: jackknife over R0 ≥ 2.9′; kSZ: bootstrap,
all bins, which reproduces the quoted 10.04σ and 8.04σ). The subset entries use the full sample's measured profile
t as the template, so t^T A t, in both the S/N and its expectation, gains the template's noise tr(A C_full): for
the kSZ that raises the expectations by 4–8% and the measured values by 3–13% (the corrected columns of
`ksz_lens_selection_snr.csv`); the tSZ entries carry the same kind of bias and were not corrected. Comparisons of
measured against expected are hardly affected.

## Method

- **DES pair tables** (DESIxHSC-Lensing branch `des-lensing`, `docs/des_pairs.md`): dsigma precompute of the lens
  and random files of lensing v2 / v2.1 against the DES Y3 metacal sources, with the HSC precompute's radial bins,
  cosmology and lens-source cut, one table per DES bin; checked against a brute-force pair count (0 rows differ).
- **Selection** `des-paired` (`tsz_selections.py`, kind `lensing`, with the source bins given explicitly):
  verified after ThumbStack's point-source cut against the stacked-set count from the same tables by another route
  (TARGETID for LRG, position for BGS): exact (80,879; 281,899).
- **Randoms, same rule.** LRG bin 1: the Phase 1 random-s1 positions, flagged by the DES random tables (81,579
  stacked). BGS: new randoms, as for HSC, drawn (281,899, seed 1, `random-lensdes-s1`) from the lensing's own BGS
  random set with DES bin 3–4 pairs (1,786,426 rows; no lensing product exists to check that count, so its status
  is "unchecked"), filtered on the 28 maps; all have pairs.
- **tSZ stacks** `stack_des_lens_{LRG_z1,BGS}.yaml` (the Phase 1 configs with only `des-paired`), the Phase 1
  summary and `tsz_hsc_lens_figures.py` (now with `tag`, `label`, `survey` options), as for HSC.
- **kSZ stacks** `make_ksz_selection_stacks.py`: the production driver `make_stacks_yaml.py`, run unchanged on the
  production per-object filtering (read only), with ThumbStack's `catalogMask` wrapped by an import hook so that every
  mask (profile, bootstrap, velocity shuffles) requires the selection, before the outlier cut. Configs
  `ksz_{des,hsc}_lens_{LRG_z1,BGS}.yaml`: `zeroV`, the unweighted estimator, 10,000 bootstraps, 200 velocity
  shuffles (production 1,000). The selection is applied before ThumbStack's outlier cut, as for a stack of the
  subset alone; the cut removes no object in any of the four sets, so the order makes no difference
  (`ksz_lens_selection_snr.csv`, `outlier_order_differs` = 0). Checks: the same driver without a selection reproduces
  the production LRG bin 1 profile byte for byte (now also compared by the launcher); every run logs the objects its
  first mask keeps (before the outlier cut), equal to the selection counts above.
- **A first kSZ run had no selection** (job 61503858): the driver's `from universe import *` re-imports the real
  `reload`, and its `reload(thumbstack)` dropped the wrapper. Its outputs were moved to the scratch trash and the
  stacks rerun with the import hook (job 61505638); a regression test covers the case, and the significance script
  now fails if a selected profile equals the full one.

## Profiles and other numbers

- tSZ, DES set (`des_lens/figures/profiles`): for LRG bin 1 the fiducial y map matches the full sample at 2.9–3.5′
  and sits lower at 2.25′ and beyond 4′ (the 0.76 amplitude); BGS tracks the full sample within the errors.
- Route S level 1 y over the fiducial y map (night, tapered 1.6′ maps; errors at fixed β): DES 1.24 ± 0.29 (LRG
  bin 1) and 0.31 ± 0.37 (BGS); HSC 1.60 ± 0.34 and 0.14 ± 0.33; full sample 1.13 ± 0.11 and 0.77 ± 0.15. The
  BGS deficit of the subsets is seen on both surveys (1.1σ and 1.7σ on its own).
- √χ² of the tSZ (as Phase 1 quotes it; biased high at this S/N): 4.4σ and 4.0σ (fiducial), 4.8σ and 4.5σ (24 K).
- kSZ with the velocity-shuffle covariance instead of the bootstrap: √χ² 5.8σ and 5.6σ (DES), 3.3σ and 2.7σ (HSC).

## What is not established

- **A DES ΔΣ**, hence any DES f_gas or tSZ/lensing ratio: only pair tables exist. Before one, the tomographic
  assignment of the DES catalogue (`docs/des_pairs.md`, "Open") must be settled.
- **Whether the DES kSZ amplitudes above 1 and the BGS route S deficit** are more than fluctuations.
- **The kSZ errors are bootstrap only** (the production convention); no jackknife inside DES for the kSZ.
- **DES ∪ HSC**, deferred by the user.

## Where the numbers are

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`, `$KSZ` =
`/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI/`.

- DES pair tables and their records: `/pscratch/sd/r/rhliu/projects/Weak_lensing/des/precomputed/spec_Y3_desy3/`
  (`records/selection_sensitivity.json` for the set sizes and the bin-choice sensitivity)
- Selections: `$TSZ/selections/{data,random-s1,random-lensdes-s1}/full_no_src_with_cluster_mask/{cat}/des-paired.npz`;
  BGS random source `$TSZ/catalogues/source/lensdes/`, drawn randoms `$TSZ/catalogues/random-lensdes-s1/`
- tSZ: stacks `$TSZ/stacks/des_lens_{LRG_z1,BGS}_DSigma_lensing/`; overview and figures `$TSZ/des_lens/figures/`
  (`des_lens_overview.csv`: counts, template S/N, amplitudes, nulls); Phase 1 tables `$TSZ/des_lens/summary/`
  (`nulls`, `significance`, `route_s_amplitude`); figure copies in the main checkout,
  `desi/figures/2026-11/11-17/tsz_des_lens_*` (git-ignored)
- kSZ: stacks `$KSZ/spec_Y3_DSigma_lensing_{deslens,hsclens}/[CIGALE/]full_no_src_with_cluster_mask_zeroV/{cat}/`;
  the reproduction check `$KSZ/spec_Y3_DSigma_lensing_selcheck/`; significance table
  `$KSZ/lens_selection_summary/ksz_lens_selection_snr.csv` from `desi/spec_Y3/checks/ksz_lens_selection_snr.py`
- HSC tSZ numbers: `$TSZ/hsc_lens/figures/hsc_lens_overview.csv` (2026-11-16)
- Jobs (interactive, account `desi`): 61502167 (DES pair tables), 61502589 (DES tSZ, 29 min), 61503858 (kSZ, no
  selection applied: discarded), 61505638 (kSZ, 20 min); logs in `/pscratch/sd/r/rhliu/logs/`
  (`des_pairs_*_61502167`, `tsz_des_lens_*_61502589`, `ksz_lens_sel_*_61505638`)
