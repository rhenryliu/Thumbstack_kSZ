# tSZ on the HSC lensing galaxies: results

*2026-11-16. "Next", item 6 of `docs/STATUS.md`: the v2 filter (option C, `DSigma_lensing`) tSZ stack on exactly
the galaxies of the HSC weak-lensing measurement (DESIxHSC-Lensing lensing v2.1, the stacked set), for the five
fiducial samples on the 28 maps of Phase 1. Unweighted (the lensing's lens weights are a possible later variant).
Every number traces to a file under "Where the numbers are". Unless stated, a profile is **data minus random** with
jackknife errors (100 patches inside HSC). Interpretations are marked as such. No ratio with the kSZ or the lensing
has been formed.*

## Summary

1. **The selection reproduces the lensing exactly.** After ThumbStack's point-source cut the subsample has
   39,133 / 58,441 / 46,920 / 19,636 objects (LRG bins 1–4) and 144,163 (BGS), equal to the `SM_NLP` header of
   each lensing v2.1 product: 8.7–9.0% of the Phase 1 samples.
2. **tSZ is detected at more than 3σ in the HSC subsample of three of the five samples (LRG bins 1, 3 and 4) on
   at least one y map; BGS (2.8σ) and LRG bin 2 (2.9σ) are marginal.** Fitting the full sample's profile to the subsample
   (R0 ≥ 2.9′, the template S/N below) gives 4.2, 1.6, 3.6, 3.4 and 2.8σ on the fiducial y map for LRG bins 1–4
   and BGS, against 3.8, 4.0, 2.8, 1.9 and 3.2σ expected at the full sample's amplitude; on the β = 1.6, 24 K
   deprojected map 4.5, 2.9, 4.3, 4.4 and 1.6σ. Over the five samples (indicative: they are treated as
   independent, although they share the map) that is 6.6σ on the fiducial map against 7.3σ expected, and 7.7σ
   against 8.4σ on the 24 K map.
3. **The errors scale as √N.** Relative to the full sample's errors scaled by √(N_full/N_hsc), the subsample's are
   0.85–1.16 (jackknife) and 0.95–1.01 (bootstrap) in the outer bins, over the five samples and the five maps of
   the overview: the map is not deeper over HSC, and the jackknife with patches inside HSC agrees with the
   bootstrap to the same degree as in Phase 1 (jackknife over bootstrap 0.97–1.16 against 0.97–1.27).
4. **The subsample's amplitude matches the full sample's within the errors**, except LRG bin 2: relative to the
   full sample over R0 ≥ 2.9′ on the fiducial y map, 1.03 ± 0.27, 0.34 ± 0.27, 1.19 ± 0.42, 1.63 ± 0.60 and
   0.67 ± 0.34 (conservative errors, see "Method"). LRG bin 2 is 2.4σ low on this map and 2.3σ low on the 24 K map
   (0.48 ± 0.23).
5. **Compared with the kSZ** (an indication, not a measurement): the √N scaling that motivated not stacking the
   kSZ on this set gives about 3σ for the kSZ of LRG bin 1 (10.04σ × √0.0896, from the S/N quoted in the
   DESIxHSC-Lensing plan, see "Where the numbers are"); the tSZ template S/N expected on the fiducial y map is
   3.8σ. So per sample the tSZ is better by a modest factor, not a large one.

## Method

- **Selection** (`tsz_selections.py`, kind `lensing`, selection `hsc-paired`): an object is in the set if it has at
  least one HSC source pair (`sum 1` > 0) in any radial bin of any HSC source bin the lensing combines for the
  sample (`hsc.z_bins` of the v2.1 configs: [2,3,4], [3,4], [4], [4] for LRG bins 1–4, [2,3,4] for BGS), read from
  the lensing's precompute tables (`hsc/precomputed/spec_Y3_v2/`, which v2.1 reads) and matched to the tSZ
  catalogue by position (every catalogue row matched exactly once per table; largest separation 4e-10″ against a
  0.01″ tolerance). The stacker applies ThumbStack's point-source cut, which the lensing's stacked set also
  applies; the selection's verification applies it from the nilc-fid filtering and compares with `SM_NLP`, and a
  mismatch stops the run.
- **Randoms, same rule.** The LRG random-s1 positions of Phase 1 are rows of the lensing's random files, so the
  random precompute tables flag them: 37,242 / 57,189 / 45,541 / 18,703 positions stacked. The BGS random-s1
  positions are not (they come from the general BGS randoms, decision S10), so, as the user chose on 2026-11-16,
  BGS uses **new randoms**: the lensing's own BGS random set with pairs (rows of `desi_BGS_ran_0_bin0.fits` in the
  stacked-set random list with HSC pairs: 870,754 rows, equal to `SM_NRP`; `make_tsz_lensing_random_source.py`),
  from which 144,163 positions (as many as the BGS data stacked) were drawn with seed 1 (`random-lenshsc-s1`) and
  filtered on the 28 maps; all 144,163 have pairs and pass the point-source cut.
- **Stacks**: `stack_hsc_lens_{sample}.yaml` are the Phase 1 stack configs with only `selection.extra:
  [hsc-paired]`, so the 100 k-means jackknife patches are fitted on the subsample and lie inside HSC (the randoms
  reuse the data's centres). The Phase 1 summary (`tsz_phase1_summary.py`, option `phase1.selection`) gives the
  standard tables for the subsample.
- **Comparison with the full sample** (`tsz_hsc_lens_figures.py`): the amplitude s of the subsample relative to
  the full sample, s = x_f^T A x_h / x_f^T A x_f (A = C_ff^-1) over R0 ≥ 2.9′, with the two stacks treated as
  independent; the subsample is part of the full sample and shares its map noise, so the true error is smaller
  and the quoted one conservative. The template S/N is the amplitude of the full sample's profile fitted to the
  subsample, a / σ_a with the subsample's jackknife covariance and the Hartlap factor (the template's own noise
  ignored), and its expectation for amplitude 1. The √χ² S/N of Phase 1 is also tabulated, but at this
  significance it is biased high by the noise (E[χ²] = S/N² + 6): 5.1σ for LRG bin 1 on the fiducial map, where
  the template gives 4.2σ.

## Profiles and significance

Template S/N over R0 ≥ 2.9′ (expected at the full sample's amplitude in brackets), and the amplitude relative to the
full sample (`hsc_lens_overview`):

| Map | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| `nilc-fid` | 4.2 (3.8) | 1.6 (4.0) | 3.6 (2.8) | 3.4 (1.9) | 2.8 (3.2) |
| amplitude vs full | 1.03 ± 0.27 | 0.34 ± 0.27 | 1.19 ± 0.42 | 1.63 ± 0.60 | 0.67 ± 0.34 |
| `nilc-cib_b1.6_T24.0` | 4.5 (4.2) | 2.9 (4.6) | 4.3 (3.6) | 4.4 (2.7) | 1.6 (3.4) |
| amplitude vs full | 0.98 ± 0.26 | 0.48 ± 0.23 | 1.21 ± 0.33 | 1.67 ± 0.43 | 0.45 ± 0.31 |
| f090 night, native | 4.5 (2.1) | 0.4 (2.5) | 3.6 (2.2) | 2.0 (1.2) | 0.2 (1.9) |
| f220 night, native | 2.5 (2.4) | 3.5 (3.1) | 2.0 (2.1) | 1.2 (1.3) | 3.4 (2.6) |

The profiles (`profiles` figure) follow the full sample's in shape, including the negative inner bins of the
fiducial y map (dust). For BGS on the fiducial map the subsample tracks the full sample from 1′ to 5′.

**Route S.** The level 1 y (passband coefficients, 20 K) relative to the fiducial y map over R0 ≥ 2.9′, subsample
against full sample (Phase 1): night tapered 1.6′ maps 1.60 ± 0.34 / 1.13 ± 0.11 (LRG 1), 0.77 ± 0.38 / 0.80 ± 0.10,
1.02 ± 0.27 / 1.04 ± 0.14, 1.11 ± 0.32 / 1.01 ± 0.21, 0.14 ± 0.33 / 0.77 ± 0.15 (BGS); errors at fixed β (a lower
bound). Consistent for the LRG bins; BGS is lower in the subsample (1.7σ with these errors).

## Checks

| Check | Result |
|---|---|
| Data counts against the lensing (`SM_NLP`) | exact in all five samples |
| BGS random source against the lensing (`SM_NRP` = 870,754) | exact |
| BGS random positions with pairs | 144,163 of 144,163 |
| Error scaling with √N (outer bins, `error_scaling.csv`) | 0.85–1.16 jackknife, 0.95–1.01 bootstrap, 0.94–1.00 random-only bootstrap |
| Random-position nulls, 28 maps × 5 samples (all bins) | **6 of 140 below a PTE of 0.01** |
| Test suite | 208 passed (`tests/`, rhliu_tSZ), including 9 new tests of the selection, the positions label and the random source |

**The failing nulls.** Five are LRG bin 1 on the f090 maps (native and common-beam, day+night, night and ACT-only:
the same positions on versions of one band, so one event, PTE 8e-5 to 0.0056), and one is LRG bin 3 on the
day+night tapered f090 map (0.0029). The LRG bin 1 night f090 random stack is −0.02 to −0.11 μK beyond 2.9′,
about 1σ per bin but coherent across bins, and as large as the f090 signal there (−0.05 to −0.11 μK from 2.9′ to
5.4′, data minus random). My reading, not tested: with about 37,000 random positions over 9% of the area, large-scale modes of the
f090 map do not average out in the random stack, as they do over the full sample; the data share them, which is
what data minus random removes. A larger random set inside HSC would test it.

## What is not established

- **Whether LRG bin 2's low amplitude (2.3–2.4σ) is a fluctuation** of the 9% subsample. The four other samples
  are within 1.1σ of 1 on the fiducial y map and within 1.8σ on the 24 K map (LRG bin 4 high, BGS low).
- **The lensing-weighted version** (the lensing's w_sys × Σ w_ls per radial bin), decided as "maybe later".
- **More randoms inside HSC**, which would shrink the data-minus-random error by up to √2 and test the f090 null.
- **Anything about the tSZ/kSZ or tSZ/lensing ratios** on this set; the kSZ comparison above is a scaling only.

## Where the numbers are

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`.

- Selections: `$TSZ/selections/{data,random-s1,random-lenshsc-s1}/full_no_src_with_cluster_mask/{cat}/hsc-paired.npz`
  (meta: verification, tables, source bins); summaries `$TSZ/selections/summary/selections_hsc_lens_{LRG,BGS}.csv`
- BGS random source: `$TSZ/catalogues/source/lenshsc/DESIY3_BGS/` (`.json` sidecar with the `SM_NRP` check);
  the drawn randoms `$TSZ/catalogues/random-lenshsc-s1/DESIY3_BGS/`; their filtering under
  `$TSZ/spec_Y3_DSigma_lensing/{map_tag}/kszmask/random-lenshsc-s1/`
- Stacks: `$TSZ/stacks/hsc_lens_{sample}_DSigma_lensing/`
- Overview table and figures: `$TSZ/hsc_lens/figures/` (`hsc_lens_overview.{csv,md}`, `sky`, `profiles`, `ratio`,
  `snr`, `nulls_errors`); copies in the main checkout, `desi/figures/2026-11/11-16/tsz_hsc_lens_*` (git-ignored)
- Phase 1 tables for the subsample: `$TSZ/hsc_lens/summary/` (`significance`, `nulls`, `route_s`,
  `route_s_amplitude`, `route_n_spread`, per sample `profiles`, `route_s_y`, `nulled`)
- Error scaling: `$TSZ/hsc_lens/figures/error_scaling.csv`, from `desi/spec_Y3/checks/tsz_hsc_lens_error_scaling.py`
- The LRG bin 1 f090 random and data-minus-random profiles:
  `$TSZ/stacks/hsc_lens_LRG_z1_DSigma_lensing/DESIY3_LRG_z1_{random-s1,data-minus-random-s1}_hsc-paired_none_sf-actplanck-night-f090-srcfree-coadd.csv`
- The combined template S/N: Σ snr·exp / (Σ exp²)^1/2 over the five samples from `hsc_lens_overview.csv`
  (inline, the session of 2026-11-16)
- kSZ S/N 10.04 (LRG bin 1, v2 filter): DESIxHSC-Lensing `docs/paper_update_plan_20261104.md` line 343, as quoted
  in `docs/tsz_plan.md` section 7 (not re-checked; its S/N definition may differ from the template S/N)
- Job logs: `/pscratch/sd/r/rhliu/logs/tsz-hsc-lens-*.log`, `tsz_hsc_lens_*_{61449266,61450704}.log`,
  `tsz_filter_hsc_lens_random_BGS_map*_61449266.log`
