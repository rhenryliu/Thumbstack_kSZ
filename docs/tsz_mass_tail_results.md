# The mass-tail test: can the simulated samples' host-mass distribution absorb the y deficit?

*2026-11-22/23. Follow-up of `docs/tsz_sims_calibrated_results.md` and `docs/tsz_planck_dust_results.md`, run
delegated. The v2 filter (`DSigma_lensing`), sums over R0 ≥ 2.875′, fiducial y map at 1.6′ unless said otherwise;
lensing v2.1. Every number traces to a file under "Where the numbers are". Interpretations are marked as such. All
of it is provisional.*

## Summary

The data y is 0.3–0.45 of the simulations' for lensing-calibrated samples, while the optical depth agrees for
LRG bin 1 (0.84–1.13; for bins 3 and 4 it is 0.5–0.85 of the simulations', with errors of 0.16–0.3). The
stacked y is weighted to massive hosts far more than lensing or τ, so a simulated sample with the right mean mass
and too heavy a tail would over-predict y alone. Four tests:

1. **The lever exists.** In the simulations half of the stacked y comes from hosts above M500c = 10^13.87 M☉/h (LRG
   bin 1; 10^13.75 and 10^13.63 for bins 2 and 3), against 10^13.30 for τ and 10^13.26 for the lensing (M☉/h). Variants of the
   sample that all fit the lensing equally well (χ² 4.7–7.0 for 5 degrees of freedom) and leave τ within 2% span
   a factor 0.54–1.14 in y.
2. **It is not enough.** Data over simulation in y (FLAMINGO L1_m9 / fgas−8σ / Jet fgas−4σ):

   | Simulated sample | LRG 1 | LRG 2 | LRG 3 |
   |---|---|---|---|
   | standard, lensing-calibrated | 0.38 / 0.44 / 0.45 | 0.36 / 0.39 / 0.40 | 0.30 / 0.31 / 0.32 |
   | with the data's cluster mask | 0.41 / 0.47 / 0.48 | 0.37 / 0.41 / 0.42 | 0.32 / 0.33 / 0.34 |
   | host cap 2e14 M☉/h, with the mask | 0.52 / 0.64 / 0.63 | 0.44 / 0.50 / 0.50 | 0.35 / 0.37 / 0.37 |
   | centrals only, with the mask | 0.58 / 0.70 / 0.67 | 0.48 / 0.54 / 0.54 | 0.41 / 0.46 / 0.48 |
   | host cap 1e14 M☉/h | 0.70 / 0.91 / 0.89 | 0.55 / 0.64 / 0.64 | 0.39 / 0.44 / 0.47 |

   Over the variants that fit the lensing and the data's τ, LRG bin 1 is at **0.33–0.53** (L1_m9), 0.38–0.65
   (fgas−8σ), 0.41–0.64 (Jet). Only samples with no LRG at all in hosts above 10^14 M☉/h reach 0.7–0.9 for bin 1, and
   that variant fails the lensing criterion there. For bins 2 and 3 nothing reaches 0.65.
3. **The stellar-mass thirds point the other way.** For LRG bin 1 the deficit is largest in the lowest third
   (data over simulation 0.19, 0.25, 0.53; top over bottom 2.8 ± 1.0) and flat for bins 2 and 3. Calibrating each
   third on its own lensing gives 0.26, 0.23, 0.45.
4. **The data were already masked around clusters, the simulations were not.** Both ACT masks cut holes of about 6′
   at 88% of the ACT DR5 clusters in the footprint, and ThumbStack drops objects whose outermost aperture touches a
   hole. Removing galaxies near DR5 clusters therefore changes the data's y by 1%. Applying the equivalent cut to
   the simulations before the lensing calibration lowers their y by **3–12%**: a like-for-like correction that every
   earlier comparison lacks, and a small one.

**Reading (provisional):** the y deficit is not an artefact of the simulated samples' host-mass tail. With the
mask and the most favourable lensing-consistent sample the data are at about 0.5–0.65 (LRG bin 1), 0.44–0.54
(bin 2) and 0.35–0.48 (bin 3) of the simulations. An HOD-based sample (the published DESI LRG HOD has 11%
satellites, the calibrated abundance-matched sample 25%) is prepared and not run: the parameters wait for the
user's approval.

## Method

**Simulation side** (SimulationStacker `tsz`, `scripts/tsz/tail_test.py`, config `tail_test.yaml`). For FLAMINGO
L1_m9, fgas−8σ, Jet fgas−4σ and TNG300-1 at the snapshots of the earlier stacks:

- *Shares:* per-halo y, τ and lensing ΔΣ through the v2 filter, with FoF mass, M200c, M500c, central/satellite flag
  and stellar mass; cumulative share of each stacked signal against host mass.
- *Variants,* each refitted in number density to the lensing with the fit of 2026-11-21 (angular and comoving
  radius conventions): stellar-mass scatter of 0.2 and 0.4 dex before the abundance matching; centrals only;
  satellites weighted twice; FoF host-mass caps of 2e14 and 1e14 M☉/h (5e14 in every variant); M500c caps of 2e14
  and 1e14 M☉/h on top; each stellar-mass third fitted to the data's lensing in thirds (LRG bin 1, BGS).
- *Cluster mask:* the N centrals with the highest M500c are holes, N from the comoving density of masked DR5
  clusters in the sample's redshift range (1,092, 786, 368, 165 and 1,663 clusters for LRG bins 1–4 and BGS over
  12,753 deg²), with half and twice that density; a galaxy within 6′ + 6.34′ = 12.3′ (the hole plus ThumbStack's test
  radius for the nine v2 bins) of a hole, at any depth in the box, is dropped before the abundance matching and
  the lensing fit; ±1′ and combinations with centrals, scatter 0.2 and the 2e14 cap are carried. The resulting
  thresholds are 2.9–4.2 × 10^14 M☉ (FLAMINGO, matched density), around the masked clusters' median (3.3–3.6 × 10^14).
- *Cluster removal:* galaxies within 5′ or 10′ of hosts above M500c = 2.3, 3.4, 5.4 × 10^14 M☉ dropped from the
  calibrated sample; kept over all.

**Data side** (this repo). `tsz_mass_tail.py`: stellar-mass thirds, data against simulations (the stacks of
2026-11-19 and 2026-11-21). `make_tsz_cluster_selections.py`, `tsz_cluster_cut_ksz.py`,
`tsz_cluster_cut_summary.py`: objects and random positions farther than 5′ or 10′ from ACT DR5 clusters (all 4,195,
or fixed-S/N > 5; any redshift, or within ±0.1 of the sample's range), restacked in tSZ (data minus the union random
set, jackknife) and kSZ (both mean-velocity conventions, S34). `tsz_mass_tail_summary.py`: the comparison over the
variants. "Consistent" = calibrated, within Δχ² = 1 of the best lensing fit of every family the variant belongs to,
and a simulated τ sum within the data's 1σ.

## Results

### 1. Where the simulated signal comes from

Host M500c above which half of the stacked signal arises (FLAMINGO L1_m9, calibrated sample; log10 of M☉/h, as the
signal-share tables store it; h = 0.681, so add 0.17 for M☉):

| Sample | y | τ | lensing | y with the mask |
|---|---|---|---|---|
| LRG 1 | 13.87 | 13.30 | 13.26 | 13.84 |
| LRG 2 | 13.75 | 13.16 | 13.16 | 13.72 |
| LRG 3 | 13.63 | 13.10 | 13.10 | 13.58 |
| BGS | 13.96 | 13.44 | 13.33 | 13.94 |

### 2. Lensing-consistent variants

Simulated y and τ relative to the standard calibrated sample (FLAMINGO L1_m9), with the fitted density and the
99th percentile of the FoF host mass for LRG bin 1:

| Variant | LRG 1: y / τ | density [(Mpc/h)⁻³], log10 p99 | LRG 2: y / τ | LRG 3: y / τ |
|---|---|---|---|---|
| standard | 1 / 1 | 2.12e-3, 14.41 | 1 / 1 | 1 / 1 |
| scatter 0.2 dex | 1.02 / 1.01 | 1.81e-3, 14.42 | 1.03 / 1.00 | 1.05 / 1.00 |
| scatter 0.4 dex | 1.06 / 1.02 | 1.25e-3, 14.41 | 1.12 / 1.01 | 0.94 / 0.88 (not calibrated) |
| satellites × 2 | 1.14 / 1.02 | 5.04e-3, 14.46 | 1.11 / 1.00 | 1.08 / 0.99 |
| centrals only | 0.67 / 0.98 | 6.96e-4, 14.12 | 0.77 / 1.01 | 0.74 / 0.96 (not calibrated) |
| FoF cap 2e14 | 0.74 / 0.99 | 1.50e-3, 14.20 | 0.82 / 1.00 | 0.86 / 1.00 |
| FoF cap 1e14 | 0.54 / 0.98 | 9.45e-4, 13.95 | 0.65 / 1.00 | 0.76 / 1.04 (not calibrated) |
| mask, half / matched / double | 0.97 / 0.93 / 0.88 (τ 0.99–1.00) | 2.05 / 1.95 / 1.77e-3 | 0.99 / 0.97 / 0.92 | 0.97 / 0.94 / 0.91 |
| mask + centrals | 0.65 / 0.98 | 6.70e-4 | 0.75 / 1.00 | 0.72 / 0.95 |
| mask + cap 2e14 | 0.72 / 0.99 | 1.45e-3 | 0.82 / 1.00 | 0.86 / 1.00 |

The mean host mass is the same in every variant (log10 of the mean FoF mass 13.21–13.37 for LRG bin 1): the lensing
fixes it. The paper density (5e-4) does not fit the lensing (χ² 237 for LRG bin 1; amplitude 0.60 ± 0.03). The mask
radius at ±1′ changes nothing (0.93). With centrals only, one density fits all three stellar-mass thirds of LRG bin
1 (6.7e-4, 4.8e-4, 8.4e-4); the standard sample needs 1.1e-2, 1.7e-3, 1.5e-3.

Data over simulation in τ (direct) stays at 0.83–0.86 (LRG 1, L1_m9; 1.03–1.23 for the other two runs), 0.22–0.27
(LRG 2: its kSZ sum is unreliable, `docs/tsz_amplitude_checks.md`) and 0.53–0.77 (LRG 3) in every variant, so for
bins 2–4 no variant passes the τ criterion and the ranges there use the lensing criteria alone: 0.32–0.64 (LRG 2),
0.28–0.38 (LRG 3). LRG bin 4's lensing fit is not calibrated (0.43–0.65 at its best-fit density). BGS: 0.14–0.21 for the standard
and masked samples, up to 0.30–0.54 for centrals or the 1e14 cap.

### 3. Stellar-mass thirds

Data over simulation, lowest / middle / highest third (FLAMINGO L1_m9):

| Sample, simulated sample | y | τ (direct) | top over bottom in y |
|---|---|---|---|
| LRG 1, calibrated | 0.19 / 0.25 / 0.53 | 0.73 / 0.83 / 0.88 | 2.8 ± 1.0 |
| LRG 1, each third on its own lensing | 0.26 / 0.23 / 0.45 | 1.01 / 0.78 / 0.77 | |
| LRG 1, paper density | 0.14 / 0.16 / 0.24 | 0.49 / 0.50 / 0.48 | 1.8 ± 0.6 |
| LRG 2, calibrated | 0.25 / 0.38 / 0.39 | (unreliable) | 1.6 ± 0.4 |
| LRG 3, calibrated | 0.28 / 0.31 / 0.30 | 0.73 / 0.61 / 0.44 | 1.1 ± 0.3 |

The thirds are not the same objects on the two sides: photometric stellar masses against true ones (the data
thirds span 0.51 dex in mean log M*, the simulated ones 0.42), a calibrated sample 2.5–5 times denser than the
paper's, one snapshot against a redshift range. The data thirds cover 595,909 of the 597,109 objects of LRG bin 1.

### 4. Clusters

- **The masks.** Stack mask (`…wExtended_srcfree_Will.fits`): 61% (fixed S/N < 4) to 98% (S/N > 6) of the DR5 clusters
  in the footprint are masked at their centre; catalogue mask (`…no_src_with_cluster.fits`): 33% to 100%; either:
  3,625 of 4,103. Mean mask 0.03 at 5′ from a masked cluster, 0.5 at 6′, 0.93 at 8′. ThumbStack's `catalogMask` drops an
  object with at least one masked pixel within 6.34′.
- **Data, galaxies near DR5 clusters removed** (kept over all; all clusters, 5′): 0.42% of LRG bin 1 removed (0.27% of
  random positions); y 0.99, τ 0.97 ± 0.02 in both mean-velocity conventions; LRG bins 2 and 3: y 0.99–1.00. At 10′
  (2.8% removed): y 0.98 ± 0.01.
- **Simulations, the same cut on the unmasked calibrated sample** (LRG bin 1, L1_m9; y / τ kept): 5′: 0.64 / 0.90
  (above 2.3e14, 1.7% of galaxies), 0.84 / 0.96 (3.4e14, 0.5%), 0.96 / 0.99 (5.4e14, 0.1%); 10′: 0.77 / 0.93, 0.91 /
  0.98, 0.99 / 1.00. The 10′ cut removes less y than the 5′ one: galaxies 5–10′ from a cluster contribute negatively
  through the compensated filter.
- **With the mask model and the lensing refitted**, the kept fraction is 0.96–0.99 and y falls by 3–12% (table
  above).

## What is not established

- **An HOD-based sample.** The hook exists (`hod` variant, not run). Proposed, awaiting approval: Yuan et al. 2024
  (arXiv:2306.06314; LRG bins 1–4, satellite fractions 0.11–0.15), as published and with one mass offset fitted to
  the lensing.
- **The mask model** places holes only at clusters in the sample's redshift range (0.01–0.26 per deg² through one
  box, against 0.28 per deg² on the sky over all redshifts) and takes the masked clusters to be the most massive
  ones; the ACT selection is a ramp in mass, and point-source holes are not modelled. TNG300-1 gets 0–4 holes: only
  FLAMINGO is informative.
- **The τ criterion** uses the direct τ; the reconstruction-based τ (1.02–1.13 of it,
  `docs/tsz_ksz_velocity_results.md`) was not redone per variant.
- **The kSZ paper's simulation curves** share the gap: the masked sample's τ is within 1% of the standard one after
  the lensing recalibration, but 1–10% lower at a fixed sample. Not touched.
- **Variants do not share bootstrap draws**, so the error of a variant-to-standard ratio is conservative; the
  Δχ² ≤ 1 flag compares fits with different simulation covariances.
- **DR5 search area:** its mask is not on NERSC; the overlap with the DESI samples was not checked.

## Checks

| Check | Result |
|---|---|
| Standard variant against the fits of 2026-11-21 | 20 of 20 densities equal |
| Per-halo means against the existing stacks and ΔΣ | 16 of 16 equal (enforced: a mismatch stops the run) |
| Full samples against `docs/tsz_sims_calibrated_results.md` | 224 of 224 amplitudes equal (enforced) |
| Offline kSZ estimator against production and the driver runs | equal to 1e-10 (enforced) |
| One headline number recomputed by hand in the code review | LRG 1, mask: y 0.405, τ 0.846, as tabulated |
| Lensing thirds' population | 198,636 + 198,635 + 198,638 = 595,909 of 597,109 (`mass_stats_LRG_bin1.yaml`); an earlier note said "597,109 of 1,052,151": corrected |
| Tests | ThumbStack_kSZ `tsz`: 423 passed; SimulationStacker `tsz`: the five stack test files, 125 passed |
| Code review | Six reviews, one Critical (checks recorded but not enforced: fixed before the stacks); warnings folded in except two on labelling (the tapered-map rows compare an effective 1.88′ beam with 1.6′ simulations, stated in the README only; failed variants are not named per row) |

## Where the numbers are

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`.

- Simulations: `$TSZ/sims/tail/{lensfit,stacks,per_halo}/`, summary in `$TSZ/sims/tail/summary/` (`tail_fits`,
  `tail_stacks`, `tail_shares`, `tail_cluster_cut`: csv; `README.md` with the holes per box).
- Thirds: `$TSZ/mass_tail/thirds/` (`rows`, `ratio_of_ratios`, `thirds`, `reproduce`).
- Clusters: `$TSZ/mass_tail/clusters/` (`selection_summary`, `tsz_noclusters`, `noclusters_summary`,
  `cluster_mass_percentiles`, `ksz/`, `stacks/`); kSZ driver runs in
  `/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI/spec_Y3_DSigma_lensing_noclusters/`; selections
  `nocl-*` in `$TSZ/selections/`.
- Comparison: `$TSZ/mass_tail/summary/` (`headline`, `headline_range`, `rows`, `thirds`, `cluster_cut`, `shares`).
- Lensing in stellar-mass thirds (read only): `/pscratch/sd/r/rhliu/projects/Weak_lensing/hsc/products/`
  `spec_Y3_v2.1_dropneg/mass_bins/mbin{0,1,2}of3/` and `ratio_measurements/spec_Y3_v2.1/mass_bins/`.
- Figures: the main checkout's `desi/figures/2026-11/11-22/` and `11-23/` (`mass_tail_summary_{sample}`,
  `mass_tail_thirds_{sample}`, `tail_shares_{target}`, `tsz_noclusters`), git-ignored.
- Jobs (interactive, one node, account `desi`): 61799707 (lensing fits, 34 min), 61800817 (M500c-cap refit and LRG
  stacks, 39 min), 61802662 (cluster selections and tSZ stacks, 10 min), 61802935 (kSZ and summary, 59 min),
  61805143 (BGS stacks, 30 min), 61806206 (mask fits and LRG stacks, 49 min), 61861524 (BGS mask stacks, 28 min).
- Code: SimulationStacker `tsz` `a53d2d6`; this repo `tsz` `b2b48aa`.
