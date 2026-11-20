# tSZ: routes at one beam, more randoms, and a first tSZ/kSZ ratio

*2026-11-19. "Next" items 1, 2 and (as a first look) 4 of `docs/STATUS.md`, run delegated. The v2 filter
(`DSigma_lensing`) throughout; five samples (LRG bins 1–4, BGS). Every number traces to a file under "Where the
numbers are". tSZ profiles are data minus random with jackknife errors (100 patches). Interpretations are marked
as such. **The ratio is provisional: no beam correction, no mass-weighting correction, no simulations.***

## Summary

1. **Routes at one beam.** With the y maps reconvolved to the beams of the single-frequency maps, the
   single-frequency y over the fiducial y map (R0 ≥ 2.875′) is 0.92 ± 0.12 / 1.08 ± 0.14 (LRG bin 1, at 1.88′ /
   2.07′), 0.69 ± 0.11 / 0.81 ± 0.13 (bin 2), 0.92 ± 0.16 / 1.04 ± 0.19 (bin 3), 0.95 ± 0.19 / 1.05 ± 0.22
   (bin 4) and 0.72 ± 0.05 / 0.68 ± 0.06 (BGS). The routes agree for LRG bins 1, 3 and 4 against the fiducial map;
   LRG bin 2 and BGS are low. Against the β = 1.6, 24 K map LRG bin 4 is low (0.60–0.64) and BGS high (1.1–1.4).
2. **Five times the random positions** (`random-s2`, 4 × N_data, disjoint from `random-s1`). Data-minus-random
   errors fall to 0.74–0.87 (jackknife) and 0.77–0.78 (bootstrap) of Phase 1's, 0.776 expected. The fiducial y map
   significance rises from 11.5, 12.5, 9.3, 6.6, 9.7σ to 14.8, 14.8, 12.0, 8.7, 11.0σ (LRG bins 1–4, BGS).
3. **Nulls.** The LRG bin 1 f090 null inside HSC was a fluctuation of `random-s1` (PTE 0.0016; the independent
   `random-s2` 0.16; union 0.43). The f220 random-position offset is real: it fails in the independent set too
   (LRG bin 2 PTE 0.0023, bin 3 0.0051, bins 1 and 4 0.02–0.04; BGS 0.014). New: for BGS the random stacks on the
   y maps are not null either with the new set (fiducial 0.0035; 24 K map 9e-6). The measurement is data minus
   random; the cause (survey vetoes correlating with dust, Phase 1's reading) is still untested.
4. **tSZ/kSZ.** k_B T_eff = m_e c² ⟨Δy⟩/⟨Δτ⟩ over R0 ≥ 2.875′ is 0.39–0.49 keV (fiducial y map) and 0.48–0.61 keV
   (24 K map) for the four full LRG samples. In every LRG bin the highest stellar-mass third is hotter than the
   middle third by a factor of about 3–4 (bin 2: about 1). BGS has a value only on the 24 K map (0.24 keV) and
   for its highest third (0.33 keV). LRG bin 2 fails the test that y and τ have the same shape.
5. **A convention issue found on the way.** Sub-sample kSZ stacks made through the selection driver remove the whole
   catalogue's mean velocity, production mass-bin stacks the sub-sample's own. For the mass thirds the difference
   matters only for BGS (≤ 0.78σ per bin). For the DES and HSC kSZ stacks of 2026-11-17 it is up to 0.9σ (LRG
   bin 1, DES) and 1.9σ (BGS, DES) in a bin, 0.2–0.6σ at R0 ≥ 2.875′: `docs/tsz_des_lens_results.md` has not been
   corrected, and which convention those stacks should use is for the user.

## 1. The y maps at the single-frequency beams

`make_tsz_common_beam_maps.py` now takes a route-N map with a Gaussian input beam (1.6′, DR6.02 NILC README).
The fiducial map and the β = 1.6, 24 K map were reconvolved to the two output beams of the night single-frequency
maps: the 1.6′ Gaussian with the 8400–11400 taper (`-cb1.6-t8400-11400`, 1.88′ effective; F = T) and the f090
night beam (`-cbf090`, 2.07′; F = B_f090 / G_1.6 ≤ 1, no sharpening). Checks: a Gaussian known answer through the
new path (tests); the written sidecars' B_in equal to the Gaussian to 5e-11; B_out equal to the route-S sidecars
exactly (14 rows, 0 failures; by construction this tests the parameters, not F). The restacked native `nilc-fid`
and the Phase 1 route amplitudes reproduce Phase 1 in 54 of 55 comparisons (the other differs in the seventh
digit of a systematic half-range).

Single-frequency y (level 1, night, passband coefficients, 20 K) over a y map **at the same beam**, R0 ≥ 2.875′;
error: statistical at fixed β (a lower bound):

| Sample | fiducial, 1.88′ | fiducial, 2.07′ | 24 K, 1.88′ | 24 K, 2.07′ | Phase 1, unmatched, fiducial |
|---|---|---|---|---|---|
| LRG 1 | 0.92 ± 0.12 | 1.08 ± 0.14 | 1.01 ± 0.09 | 1.00 ± 0.11 | 1.13 ± 0.11 |
| LRG 2 | 0.69 ± 0.11 | 0.81 ± 0.13 | 0.69 ± 0.07 | 0.67 ± 0.08 | 0.80 ± 0.11 |
| LRG 3 | 0.92 ± 0.16 | 1.04 ± 0.19 | 0.85 ± 0.10 | 0.84 ± 0.12 | 1.04 ± 0.14 |
| LRG 4 | 0.95 ± 0.19 | 1.05 ± 0.22 | 0.60 ± 0.09 | 0.64 ± 0.10 | 1.01 ± 0.21 |
| BGS | 0.72 ± 0.05 | 0.68 ± 0.06 | 1.41 ± 0.16 | 1.11 ± 0.18 | 0.77 ± 0.15 |

The amplitude statistic is sensitive to the covariance weighting: tapering the fiducial map changes its
outer-bin profile for LRG bin 1 by a few per cent (2.50, 2.82, 2.65, 2.56, 2.27, 1.84 against 2.37, 2.73, 2.75,
2.60, 2.16, 1.89 × 10⁻⁸) and the amplitude from 1.13 to 0.92. My reading: differences of about 0.2 between columns
are within the method's own scatter. The two y maps disagree with each other for BGS by about a factor 2 at these
beams, so the routes do not close for BGS.

Not settled: the pixel window of the NILC maps (README silent; the nulling responses keep Phase 1's assumption).
Twice-deprojected y maps are band-limited to ℓ ≈ 11000 (README), below the 15000 of the f090 target: not used here,
and nothing checks it.

## 2. More random positions

`random-s2`: 4 × N_data rows per sample (seed 2) from the same source random catalogues, excluding the rows of
`random-s1`; verified disjoint from the row files, every sample (the tightest source, LRG bin 2, has 5.29 × N_data
rows). Filtered on nine maps: `nilc-fid`, `nilc-cib_b1.6_T24.0`, their four reconvolved versions and the night
tapered f090/f150/f220. `tsz_stack.py` stacks the union `random-s1+s2` as one random set (`data.unions`).

| Sample | fiducial y, R0 ≥ 2.875′: 1× → 5× randoms | error ratio (jk / boot), outer bins |
|---|---|---|
| LRG 1 | 11.5σ → 14.8σ | 0.79 / 0.77 |
| LRG 2 | 12.5σ → 14.8σ | 0.84 / 0.78 |
| LRG 3 | 9.3σ → 12.0σ | 0.84 / 0.78 |
| LRG 4 | 6.6σ → 8.7σ | 0.81 / 0.78 |
| BGS | 9.7σ → 11.0σ | 0.82 / 0.78 |

Random-position nulls over nine bins (PTE; s1, the independent s2, union; the three rows are not independent):

| | s1 | s2 | union |
|---|---|---|---|
| LRG 1 inside HSC, night f090 tapered | 0.0016 | 0.16 | 0.43 |
| LRG 1, night f220 tapered | 0.87 | 0.022 | 0.067 |
| LRG 2, night f220 tapered | 3e-6 | 0.0023 | 7e-6 |
| LRG 3, night f220 tapered | 0.24 | 0.0051 | 0.0005 |
| LRG 4, night f220 tapered | 0.16 | 0.039 | 0.017 |
| BGS, night f220 tapered | 0.35 | 0.014 | 0.0065 |
| BGS, `nilc-fid` | 0.82 | 0.0035 | 0.030 |
| BGS, `nilc-cib_b1.6_T24.0` | 0.075 | 9e-6 | 6e-6 |
| LRG 4, `nilc-fid` | 0.85 | 0.018 | 0.027 |

BGS inside HSC and DES keeps its own randoms (`random-lenshsc-s1`, `random-lensdes-s1`); no new ones were drawn.
Randoms drawn before the survey vetoes, the direct test of the f220 offset, were not made.

## 3. tSZ/kSZ

**Estimator.** θ = ⟨Δy⟩/⟨Δτ⟩ from χ²(θ) = (y − θτ)ᵀ (C_y/h_y + θ² C_τ/h_τ)⁻¹ (y − θτ), the profile over the
unknown true τ; Δχ² = 1 intervals (flagged when open or disjoint); the PTE of χ²_min (p − 1 degrees of freedom)
tests that the two profiles have one shape. y: data minus random (union), jackknife; a third's vector is the
third's data minus the full random stack (Phase 1's convention). h_y is the Hartlap factor of 100 patches; h_τ
(0.9993) only reflects the 10,000 bootstrap resamples and is not a genuine correction.

**kSZ to τ.** τ = T_kSZ [μK] / (r_V T_CMB v_los / c), v_los = 300 km/s, T_CMB = 2.7255 K, r_V = 0.65 (LRG) and
0.64 (BGS), from DESIxHSC-Lensing (`src/utils.py:204-268`, `plot_ratio_all.py:298-330`,
`configs/ksz_self_{LRG,BGS}_dsigma_lensing.yaml`), as the user decided. ThumbStack's `ksz_uniformweight` returns
+r_V T_CMB τ σ_v/c in μK (`thumbstack.py:1259`, `1338-1344`). T_eff scales linearly with r_V v_los, and one v_los is
used for all redshifts.

**Mean velocity of a sub-sample.** Primary: the third's own mean vR removed (the production mass-bin
convention), from an offline estimator that reproduces the production mass-third stacks of LRG bin 1 and BGS to
2.4e-14; covariance from those stacks, or for LRG bins 2–4 from the selection runs (diagonals agree to 0.2% where
both exist). Alternative carried in the table: the whole catalogue's mean removed (the selection runs,
`configs/tsz/ksz_mstar_*.yaml`).

**Checks.** Unit conversion against a hand calculation and the DESIxHSC-Lensing function (tests); known-answer
and coverage tests of the estimator; the quoted kSZ significances reproduced (10.04, 10.95, 8.69, 5.41, 8.04);
the 15 selection runs equal to the offline estimator to 1e-14; a joint bootstrap over the 436,690 objects of LRG
bin 1 (10,000 resamples): |Corr(y_i, kSZ_j)| ≤ 0.015, so the probes are treated as independent.

k_B T_eff [keV], R0 ≥ 2.875′ (six bins), 5× randoms, primary convention; "—": not a temperature (see below):

| Sample | Selection | `nilc-fid` | PTE | `nilc-cib_b1.6_T24.0` | PTE |
|---|---|---|---|---|---|
| LRG 1 | full | 0.39 [0.34, 0.45] | 0.21 | 0.48 [0.42, 0.55] | 0.41 |
| | lowest third | 0.14 [0.08, 0.22] | 0.23 | 0.24 [0.16, 0.35] | 0.96 |
| | middle | 0.17 [0.12, 0.23] | 0.71 | 0.22 [0.17, 0.30] | 0.71 |
| | highest | 0.74 [0.62, 0.89] | 0.53 | 0.85 [0.72, 1.02] | 0.49 |
| LRG 2 | full | 0.47 [0.41, 0.54] | 0.0007 | 0.54 [0.47, 0.62] | 0.010 |
| | lowest | 0.23 [0.13, 0.45] | 0.034 | 0.32 [0.23, 0.47] | 0.39 |
| | middle | 0.60 [0.40, 1.09] | 0.0014 | 0.65 [0.48, 1.01] | 0.0054 |
| | highest | 0.61 [0.53, 0.71] | 0.014 | 0.63 [0.55, 0.73] | 0.041 |
| LRG 3 | full | 0.49 [0.41, 0.60] | 0.51 | 0.61 [0.51, 0.74] | 0.68 |
| | lowest | 0.28 [0.16, 0.50] | 0.062 | 0.38 [0.25, 0.56] | 0.30 |
| | middle | 0.30 [0.22, 0.42] | 0.63 | 0.42 [0.30, 0.61] | 0.43 |
| | highest | 0.85 [0.66, 1.17] | 0.72 | 0.97 [0.76, 1.33] | 0.82 |
| LRG 4 | full | 0.47 [0.36, 0.65] | 0.15 | 0.57 [0.44, 0.80] | 0.37 |
| | lowest | — (θ < 0, open) | 0.42 | 0.33 [0.17, 0.78] | 0.79 |
| | middle | 0.27 [0.20, 0.39] | 0.81 | 0.29 [0.20, 0.44] | 0.75 |
| | highest | 0.97 [0.64, 1.86] | 0.47 | 1.20 [0.79, 2.36] | 0.46 |
| BGS | full | — (shapes disagree) | 1e-8 | 0.24 [0.19, 0.30] | 0.0005 |
| | lowest | — (θ < 0) | 0.33 | — (θ < 0) | 0.89 |
| | middle | 2.9 [1.1, open) | 0.10 | 8.2 [0.8, open) | 0.09 |
| | highest | 0.33 [0.27, 0.40] | 0.0027 | 0.33 [0.28, 0.39] | 0.26 |

Two radial ranges, full samples (2.875–4.125′ / 4.75–6.0′): LRG bin 1 0.38 / 0.42 (fiducial) and 0.48 / 0.42 (24 K);
LRG bin 3 0.43 / 0.59 and 0.55 / 0.46; LRG bin 4 0.59 / 0.61 and 0.72 / 0.61; LRG bin 2 0.46 / 0.85 and 0.53 / 0.87
(inner range PTE 4e-5 and 0.001); BGS 24 K 0.15 / 0.24, fiducial outer 0.25. No radial trend beyond the errors
except LRG bin 2.

Remarks (interpretation):

- The y-map choice moves T_eff by 20–25% for the LRG bins, comparable to the statistical error; the route
  comparison above does not single out a map.
- Negative θ means y and τ have opposite signs over the range (lowest thirds, the BGS fiducial map): foregrounds
  in the y maps of low-mass galaxies is the likely reading, not tested.
- LRG bin 2: the kSZ falls to zero beyond about 4′ while y stays flat. It is also the sample whose route
  comparison is low and whose HSC sub-sample tSZ was low (2026-11-16).
- With the 1× randoms the same table (`ksz_ratio_phase1.csv`) agrees within the errors; the lowest third of LRG
  bin 1 on the fiducial map moved from −0.17 (two minima) to 0.14.
- The BGS mean-velocity convention moves the highest third by 0.02 keV.

## What is not established

- **Any comparison with a model or simulation.** The stack mixes ⟨M^5/3⟩ and ⟨M⟩ (plan, section 2: a factor
  1.4–1.7 for plausible mass widths); the beam factors B(y)/B(τ) are not computed (Phase 2). So nothing here says
  whether the gas is hot or cold relative to FLAMINGO.
- **v_los = 300 km/s for every sample**, and r_V: T_eff is linear in both.
- **Which y map**; the radio-clean variant of the ratio (the kSZ would have to be restacked on the same cut).
- **The cause of the f220 and BGS y-map random offsets.**
- **The DES and HSC kSZ numbers of 2026-11-17** under the sub-sample-mean convention.

## Where the numbers are

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`, `$KSZ` =
`/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI/`.

- Reconvolved y maps and sidecars: `$TSZ/maps/common_beam/nilc-*`; comparison report
  `$TSZ/maps/common_beam/reports/common_beam_ymaps_sidecars.md`. Their headers record commit `e5707a64`, dirty tree
  (made before the commit `3aac3e2`).
- Route comparison: `$TSZ/ymaps_cb/summary/route_s_amplitude.{csv,md}`, profiles `$TSZ/ymaps_cb/summary/{sample}/profiles.csv`;
  stacks `$TSZ/stacks/ymaps_cb_*`; the reproduction check in `/pscratch/sd/r/rhliu/logs/tsz_ymaps_cb_reproduce_61614227.log`.
- Randoms: `$TSZ/catalogues/random-s2/`; filtering `$TSZ/spec_Y3_DSigma_lensing/{map}/kszmask/random-s2/`; selections
  `$TSZ/selections/random-s2/`; stacks `$TSZ/stacks/more_randoms_*`; tables `$TSZ/more_randoms/summary/`
  (`random_sets`, `significance`, `nulls`; HSC and DES sub-samples under `lens/`).
- kSZ mass thirds: `$KSZ/spec_Y3_DSigma_lensing_mstar/` (`check/ksz_mstar_check.csv`).
- Ratio: `$TSZ/ksz_ratio/ksz_ratio_more_randoms.{csv,json}` (280 rows: ranges `outer6`, `broad_inner`, `broad_outer`,
  `all9`; both conventions), `ksz_ratio_phase1.*` (1× randoms), `ksz_lens_selection_leakage.csv`,
  `joint_resampling/DESIY3_LRG_z1_nilc-fid_joint_boot10000.{npz,json}`; figures `$TSZ/ksz_ratio/figures/` and
  copies in the main checkout's `desi/figures/2026-11/11-19/` (git-ignored).
- Jobs (account `desi`): 61606919 (y maps and filtering, 1 h 25), 61614227 (y-map stacks, 9 min), 61607221
  (debug smoke test and the draw), 61607222 (random filtering: LRG done, BGS out of memory at 88 GB per step,
  FAILED), 61617454 (BGS refiltered at 230 GB per step, peak 155 GB, 1 h 01), 61614634 (kSZ mass thirds, checks,
  joint resampling, 51 min), 61619405 (LRG stacks with 5× randoms, 21 min), 61621674 (BGS stacks, summary, ratio,
  28 min). Logs in `/pscratch/sd/r/rhliu/logs/`.
