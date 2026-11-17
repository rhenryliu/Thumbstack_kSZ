# tSZ pilot (Phase 0): results

*2026-11-10. Results of Phase 0 of `docs/tsz_plan.md`, run on the pilot defaults of
`docs/tsz_decisions.md`: the kSZ objects and mask, the v2 filter (option C, `DSigma_lensing`), the ACT
DR6.02 NILC y maps (fiducial and the β = 1.6 deprojections) and the ACT+Planck day+night
`map_srcfree` coadds at f090, f150 and f220, at their native beams, with no radio cut. Every
number traces to a file named under "Where the numbers are". Interpretations are marked as such;
nothing here has been checked against the kSZ or the lensing yet.*

## Summary

1. **The pipeline works and the checks pass.** Gaussian known answers through the new driver (in y
   and in μK), 95 tests here and 271 in SimulationStacker, zero diff to existing tracked files,
   and random-position nulls consistent with zero for all eight maps on both samples.
2. **LRG bin 1 is detected on every map.** On the fiducial y map the six bins at $R_0 \ge 2.9'$
   give 15.6σ (jackknife), with $\langle\Delta y\rangle \approx 2$–$3 \times 10^{-8}$. The two inner
   bins are negative (−12σ and −6σ): dust, concentrated where this filter puts a central source.
3. **The foreground routes disagree, by more than the statistical errors.** For LRG bin 1 at
   $R_0 \ge 2.9'$ the single-frequency fit gives 0.63–0.74 of the NILC amplitude, and the CIB
   deprojections at 10.7 K and 24 K differ from each other by a factor of three at 6′. The fitted
   dust index is 2.5–3.4, steeper than any dust: the two-component model is absorbing something
   else. For BGS the routes differ by a factor of several and the two-component fit is rejected
   (PTE 0.001).
4. **BGS is foreground-dominated inside 3′ on every map**, including f090, which is positive
   there. A tSZ signal of about $1 \times 10^{-8}$ appears beyond 3.5′ on the fiducial y map
   (11.3σ over the six outer bins), but its amplitude depends on the route.
5. **Three method choices are now informed.** The outlier cut removes at most 12 objects and
   changes nothing. The dust temperature does not move the fitted y. The object bootstrap
   underestimates the errors by up to 40% (LRG) and 66% (BGS) in the outer bins of the
   single-frequency maps, so the patch jackknife is the error to use.
6. **The hILC map used for the kSZ carries a strong mean signal through this filter**: +0.11 μK at
   1′ and −0.09 μK beyond 3′ around LRG bin 1 (19σ and 9σ per bin), larger for BGS. The kSZ
   estimator relies on the velocity weighting to cancel it.

## What was run

| Step | Job | Result |
|---|---|---|
| Smoke test, 20,000 objects, 2 maps | 61077037 | COMPLETED, 1 min 42 s |
| LRG bin 1: 8 data maps, 4 random maps, CAP on the fiducial y map | 61077078 | COMPLETED, 21 min 08 s |
| BGS: 8 data maps, 4 random maps | 61077614 | COMPLETED, 57 min 01 s |
| Randoms on the 4 deprojected y maps (both samples), offline stacks, summaries, Phase 0a | 61079144 | COMPLETED, 1 h 07 min 18 s |
| CAP cross-check stack and summary | 61080944 | COMPLETED, 1 min 05 s |

All interactive QOS, one node each, account `desi`. Samples: `DESIY3_LRG_z1` (597,109 catalogue
objects, 436,690 after the mask: the number the kSZ stacks) and `DESIY3_BGS` (2,224,546 and
1,633,126). Random positions: as many as the data, drawn with seed 1 from the kSZ random
catalogues (441,962 and 1,652,549 after the mask). Errors: object bootstrap (10,000 resamples,
joint across maps) and a delete-one jackknife over 100 k-means patches; the jackknife is quoted
unless stated.

## Checks

| Check | Result |
|---|---|
| Gaussian known answer through the driver, y and μK (`tests/test_tsz_driver.py`) | passes, within the tolerances of `tests/test_dsigma_lensing.py` |
| `.npz` storage against ThumbStack's own text output | identical to 1e-15 on the test case |
| Test suites | ThumbStack_kSZ `tsz`: 95 passed (22 before). SimulationStacker `tsz`: 271 passed (261 before) |
| Diff of existing tracked files against `pre-tsz-20261109` | empty in both repos |
| Objects stacked | 436,690 for LRG bin 1, as the kSZ |
| Random-position null, 8 maps × 2 samples | jackknife PTE 0.18–0.92 (LRG) and 0.075–0.82 (BGS); none below 0.01 |

One null is borderline under the bootstrap only: BGS on `nilc-cib_b1.6_T24.0` has a bootstrap PTE
of 0.009 and a jackknife PTE of 0.075. The bootstrap assumes the random and data catalogues are
independent and underestimates the outer-bin errors (below), so the jackknife is the reference.

## LRG bin 1

$\langle\Delta y\rangle$ in units of $10^{-8}$ for the y maps and ΔT in μK for the frequency maps;
jackknife errors; no outlier cut.

| $R_0$ [′] | 1.0 | 1.625 | 2.25 | 2.875 | 3.5 | 4.125 | 4.75 | 5.375 | 6.0 |
|---|---|---|---|---|---|---|---|---|---|
| `nilc-fid` | −2.84 | −1.17 | 1.31 | 2.64 | 2.87 | 2.83 | 2.52 | 2.24 | 2.00 |
| error | 0.23 | 0.19 | 0.19 | 0.20 | 0.21 | 0.19 | 0.21 | 0.21 | 0.21 |
| `nilc-cib_b1.6_T10.7` | 0.40 | 1.35 | 2.55 | 3.09 | 2.71 | 1.96 | 1.32 | 0.85 | 0.57 |
| `nilc-cib_b1.6_T24.0` | 0.13 | 1.12 | 2.56 | 3.35 | 3.18 | 2.69 | 2.30 | 2.01 | 1.83 |
| `nilc-cib-dbeta_b1.6_T10.7` | −3.20 | −0.98 | 2.85 | 3.01 | 1.46 | 2.24 | 3.35 | 2.30 | 1.50 |
| `nilc-cib-dbeta_b1.6_T24.0` | −2.67 | −0.41 | 3.27 | 3.49 | 2.02 | 2.57 | 3.39 | 2.28 | 1.43 |
| route S, level 1 | 0.26 | 0.43 | 1.41 | 1.87 | 1.92 | 1.92 | 1.77 | 1.50 | 1.53 |
| error | 0.16 | 0.15 | 0.14 | 0.15 | 0.17 | 0.20 | 0.23 | 0.26 | 0.29 |
| f090 [μK] | 0.023 | 0.008 | −0.044 | −0.060 | −0.066 | −0.068 | −0.066 | −0.054 | −0.055 |
| f150 [μK] | 0.141 | 0.099 | 0.039 | 0.001 | −0.010 | −0.014 | −0.014 | −0.013 | −0.016 |
| f220 [μK] | 0.722 | 0.540 | 0.342 | 0.318 | 0.227 | 0.193 | 0.120 | 0.088 | 0.084 |

Route S level 1 here is the joint tSZ + dust fit with passband coefficients and $T_d$ = 20 K.

Significance over the six bins at $R_0 \ge 2.9'$ (jackknife covariance with the Hartlap factor):
15.6σ (`nilc-fid`), 15.5σ and 17.1σ (CIB-deprojected, 10.7 and 24 K), 10.9σ and 13.1σ (CIB+dβ),
14.1σ (route S level 1, from the fit's covariance), 10.2σ (f090 alone). The plan's scaled estimate
for the fiducial map was 6–12σ.

- **Dust is where the filter says it should be.** The fiducial y map is negative in the two inner
  bins and the f150 and f220 stacks are positive there; the f220 dust profile falls from 0.72 μK
  at 1′ to 0.08 μK at 6′ and is still 3σ per bin at the outer edge, so the dust is not only
  central.
- **CIB deprojection fills in the centre but makes the outskirts depend on the assumed
  temperature.** The two β = 1.6 maps agree to 10% inside 3.5′ and differ by 0.57 against 1.83 at
  6′. The dβ maps keep the negative centre and have three times the errors.
- **Route S sits 26–37% below route N** at $R_0 \ge 2.9'$ (amplitude 0.69 of the fiducial map,
  0.74 and 0.63 of the two CIB-deprojected maps).

## BGS

Same units and conventions.

| $R_0$ [′] | 1.0 | 1.625 | 2.25 | 2.875 | 3.5 | 4.125 | 4.75 | 5.375 | 6.0 |
|---|---|---|---|---|---|---|---|---|---|
| `nilc-fid` | −3.78 | −3.29 | −1.22 | 0.04 | 0.75 | 0.94 | 1.02 | 1.08 | 1.00 |
| error | 0.12 | 0.10 | 0.09 | 0.10 | 0.11 | 0.11 | 0.12 | 0.13 | 0.12 |
| `nilc-cib_b1.6_T10.7` | −0.63 | −0.70 | −0.24 | 0.26 | 0.41 | 0.37 | 0.36 | 0.36 | 0.28 |
| `nilc-cib_b1.6_T24.0` | −0.90 | −0.95 | −0.27 | 0.42 | 0.67 | 0.73 | 0.83 | 0.88 | 0.80 |
| `nilc-cib-dbeta_b1.6_T10.7` | −4.65 | −4.47 | −1.58 | −0.21 | −0.49 | 0.12 | 1.17 | 1.13 | 0.77 |
| `nilc-cib-dbeta_b1.6_T24.0` | −4.04 | −3.73 | −1.00 | 0.28 | −0.02 | 0.43 | 1.28 | 1.13 | 0.74 |
| route S, level 1 | −0.89 | −1.27 | −0.78 | −0.24 | 0.00 | 0.09 | 0.22 | 0.28 | 0.24 |
| error | 0.08 | 0.07 | 0.07 | 0.08 | 0.09 | 0.10 | 0.11 | 0.13 | 0.15 |
| f090 [μK] | 0.060 | 0.066 | 0.040 | 0.011 | −0.004 | −0.011 | −0.020 | −0.025 | −0.025 |
| f150 [μK] | 0.154 | 0.120 | 0.060 | 0.023 | 0.002 | −0.008 | −0.013 | −0.020 | −0.023 |
| f220 [μK] | 0.782 | 0.519 | 0.312 | 0.196 | 0.118 | 0.079 | 0.061 | 0.050 | 0.033 |

- **Every map is contaminated inside 3′**, the CIB-deprojected ones included (−6σ to −9σ in the
  two inner bins). f090 is positive out to 2.9′ (up to 20σ per bin). At 1′ it is 0.077 of the f220
  value, and the f090 beam suppresses a central source by a further factor 4.6 relative to f220, so
  the source itself is about 0.35 of its 220 GHz brightness at 90 GHz, against 0.11–0.15 for a
  β = 1.6 modified blackbody (my arithmetic, ignoring the tSZ decrement, which makes the excess
  larger). Radio emission is the obvious candidate. This is an inference; no radio catalogue was
  used.
- **A positive signal appears beyond 3.5′**: about $1 \times 10^{-8}$ on the fiducial map (11.3σ
  over the six outer bins), 0.3–0.4 on the 10.7 K deprojection, 0.7–0.9 on the 24 K one, and
  0.2–0.3 from route S. The amplitude is set by the foreground treatment, not by the noise.
- 2609.08939 found no NILC detection of its full BGS sample with a 2.7′ CAP. That is consistent
  with what is seen here: the sign change of the fiducial profile is at 2.9′.

## Route S fits

| | LRG bin 1 | BGS |
|---|---|---|
| Level 0 (Appendix C: f220 as dust tracer, β from 90/150 agreement at $R_0 \ge 3'$, joint covariance, passband, 20 K) | β = 3.1 (2.5–3.8), χ² = 3.7 for 4 dof | β = 5.8 (4.8–7.6), χ² = 6.5 for 4 dof |
| Level 1 (joint tSZ + dust in all nine bins, passband, 20 K) | β = 2.69 (2.49–2.90), χ² = 13.3 for 8 dof, PTE 0.10 | β = 3.20 (3.09–3.32), χ² = 26.5 for 8 dof, PTE 0.001 |
| Level 1 across $T_d$ = 10.7, 20, 24 K | β = 2.95, 2.69, 2.65; y changes by less than 1% | y changes by less than 1% |
| Level 1 across coefficient sets (nominal, NILC-nominal, passband) | β = 3.14, 2.58, 2.69; y amplitude 0.90, 0.98, 1 | y amplitude 0.96, 0.98, 1 |

- **The fitted indices are not dust.** Thermal dust has β between about 1 and 2. The level 1 fits
  put the dust at 90 and 150 GHz at 0.05 and 0.21 (LRG bin 1) or 0.03 and 0.17 (BGS) of its
  220 GHz value, where a β = 1.6 modified blackbody at 20 K gives 0.13 and 0.32: the 220 GHz signal
  is 1.5 to 4 times brighter relative to the lower bands than that model. Candidates, none
  tested: the different beams of the three bands (2.1′, 1.4′, 1.0′), which the pilot does not
  match and which make a central source brightest at f220 (next point); the source subtraction of
  the `map_srcfree` coadds acting differently per band; the ACT+Planck f220 passband. Radio does
  not explain it: it adds positive ΔT at 90 and 150 GHz, which this fit would read as more dust in
  the low bands and so a smaller β, while lowering the fitted y. The level 1 χ² is acceptable for
  LRG bin 1 only because β is free.
- **Beam mismatch is large in the inner bins.** The filter's point-source response in the 1′ bin
  is 0.038, 0.105 and 0.175 arcmin⁻² at f090, f150 and f220 (night beams;
  `pilot/beams/tsz_beam_day_night.md`), so the same central source looks 4.6 times fainter at f090
  than at f220 before any spectrum. The level 1 fit in the inner bins is therefore not
  interpretable until the maps share a beam (decision test T16).
- The independent-band covariance of the Appendix C script moves the level 0 β by +0.5 for LRG
  bin 1 (3.6 against 3.1) and −0.9 for BGS (4.9 against 5.8), within the fit's own errors; the y
  profile is unchanged within the errors.

## Phase 0a: the mean of the hILC map through the v2 filter

The existing kSZ per-object filtering restacked with `tsz_uniformweight` (existing driver, outlier
cut on), in μK. Not a y measurement: the hILC map is a CMB map with unknown tSZ and dust weights.

| Sample | 1′ | 2.25′ | 3.5′ | 4.75′ | 6′ | S/N at 1′, 3.5′ |
|---|---|---|---|---|---|---|
| LRG bin 1 | 0.113 | −0.020 | −0.090 | −0.094 | −0.088 | 18.8, −8.9 |
| LRG bin 2 | 0.085 | −0.034 | −0.096 | −0.108 | −0.101 | 17.6, −11.8 |
| LRG bin 3 | 0.059 | −0.040 | −0.084 | −0.091 | −0.089 | 10.8, −9.3 |
| LRG bin 4 | 0.046 | −0.050 | −0.107 | −0.126 | −0.136 | 5.4, −7.6 |
| BGS | 0.146 | 0.053 | −0.027 | −0.048 | −0.062 | 46.7, −5.2 |

The mean temperature around the kSZ objects is non-zero at high significance in every sample:
positive in the centre (dust) and negative outside (tSZ). The kSZ estimator weights by velocity,
so this cancels to the extent that the velocities have zero mean (`zeroV`) and are uncorrelated
with the contamination; the size of the mean signal is what a residual correlation would act on.
This bears on the statement at main.tex:953 of the kSZ draft. Comparing it with the kSZ amplitude
itself is a step for the kSZ paper, not done here.

## CAP cross-check

The CAP filter (`diskring`) on the fiducial DR6.02 y map at the LRG bin 1 objects (377,547 after
the mask, which is larger for CAP's outer ring), against the published CAP profile of the
photometric pz1 sample of 2502.08850 (SimulationStacker `data/tSZ/fig4.csv`, column
`pz1_act_dr6_fiducial`), both in $10^{-7}$ y arcmin²:

| $R$ [′] | 1.0 | 1.625 | 2.25 | 2.875 | 3.5 | 4.125 | 4.75 | 5.375 | 6.0 |
|---|---|---|---|---|---|---|---|---|---|
| this work | −1.20 | 0.07 | 4.90 | 10.42 | 15.40 | 20.04 | 24.12 | 28.81 | 32.09 |
| jackknife error | 0.11 | 0.26 | 0.44 | 0.71 | 1.07 | 1.60 | 1.99 | 2.46 | 2.90 |
| 2502.08850 pz1 | −1.26 | 0.47 | 5.76 | 12.41 | 19.76 | 26.66 | 31.77 | 36.30 | 38.93 |
| published error | 0.11 | 0.26 | 0.44 | 0.73 | 1.08 | 1.53 | 1.98 | 2.47 | 2.91 |

The shape matches, including the negative first aperture, and the errors are the same size. The
amplitude here is 0.75–0.85 of the published one from 2.25′ out, 1.4–3.0σ per aperture (the
apertures are strongly correlated, so these are not nine independent deviations). The two differ
in sample (spectroscopic 0.4 < z < 0.6 against photometric pz1) and in y map (DR6.02 against the
earlier internal map `ilc_SZ_yy.fits`), so a difference of this size is not a failed check, but it
is not explained either. Running the old pz1 catalogue through the new driver on both maps would
separate the two causes (two filtering runs).

## Decision tests informed by the pilot

Criteria as in `docs/tsz_decision_tests.md`.

| Test | Result | Verdict |
|---|---|---|
| T1 outlier cut | Removes 0–3 of 436,690 (LRG) and 0–12 of 1,633,126 (BGS) objects per map; amplitude ratio 1.000; largest shift 0.02σ | Does not matter. "None" is the default; informed |
| T2 dust temperature | Level 1 y moves by less than 1% and 0.4σ across 10.7, 20, 24 K; β moves by 0.3 | Does not matter for y; informed |
| T3 band coefficients | Nominal against passband: y amplitude 0.90 (LRG), 0.96 (BGS), up to 2.2σ per bin. NILC-nominal against passband: 0.98 | Matters (criterion 1). Nominal 90/150/220 GHz is not good enough; the passband convention itself is unverified |
| T4 covariance, fit range | Independent against joint covariance: level 0 β +0.5 (LRG), −0.9 (BGS), within its errors; y unchanged. Core against outskirts not run | Joint is the default. The core fit waits for a common beam |
| T5 error estimate | Jackknife over bootstrap error: 0.97–1.28 (LRG, y maps), 0.95–1.40 (LRG, frequency maps), up to 1.31 and 1.66 for BGS; largest in the outer bins | Matters (above 10%). Jackknife is the default; informed |
| T6 day and night beams | Point-source response at $R_0 \ge 3'$: up to 3.8 / 3.3 / 2.3% (f090 / f150 / f220) with the day beams rescaled to the night ones, 4.7 / 10.5 / 12.6% with their absolute response; up to 31% in the inner bins | Open. An upper bound if the coadds were reconvolved to the night beams, which is not verified. T8 (night-only coadds) resolves it |

## What is not established

- Which route is right. The 26–37% gap for LRG bin 1 and the factor of several for BGS are
  foreground systematics, larger than the statistical errors, and the pilot cannot attribute them.
  The untested alternatives that bear on it most are the radio split (T15), `map` against
  `map_srcfree` (T7), a common beam (T16) and night-only coadds (T8).
- Whether the day+night coadds carry the night beams (approximation A1), and which passband
  convention is right (A2; `rj` against `intensity` moves the f220 tSZ coefficient from +0.014 to
  +0.078).
- Anything about the tSZ/kSZ or tSZ/lensing ratios: no ratio was formed, no beam factor $B_C(y)$
  was computed, and the simulations have not been run through the filter on y maps (only the units
  were settled: SimulationStacker returns $\langle\Delta y\rangle \times f$, f = 1.0003–1.0074).
- The inner two bins, on any map: they are foreground-dominated on both samples.

## Where the numbers are

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`.

- Per-object filtering: `$TSZ/spec_Y3_DSigma_lensing/{map_tag}/kszmask/{data,random-s1}/full_no_src_with_cluster_mask/{cat}/DSigma_lensing_filtering.npz`
- Stacks and covariances: `$TSZ/stacks/pilot_{LRG_z1,BGS}_DSigma_lensing/{cat}_{positions}_{selection}.npz`
- Tables, SED fits and figures: `$TSZ/pilot/pilot_{LRG_z1,BGS}_DSigma_lensing/` (`snr_*.md`, `sed_*.csv`, `sed_*.npz`, `routes_*.png`, `bands_*.png`, `profiles_*.png`)
- The tables of this file: `$TSZ/pilot/digest/pilot_digest.txt`, `pilot_digest_sed.txt`,
  `pilot_digest_outer.txt`, `pilot_digest_cap.txt`, made by `$TSZ/pilot/digest/pilot_digest.py` and inline scripts
  recorded in the session (bins at $R_0 \ge 2.9'$, amplitude ratios)
- Phase 0a: `$TSZ/hilc_meanT/[CIGALE/]full_no_src_with_cluster_mask_zeroV/{cat}/DSigma_lensing_tsz_uniformweight_measured.txt`
- Beam check: `$TSZ/pilot/beams/tsz_beam_day_night.md`
- Job logs: `/pscratch/sd/r/rhliu/logs/tsz-*.log`, `tsz_{filter,stack,summary,0a}_*.log`
