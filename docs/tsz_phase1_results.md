# tSZ Phase 1: results

*2026-11-10. Phase 1 of `docs/tsz_plan.md`: the v2 filter (option C, `DSigma_lensing`) on five
samples (LRG bins 1–4, BGS) and 28 maps, at data and random positions, with sub-sample selections,
point-source nulling and multi-frequency fits per map variant. It builds on
`docs/tsz_pilot_results.md` and on decision tests T7–T9 and T15 in `docs/tsz_decision_tests.md`.
Every number traces to a file under "Where the numbers are". Unless stated, a profile is **data
minus random** and errors are jackknife (100 patches). Interpretations are marked as such. No ratio
with the kSZ or the lensing has been formed.*

## Summary

1. **tSZ is detected in every sample at $R_0 \ge 2.9'$**: 6.6σ to 12.5σ on the fiducial y map (data
   minus random; 10.8σ to 16.0σ on the data stacks alone), with
   $\langle\Delta y\rangle \approx 1$–$3 \times 10^{-8}$ for the LRG bins and about
   $1 \times 10^{-8}$ for BGS.
2. **The signal there behaves like tSZ and the 220 GHz signal like dust.** Across the three
   stellar-mass bins of LRG bin 1 the y amplitude is 0.32, 0.47 and 2.2 times the full sample's, on
   the y maps and at f090 alike, while the f220 amplitude stays at 1.1, 0.9 and 1.0. The same holds
   in every LRG bin.
3. **Matching the beams of the three bands fixes the dust index.** With the common-beam maps the
   fitted index for LRG bin 1 is 1.8–1.9 (2.6–2.7 at native beams) and the fit is good in all nine
   bins. The steep indices of the pilot were a beam artefact. For higher redshift the index stays
   high (2.4–3.1) and for BGS it runs to the edge of the grid (3.5): the two-component model still
   fails for BGS.
4. **The two routes agree within about 2σ once the bands share a beam close to the y maps'.**
   With the tapered maps (1.88′; the y maps are at 1.6′) the single-frequency y is 1.13, 0.80,
   1.04, 1.01 and 0.77 of the fiducial y map for LRG bins 1–4 and BGS (errors 0.11–0.21). With the
   2.07′ f090 beam it is lower (0.86, 0.62, 0.78, 0.83, 0.53), as a broader beam would make it,
   and against the 24 K deprojected map lower still (0.47–0.76). This is not yet like for like:
   the y maps have to be put on the same beam.
5. **The deprojected y maps do not agree with each other.** Across the nine y maps the profile
   changes by 5 to 16 times the fiducial map's error per bin for LRG bin 1.
6. **Point-source nulling works.** After removing a beam-shaped central source using the 1′ bin,
   f090 and f150 are decrements in essentially every remaining bin for all five samples, BGS
   included, and f220
   keeps a small positive residual (extended dust).
7. **Radio (NVSS, 1′ cut, random-corrected)** changes the three inner bins by 2 to 19σ and little
   beyond 2.9′ (at most 3σ in one bin), in every sample.
8. **NGC against SGC and DES against non-DES are consistent** (1 of 110 comparisons below a PTE of
   0.01).
9. **One null fails.** Random positions for LRG bin 2 are not consistent with zero at f220 (PTE
   down to 5e-8), and the f220 random stacks are negative in all five samples. See "Checks".

## What was run

| Step | Job | Result |
|---|---|---|
| T7–T9 filtering (LRG bin 1, BGS) | 61084954 | COMPLETED, 1 h 09 min |
| T7–T9 and T15 stacks, pilot recheck | 61086566 | COMPLETED, 40 min |
| Common-beam maps: smoke test; production and validation | 61088666, 61088773 | COMPLETED, 41 s and 3 min |
| Phase 1 filtering, data positions, 4 nodes | 61094823 | COMPLETED, 1 h 15 min |
| Phase 1 filtering, random positions, 4 nodes | 61098529 | COMPLETED, 1 h 20 min |
| Phase 1 stacks and summary | 61108180 | COMPLETED, 20 min |

All interactive QOS, account `desi`. Stacked objects (after the mask): 436,690 / 671,923 / 535,470 /
218,030 for LRG bins 1–4 and 1,633,126 for BGS; random positions as many as the catalogue objects,
seed 1.

**Maps (28 per sample).** Route N: the fiducial DR6.02 y map; `deproj_cib` and `deproj_cib_cibdBeta`
at β = 1.6 (10.7 and 24 K) and at β = 1.2 and 1.8 (10.7 K). Route S, `map_srcfree` coadds at f090,
f150, f220: ACT+Planck day+night (the pilot default), ACT+Planck night, ACT-only day+night, at
native beams; and for the first two, reconvolved to a common beam in two ways: a 1.6′ Gaussian
with a taper at ℓ = 8400–11400 (effective FWHM 1.88′; tag `-cb1.6-t8400-11400`) and the f090 beam
(2.07′, no sharpening; `-cbf090`, used with the native f090).

## Checks

| Check | Result |
|---|---|
| Test suites | ThumbStack_kSZ `tsz`: 199 passed. SimulationStacker `tsz`: 271 passed (unchanged since Phase 0) |
| Diff of pre-existing tracked files against `pre-tsz-20261109` | empty |
| Pilot LRG stack redone with the current code | identical, 9 of 9 files |
| Common-beam maps | no positional shift; flux conserved to 0.3%; output beam within 1–3% of its sidecar (bright sources) |
| Selections against the kSZ split catalogues and mass-bin counts | exact where a reference exists (LRG fields and DES; LRG bin 1 and BGS mass bins) |
| NGC against SGC, DES against non-DES | PTE below 0.01 in 1 of 110 map × sample comparisons (0.008) |
| Random-position nulls, 28 maps × 5 samples | **9 of 140 below a PTE of 0.01** |

**The failing nulls.** Eight are LRG bin 2: the seven f220 maps (native and common-beam; χ² = 27–52
for 9 bins) and `nilc-cib_b1.2_T10.7`; the ninth is BGS on `nilc-cib_b1.2_T10.7`. The f220 maps
share the sky and the positions, so this is one event, not seven. What is systematic is the sign:
the f220 random stack is negative in most bins for every one of the five independent random
catalogues (−0.4σ to −4.4σ per bin), and the β = 1.2 deprojection, the y map most exposed to dust,
is positive in the outer bins for all five. My reading, not tested: the survey selection that
galaxies and randoms share (imaging and dust-extinction vetoes, the source and cluster mask)
correlates with Galactic dust on arcminute scales, so random positions sit in slight local minima
of a dust-bright map. The data share that selection, which is why the measurement is data minus
random. The direct test is a random catalogue drawn before those vetoes. Until then the f220
profiles of LRG bin 2 carry this caveat.

## Profiles

Data minus random, $\langle\Delta y\rangle$ in units of $10^{-8}$. "Route S" is the level 1 fit
(passband coefficients, $T_d$ = 20 K) on the night coadds at the f090 beam.

| $R_0$ [′] | 1.0 | 1.625 | 2.25 | 2.875 | 3.5 | 4.125 | 4.75 | 5.375 | 6.0 |
|---|---|---|---|---|---|---|---|---|---|
| LRG 1, `nilc-fid` | −2.80 | −1.33 | 0.97 | 2.37 | 2.73 | 2.75 | 2.60 | 2.16 | 1.89 |
| LRG 1, `nilc-cib_b1.6_T24.0` | 0.25 | 1.06 | 2.25 | 3.07 | 3.17 | 2.85 | 2.49 | 2.13 | 1.88 |
| LRG 1, route S | 0.17 | 0.66 | 1.41 | 2.07 | 2.37 | 2.30 | 2.03 | 1.79 | 1.75 |
| LRG 2, `nilc-fid` | −1.73 | −0.33 | 1.36 | 2.10 | 2.35 | 2.50 | 2.37 | 1.90 | 1.43 |
| LRG 2, `nilc-cib_b1.6_T24.0` | 1.46 | 2.39 | 2.69 | 2.60 | 2.57 | 2.61 | 2.41 | 1.90 | 1.38 |
| LRG 2, route S | 0.40 | 0.81 | 1.15 | 1.35 | 1.47 | 1.52 | 1.41 | 1.13 | 0.83 |
| LRG 3, `nilc-fid` | −1.25 | −0.12 | 1.32 | 2.04 | 2.03 | 1.84 | 1.49 | 1.20 | 1.14 |
| LRG 3, `nilc-cib_b1.6_T24.0` | 1.54 | 2.33 | 2.52 | 2.50 | 2.33 | 1.85 | 1.33 | 1.16 | 1.25 |
| LRG 3, route S | 0.47 | 0.93 | 1.30 | 1.48 | 1.53 | 1.47 | 1.33 | 1.22 | 1.21 |
| LRG 4, `nilc-fid` | −0.91 | 0.57 | 1.67 | 1.79 | 2.25 | 2.10 | 2.01 | 1.82 | 1.76 |
| LRG 4, `nilc-cib_b1.6_T24.0` | 2.19 | 3.05 | 2.88 | 2.58 | 2.48 | 2.22 | 1.93 | 1.89 | 1.89 |
| LRG 4, route S | 0.45 | 0.87 | 1.23 | 1.48 | 1.64 | 1.71 | 1.80 | 1.99 | 2.22 |
| BGS, `nilc-fid` | −3.82 | −3.33 | −1.33 | −0.07 | 0.75 | 0.93 | 1.01 | 1.02 | 0.98 |
| BGS, `nilc-cib_b1.6_T24.0` | −0.86 | −0.97 | −0.39 | 0.32 | 0.72 | 0.87 | 0.95 | 0.97 | 0.98 |
| BGS, route S | −1.05 | −1.27 | −0.80 | −0.20 | 0.19 | 0.40 | 0.52 | 0.55 | 0.48 |

Route S errors run from about 0.1–0.2 in the first bin to 0.5–0.8 in the last (LRG) and 0.07 to
0.28 (BGS); the y-map errors are about 0.2 per bin for LRG bin 1 (pilot table).

**Significance over the six bins at $R_0 \ge 2.9'$** (χ² against zero with the Hartlap factor):

| Map | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| `nilc-fid`, data minus random | 11.5 | 12.5 | 9.3 | 6.6 | 9.7 |
| `nilc-fid`, data alone | 15.6 | 16.0 | 14.0 | 10.8 | 11.3 |
| `nilc-cib_b1.6_T24.0`, data minus random | 13.8 | 15.0 | 10.9 | 8.3 | 10.3 |
| f090 night, native, data minus random | 6.6 | 7.3 | 5.5 | 3.9 | 6.6 |

Subtracting a random stack of the same size costs a factor of about √2 in the error; more random
positions would recover most of it.

## Route N: the y-map family

Across the nine y maps the profiles differ by far more than their errors. For LRG bin 1 the range
over the maps, divided by the fiducial map's error, is 16 and 14 in the two inner bins and 5 to 11
beyond 2.9′; the standard deviation over the maps there is $0.4$–$1.0 \times 10^{-8}$ against a
mean of $1.1$–$2.7 \times 10^{-8}$. The other samples are similar (range over error 4 to 19 for
the LRG bins, 6 to 35 for BGS). The β = 1.6, 24 K map and the fiducial map agree best with each
other beyond 2.9′ for LRG bin 1; the dβ maps are the outliers and have about three times the
errors. No y map
can be singled out from this alone.

## Route S: common beam, dust index, comparison with route N

**Dust index.** Level 1 fit on all nine bins, passband coefficients, 20 K; β with χ² for 8 degrees
of freedom:

| Variant | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| default, native beams | 2.59 (13) | 3.36 (5) | 3.49 (4) | 3.50 (5) | 3.13 (16) |
| night, native beams | 2.66 (12) | 3.33 (3) | 3.46 (4) | 3.50 (4) | 3.13 (20) |
| ACT-only, native beams | 2.73 (16) | 3.40 (6) | 3.49 (4) | 3.50 (5) | 3.08 (10) |
| default, tapered 1.6′ | 1.88 (5) | 2.46 (5) | 2.76 (2) | 3.11 (4) | 3.50 (8) |
| night, tapered 1.6′ | 1.79 (5) | 2.53 (3) | 2.61 (2) | 3.14 (3) | 3.50 (9) |
| default, f090 beam | 1.89 (8) | 2.38 (8) | 2.89 (10) | 3.10 (3) | 3.50 (6) |
| night, f090 beam | 1.92 (11) | 2.55 (9) | 2.67 (5) | 3.12 (1) | 3.50 (7) |

The fit's β grid ends at 3.5, so "3.50" means the fit ran into the edge. With matched beams the
index for LRG bin 1 is that of ordinary dust; it rises with redshift and is unconstrained from
above for LRG bin 4 at native beams and for BGS with matched beams. A level 2 fit (a point-like
dust part plus a broad extended part) finds both parts non-zero for LRG bins 1–3 (the extended part
at 3 to 7σ) and no extended part for BGS; its extended shape is a modelling choice.

**Amplitude of the route S y relative to the y maps**, over $R_0 \ge 2.9'$, with the statistical
error at fixed β (a lower bound) and, in brackets, half the range over the dust-temperature grid
and the two coefficient sets:

| Variant | Reference | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|---|
| night, native | `nilc-fid` | 0.84 ± 0.09 (0.05) | 0.65 ± 0.08 (0.03) | 0.74 ± 0.11 (0.03) | 0.82 ± 0.19 (0.04) | 0.41 ± 0.14 (0.03) |
| night, f090 beam | `nilc-fid` | 0.86 ± 0.09 (0.06) | 0.62 ± 0.09 (0.04) | 0.78 ± 0.12 (0.03) | 0.83 ± 0.20 (0.03) | 0.53 ± 0.13 (0.04) |
| night, tapered 1.6′ | `nilc-fid` | 1.13 ± 0.11 (0.08) | 0.80 ± 0.11 (0.05) | 1.04 ± 0.14 (0.05) | 1.01 ± 0.21 (0.04) | 0.77 ± 0.15 (0.04) |
| night, f090 beam | `nilc-cib_b1.6_T24.0` | 0.76 ± 0.08 (0.06) | 0.52 ± 0.06 (0.04) | 0.63 ± 0.09 (0.03) | 0.47 ± 0.09 (0.02) | 0.67 ± 0.14 (0.06) |
| ACT-only, native | `nilc-fid` | 0.76 ± 0.10 (0.05) | 0.60 ± 0.09 (0.03) | 0.70 ± 0.13 (0.03) | 0.76 ± 0.20 (0.04) | 0.52 ± 0.14 (0.01) |

The day+night variants are within the errors of the night ones. Reading: with the tapered maps,
whose beam is closest to the y maps', every sample is within about 2σ of 1 relative to the
fiducial y map (LRG bin 2 and BGS on the low side). The amplitude falls as the common beam
broadens (2.07′ rows), which is expected: the y maps keep their 1.6′ beam, and this filter's
response to a compact profile changes with the beam. Relative to the 24 K deprojected map the
single-frequency y is lower in every sample. So the routes are consistent at the 10–20% level
for the fiducial map and not for the deprojected one, and a like-for-like number needs the y maps
reconvolved to the same beam (next steps).

## Radio and point-source nulling

**Radio.** With the 1′ NVSS cut applied to data and to randoms, the fiducial y map changes by +0.9,
+0.9 and +0.55 (×10⁻⁸) in the three inner bins for LRG bin 1 (11σ, 11σ, 7σ) and by less than 1.5σ
from 2.9′ to 4.8′; the last two bins fall by 2 to 3σ. LRG bins 2–4 and BGS follow the same pattern
(inner bins up by 2 to 19σ; beyond 2.9′ at most 3σ in a single bin). At f090 the inner bins move down by the
corresponding amounts. The centre stays negative on the fiducial y map in every sample: NVSS
sources are part of the central contamination, not all of it.

**Nulling.** Forming $x_i - (p_i/p_1)\,x_1$ with each map's own point-source response removes a
central unresolved source of any spectrum. For LRG bin 1 on the fiducial y map it gives 1.5, 2.9,
3.6, 3.6, 3.3, 3.1, 2.5, 2.2 (×10⁻⁸) in bins 2–9; at f090 night −0.01 to −0.08 μK and at f150
−0.01 to −0.04 μK, decrements throughout, where the raw f150 profile was positive out to 2.5′. For
BGS the nulled f090 and f150 profiles are −0.01 to −0.05 μK and −0.01 to −0.04 μK: a tSZ-like
decrement at both frequencies in a sample whose raw profiles were positive inside 3′. The nulled
f220 profile stays positive (0.08–0.19 μK for LRG bin 1, 0.02–0.07 μK for BGS), the extended dust.
The nulled combination is a different statistic from the profile (it subtracts a share of the 1′
bin's signal), to be compared with models and simulations through the same linear operation.

## Sub-samples

**Stellar-mass bins** (thirds of each sample; amplitude over $R_0 \ge 2.9'$ relative to the full
sample, on random-corrected vectors):

| Sample, map | lowest third | middle third | highest third |
|---|---|---|---|
| LRG 1, `nilc-fid` | 0.32 ± 0.11 | 0.47 ± 0.10 | 2.23 ± 0.14 |
| LRG 1, f090 night | −0.04 ± 0.23 | 0.45 ± 0.17 | 2.60 ± 0.29 |
| LRG 1, f220 night | 1.07 ± 0.13 | 0.86 ± 0.11 | 1.05 ± 0.12 |
| LRG 2, `nilc-fid` | 0.33 ± 0.10 | 0.69 ± 0.07 | 1.98 ± 0.11 |
| LRG 3, `nilc-fid` | 0.55 ± 0.13 | 0.70 ± 0.10 | 1.77 ± 0.13 |
| LRG 4, `nilc-fid` | 0.30 ± 0.20 | 0.98 ± 0.15 | 1.72 ± 0.23 |
| BGS, `nilc-fid` | 0.49 ± 0.14 | 0.97 ± 0.10 | 1.54 ± 0.16 |
| BGS, f220 night | 0.96 ± 0.09 | 0.77 ± 0.10 | 1.27 ± 0.10 |

The y amplitude rises steeply with stellar mass in every sample, by a factor of about 7 between
the outer thirds of LRG bin 1, while the 220 GHz amplitude does not. With the mean masses of the
kSZ draft's `tab:mass_bins` (log M* = 11.09 and 11.58) that is a slope of about 1.7 ± 0.3 in
ln y against ln M* (my arithmetic, indicative; no halo masses are involved). This is direction D
of the plan and the cleanest internal evidence that the outer-bin signal is tSZ.

**NGC against SGC, DES against non-DES**: consistent on all eleven core maps and five samples
(PTE 0.008 to 0.99; one below 0.01 of 110).

**Redshift.** The amplitude of the fiducial y map's profile relative to LRG bin 1's, over
$R_0 \ge 2.9'$: 0.86 ± 0.07, 0.67 ± 0.08 and 0.81 ± 0.13 for LRG bins 2–4 and 0.20 ± 0.05 for
BGS. These are at fixed angle, so they mix the samples' masses with the angular size of a halo.

## What is not established

- **Route agreement at better than 10–20%**, and why the deprojected y maps sit above the
  single-frequency y. Needs the y maps at the single-frequency beam.
- **Which y map.** The spread over the family is 16–50% of the mean signal between 2.9′ and 5.4′
  for LRG bin 1, and more at the outer edge.
- **The f220 random-position offset** and the failed null of LRG bin 2 (above).
- **Night or day+night, ACT-only or ACT+Planck.** The fitted y agrees between night and day+night
  within errors everywhere; ACT-only is lower for LRG bins 1 and 2 in the outer bins. Night has
  the exact beam; which of ACT-only and ACT+Planck is unbiased is open.
- **BGS.** Detected on the y maps beyond 3.5′ and after nulling at f090 and f150, but the
  two-component fit does not describe it, and the route S amplitude is half the y maps'.
- **Radio below the NVSS limit** (about 2.5 mJy at 1.4 GHz), and extended dust, which the nulling
  does not remove.
- **Anything about the kSZ or lensing ratios, beam factors $B_C(y)$, or simulations.**

## Next steps, in the order I would take them

1. Reconvolve the fiducial and one or two deprojected y maps to the f090 beam and filter them
   (one transform per map, about ten node-minutes of filtering per map for the five samples), then
   repeat the route comparison like for like.
2. Random catalogues drawn before the survey vetoes, or a larger random set, to settle the f220
   offset and to shrink the data-minus-random error.
3. Phase 2 of the plan: simulated y maps through the same filter, including the nulled
   combination, for the beam factors.
4. Then the tSZ/kSZ ratio (direction B), in stellar-mass bins, since the mass dependence is steep.

## Where the numbers are

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`.

- Summary tables and figures: `$TSZ/phase1/summary/` (`README.md` describes each; `nulls`,
  `significance`, `route_n_spread`, `route_s`, `route_s_amplitude`, `route_s_commonbeam`,
  `sel_consistency`, `redshift_trend`; per sample `profiles`, `route_s_y`, `nulled`, `sel_radio`,
  `sel_mass`; `profiles_routes.png`, `variants.png`, `selections.png`)
- Stacks and covariances: `$TSZ/stacks/phase1_{sample}_DSigma_lensing/`, `phase1_sel_{sample}_DSigma_lensing/`
- Per-object filtering: `$TSZ/spec_Y3_DSigma_lensing/{map_tag}/kszmask/{data,random-s1}/full_no_src_with_cluster_mask/{cat}/`
- Common-beam maps and their beams: `$TSZ/maps/common_beam/`; validation in `validation/`
- Selections and NVSS: `$TSZ/selections/`, `$TSZ/external/nvss/`
- Decision tests: `$TSZ/tests/`, digests in `$TSZ/tests/digest/`
- Job logs: `/pscratch/sd/r/rhliu/logs/tsz-phase1-*.log`, `tsz_filter_phase1_*`, `tsz_stack_phase1_*`, `tsz_phase1_summary_61108180.log`
