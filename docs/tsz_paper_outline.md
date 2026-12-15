# Paper outline: the thermal SZ of DESI galaxies with the lensing-matched filter

*Outline, 2026-12-14. It follows the shape the paper would have: title, abstract, introduction, then one block per section
with its claims, the numbers that carry them and its figures. **Every number is provisional** and comes from
`docs/tsz_project_summary.md` ("the summary"), where each is traced to an output table. References are given as the arXiv
identifiers recorded in the summary and have **not been checked against the papers**. The box at the end lists what has to
be decided or done before each section can be drafted. Figures are existing diagnostic figures, not paper figures.*

**Working title.** The thermal Sunyaev-Zel'dovich effect of DESI galaxies measured with their kinematic SZ and lensing
filter: a pressure deficit inside the haloes, and what limits its interpretation

---

## Abstract (draft)

We measure the thermal Sunyaev-Zel'dovich (tSZ) effect of DESI spectroscopic luminous red galaxies (LRG; four redshift
bins, 0.4 < z < 1.1) and Bright Galaxy Survey galaxies (BGS) by stacking ACT DR6 Compton-y maps, with the same galaxies,
mask and lensing-matched filter as the kinematic SZ (kSZ) and galaxy-galaxy lensing measurements of the same samples. The
tSZ is detected at 7.0–14.3σ per sample. Compared with FLAMINGO mock samples that reproduce the lensing, the Compton-y at
2.9–6′ is 0.30–0.45 of the simulated one in the three lower LRG bins, while the kSZ optical depth of the lowest bin
agrees. A version of the filter with a central hole of 1.96′, about R500c of the hosts that dominate the signal, locates
part of the deficit: for the lowest LRG bin the signal the hole removes is at 0.23 ± 0.02 of the simulation in y and
0.87 ± 0.14 in optical depth. Fitting the 90, 150 and 220 GHz stacks, dust of any spectral index leaves that central y at
or below 0.71 of the simulation; the bound holds with radio emission at its 2σ limit and is lost only if the radio
amplitude is left free. The same central y component is present in all four LRG bins, where the optical depth cannot test
it or is itself low; in BGS the central signal is dominated by a foreground. Outside the hole the lowest LRG bin is at
0.54–0.95 of the simulations over mock samples the lensing cannot tell apart, and in 5–15′ apertures it agrees with them
(0.88–1.18). The ratio of y to optical depth gives a gas-mass-weighted temperature of 0.46 ± 0.16 keV for that bin, against
0.8–1.6 keV simulated. We conclude that, where it can be tested, the thermal pressure within about R500c of LRG haloes is
lower than in simulations calibrated on gas fractions while the gas is present, that the deficit outside is not separable
from the choice of mock sample with lensing alone, and that for the lowest bin it is gone by 10–15′.

---

## 1. Introduction

**What the section does.** Sets up three probes of the same galaxies and one question.

- Lensing gives the total mass around galaxies, the kSZ the gas mass (optical depth τ), the tSZ the gas pressure
  (Compton-y). With one filter on one set of galaxies, m_e c² ⟨Δy⟩/⟨Δτ⟩ is a gas-mass-weighted electron temperature, with
  no density model, no hydrostatic assumption and no X-ray selection, at group scales where feedback acts.
- The kSZ measurements of DESI galaxies find gas more extended than the dark matter and prefer strong feedback
  (arXiv:2407.07152, 2503.19870, 2604.19744, 2604.19745; with HSC lensing, arXiv:2609.22466, the companion measurement this
  paper builds on). Feedback that moves gas should also change how hot it is: simulations calibrated on gas fractions make
  a definite prediction for the temperature.
- Prior tSZ work: a deficit at small radii for photometric DESI LRGs against TNG (arXiv:2502.08850) and against FLAMINGO
  with lensing-matched samples (arXiv:2608.00164); tSZ-derived optical depths for DESI DR1 spectroscopic samples and a
  radio bias (arXiv:2609.08939); the joint tSZ and kSZ of CMASS (arXiv:2009.05557, 2009.05558); the sensitivity of the
  stacked tSZ to satellites and massive hosts (arXiv:2603.04397).
- What is new here: y, τ and ΔΣ on the same spectroscopic objects through one filter; a central-hole filter applied
  identically to data and simulations, which separates the halo interior from its outskirts and from a source at the
  galaxy; an explicit spread of lensing-calibrated mock samples as the systematic of the comparison; a comparison at
  5–15′ without a dust model.
- Not claimed: the first tSZ + kSZ temperature, the first DESI spectroscopic tSZ stack, or a feedback constraint.
- The questions, in order: is the tSZ detected cleanly; does it agree with simulations whose mock samples fit the lensing;
  where it does not, is that a foreground, the mock sample, or the gas.

## 2. Data

Short, mostly by reference to the companion paper.

- **Galaxies.** DESI Y3 LRG in four bins (0.40–0.60, 0.60–0.80, 0.80–0.95, 0.95–1.10) and BGS (z < 0.5): the catalogues
  and stacking mask of the kSZ measurement. Stacked at 1–6′: 436,690, 671,923, 535,470, 218,030 and 1,633,126 objects (73%
  of each catalogue); at 5–15′: 16.5% of each catalogue. One table.
- **Maps.** ACT DR6 NILC y maps (fiducial and CIB-deprojected; a family of nine for the systematics); ACT+Planck 90, 150
  and 220 GHz maps at a common beam; Planck 353–857 GHz; the CMB map of the kSZ measurement.
- **Lensing.** HSC Y3, lensing v2.1, through the same radial bins; also in six stellar-mass bins.
- **Random positions.** Two disjoint sets, five times the data; every tSZ number is data minus random.
- **Simulations.** FLAMINGO L1_m9, fgas−8σ and Jet fgas−4σ, and IllustrisTNG300-1, with y, τ and matter maps.

## 3. Methods

- **3.1 The v2 filter (`DSigma_lensing`).** The lensing estimator applied to a map: mean inside R minus the value at R,
  averaged over each lensing bin, nine bins at 1–6′. All sums are over the six bins with centres R0 ≥ 2.875′.
- **3.2 The central-hole v2 filter (`DSigma_lensing_hole`).** The same with zero weight inside r_h = 1.96′ (2.59′ as a
  check). Definitions used throughout: the *fraction kept* (hole sum over no-hole sum) and the *inner part* (no-hole sum
  minus hole sum: what the hole removes). A point source at the galaxy leaks 4% past the hole at the y maps' beam. State
  plainly that 1.96′ (0.74 Mpc at z = 0.5) is about R500c of the hosts that dominate y: the hole removes the halo
  interior, not only the galaxy.
- **3.3 Wide apertures.** The CAP (`diskring`) and the central-hole CAP (`diskring_hole`) at 5–15′, native resolution, no
  dust model.
- **3.4 Optical depth and temperature.** τ from the velocity-weighted kSZ with the companion paper's constants; the
  temperature from the ratio of sums and from a profile fit, with a joint y–τ jackknife.
- **3.5 Errors.** Jackknife over 100 sky patches (200 at 5–15′), joint across maps, filters and probes; Hartlap factor on
  every inverse.
- **3.6 Simulated samples.** The same filters on the simulated maps at the same beam. Mock galaxies by abundance matching
  at the density that fits the lensing ("the standard sample"), with variants each refitted to the lensing (scatter,
  host-mass caps, centrals only, an HOD) and the data's cluster mask sized to each filter's reach. A sample is
  *lensing-consistent* if it fits the lensing and its τ agrees with the data. **The spread over these samples is the
  systematic of every comparison** (the adopted treatment; no prior on the satellite content is imposed).

## 4. Results: the measurement

All five samples in every table. Figure 1 (profiles), Figure 2 (temperature).

**4.1 Detection and profiles.** The two innermost bins are negative on the fiducial map in every sample (dust at the
galaxy), which is why sums start at 2.875′. The signal follows stellar mass; the 220 GHz signal does not.

**4.2 What the central hole does to the data.** The LRG bins keep 0.58–0.67 of their y outside the hole and 0.09–0.32 of
their 220 GHz signal. BGS keeps *more* than its no-hole y on the fiducial map: the part removed is negative (5.9σ), a
foreground at the BGS galaxies.

**4.3 Wide apertures.** Detected for LRG 1 and BGS only; no τ at these apertures.

**4.4 Temperature.** With the v2 filter the ratio includes whatever lowers y at the centre. y and τ are nearly
uncorrelated (|ρ| ≤ 0.23), so the errors are those of τ. Removing the centre raises the BGS value by 0.21 ± 0.07 keV and
does not change the LRG ones significantly (LRG 1: +0.15 ± 0.17 keV).

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Detection, v2 filter, fiducial map | 14.0σ | 14.3σ | 11.0σ | 7.5σ | 7.0σ |
| Summed y (10⁻⁷) | 1.45 | 1.30 | 1.07 | 1.23 | 0.41 |
| Fraction of y kept by the 1.96′ hole | 0.669 ± 0.019 | 0.635 ± 0.018 | 0.581 ± 0.031 | 0.623 ± 0.031 | 1.296 ± 0.086 |
| τ detection, v2 filter | 2.9σ | 1.1σ | 2.6σ | 1.4σ | 3.9σ |
| k_B T_eff, v2 filter (keV) | 0.46 ± 0.16 | not quotable | 0.41 ± 0.16 | 0.63 ± 0.46 | 0.21 ± 0.07 |
| k_B T_eff, 1.96′ hole (keV) | 0.61 ± 0.33 | not quotable | 0.46 ± 0.27 | 0.73 ± 0.82 | 0.41 ± 0.14 |
| CAP, 5–15′ (10⁻¹² sr) | 3.64 ± 0.68 | 1.38 ± 0.54 | 1.69 ± 0.63 | 0.55 ± 0.93 | 2.02 ± 0.34 |

![y profiles](tsz_project_summary_figs/fig01_profiles_routes.png)

*Figure 1. Compton-y profiles of the five samples with the v2 filter: the two y maps (top) and the three-band fit
(bottom). For the paper: one panel per sample, the hole-filter profiles added.*

![Temperature with joint errors](tsz_paper_outline_figs/teff_joint.png)

*Figure 2. k_B T_eff from the ratio of sums for the three filters, with the independent, joint-jackknife and linearised
errors; crosses mark τ below 3σ. LRG 2 is off scale: its τ sum is at 1.1σ.*

## 5. Results: comparison with simulations

Figure 3 (central component), Figure 4 (mock samples), Figure 5 (scale).

**5.1 With the v2 filter** the y is well below the standard sample in every sample, while τ is not low for LRG 1 and BGS.

**5.2 The central component.** The data keep more y outside the hole than any simulated sample (LRG 1: 0.669 against
0.28–0.52). The inner part is at about a fifth of the simulation in y in every LRG bin. For LRG 1 the inner τ is at
0.87 ± 0.14: something inside about R500c lowers y and leaves τ alone, which a broader gas profile or miscentring would
not do. For LRG 3 the inner τ is low too (0.45 ± 0.10); LRG 2 and LRG 4 have no usable τ. For BGS the inner y is negative.

**5.3 Outside the hole.** The ratio rises for every sample and is flat with radius, but its value depends on the mock
sample: the host-mass content that sets y (satellites of hosts above 10¹⁴ M☉ are 3% of the standard sample and carry
about half of its y) is not fixed by the lensing. The paper quotes the range, not a number.

**5.4 At 5–15′**, with a cluster mask matched to the apertures, LRG 1 and BGS reach the simulations; LRG 2 does not; LRG 3
depends on the y map; LRG 4 is not detected. The objects kept at these apertures give the full sample's ratio at 1–6′,
so the rise is with scale and not with the selection.

Data over FLAMINGO L1_m9, fiducial y map (the standard sample unless a range is given):

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Status of the standard sample | lensing-consistent | calibrated, fails the stricter lensing rule; no τ test | fits the lensing; τ low | not calibrated | excluded by the lensing |
| y, v2 filter | 0.38 ± 0.03 | 0.36 ± 0.03 | 0.30 ± 0.03 | 0.43 ± 0.06 | 0.14 ± 0.02 |
| y, outside the 1.96′ hole | 0.54 ± 0.04 | 0.61 ± 0.05 | 0.54 ± 0.07 | 0.79 ± 0.12 | 0.31 ± 0.03 |
| the same, range over lensing-allowed samples | 0.54–0.95 | 0.62–1.08 | 0.53–0.66 | 0.77–1.18 | 0.37–1.16 |
| y, inner part | 0.23 ± 0.02 | 0.21 ± 0.02 | 0.18 ± 0.02 | 0.24 ± 0.04 | −0.10 ± 0.02 |
| τ, inner part | 0.87 ± 0.14 | – | 0.45 ± 0.10 | – | 0.74 ± 0.15 |
| y at 5–15′, CAP → 1.96′ hole | 0.91 ± 0.17 → 1.13 ± 0.24 | 0.42 ± 0.16 → 0.46 ± 0.23 | 0.50 ± 0.19 → 0.63 ± 0.28 | 0.17 ± 0.29 → 0.06 ± 0.41 | 0.74 ± 0.13 → 0.90 ± 0.16 |

(The LRG 1 and BGS ranges are over three FLAMINGO runs; the others over L1_m9 samples that pass the lensing criteria
alone. The 5–15′ row uses the like-for-like sample of each bin, a capped sample for LRG 2 and BGS.)

![Central component](tsz_project_summary_figs/fig22_central_component.png)

*Figure 3. The part of the signal removed by the 1.96′ hole, data over simulation, in y on the two maps and in τ, per
sample; grey bars: y outside the hole.*

![Mock samples, LRG 1](tsz_project_summary_figs/fig16_hole_variants_LRG_z1.png)

*Figure 4. LRG 1: data over simulation for every mock sample, three FLAMINGO runs, with the v2 filter and both holes.
Filled markers are lensing-consistent. For the paper: reduce to y on one map and τ, and add the other samples as a row
each or in an appendix.*

![Scale dependence](tsz_project_summary_figs/fig21_scale_LRG1_BGS.png)

*Figure 5. Data over simulation in y against radius for LRG 1 and BGS, from the 1–6′ filters to the 5–15′ apertures, with
and without the hole. For the paper: all five samples.*

## 6. Validation and systematics

One section, ordered from the measurement chain to the interpretation. Figure 6 (checks as factors), Figure 7
(foreground bound), Figure 8 (radio).

**6.1 The measurement chain.** ACT clusters through the same pipeline recover the Arnaud et al. pressure profile at
0.994 ± 0.006 over the bins used; the simulated y maps reproduce their halo catalogue to 4–6% above 10¹⁴ M☉; a kSZ
estimator run on the simulations as on the data returns 1.02–1.13 of the true τ. An independent recomputation from the
per-object files reproduces the LRG 1 and LRG 3 sums to parts in a million and the errors to about 10%. None of these
approaches the factor of 2.2–3.3 of section 5.1.

**6.2 Dust.** (a) No tested change of dust treatment raises the LRG y by more than about 20% at 1–6′: maps that deproject
the CIB and its first moment, a dust spectrum anchored on Planck 353–857 GHz, a split by dust proxies at fixed stellar
mass. (b) The fiducial map carries 10–19% more dust leakage than the CIB-deprojected one, inside the hole. (c) **A bound
on the inner part** from the three bands, for stated families:

| Inner y over the simulation | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| tSZ + dust, within the dust index the bands allow | ≤ 0.50 | ≤ 0.31 | ≤ 0.31 | ≤ 0.45 | fit not usable |
| tSZ + dust, any index in 0–3.5 | 0.71 | 0.56 | 0.47 | 0.65 | 0.36 |
| + radio at its 2σ limit (steep / flat spectrum) | 0.78 / 0.81 | 0.88 / 0.98 | 0.72 / 0.80 | 0.98 / 1.10 | 0.96 / 1.34 |
| radio amplitude free | no limit | no limit | no limit | no limit | no limit |

Dust alone cannot close the central gap in any sample. With radio at its 2σ limit the centre stays below the simulation
for LRG 1–3. With the radio amplitude free, three bands set no limit, so the bound is conditional and must be worded so.
Outside the hole the bands do not constrain the dust index.

**6.3 Radio.** Removing galaxies with an NVSS source within 1′ or 2.1′ lowers y (LRG 1 at 2.1′: −13% at 3.0σ with the v2
filter, −22% at 4.5σ under the hole), in every sample under the hole. The random positions must carry the same cut: with
the full-sample randoms the same 2.1′ cut would appear to raise y by 5–16σ. The headline uses the full sample; the
radio-clean values go in a table for all five samples.

**6.4 The y map.** The CIB-deprojected map gives 4–11% more y than the fiducial one at 1–6′; at 5–15′ the two differ by
4–5σ in the LRG bins, at galaxy positions only. Both are carried through every table.

**6.5 The mock sample.** The spread of section 5.3; the lensing in six stellar-mass bins, which no mock sample fits bin by
bin; the cluster mask (3–12% once the sample is refitted).

**6.6 Conventions.** The mean velocity removed in the kSZ (about 2% on τ for LRG 1 and LRG 3; 10% for BGS under a different zeroing);
the y–τ temperature scales with the velocity-reconstruction coefficient.

![Checks as factors](tsz_project_summary_figs/fig25_checks.png)

*Figure 6. Each check as a factor on data over simulation, against the factor that would close the v2-filter gap (grey).*

![Foreground bound](tsz_paper_outline_figs/foreground_bound_ladder.png)

*Figure 7. y over the simulation for the inner part (left) and outside the hole (right) under each foreground model. Open
markers: fit not usable. The rows without degrees of freedom are grid maxima, not bounds.*

![Radio-clean differences](tsz_paper_outline_figs/radio_clean_differences.png)

*Figure 8. Radio-clean minus full sample for the three filters (rows), the two y maps and the three bands (columns). Blue
and orange: 1′ and 2.1′ cuts with the randoms under the same cut; green: the 2.1′ cut with the full-sample randoms. For the
paper: the two y columns only.*

## 7. Discussion and conclusions

- **What is established.** The detection in five samples; a central y component in every LRG bin; for LRG 1 a central
  deficit in y that τ does not share, which survives dust of any index and radio at its 2σ limit; agreement with the
  simulations at 5–15′ for LRG 1 and BGS.
- **What is not.** A deficit outside about R500c: it is 0.54–0.95 for LRG 1, and lensing-allowed samples reach 1 for LRG 2.
  A temperature deficit outside the hole: τ limits it (0.61 ± 0.33 keV for LRG 1). Any statement about the BGS centre from
  the fiducial map. A recovery at large scales for LRG 2–4.
- **Three readings of the central deficit:** a foreground at the galaxy outside the modelled families; a mock-sample
  effect (it would move τ too, so it is excluded for LRG 1 at the precision of the inner τ); lower pressure at fixed gas
  mass. What each predicts, and how the third sits with the kSZ preference for strong feedback, is the interpretive part
  of the paper and is not worked out in the project documents yet.
- **Against the literature.** The same sign and size as the small-scale deficits of arXiv:2502.08850 and 2608.00164, now
  with τ on the same objects and a located radius; the radio result set beside arXiv:2609.08939; the large-scale
  agreement set beside the CMASS result of arXiv:2009.05558.
- **What would decide it.** A second dust band at arcminute resolution (Simons Observatory); a measurement of the fraction
  of the sample in massive hosts; a lower-noise τ.

**Appendices.** A: the filter weights and the point-source response. B: the lensing-calibrated mock samples and the
lensing in stellar-mass bins. C: the three-band fits and the foreground families. D: per-sample tables for both y maps
and both holes. E: the kSZ conventions.

---

## Before drafting: decisions and work per section

| Section | Needed first | Whose |
|---|---|---|
| Abstract, 4, 5 | Which y map carries the headline (written here on the fiducial map, the CIB-deprojected beside it) | yours |
| 1, 7 | Every reference read against the paper; the companion paper's citation and status; how arXiv:2609.08939 treats random positions under its radio cut | to do |
| 4.4, 6.6 | The mean-velocity convention for the kSZ; the BGS velocity zeroing (10% on the BGS τ; also touches the companion paper) | yours |
| 5, 6.5 | Whether BGS's stellar-mass lensing is run exactly (about 410 GB) or left out of 6.5 | yours |
| 6.2 | The three-band numbers of the earlier results recomputed with small covariance blocks (only the bound of 6.2 c uses them so far); the beam difference between the bands and the simulations (stated, not corrected) | to do |
| 6.3 | A radio-clean sample in the simulations, or a sentence saying there is none | optional |
| 5.3 | The fraction of the sample in or near optical clusters, from an external catalogue: the only route found to narrow 0.54–0.95 | optional, yours to approve |
| All | Paper figures made from the tables (the figures here are diagnostics); the outputs are on scratch and the oldest date from 2026-11-09 | to do |
