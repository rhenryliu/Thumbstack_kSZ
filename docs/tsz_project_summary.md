# The tSZ project: thermal SZ of DESI galaxies with the lensing-matched filter

*Third revision, 2026-11-24. Written 2026-11-23 as a reading document: what was done between 2026-11-09 and 2026-11-23, what it shows, and
what it would take to turn it into a paper. The work lives on branch `tsz` (worktrees
`/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz` and `/global/u2/r/rhliu/projects/SimulationStacker-tsz`); the
detailed results documents are in the first worktree's `docs/` and are listed in Appendix C.*

**Status of every number here: provisional.** Nothing has been reproduced outside this one pipeline, most of it ran
in delegated sessions, and several conventions are still open (Appendix A). Interpretations are labelled as such.
The v2 filter is `DSigma_lensing` throughout; the lensing is lensing v2.1.

**Revised later on 2026-11-23** after the advisor's comments: the limits of the dust tests are now stated
(end of section 5.5), a preliminary mass-independent offset in the stellar-mass thirds is reported (section 5.7),
the caption of Figure 4 is corrected for BGS, and the follow-up tests under way are listed in section 8. No earlier
number was changed.

**Second revision, 2026-11-24**, after the follow-up tests: the abstract, the end of section 1, section
4.5 with Figures 4 and 5 (redrawn with a fit guard), the end of section 5.5, a new section 5.7 (the full
mass-differential test), new sections 5.8–5.11 (the central-hole v2 filter, a placeholder for the central-hole CAP,
the further checks, and the advisor's five objections one by one), sections 6–8 and Appendices A, C and D are
rewritten. Figures 15–20 are new. The follow-up results come from three documents on `tsz` (commit `0061d28`):
`tsz_hole_filter_results.md`, `tsz_mass_differential_results.md` and `tsz_followup_checks.md`. One run is still going
(section 5.9). Numbers of the first version that the follow-ups contradict are corrected in place and listed in
Appendix D.

**Third revision, 2026-11-24** (this version), after the wide-aperture run finished: section 5.9 now holds its result
(the central-hole CAP at 5–15′ and ACT resolution, from `tsz_wide_hole_results.md` on `tsz`), and the
statements that waited for it are updated: the abstract, the table at the end of section 5.5, section 5.11 (objections 2
and 4), sections 6–8 and Appendices C and D. No other number was changed.

**How to read this.** Each section opens with a short *Summary*. Reading the abstract and the summaries takes ten
minutes; the body of each section is there when you want the detail. Section 7 (is this a paper?) and section 8
(next steps) are the ones to decide from.

---

## Abstract

We stacked the thermal Sunyaev-Zel'dovich (tSZ) signal of the DESI luminous red galaxies (four redshift bins,
0.4 < z < 1.1) and the Bright Galaxy Survey sample on ACT DR6, with the same filter, galaxies and mask as the kSZ
and galaxy-galaxy lensing measurements of the f_gas paper. The tSZ is detected at 8.7–14.8σ per sample. Dividing it
by the kSZ optical depth gives a gas-mass-weighted temperature of 0.39, 0.49 and 0.47 keV for LRG bins 1, 3 and 4
(bin 2 has no reliable value). Hydrodynamical simulations (three FLAMINGO runs, TNG300-1, Illustris-1), with mock
samples calibrated on the lensing, predict 0.8–1.4 keV: on the fiducial y map the data's Compton-y at 2.9–6′ is
0.30–0.45 of the FLAMINGO runs'. The optical depth τ is close to the simulations for LRG bin 1 (0.83–1.18 over the
lensing-consistent mock samples of three FLAMINGO runs, errors about 0.3) and BGS (0.87–1.23, with caveats), low for LRG bin 3 (0.55–0.63,
errors about 0.2), and not usable for LRG bins 2 and 4 (section 5.11, objection 5). We tried to break this result six ways. The pipeline
recovers known clusters to 0.97–1.00; the simulated y maps match their halo catalogue to 0.96–1.06; a kSZ estimator
run on the simulations as on the data returns 1.02–1.13 of the true optical depth; with Planck 353–857 GHz
anchoring the dust spectrum, the y at these scales changes by under 15%; no lensing-consistent choice of mock sample
brings the data above about 0.65 of the simulations; and the cluster mask that the data carry and the simulations
lacked is a 3–12% effect. In wide apertures (5–15′) the lowest-redshift LRG bin recovers to 0.8–1.3 of the
simulations at a 5′ beam; at ACT resolution, with and without a central hole and with no dust model, it is at 0.9–1.4
of the lensing-consistent samples, with errors of about 0.2 (sections 5.5 and 5.9).

**After the follow-ups asked for by the advisor (2026-11-23/24; provisional).** A version of the filter with a central
hole, which gives zero weight to the sky within 1.96′ or 2.59′ of each galaxy, moved the result; the other tests did not.
For LRG bin 1 the part of the signal that the hole removes is at 0.23 of the simulation in y but 0.87 in τ: a central
component lowers y and not τ, as a foreground at the galaxy would. Outside the hole the data are at 0.54 of the
standard lensing-calibrated sample (0.38 with the filter without a hole), flat with radius, and at 0.54–0.95 over all
lensing-consistent mock samples of three FLAMINGO runs: whether a deficit remains outside 2′ now depends on the mock
sample more than on the filter. The test across six stellar-mass bins rejects the model "data = α × simulation − a
mass-independent offset" for LRG bin 1 (χ² 23.9 for 4 degrees of freedom): data over simulation is a step (0.14–0.20 below
the 60th percentile of stellar mass, 0.53–0.58 above), and the lensing shows that the standard mock sample's mass
dependence is wrong. With an HOD sample fitted to the lensing the same model still fails (χ² 25.1 for 4), with a scale
factor of 0.47 and an offset of 0.31 of the full signal; the hole removes that offset on the fiducial map (0.14 ± 0.13)
but not on the CIB-deprojected one (0.44 ± 0.15). Moment-deprojected y maps (within 16% of the fiducial y), a
Planck-only dust spectrum (under 7% for LRG 1–2, 17–23% for LRG 3–4 and BGS) and a split by dust and star-formation
proxies leave the LRG deficit far from the factor 2.5–3 needed to close it. For BGS the
fiducial y map carries a negative central component (5.9σ) that cancels much of the tSZ: BGS is not interpretable without
the hole. The direct test of the 5–15′ recovery (wide apertures at ACT resolution with a hole) confirms it for LRG bin 1:
at 5–15′ the data are at 0.88–1.43 of the lensing-consistent samples with the matching cluster mask, the ratio rising
with aperture at about 2σ, and the 5′-beam values are reproduced without the beam or the dust model; it rests on 16.5% of
the objects, has no τ, and the two y maps differ there by 4–5σ (section 5.9).

BGS and LRG bin 2 are not robust enough to interpret. One finding bears directly on
the f_gas paper: at that paper's mock-sample density the simulations do not fit the lensing of LRG bin 1. A similar small-scale deficit has been reported for photometric DESI LRGs (Liu et al. 2025; Siegel et
al. 2026); what is new here is the temperature measured on the same spectroscopic objects with one filter, the
validation chain, and now the separation of a central component from the signal outside 2′. In my assessment the
measurement is still the core of a paper for LRG bins 1, 3 and 4, but its headline has changed from "a factor 2.5–3
deficit" to "a central y component that τ does not share, and a deficit outside 2′ whose size depends on the mock
sample". What is missing: a mock sample that fits the lensing across stellar mass
(the HOD sample, now run, does not close the gap), a physical framing, and the decisions of Appendix A.

![Data over simulation in y and tau, before and after each sample variant](tsz_project_summary_figs/figA_data_over_sim.png)

*Figure A (new). Data over simulation for the summed y (left) and optical depth (right) over R0 ≥ 2.875′, five
samples, three FLAMINGO runs, for the standard lensing-calibrated mock sample and three variants. Open markers:
not calibrated on the lensing, or not consistent with it and with the data's τ. The y deficit is in every
sample; the optical depth is not low for LRG 1 and BGS, and is low at 1–3σ for LRG 3 and 4.*

---

## 1. Introduction

> **Summary.** Lensing gives the total mass around the galaxies, kSZ the gas mass, tSZ the gas pressure. With one
> filter on one set of galaxies, tSZ over kSZ is a temperature, with no X-ray selection, at group scales where
> feedback is supposed to matter. The project asks whether the gas that the kSZ sees is as hot as simulations say.

The f_gas paper measures the kSZ optical depth τ and the lensing ΔΣ of DESI galaxies with a filter matched to the
lensing bins (the v2 filter), and reads their ratio as a gas fraction. The tSZ adds the third quantity: the
line-of-sight integral of electron pressure, y. For the same filter on the same galaxies,

  k_B T_eff = m_e c² ⟨Δy⟩ / ⟨Δτ⟩

is a gas-mass-weighted electron temperature of whatever gas the kSZ sees. It needs no density model and no
assumption of hydrostatic equilibrium. Feedback strong enough to move gas out of haloes, which is what the kSZ
measurements point to, should also change how hot and how extended the pressure is; simulations calibrated on gas
fractions make a definite prediction for T_eff.

The work ran in stages between 2026-11-09 and 11-23: a pilot, the five samples with nulls and two foreground
routes, the lensing subsamples, the tSZ/kSZ ratio, the comparison with simulations, and then a chain of checks
aimed at the one surprising result. On 2026-11-23/24 the follow-ups asked for by the advisor were run (sections 5.7–5.11).

**Where the result stands after the follow-ups (provisional).** What did not move: the tSZ detection, the pipeline's
amplitude, and a y below the simulations in every LRG bin on every y map tried, including maps that also deproject
the first moment of the dust spectrum. What moved: part of the deficit sits within about 2′ of the galaxies and lowers
y without lowering τ; removing it with a central hole raises LRG 1 from 0.38 to 0.54 of the standard mock sample. What
remains outside the hole depends on which lensing-consistent mock sample is used (0.54–0.95 for LRG 1), and the lensing
split by stellar mass shows that the standard mock's mass dependence is wrong. Three explanations remain open and are
not yet separated: a foreground at or around the galaxies, the mock samples' satellite and host-mass content, and a
genuine pressure deficit (section 6). For BGS the fiducial y map is dominated by a negative central component.

### 1.1 Context in the literature

> **Summary.** The headline is not new on its own: a thermal pressure deficit of about a factor of two at small
> scales has been reported for photometric DESI LRGs against TNG (Liu et al. 2025) and against FLAMINGO with
> lensing-matched samples (Siegel et al. 2026). What is new here is the temperature measured on the same
> spectroscopic objects with one filter for all three probes, the validation chain, and the recovery at 5–15′.

*From a literature search run on 2026-11-23 by a subagent that opened each record (INSPIRE, and the arXiv page or
text for the closest ones). I have not re-read the papers myself; descriptions are paraphrases, and coverage of
October–November 2026 is incomplete. Check each against the paper before it goes into a draft.*

**Closest prior work.**

| Paper | What it did | What it found |
|---|---|---|
| Siegel et al. 2026, arXiv:2608.00164 (preprint) | Photometric DESI LRGs, ACT DR6 90/150/220 GHz with an SED fit, CAP filter, HSC lensing to match FLAMINGO samples | FLAMINGO L1_m9 over-predicts y by about 2× or more at 1.6′; the strongest-feedback run still over-predicts; better agreement on larger scales. The temperature deficit is inferred with gas densities from other kSZ papers, not measured on the same objects |
| Liu et al. 2025, arXiv:2502.08850 (PRD 112, 083561) | tSZ of photometric DESI LRGs with ACT, 19σ | A large deficit at R < 3′ against TNG |
| Moore et al. 2026, arXiv:2609.08939 (PRD 114, 103513) | DESI DR1 spectroscopic LRG, BGS and clusters; optical depths from the tSZ; masks targets within 10′ of clusters and bright sources | Radio emission biases the tSZ low; the tSZ-derived τ agrees with pairwise kSZ, and is higher when radio-cleaned. No comparison with simulated y, no temperature |
| Schaan et al. 2021, arXiv:2009.05557; Amodeo et al. 2021, arXiv:2009.05558 | Joint tSZ + kSZ of BOSS CMASS with ACT | A temperature comparable to the virial one; non-thermal pressure below 20% inside the virial radius; simulations *under*-predict the pressure at large radii |
| Kadir et al. 2026, arXiv:2603.04397 (preprint) | TNG300 DESI-like LRG mocks | The stacked tSZ is sensitive to the satellite fraction; masking the most massive 2% of haloes lowers it by up to 40% |

**Around it.** The DESI × ACT kSZ papers find gas more extended than the dark matter and prefer strong feedback
(Hadzhiyska et al. 2025, arXiv:2407.07152; Ried Guachalla et al. 2025, arXiv:2503.19870; the DR2 pair
arXiv:2604.19744 and 2604.19745; Liu et al. 2026, arXiv:2609.22466, with HSC lensing). Which FLAMINGO run the kSZ
prefers is disputed between them (arXiv:2609.22466 against the kSZ and X-ray analysis of Siegel et al., arXiv:2509.10455, and Bigwood et
al. 2026, arXiv:2510.15822). At group scale, Y–M below self-similar has been reported repeatedly since the Planck
locally-brightest-galaxy result (arXiv:1212.4131) was reassessed (Le Brun et al. 2015, arXiv:1501.05666; Hill et al. 2018,
arXiv:1706.03753; Pandey et al. 2025, arXiv:2506.07432).

**What this implies for our claims.**
- Do not claim the first tSZ + kSZ temperature (Schaan et al. 2021) or the first DESI spectroscopic tSZ stack
  (Moore et al. 2026).
- State which simulation the "optical depth agrees" statement refers to, since the kSZ literature disagrees on
  the preferred FLAMINGO run. Ours holds after matching each run's sample to the lensing.
- Discuss Moore et al.'s radio result: our radio-cleaned stacks (Figure 2) differ little from the full ones, but
  that was a single NVSS-based cut.
- Amodeo et al. found the opposite sign at large radii for CMASS; our 5–15′ recovery sits between that and the
  inner deficit.
- Kadir et al.'s mask and satellite-fraction sensitivities are the same levers as our sections 5.6; our measured
  mask effect (3–12% after refitting the lensing) is smaller than their 40% at fixed sample, and the comparison
  should be made explicit.

---

## 2. Data

> **Summary.** DESI Y3 spectroscopic LRG (four bins) and BGS, 0.3–2.2 million galaxies per sample, exactly the
> kSZ objects with the kSZ mask. ACT DR6.02 Compton-y maps (nine variants) and 90/150/220 GHz maps; Planck 353, 545,
> 857 GHz added for the dust. Lensing v2.1 from HSC. Five simulations.

**Galaxies.** The stacked objects are those of the production kSZ measurement (`no_src_with_cluster_mask`
catalogues, the kSZ mask):

| Sample | Redshift | Objects | Simulation snapshot |
|---|---|---|---|
| LRG 1 | 0.40–0.60 | 597,109 | z = 0.5 |
| LRG 2 | 0.60–0.80 | 918,354 | 0.75 |
| LRG 3 | 0.80–0.95 | 731,638 | 1.0 |
| LRG 4 | 0.95–1.10 | 297,823 | 1.0 |
| BGS | 0.01–0.50 | 2.22 million | 0.30 (FLAMINGO), 0.26 (TNG) |

Stellar masses (photometric for LRG, CIGALE for BGS) define thirds. Subsamples with HSC source pairs (8.7–9.0% of
each sample, the exact galaxies of lensing v2.1) and with DES Y3 pairs (18.5% of LRG 1, 17.3% of BGS) were stacked
separately.

**Maps.** ACT DR6.02 NILC Compton-y maps: the fiducial one and CIB-deprojected versions (the main one β = 1.6,
T = 24 K), nine in all, at a 1.6′ beam. ACT+Planck night coadds at f090, f150, f220, source-free. Planck PR3 HFI at
353, 545 and 857 GHz, reprojected to the ACT geometry for this work. The kSZ uses the production hILC map and
stacks.

**Masks.** Two ACT masks act on the data: one when the catalogues are built, one when stacking. Both cut holes of
about 6′ radius at ACT clusters (88% of the ACT DR5 clusters in the footprint), and ThumbStack drops any object with
a masked pixel inside its outermost aperture. That the data carry this cluster masking, and the simulated samples
did not, was only recognised on 2026-11-22 (section 5.6).

**Random positions.** Two disjoint sets (`random-s1`, `random-s2`), together five times the data. Every tSZ number
is data minus random.

**Lensing.** HSC Y3, lensing v2.1 (unweighted), with the v2 filter; also in stellar-mass thirds for LRG 1–4 and
BGS (the kSZ-over-lensing ratio files in thirds exist for LRG 1 and BGS only).

**Simulations.** FLAMINGO L1_m9 (fiducial), fgas−8σ and Jet fgas−4σ (1 Gpc boxes), IllustrisTNG300-1, Illustris-1.
SIMBA was left out by decision.

---

## 3. Methods

> **Summary.** Nine lensing-matched bins, R0 = 1–6′; the two inner ones are dust-dominated and every quoted sum uses
> the six bins at R0 ≥ 2.875′. Two independent routes to y (component-separated y maps; a tSZ + dust fit to three
> frequencies). Jackknife errors. The same filter on simulated y, τ and lensing maps, with the mock sample's number
> density fitted to the lensing.

**Filter.** The v2 filter (`DSigma_lensing`) returns, per galaxy and bin, the lensing-bin average of a ΔΣ-like
compensated quantity on 0.25′ stamps: nine bins with centres R0 = 1.0 to 6.0′. Applied to a y map it gives ⟨Δy⟩, a
dimensionless difference of mean Compton-y (the mean inside R minus the mean in the lensing bin, as ΔΣ is built
from Σ); applied to the kSZ it gives ⟨Δτ⟩ the same way. It is differential (compensated), so a galaxy sitting next
to a massive neighbour can contribute negatively. All quoted sums are over the six bins at R0 ≥ 2.875′. A second filter, compensated apertures
(`diskring`, CAP) of R = 5–15′ at a 5′ beam, is used only for the Planck test (section 5.5). Versions of both filters
with a central hole, added on 2026-11-23, are defined in sections 5.8 and 5.9.

**Two routes to y.**
- *Route N:* stack the NILC y maps. The headline uses the fiducial map; the CIB-deprojected map is carried.
- *Route S:* stack f090, f150, f220 at a common beam and fit each bin as tSZ plus one modified blackbody,
  d_b = a_b y + g_b(β, T_d) D, with β free and T_d = 20 K. The 220 GHz band, where the tSZ vanishes, is the lever.

**Errors.** Jackknife over 100 sky patches (200 for the Planck fit), joint across maps and bins, with the Hartlap
factor where a covariance is inverted. The object bootstrap underestimates the errors by up to 40%.

**kSZ and temperature.** τ = T_kSZ / (r_V T_CMB v_los/c) with v_los = 300 km/s and r_V = 0.65 (LRG), 0.64 (BGS), the
f_gas paper's constants. Stacks of a stellar-mass third or a lensing subsample must subtract a mean velocity:
the whole catalogue's or the subset's own. Both are carried (an open decision). T_eff is estimated two ways: a profile-likelihood ratio using both covariances, and the
plain ratio of sums over R0 ≥ 2.875′. Where the two disagree (correlated bins, a profile that changes sign) the
plain sums are the ones to trust; this bit us twice (Appendix D).

**Simulations.** y and τ maps at a 1.6′ beam and the total-matter map through the same filter. Mock galaxies are
chosen by abundance matching on stellar mass, at the f_gas paper's density (5e-4 for LRG, 1e-3 for BGS, in
(Mpc/h)⁻³) or at the density that fits the lensing ("lensing-calibrated"). The beam cancels in y/τ to 1–2%.

Three simulated optical depths appear below. The *direct τ* is the stack of the τ map itself. The *kSZ-style τ*
stacks the simulated kSZ map weighted by each mock galaxy's true velocity. The *data-like τ* weights by velocities
reconstructed from the mock galaxy distribution, as DESI does, and converts with the paper's constants. Unless
said otherwise, "data over simulation in τ" uses the direct τ and plain sums.

---

## 4. Results I: the measurement

> **Summary.** tSZ is detected in all five samples at 8.7–14.8σ. The signal scales with stellar mass like tSZ
> while the 220 GHz signal does not. The two foreground routes agree for LRG bins 1, 3, 4 and disagree for LRG bin
> 2 and BGS. The lensing subsamples give amplitudes consistent with the full samples, except LRG bin 2. T_eff is
> 0.39, 0.49, 0.47 keV for LRG bins 1, 3, 4; bin 2 is not quotable.

### 4.1 Detection and profiles

Over R0 ≥ 2.875′, data minus random, on the fiducial y map: **14.8, 14.8, 12.0, 8.7 and 11.0σ** for LRG bins 1–4 and
BGS, at ⟨Δy⟩ ≈ 1–3 × 10⁻⁸. The two inner bins are negative on the fiducial map in every sample: dust, concentrated
where this filter puts a central source.

![y profiles by route](tsz_project_summary_figs/fig01_profiles_routes.png)

*Figure 1. ⟨Δy⟩ against R0. Top: the fiducial y map (blue) and the CIB-deprojected map (orange). Bottom: y from
the three-frequency fit. The routes converge beyond about 3′ for the LRG bins; BGS is foreground-dominated inside
3′ on every map.*

### 4.2 Is it tSZ?

Across the stellar-mass thirds of LRG bin 1 the y amplitude is 0.32, 0.47 and 2.2 times the full sample's, on the y
maps and at 90 GHz alike, while the 220 GHz amplitude stays at 1.1, 0.9 and 1.0. The Phase 1 results report the
same pattern in the other LRG bins (numbers in `tsz_phase1_results.md`).
The random-position null fails at 220 GHz (a survey-selection offset, also in the independent random set), which
is why everything is data minus random.

![y in stellar-mass thirds](tsz_project_summary_figs/fig02_mass_thirds_y.png)

*Figure 2. y profiles of the full samples (thick), a radio-cleaned version, and the three stellar-mass thirds
(dashed). The highest third carries most of the signal.*

### 4.3 The two routes

At one beam, single-frequency y over the fiducial y map (two beam choices): 0.92 ± 0.12 / 1.08 ± 0.14 (LRG 1),
0.69 / 0.81 (LRG 2), 0.92 / 1.04 (LRG 3), 0.95 / 1.05 (LRG 4), 0.72 / 0.68 (BGS). Matching the beams of the three
bands was essential: it moved LRG 1's dust index from 2.6–2.7 to 1.8–1.9. The nine y maps disagree with each other
by 5–16 times the fiducial error per bin, which is the main unresolved systematic on the data side.

### 4.4 The lensing subsamples

On the HSC galaxies the tSZ is 4.2, 1.6, 3.6, 3.4, 2.8σ (LRG 1–4, BGS), with amplitudes relative to the full sample
of 1.03 ± 0.27, 0.34 ± 0.27, 1.19 ± 0.42, 1.63 ± 0.60, 0.67 ± 0.34: consistent except LRG 2 (2.4σ low). On the DES
galaxies both probes reach 4–5σ per sample.

![DES subsample S/N](tsz_project_summary_figs/fig14_des_subsample_snr.png)

*Figure 3. Signal-to-noise on the DES-paired subsample per map, against what the full sample's amplitude
predicts (black ticks).*

### 4.5 Temperature

k_B T_eff over R0 ≥ 2.875′: **0.39, 0.47, 0.49, 0.47 keV** for LRG bins 1–4 on the fiducial map (0.48–0.61 keV on
the CIB-deprojected map). In every LRG bin the highest stellar-mass third is 3–4 times hotter than the middle
third. LRG bin 2's kSZ profile falls to zero beyond 4′, so its temperature depends on the estimator and is not to be
quoted. BGS has no usable value on the fiducial map.

**Fit guard (added 2026-11-24; provisional).** The temperature is θ = ⟨Δy⟩/⟨Δτ⟩ fitted to the two profiles, with
k_B T_eff = θ m_e c². Since 2026-11-23 the figures draw it only where the fit is usable: θ > 0 and a closed Δχ² = 1
interval (decision S81). On the fiducial map the BGS full sample fails (θ = −0.0111, interval open towards −∞, χ²
45.79 against 45.97 for θ → ∞, 5 degrees of freedom), as do the lowest BGS third (θ < 0), the middle BGS third
(interval open upwards) and the lowest LRG 4 third (θ < 0, open interval). The one BGS value on that map is the highest
third, 0.33 keV (0.27–0.40). The guard does not test goodness of fit: on the CIB-deprojected map the BGS full sample
passes at 0.24 keV (0.19–0.30) with χ² 22.4 for 5 degrees of freedom (PTE 4.5e-4), the y and τ shapes disagreeing, and
the highest BGS third on the fiducial map passes with PTE 0.0027. Source: `tsz_followup_checks.md` section 5
(`$TSZ/ksz_ratio/ksz_ratio_more_randoms.csv`).

![y and scaled tau profiles](tsz_project_summary_figs/fig03_y_tau_profiles_fitguard.png)

*Figure 4 (redrawn with the fit guard; replaces `fig03_y_tau_profiles.png`). y (blue circles) and θτ (orange squares:
the τ profile scaled by the fitted θ), in units of 10⁻⁸, against R0 in arcmin, fiducial y map, data minus random. The
grey band marks the six bins used for the fit. Columns: the full sample and the three stellar-mass thirds (lowest to
highest); rows: LRG 1–4, BGS; the panel titles give k_B T_eff. Where the fit is not usable the orange points are left
out and the panel says "temperature fit failed" with the reason (LRG 4 lowest third; BGS full, lowest and middle third).
The things to see: the BGS y profile on this map is negative inside about 2.9′, and LRG 2's θτ falls to zero beyond
about 4′ while its fit still counts as usable, because the guard does not test the fit's quality.*

![Temperature of the data](tsz_project_summary_figs/fig04_teff_data_fitguard.png)

*Figure 5 (redrawn with the fit guard; replaces `fig04_teff_data.png`). k_B T_eff in keV with Δχ² = 1 intervals,
sums over R0 ≥ 2.875′; left the fiducial y map, right the CIB-deprojected map. x axis: the full sample and the three
stellar-mass thirds; colours: LRG 1–4 (blue, orange, green, red) and BGS (purple); filled circles: the thirds with
their own mean velocity removed (`subset_mean`, primary), open squares: with the whole catalogue's (`catalogue_mean`).
Failed fits are not drawn but named in vertical text, which overlaps and is partly unreadable: on the fiducial map the
BGS full sample, the lowest and middle BGS thirds and the lowest LRG 4 third; on the CIB-deprojected map the lowest and
middle BGS thirds. The BGS full-sample entry is labelled "BGS subset_mean" although the full sample has one convention
(a labelling slip). Drawn but poor fits: the BGS full sample on the CIB-deprojected map (PTE 4.5e-4) and the highest
BGS third on the fiducial map (PTE 0.0027). The thing to take: BGS has no usable temperature on the fiducial map
except its highest stellar-mass third.*

---

## 5. Results II: against simulations, and the attempts to break it

> **Summary.** Simulations predict 0.8–1.4 keV; like for like the data's temperature is 0.26–0.45 of FLAMINGO's. For LRG 1 the deficit is in y
> alone; for LRG 3 and 4 the optical depth is low too (0.5–0.85), but y is lower still.
> Six checks, each able to explain a factor of two had it failed. At the scales of the headline (2.9–6′) five
> came back at the 0–15% level; the sixth, the mock sample's mass distribution, can account for up to a factor 1.5
> under extreme assumptions. At 5–15′ the lowest-redshift LRG bin recovers, but there the dust test is not clean:
> the Planck-anchored y is 0.45–2.0 times the y maps, depending on the map and on the CMB treatment. At ACT
> resolution, without a dust model and with or without a central hole, that recovery of LRG 1 stands (0.88–1.43 of
> the like-for-like mock samples, errors about 0.2; section 5.9).
> The follow-ups (sections 5.7–5.11, provisional) find a central component that lowers y and not τ; with a central
> hole LRG 1 is at 0.54–0.95 of the lensing-consistent mock samples, so the mock sample is now the largest lever.

![Validation chain](tsz_project_summary_figs/figC_validation_chain.png)

*Figure C (new). The size of each effect as a factor on data over simulation, against the factor needed to
close the gap (grey band, 2.2–3.4). Rows 1–3, 4a and 5 are at the headline scale and sit within 15% of 1. Row 4b
is the dust test at 5–15′, shown per fit and y map: it is a spread between methods at another scale, not a
correction to the headline. Row 6 is the range over lensing-consistent mock samples; row 6′ the extreme ones.*

### 5.1 The comparison

With the mock samples at the f_gas paper's density, T_eff (data) over T_eff (simulation) is 0.25–0.34 (LRG 1),
0.38–0.46 (LRG 2), 0.49–0.59 (LRG 3), 0.47–0.57 (LRG 4) across the five simulations. Calibrating the mock samples on
the lensing changes little: the lensing wants a density 2.5–5 times the paper's for LRG 1 (1.2–2.6e-3), 1.5–2 times
for LRG 2, about the paper's for LRG 3, and more than ten times for BGS; LRG 4 cannot be calibrated. Like for
like (calibrated density, a kSZ-style τ, 300 km/s), FLAMINGO gives 0.26–0.31 (LRG 1), 0.36–0.42 (LRG 2), 0.40–0.45
(LRG 3). In plain sums on the fiducial y map the data **y is 0.38–0.45 (LRG 1), 0.36–0.40 (LRG 2), 0.30–0.32 (LRG 3)** of
the three FLAMINGO runs' (the CIB-deprojected map gives a y about 20% higher; `tsz_amplitude_checks.md` quotes
0.34–0.48, 0.36–0.43, 0.30–0.35 over more cases). The summed τ for LRG 1 is 0.84–1.13 of the simulations' (direct
τ; 0.94–1.26 with the kSZ-style τ): **for LRG 1 the deficit is in y, not τ.** For LRG 3 the summed τ is 0.55–0.63
± 0.16 (direct) and 0.73–0.85 (kSZ-style), and for LRG 4 about 0.5 ± 0.3: there both are low, y by more. LRG 2's τ
sum is unreliable.

![Temperature against simulations](tsz_project_summary_figs/figB_temperature.png)

*Figure B (new). T_eff per sample: data on two y maps (circles) against each simulation's lensing-calibrated
sample (squares; open for LRG 4, which has no calibrated sample). Markers: the likelihood estimate; horizontal
ticks: the plain ratio of sums. LRG 2 is hatched: its two estimators disagree by a factor of three.*

![Data against simulated profiles](tsz_project_summary_figs/fig05_data_vs_sims_profiles.png)

*Figure 6. Top: the data's y profile (black) against each simulation's, here for the mock samples at the paper
density. Bottom: the same for τ, each scaled by its own fitted temperature.*

### 5.2 Check 1: is the pipeline's amplitude right?

ACT DR5 clusters (S/N > 7, 961 clusters) through the same driver, stamps and v2 filter, against the Arnaud et al.
(2010) pressure profile at the catalogue masses through the same beam and filter: data over model **0.966 ± 0.004**
over nine bins and **0.994 ± 0.006** over R0 ≥ 2.875′.

![Cluster known answer](tsz_project_summary_figs/fig06_cluster_check.png)

*Figure 7. Clusters through the pipeline (points) against the model variants (lines), and the ratio.*

### 5.3 Check 2: are the simulated y maps right?

Cylinder integrals of the FLAMINGO y maps reproduce the halo catalogue's own Compton-Y to **0.96–1.06** at
M500c ≥ 10¹⁴ M☉ (two ways of excluding neighbouring haloes; 0.96–1.04 in the earlier write-up). The stacked temperature (1.02–1.26 keV for LRG 1) agrees with the catalogue's electron temperatures
(0.97–1.10 keV). FLAMINGO's Y500 is 0.70–0.88 of the observed Arnaud relation at cluster masses, so the simulations
are not too hot where they can be compared with clusters. **Limit of this check:** it has power only above
10¹⁴ M☉ (0.86–0.96 at 10^13.5–10^14, nothing below 10^13.75), and half of the stacked y of LRG 1 comes from hosts above
10^14.04 M☉ (section 5.6): it covers the upper half of the signal, not the lower.

![Simulated y against catalogue](tsz_project_summary_figs/fig07_sim_y_check.png)

*Figure 8. Left: map over catalogue Y against mass. Middle: catalogue and stacked temperatures. Right: the
simulations' Y–M against the observed relation.*

### 5.4 Check 3: does a velocity-weighted stack measure τ?

The simulated kSZ, weighted with velocities reconstructed from the mock galaxies as DESI does and converted with
the paper's constants, gives **1.08, 1.06, 1.02, 1.13** of a direct τ stack (LRG 1, LRG 2, LRG 3–4, BGS). Weighting
with each galaxy's own velocity gives 0.71–0.82 (satellite orbits are not gas motion); that earlier scare is
withdrawn. The simulated reconstruction correlates with the true velocity at 0.60–0.71, bracketing the paper's
r_V = 0.65.

![kSZ estimator](tsz_project_summary_figs/fig08_ksz_estimator.png)

*Figure 9. τ from each velocity choice over the direct τ, per bin. Solid: FLAMINGO L1_m9; dashed: TNG300-1 (its
box is too small for the reconstruction). The two "datalike" curves in the legend (grey and olive, lying on top
of each other just above 1) are the ones that mimic the data.*

### 5.5 Check 4: is the data's y biased low by dust? And the 5′ apertures

Planck 353, 545 and 857 GHz at a 5′ beam, in 5–15′ apertures, fitted with ACT's three bands:

| Sample | β | T_d observer frame [K] | χ²/dof |
|---|---|---|---|
| LRG 1 | 2.33 | 14.3 | 17.7/22 |
| LRG 2 | 1.31 | 25.4 | 17.8/22 |
| LRG 3 | 1.72 | 16.6 | 17.3/22 |
| LRG 4 | 2.93 | 7.9 | 23.4/22 |
| BGS | 1.92 | 18.0 | 33.5/22 |

**At the scales of the headline (the v2 filter, 2.9–6′)** the test is clean: putting the Planck-anchored spectrum
into the three-frequency fit gives a y that is 0.96, 1.03, 1.00, 0.95 times the fiducial y map (LRG 1–4; 0.87–0.98
times the CIB-deprojected one), against 0.96, 0.89, 0.91, 1.02 with the spectrum fitted freely. No sign of a dust
bias there. (For LRG 2 the anchored spectrum fits the 1–6′ profile poorly, χ² 15.9 for 9.)

**At 5–15′ it is not clean.** The six-band y is 1.6–2.0 times the fiducial y map and 0.97–1.25 times the
CIB-deprojected one (LRG 1–3). With a free CMB term per aperture these become 0.7–1.3 and 0.45–1.0. So at these
scales the fiducial map could be low by up to a factor of two, or not at all, depending on the CMB treatment; the
CIB-deprojected map is within about 25% in the first version. The two versions differ by about one marginalised
sigma (0.2–0.5 in these ratios; about two of the fixed-spectrum errors in the table below), and which to quote is
an open decision. This affects the wide-aperture comparison below, not the headline.

![Planck dust fit, LRG 1](tsz_project_summary_figs/fig09_planck_dust_LRG_z1.png)

*Figure 10. LRG 1. Left: the six bands against the fit. Second: (β, T_d) contours, six bands (black) against ACT
alone (red, unconstrained). Third: six-band y against the y maps at 5′. Right: the ACT-resolution profile refitted
with the anchored spectrum.*

The same apertures on the simulations give a second, independent comparison. Data over FLAMINGO, sums over 5–15′:

| Sample | Six-band | Six-band + CMB term | Fiducial y map | CIB-deprojected |
|---|---|---|---|---|
| LRG 1 | 1.21–1.27 ± 0.16 | 0.96–1.01 ± 0.14 | 0.76–0.79 | 0.97–1.02 |
| LRG 2 | 0.53–0.55 ± 0.13 | 0.24–0.26 ± 0.14 | 0.33–0.35 | 0.55–0.57 |
| LRG 3 | 0.78–0.85 ± 0.16 | 0.46–0.50 ± 0.17 | 0.40–0.43 | 0.65–0.71 |
| LRG 4 | 0.42–0.44 ± 0.24 | 0.47–0.49 ± 0.27 | 0.16 | 0.56–0.58 |
| BGS | 0.40–0.43 ± 0.08 | 0.45–0.49 ± 0.08 | 0.41–0.45 | 0.50–0.54 |

For LRG 1 the ratio rises from 0.36–0.61 at R = 5′ to 0.86–1.40 at 15′ in every version, both y maps included. A
compensated aperture is cumulative (the y inside R minus a ring just outside), so a ratio that rises with R
means a larger share of the data's y lies at large radii than in the simulations.

![5 arcmin apertures, LRG 1](tsz_project_summary_figs/fig10_cap5_data_vs_sims_LRG_z1.png)

*Figure 11. LRG 1 in 5–15′ apertures at a 5′ beam: data (points, four versions) against simulations (lines), and
the ratio. The data's aperture-integrated y grows faster with R than every simulation's: more of it sits at
large radii.*

![Deficit against scale](tsz_project_summary_figs/figD_scale.png)

*Figure D (new). Data over simulation against scale: the v2 filter bins (left) and the 5′-beam apertures
(right). Different filters and beams, not one continuous profile.*

**What these dust tests do not exclude** (added 2026-11-23, after the advisor's comments).
- *One modified blackbody everywhere.* The CIB-deprojected y maps remove one assumed spectrum (β = 1.6 at 24 K or
  10.7 K), the three-frequency fit and the six-band fit each fit one, and the fiducial y map removes none
  explicitly. A dust or CIB residual whose spectrum differs from the assumed one leaves a signal in y, and a
  negative residual is degenerate with a tSZ deficit. Only the maps that also deproject the first moment in β
  relax this; their numbers are now in section 5.10.
- *The 5′ comparison is the weakest part of the work.* Smoothing to the Planck beam spreads a central source over
  5′, and a compensated aperture holds a central source inside its disc at any beam, so the 5–15′ apertures see
  the central dust of the galaxy in full. The agreement of LRG 1 with the simulations at 5–15′ rests on the dust
  model more than any other number here.
- *At 1–6′* each bin of the v2 filter has constant weight inside its inner edge, so a central source enters every
  bin, falling roughly as 1/R².
- A central hole in the filter removes the central source but not extended emission from satellites and
  neighbouring galaxies, which is degenerate with the tSZ in the same way.

**Which follow-up answers which limit, and how far** (added 2026-11-24; provisional).

| Limit | Follow-up | How far it goes |
|---|---|---|
| One modified blackbody | Moment-deprojected y maps; Planck used only for the dust spectrum (section 5.10) | Relaxes the first moment in β of the whole-sky spectrum family: LRG y within 16% of the fiducial map for β ≥ 1.6, but 0.64–0.82 at β = 1.2. The Planck-only spectrum is still one modified blackbody and poorly bounded. Not the galaxies' own spectrum |
| The 5′ comparison and the Planck beam | The central-hole CAP at ACT resolution (section 5.9) | Done for the y maps: at native resolution and without a dust model the 5′ data-over-simulation ratios are reproduced within 5% (LRG 1: 0.79–0.83 against 0.76–0.79, unmasked `lensfit`), and a 1.96′ hole, which keeps 2.2% of a central source, raises them. Like for like, LRG 1 is at 0.88–1.43 (errors about 0.2). Not for the six-band numbers: the three-band y is not usable at these apertures. On 16.5% of the objects, with an approximate simulated cluster mask |
| A central source in every bin at 1–6′ | The central-hole v2 filter (section 5.8) | Removes a source confined to the galaxy to 3–4% (1.96′ hole) or 0.2–0.3% (2.59′) at the y maps' beam, independently of its spectrum. LRG 1 rises from 0.38 to 0.54 of the standard mock sample |
| Extended emission beyond the hole | The dust split (section 5.10); the 220 GHz band under the hole (section 5.8) | Only partly: the 220 GHz signal under the 1.96′ hole is still 0.16–0.38 μK in LRG 1–3; the dust split measures the extra leakage of the fiducial map over the CIB-deprojected one, not the leakage common to both |

### 5.6 Checks 5 and 6: the mock sample's mass distribution, and the cluster mask

In the simulations half of the stacked y comes from hosts above M500c = 10^13.87 M☉/h (10^14.04 M☉; LRG 1), against
10^13.30 M☉/h for τ and 10^13.26 M☉/h for the lensing: y is far more sensitive to the massive tail. Mock samples rebuilt under variants,
each refitted to the lensing, all fit it equally well and leave τ within 2%, yet their y ranges from 0.54 to 1.14
times that of the standard calibrated sample. Data over simulation in y (FLAMINGO L1_m9 / fgas−8σ / Jet fgas−4σ):

| Mock sample | LRG 1 | LRG 2 | LRG 3 |
|---|---|---|---|
| standard, lensing-calibrated | 0.38 / 0.44 / 0.45 | 0.36 / 0.39 / 0.40 | 0.30 / 0.31 / 0.32 |
| with the data's cluster mask | 0.41 / 0.47 / 0.48 | 0.37 / 0.41 / 0.42 | 0.32 / 0.33 / 0.34 |
| host cap 2e14 M☉/h, with the mask | 0.52 / 0.64 / 0.63 | 0.44 / 0.50 / 0.50 | 0.35 / 0.37 / 0.37 |
| centrals only, with the mask | 0.58 / 0.70 / 0.67 | 0.48 / 0.54 / 0.54 | 0.41 / 0.46 / 0.48 |
| host cap 1e14 M☉/h | 0.70 / 0.91 / 0.89 | 0.55 / 0.64 / 0.64 | 0.39 / 0.44 / 0.47 |

Over variants that fit the lensing and the data's τ, LRG 1 is at 0.33–0.53 (L1_m9), 0.38–0.65 (fgas−8σ), 0.41–0.64
(Jet). The centrals-only and 1e14-cap samples fail the lensing criterion for LRG 1; for LRG 2 centrals-only fits the
lensing slightly better than the standard sample (χ² 4.4 against 5.9 for 5 degrees of freedom). Stellar-mass scatter raises y
slightly. In stellar-mass thirds the LRG 1 deficit is largest in the *lowest* third (0.19, 0.25, 0.53; with each
third calibrated on its own lensing 0.26, 0.23, 0.45): the opposite of a massive tail hiding in the sample.

**The cluster mask.** Removing galaxies near ACT DR5 clusters changes the data's y by 1%, because the data were
already masked there. The equivalent cut in the simulations, applied before the lensing calibration, lowers their y
by 3–12% and τ by under 1%. Every earlier comparison lacked it. (At a fixed sample, without refitting the
lensing, removing galaxies within 5′ of hosts above 2.3 × 10^14 M☉ takes 36% of the simulated y: the same order as
the 40% Kadir et al. report for masking the most massive haloes.) BGS is at 0.14–0.21 for the standard and masked
samples and 0.30–0.54 for the extreme variants.

![Sample variants, LRG 1](tsz_project_summary_figs/fig11_mass_tail_variants_LRG_z1.png)

*Figure 12. LRG 1: data over simulation in y (left) and τ (right) for every mock-sample variant. Filled:
consistent with the lensing and the data's τ.*

![Thirds, LRG 1](tsz_project_summary_figs/fig12_mass_tail_thirds_LRG_z1.png)

*Figure 13. LRG 1 by stellar-mass third, at the paper density (solid) and lensing-calibrated (dashed).*

![Signal shares, LRG 1](tsz_project_summary_figs/fig13_signal_shares_LRG_z1.png)

*Figure 14. Share of the stacked y (red), τ (blue) and lensing (black) arising above a host mass, for five
mock-sample choices. y comes from hosts about four times more massive than the other two.*

### 5.7 The mass-differential test (full version, 2026-11-24)

*Replaces the preliminary three-point fit of the first revision. Provisional, like every result of the follow-ups.*

**The test.** The model is the user's, kept as specified (decision S86): across stellar-mass bins k,

  data_k = α sim_k − c,

with α a common scale factor and c a term that is the same in every bin. c > 0 means the data lie below α × simulation
by the same amount in every bin, which is what a uniform negative contamination of y would give, and also what a mock
sample whose low-mass bins are too massive would give. The full version uses six bins at the percentiles
0–20–40–60–80–90–100 of stellar mass (the thirds kept as a cross-check), the joint jackknife covariance across the bins
(200 patches) plus the simulation bootstrap, the Hartlap factor on every inverted jackknife covariance, and reports the
goodness of fit. It is fitted to y on both maps, each ACT band, the three-band y, τ and the lensing v2.1 ΔΣ (where dust
cannot enter), for each mock sample variant in four simulations, with the v2 filter (`DSigma_lensing`) and the
central-hole v2 filter (`DSigma_lensing_hole`, section 5.8). c/full is c over the full sample's sum of the same tracer.
A second model with a multiplicative trend instead of an offset (data_k = α S_piv (sim_k/S_piv)^γ) was fitted alongside.

**The mock sample variants used below** (all FLAMINGO L1_m9 unless said): `lensfit`, the standard sample, chosen by
stellar-mass abundance matching at the number density that fits the full-sample lensing; `centrals`, the same with
centrals only; `cap1e14`, host mass capped at 10¹⁴ M☉/h; `hod`, the Yuan et al. 2024 (arXiv:2306.06314) LRG HOD as
published; `hod_fit`, that HOD with one host-mass offset fitted to the lensing (−0.39 dex for LRG 1, which raises the
satellite fraction from 0.11 to 0.15); and the sample at the f_gas paper's number density, not fitted to the lensing
(`paper` in the tables).

**LRG bin 1, six bins, fiducial y map:**

| Mock sample | y: α | y: c/full | y: χ² of the model (4 dof), PTE | Lensing: α | Lensing: c/full |
|---|---|---|---|---|---|
| `lensfit` | 0.63 ± 0.04 | 0.67 ± 0.12 | 23.9 (8e-05) | 1.25 ± 0.09 | 0.29 ± 0.09 |
| `hod_fit` | 0.47 ± 0.03 | 0.31 ± 0.10 | 25.1 (5e-05) | 1.01 ± 0.07 | 0.05 ± 0.08 |
| `centrals` | 0.31 ± 0.02 | −0.45 ± 0.08 | 26.5 (3e-05) | 0.73 ± 0.05 | −0.26 ± 0.06 |
| f_gas paper's density | 0.24 ± 0.01 | 0.16 ± 0.10 | 16.5 (0.002) | 0.68 ± 0.05 | 0.16 ± 0.08 |

- **The model does not fit six bins** for any of the fourteen variants (PTE ≤ 0.002 for those above; the best of all,
  `cap1e14`, has PTE 0.061); among the variants tabulated in the source the multiplicative model fits only `centrals`
  (PTE 0.10). With three bins the offset model
  fits (`lensfit`: χ² 0.0 for 1 degree of freedom, c/full 1.13 ± 0.17): three points could not show the misfit.
- **What the data do is a step.** Data over `lensfit` per bin, lowest to highest stellar mass: 0.19 ± 0.08,
  0.14 ± 0.08, 0.20 ± 0.07, 0.53 ± 0.06, 0.58 ± 0.07, 0.53 ± 0.03. The data y is flat at 4–6 × 10⁻⁸ over the lowest 60%,
  the mock's at 27–29 × 10⁻⁸.
- **The lensing has a step too, one bin lower:** ΔΣ over `lensfit` is 0.71 ± 0.12 and 0.72 ± 0.09 below the 40th
  percentile and 1.07–1.23 above. The standard mock puts too much mass in the lowest 40% and too little above: a
  property of the mock, measured without any dust. That alone makes a positive c in every tracer that grows with halo
  mass, so part of the y offset with `lensfit` is this.
- **With `hod_fit` the lensing offset vanishes** (0.05 ± 0.08 in every simulation), though the lensing is still not
  fitted bin by bin (χ² 13.5 for 5; the 20–40% bin at 0.77 ± 0.10). y keeps α 0.47 ± 0.03 and an offset of
  0.31 ± 0.10 of the full signal.
- **Spectrum of the offset.** Fitting the three bands jointly and splitting their offsets into a tSZ-shaped part and a
  dust part (at the six-band dust spectrum): the dust part is D = 1.22 ± 0.13 μK at 220 GHz, 0.97 of the full sample's
  220 GHz signal, the same for every mock; removing the tSZ-shaped part costs Δχ² 26.3 (`lensfit`) and 12.4 (`hod_fit`).
  So in LRG 1 the offset is not dust alone, given that spectrum.
- **Radius.** Fitting one offset per radial bin: on the fiducial map the offset falls from 1.88 ± 0.30 × 10⁻⁸ at
  2.875′ to 0.36 ± 0.26 × 10⁻⁸ at 6′ (`lensfit`); a constant is rejected (Δχ² 28.2) and a 1/R0² fall, the far-field
  response of this filter to a central source, is not (Δχ² 0.1). This corrects the first revision's "flat with radius
  beyond 2.9′", which came from diagonal errors (S85 (a)). Under the 1.96′ hole the offset is constant with radius
  (Δχ² 0.01 for a constant).
- **Under the central hole** (1.96′, fiducial map) α rises from 0.63 to 0.82 ± 0.07 (`lensfit`), and the offset is
  0.53 ± 0.15 of the hole filter's own full signal; with `hod_fit` it is 0.14 ± 0.13 (no longer significant) on the
  fiducial map but 0.44 ± 0.15 on the CIB-deprojected map.
- **Other simulations:** with `lensfit` c/full spans 0.48–1.25 over the four simulations, with `hod_fit` 0.26–0.41.
- **τ cannot discriminate** (α errors 0.33–0.94).

**LRG bins 2–4.** With `lensfit` the y offset is zero within errors (six bins: 0.08 ± 0.10, −0.07 ± 0.13, 0.08 ± 0.20
of the full signal) and the deficit is a scale factor, α = 0.39, 0.27, 0.45. The model fits LRG 3 and 4 (χ² 5.7 and 4.7
for 4 degrees of freedom) but not LRG 2 (14.2, PTE 0.0067). The band offsets there are dust-like (the tSZ-shaped part
is consistent with zero). The LRG 2 lensing fits no variant across mass; the LRG 3–4 lensing is too noisy to test the
mock's mass dependence (α errors 0.21–0.87), and no LRG 4 variant is lensing-calibrated.

**BGS** (its six-bin lensing is provisional: it is cut on the parent sample's radial grid, which is off by 5–24% from
each mass bin's own, decision S75). With `lensfit` the model fits the y (χ² 3.7 for 4, PTE 0.44) with α 0.78 ± 0.06 and
c/full 4.53 ± 0.43; the full-sample BGS y is small (4.08 ± 0.56 × 10⁻⁸), which inflates c/full. Data over simulation in
y rises from −0.10 ± 0.04 (lowest 20%) to 0.44 ± 0.03 (top 10%); the lowest 40% have zero or negative y. The same mock
fails the BGS lensing in the same direction (data over mock 0.35 ± 0.07 to 1.56 ± 0.04; no model fits any variant, PTE
≤ 2e-05). `lensfit` is not lensing-consistent for BGS; `centrals`, which is, has no y offset (−0.21 ± 0.15) but a
negative lensing one (−0.32 ± 0.04). Under the hole the dust part of the BGS offset vanishes (D = −0.02 ± 0.05 μK)
and an offset of 2.15 ± 0.30 of the hole filter's own full signal remains, tSZ-shaped in the band decomposition.

**What it cannot show.** α and c are strongly correlated (+0.69 to +0.96); c depends on the mock as much as on the data
(−0.46 to +0.71 of the full signal over the LRG 1 variants); when the model does not fit, its offset is not a measured
mass-independent signal; the lensing offset has not been converted into the y offset it implies.

**Provisional reading (the session's).** Nothing here supports a mass-independent dust offset as the explanation of the
factor 2–3: the offset depends on the mock, is absent in LRG 2–4, and in LRG 1 its band spectrum needs a tSZ-shaped
part. With the mock that passes the lensing offset test (`hod_fit`), most of the LRG 1 deficit is a scale factor of about
0.5–0.6; the remaining offset is 0.1–0.45 of the signal, depends on map and filter, and sits on a mass dependence (the
step near the 60th percentile) that neither model describes.

Source: `tsz_mass_differential_results.md`, summary and sections 3.1–3.11, 4, 5, 6 (`$MD/full/summary.csv`,
`fits.csv`, `bands.csv`, `radial_shape.csv`; `$MD` = `$TSZ/mass_differential`).

![Mass-differential test, LRG 1](tsz_project_summary_figs/fig18_massdiff_y_LRG_z1.png)

*Figure 18 (new). LRG 1: the data's summed y (fiducial map, sums over R0 ≥ 2.875′) against the simulated one (FLAMINGO
L1_m9), one point per stellar-mass bin, for three mock samples: `lensfit` (blue), `centrals` (orange), `hod_fit`
(green). Top row: six bins; bottom row: thirds. Columns: the v2 filter (`DSigma_lensing`) and the central-hole v2
filter at 1.96′ and 2.59′. Solid lines: the offset model; dotted lines: the model without offset (through the origin);
the legends give α and c/full. The thing to see, top left: the three lowest `lensfit` bins sit together far below the
line through the three highest, a step rather than a line with an offset.*

### 5.8 The central-hole v2 filter (`DSigma_lensing_hole`)

*New, 2026-11-23/24; provisional.*

**Definition.** The central-hole v2 filter replaces the mean inside R of the v2 filter by the mean over the annulus
r_h < r < R, and is averaged over the same lensing bins:

  ΔΣ_h(R) = [M(<R) − M(<r_h)] / (π (R² − r_h²)) − Σ(R),  R > r_h,

with M(<R) the signal within R and Σ(R) the mean at R. It is compensated at every R, gives zero weight inside r_h,
equals the v2 filter at r_h = 0, and stacks the same objects; the holes sit at two lensing bin edges, 1.96′ (primary)
and 2.59′ (strict), and all sums below are over the six bins R0 ≥ 2.875′. The lensing keeps the v2 filter and calibrates
the mock samples (U38).

**What a point source leaves.** A unit source at the galaxy, through the beam and the stamp path, keeps 0.040 of its
v2-filter response past the 1.96′ hole and 0.0029 past the 2.59′ hole at the y maps' 1.6′ beam (R0 = 2.875′), and 0.095
and 0.012 at the 1.88′ beam of the tapered single-frequency maps. The data and simulation paths agree (0.0399 against
0.0397).

**Data: the fraction kept by the hole** (hole sum over v2-filter sum, same map and objects; errors from the joint
jackknife):

| Sample | y, fiducial: 1.96′ / 2.59′ | y, CIB-deprojected: 1.96′ | 220 GHz: 1.96′ | τ: 1.96′ |
|---|---|---|---|---|
| LRG 1 | 0.669 ± 0.019 / 0.390 ± 0.023 | 0.548 ± 0.024 | 0.285 ± 0.054 | 0.50 ± 0.10 |
| LRG 2 | 0.635 ± 0.018 / 0.393 ± 0.024 | 0.521 ± 0.022 | 0.322 ± 0.050 | not quotable |
| LRG 3 | 0.581 ± 0.031 / 0.314 ± 0.036 | 0.438 ± 0.037 | 0.182 ± 0.094 | 0.52 ± 0.10 |
| LRG 4 | 0.623 ± 0.031 / 0.423 ± 0.043 | 0.507 ± 0.037 | 0.089 ± 0.175 | not meaningful |
| BGS | 1.296 ± 0.086 / 0.855 ± 0.064 | 0.947 ± 0.050 | 0.008 ± 0.075 | 0.643 ± 0.041 |

The LRG τ fractions have a v2-filter denominator below 3σ (2.9σ and 2.6σ for LRG 1 and 3) and are shown for comparison
only. **The data keep more y outside the hole than every simulated variant**: the simulated fractions under the 1.96′
hole are 0.28–0.52 for LRG 1 over four simulations and all variants, and the data exceed every variant by 7.5–17.7σ (LRG
1–2), 6.0–10.6σ (LRG 3–4) and 7.8–10.4σ (BGS) on the fiducial map. On the CIB-deprojected map the gap narrows for the
LRGs (smallest 1.0σ for LRG 1) but not for BGS (≥ 6.4σ). **τ does not show this**: the LRG 1 τ fraction (0.50 ± 0.10)
is within 1.1σ of every simulated one (0.47–0.52 for FLAMINGO L1_m9).

**Data over simulation, FLAMINGO L1_m9, `lensfit`, fiducial map.** The "inner part" is the v2-filter sum minus the
hole-filter sum over the same six bins: the part of the outer-bin signal that comes from inside the hole (S85 (c)).

| Sample | v2 filter | 1.96′ hole | 2.59′ hole | Inner part (1.96′), y | τ: v2 filter / 1.96′ hole | Inner part (1.96′), τ |
|---|---|---|---|---|---|---|
| LRG 1 | 0.377 ± 0.027 | 0.541 ± 0.044 | 0.534 ± 0.056 | 0.234 ± 0.020 | 0.84 ± 0.29 / 0.82 ± 0.44 | 0.87 ± 0.14 |
| LRG 2 | 0.361 ± 0.025 | 0.614 ± 0.051 | 0.697 ± 0.075 | 0.211 ± 0.016 | not quotable | – |
| LRG 3 | 0.298 ± 0.027 | 0.539 ± 0.066 | 0.546 ± 0.097 | 0.184 ± 0.017 | 0.55 ± 0.21 / 0.69 ± 0.38 | 0.45 ± 0.10 |
| LRG 4 (not calibrated) | 0.429 ± 0.057 | 0.790 ± 0.119 | 0.982 ± 0.177 | 0.244 ± 0.035 | – | – |
| BGS (`lensfit` excluded by the lensing) | 0.140 ± 0.020 | 0.309 ± 0.027 | 0.306 ± 0.031 | −0.101 ± 0.017 | 0.82 ± 0.21 / 0.87 ± 0.27 | 0.74 ± 0.15 |

On the CIB-deprojected map LRG 1 rises less, from 0.41 to 0.48. Bin by bin, LRG 1 under the v2 filter rises with radius
(0.30 at 2.875′ to 0.43 at 6′) and is flat under the 1.96′ hole (0.56 to 0.53).

**Over the mock samples** (1.96′ hole, fiducial map):

| Sample | Mock samples | Data over simulation |
|---|---|---|
| LRG 1 | lensing-consistent (five per run): L1_m9 / fgas−8σ / Jet fgas−4σ | 0.54–0.83 / 0.57–0.89 / 0.60–0.95 |
| LRG 1 | `hod_fit` and its uncapped twin, L1_m9 | 0.44–0.53 |
| LRG 1 | excluded by the lensing (`centrals`, `mask_centrals`, `cap1e14`), L1_m9 | 1.06–1.23 |
| LRG 2 | consistent with the lensing alone (six), L1_m9 | 0.62–1.08 |
| LRG 3 | consistent with the lensing alone (five), L1_m9 | 0.53–0.66 |
| LRG 4 | none calibrated, L1_m9 | 0.77–1.18 |
| BGS | lensing-consistent: L1_m9 (three) / fgas−8σ (one) / Jet fgas−4σ (five) | 0.52–0.89 / 0.37 / 0.37–1.16 |

"Lensing-consistent" (S61): fitted to the lensing, within Δχ² = 1 of the best fit of every family of variants it
belongs to, and a simulated τ within the data's 1σ; for LRG 2–3 no variant passes the τ criterion and the lensing
criteria alone are used. The statement "variants the lensing excludes reach ≥ 1 under the hole" holds for LRG 1 only
(S85 (d)): in LRG 2 the lensing alone does not exclude `centrals` (0.98) or `cap1e14` (1.08).

**BGS behaves differently.** On the fiducial map the 1.96′ hole keeps *more* y than the v2 filter (1.296 ± 0.086): the
part it removes is negative, −1.21 ± 0.20 × 10⁻⁸ (5.9σ), and the v2-filter y in the first outer bin (2.875′) is
consistent with zero. On the CIB-deprojected map the removed part is +0.23 ± 0.23 × 10⁻⁸. The 220 GHz data-minus-random
signal lies entirely inside the hole (0.008 ± 0.075 kept), while the 90 and 150 GHz stacks become more negative under the
hole. The fiducial-map fraction also depends on the random subtraction (the random stack is 0.18 of the BGS v2-filter
sum) and on the radio-loud objects (1.095 ± 0.055 without NVSS sources within 1′). The BGS three-band y is not usable
(the dust fit fails, χ² 87 for 9). Under the hole BGS data over simulation is flat with radius (0.29–0.35 per bin against
`lensfit`), and what remains depends on the mock sample (0.37–1.16 over the lensing-consistent ones).

**What it cannot show.** Extended dust beyond the hole (satellites, neighbours, a two-halo CIB term) enters the
annulus: the 220 GHz signal under the 1.96′ hole is still 0.16–0.38 μK in LRG 1–3, partly the random-position term. The
fraction kept cannot tell (a) a y suppressed inside 2′ (by a foreground or a real core pressure deficit) from (b) a data
profile broader than the simulated one (miscentring, broader gas, more two-halo y); τ separates them only partly, since
its fractions are noisy. The leak is beam dependent and the three-band hole rows compare a 1.88′ data beam with 1.6′
simulations. LRG 4 is not lensing-calibrated. A radio-clean cut (no NVSS source within 1′) *lowers* the hole-filter y of
LRG 1 by 5.3σ, which suggests radio-loud LRGs carry more y outside 1.96′; not tested, and the simulations have no
radio-clean sample.

**Provisional reading (the session's).** For the LRGs part of the deficit is central and lowers y but not τ: for LRG 1
the inner part is at 0.23 ± 0.02 of the simulation in y and 0.87 ± 0.14 in τ, which miscentring or broader gas (which
change y and τ alike) would not do and a foreground at the galaxy or a lower central pressure would. The central part
does not explain the whole deficit: outside the hole LRG 1 is at 0.54 ± 0.04 of `lensfit`, flat with radius, and a
point-like source cannot do that (0.3% leak past 2.59′); extended dust, the mock sample or a genuine deficit can, and
over the lensing-consistent mocks the value spans 0.54–0.95. For BGS the fiducial map carries a negative component
within about 2′, absent on the CIB-deprojected map, which points to CIB or dust at the BGS galaxies.

Source: `tsz_hole_filter_results.md`, summary and sections 2.5, 4.1–4.6, 5.3, 6.1, 6.2, 7 (`$TSZ/hole/compare/`:
`retained_data.csv`, `headline.csv`, `headline_variants.csv`, `ratio_bins.csv`, `point_source.csv`).

![Retained fraction, LRG 1](tsz_project_summary_figs/fig15_hole_retained_LRG_z1.png)

*Figure 15 (new). LRG 1: the fraction kept by the central-hole v2 filter, bin by bin, against R0 in arcmin. Left: y on
the fiducial map; data (black; circles 1.96′ hole, squares 2.59′ hole; joint-jackknife errors) against FLAMINGO L1_m9,
fgas−8σ and Jet fgas−4σ (blue, orange, green; solid 1.96′, dashed 2.59′). Right: the same for τ, simulations only; the
data τ fractions are not drawn (their v2-filter denominator is below 3σ). The figure does not name the simulated sample
variant. The thing to see: in every bin the data keep more y outside the hole than any simulation.*

![Data over simulation by mock sample, LRG 1](tsz_project_summary_figs/fig16_hole_variants_LRG_z1.png)

*Figure 16 (new). LRG 1: data over simulation (sums over R0 ≥ 2.875′) for every mock sample variant (x axis, from the
sample at the f_gas paper's density, `paper`, to `hod_uniformsat`). Rows: y on the fiducial map, y on the CIB-deprojected map, the
three-band y (`L1six`), τ; columns: the v2 filter, the 1.96′ hole, the 2.59′ hole. Colours: FLAMINGO L1_m9 (blue),
fgas−8σ (orange), Jet fgas−4σ (green); filled markers: lensing-consistent, open: not consistent or no verdict. The
horizontal line is 1. The three-band panels with a hole carry a beam mismatch (1.88′ maps, 1.6′ simulations). The thing
to see: the hole raises every variant's ratio but does not narrow the spread between variants; only variants that the
lensing excludes reach 1.*

![BGS profiles under the three filters](tsz_project_summary_figs/fig17_hole_profiles_BGS.png)

*Figure 17 (new). BGS, data minus random, full sample, bins R0 ≥ 2.875′: the v2 filter (blue), the central-hole v2
filter at 1.96′ (orange) and 2.59′ (green), jackknife errors. Panels: y on the fiducial and CIB-deprojected maps
(units 10⁻⁸), the 90, 150 and 220 GHz bands (μK), the three-band y (`L1six`, 10⁻⁸) and τ (10⁻⁵, catalogue-mean
velocity). The thing to see: on the fiducial map the v2-filter y at 2.875′ is about zero while the 1.96′-hole y is
positive, and the 220 GHz signal vanishes under both holes; the negative component sits within about 2′.*

### 5.9 The central-hole CAP (`diskring_hole`): wide apertures at ACT resolution

*New, 2026-11-24 (third revision); provisional. Details and every source: `tsz_wide_hole_results.md` on `tsz`.*

**What it is** (S82–S84). The CAP (`diskring`) is the disc r ≤ R minus the ring R < r ≤ √2 R. The central-hole CAP
(`diskring_hole`) gives weight 1 to the annulus r_h < r ≤ R minus the ring R < r ≤ √(2R² − r_h²), rescaled to the
annulus's pixel count (the `ringring2` filter of the older fork), with r_h = 1.96′ and 2.59′ as for the central-hole v2
filter; R = 5–15′ (six apertures); the maps at native resolution (y maps at 1.6′, the tapered bands at 1.88′, the hILC map
for the kSZ); no dust model. The three filters are computed in one pass and keep the same objects. The outputs are
aperture fluxes in map unit × sr (1e-12 sr = 1.18e-5 arcmin²); only ratios are compared with the 1–6′ filters.

**Why it answers objection 2.** At the 5′ beam of section 5.5 a central source is spread over every aperture and held in
full by the CAP's disc. At ACT resolution the 1.96′ hole keeps 2.2% of a central point source's CAP response at the y
maps' beam, 0.12% for the 2.59′ hole, at every R (data path 0.0220 and 0.0012; 0.059 and 0.0067 at the bands' 1.88′
beam). The simulation path agrees to 0.4% when the source is evaluated at the pixel centres (`sampled`: 0.0219, 0.0012);
depositing it in one pixel before smoothing, as the simulated particle maps are made (`binned`), gives 0.025 and 0.0015
(`tsz_wide_hole_results.md` section 3).

**The data.** An object is kept, in all apertures, only if no masked pixel lies within the largest ring's 21.2′: 98,458 of
597,109 LRG 1 objects (16.5%; 16.4–16.8% for every sample), the same objects as the 5′ analysis. LRG 1, CAP summed over
5–15′: y = 3.64e-12 ± 0.68e-12 sr (5.4σ) on the fiducial map, 4.62e-12 ± 0.72e-12 sr (6.4σ) on the CIB-deprojected one;
BGS at 5.9σ and 6.6σ; LRG 2–4 below 3σ on the fiducial map (2.6σ, 2.7σ, 0.6σ). The 1.96′ hole keeps 0.840 ± 0.027 of the
LRG 1 y (0.846 ± 0.021 on the CIB-deprojected map) and 0.916 ± 0.020 of the BGS y, against 0.63–0.75 and 0.72–0.82 in every
FLAMINGO sample variant: as at 1–6′, the data keep more y outside the hole (3.2–7.6σ for LRG 1). τ is not detected in any
sample (|S/N| ≤ 1.9), and the three-band y is not usable at these apertures (the three bands share a CMB-like offset that
the fit has no term for). Sections 5.1–5.4, 6.3.

**The cluster mask, which the comparison depends on.** The data keep no galaxy within 6.0 + 21.2 = 27.2′ of a masked
cluster, but the existing masked mock samples (`mask_*`, S64) drop galaxies only within 12.3′, so their 21′ rings still
contain masked clusters and their simulated CAP collapses from R = 11′ on (LRG 1 `mask_lensfit` data over simulation
1.74 → 3.51 under the 1.96′ hole; BGS `mask_centrals` −3.17): they are not usable here. New `widemask_*` samples (S87)
follow the data's rule, dropping 4–7% of the galaxies in FLAMINGO (1.6% for LRG 4; 0–2.3% in TNG300-1) without refitting
the density, which changes the simulated lensing by at most 2.1%; each inherits its parent's lensing calibration. The
unmasked samples are not like for like either, and no sample models the point-source holes that remove most of the data's
83%; the `widemask_*` rows are the like-for-like comparison, 9–20% above their unmasked twins for LRG 1–3 and BGS
(the parent's lensing refit and the wide drop together; section 6).

**Data over simulation** (sums over 5–15′; FLAMINGO L1_m9 unless stated; fiducial map unless stated):

| Sample | Like-for-like sample (lensing status) | CAP | 1.96′ hole | 2.59′ hole | CIB-deprojected: CAP / 1.96′ hole | Unmasked twin, CAP | Three FLAMINGO runs, lensing-consistent `widemask_*`: CAP / 1.96′ hole |
|---|---|---|---|---|---|---|---|
| LRG 1 | `widemask_lensfit` (consistent) | 0.91 ± 0.17 | 1.13 ± 0.24 | 1.22 ± 0.27 | 1.16 / 1.45 | 0.81 | 0.88–1.18 / 1.02–1.43 (cib 1.12–1.49 / 1.30–1.83) |
| LRG 2 | `widemask_cap2e14` (lensing-only) | 0.42 ± 0.16 | 0.46 ± 0.23 | 0.43 ± 0.27 | 0.69 / 0.82 | 0.38 | 0.40–0.46 / 0.40–0.52 |
| LRG 3 | `widemask_lensfit` (lensing-only) | 0.50 ± 0.19 | 0.63 ± 0.28 | 0.64 ± 0.32 | 0.82 / 1.08 | 0.44 | 0.45–0.53 / 0.50–0.66 |
| LRG 4 | `widemask_lensfit` (not calibrated) | 0.17 ± 0.29 | 0.06 ± 0.41 | −0.05 ± 0.46 | 0.67 / 0.73 | 0.16 | – |
| BGS | `widemask_cap2e14` (consistent) | 0.74 ± 0.13 | 0.90 ± 0.16 | 0.95 ± 0.18 | 0.89 / 1.06 | 0.67 | 0.74–0.85 / 0.90–0.99 (L1_m9, Jet) |

Source: `tsz_wide_hole_results.md` sections 7.1 and 7.3 (`$TSZ/wide_hole/compare_widemask/headline.csv`). Errors are
16–22% of the ratio for LRG 1 and BGS, 25–65% for LRG 2–3; LRG 4's fiducial-map y is at 0.6σ.

**Against the 5′ beam and against 1–6′.** At native resolution the y-map ratios of section 5.5 are reproduced within 5%
(LRG 1 against the unmasked `lensfit`: 0.79–0.83 on the fiducial map and 1.00–1.06 on the CIB-deprojected one, against
0.76–0.79 and 0.97–1.02 at 5′). Within 5–15′ the LRG 1 ratio rises from 0.50 ± 0.13 at R = 5′ to 1.14 ± 0.30 at 15′
(`widemask_lensfit`; a rise of 2.0σ on the fiducial map, 2.7σ on the CIB-deprojected one, data jackknife), and BGS from 0.26
to 0.56 (2.0σ; 2.8σ). At R = 5′ LRG 1 meets the 1–6′ value of the central-hole v2 filter (0.59 ± 0.05, `mask_lensfit`).
The 5–15′ hole value exceeds the 1–6′ one by 0.54 ± 0.24 (LRG 1, fiducial; 0.93 ± 0.26 CIB-deprojected) and 0.38 ± 0.16
for BGS `widemask_cap2e14` (0.66 ± 0.17), errors treated as independent and the object sets different (16.5% against 73%
of the catalogue). LRG 2 shows no rise (0.43 at R = 5′, 0.32 at 15′ on the fiducial map); LRG 3 is flat on the fiducial map and
rises at 1.2σ on the CIB-deprojected one (sections 7.2, 7.4).

**The two y maps.** At 5–15′ the CIB-deprojected y exceeds the fiducial y by 0.9–1.6e-12 sr (4.2–5.0σ) in every LRG bin
(2.9σ for BGS), against 4–11% at 1–6′: zero at R = 5′, a jump at R = 7′, growing to 15′, not removed by the hole. Something
correlated with the galaxies on scales beyond 5′ differs between the two maps: CIB clustered around the galaxies that leaks
negatively into the fiducial map, or a residual of the deprojected map itself. This test cannot say which (section 7.5).

**What it shows and what it cannot.** It shows that the LRG 1 agreement at 5–15′ is not made by the 5′ beam or the dust
model, and that removing the central 2′ raises the ratio (by 0.22 ± 0.07) rather than lowering it. It cannot check τ or
temperature (τ not detected), it rests on 16.5% of the objects (not tested for representativeness) and on an approximate
simulated mask, its errors are about 20% for LRG 1 and BGS, it does not remove extended dust, and the lensing calibrates the
mock samples below 6.3′ only.

**Provisional reading (the session's).** Objection 2 is answered for LRG 1: the 5–15′ recovery stands at ACT resolution
without a dust model, and like for like it is at or above the simulations (0.88–1.43). "A deficit at 3–6′ recovered by
10–15′" is supported at about 2σ within the test and 2.2–3.6σ between scales for LRG 1, 2–4σ for BGS with its lensing
caveats; not for LRG 2, map-dependent for LRG 3, not testable for LRG 4. A central foreground cannot produce the rise (it
persists under the hole); the object subset, a large-scale component that differs between the y maps, correlated CMB noise
and two-halo terms that the lensing does not calibrate can. For the explanations of section 6: the central foreground is
consistent with this test (the inner 1.96′ of LRG 1 is at 0.45 ± 0.07 of the simulation, the rest at 1.13), the mock
samples move the 5–15′ ratios by about 25% without changing their shape, and for LRG 1 a genuine deficit would have to be
confined to the inner profile.

### 5.10 Further checks: the y-map family, a Planck-only dust spectrum, the dust split, the kSZ zeroing

*New, 2026-11-23/24; provisional.*

**The y-map family.** Data over FLAMINGO L1_m9 (standard calibrated sample, fiducial random set), on maps that
deproject the CIB alone or the CIB and its first moment in β ("dβ"):

| Map | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| fiducial | 0.378 ± 0.033 | 0.350 ± 0.029 | 0.272 ± 0.032 | 0.408 ± 0.069 | 0.159 ± 0.025 |
| CIB-deprojected, β = 1.6, 24 K | 0.406 ± 0.033 | 0.374 ± 0.030 | 0.291 ± 0.032 | 0.452 ± 0.070 | 0.166 ± 0.025 |
| CIB + dβ, β = 1.6, 24 K | 0.393 ± 0.044 | 0.359 ± 0.046 | 0.283 ± 0.043 | 0.463 ± 0.091 | 0.128 ± 0.032 |
| CIB + dβ, β = 1.6, 10.7 K | 0.362 ± 0.047 | 0.342 ± 0.049 | 0.271 ± 0.047 | 0.455 ± 0.097 | 0.100 ± 0.035 |
| CIB + dβ, β = 1.8, 10.7 K | 0.389 ± 0.045 | 0.359 ± 0.048 | 0.286 ± 0.045 | 0.472 ± 0.095 | 0.116 ± 0.034 |
| CIB + dβ, β = 1.2, 10.7 K | 0.242 ± 0.052 | 0.240 ± 0.051 | 0.183 ± 0.052 | 0.333 ± 0.103 | 0.020 ± 0.037 |

For the LRGs the moment-deprojected maps at β ≥ 1.6 give the fiducial y within 16% (errors 7–16%): deprojecting the
first moment does not raise y towards the simulations. They are 1.3–1.6 times noisier (LRG 1), so a 10% shift is not
excluded, and they remove the whole-sky spectrum family the maps were built for, not the galaxies' own. BGS reacts
strongly (0.63–0.80 of the fiducial y). Source: `tsz_followup_checks.md` section 1 (`$TSZ/ymap_family/ymap_family.csv`).

**Planck used only for the dust spectrum.** The dust spectrum is fitted on bands where dust dominates (220 GHz plus
Planck 353/545/857 GHz, "f220 + Planck"; or Planck alone), then fixed in the three-band fit at ACT resolution.
Three-band y over the fiducial y map (sums over R0 ≥ 2.875′; errors ±0.10 for LRG 1–2, ±0.13–0.17 for LRG 3–4, ±0.18
for BGS, largely common to the columns):

| Sample | Six-band spectrum | f220 + Planck | Planck only |
|---|---|---|---|
| LRG 1 | 0.958 | 1.019 | 1.005 |
| LRG 2 | 1.034 | 1.008 | 1.031 |
| LRG 3 | 0.997 | 1.064 | 1.169 |
| LRG 4 | 0.945 | 0.940 | 1.160 |
| BGS | 0.713 | 0.845 | 0.856 |

The spectrum is not pulled by the tSZ bands for LRG 1–2 (changes under 7%); for LRG 3–4 and BGS a Planck-only spectrum
raises y by 17–23%, short of the factor 2.5–3. At ACT resolution β fitted to the inner bins alone and to the outer bins
alone agrees within 1σ (LRG 1–3). Still one modified blackbody, poorly bounded with Planck alone (one-sided intervals),
and the Planck maps keep their point sources. Source: `tsz_followup_checks.md` section 2
(`$TSZ/planck_dust_spectrum_only/act_refit_spectra.csv`).

**The dust and star-formation split (LRG only).** Each LRG sample split into halves (and Dn4000 quartiles) by the 4000 Å
break Dn4000 (high = old) or the WISE 12 μm over 3.4 μm flux ratio W3/W1 (high = more warm dust), at matched stellar mass
and redshift (40 mass cells × 5 redshift slices), with lensing v2.1 on the same halves (the 9% of lenses with HSC pairs).

- The proxies separate the 220 GHz signal (mostly at 2.8–6.2σ in LRG 1–3), and the y differs between halves, but **the halves
  differ in halo mass**: in LRG 1 the old Dn4000 half has 26% ± 8% more lensing (outer six bins). With y scaling as
  (ΔΣ)^p, p fitted on the stellar-mass thirds (1.57 ± 0.32 for LRG 1), the lensing explains the Dn4000 y difference to
  within 1σ (residual +0.14 ± 0.19 in ln y); the model-based Dn4000 split leaves +0.50 ± 0.18 (2.8σ). The old group has
  more y than its lensing predicts in that split; a dust deficit in the young group and any halo property that raises y
  in old galaxies at fixed ΔΣ both give that sign.
- **The map-difference leakage estimate.** In the difference fiducial − CIB-deprojected y the true tSZ cancels, so its
  change with the 220 GHz signal between halves measures how much more dust leaks into the fiducial map: −0.104 of the
  fiducial y (68% set −0.126 to −0.086) for LRG 1 (W3/W1), −0.185 (−0.227 to −0.156) for LRG 2. Under the 1.96′ hole it is
  +0.006 (−0.008 to +0.023) for LRG 1: the extra leakage lives inside the hole. It says nothing about the leakage common
  to both maps; for the fiducial y itself the one usable estimate (LRG 1, W3/W1, after the lensing term) is −0.14, with a
  68% set from −0.30 to +0.007.
- The earlier "implied dust bias of 50–90%" from the Dn4000 slope is withdrawn (S79; Appendix D).

Caveats: the readings assume y depends on the proxy only through the halo mass ΔΣ traces; W3 is mostly noise for LRGs
(median S/N 1.21 in LRG 1, 0.29 in LRG 4); p comes from three points; τ does not discriminate. BGS has no TARGETID to
match the spectroscopic catalogue and is excluded. Source: `tsz_followup_checks.md` sections 3.2–3.8
(`$TSZ/dust_split/`: `lensing_groups.csv`, `mass_vs_leakage.csv`).

**The kSZ mean-velocity zeroing.** If the stacked objects keep a mean velocity v̄ and the filtered temperature a mean
T̄, the kSZ stack picks up N v̄ T̄, which is not kSZ. The BGS production catalogues are zeroed once over the whole
catalogue (mean 28.76 km/s), not per cap or redshift slice. Zeroing per Galactic cap and 0.1 redshift slice raises the
BGS full-sample kSZ (sum over R0 ≥ 2.875′) by 10.2% ± 2.8% (3.7σ; 8.4% ± 1.6% over all nine bins), and 0.91 of the change
is the predicted N v̄ T̄ term; per cap alone changes nothing (0.990 ± 0.011). No LRG full sample moves by more than 1.4σ
(LRG 1: 0.999 ± 0.019). The BGS stellar-mass thirds fail the velocity-shuffle null under the catalogue-mean convention and
pass under the production mass-bin convention and per cap × slice. Which convention to use, and whether to rezero the BGS
production catalogues, is the user's decision (S80). Source: `tsz_followup_checks.md` section 4
(`$TSZ/ksz_zeroing/BGS/summary.csv`).

![Dust split, LRG 1](tsz_project_summary_figs/fig19_dust_split_LRG_z1.png)

*Figure 19 (new). LRG 1: the difference in ln y between the extreme proxy groups (high − low), measured (coloured
circles: blue the v2 filter, orange and green the 1.96′ and 2.59′ holes) and expected from the lensing difference alone
(grey squares, p fitted on the thirds; grey ticks, p = 2 and 2.5). Rows: Dn4000 quartiles, Dn4000 halves, model-Dn4000
halves, W3/W1 halves; columns: y on the fiducial map, the CIB-deprojected map, the three-band y (no expected value for
the 2.59′ hole there, where p is undefined). The thing to see: for the Dn4000 halves the measured difference is close to
the lensing-expected one, mostly halo mass; the model-Dn4000 split exceeds it.*

![kSZ zeroing, BGS](tsz_project_summary_figs/fig20_ksz_zeroing_BGS.png)

*Figure 20 (new). BGS: the kSZ summed over R0 ≥ 2.875′ under each zeroing scheme over the production one, for the full
sample, the stellar-mass thirds and the six percentile bins (x axis); one colour per scheme (`cap`, `cap_dz0.1`,
`cap_dz0.05`, `stacked`, `stacked_cap`, `stacked_cap_dz0.1`, `stacked_cap_dz0.05`, `subset_mean`, `subset_cap_dz0.1`,
`cap_dz0.1_origin0`; legend), errors from the bootstrap of the difference. The thing to see: zeroing per cap and redshift slice (`cap_dz0.1` and its variants) raises
the full-sample kSZ by about 10%, while per cap alone (`cap`, blue) leaves it unchanged.*

### 5.11 The advisor's five objections, one by one

*Provisional throughout; the numbers are in sections 5.7–5.10.*

**1. A negative CIB/dust residual at the galaxy is degenerate with a tSZ deficit.** Done: the central-hole v2 filter, the
moment-deprojected y maps, the dust split, the band decomposition of the mass-differential offsets. Shown: for the LRGs
a central component removed by the hole is at 0.23 ± 0.02 of the simulation in y but 0.87 ± 0.14 in τ (LRG 1), the
behaviour of a foreground or of a lower central pressure; the fiducial map's extra dust leakage over the CIB-deprojected
map (−10% of y in LRG 1, −19% in LRG 2) lives inside 1.96′; outside the hole LRG 1 is still at 0.54 ± 0.04 of `lensfit`
on the fiducial map and 0.48 on the CIB-deprojected one. For BGS the objection is upheld: the fiducial map carries a
negative central component of −1.21 ± 0.20 × 10⁻⁸. Not shown: extended dust beyond the hole (the 220 GHz signal under
the hole is still 0.16–0.38 μK in LRG 1–3), and the dust leakage common to both y maps.

**2. Smoothing to the Planck beam spreads the central CIB into every aperture, so the 5′ comparison does not exclude
it.** Agreed, and now answered for LRG 1 (section 5.9). Done: the same apertures at ACT resolution with a central hole
and no dust model; a source confined to the galaxy keeps 2.2% (data path; 2.2–2.5% on the simulation side) of its CAP
response past the 1.96′ hole at the y maps' beam. Shown: the 5′-beam ratios are reproduced at native resolution within 5%
(LRG 1, unmasked `lensfit`: 0.79–0.83 against 0.76–0.79 on the fiducial map); the hole raises them; like for like (the
wide-aperture cluster mask) LRG 1 is at 0.88–1.18 (CAP) and 1.02–1.43 (1.96′ hole) over lensing-consistent samples of
three FLAMINGO runs, errors about 0.2; the data keep more y outside the hole than any simulated sample, as at 1–6′ (0.840
against 0.56–0.75 over four simulations). Not shown: τ (not detected at these apertures); that the 16.5% of objects kept are representative;
extended dust (the two y maps differ by 4–5σ at 5–15′ in every LRG bin); LRG 2–4, which are below 3σ on the fiducial map.

**3. Every dust route assumes one modified blackbody.** Done: moment-deprojected maps (relaxing the first moment in β),
a dust spectrum from dust-dominated bands only, a model-free split by dust proxies, and the hole, which removes a central
source whatever its spectrum. Shown: the LRG y stays within 16% of the fiducial map for β ≥ 1.6 (0.64–0.82 at β = 1.2);
the Planck-only spectrum moves y by under 7% (LRG 1–2) and 17–23% (LRG 3–4, BGS); β of the inner and outer bins agree
within 1σ (LRG 1–3). Not shown: the Planck-only route is still one modified blackbody, poorly bounded; the moment maps
remove a whole-sky spectrum, not the galaxies'; the dust split is confounded by halo mass; BGS reacts strongly (moment
maps at 0.63–0.80 of the fiducial y).

**4. The 5′ six-band comparison is the weakest part.** Agreed, and its status has not changed: the Planck-only dust
spectrum and the inner/outer aperture test (separate spectra for the inner and outer 5′ apertures improve χ² by only
3.1, PTE 0.21, for LRG 1) do not remove the
dependence on the CMB term, and their covariances are poorly conditioned (indicative only). The wide-aperture test with
a hole (section 5.9) now replaces it for the y maps, whose 5′ ratios it reproduces within 5% at native resolution; it does
not replace the six-band numbers, since the three-band y at these apertures is not usable without a CMB term. The
headline no longer leans on it (abstract).

**5. "The optical depth agrees with the simulations" holds for LRG 1 only.** Per sample, data over simulation in τ
(v2 filter, sums over R0 ≥ 2.875′, three FLAMINGO runs), with the status of the lensing calibration:

| Sample | τ detection (v2 filter) | Lensing calibration of the mock samples | τ, data over simulation |
|---|---|---|---|
| LRG 1 | 2.9σ | lensing-consistent variants exist (five per run) | 0.83–1.18 (errors 0.29–0.40); fraction kept by the hole 0.50 ± 0.10 against 0.47–0.52 simulated |
| LRG 2 | 1.1σ | calibrated, none lensing-consistent | not quotable (its kSZ profile falls to zero beyond 4′; 0.22 ± 0.20 for `lensfit`) |
| LRG 3 | 2.6σ | calibrated on the lensing alone, none passes the τ criterion | 0.55–0.63 (errors 0.21–0.24): low at about 2σ |
| LRG 4 | 1.4σ | none calibrated (lensing PTE about 0.002 for every variant) | 0.49 ± 0.36 for `lensfit`: not a calibrated comparison |
| BGS | 3.9σ | lensing-consistent variants exist, `lensfit` itself excluded; the six-bin lensing provisional | 0.87–1.23 (errors 0.22–0.32), with the production velocity zeroing, which lowers the BGS kSZ by 10.2% ± 2.8% |

So the statement holds for LRG 1, holds for BGS with the zeroing and calibration caveats, fails at about 2σ for LRG 3,
and cannot be made for LRG 2 and 4. Sources: `tsz_hole_filter_results.md` sections 4.3, 5.1, 5.3, 6.1;
`$TSZ/hole/compare/headline_variants.csv` (column `tau v2` over the variants flagged `lensing_consistent` or
`calibrated`, read for this summary); `tsz_followup_checks.md` section 4.

---

## 6. Discussion

> **Summary.** For the LRGs the y deficit has two parts: a central component, within about 2′, that lowers y and not τ,
> and a deficit outside the hole whose size depends on the mock sample (0.54–0.95 of the simulations for LRG 1 over
> lensing-consistent samples; 0.44–0.53 with the HOD fitted to the lensing). Robust: the detection, the amplitude
> calibration, the existence of the central component, and a y below the simulations on every map. Open: which of a
> foreground, the mock samples or a genuine pressure deficit sets what is left. BGS is foreground-dominated on the
> fiducial map. Several findings bear on the f_gas paper.

**What the measurement now supports (provisional).**
- A tSZ detection at 8.7–14.8σ per sample, with a pipeline amplitude calibrated on clusters to 1%.
- In LRG bins 1–3, a y at 0.30–0.45 of the lensing-calibrated FLAMINGO samples with the v2 filter (section 5.1), and
  below the simulations on every y map tried, including maps that deproject the first moment of the dust spectrum.
- A central component: the central hole removes from the LRG 1 data a part that is at 0.23 of the simulation in y and
  0.87 in τ. Something within about 2′ of the galaxies lowers y and leaves τ alone. A foreground at the galaxy (CIB,
  dust, radio) and a lower central pressure at the same gas density both do this; miscentring and a broader gas profile
  would change τ as well.
- Outside the hole, a deficit relative to the standard sample (0.54 ± 0.04 for LRG 1, 0.54–0.61 for LRG 2–3), flat with
  radius.

**What it does not support.**
- A single number for the deficit: outside the hole the LRG 1 ratio spans 0.54–0.95 over the lensing-consistent mock
  samples of three FLAMINGO runs, and the HOD fitted to the lensing gives 0.44–0.53.
- A mass-independent offset: the user's model is rejected with six stellar-mass bins for LRG 1 (χ² 23.9 for 4), and the
  data show a step that neither model describes.
- "The gas is where the simulations put it" for any sample but LRG 1, and for BGS only with its velocity-zeroing and
  lensing-calibration caveats (section 5.11, objection 5).
- A recovery at 5–15′ beyond LRG 1 and BGS: the test with a hole at ACT resolution (section 5.9) supports it for LRG 1
  (0.88–1.43 like for like; a rise with aperture at 2.0–2.7σ) and, with its lensing caveats, BGS; not for LRG 2 (0.40–0.52),
  and for LRG 3 it depends on the y map.
- Any BGS statement from the fiducial y map with the v2 filter.

**The explanations that remain.**
1. *A foreground at or around the galaxies.* Supported for the central component (y without τ; for BGS a negative
   component on the fiducial map only). It cannot make the LRG deficit outside 2.59′ if it is point-like (0.3% leak);
   extended dust from satellites and neighbours could, and is not excluded (220 GHz signal of 0.16–0.38 μK left under the
   hole in LRG 1–3). At 5–15′ the CIB-deprojected y exceeds the fiducial y by 4–5σ in every LRG bin, from scales beyond 5′
   (section 5.9): a galaxy-correlated component that differs between the two maps exists there, of unknown origin.
2. *The mock samples' satellite and host-mass content.* The lensing across stellar mass shows that the standard sample
   has the wrong mass dependence (0.71–0.72 of the data's lensing ratio below the 40th percentile, 1.07–1.23 above), and
   the y outside the hole moves by a factor of about 1.8 between lensing-consistent samples. The HOD fitted to the lensing
   removes the lensing offset but does not fit the lensing bin by bin, and it gives the *larger* deficit.
3. *A genuine pressure deficit* in these haloes relative to FLAMINGO and TNG: what is left with the HOD sample, a scale
   factor of about 0.5–0.6 (0.47 with the v2 filter, 0.60 under the 1.96′ hole) on the fiducial map.

**Which single test would separate them (the session's suggestion).** Build a mock sample that fits the lensing of
LRG 1 *in each of the six stellar-mass bins*, not just the full sample (none of the fourteen variants does now), and
compare the y under the central-hole v2 filter with it. If the ratio outside the hole goes to about 1, the deficit was
the mock sample; if it stays near 0.5 while the 220 GHz signal under the hole and the wide-aperture test with a hole
show no extended foreground, the deficit is genuine. The wide-aperture test (section 5.9) answered the central half (no
central source hides a deficit at 5–15′) but not the extended half: the two y maps differ there by 4–5σ.

**What is robust.** The detection; the pipeline amplitude (clusters); the simulated maps; the central component (seen
on both y maps, under both holes, absent in τ); a y below the simulations for LRG 1 and LRG 3 on every map, simulation
and mock sample that the lensing allows, under every filter.

**What is not.**
- *LRG 2:* the two routes disagree (0.69–0.81), the HSC subsample is 2.4σ low, its kSZ sum is unreliable, and its
  offset changes sign with radius.
- *BGS:* the fiducial y map carries a negative central component that cancels the tSZ at 2.875′; the three-band fit
  fails; the standard mock is excluded by the lensing, the six-bin lensing is provisional, and the kSZ depends on the
  velocity zeroing at the 10% level. Under the hole, data over simulation spans 0.37–1.16 over lensing-consistent
  samples.
- *The y-map family* spread (5–16 times the statistical error per bin).
- *The 5–15′ results:* the y-map ratios now stand at ACT resolution with a hole (section 5.9), but with errors of about 20%
  (LRG 1, BGS), on 16.5% of the objects, with an approximate simulated cluster mask and with the two y maps 4–5σ apart;
  the six-band numbers of section 5.5 have no native counterpart.
- *The temperature scales linearly with r_V*, which the simulations bracket (0.60–0.71) but cannot pin down for the
  real survey; and the temperature fits are guarded against failure, not tested for goodness of fit.

**For the f_gas paper** (none of this was changed there):
- The simulated samples at the paper's density do not fit the lensing for LRG 1 (FLAMINGO L1_m9: χ² 237 for 6
  bins; the data's lensing is 0.60 ± 0.03 of the simulated one).
- The paper's direct ionised-gas stacks are like for like with the kSZ data to 2–13% by the estimator test.
- The cluster mask lowers the simulated τ by 1–10% at a fixed sample (under 1% once the lensing is refitted).
- The true line-of-sight dispersion in FLAMINGO is 321–352 km/s against the assumed 300.
- Sub-sample kSZ stacks depend on which mean velocity is removed (open decision).
- SimulationStacker's `ksz_from_delta_sigma` omits (1+z)⁴ for covariances (reported, not edited).
- The BGS production kSZ is 10.2% ± 2.8% lower than with per-cap and redshift-slice velocity zeroing (section 5.10).

---

## 7. Is this a paper?

> **Summary.** In substance still yes for the LRG samples, but with a different headline: a central y component that
> τ does not share, and a deficit outside 2′ whose size is set by the mock sample as much as by the data. Before a
> paper: a mock sample that fits the lensing across stellar mass (or a decision to quote the spread of mock samples as
> the systematic), a physical framing, and the decisions of Appendix A. The wide-aperture test with a hole is done
> (section 5.9): LRG 1 agrees with the simulations at 5–15′ without a dust model, at about 20% precision.

**Scientific value (my assessment).** Still confirmation and sharpening, not discovery: a small-scale pressure deficit
for DESI LRGs is already in the literature (section 1.1), most closely Siegel et al. 2026. What this work adds, after
the follow-ups:
- the temperature *measured* on the same spectroscopic galaxies with one filter for tSZ, kSZ and lensing;
- a filter with a central hole applied identically to data and simulations, which separates a central component (in
  y, not in τ) from the signal outside 2′, which the closest prior work in section 1.1 does not do in this form;
- five simulations, each with its sample matched to the lensing, and a test of the mock samples' mass dependence on the
  lensing itself, across six stellar-mass bins;
- the validation chain of sections 5.2–5.6 and the dust checks of section 5.10.

What it does not have yet: a deficit outside 2′ that is independent of the mock sample. A wide-aperture result that
does not rest on a dust model now exists for LRG 1 and BGS (section 5.9), at about 20% precision and on 16.5% of the
objects. Framed as "a central component and a mock-dependent deficit outside it", it is a
paper; framed as "the pressure is a factor 2.5–3 below simulations", it is not supported by the follow-ups.

**What a referee would still ask.**
1. Which mock sample, and why: the deficit outside the hole spans 0.54–0.95 over lensing-consistent samples of LRG 1,
   none fits the lensing across stellar mass, and the HOD fitted to the full-sample lensing gives 0.44–0.53.
2. What the central component is: a foreground (and which: CIB, dust, radio) or a lower central pressure. A radio-clean
   cut changes the hole-filter y by 5.3σ (LRG 1), and the simulations have no radio-clean sample.
3. The result in physical terms: Y against lensing mass, or a pressure profile, next to the observed cluster relation
   that the pipeline already reproduces.
4. Which y map, and why; the spread of the family as a systematic.
5. The temperature's dependence on r_V, on the velocity reconstruction and on the mean-velocity convention.
6. Independent reproduction of the headline numbers.
7. How the result differs from Siegel et al. 2026, quantitatively.

**What could still overturn the result** (my ranking, most to least likely to matter):
1. *The mock sample.* Now the largest lever: a sample that fits the lensing in every stellar-mass bin could move LRG 1
   outside the hole anywhere in 0.5–1.
2. *Extended foreground beyond the hole* (satellites, neighbours, two-halo CIB), which the hole does not remove. The
   wide-aperture test with a hole did not constrain it: there the two y maps differ by 4–5σ (section 5.9).
3. *The simulations' y below 10¹⁴ M☉,* where the catalogue check loses power, and the lowest stellar-mass bins, where
   the data y is 0.14–0.20 of the standard mock's.
4. *r_V and the velocity reconstruction,* for the temperature (not for the y deficit).

**A possible outline.** (1) Introduction; (2) data; (3) the filter, its central-hole version and the two routes to y;
(4) detection, nulls and the cluster known answer; (5) T_eff from tSZ over kSZ; (6) simulations and sample matching on
lensing, including the lensing across stellar mass; (7) the central component and the deficit outside the hole;
(8) dust tests; (9) wide apertures with a hole; (10) discussion: foreground, mock samples, feedback. LRG 1, 3 (and 4)
as the headline; LRG 2 and BGS shown with their caveats in an appendix.

---

## 8. Next steps

> **Summary.** The wide apertures with a hole are done (section 5.9). The main new need is a mock sample that fits the
> lensing across stellar mass; the rest is turning ratios into physics, choices on the data side, and the decisions of
> Appendix A. All recommendations below are the session's suggestions.

Done since the first revision (2026-11-23/24): the central-hole v2 filter on data and simulations (LRG 1–4, BGS); the
full mass-differential test with six bins, the HOD samples and the six-bin lensing; the y-map family; the Planck-only
dust spectrum; the dust split with lensing; the NVSS cut inside the hole stacks; the kSZ zeroing for all samples; the
temperature-figure guard. The HOD sample (former step 1) is run: it does not close the gap. The wide apertures with a
hole (former step 1 of the second revision) are run on data, kSZ and simulations, with a new wide-aperture cluster mask
for the mock samples: the LRG 1 recovery at 5–15′ stands at ACT resolution without a dust model (0.88–1.43 like for like,
errors about 0.2), BGS is at 0.74–0.99, LRG 2 stays at 0.40–0.52, τ is not detected, and the two y maps differ by 4–5σ
there (section 5.9). It leaves one cheap check: a v2-filter stack on the 16.5% of objects that the wide apertures keep,
to separate the object selection from the scale.

Ranked by what they buy:

| # | Step | Why | Cost | Needs from you |
|---|---|---|---|---|
| 1 | **A mock sample that fits the lensing in each stellar-mass bin** (e.g. an HOD with a free satellite fraction, or abundance matching with a mass-dependent scatter), then y under the central-hole v2 filter against it | The single test that separates the mock sample from a genuine deficit (section 6) | New fits on the existing six-bin lensing; a few allocations | Approve the form of the extra freedom |
| 2 | **Convert the lensing offset into the y offset it implies** through each mock's y–mass relation | Says how much of the LRG 1 and BGS y offsets the mock's mass dependence explains | Analysis of existing outputs | — |
| 3 | **The central component:** a deeper radio catalogue than NVSS, and a radio-clean sample in the simulations | The radio-clean cut moves the hole-filter y by 5.3σ (LRG 1); no simulation counterpart exists | One restack and one simulation selection | Which radio catalogue |
| 4 | **Y against lensing mass** and a pressure-profile fit, with and without the hole | Turns ratios into a result others can compare with | New code, mostly login node; a few days | Agree the form |
| 5 | **Choose the y map** and quote the family spread as a systematic | Needed for any headline number | Analysis of existing stacks | The choice |
| 6 | **Independent reproduction** of the headline numbers, the hole filter included | Everything is from one pipeline | A day | Who does it |
| — | **For the f_gas paper, independent of this one:** refit its mock-sample density on the lensing (LRG 1 needs 2.5–5 times the paper's), decide on the cluster mask in its simulation curves and on the BGS velocity zeroing | The paper-density samples do not fit the lensing of LRG 1; the BGS kSZ moves by 10% with the zeroing | The fits exist (`tsz_sims_calibrated_results.md`) | Your call |
| 7 | **Scope:** LRG 2 and BGS in an appendix; BGS only with the hole | Keeps the headline clean | — | The decision |
| 8 | **Position against the literature:** read Siegel et al. 2026 and Moore et al. 2026 closely; compare like for like with Siegel et al.'s numbers | The closest prior work makes a similar headline claim | Reading | — |

---

## Appendix A. Open decisions

Labels in brackets (U33, S56, …) are the entries of the decision log, `tsz_decisions.md` on `tsz`: U for the
user's decisions, S for the session's, D for the pilot defaults.

| Decision | Options carried | Where it matters |
|---|---|---|
| Primary CMB in the six-band fit (S56) | Through the covariance only, or a free term per aperture | LRG 2, 3 at 5′ |
| Which y map (D2) | Nine carried; fiducial used for headlines | Every y number |
| Mean velocity for sub-sample kSZ stacks (S34, S80) | The catalogue's mean, or the subset's own; or zeroing over the stacked objects, or per cap × redshift slice (section 5.10) | Thirds, lensing subsamples, mass bins |
| BGS production velocity zeroing (S80) | Keep the single catalogue-wide mean (28.76 km/s), or rezero the BGS production catalogues per cap × 0.1 redshift slice (+10.2% ± 2.8% on the BGS kSZ) | Every BGS kSZ and τ number; the f_gas paper's BGS kSZ |
| BGS six-bin lensing (S75) | Keep the provisional version on the parent radial grid (off by 5–24% per mass bin), or run the exact version per mass bin (about 410 GB of new tables on scratch) | Every BGS lensing statement of section 5.7 |
| HOD satellite placement (S71) | Per host, the k most massive luminous satellites (primary), or a uniform draw among all satellite subhaloes (`hod_uniformsat`, full sample only); the published HOD places satellites on halo particles | The HOD variants' stellar-mass bins |
| A simulation split by stellar age or star formation at fixed stellar mass | Add one, to compare with the data's Dn4000 and W3/W1 halves (section 5.10), or not | Whether the dust split can be read as dust |
| Radius convention of the lensing fit (S41) | Angular or comoving; both carried | Calibrated densities |
| Published CAP profile file (S48) | Not identified | A photometric cross-check, stopped |
| Night or day+night maps (D5); ACT only or ACT+Planck (D6) | Both carried | Route S |

## Appendix B. Names used in the files

- **v2 filter** = `DSigma_lensing`; **CAP** = `diskring`.
- **Route N** = y maps (`nilc-fid`, `nilc-cib_b1.6_T24.0`); **route S** = single-frequency fit.
- **outer6** = the six bins at R0 ≥ 2.875′.
- **sham** / **paper** = mock sample at the f_gas paper's density; **lensfit** = lensing-calibrated;
  **lensfit_comoving** = the other radius convention.
- **random-s1, random-s2** = the two random sets; **random-s1+s2** their union.
- **six**, **six_cmb** = the six-band fit without and with the CMB term.
- Mock-sample variants: `base`, `scatter0.2/0.4`, `centrals`, `sat_x2`, `cap2e14`, `cap1e14`, `mask`, `mask_half`,
  `mask_x2`, `mask_centrals`, `mask_cap2e14`.
- Added 2026-11-24: **the central-hole v2 filter** = `DSigma_lensing_hole` (`DSigma_lensing_hole1.96`,
  `DSigma_lensing_hole2.59`; the simulations' `hole2`, `hole3`); **the central-hole CAP** = `diskring_hole`;
  `mask_lensfit` = `lensfit` with the data's cluster mask; `hod`, `hod_wp`, `hod_sigma_arxiv`, `hod_nocap` = the Yuan
  et al. 2024 HOD as published and its parameter variants; `hod_fit`, `hod_fit_nocap` = the HOD with one host-mass offset
  fitted to the lensing; `hod_uniformsat` = the HOD with satellites drawn uniformly; `L1six`, `L1free` = the three-band y
  with the dust spectrum fixed to the six-band fit or β free; **retained fraction** = hole-filter sum over v2-filter sum;
  **inner part** = v2-filter sum minus hole-filter sum over the same bins; **M0, M1, M2** = the mass-differential models
  without offset, with offset, with a power-law trend; `catalogue_mean`, `subset_mean`, `cap_dz0.1`, `stacked` = kSZ
  mean-velocity zeroing schemes; `widemask_lensfit`, `widemask_centrals`, `widemask_cap2e14` = the masked mock samples
  with the data's wide-aperture rule (no galaxy within 27.2′ of a masked cluster; section 5.9, S87).

## Appendix C. Where everything is

Results documents (branch `tsz`, `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz/docs/`):

| Section here | Document |
|---|---|
| 4.1–4.3 | `tsz_pilot_results.md`, `tsz_phase1_results.md`, `tsz_ratio_results.md` |
| 4.4 | `tsz_hsc_lens_results.md`, `tsz_des_lens_results.md` |
| 4.5, 5.1 | `tsz_ratio_results.md`, `tsz_sims_results.md`, `tsz_sims_calibrated_results.md` |
| 5.2, 5.3 | `tsz_amplitude_checks.md` |
| 5.4 | `tsz_ksz_velocity_results.md` |
| 5.5 | `tsz_planck_dust_results.md` |
| 5.6 | `tsz_mass_tail_results.md` |
| 4.5 (fit guard), 5.10 | `tsz_followup_checks.md` |
| 5.7 | `tsz_mass_differential_results.md` |
| 5.8, 5.11 | `tsz_hole_filter_results.md` |
| 5.9 | `tsz_wide_hole_results.md` (decisions S82–S84, S87–S88) |
| Status, jobs, commits | `STATUS.md`; decisions in `tsz_decisions.md` (follow-ups: U34–U45, S66–S86) |

The three follow-up documents are at commit `0061d28` of `tsz`; `tsz_wide_hole_results.md` is not yet committed. Their
outputs (`$TSZ` =
`/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI`):

| What | Where |
|---|---|
| Central-hole v2 filter: per-object filtering, stacks, kSZ, comparison | `$TSZ/spec_Y3_DSigma_lensing_hole{1.96,2.59}/`, `$TSZ/stacks/hole_*/`, `$TSZ/hole/ksz/`, `$TSZ/hole/compare/` (tables and `figures/`) |
| Simulations under the hole filters, HOD fits | `$TSZ/sims/hole/{hod_fit,selections,per_halo,summary}/` |
| Mass-differential test | `$TSZ/mass_differential/full/` (`summary.csv`, `fits.csv`, `bands.csv`, `radial*.csv`, `figures/`), `$TSZ/mass_differential/quick/` |
| y-map family; Planck-only dust spectrum | `$TSZ/ymap_family/`; `$TSZ/planck_dust_spectrum_only/` |
| Dust split | `$TSZ/dust_split/`; selections `$TSZ/selections/summary/extra/` |
| kSZ zeroing | `$TSZ/ksz_zeroing/{LRG_z1..z4,BGS}/` |
| Temperature figures with the fit guard | `$TSZ/ksz_ratio/figures/*_fitguard3.png` |
| Central-hole CAP at 5–15′: per-object filtering, stacks, kSZ, comparison; simulations | `$TSZ/spec_Y3_diskring{,_hole1.96,_hole2.59}_r5-15-n6/`, `$TSZ/stacks/wide_hole_*_r5-15-n6/`, `$TSZ/wide_hole/{ksz,compare,compare_widemask}/` (the like-for-like tables in `compare_widemask/`); `$TSZ/sims/wide_hole/{per_halo,summary,widemask,summary_widemask,checks}/` |
| Six-bin and dust-group lensing | `/pscratch/sd/r/rhliu/projects/Weak_lensing/hsc/products/spec_Y3_v2.1_masspct_rows/`, `spec_Y3_v2.1_dustsplit_rows/` |

Code commits named in the documents: ThumbStack_kSZ `tsz` `8947ed4` (hole weights), `0b5499a` (filter type, driver,
stacks), `33a4729` (offline kSZ), `64db62a`, `4815007` and `33ac112` (comparison), `06e64fb`, `c80bb71` (central-hole
CAP; the wide-aperture runs ran at HEAD `33ac112` and `0061d28`), `674a886`, `8d87280`, `cbad840` (mass-differential fit), `f9da857` (y-map family, Planck-only spectrum), `8e24e3b`
(kSZ zeroing, fit guard), `2191813`, `a28c917` (dust split); SimulationStacker `tsz` `2a7b8f8`, `5b73916`, `34e8d8f` (the
wide-aperture cluster mask ran on `34e8d8f` with uncommitted changes);
DESIxHSC-Lensing `e9db4cc`, `7a9afdf` (lensing in the mass bins and dust groups). Several runs used working trees with
uncommitted changes; the documents say which.

Outputs are under `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/` (scratch: purged
periodically). Each results document ends with "Where the numbers are", naming the table behind every number.
Figures here are copies in `docs/tsz_project_summary_figs/`; Figures A–D come from
`desi/spec_Y3/tsz_summary_figures.py` on `tsz`, the rest from the pipeline scripts. Figures 15–20 and the redrawn
Figures 4–5 are copies of `$TSZ/hole/compare/figures/hole_compare_{retained,variants}_LRG_z1.png`,
`hole_compare_profiles_BGS.png`, `$TSZ/mass_differential/full/figures/mass_differential_full_LRG_z1_data_vs_sim_y_nilc-fid.png`,
`$TSZ/dust_split/figures/dust_split_LRG_z1_mass_vs_leakage.png`, `$TSZ/ksz_zeroing/figures/ksz_zeroing_BGS_sums.png` and
`$TSZ/ksz_ratio/figures/ksz_ratio_more_randoms_{profiles_nilc-fid,teff}_fitguard3.png`. The superseded
`fig03_y_tau_profiles.png` and `fig04_teff_data.png` are kept in the folder.

## Appendix D. Statements withdrawn or corrected along the way

- The pilot's "0.75–0.85 of the published CAP amplitude": the reference file's origin is unknown. Withdrawn.
- "A velocity-weighted stack gives 0.70–0.83 of τ": true only for each galaxy's own velocity; as the data are
  treated it is 1.02–1.13.
- "The CIB-deprojected map fails at cluster centres": an artefact of a covariance-weighted amplitude over
  correlated bins (0.03 where the plain sum ratio is 0.98). Plain sums are quoted since.
- LRG bin 2's temperature (0.36–0.42 by one estimator, 1.2–1.4 by the other): not to be quoted.
- "The data thirds cover 597,109 of 1,052,151 objects": they cover 595,909 of 597,109.
- The half-signal host masses were first reported in M☉; the tables are in M☉/h (add 0.17 dex for M☉).

Added 2026-11-24 (second revision):
- S85 (a): "The offset is flat in radius beyond 2.9′ on both y maps" (section 5.7 of the first revision): with the joint
  covariance the LRG 1 offset on the fiducial map falls as 1/R0² (a constant is rejected, Δχ² 28.2) and is flat only
  under the 1.96′ hole.
- S85 (b): the point-source leak past the 1.96′ hole at a 1.6′ beam is 0.040 at R0 = 2.875′ through the stamp (0.028 for
  the beam alone), not "about 2.2%".
- S85 (c): the "inner" data-over-simulation ratio (0.23 for LRG 1) is the part of the outer-bin sum removed by the hole,
  not a ratio in the inner bins.
- S85 (d): "Variants the lensing excludes reach ≥ 1 under the hole" holds for LRG 1 only.
- S79: the "implied dust bias of 50–90%" from the Dn4000 slope is withdrawn: the Dn4000 halves differ in halo mass
  (lensing +26% ± 8%, LRG 1). The LRG 2 W3/W1 residual (−0.51 ± 0.16) is not to be quoted.
- S66: the quoted α = 0.31–0.39 for LRG bin 3 in the stellar-mass thirds does not reproduce (0.28–0.35 with the
  lensing-calibrated sample); dropped.
- The preliminary mass-differential numbers of the first revision's section 5.7 (diagonal errors, three points) are
  superseded by the full test: the offset model that fitted three points is rejected with six for LRG 1.
- The first revision's expectation that an HOD sample would give "at most 0.56–0.70" for LRG 1 is contradicted: the HOD
  fitted to the lensing gives 0.32–0.36 with the v2 filter, below the standard sample.
- The first revision pointed to arXiv:2606.28559 as a newer DESI DR1/DR2 HOD; the decision log (S69) records that it is
  not an LRG HOD paper (ELG and QSO mocks). The pointer is dropped.
- `tsz_mass_differential_results.md`: the largest condition number of the three-band fits is 5.6e7 (LRG 3), not
  "up to 5.1e7" (the LRG 1 maximum).
- `tsz_followup_checks.md`: the BGS kSZ-zeroing preview (400 resamples) is superseded by the full run (per cap × 0.1
  slice: 1.102 ± 0.028); the `_fitguard` and `_fitguard2` temperature figures are superseded by `_fitguard3`.

Added 2026-11-24 (third revision):
- Section 5.9 of the second revision said the `binned` and `sampled` rows of the simulation-side point-source check were
  not defined: `binned` deposits the source in one pixel and then smooths it (as the simulated particle maps are made),
  `sampled` evaluates the beamed source at the pixel centres (`check_wide_hole_point_source.py`); the data path matches
  `sampled` (0.0220 against 0.0219 at 1.6′).
- S87: the 5′-beam comparison of section 5.5 used mock samples without the data's cluster mask, and the existing masked
  samples are not usable at 5–15′; with the matching wide-aperture mask samples the 5–15′ ratios are 9–20% higher than
  with the unmasked ones (section 5.9).
  The section 5.5 numbers are kept as computed.
