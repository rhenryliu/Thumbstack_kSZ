# The tSZ project: thermal SZ of DESI galaxies with the lensing-matched filter

*Written 2026-11-23 as a reading document: what was done between 2026-11-09 and 2026-11-23, what it shows, and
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
0.30–0.45 of the FLAMINGO runs'. For the lowest-redshift bin the optical depth agrees with the simulations (0.84–1.13);
for the higher-redshift bins it is also low (0.5–0.85, at 1–3σ), though less so than y. We tried to break this result six ways. The pipeline
recovers known clusters to 0.97–1.00; the simulated y maps match their halo catalogue to 0.96–1.06; a kSZ estimator
run on the simulations as on the data returns 1.02–1.13 of the true optical depth; with Planck 353–857 GHz
anchoring the dust spectrum, the y at these scales changes by under 15%; no lensing-consistent choice of mock sample
brings the data above about 0.65 of the simulations; and the cluster mask that the data carry and the simulations
lacked is a 3–12% effect. In wide apertures (5–15′) the lowest-redshift LRG bin recovers to 0.8–1.3 of the
simulations: there the pressure looks more extended, not missing. The wide-aperture numbers are less secure than
the rest: there the Planck-anchored y and the fiducial y map differ by up to a factor of two, depending on how
the primary CMB is treated. Every dust test here assumes one modified blackbody, so a dust or CIB residual with
another spectrum, which is degenerate with a tSZ deficit, is not excluded (section 5.5). BGS and LRG bin 2 are not robust enough to interpret. One finding bears directly on
the f_gas paper: at that paper's mock-sample density the simulations do not fit the lensing of LRG bin 1. A similar small-scale deficit has been reported for photometric DESI LRGs (Liu et al. 2025; Siegel et
al. 2026); what is new here is the temperature measured on the same spectroscopic objects with one filter, the
validation chain, and the recovery at large apertures. The measurement and its validation chain are, in my
assessment, the core of a standalone paper for LRG bins 1, 3 and 4; what is missing is an HOD-based mock sample, a
physical framing (Y against mass, or a pressure profile), and a handful of decisions.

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
aimed at the one surprising result.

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
(`diskring`, CAP) of R = 5–15′ at a 5′ beam, is used only for the Planck test (section 5.5).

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

![y and scaled tau profiles](tsz_project_summary_figs/fig03_y_tau_profiles.png)

*Figure 4. y (blue) and τ scaled by the fitted temperature (orange), full samples (left column) and
stellar-mass thirds. Rows: LRG 1–4, BGS. The grey band is the range used. LRG 2's τ falling to zero and the BGS
rows are the problem cases. The negative orange curve of the BGS full sample is not a negative optical depth: the
temperature fit failed there (θ = −0.011 with χ² 45.8 against 46.0 for θ → ∞, on the fiducial map), and the figure
script plots θτ whatever the status of the fit.*

![Temperature of the data](tsz_project_summary_figs/fig04_teff_data.png)

*Figure 5. T_eff for the full samples and thirds, both y maps, both mean-velocity conventions for the thirds.*

---

## 5. Results II: against simulations, and the attempts to break it

> **Summary.** Simulations predict 0.8–1.4 keV; like for like the data's temperature is 0.26–0.45 of FLAMINGO's. For LRG 1 the deficit is in y
> alone; for LRG 3 and 4 the optical depth is low too (0.5–0.85), but y is lower still.
> Six checks, each able to explain a factor of two had it failed. At the scales of the headline (2.9–6′) five
> came back at the 0–15% level; the sixth, the mock sample's mass distribution, can account for up to a factor 1.5
> under extreme assumptions. At 5–15′ the lowest-redshift LRG bin recovers, but there the dust test is not clean:
> the Planck-anchored y is 0.45–2.0 times the y maps, depending on the map and on the CMB treatment.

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
  relax this, and their numbers are not tabulated in this document.
- *The 5′ comparison is the weakest part of the work.* Smoothing to the Planck beam spreads a central source over
  5′, and a compensated aperture holds a central source inside its disc at any beam, so the 5–15′ apertures see
  the central dust of the galaxy in full. The agreement of LRG 1 with the simulations at 5–15′ rests on the dust
  model more than any other number here.
- *At 1–6′* each bin of the v2 filter has constant weight inside its inner edge, so a central source enters every
  bin, falling roughly as 1/R².
- A central hole in the filter removes the central source but not extended emission from satellites and
  neighbouring galaxies, which is degenerate with the tSZ in the same way.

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

### 5.7 A mass-independent offset in the stellar-mass thirds (preliminary, 2026-11-23)

Fitting the three stellar-mass thirds as data_k = α sim_k − c (sums over R0 ≥ 2.875′, lensing-calibrated samples,
diagonal data errors, one degree of freedom) gives for LRG 1 a slope near one and an offset as large as the
full sample's y:

| Sample | α | c over the full-sample y | χ² |
|---|---|---|---|
| LRG 1, fiducial map (L1_m9 / fgas−8σ / Jet) | 0.81 / 0.95 / 0.87 | 1.13 / 1.15 / 0.95 (± 0.09) | 0.10 / 0.00 / 0.26 |
| LRG 1, CIB-deprojected map | 0.83 / 0.98 / 0.90 | 1.05 / 1.06 / 0.87 | 0.20 / 0.04 / 0.41 |
| LRG 2, fiducial map (L1_m9) | 0.44 | 0.23 ± 0.07 | 7.5 |
| LRG 3, fiducial map (L1_m9) | 0.31 | 0.04 ± 0.10 | 0.33 |

For LRG 1 the same fit on τ gives α = 0.99 ± 0.29 and c = 0.19 ± 0.36 of the full-sample τ: no offset is required
there, but it is weakly constrained. Fitted bin by bin, the offset beyond 2.9′ is flat with radius on both y maps
(2.3–3.1 × 10⁻⁸ on the fiducial map, 2.3–3.4 × 10⁻⁸ on the CIB-deprojected one); inside 2.5′ the fiducial map shows
an additional central component (up to 6 × 10⁻⁸ at 1′) that the CIB-deprojected map does not. A central point
source would fall as 1/R² in this filter, so the offset beyond 2.9′ is extended. BGS is not interpretable (the
offset is five times the full-sample y, and a power law in the simulated y fits better). The random-position
stack subtracted from every third, which is common to the thirds and so degenerate with c, is 4% of c on the
fiducial map and −1% on the CIB-deprojected one (LRG 1): it does not explain the offset. Errors here ignore the
correlations between bins and between thirds, so the χ² values are indicative only.

Three readings are open and not yet separated: a contaminant in the data that does not depend on stellar mass (as
the 220 GHz signal does not), simulated low-mass thirds that are too massive, or a real trend with mass. With three
points and two parameters the fit cannot tell them apart. Source: `$TSZ/mass_differential/quick/` (`headline`,
`radial_perbin`, `random_term`; script `tsz_mass_differential.py` on `tsz`).

---

## 6. Discussion

> **Summary.** For LRG 1 the gas is where the simulations put it, but at 1–6′ its thermal pressure is less than
> half of what they predict; for LRG 3 and 4 the gas inside 6′ is somewhat low as well, and the pressure lower still. For LRG 1 the shortfall closes by 10–15′. Robust: the detection, the
> amplitude calibration, LRG 1 and LRG 3. Not robust: LRG 2, BGS, the 5′ numbers' dependence on the CMB term.
> Several findings bear on the f_gas paper, the first directly: its mock samples do not fit the lensing of LRG 1.

**What we learn (interpretation, provisional).** For LRG 1 the kSZ says the gas mass around these galaxies
matches the simulations once the samples are matched on lensing; for LRG 3 and 4 the gas within 6′ is itself
somewhat low (0.5–0.85 of the simulations, at 1–3σ). In every bin the tSZ is lower still: the gas is colder than
simulated, or its pressure sits further out than the 1–6′ the filter probes. The 5–15′ apertures favour the second reading for LRG 1:
the y summed over the 5–15′ apertures is consistent with the simulations (0.76–1.27 across versions) where the
v2 filter at 2.9–6′ gives 0.38–0.45. That is the direction of strong feedback, but beyond even the most extreme
FLAMINGO variants here, whose aperture-integrated y all grows more slowly with R than the data's. For LRG 2–4 the wide apertures are too noisy to tell "low
everywhere" from "more extended".

**What is robust.** The detection; the pipeline amplitude (clusters); the simulated maps; the sign and rough size
of the y deficit for LRG 1 and LRG 3 across y maps, simulations, mock-sample variants and estimators.

**What is not.**
- *LRG 2:* the two routes disagree (0.69–0.81), the HSC subsample is 2.4σ low, and its kSZ sum is unreliable.
- *BGS:* largest apparent deficit (0.14–0.21) and least trustworthy: the dust model fails, the lensing-calibrated
  density is ten times the paper's, the sample spans z = 0.01–0.50 against one snapshot, and its lowest
  stellar-mass third has negative y.
- *The y-map family* spread (5–16 times the statistical error per bin).
- *A dust or CIB residual with a spectrum other than the assumed modified blackbody* (end of section 5.5), and
  the mass-independent offset of LRG 1 (section 5.7), whose origin is open.
- *The 5′ results* depend on the CMB term: 1.0 or 1.25 of the simulations for LRG 1, 0.25 or 0.55 for LRG 2, 0.5
  or 0.8 for LRG 3. And at 5–15′ the fiducial y map itself is uncertain by up to a factor of two (section 5.5).
- *The temperature scales linearly with r_V*, which the simulations bracket (0.60–0.71) but cannot pin down for the
  real survey.

**For the f_gas paper** (none of this was changed there):
- The simulated samples at the paper's density do not fit the lensing for LRG 1 (FLAMINGO L1_m9: χ² 237 for 6
  bins; the data's lensing is 0.60 ± 0.03 of the simulated one).
- The paper's direct ionised-gas stacks are like for like with the kSZ data to 2–13% by the estimator test.
- The cluster mask lowers the simulated τ by 1–10% at a fixed sample (under 1% once the lensing is refitted).
- The true line-of-sight dispersion in FLAMINGO is 321–352 km/s against the assumed 300.
- Sub-sample kSZ stacks depend on which mean velocity is removed (open decision).
- SimulationStacker's `ksz_from_delta_sigma` omits (1+z)⁴ for covariances (reported, not edited).

---

## 7. Is this a paper?

> **Summary.** In substance yes, for the LRG samples: a three-probe temperature at group scales, a specific
> discrepancy with simulations, and a validation chain that answers the first six referee questions. In form not
> yet: it needs an HOD mock sample, a physical framing, and decisions on scope and conventions.

**Scientific value (my assessment).** High, but as confirmation and sharpening, not discovery. A small-scale
pressure deficit for DESI LRGs is already in the literature (section 1.1), most closely Siegel et al. 2026. What
this work adds:
- the temperature *measured* on the same spectroscopic galaxies with one filter for tSZ, kSZ and lensing, where
  the closest prior work borrows the gas density from other papers;
- five simulations, each with its sample matched to the lensing;
- a validation chain that prior work lacks in this form: clusters through the pipeline, simulated maps against
  the catalogue, the kSZ estimator, Planck-anchored dust, the mock sample's mass distribution, the cluster mask;
- the recovery at 5–15′ for the lowest-redshift bin, which says "more extended", not "missing".

That is enough for a paper if it is framed as the same-object, filter-matched measurement with its systematics
closed, and positioned honestly against Siegel et al. and Moore et al.

**What a referee would still ask.**
1. A mock sample that is not abundance matching: an HOD (the published DESI LRG HOD has about 11% satellites against
   25% in ours, and centrals-only was the strongest lever).
2. The result in physical terms: Y against lensing mass, or a pressure profile, next to the observed cluster
   relation that the pipeline already reproduces.
3. Which y map, and why; the spread of the family as a systematic.
4. The temperature's dependence on r_V and on the velocity reconstruction.
5. Independent reproduction of the headline numbers.
6. Radio contamination, which Moore et al. 2026 find biases the tSZ low: more than our single NVSS-based cut.
7. How the result differs from Siegel et al. 2026, quantitatively: same samples and scales where possible.

**What could still overturn the result** (my ranking, most to least likely to matter):
1. *The data's y at these scales.* The nine y maps disagree by many times the statistical error, the
   CIB-deprojected map gives a y about 20% higher than the fiducial one, and radio emission could bias the stack
   low (Moore et al. 2026). None of this looks like a factor of two at 2.9–6′, where the three-frequency fit with
   Planck-anchored dust agrees with the y maps to 15%, but it is the least closed item: all of these tests share
   the single-modified-blackbody assumption (end of section 5.5), and for LRG 1 the stellar-mass thirds are fitted
   by the simulations' slope with a mass-independent offset as large as the signal (section 5.7).
2. *The mock sample.* Tested at length; an HOD remains. The most favourable variants reach 0.5–0.7.
3. *r_V and the velocity reconstruction,* for the temperature (not for the y deficit).
4. *The simulations' y below 10¹⁴ M☉,* where the catalogue check loses power.

**A possible outline.** (1) Introduction; (2) data; (3) the filter and the two routes to y; (4) detection, nulls
and the cluster known answer; (5) T_eff from tSZ over kSZ; (6) simulations and sample matching on lensing; (7) the
deficit and its tests; (8) scale dependence from the 5′ apertures; (9) discussion: feedback, non-thermal pressure,
extended pressure. LRG 1, 3 (and 4) as the headline; LRG 2 and BGS shown with their caveats in an appendix.

---

## 8. Next steps

> **Summary.** One run completes the mock-sample tests (HOD; it is not expected to close the gap, see below); two
> pieces of new analysis turn ratios into physics (Y–M, temperature at fixed aperture); two data-side questions
> remain open (which y map, radio); the rest is decisions and tidying. Roughly a week of work at the pace of the
> last two.

**Under way since 2026-11-23** (approved by the user; decisions U34–U45 in the decision log): a central-hole
version of the v2 filter (`DSigma_lensing_hole`, hole at 1.96′ and 2.59′) on the tSZ, the kSZ and the simulations;
the mass-differential fit of section 5.7 with six mass bins, joint covariances, each y map and frequency band, τ,
lensing and each simulated sample variant, the HOD sample (Yuan et al. 2024, now approved) included; wide apertures
at ACT resolution with a central hole; a split of the LRG samples by a dust or star-formation proxy (WISE W3/W1,
Dn4000); the BGS velocity zeroing. Results will be added here when they exist.

Ranked by what they buy:

| # | Step | Why | Cost | Needs from you |
|---|---|---|---|---|
| 1 | **HOD mock sample** (hook exists, not run) | The one sample variant left, and the most realistic. Expectation (mine, untested): with about 11% satellites it should fall between the standard sample and centrals-only, i.e. at most 0.56–0.70 for LRG 1, so it completes the test without closing the gap | Two short allocations | Approve parameters: Yuan et al. 2024 (arXiv:2306.06314) as published and with one mass offset fitted to the lensing, or look up the newer DR1/DR2 HOD (arXiv:2606.28559) first |
| 2 | **Y against lensing mass** and a pressure-profile fit | Turns data-over-simulation into a result others can compare with | New code, mostly login node; a few days | Agree the form (Y(<R)–M, or a GNFW fit through the filter) |
| 3 | **kSZ in the 5–15′ apertures** | A temperature at fixed aperture; tells "colder" from "more extended" | About 4 node-hours of filtering plus stacks | Settle the CMB term in the six-band fit |
| 4 | **Cluster mask in the other comparisons** (5′ apertures; optionally the f_gas curves) | Like for like everywhere | One allocation | Whether to touch the f_gas side |
| 5 | **Two-halo check** of the mock samples at 10–15′ | Supports the "extended" reading for LRG 1 | A clustering or large-scale lensing comparison; a day | — |
| 6 | **Choose the y map** and quote the family spread as a systematic | Needed for any headline number; with radio (step 9) the largest open item on the data side | Analysis of existing stacks | The choice |
| 7 | **Independent reproduction** of the headline numbers | Everything is from one pipeline | A day | Who does it |
| — | **For the f_gas paper, independent of this one:** refit its mock-sample density on the lensing (LRG 1 needs 2.5–5 times the paper's), and decide whether to apply the cluster mask to its simulation curves | The paper-density samples do not fit the lensing of LRG 1 (χ² 237 for 6 bins) | The fits exist (`tsz_sims_calibrated_results.md`) | Your call |
| 8 | **Scope:** LRG 2 and BGS in an appendix; BGS in redshift slices as a follow-up | Keeps the headline clean | — | The decision |
| 9 | **Position against the literature:** read Siegel et al. 2026 and Moore et al. 2026 closely; a radio test beyond the NVSS cut; a like-for-like comparison with Siegel et al.'s numbers | The closest prior work makes the same headline claim | Reading, plus one restack with a stricter radio cut | — |

---

## Appendix A. Open decisions

Labels in brackets (U33, S56, …) are the entries of the decision log, `tsz_decisions.md` on `tsz`: U for the
user's decisions, S for the session's, D for the pilot defaults.

| Decision | Options carried | Where it matters |
|---|---|---|
| HOD parameters (U33) | **Decided 2026-11-23 (U43):** Yuan et al. 2024 approved; none for BGS | Step 1 |
| Primary CMB in the six-band fit (S56) | Through the covariance only, or a free term per aperture | LRG 2, 3 at 5′ |
| Which y map (D2) | Nine carried; fiducial used for headlines | Every y number |
| Mean velocity for sub-sample kSZ stacks (S34) | The catalogue's mean, or the subset's own | Thirds, lensing subsamples |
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
| Status, jobs, commits | `STATUS.md`; decisions in `tsz_decisions.md` |

Outputs are under `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/` (scratch: purged
periodically). Each results document ends with "Where the numbers are", naming the table behind every number.
Figures here are copies in `docs/tsz_project_summary_figs/`; Figures A–D come from
`desi/spec_Y3/tsz_summary_figures.py` on `tsz`, the rest from the pipeline scripts.

## Appendix D. Statements withdrawn or corrected along the way

- The pilot's "0.75–0.85 of the published CAP amplitude": the reference file's origin is unknown. Withdrawn.
- "A velocity-weighted stack gives 0.70–0.83 of τ": true only for each galaxy's own velocity; as the data are
  treated it is 1.02–1.13.
- "The CIB-deprojected map fails at cluster centres": an artefact of a covariance-weighted amplitude over
  correlated bins (0.03 where the plain sum ratio is 0.98). Plain sums are quoted since.
- LRG bin 2's temperature (0.36–0.42 by one estimator, 1.2–1.4 by the other): not to be quoted.
- "The data thirds cover 597,109 of 1,052,151 objects": they cover 595,909 of 597,109.
- The half-signal host masses were first reported in M☉; the tables are in M☉/h (add 0.17 dex for M☉).
