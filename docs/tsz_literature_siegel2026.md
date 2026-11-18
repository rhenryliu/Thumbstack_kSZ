# Literature review: Siegel et al. (arXiv:2608.00164) and stacked tSZ + dust SED fits

*2026-11-17. A literature review, not results: nothing was run for it. Sources: the arXiv HTML of
2608.00164 read through a fetch summariser (quotes are at most ~125 characters and may be lightly
paraphrased; check the paper before reusing a quote), two literature searches of the same day
(abstract pages opened for every arXiv ID listed under "References"; PDFs read for the precedents
marked [P]), the subagent report of 2026-11-09 in the main checkout's git-ignored
`NOTES/tsz/reports/02_papers_2502.08850_2608.00164.md`, and our own outputs, named where used.
Statements marked "my arithmetic" or "inference" are not from any paper. The reference list is for
reading, not a citation record: re-check every entry before it goes into a `.bib`.*

## Summary

1. **What Siegel et al. measure.** CAP (`diskring`) stacks of DESI photometric LRGs
   (log M★ > 11.25, 0.4 < z < 1.02) on the ACT DR6 90, 150 and 220 GHz day+night coadds at a
   common 1.6′ beam, with tSZ separated from dust and radio by an SED fit in each aperture. HSC Y3
   galaxy–galaxy lensing is used only to select matching FLAMINGO haloes. FLAMINGO L1_m9
   overpredicts y by ≳2× at 1.6′ at all masses and redshifts; fgas−8σ, which matches the kSZ of
   other papers, still by ≈2×. They read this as gas about 2× too hot, i.e. missing non-thermal
   pressure, and quote no formal significance.
2. **The y at small apertures is model-derived.** At 1.6′ dust is >60% of the 150 GHz signal in
   their lowest mass bin and ≈20% in the highest. The fiducial fit **fixes** T_d = 24 K and
   β = 1.7 (β = 1.7 ± 0.5 is a separate fit on a radio-quiet subsample) and frees the radio
   amplitude and index. Their robustness tests vary parameters inside this model family; the
   fiducial model gives the highest y of their variants, and freeing β lowers y.
3. **Precedents.** Stacked tSZ + dust SED fits go back to 2013; fits that add radio exist
   (Gralla 2014, Verdier 2016, Hall 2019), all with dust anchored above 220 GHz (Herschel, Planck
   353–857 GHz, AKARI). Dust anchored only by the 220 GHz band, per radial bin, was done by
   Meinke et al. 2021 and 2023, without radio. No precedent was found for tSZ + dust + radio with
   only bands at or below 220 GHz. The closest precedents warn against exactly this (section 4).
4. **Assessment.** The overprediction by FLAMINGO L1_m9 looks robust: it holds where dust is
   ≈20%. The claim that even fgas−8σ is ≈2× too high inside 3′, and the temperature reading built
   on it, rest on a dust and radio model that three bands cannot check at the stack centre. Every
   known way the model can fail there (core dust with a lower β, flat-spectrum radio below the
   VLASS limit, a residual beam mismatch) biases y low, i.e. towards a deficit.
5. **For our measurement.** The same limits apply to our route S in the inner bins. The defensible
   position without dust data above 220 GHz: R₀ ≥ 2.9′ as the measurement, point-source nulling
   for the inner bins, and the disagreement between routes as a systematic.

## 1. What Siegel et al. did

J. C. Siegel, A. Amon, J. E. Greene, I. G. McCarthy, E. Quataert, W. Coulton, "Evidence for a
thermal pressure deficit in galaxy groups from the tSZ effect and weak lensing", arXiv:2608.00164
v1, 31 July 2026, submitted to ApJ (29 pages, 15 figures).

**Galaxies (Sec. II.1).** DESI photometric LRGs, Legacy Surveys DR9 photo-z (DR10 consistent),
random-forest stellar masses (Zhou et al. 2023b). Redshift bins (0.40, 0.54), (0.54, 0.71),
(0.71, 0.86), (0.86, 1.02); log M★ > 11.25 split into narrow mass bins; M₅₀₀ = 10¹³–10¹⁴ M☉.
No BGS. Object counts and mass-bin edges are not in the text.

**Maps (Sec. II.2–3).** ACT DR6 single-channel day+night coadds at 90, 150, 220 GHz (native
2.1′, 1.4′, 1.0′) convolved to a common 1.6′ Gaussian; night-only maps consistent. Whether the
coadds are ACT-only or ACT+Planck is not stated. Masks: point sources >5σ, extended sources >10σ,
ACT DR6 clusters S/N > 6; galaxies within **15′** of a masked pixel or a cluster are dropped. The
NILC CIB+dβ y maps (Coulton et al. 2024; T_d 10.7–24 K, β 1.0–1.8) are a comparison only.

**Filter (Sec. III.1).** CAP: W = 1 for θ < θ_d, −1 for θ_d ≤ θ ≤ √2 θ_d; θ_d = 0.8′–6.4′
(0.4–3 cMpc/h at z = 0.7), fiducial 1.6′. Unweighted mean, angular units, jackknife covariance
(number of regions not stated).

**SED fit (Sec. III.2–3, App. B).** Per sample and per aperture, MCMC over log y, log A_dust,
log A_radio and the radio index α, with "wide uniform priors"; dust a modified blackbody with
T_d = 24 K and β = 1.7 fixed; relativistic SZ neglected. Conclusions are drawn from the upper
limit on y (percentile not defined; Fig. 7 shows 2σ upper limits where y is consistent with zero).
Radio-quiet subsample: no VLASS source within 1.6′; there β free gives 1.7 ± 0.5 (per redshift
bin 1.6 ± 0.7, 1.6 ± 0.6, 1.8 ± 0.5, 1.8 ± 0.6) and the radio amplitude is consistent with zero.
Radio ≲10% at 150 GHz. The VLASS-detected fraction rises from 8% to 13% with M★ (a sample
fraction, not a contamination level). Dust at 6.4′ still ≈10%.

**Their own caveats (quoted through the summariser).** "With only three channels, jointly
constraining the tSZ, dust, and radio contributions is a highly degenerate problem." "In the ACT
frequency range, β and Tdust are degenerate." Full sample without radio: "the tSZ and dust model
can fit the data but only for β ≳ 2.5." "Radio sources with flat SEDs could be undetected by VLASS
but still be significant at ACT frequencies." The SFR is "systematics-dominated, because the dust
SED must be extrapolated beyond the ACT frequency range."

**Robustness tests.** Free β: y shifts by <1σ, *increasing* the deficit. No radio: <1σ. VLASS-based
radio prior: consistent within 1σ. Radio-quiet against full sample: consistent within 1σ, the
radio-quiet y systematically higher.

**Lensing and simulations (Sec. IV, App. A, D).** HSC Y3 ΔΣ with `dsigma` (no boost factor: no
randoms for the photometric sample), 0.2 (0.5) – 20 cMpc/h, jackknife. FLAMINGO 1 Gpc³ L1_m9 and
fgas−8σ lightcones; simulated galaxies drawn from a log-normal M★ distribution (σ = 0.2 dex, centre
fitted to the lensing), centrals and satellites, M₅₀₀ > 10^14.3 M☉ removed; simulated y maps
convolved with a 1.6′ Gaussian. This forward-models miscentring, the two-halo term and the mass
distribution. Variants (centrals only, σ = 0.05 dex, no cluster mask) "do not fully resolve the
deficit".

**Results (Sec. V–VII).** L1_m9 "overpredicts the Compton y signal by ≳2× at 1.6′ over the full
mass and redshift range". fgas−8σ "approximately reproduc[es] the higher-mass observations at
z=0.5 but overpredict[s] the Compton y signal elsewhere" and "still overpredicts Compton y by ≈2×
at 1.6′". The discrepancy "is largest at small apertures: ≲3′"; for some bins the simulations
reproduce the larger apertures. No y table in the text (values only in Figs. 6–8, 11–12). Radial
dependence deferred; no Y₅₀₀. The temperature reading ("an overprediction of the gas temperature by
≈2×", Sec. VI.1) comes from fgas−8σ matching the gas density of other kSZ analyses (Siegel et al.
2025a, Bigwood et al. 2025), not from a kSZ measurement on this sample. Rejected: kinetic pressure
(15% → 5% in FLAMINGO), hydrostatic bias (≲10%), electron–ion non-equilibrium. Proposed: cosmic
rays, magnetic fields. They suggest the ≳10× deficits of earlier stacked tSZ studies, 2502.08850
included, partly reflect residual dust in deprojected maps.

**Not stated in the text** (questions for the paper or its authors): how the f090 map was
sharpened to 1.6′ (measured B_ℓ or Gaussian; any taper in ℓ; any check on point sources); how the
dust fraction of Fig. 4 is normalised; the bounds of the radio priors; the percentile of the
"upper limit"; object counts; number of jackknife regions; ACT-only or ACT+Planck coadds.

## 2. How it compares with the tSZ work here

| | Siegel et al. | Here (branch `tsz`) |
|---|---|---|
| Galaxies | Photometric LRGs, log M★ > 11.25 | Spectroscopic LRG bins 1–4 and BGS (the kSZ samples), all masses; mass thirds as selections |
| Filter | CAP, cumulative | The v2 filter (option C, `DSigma_lensing`), nine lensing-matched bins |
| Maps | 90/150/220 day+night at "1.6′" | Route N (nine NILC y maps) and route S (f090/f150/f220, night and day+night, ACT+Planck and ACT-only; common beam 1.88′ tapered or 2.07′) |
| Foregrounds | Per-aperture tSZ + dust (fixed T_d, β) + radio power law | Route S levels 0–2 (no radio term, β fitted); NVSS 1′ radio cut as a selection; point-source nulling |
| Masking | 15′ around sources and S/N > 6 clusters | The kSZ mask and objects (decision D1, untested against 15′: T13, T14) |
| Lensing | HSC Y3, used to choose simulated haloes | Lensing v2.1 (DESI × HSC); a tSZ stack on its exact galaxies (`docs/tsz_hsc_lens_results.md`) |
| kSZ | Borrowed from other papers and selections | Same objects, same filter (direction B of `docs/tsz_plan.md`, not started) |
| Simulations | FLAMINGO L1_m9, fgas−8σ, forward-modelled | Six simulations planned (Phase 2, not started) |

- **Same question, different route.** Their temperature claim is an inference through FLAMINGO.
  A filter-matched tSZ/kSZ ratio on the same objects (direction B) measures it, per annulus.
- **Their headline scale is where our measurement is weakest.** Their deficit is at ≲3′; our
  significance comes from R₀ ≥ 2.9′ and our inner two bins are foreground-dominated on every y map.
  Through CAP a central source shifts every aperture by about the same amount; through the v2
  filter it falls as 1/R² into the inner bins.
- **Agreement where comparable.** Common beam: our β for LRG bin 1 is 1.7–1.9 against their
  radio-quiet 1.7 ± 0.5. T_d does not move y (our T2; their degeneracy statement). Night and
  day+night agree in both. Dust fraction falls with mass (theirs) and the f220 amplitude is flat
  across mass thirds while y rises ~7× (ours, `docs/tsz_phase1_results.md`).
- **NILC against the SED fit: not like for like yet.** Theirs: CIB+dβ y maps read below the SED
  fit at <3′ and low mass. Ours: route S reads below the 24 K `deproj_cib` map (0.47–0.76) at
  R₀ ≥ 2.9′. Different map variant, radii and filter, and our beams are not matched (1.6′ against
  1.88′); "Next" item 1 of `docs/STATUS.md` would settle it.
- **Mass weighting.** y scales roughly as M^5/3 and the kSZ and lensing roughly as M; they handle
  this with the FLAMINGO forward model and narrow mass bins, which our Phase 2 has to mirror
  (their halo cap M₅₀₀ < 10^14.3 M☉ against SimulationStacker's 5×10¹⁴ M☉/h parent cap).
- **Direct comparison of numbers** needs their data release or digitised figures and a CAP stack on
  our samples with a matching mass cut.

## 3. Precedents for stacked tSZ + dust (± radio) SED fits

| Paper | Bands in the fit | Dust anchored by | Per radius? | Radio? | Dust T, β | Caveat relevant here |
|---|---|---|---|---|---|---|
| Planck Int. XI (2013) | HFI 100–857; final 100/143/217 | 353–857 (check) | No (matched filter) | — | — | Unsure the fiducial dust spectrum suits the sources; quotes the three-band result [P] |
| Greco et al. 2015 | Planck 100–353 | 353 GHz | No (one aperture) | No | Fixed 20 K, 1.78 | Results not sensitive to β, T_d [P] |
| Gralla et al. 2014 | ACT 148/218/277, Herschel, radio | Herschel | No | Yes (synchrotron) | Fixed 20 K, 1.8 | With a steepening synchrotron, SZ preferred at much lower significance [P] |
| Crichton et al. 2016 | ACT 148/218/277, Herschel | Herschel | No | Radio-quiet sample | Fitted 40.7 K, 1.12 | A two-temperature dust model fits with no SZ (PTE 0.35) [P] |
| Verdier et al. 2016 | 7 highest Planck bands | Planck HFI | No | Yes | 19.1 K, 2.71 (via Soergel) | Disagrees with Crichton |
| Soergel et al. 2017 | Planck 70–857, AKARI | 353–857, AKARI | No | Test only | Fitted | Only T_d β^0.6 constrained; SZ "contingent on an accurate dust emission model" [P] |
| Hall et al. 2019 | Radio, ACT 95–277, Herschel SPIRE/PACS | Herschel | No | Yes | Two components, 34 and 73 K | Excess at 95/148 beyond dust and synchrotron [P] |
| Vavagiakis et al. 2021 | ACT f090/f150; Herschel for dust | Herschel (~4% of sample) | No (2.1′) | No | Priors 10–40 K, 1.2 ± 0.1 | Central dust at f150 stronger than the Herschel estimate [P] |
| Amodeo et al. 2021 | ACT f090/f150, Herschel | Herschel | Yes | No | Priors 10–40 K, 1.2 ± 0.1 | No attempt to infer dust properties [P] |
| Meinke et al. 2021 | SPT(+Planck) 95/150/220 | **220 GHz only** | Aperture + profile | No | Priors 20 ± 5 K, 1.75 ± 0.25 | Dust "heavily determined by the integrated 220 GHz values, which is also the noisiest" [P] |
| Meinke et al. 2023 | SPT + ACT DR5 90/150/220 | **220 GHz only** | **Yes**, 0.5′ bins | No (flagged) | Priors 20 ± 3 K, 1.75 ± 0.25 | Dust parameters "within 1.5σ of the prior mean"; radio "would then underestimate the tSZ signal" [P] |
| Spacek et al. 2016, 2017 | SPT 150/220; ACT 148/220 | Source-count model | No | Population model | — | Two-band results 0.9σ / 1.8σ |
| Battaglia et al. 2026 | ACT DR6 single-frequency | — | — | NVSS matching | — | Declines a three-band parametric fit ("more free parameters than we have frequency bands") |
| Moore et al. 2026 (after Siegel) | ACT+Planck 90/150/220 | 220 GHz template | Core separate | NVSS removal | — | The inner core needs a lower β than the outer profile |

Siegel et al. cite Greco 2015, Soergel 2017, Vavagiakis 2021 and Meinke 2021 as precedents. In
the reference list as read, Gralla 2014, Hall 2019 and Meinke 2023 did not appear (not searched
for by name; check the paper).

## 4. Is a dust model anchored on 220 GHz trustworthy at the stack centre?

**Noise is not the issue at the centre.** The ACT DR6 f220 map is ~4.6× noisier than f090/f150
(median depth 64 against 14 μK-arcmin, day+night; Naess et al. 2025). In a stack it is still
precise at the centre: LRG bin 1, night tapered common-beam maps, data minus random, f220 =
0.350 ± 0.025 μK at 1′ and 0.470 ± 0.036 μK at 1.625′, but 0.115 ± 0.034 μK at 6′
(`$TSZ/phase1/summary/LRG_z1/profiles.csv`).

**The extrapolation is the issue.** Same stacks, R₀ = 1.625′: f150 = +0.115 ± 0.009 μK. Dust at
150 GHz is about 0.32–0.33 of its 220 GHz value for β ≈ 1.6–1.7 (pilot results: 0.32 for β = 1.6,
20 K), so ≈ +0.15 μK of dust against ≈ −0.04 μK of tSZ. The dust ratio changes by
ln(150/220) ≈ −0.38 per unit β, so Δβ = 0.5 moves the dust by ~20% and the tSZ by ~±80% (my
arithmetic). At 6′ the dust share is small (Siegel: ≈10% at 6.4′) and the same error barely
matters. The fitted β for this variant is 1.79 (1.33–2.21) on all nine bins
(`$TSZ/phase1/summary/route_s.csv`, `night-cb1.6`, L1).

**How large an error would fake a factor 2 in Siegel's bins** (my arithmetic; 24 K dust at
z ≈ 0.6, fraction taken as dust / (dust + |tSZ|) at 150 GHz, which the paper does not define): the
missed contamination must equal the fitted tSZ. Dust ≈ 20% (highest mass) needs ~5× more dust at
150 GHz than fitted, i.e. β < 0: dust cannot do it. Dust > 60% (lowest mass) needs ~1.7× more,
β ≈ 0.4: far from 1.7 but not absurd.

**Known ways the model fails at the centre, all biasing y low:**

- *Core dust with a different spectrum.* Moore et al. 2026 need a lower β in the core; a lower β
  puts more dust at 150 and 90 GHz than β = 1.7 predicts. Meinke et al. 2023 find most of the dust
  within 2′ extended (point source log M_d = 8.43–8.46 against 8.82–8.83 within 2′, so ~57–59%
  beyond the point source: the search agent's arithmetic). Siegel's L_bol ≈ 5×10¹⁰ L☉ is 6–20×
  the L_IR of matched quiescent galaxies (Magdis et al. 2021: ⟨z⟩ = 0.50 and 0.85,
  log M★ ≈ 11.2, log L_IR = 9.40–9.89, T_d = 19–20 ± 4 K), which suggests (inference) that the
  1.6′ aperture also collects clustered emission from neighbours whose spectrum need not match.
  The 24 K they adopt comes from CIB-galaxy, nearby-galaxy and cosmic-mean dust studies
  (Planck 2013 XXX, Lamperti et al. 2019, Chiang et al. 2025), none of them quiescent galaxies or
  LRGs; with β fixed, 20 against 24 K changes the 150/220 ratio by only a few per cent (my
  arithmetic), consistent with our T2.
- *Radio below the VLASS limit.* Faint radio sources become flat-spectrum and core-dominated
  (Whittam et al. 2013); Siegel flag this themselves. Galaxies hosting radio sources carry about
  twice the y (Battaglia et al. 2026), so a radio cut also selects on mass.
- *Beams.* In our pilot, native beams alone gave β = 2.5–3.4, which fell to 1.8–1.9 for LRG bin 1
  with a common beam (`docs/tsz_phase1_results.md`). A true 1.6′ f090 beam was not achievable from
  the measured beam (we reached 1.88′ with a taper). Siegel's full sample without radio needs
  β ≳ 2.5; they attribute it to radio, but it is also the signature of a residual beam mismatch
  (inference; their beam treatment is not described).

**Our own fits** (common beam, no radio term, `night-cb1.6`, passband coefficients, 20 K;
`$TSZ/phase1/summary/route_s.csv`):

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| β, level 1, all nine bins | 1.79 | 2.53 | 2.61 | 3.14 | 3.50 (grid edge) |
| β, level 1, R₀ ≥ 2.9′ | 1.68 | 2.56 | 2.08 | 3.19 | 3.50 (grid edge) |
| Level 2 extended dust, amplitude / error | 4.1 | 5.5 | 1.9 | 1.9 | 1.1 |

A single dust spectrum describes LRG bin 1 only; β is steep for LRG bins 2–4 (roughly Siegel's
redshift range) and fails for BGS; for LRG bin 3 the inner bins pull β steeper.

## 5. Implications for this work (no action taken)

- The 220 GHz route can be quoted with confidence beyond ~3′. Inside, it needs dust information
  above 220 GHz: Herschel stacks over the overlap area (the Amodeo and Vavagiakis approach) or
  Planck 353–857 GHz at ~5′ resolution.
- Point-source nulling removes central unresolved emission of any spectrum (not extended dust);
  it is the inner-bin handle that needs no dust model.
- VLASS would test radio below the NVSS limit (decision U5).
- A like-for-like check of Siegel's numbers: route S at a common beam plus nulling on the highest
  stellar-mass third, which needs only offline stacking of the existing filtering, and a CAP stack
  with their mass cut.

## 6. Corrections to earlier notes

- The 2026-11-09 report: "radio fractions 8–13%" is the VLASS-detected fraction of galaxies, not
  the radio share of the signal. β = 1.7 and T_d = 24 K are fixed in the fiducial fit;
  1.7 ± 0.5 is the radio-quiet fit that motivates the value, not a prior.
- `docs/tsz_plan.md` and `docs/tsz_decisions.md` give the masking of 2608.00164 and 2609.08939
  together as "10–15′"; Siegel et al. use 15′.

## References

Status: abstract page opened on 2026-11-17 for every arXiv ID below; [P] = PDF read; venues as
given by arXiv or INSPIRE.

Siegel et al. and its citations (INSPIRE, 2026-11-17, may lag):
- 2608.00164 Siegel, Amon, Greene, McCarthy, Quataert, Coulton 2026, preprint (submitted to ApJ)
- 2610.17200 Ondaro-Mallea, Hadzhiyska, Angulo 2026 (cites it)
- 2609.21861 Shavelle, Siegel, Bigwood, Amon, Teyssier 2026 (cites it)
- 2611.03580 Keja, Karagiannis, Coulton, Meerburg 2026 (cites it)

Precedents (section 3):
- 1212.4131 Planck Collaboration, Intermediate results XI, A&A 557, A52 [P]
- 1409.6747 Greco, Hill, Spergel, Battaglia 2015, ApJ 808, 151 [P]
- 1310.8281 Gralla et al. 2014, MNRAS 445, 460 [P]
- 1510.05656 Crichton et al. 2016, MNRAS 458, 1478 [P]
- 1509.07306 Verdier et al. 2016, A&A 588, A61
- 1612.06296 Soergel et al. 2017, MNRAS 468, 577 [P]
- 1907.11731 Hall et al. 2019, MNRAS 490, 2315 [P]
- 2101.08373 Vavagiakis et al. 2021, PRD 104, 043503 [P]
- 2009.05558 Amodeo et al. 2021, PRD 103, 063514 [P]
- 2009.05557 Schaan et al. 2021, PRD 103, 063513 [P]
- 2103.01245 Meinke et al. 2021, ApJ 913, 88 [P]
- 2306.04760 Meinke et al. 2023, ApJ 954, 119 [P]
- 1601.01330 Spacek et al. 2016, ApJ 819, 128 [P]
- 1610.02068 Spacek et al. 2017, ApJ 834, 102 [P]
- 2607.08721 Battaglia, Melin, Hill, Bartlett 2026, preprint
- 2609.08939 Moore, Popik et al. 2026, accepted to PRD
- 2606.28099 Zhao, Krolewski, Afshordi 2026, preprint (cross-spectra; radio-inclusive 90/150/220 recipe)

Dust and radio of massive quiescent galaxies (section 4):
- 2101.04700 Magdis et al. 2021, A&A 647, A33
- 1703.02207 Gobat et al. 2018, Nature Astronomy
- 2508.18097 Adscheid et al. 2025, A&A 702, A186
- 2504.05384 Chiang, Makiya, Ménard 2025, ApJ 992, 65
- 1309.0382 Planck Collaboration 2014, XXX, A&A 571, A30
- 1909.05266 Lamperti et al. 2019, MNRAS 489, 4389
- 1211.5300 Whittam et al. 2013, MNRAS 429, 2080
- 2503.14451 Naess et al. 2025, JCAP 2025(11), 061 (ACT DR6 map depths)

Other recent tSZ results on reduced pressure in groups (abstracts only):
- 2506.07432 Pandey et al. 2025 (DES Y3 lensing × ACT DR6 tSZ)
- 2507.04476 Dalal et al. 2025, JCAP 03 (2026) 036
- 2610.21628 Das, Chiang, Mathur 2026
