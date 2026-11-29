# What the tSZ measurement still needs for a paper

*Planning document, 2026-11-29. Nothing here is reviewed. The six estimates it draws on were computed on 2026-11-29 from
existing output tables and are **exploratory**: unreviewed, some with zero or one degree of freedom, most with a fixed dust
spectrum. The digests of the three public papers were made by agents that read them on arXiv on 2026-11-29; they paraphrase
the papers, and nothing from them should enter a draft before the paper itself is checked. Every number of the measurement
is provisional, as in the project summary (`docs/tsz_project_summary.md`, "the summary" below), which holds the full results.
The views are mine (the session's) and are written as such; "you" is the author of the measurement, whose questions this answers. Sources and their limits are listed in the appendix.*

**Terms used throughout.**
- *The v2 filter (`DSigma_lensing`)*: the lensing-matched filter of the f_gas paper, applied at 1–6′ in nine lensing bins;
  all sums are over the six bins with centres R0 ≥ 2.875′ (summary §3.1). *The central-hole v2 filter
  (`DSigma_lensing_hole`)*: the same filter with zero weight inside 1.96′ (primary) or 2.59′ (summary §3.2). *The CAP
  (`diskring`)* and *the central-hole CAP (`diskring_hole`)*: compensated apertures at 5–15′ at native ACT resolution, with
  and without the same holes (summary §3.3).
- *Inner part*: the v2-filter sum minus the 1.96′-hole sum over the same six bins, that is, the part of the outer-bin signal
  that comes from inside the hole (summary §3.2). *Outside the hole*: the 1.96′-hole sum itself.
- *The two y maps*: the fiducial ACT DR6 NILC map and the CIB-deprojected one (β = 1.6, 24 K). *The three-band y*: a fit of
  tSZ plus one modified blackbody to the 90, 150 and 220 GHz stacks, tapered to a common 1.88′ beam, with the dust spectrum
  fixed to the fit that adds Planck 353–857 GHz ("the six-band spectrum") (summary §3.5).
- *Mock samples*: simulated galaxies drawn from FLAMINGO haloes. *The standard sample* is stellar-mass abundance matching at
  the density that fits the full-sample lensing (lensing v2.1, HSC Y3). *Lensing-consistent* samples are fitted to the
  lensing, within Δχ² = 1 of the best fit of their family, and with a simulated τ within the data's 1σ (summary §3.8).
- *LRG 1–4*: the four DESI Y3 LRG redshift bins (LRG 1: 0.4 < z < 0.6, 436,690 objects stacked at 1–6′); *BGS*: the Bright
  Galaxy Survey sample.

---

## 1. The short answer

What is missing is a claim that survives both problems. Every headline number now is either exposed to foregrounds (inside
about 2′, which is about R500c of the hosts that dominate y) or depends on the mock sample (outside it). On foregrounds, I
think more can be said than the hole alone suggests, but as a bound, not a measurement: for one modified blackbody of index
0 ≤ β ≤ 3.5 at three dust temperatures, no index brings the inner y of any sample up to the standard sample, and for LRG 1
even the worst modelled case with radio added stays at 0.74–0.80 of it (exploratory estimates). Outside the hole the modelled foreground uncertainty is about 15%, not a factor
of two. Spectra outside those families, emission as extended as the halo, and faint radio stay open with ACT alone. The mass
problem is less data-limited than it looks: the lensing fixes the mean mass, y follows the tail above about 2 × 10¹⁴ M☉,
and that tail can be measured (cluster membership) and folded into a posterior by reweighting the existing mock galaxies.
My recommendation is a measurement with an anatomy of its systematics, not a feedback constraint.

## 2. Where the measurement stands

| Result (provisional) | Numbers | Summary |
|---|---|---|
| Detection, the v2 filter, fiducial map | 14.0, 14.3, 11.0, 7.5, 7.0σ (LRG 1–4, BGS) | §4.1 |
| Pipeline amplitude on ACT clusters | 0.994 ± 0.006 of the Arnaud et al. profile over R0 ≥ 2.875′ | §5.2 |
| y against the standard sample, the v2 filter | 0.30–0.45 in LRG 1–3 over three FLAMINGO runs | §5.1 |
| Inner part, LRG 1 (FLAMINGO L1_m9, standard sample) | y 0.234 ± 0.020 (fiducial) / 0.344 ± 0.021 (CIB-deprojected); τ 0.87 ± 0.14 | §5.3 |
| Inner part, LRG 3 | y 0.184 ± 0.017; τ 0.45 ± 0.10 (both low) | §5.3 |
| Outside the hole, LRG 1 | 0.541 ± 0.044 (standard sample); 0.54–0.95 over lensing-consistent samples of three runs; 0.44–0.53 for the HOD fitted to the lensing | §5.3, §5.4 |
| Fraction of y kept by the 1.96′ hole, LRG 1 | 0.669 ± 0.019 data against 0.28–0.52 in every simulated sample | §5.3 |
| Six stellar-mass bins, LRG 1 | data over simulation in y is a step (0.14–0.20 below the 60th percentile, 0.53–0.58 above); the lensing has a step one bin lower | §5.4 |
| 5–15′, LRG 1, like-for-like samples | 0.88–1.18 (CAP), 1.02–1.43 (1.96′ hole), errors about 0.2, on 16.5% of the objects | §5.6 |
| Temperature, LRG 1 | 0.39 keV (the v2 filter, includes the central component); 0.61 ± 0.33 keV under the hole (derived); simulations 0.8–1.4 keV | §4.7, §5.1 |
| BGS | a negative central component on the fiducial map (5.9σ); standard sample excluded by the lensing | §4.5, §5.3 |

The 1.96′ hole is 0.76 Mpc at z = 0.5; half of the simulated LRG 1 y comes from hosts above M500c = 10^14.04 M☉, whose R500c
is 1.6′ (summary §3.4). So "inside the hole" means the halo out to about R500c, not the galaxy alone.

---

## 3. Problem 1: foregrounds

**Conclusion.** The hole does not remove the contamination; it removes the region where the contamination is worst, which
is also most of the halo. Inside it, the centre cannot be measured to better than about a factor of two, because the inner y
moves by a factor of 2.8 across the range of dust index; but it can be bounded from above for stated model families, and
the bound stays well below the standard sample for LRG 1. Outside the hole, the foreground uncertainty within the modelled
families is about 15%. What ACT cannot bound alone is a contaminant outside those families or as extended as the halo.
*All Estimate numbers in this section are exploratory (`scratch/tsz_paper_gaps/estimates.md`).*

### 3.1 Region by region

| Region | What we know | What bounds it | What limits the bound |
|---|---|---|---|
| Inside the hole (< 1.96′, about R500c of the y-dominant hosts) | LRG 1 inner y at 0.23 (fiducial) to 0.34 (CIB-deprojected) of the standard sample, τ at 0.87 (summary §5.3); the hole removes 68–91% of the 220 GHz signal (§5.5); the fiducial map's extra dust leakage lives here (§5.5) | Dust-index scan (Estimate 6): inner y ≤ 0.43 of the simulation within the β the bands allow, ≤ 0.66 at any β; radio term ≤ 28% of the inner 90 GHz sum at 2σ (Estimate 2) | One modified blackbody per part, three dust temperatures; zero or one degree of freedom; bands at 1.88′ against maps and simulations at 1.6′ |
| Outside the hole, 1–6′ (central-hole v2 filter) | LRG 1 at 0.54 of the standard sample, flat with radius, 0.54–0.95 over consistent samples (§5.3–5.4); 0.16–0.38 μK of 220 GHz signal left in LRG 1–3 (§4.5) | Three-band y over CIB-deprojected y 0.99 ± 0.14 (Estimate 1); y moves by 0.90–1.29 over β = 0–3.5 (Estimate 6); the two maps differ by 12% ± 2% | The leakage common to both maps; extended CIB; radio fill-in up to 70% of the 90 GHz hole sum not excluded by the bands (Estimate 2) |
| 5–15′ (CAP, central-hole CAP) | LRG 1 at or above the simulations; the two maps differ by 4–5σ from R = 7′ outwards (+27% of the fiducial CAP for LRG 1) (§4.6, §5.6) | No dust model needed for the ratios; the hole removes a central source to 2.2% (1.6′ beam) | 220 GHz not detected; the three-band y unusable (a common CMB-like offset); 16.5% of the objects; no τ |

### 3.2 Inside the hole: how far can the dust index go?

Estimate 6 refits the three bands for each part (inner, hole, v2 filter) with the dust index β fixed on a grid from 0 to 3.5
and the dust temperature fixed to the six-band value, 20 K or 24 K (observer frame), and compares the inner y with the
standard sample of FLAMINGO L1_m9. As β falls, more of the 90 and 150 GHz signal is attributed to dust and the inferred y
rises: over β = 3.5 → 0 the LRG 1 inner y goes from 0.84 to 2.37 times its six-band value, a factor of 2.8 (2.6–3.0 in LRG
2–4). That is the first critique of Siegel et al. (section 6) applied to our own data: the centre is model-dependent at the
factor-of-two level. But no grid point closes the gap.

Inner part, data over simulation (standard sample, three-band y; ranges over the three dust temperatures where given):

| Sample | At β = 0 | Largest within the β the bands allow (Δχ² ≤ 4, 1 dof) | Δχ² of β = 0 | Worst case: β = 0 plus radio at its 2σ limit, α = −0.7 / α = 0 |
|---|---|---|---|---|
| LRG 1 | 0.62–0.66 | 0.39–0.43 | 6.9 | 0.74–0.78 / 0.76–0.80 |
| LRG 2 | 0.52–0.53 | 0.26 | 21.4 | 0.86 / 0.97 |
| LRG 3 | 0.43–0.44 | 0.25 | 10.5 | 0.72 / 0.80 |
| LRG 4 (no lensing-calibrated sample) | 0.53–0.65 | 0.31–0.36 | 5.8 | 0.86–0.97 / 1.00–1.09 |
| BGS (two-component fit fails; standard sample excluded by the lensing) | 0.26 | −0.10 | 116 | 0.90 / 1.33 |

(Estimate 6, key-number and worst-case tables. LRG 2, LRG 3 and BGS beyond the first column: six-band temperature only.)

What this supports:
- **With dust alone, no β in [0, 3.5] at any of the three temperatures brings the inner y of any sample up to the standard
  sample.** The same holds for every lensing-consistent sample of LRG 1 and BGS.
- **The bands themselves disfavour the low β that would come closest:** β = 0 costs Δχ² = 6.9 for LRG 1 and more for the
  others, and within Δχ² ≤ 4 the LRG 1 inner y stays at or below 0.43 of the simulation.
- **With radio added, the "below 1" statement holds for LRG 1 and LRG 3 only.** For LRG 1 the worst case is 0.74–0.80. For
  LRG 2, LRG 4 and BGS the 2σ radio limit sits on a third component the fit already prefers (next subsection), and their
  worst cases reach 0.86–1.33. It is dust alone that holds for every sample.

How strong this is. The scan uses one modified blackbody per part, three dust temperatures, and no CMB-like offset. The
sum-level χ² has one degree of freedom. The radio worst case uses the sum-level fit (which gives 0.711 at β = 0 for LRG 1
against 0.655 from the per-bin route) with the radio term fixed at its limit, not a joint scan. The simulated value is
quoted at its central value. And the bands are at 1.88′ while the y maps and simulations are at 1.6′; a central source leaks
0.095 of its response past the 1.96′ hole at 1.88′ against 0.040 at 1.6′ (summary §3.4), so the inner and hole numbers mix
in a beam difference. Siegel et al. did vary β, but as a free parameter over [0, 3] in a variant of one fit per radial bin
(their App. B, as the digest reports it); what this scan adds is the split into inner part and hole, the χ² the bands
assign to each β, and a radio term on top.

### 3.3 Radio: as much weight as dust

**Conclusion.** Radio deserves as much weight as dust. Our own radio test is weaker than Moore et al.'s,
it moves the data in the opposite direction from theirs, and faint sources below NVSS are not bounded by any catalogue cut.

- **What the three bands say (Estimate 2, zero degrees of freedom, fixed six-band dust spectrum).** A three-component solve
  (tSZ, dust, a power-law radio term with α = −0.7) gives, for LRG 1, a *negative* inner radio term (−0.099 ± 0.077 μK in the
  90 GHz band); an emitting term is limited to 0.054 μK at 2σ, 28% of the inner 90 GHz sum (−0.197 μK). Outside the hole the
  2σ limit is 0.198 μK, 70% of the 90 GHz hole sum: there the bands alone cannot exclude a radio fill-in comparable to the
  signal. LRG 2 (inner, +0.188 ± 0.064 μK, 2.9σ) and BGS (+0.276 ± 0.036 μK, 7.7σ) want a third component; with zero degrees
  of freedom that only says the two-component fit is poor (χ² 8.5 and 59.2 for 1 dof), and a wrong fixed dust spectrum or a
  common CMB-like offset would also put power into the radio term. The solve is moderately ill-conditioned: y and the radio
  amplitude correlate at +0.85 to +0.94, and the y errors grow 1.9–3.0 times.
- **What the NVSS cut says (Estimate 3).** 7.7% of the stacked LRG 1 objects have an NVSS source within 1′ (catalogue level
  8.0%, against 4.5% at random positions). If all of their excess 1.4 GHz flux sat at the galaxies with α = −0.7, removing
  them should change the six-bin 90 GHz sum of the v2 filter by −0.25 μK; the measured non-tSZ change is −0.005 ± 0.024 μK.
  The NVSS-matched sources therefore do not survive in our maps as extrapolated. Candidate reasons, none tested: the maps
  are point-source-subtracted, the spectra steepen, and NVSS flux within 1′ is not all at the galaxy.
- **Our cut moves the y the other way from Moore et al.'s.** Removing the NVSS objects leaves the v2-filter y nearly
  unchanged (LRG 1 −1.9σ) and *lowers* the hole-filter y (LRG 1 by 5.3σ, BGS by 6.1σ) (summary §4.5); my untested reading is
  that radio-loud galaxies sit in more massive haloes. Moore et al. find the opposite: radio contamination biases y low,
  and their radio-clean 90 GHz signal shifts *up* by more than 30σ for LRGs; their headline 90 GHz S/N values (> 38 for LRGs)
  are radio-clean, against 8.9 for their full LRG sample (their L36 selection) (Moore et al., IV.D, V.A, as digested). Their
  cut is wider: no NVSS source anywhere in the 2.1′ aperture, which removes 20–30% of objects, against our 1′ and 8%. The
  digest does not record whether their single-frequency maps are source-subtracted, so the two results are not yet
  comparable. This is a reason to redo our test with their criterion, not evidence that we already see their effect.
- **Faint sources are unbounded by catalogue cuts (Estimate 3).** At our 1.88′ beam a 0.1 μK peak at 98 GHz needs about
  150 μJy at 1.4 GHz for α = −0.7 (66 μJy for α = −0.5, 7.8 μJy for a flat spectrum), far below the NVSS completeness of
  about 2.5 mJy. The published median stack of FIRST images on SDSS LRGs gives "typical 1.4 GHz flux densities in the
  10s–100s of microJy" (Hodge et al. 2009, per `notes_external_data.md`). A 0.1 μK central peak enters the v2-filter
  six-bin sum at 0.464 of its value, about 0.05 μK (my arithmetic from Estimate 3) against a measured 90 GHz sum of
  −0.479 ± 0.099 μK: a population at the Hodge et al. level could matter at the 10% level for α = −0.7, and much more if
  flat. A source at the galaxy is nearly removed by the hole (the 1.96′-hole sum responds at 0.0389 of the peak, against
  0.464 for the v2 filter), so this bears on the inner part, not on the region outside the hole.

### 3.4 Outside the hole: about 15%, not a factor of two

**Conclusion.** Within the modelled families the foreground uncertainty of y outside the hole is about 15%. A bound from
the dust-leakage slope does not transfer.

- **The slope bound fails (Estimate 1).** The dust split measured how much more dust leaks into the fiducial map than into
  the CIB-deprojected one per unit 220 GHz signal (−0.104 of the fiducial y for LRG 1 with the v2 filter; summary §5.5).
  Carried to the hole sum, that slope predicts the fiducial map 4% *below* the CIB-deprojected one; the measured difference
  is 12% ± 2% *above* (+0.121 ± 0.020 of the fiducial y for LRG 1; +0.10 to +0.24 for the other samples). Outside the hole
  the two maps differ by a term that does not scale with the 220 GHz signal and has the opposite sign; the slope says
  nothing about it.
- **What holds.** Under the hole the three-band y over the CIB-deprojected y is 0.987 ± 0.135 (LRG 1), 0.970 ± 0.141 (LRG 2)
  and 0.983 ± 0.233 (LRG 3) (Estimate 1): the central values agree to 1–3%, with errors of 14–23%, a 1.88′ against 1.6′ beam
  difference, and the fixed six-band spectrum in the three-band route. Over the whole β range the LRG 1 hole y moves only
  between 0.90 and 1.29 times its six-band value (Estimate 6), and the per-bin χ² excludes β = 0 by Δχ² = 18–22 (LRG 1, 3,
  4). No β on the grid brings the hole y of LRG 1–3 to the standard sample (largest 0.61–0.74).
- So the two routes agree, the two maps differ by 12%, and the β lever is at most +29%: I read this as about 15% within the
  modelled families. The comparison with the simulations outside the hole (0.54–0.95 for LRG 1) is therefore set by the mock
  sample, not by the foreground, as long as the foreground is in those families.

### 3.5 What stays unbounded with ACT alone

- **Spectra outside the modelled families**: two dust components, a dust index that changes with radius, a CMB-like common
  offset. The bands could be fitted with more components, but with three bands they have no degrees of freedom left.
- **Anything as extended as the halo**: clustered CIB from satellites and neighbours, and the leakage common to both maps
  (measured nowhere; one weak estimate, −0.14 with a 68% set of −0.30 to +0.007 of the LRG 1 fiducial y, summary §5.5). This
  is the open half of the foreground explanation. The 4–5σ difference between the two y maps at 5–15′ is consistent with it,
  but the summary (§4.6) leaves open whether it is CIB clustered around the galaxies or a residual of the deprojected map's
  own construction.
- **Why ACT cannot close this**: one dust band at arcminute resolution cannot fix a dust spectrum independently of the tSZ.
  Outside the hole the three band sums barely constrain β (the Δχ² = 4 interval is open at both ends in every sample;
  Estimate 6), and the 220 GHz band had to be tapered to 1.88′ to match 90 GHz.
- **What would address it**: Simons Observatory's 280 GHz band at 0.9′ (and 225 GHz at 1.0′) gives a second dust band at
  arcminute resolution (SO forecast paper, arXiv:1808.07445, per `notes_external_data.md`). Its 93 GHz beam is 2.2′, so the
  centre would still need a beam match. No public SO data release has a date (the same notes).

### 3.6 What more can be done now, in order of value for cost

1. **Turn Estimates 2 and 6 into a reviewed analysis**: per radial bin, with the full band covariance, the model family
   scanned (two dust temperatures, β changing with radius, a CMB-like term, radio with free α), and the bands and the maps
   at one beam. This is the test of the centre that Siegel et al. did not do in this form. Existing stacks; offline.
2. **A hole-radius scan** with more than two radii (the lensing bin edges 1.35, 1.96, 2.59, 3.19′) of y, 220 GHz and τ, to map
   where the dust and the deficit sit. New stacks of existing maps, a few allocations as for the existing hole stacks. The
   220 GHz band alone could also be stacked at its native 1.01′ beam (Naess et al. 2025, per `notes_external_data.md`) for
   the dust profile, though not combined with 90 GHz.
3. **Radio**: redo the radio-clean test with Moore et al.'s criterion (no NVSS source within the aperture), and stack VLASS
   (2–4 GHz, about 2.5″, whole footprint) and FIRST (1.4 GHz, 5.4″, SDSS footprint) cutouts on the galaxies, with LoTSS DR3 in
   the north (dec ≳ −5°), to get the mean radio flux and its spectral index; then predict the fill-in at 90 and 150 GHz. Add a
   radio-clean sample in the simulations (summary §8, step 4).
4. **Far-infrared**: stack the galaxies in the Herschel Stripe 82 complex (HerS + HeLMS, about 360 deg², public on Zenodo) and
   the H-ATLAS GAMA fields (161.6 deg²) on SPIRE maps at 18–36″ for the dust profile and spectrum. Moore et al. state that
   less than 5% of their sources lie in the Herschel footprint, so this is a test of the dust model, not a correction.
5. **The 5–15′ checks already in the summary** (§8, step 2): whether the 16.5% of objects kept at 5–15′ behave like the full
   sample at 1–6′, and whether the jump between the two y maps at 7′ also appears at random positions.

---

## 4. Problem 2: the mass distribution

**Conclusion.** This is less data-limited than it looks, because only the lensing has been used. The lensing fixes roughly
the mean host mass; y follows the tail above about 10^14.3 M☉. That tail is an observable (a cluster-membership fraction),
and the existing simulated galaxies can be reweighted to match it and the six-bin lensing, giving a posterior on the
predicted y without new stacks. How far this narrows the present factor of about 1.8 between lensing-consistent samples
(summary §5.4) is unknown until it is tried. *Estimate 4 numbers are exploratory (one simulation, FLAMINGO L1_m9; LRG 1
at z = 0.5; host M500c in physical M☉).*

### 4.1 The lensing fixes the mean; y follows the tail

Across the LRG 1 mock samples that fit the lensing (the five lensing-consistent abundance-matched samples and the two HODs
fitted to the lensing), Estimate 4 finds:

| Host mass M500c above | Fraction of galaxies | Share of the summed y, the v2 filter | Share of the summed τ |
|---|---|---|---|
| 10^13.5 M☉ | 0.110–0.116 (same to 5%) | 0.73–0.88 | 0.41–0.51 |
| 10^14.0 M☉ | 0.018–0.036 (factor 2.0) | 0.29–0.65 | 0.11–0.27 |
| 10^14.3 M☉ = 2 × 10¹⁴ M☉ | 0.0003–0.0139 (factor 46) | 0.01–0.43 | 0.003–0.13 |

The mean simulated y of these samples ranges over a factor 1.65 (2.78 to 4.59 × 10⁻⁷). Three cautions, all from Estimate 4:
the factor 46 includes the two HODs; among the five consistent abundance-matched samples it is 32 (0.0003–0.0097). The host
caps act on friends-of-friends mass, so the small tail of the capped samples is partly by construction. The satellite
fraction does not track the tail (0.22 for a capped sample with almost no tail). The 1.96′ hole does not help: it slightly
raises the tail's share of y (1–48%).

### 4.2 Measure the tail: a cluster-membership fraction

The quantity that differs most between samples the lensing cannot tell apart is the fraction of the sample in hosts above
about 1–2 × 10¹⁴ M☉, i.e. 0.03–1.4% of LRG 1, roughly 100 to 6,000 of the 436,690 stacked galaxies (my arithmetic). That is a
data observable: the fraction of our galaxies that are members of, or projected within, optical clusters above a richness
threshold, which a mock must then match with the same definition.
- **Catalogue**: Wen & Han 2024 (ApJS 272, 39; arXiv:2404.02002) covers the Legacy Surveys footprint (about 24,000 deg²) to
  z ≈ 1.5, with λ500 ≥ 10 corresponding to M500 ≈ 0.47 × 10¹⁴ M☉ (0.20 dex) on a weak-lensing-calibrated relation. The ACT SZ
  catalogues cover the high-mass end (DR5: 90% complete above 3.8 × 10¹⁴ M☉ at z = 0.5 for S/N > 5); redMaPPer SDSS DR8 covers
  0.08 < z < 0.55 as a cross-check for LRG 1 (all per `notes_external_data.md`).
- **Complications**: the data are already masked around ACT clusters (about 6′ holes, 88% of the ACT DR5 clusters in the
  footprint; summary §2), so the membership must be counted on the stacked objects and the mock must carry the same mask;
  the ACT completeness above suggests the 1–3 × 10¹⁴ M☉ range largely survives that mask, which is why it matters.
  Richness-mass scatter (0.2 dex) moves galaxies across a threshold at the steep end of the mass function; projection and
  photometric cluster redshifts add interlopers (our spectroscopic redshifts help only on the galaxy side); miscentring
  affects which galaxies count as members. The mock needs the same definition: a richness drawn with scatter, the same
  projected radius and redshift window, and the same completeness.

### 4.3 An isolated-central subsample

Selecting galaxies with no brighter neighbour within a projected radius and redshift window removes most of the satellite
ambiguity, at a cost in signal that has not been estimated. A suggestive pointer: in the lowest three stellar-mass bins of
LRG 1 the data y over the centrals-only mock is 1.59 ± 0.67, 0.99 ± 0.53 and 0.95 ± 0.33 (data jackknife only; from
`tsz_mass_differential_results.md` §3.3 on the `tsz` worktree, the document the summary cites for §5.4, not from the summary
itself). That mock is excluded by the full-sample LRG 1 lensing, its lensing ratio in those bins is 1.14, 1.06 and 1.40, and
it is compared with the full data bins, not with an isolated-central data subsample. It shows only that a centrals-only
comparison is worth making.

### 4.4 Reweighting instead of new mocks

The per-galaxy simulation files already hold, for every simulated galaxy selected by any variant, its y and τ under each
filter (nine lensing bins, including the hole filters), its ΔΣ under the v2 filter (comoving M☉/pc²), its stellar mass,
host masses and central flag (`$TSZ/sims/hole/per_halo/{LRG_z1,LRG_z2,LRG_z34,BGS}/`; the column description is in each
file's `.json`). Reweighting these galaxies to match the six-bin lensing and the membership fraction, with the weights
sampled under a stated prior, gives a posterior on the predicted y under each filter with no new stacks. What could go
wrong:
- **The haloes must be there.** The files index the union of the existing variants' members, so a reweighting can only
  redistribute galaxies some variant already selected; a tail outside that union cannot be created.
- **Satellite assignment** is fixed by the variants' rules; reweighting satellites against centrals is itself a choice.
- **The prior is the "form of the freedom"** (summary Appendix A): it decides how far the posterior can move.
- **The lensing in the lowest stellar-mass bins is noisy**: 17% and 13% relative errors in the two lowest LRG 1 bins (13–33%
  over LRG 1–3; Estimate 5), and only the 9% of lenses with HSC pairs enter it. The data stellar masses are photometric and
  their errors are not forward-modelled.

### 4.5 The ratio y/τ

The ratio y/τ (the temperature) does not need a gas-density model on the data side, but it is **not** less sensitive to the
mock than y: the mass-tail variants leave the simulated τ within 2% while their y ranges from 0.54 to 1.14 times the standard
sample's (summary §5.4), so the simulated y/τ inherits the full spread of y. τ alone is
the mock-insensitive probe, and it is the statistical limit (26–90% relative error with the v2 filter; section 5), so neither
τ nor y/τ can carry the argument alone. The inner-part τ of LRG 1 (6.0σ; summary §5.3) is the exception that makes the
central result possible.

---

## 5. What is limited by statistics

**Conclusion.** y is not statistics-limited (7–15%); τ, and with it every temperature, is; so are the lowest stellar-mass
bins of the lensing, LRG 4, and everything at 5–15′. *Estimate 5 is exploratory and gives jackknife errors only.*

Relative errors of the six-bin sums (Estimate 5):

| Sample | y, fiducial, the v2 filter / 1.96′ hole | τ, the v2 filter / 1.96′ hole | Lensing, full sample | Lensing, two lowest stellar-mass bins |
|---|---|---|---|---|
| LRG 1 | 0.072 / 0.080 | 0.34 / 0.54 | 0.043 | 0.17, 0.13 |
| LRG 2 | 0.070 / 0.082 | 0.90 / 8.4 | 0.058 | 0.29, 0.23 |
| LRG 3 | 0.091 / 0.121 | 0.38 / 0.56 | 0.126 | 0.33, 0.32 |
| LRG 4 | 0.133 / 0.149 | 0.73 / 1.09 | 0.209 | 0.39, 0.73 (up to 1.88 in other bins) |
| BGS | 0.143 / 0.086 | 0.26 / 0.31 | 0.033 (provisional six-bin lensing) | 0.21, 0.12 |

- τ limits every y/τ statement; the LRG 1 temperature under the hole is 0.61 ± 0.33 keV (summary §4.7).
- At 5–15′ τ is not detected (|S/N| ≤ 1.9) and the ratios carry errors of 16–22% (LRG 1, BGS) and 25–65% (LRG 2–3) (summary
  §5.6).
- No joint covariance of y, τ and the lensing exists (Estimate 5); the derived temperatures treat them as independent.
- What is *not* statistics-limited: the y deficit with the v2 filter, the central y component, and the spread between mock
  samples, which is a systematic.

---

## 6. The other papers and the critique of Siegel et al.

**Conclusion.** None of the three public papers solves either problem; each states its own caveats. Our main differences are
the hole, τ on the same objects, and an explicit spread of lensing-calibrated mock samples. The digest of Siegel et al.
confirms all six of your critiques in substance: critique 1 with the correction that theirs is a joint fit, not a
subtraction, and critique 4 only partly, with several of its specific numbers not found in the text. Several apply to us
too; we have answered some of them, not all.

### 6.1 What each paper did about the two problems (from the digests; their own caveats in their words where quoted)

| | Liu et al. 2025 (arXiv:2502.08850) | Moore et al. 2026 (arXiv:2609.08939) | Siegel et al. 2026 (arXiv:2608.00164) | This work |
|---|---|---|---|---|
| Galaxies | Photometric DESI LRGs, four photo-z bins | DESI DR1 spectroscopic LRG, BGS; eROMaPPer clusters | Photometric DESI LRGs, log M* > 11.25 | DESI Y3 spectroscopic LRG 1–4, BGS |
| Dust/CIB | NILC with CIB deprojection (β = 1.7, 10.7 K); moment deprojection with about 20% residual scatter; dust "expected to be dominated by ... the galaxies in the samples themselves" (IV.5) | Deprojected NILC maps; 220 GHz rescaled to 90/150 GHz with β minimising χ²; the inner core (< 2′) needs a lower β; the method "assumes all of the contamination may be described by one SED" (II.B) | Joint fit of tSZ, one modified blackbody (β = 1.7, 24 K fixed) and radio, 4 parameters for 3 channels, per radial bin; β free over [0, 3] as a variant | Two y maps, three-band fit, Planck-anchored spectrum, moment maps, dust-proxy split, central holes; β scanned per part (Estimate 6, exploratory) |
| Radio | Not mentioned in sections I–VII; point sources subtracted above S/N 5 | NVSS within the aperture removed (20–30%); radio-clean 90 GHz signal up by > 30σ (LRG) | Power-law term with free α; VLASS radio-quiet subsample gives y about 1σ higher; headline uses the full sample | NVSS within 1′ (8%); full sample in the headline; three-band radio term (Estimate 2, exploratory) |
| Mass distribution | "the true mass distribution of our stacked sample is unknown" (III.1); TNG haloes 10^12.5–3.8 × 10¹⁴ M☉, satellite fraction fixed | Luminosity-to-M_vir for LRG; HOD satellites; two-halo term "unable to obtain reliable estimates" (VI) | Log-normal stellar-mass selection (0.2 dex) fitted to galaxy-galaxy lensing, centrals and satellites; UniverseMachine check | Five simulations, samples fitted to lensing v2.1; HOD fitted to the lensing; six stellar-mass bins; spread 0.54–0.95 outside the hole (LRG 1) |
| Beam | All maps at 1.6′ before NILC | Forward-modelled beam ratios; correction to 90 GHz and ILC | All maps "convolved to" 1.6′, procedure for 90 GHz not described | Bands tapered to 1.88′; y maps at 1.6′; hole leak quantified (summary §3.4) |
| Result | "a large deficit of gas at R<3 arcmin" against TNG | Optical depths from tSZ; no comparison with simulated y | FLAMINGO L1_m9 over-predicts y by ≳ 2× at 1.6′; no formal significance quoted | y deficit inside about R500c with τ present (LRG 1); outside, mock-dependent; recovery at 10–15′ (LRG 1) |

The digest of Moore et al. gives no journal reference; the summary (§1.1) lists one. I use the digest's line in the appendix.

### 6.2 Your six critiques of Siegel et al.: what the text confirms, and whether they apply to us

| # | Critique (paraphrased) | Siegel et al.'s text (digest verdict) | Applies to us? What we have done |
|---|---|---|---|
| 1 | The dust subtraction at 1.6′ is model-dependent; β, T_d fixed; tests vary parameters, not the model | Partly confirmed as stated, confirmed in substance: a joint forward fit, not a subtraction; β = 1.7 and 24 K fixed in the fiducial fit; β free only as a variant; the model form is not varied (III.3, V.1, App. B) | Yes. Our centre is model-dependent by a factor of 2.8 over β (section 3.2). We have scanned the index and bounded it for stated families (exploratory), not varied the model form. The critique's "β ≈ 2.5–3.2 for LRG 2–4" does not match our current six-band values (β = 1.31, 1.72, 2.93; summary §5.5), which follow the beam matching; it seems to describe the pilot |
| 2 | Radio: the radio-quiet subsample gives higher y; the full sample is used anyway; flat-spectrum radio below VLASS unbounded | Confirmed: radio-quiet = no VLASS source within 1.6′; about 1σ higher y; full sample in the headline; the α = 0 VLASS limit (20 μK arcmin²) noted as a blind spot (III.3, V.1, App. B) | Yes, more so. We also use the full sample, our cut is NVSS at 1′ (weaker than both theirs and Moore et al.'s), and our cut lowers the hole-filter y (section 3.3); no simulated radio-clean sample |
| 3 | The beam treatment is not described | Confirmed: only "convolved to 1.6′" is stated | Answered for us: bands tapered to 1.88′, maps at 1.6′, the hole leak quantified (0.095 at 1.88′, 0.040 at 1.6′); the beam mismatch enters every three-band hole number |
| 4 | The high-mass tail is assumed, not measured | Partly confirmed: log-normal 0.2 dex selection fitted to lensing for the mean halo mass and satellite fraction; extreme variants called "physically implausible" (IV.4, App. A). Not found in the text: χ² or PTE of the lensing fits, the 4.8σ and 2.9σ failures, the 10^13.7–10^14.25 M☉ range of an external validation | Yes. Ours is quantified as a spread (0.54–0.95 outside the hole; Estimate 4's factor 46 in the tail), not solved (section 4) |
| 5 | Cluster masking differs between data and simulation | Confirmed: data drop LRGs within 15′ of ACT clusters; the simulation drops galaxies in haloes above M500,max (two wordings) (IV.4, App. C) | Answered: the mock samples carry the data's cluster mask at each filter's reach (12.3′ at 1–6′, then refitted to the lensing; 27.2′ at 5–15′, not refitted, at most 2.1% on the lensing) (summary §3.8, §5.6) |
| 6 | Selection effects not forward-modelled: photo-z scatter, stellar-mass errors, no satellite fraction or HOD comparison | Confirmed as "not stated"; a satellite-fraction value and an HOD comparison were not found in the text | Partly. Spectroscopic redshifts remove photo-z scatter; we quote satellite fractions (0.11–0.25) and compare with an HOD. Stellar-mass errors are not forward-modelled, and no mock fits the lensing across stellar mass |

Your own verdicts (notes) carry over: critique 3 is a fair question but speculative as an explanation of their
deficit; critique 5 is right in direction but probably small at 1.6′; and on critique 4, most plausible widenings of the tail
*raise* the prediction, so the mass argument favours a smaller deficit only if the simulation's own tail is too heavy. That
last point applies to us as much as to them.

### 6.3 The private draft

A fourth paper exists only as a private draft (Popik et al., in preparation; not public, known to me only from your
description, and not to be quoted). As you describe it, it fits physically motivated models and emulators, among them a
GNFW model and a CAMELS-derived emulator, to stacked tSZ and kSZ profiles with an updated forward-model pipeline, handles the
mass selection with an HOD, finds that the data prefer a far more extended profile than physical models or simulations
produce, and finds the tSZ hard to fit, which it attributes to likely residual foregrounds. In my reading our result is
qualitatively the same "more extended than the models" picture (a deficit inside about R500c, a recovery by 10–15′ for LRG 1,
with τ on the same objects showing that the gas has not left the centre), and their difficulty with the tSZ is our problem 1.

---

## 7. What kind of paper

**Conclusion.** I recommend a measurement with an anatomy of its systematics, not a feedback constraint. LRG 1 and LRG 3 as
the headline; LRG 2, LRG 4 and BGS with caveats. (The summary §7 put LRG 4 with the headline; I would move it down, since it
has no lensing-calibrated sample.)

Structure:
1. **Detection and the three filters**: the v2 filter, the central-hole v2 filter, the CAP and the central-hole CAP, with the
   cluster known answer (summary §4.1, §5.2).
2. **Inside about R500c**: y low while τ is there (LRG 1 only; in LRG 3 τ is low too), with the foreground bounded for
   stated model families: the maps give 0.23–0.34 of the standard sample; the scan bounds it from above at 0.43 within the
   β the bands allow, 0.66 at any β, 0.80 with radio at its 2σ limit (LRG 1, Estimates 2 and 6 once reviewed). The map
   values are not a strict lower limit: a steep dust spectrum (β = 3.5) gives an inner y 0.84 times the six-band value
   (Estimate 6). The summary makes no lower-limit claim and I would not make one.
3. **Outside the hole**: consistent with, or below, the simulations within a quantified mock uncertainty, ideally a posterior
   (section 4.4); the foreground at about 15% for the modelled families.
4. **Recovery by 10–15′ for LRG 1**: at about 2σ within the test and 2.2–3.6σ between scales, on 16.5% of the objects
   (summary §5.6).
5. **The mock-selection systematic made explicit**: the tail fraction, the six-bin lensing, the reweighting.

What I would not claim: "the pressure is a factor 2.2–3.3 below the simulations" (summary §7); a temperature deficit or a
feedback constraint outside the hole; that the central component is gas (it is bounded, not identified); that radio is
excluded; any BGS statement from the fiducial map with the v2 filter; the first tSZ + kSZ temperature or the first DESI
spectroscopic tSZ stack (summary §1.1).

What would make it a stronger paper: a mock posterior that fits the six-bin lensing and the membership fraction; the radio
and far-infrared tests of section 3.6; and a result in physical units (Y inside and outside about R500c against the lensing
mass, next to the observed group and cluster relation that the pipeline reproduces; summary §8, step 7).

---

## 8. Work list and decisions

| Step | What it buys | Cost | Data needed | Needed from you |
|---|---|---|---|---|
| **No new data** | | | | |
| 1. Mock posterior by reweighting the per-galaxy files to the six-bin lensing (then the membership fraction) | Turns the 0.54–0.95 spread into a posterior; the test the summary (§6) says separates the mock from a genuine deficit | Offline, days; no stacks | Existing per-galaxy files, lensing v2.1 six-bin tables | The form of the freedom (prior) |
| 2. Reviewed foreground scan (Estimates 2 and 6 per bin, full covariance, model family, one beam) | A bound on the centre that can go in a paper | Offline, days | Existing joint stacks | Which families to scan |
| 3. Hole-radius scan (1.35, 1.96, 2.59, 3.19′) of y, 220 GHz, τ | Where the dust and the deficit sit | A few allocations | Existing maps | – |
| 4. Radio-clean test with the aperture-wide NVSS criterion; radio-clean sample in the simulations | Comparability with Moore et al.; the opposite sign explained or not | One restack, one simulation selection | NVSS, already matched at 1′, re-matched at the aperture radius | – |
| 5. The two 5–15′ checks (subset at 1–6′; map jump at random positions) | Separates object selection from scale; ties the map difference to the galaxies or not | Under an hour each (summary §8) | Existing filtering files | – |
| 6. Y inside and outside about R500c against lensing mass | A result in physical units | New code, a few days (summary §8) | Existing stacks | Agree the form |
| 7. Choose the y map; quote the family spread | Any headline number | Analysis of existing stacks | – | The choice |
| 8. Independent reproduction of the headline numbers | Everything is from one pipeline | About a day (summary §8) | – | Who does it |
| **External public data** | | | | |
| 9. Cluster-membership fraction (Wen & Han 2024; ACT DR5/DR6; redMaPPer for LRG 1) in data and mocks | Measures the tail that the lensing cannot see | Days; catalogue download (the Wen & Han page was not opened) | Public catalogues | Whether to pursue |
| 10. VLASS and FIRST cutout stacks (LoTSS DR3 in the north) | Mean radio flux and spectral index; predicted fill-in at 90 and 150 GHz | Days to weeks; large cutout volume on scratch | VLASS Quick Look via CADC; FIRST cutout server; LoTSS DR3 | Whether to pursue |
| 11. SPIRE stacks in HerS + HeLMS and H-ATLAS GAMA fields | Dust profile at 18–36″ and its spectrum, on a few per cent of the sample | Days | Zenodo HerS+HeLMS maps; H-ATLAS public maps | Whether to pursue |
| **Waits for Simons Observatory** | | | | |
| 12. A second dust band at arcminute resolution (280 GHz at 0.9′) | Fixes the dust spectrum independently of the tSZ; bounds extended emission | No release date known | SO LAT maps | – |

Decisions I need from you:
1. **The form of the mock freedom**: reweighting the existing galaxies (with which prior), an HOD with a free satellite
   fraction, or abundance matching with a mass-dependent scatter (summary Appendix A).
2. **Whether to pursue the external-data tests** (steps 9–11), and in which order; my order is membership, radio, far-infrared.
3. **The BGS six-bin lensing**: run the exact version per bin (about 410 GB of new tables) or keep BGS out of the
   stellar-mass argument (summary §8, step 3).
4. **Scope**: LRG 1 and 3 as the headline, LRG 2, LRG 4 and BGS in an appendix (BGS only with the hole), and the paper type
   of section 7.

---

## Appendix. Sources, where the estimates live, and their limits

**The measurement.** `docs/tsz_project_summary.md` (this checkout, 2026-11-24), cited by section. One number in section 4.3
comes from `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz/docs/tsz_mass_differential_results.md` §3.3, the results
document behind summary §5.4. The column description of the per-galaxy simulation files is in
`$TSZ/sims/hole/per_halo/LRG_z1/FLAMINGO_L1_m9_67.json` (`$TSZ` =
`/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI`, scratch, purged periodically).

**The estimates.** `scratch/tsz_paper_gaps/estimates.md` in this checkout (git-ignored), with one script, log and table per
estimate (`est1_*` to `est6_*`). They read existing output tables only, import code read-only from the `tsz` worktree
(`desi/spec_Y3/tsz_hole_compare.py`, `desi/spec_Y3/tsz_sed.py`), and log the path, size and modification time of every input.
Each reproduces documented numbers as a sanity check. Their limits, as they state them:
- Estimate 1 (dust bias outside the hole): the slope's transfer to the hole is assumed and fails; it bounds only the part of
  the leakage that scales with 220 GHz; the three-band ratios carry the beam mismatch and the fixed dust spectrum.
- Estimate 2 (tSZ, dust, radio solve): zero degrees of freedom; fixed six-band dust spectrum; y and the radio term correlated
  at +0.85 to +0.94; no detection of radio is possible.
- Estimate 3 (faint radio): catalogue-level fluxes; nothing below the NVSS limit; the reasons for the over-prediction untested.
- Estimate 4 (mass tail): one simulation, one mass definition; capped samples partly by construction; cluster-catalogue
  completeness, purity and miscentring not considered.
- Estimate 5 (relative errors): jackknife only; no joint covariance of the probes.
- Estimate 6 (β scan): one modified blackbody per part, three dust temperatures, no CMB-like term; simulation errors not
  included; the hole-sum simulation value recovered from a ratio; the beam caveat applies throughout.

**The papers** (bibliographic lines as given in the digests, `scratch/tsz_paper_gaps/notes_*.md`):
- R. Henry Liu, Simone Ferraro, Emmanuel Schaan, et al. (57 authors), "Measurements of the Thermal Sunyaev-Zel'dovich Effect
  with ACT and DESI Luminous Red Galaxies", arXiv:2502.08850 (v1 12 Feb 2025; v2 18 Feb 2026). Physical Review D 112, 083561
  (2025), DOI 10.1103/jqn8-19gx. (Sections I–VII read; appendices not read.)
- J. E. Moore, C. Popik, Y. Gong, et al., "Optical Depths from the Thermal Sunyaev-Zel'dovich Effect with ACT DR6 and DESI
  DR1 Spectroscopic Galaxies and Optically-Selected Clusters", arXiv:2609.08939 (v3). Journal reference: not stated on the
  page.
- Jared C. Siegel, Alexandra Amon, Jenny E. Greene, et al., "Evidence for a thermal pressure deficit in galaxy groups from
  the tSZ effect and weak lensing", arXiv:2608.00164v1 [astro-ph.CO], 31 Jul 2026.
- The private draft (Popik et al., in preparation) and your critique: `notes_user_siegel_critique.md`.

**External data** (`notes_external_data.md`; "VERIFIED" there means the agent opened the page): Wen & Han 2024 (ApJS 272, 39;
arXiv:2404.02002); ACT DR5 SZ clusters (Hilton et al. 2021, arXiv:2009.11043) and ACT DR6 SZ clusters (arXiv:2507.21459);
redMaPPer SDSS DR8 (Rykoff et al. 2014, arXiv:1303.3562); Hodge et al. 2009, arXiv:0907.1081 (AJ 138, 900); FIRST (Helfand,
White & Becker 2015, arXiv:1501.01555); VLASS (https://science.nrao.edu/vlass); LoTSS DR3 (Shimwell et al. 2026,
arXiv:2602.15949); NVSS (https://www.cv.nrao.edu/nvss); HerS (Viero et al. 2014, arXiv:1308.4399); HeLMS (Asboth et al. 2016,
arXiv:1601.02665); combined HerS + HeLMS maps (Zemcov, Feder & Wills 2024, arXiv:2410.00252); H-ATLAS DR1 (Valiante et al.
2016, arXiv:1606.09615); SO forecast (arXiv:1808.07445); ACT DR6 maps (Naess et al. 2025, arXiv:2503.14451). Check wording
against each paper before anything enters a draft.
