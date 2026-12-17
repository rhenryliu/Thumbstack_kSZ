# The thermal SZ of DESI galaxies with the kSZ and lensing filter: paper outline

*Draft outline, rewritten 2026-12-17 for R. H. Liu to read before drafting, and meant to be readable by someone who does
not know the project. Not a record and not a decision. **Every number is provisional**: all of it comes from one
pipeline, most of it from delegated sessions. Numbers are quoted from the files named in square brackets (key in
Appendix A); `[S §x]` is a section of `docs/tsz_project_summary.md` ("the summary"), which traces each number to its
table. Anything marked **[CITE: …]** is a reference recorded by arXiv identifier and not yet checked against the paper.
Project vocabulary (filter names, mock-sample names) is explained where it first appears and collected in Appendix B.*

*What changed on 2026-12-17. The previous version (commit `da604c7`) led with the signal from inside the central hole
and read it as gas colder than simulated. That framing was the drafting session's, not the author's, and is withdrawn:
the centre is masked because the y maps cannot be trusted there, so it cannot carry a claim. This version makes the
measurement outside the hole the result, with LRG 1 and BGS as the lead samples, and keeps the centre only as the
evidence for why it is masked. The author's decisions of 2026-12-17 are listed in §8.*

Figures F1–F9 are made by `desi/spec_Y3/tsz_paper_outline_figures.py` on branch `tsz` (plotting only, from stored
tables and the stored jackknife samples), which checks each against a number quoted here and writes the plotted values
to `[F]`.

---

## The argument in six steps

1. **Three probes of the same galaxies.** Galaxy-galaxy lensing measures the total mass around galaxies, the kinematic
   Sunyaev-Zel'dovich effect (kSZ) the mass of ionised gas, and the thermal SZ effect (tSZ) the gas pressure. Pressure
   over gas mass is a temperature.
2. **One filter for all three.** We measure the tSZ of DESI galaxies with exactly the galaxies, mask and filter of an
   existing kSZ and lensing measurement, so the three can be divided without a model of the gas profile (§3).
3. **The centre cannot be trusted, so it is masked.** Within about 2′ of the galaxies the y maps carry emission from the
   galaxies themselves (dust, radio), which the filter spreads into every radial bin. The evidence is direct: negative
   inner bins, a 220 GHz signal confined to the centre, a central y in BGS that is negative, and a central y that moves
   with the map and the dust model (§4.2). A version of the filter with zero weight inside 1.96′ removes that region
   from data and simulations alike, and is the primary filter of the paper.
4. **Outside the hole the tSZ is detected in five samples** (6.7–12.4σ), together with the optical depth from the kSZ in
   BGS (3.3σ) and, weakly, in LRG 1 and LRG 3 (1.9σ, 1.8σ) (§4.3).
5. **Compared with simulations, y outside the hole is at or below the prediction, by an amount set by the mock galaxies
   and not by the data.** Against mock samples matched to the lensing, LRG 1 is at 0.54–0.95 and BGS at 0.37–1.16 of
   FLAMINGO, because y comes from rare massive hosts that the lensing barely constrains. The paper quotes that spread as
   its systematic. The gas temperature, y over τ, is 0.61 ± 0.33 keV for LRG 1 and 0.41 ± 0.14 keV for BGS, at the low
   end of the simulated ranges and consistent with them within its errors (§5).
6. **At 5–15′ the two detected samples agree with the simulations** (LRG 1: 0.88–1.18; BGS: 0.74–0.99) (§5.3).

---

## Abstract (draft)

We measure the thermal Sunyaev-Zel'dovich (tSZ) effect of DESI spectroscopic luminous red galaxies (LRG; four redshift
bins over 0.4 < z < 1.1) and Bright Galaxy Survey galaxies (BGS) by stacking ACT DR6 Compton-y maps with the galaxies,
mask and lensing-matched filter of the kinematic SZ (kSZ) and galaxy-galaxy lensing measurements of the same samples.
Emission from the galaxies contaminates the y maps within about 2′: the 220 GHz signal is confined there, and in BGS
the central Compton-y is negative. We therefore use a version of the filter with zero weight inside 1.96′, applied
identically to data and simulations. Outside that radius the tSZ is detected at 6.7–12.4σ per sample. Against FLAMINGO
mock samples matched to the lensing, the Compton-y at 2.9–6′ is 0.54 ± 0.04 of the simulated one for the lowest LRG
bin and 0.31 ± 0.03 for BGS with abundance-matched samples, but 0.54–0.95 and 0.37–1.16 over the mock samples that the
lensing cannot tell apart: the tSZ is dominated by rare massive hosts that lensing constrains weakly, and we quote this
spread as the systematic of the comparison. The kSZ optical depth through the same filter gives a gas-mass-weighted
temperature outside 1.96′ of 0.61 ± 0.33 keV for the lowest LRG bin and 0.41 ± 0.14 keV for BGS, against 0.6–1.1 and
0.5–1.4 keV in the simulations. In 5–15′ apertures both samples agree with the simulations (0.88–1.18 and 0.74–0.99).
The two y maps we carry differ by 10–24% outside the hole. We find no deficit of thermal energy outside the halo
interior that survives the uncertainty in the mock galaxy sample.

*Note on the draft abstract: it is written on the fiducial y map with LRG 1 and BGS as the lead samples, both the
author's decisions (§8). All five samples are in every table. "Abundance-matched samples" are the lensing-matched
`lensfit` samples of §3.7; for BGS that sample fits the lensing less well than the capped and centrals-only ones.*

---

## 1. Introduction

- **Problem.** Feedback from active galactic nuclei moves gas out of haloes and changes the matter distribution that
  weak-lensing cosmology relies on; simulations disagree on how much. Gas fractions are the usual constraint
  **[CITE: reviews]**; the thermal state of the gas is an independent one, since feedback that moves gas also heats or
  fails to heat it.
- **The kSZ results this builds on.** Stacked kSZ of DESI galaxies shows gas more extended than the dark matter and
  prefers strong feedback **[CITE: arXiv:2407.07152, 2503.19870, 2604.19744, 2604.19745]**. Combined with HSC lensing of
  the same galaxies through one filter it gives a gas fraction against simulations **[CITE: arXiv:2609.22466]** ("the
  companion paper", submitted; its kSZ pipeline, catalogues, mask and conventions are used here unchanged).
- **The tSZ so far.** A deficit at small radii for photometric DESI LRGs against IllustrisTNG **[CITE:
  arXiv:2502.08850]** and against FLAMINGO with lensing-matched samples **[CITE: arXiv:2608.00164]**; tSZ-derived optical
  depths of DESI DR1 spectroscopic samples and a bias from radio sources **[CITE: arXiv:2609.08939]**; the joint tSZ and
  kSZ of BOSS CMASS **[CITE: arXiv:2009.05557, 2009.05558]**; the sensitivity of stacked tSZ to satellites and massive
  hosts in mocks **[CITE: arXiv:2603.04397]**.
- **The difficulty.** The small-scale deficits are measured where dust and radio emission from the galaxies themselves
  is strongest, and deprojecting a modified blackbody fitted to the mean infrared background does not guarantee that
  the emission of these particular galaxies is removed.
- **This paper.** The tSZ of the companion paper's galaxies through its filter, so that y, τ and ΔΣ refer to the same
  objects and the same radial weighting. New: (i) a central-hole version of the filter, applied identically to data and
  simulations, which removes the region where the y maps are contaminated, whatever the spectrum of the contaminant;
  (ii) y and the kSZ optical depth outside that region on the same spectroscopic objects, hence a temperature;
  (iii) the spread of lensing-matched mock samples carried as the systematic of every comparison; (iv) a comparison at
  5–15′ that needs no dust model.
- **Not claimed.** A pressure or temperature deficit inside the haloes; the first tSZ + kSZ temperature (CMASS); the
  first DESI spectroscopic tSZ stack (DR1); a constraint on feedback models.
- **Plan.** §2 data, §3 methods, §4 the measurement, §5 comparison with simulations, §6 validation and systematics, §7
  discussion.

---

## 2. Data

**2.1 Galaxies.** DESI Y3 spectroscopic LRGs in four redshift bins and the BGS sample, exactly the catalogues of the
companion paper's kSZ measurement, from which objects near bright sources and clusters were already removed. Each has a
reconstructed line-of-sight velocity (for the kSZ) and a stellar mass (photometric for LRG, CIGALE for BGS).

| Sample | Redshift | Mean z (lensing) | In catalogue | Stacked at 1–6′ | Stacked at 5–15′ | 1.96′ in Mpc (physical) | Simulation snapshot |
|---|---|---|---|---|---|---|---|
| LRG 1 | 0.40–0.60 | 0.51 | 597,109 | 436,690 | 98,458 | 0.75 | z = 0.5 |
| LRG 2 | 0.60–0.80 | 0.71 | 918,354 | 671,923 | 151,002 | 0.87 | 0.75 |
| LRG 3 | 0.80–0.95 | 0.87 | 731,638 | 535,470 | 121,106 | 0.93 | 1.0 |
| LRG 4 | 0.95–1.10 | 1.01 | 297,823 | 218,030 | 48,871 | 0.97 | 1.0 |
| BGS | 0.01–0.50 | 0.26 | 2,224,546 | 1,633,126 | 373,054 | 0.49 | 0.30 (FLAMINGO), 0.26 (TNG) |

`[S §2]`; the Mpc column is the 2′ column of `[S §3.4]` scaled to 1.96′. The stacked number depends on the filter's
reach because of the mask (§2.3): 73% of each catalogue at 1–6′, 16.5% at 5–15′.

**2.2 Maps.** All from ACT DR6, in the ACT footprint.
- *Compton-y maps* (for the tSZ): needlet internal-linear-combination (NILC) maps at a 1.6′ beam. Two are carried
  throughout: the **fiducial** map, which carries the headline numbers, and a **CIB-deprojected** one (the combination
  is constrained to null a modified blackbody of index 1.6 and temperature 24 K, at the cost of more noise), which is
  always given beside it. The result of a deprojected map depends on the spectrum assumed for the deprojection
  **[CITE: arXiv:2502.08850]**; seven further variants (other dust spectra; deprojection of the spectrum's first
  derivative) are used only as a systematic (§6.2).
- *Single-frequency maps* (for the contamination tests): ACT+Planck coadds at 90, 150 and 220 GHz, source-subtracted,
  tapered to one common effective beam of 1.88′. The tSZ is negative at 90 and 150 GHz and vanishes near 220 GHz, where
  dust dominates.
- *Planck 353, 545, 857 GHz* at 5′, to anchor the dust spectrum.
- *The kSZ map*: the CMB temperature map of the companion paper (an internal linear combination, "hILC").

**2.3 Mask and random positions.** The stacking mask is the companion paper's: the ACT mask with a Galactic cut and
holes at point sources, extended sources and clusters (about 6′ radius; 88% of ACT DR5 clusters in the footprint). An
object is stacked only if no masked pixel lies inside the filter's outermost radius, which is why the wide apertures
keep only objects far from every hole. Random positions with the samples' footprint and redshift distribution, in two
disjoint sets that together are five times the data, are filtered and stacked exactly as the data; **every tSZ number
is the data stack minus the random stack** (the random-position stack is not zero, most clearly at 220 GHz).

**2.4 Lensing.** HSC Y3 galaxy-galaxy lensing of the same samples, ΔΣ in the same nine radial bins ("lensing v2.1" of
the companion work: no DESI completeness weights on either probe). About 9% of each sample overlaps HSC. It is used
here only to choose the mock samples (§3.7).

**2.5 Simulations.** FLAMINGO L1_m9 (fiducial), fgas−8σ and Jet fgas−4σ (1 Gpc boxes; the last two have gas fractions
calibrated 8σ and 4σ below the observed ones, the second with jet-mode feedback) and IllustrisTNG300-1, each with
projected maps of y, of τ and of total matter at the snapshot nearest each sample **[CITE: FLAMINGO, TNG]**.

---

## 3. Methods

**Notation.**

| Symbol | Meaning |
|---|---|
| $y$ | Compton parameter, $y=(\sigma_{\rm T}/m_ec^2)\int P_e\,dl$: the line-of-sight integral of electron pressure. The tSZ changes the CMB temperature by $\Delta T/T_{\rm CMB}=y\,f(\nu)$, negative below 217 GHz and zero there |
| $\tau$ | optical depth, $\tau=\sigma_{\rm T}\int n_e\,dl$: the line-of-sight integral of electron density. The kSZ changes the temperature by $\Delta T/T_{\rm CMB}=-\tau\,v_{\rm los}/c$ |
| $\Delta\Sigma(R)$ | lensing excess surface density: mean surface density inside $R$ minus its value at $R$ |
| $R_0$ | centre of a radial bin; nine bins with $R_0$ = 1.0, 1.625, 2.25, 2.875, …, 6.0′ (edges 0.74–6.34′) |
| $\langle\Delta y\rangle$, $\langle\Delta\tau\rangle$ | a y or τ map passed through a filter of §3.2 and stacked |
| $r_h$ | radius of the central hole: 1.96′ (primary) or 2.59′ (check), both at bin edges |
| outside the hole | the sum measured with the central-hole filter: the primary quantity of the paper |
| fraction kept | hole-filter sum divided by no-hole sum, same map and objects |
| inner part | no-hole sum minus hole-filter sum: what the hole removes. Used only to show the contamination (§4.2) |
| $k_BT_{\rm eff}$ | $m_ec^2\,\langle\Delta y\rangle/\langle\Delta\tau\rangle$: a gas-mass-weighted electron temperature |
| "sum" | always the sum over the six bins with $R_0\ge2.875′$ |

**3.1 Why the ratio is a temperature.** $P_e=n_ek_BT_e$, so $y/\tau=k_B\langle T_e\rangle_{n_e}/m_ec^2$ along any line of
sight, and the same holds for any linear filter applied to both maps. With one filter on one set of galaxies,
$k_BT_{\rm eff}$ needs no density profile and no assumption of hydrostatic equilibrium. Likewise the kSZ over the lensing
is a gas fraction (the companion paper), and the tSZ over the lensing a pressure per unit mass.

**3.2 The filters** (F1).

- **The v2 filter (`DSigma_lensing`)** is the lensing estimator applied to a map $f$. With $\bar f(<R)$ the mean inside
  $R$ and $f(R)$ the azimuthal mean at $R$,
  $$\Delta f(R)=\bar f(<R)-f(R),$$
  averaged over each lensing bin with the area weight $2\pi R\,dR$, on 0.25′ postage stamps around each galaxy. It is
  *compensated* (a constant map gives zero) and it weights everything inside the bin's inner edge equally, so **a source
  at the galaxy enters every bin**, falling roughly as $1/R^2$. This is the filter of the companion paper's kSZ and
  lensing. ("v2" distinguishes it from the companion work's first filter, which is not used here.)
- **The central-hole v2 filter (`DSigma_lensing_hole`)**, the primary filter here, replaces the mean inside $R$ by the
  mean over the annulus $r_h<r<R$:
  $$\Delta f_h(R)=\frac{\pi R^2\bar f(<R)-\pi r_h^2\bar f(<r_h)}{\pi(R^2-r_h^2)}-f(R),\qquad R>r_h .$$
  It is compensated, has exactly zero weight inside $r_h$, reduces to the v2 filter at $r_h=0$, and stacks the same
  objects. A point source at the galaxy, after the 1.6′ beam, leaks 4.0% of its no-hole response past the 1.96′ hole and
  0.3% past the 2.59′ one (9.5% and 1.2% at the bands' 1.88′ beam) `[S §3.4]`.
- **What the hole costs.** It removes whatever is within $r_h$, not only the contaminant: 1.96′ is 0.75 Mpc (physical)
  for LRG 1 and 0.49 Mpc for BGS (table of §2.1). In the simulations half of the stacked y of LRG 1 comes from hosts
  above $M_{500c}=10^{14.04}\,M_\odot$, whose $R_{500c}$ is 1.6′ `[S §3.4]`. So for LRG 1 the paper's statements are
  about gas beyond about $R_{500c}$ of the hosts that dominate y. The corresponding radius for BGS has not been worked
  out (§8). The simulations are passed through the same filter, so the comparison is like for like whatever the radius
  means physically.
- **Wide apertures: the CAP (`diskring`) and the central-hole CAP (`diskring_hole`).** The compensated aperture
  photometry filter at radius $R$ is the integral over the disc $r\le R$ minus that over the equal-area ring
  $R<r\le\sqrt2R$; the central-hole version integrates over $r_h<r\le R$ and rescales the ring to match. Used at
  $R$ = 5, 7, …, 15′ on the maps at native resolution, with no dust model. Only ratios (data over simulation) are
  compared between the 1–6′ filters and these apertures.

**3.3 The stacking estimator.** Each map is filtered around every object, giving one value per object and bin. The
stack is the unweighted mean over the objects kept by the mask (§2.3); the same is done at the random positions and
subtracted. Bins $R_0<2.875′$ are left out of every sum: both hole filters are defined only from there outwards, and
with the v2 filter the innermost bin is negative on the fiducial map in every sample (§4.2).

**3.4 Two routes to y.**
- *The y maps:* stack the NILC maps. Headline numbers use the fiducial map; the CIB-deprojected one is always given.
- *The three-band fit:* stack the 90, 150 and 220 GHz maps and fit, per bin or on the sums,
  $$d_b=a_b\,y+g_b(\beta,T_d)\,D\;\;[\,+\,r_b(\alpha)\,R\,+\,c\,],$$
  with $a_b$ the known tSZ response of band $b$, $g_b$ a modified blackbody of index β and temperature $T_d$ (dust or the
  cosmic infrared background, CIB), and optionally a radio power law of index α and a term $c$ common to the bands
  (CMB-like). The 220 GHz band, where the tSZ vanishes, is the lever on dust. It is used here as a check and to show
  where the dust is, not for headline numbers: with three bands the model has few or no degrees of freedom left.

**3.5 Optical depth and temperature.** The kSZ stack weights each object's filtered temperature by its reconstructed
velocity (the companion paper's estimator and conventions, unchanged: the catalogue's mean velocity is removed, and the
catalogues carry the companion paper's velocity zeroing), and
$$\tau=\frac{T_{\rm kSZ}}{r_V\,T_{\rm CMB}\,v_{\rm los}/c},$$
with $v_{\rm los}$ = 300 km/s the assumed rms velocity and $r_V$ = 0.65 (LRG) or 0.64 (BGS) the correlation of
reconstructed and true velocities. The kSZ estimator keeps only signal that correlates with the velocities, so dust
and radio emission do not bias τ. $k_BT_{\rm eff}$ is the ratio of the sums, compared with the same ratio of the
simulated sums; it scales linearly with $r_V$. **Rule for quantities with τ in the denominator:** they are quoted only
where that τ is above 1.5σ, and marked where it is below 3σ; quantities linear in τ are given for every sample.

**3.6 Errors.** Delete-one jackknife over 100 k-means sky patches (200 at 5–15′), the random positions assigned to the
data's patches. The tSZ and kSZ stacks share the patches, so covariances are joint across maps, filters and the two
probes; ratios (fractions kept, map over map, y over τ) are jackknifed as ratios. The Hartlap factor is applied to
every inverse. A bootstrap over objects underestimates the tSZ errors by up to 40% and is not used. Data over
simulation adds a 1,000-resample halo bootstrap of the simulated value in quadrature.

**3.7 The simulated side: how the mock galaxies are chosen.** The simulated y and τ maps are smoothed to the 1.6′ beam
and passed through the same filters on the same stamps; the total-matter map gives a simulated ΔΣ. The choice of mock
galaxies matters far more for the tSZ than it did for the companion paper's gas fraction, because y rises steeply with
host mass: the stacked y is set by the massive tail of the host-mass distribution, not by its mean (§5.1). The lensing
fixes roughly the mean. The samples:
- **The lensing-matched abundance-matching sample (`lensfit`), the reference of every table:** subhaloes ranked by
  stellar mass and taken down to the number density at which the simulated ΔΣ, through the same filter, fits the
  measured one over the six bins. One free parameter. (The number density used for the simulation curves of the
  companion paper is not fitted to anything and is not used here; it does not fit the lensing of LRG 1.)
- **Variants that change the host-mass distribution, each refitted to the lensing:** scatter in stellar mass (0.2 dex);
  a cap on host mass (2 × 10¹⁴ or 10¹⁴ $M_\odot/h$); centrals only; a published DESI LRG halo occupation distribution
  **[CITE: arXiv:2306.06314]** with one host-mass offset fitted to the lensing (LRG only).
- **The data's cluster mask:** mock galaxies near the simulated counterparts of the masked clusters are dropped, out to
  the reach of the filter in use (12.3′ at 1–6′, 27.2′ at 5–15′), so the comparison is like for like.
- **Lensing-consistent** means: fitted to the lensing, within Δχ² = 1 of the best fit among samples that differ in one
  ingredient, and with a simulated τ within 1σ of the data's. LRG 1 has five such samples per FLAMINGO run, `lensfit`
  among them. For BGS, `lensfit` fits the lensing but the capped and centrals-only samples fit it better by more than
  Δχ² = 1, so it is the reference but not in the consistent set. For LRG 2 and LRG 3 no sample passes the τ criterion
  and the lensing criteria alone are used; LRG 4 has no sample that fits the lensing.

**The spread over the allowed samples is quoted as the systematic of each comparison.** No prior on the satellite
content of the mock samples is imposed and no posterior over mock samples is attempted (decision of 2026-12-14).

![F1](tsz_paper_outline_figs/fig1_filters.png)

**F1.** Radial weights of the filters. Left: the v2 filter and the central-hole v2 filter for the bins at
$R_0$ = 2.875′ (solid) and 6′ (dashed); grey: the two lensing bins. The v2 filter weights everything inside the bin
equally, the hole filter nothing inside 1.96′. Right: the CAP and the central-hole CAP at $R$ = 5′. Dotted: the 1.6′ beam,
scaled. `[F]`

---

## 4. Results: the measurement

![F2](tsz_paper_outline_figs/fig2_profiles.png)

**F2.** $\langle\Delta y\rangle$ against $R_0$ for the five samples, with the central-hole v2 filter at 1.96′ (strong
line), at 2.59′ and the v2 filter, on the fiducial (top) and CIB-deprojected (bottom) y maps; jackknife errors; the
summed bins shaded. On the fiducial map the innermost v2-filter bin is negative in every sample; the hole filters
start at the first bin outside their hole. `[HC]`, `[F]`

**4.1 Detection.** The tSZ is detected in all five samples with both filters `[HC]`:

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Detection outside the 1.96′ hole, fiducial map | 12.4σ | 12.2σ | 8.3σ | 6.7σ | 11.6σ |
| the same, CIB-deprojected map | 10.1σ | 10.7σ | 6.6σ | 5.8σ | 8.8σ |
| Detection with the v2 filter, fiducial map | 14.0σ | 14.3σ | 11.0σ | 7.5σ | 7.0σ |

- **It behaves as tSZ.** Across stellar-mass thirds of LRG 1 the v2-filter y is 0.32, 0.47 and 2.2 times the full
  sample's, while the 220 GHz signal stays at 1.1, 0.9 and 1.0 `[S §4.2]`.
- **For BGS the hole raises the significance** (7.0σ → 11.6σ): the centre adds noise and a negative term (§4.2).

![F3](tsz_paper_outline_figs/fig3_fraction_kept.png)

**F3.** What the 1.96′ hole removes: the fraction kept of y (left; fiducial filled, CIB-deprojected open; bars: the
range over the mock samples of each simulation), of the 220 GHz signal (middle; data only) and of τ (right; drawn where
the v2-filter τ is above 1.5σ, open below 3σ). `[HC]`, `[F]`

**4.2 Why the centre is masked.** Four observations, each on the data alone:

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Fraction of the 220 GHz signal kept by the hole | 0.29 ± 0.05 | 0.32 ± 0.05 | 0.18 ± 0.09 | 0.09 ± 0.18 | 0.01 ± 0.08 |
| Fraction of y kept, fiducial map | 0.669 ± 0.019 | 0.635 ± 0.018 | 0.581 ± 0.031 | 0.623 ± 0.031 | 1.296 ± 0.086 |
| Fraction of y kept, CIB-deprojected map | 0.548 ± 0.024 | 0.521 ± 0.022 | 0.438 ± 0.037 | 0.507 ± 0.037 | 0.947 ± 0.050 |
| Inner part of y, fiducial map (10⁻⁸) | 4.79 ± 0.41 | 4.76 ± 0.36 | 4.46 ± 0.42 | 4.64 ± 0.67 | −1.21 ± 0.20 |
| Inner part of y, CIB-deprojected map (10⁻⁸) | 7.03 ± 0.43 | 6.69 ± 0.40 | 6.44 ± 0.44 | 6.73 ± 0.68 | +0.23 ± 0.23 |
| Fraction of τ kept | 0.50 ± 0.10 | τ < 1.5σ | 0.52 ± 0.10 | τ < 1.5σ | 0.64 ± 0.04 |
| Inner part of τ, detection | 6.0σ | 4.4σ | 4.8σ | 2.7σ | 5.1σ |

`[HC]` (`retained_data.csv`), `[TJ]`.

- **The dust is at the centre.** The hole removes 68–91% of the 220 GHz signal in the LRG samples and all of it in BGS.
- **In BGS the central y is negative** (5.9σ on the fiducial map), which no tSZ signal can be; on the CIB-deprojected
  map it is consistent with zero. The innermost v2-filter bin is negative on the fiducial map in every sample, and the two innermost in LRG 1, LRG 2 and
  BGS (corrected 2026-12-17: in LRG 3 and LRG 4 the second bin is not negative; `[F]`).
- **The central y depends on the map.** The inner part is 41–47% larger on the CIB-deprojected map than on the fiducial
  one in the LRG samples (table). In a three-band fit it changes by a factor of about 2.8 over the range of dust index
  `[FB]`, `docs/tsz_paper_gaps.md` §3.2.
- **The simulations cannot be compared there.** The data keep a larger fraction of their y outside the hole than any
  simulated sample (LRG 1: 0.669 ± 0.019 against 0.28–0.52), as a centre suppressed by emission would. The central
  values are given in Appendix C and are not interpreted.
- **The kSZ is not affected.** τ from inside the hole is detected at 4.4–6.0σ in LRG 1–3 and 5.1σ in BGS, more precisely
  than either sum because the two filters share most of their noise. It is a statement about gas mass inside the hole
  and stands on its own; no temperature is formed from it, because the y it would be divided by is the contaminated one.

**4.3 Outside the hole.**

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Summed y outside the 1.96′ hole, fiducial (10⁻⁸) | 9.69 ± 0.78 | 8.28 ± 0.68 | 6.19 ± 0.75 | 7.69 ± 1.15 | 5.29 ± 0.46 |
| the same, CIB-deprojected (10⁻⁸) | 8.51 ± 0.84 | 7.27 ± 0.68 | 5.01 ± 0.76 | 6.93 ± 1.19 | 4.04 ± 0.46 |
| CIB-deprojected over fiducial y | 0.879 ± 0.024 | 0.878 ± 0.021 | 0.810 ± 0.040 | 0.901 ± 0.039 | 0.763 ± 0.030 |
| Summed τ outside the hole (10⁻⁵) | 8.1 ± 4.4 | −0.4 ± 3.3 | 6.9 ± 3.9 | 5.4 ± 5.9 | 6.5 ± 2.0 |
| τ detection outside the hole | 1.9σ | −0.1σ | 1.8σ | 0.9σ | 3.3σ |
| $k_BT_{\rm eff}$ outside the hole, fiducial (keV) | 0.61 ± 0.33 | τ < 1.5σ | 0.46 ± 0.27 | τ < 1.5σ | 0.41 ± 0.14 |
| the same, CIB-deprojected (keV) | 0.54 ± 0.29 | τ < 1.5σ | 0.37 ± 0.22 | τ < 1.5σ | 0.32 ± 0.11 |
| For reference, v2 filter: summed y, fiducial (10⁻⁸) | 14.5 ± 1.0 | 13.0 ± 0.9 | 10.6 ± 1.0 | 12.3 ± 1.6 | 4.1 ± 0.6 |
| For reference, v2 filter: τ detection | 2.9σ | 1.1σ | 2.6σ | 1.4σ | 3.9σ |
| For reference, v2 filter: $k_BT_{\rm eff}$ (keV) | 0.46 ± 0.16 | τ < 1.5σ | 0.41 ± 0.16 | τ < 1.5σ | 0.21 ± 0.07 |

`[HC]`, `[TJ]`. The map-ratio row was computed for this outline (2026-12-17) from the stored jackknife samples
(`[HC]` `joint_jk/`), with paired errors; with the v2 filter the same ratio is 1.04–1.11, so the two maps change order
once the centre is removed (§6.2).

![F6](tsz_paper_outline_figs/fig6_temperature.png)

**F6.** $k_BT_{\rm eff}$ from the ratio of sums. Left: outside the 1.96′ hole, on the fiducial (circles) and
CIB-deprojected (squares) maps; right, for reference: the v2 filter. Joint-jackknife errors; drawn where that τ is above
1.5σ, open where it is below 3σ. Against the same ratio in the simulations: the lensing-matched abundance-matching sample of FLAMINGO L1_m9 (line)
and the range over the mock samples of three FLAMINGO runs (band: lensing-consistent, or fitted to the lensing where
none is lensing-consistent). `[TJ]`, `[HC]`, `[F]`

- **The temperature is limited by τ.** y and τ are nearly uncorrelated (|ρ| ≤ 0.23), so the error of the ratio is that
  of τ: 53% for LRG 1 outside the hole, 33% for BGS. LRG 2 and LRG 4 have no usable value `[TJ]`.
- **BGS has the best-measured gas outside the hole** (τ at 3.3σ), which is why it is a lead sample with LRG 1.
- **LRG 2's kSZ outside the hole is consistent with zero** (−0.1σ), while its inner part is detected at 4.4σ. This is
  unexplained and is listed as work (§8).
- **The 2.59′ hole gives the same temperatures within errors** (LRG 1: 0.61 ± 0.45 keV; BGS: 0.39 ± 0.14 keV) `[TJ]`.

**4.4 Wide apertures.** At 5–15′, LRG 1 and BGS are detected (5.4σ, 5.9σ); LRG 2–4 are below 3σ on the fiducial map. The
CAP sums are 3.64 ± 0.68, 1.38 ± 0.54, 1.69 ± 0.63, 0.55 ± 0.93 and 2.02 ± 0.34 × 10⁻¹² sr (LRG 1–4, BGS). No τ is
detected there `[WH]`.

---

## 5. Results: comparison with simulations

Data over simulation outside the 1.96′ hole. The reference is the lensing-matched abundance-matching sample (`lensfit`)
of FLAMINGO L1_m9; ranges are over the mock samples the lensing allows, in three FLAMINGO runs:

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Status of the reference sample | lensing-consistent | fits the lensing; fails the stricter rule; no τ test | fits the lensing; τ low | does not fit the lensing | fits the lensing; other samples fit better |
| y outside the hole, fiducial | 0.54 ± 0.04 | 0.61 ± 0.05 | 0.54 ± 0.07 | 0.79 ± 0.12 | 0.31 ± 0.03 |
| the same, CIB-deprojected | 0.48 ± 0.05 | 0.54 ± 0.05 | 0.44 ± 0.07 | 0.71 ± 0.12 | 0.24 ± 0.03 |
| **y outside the hole, range over mock samples** | **0.54–0.95** | 0.50–1.08 | 0.47–0.66 | no calibrated sample | **0.37–1.16** |
| τ outside the hole | 0.82 ± 0.44 | −0.04 ± 0.33 | 0.69 ± 0.39 | 0.60 ± 0.66 | 0.87 ± 0.27 |
| the same, range over mock samples | 0.81–1.07 | – | 0.66–0.71 | – | 0.96–1.50 |
| $T_{\rm eff}$ outside the hole | 0.66 ± 0.35 | – | 0.78 ± 0.46 | – | 0.35 ± 0.12 |
| the same, range over mock samples | 0.57–0.97 | – | 0.71–0.95 | – | 0.31–0.84 |
| Simulated $k_BT_{\rm eff}$ outside the hole: reference; range (keV) | 0.92; 0.63–1.07 | 0.70; 0.42–0.94 | 0.59; 0.48–0.65 | 0.56 | 1.17; 0.49–1.36 |
| y with the 2.59′ hole, fiducial | 0.53 ± 0.06 | 0.70 ± 0.08 | 0.55 ± 0.10 | 0.98 ± 0.18 | 0.31 ± 0.03 |
| y at 5–15′, CAP → central-hole CAP | 0.91 ± 0.17 → 1.13 ± 0.24 | 0.42 ± 0.16 → 0.46 ± 0.23 | 0.50 ± 0.19 → 0.63 ± 0.28 | 0.17 ± 0.29 → 0.06 ± 0.41 | 0.74 ± 0.13 → 0.90 ± 0.16 |

`[HC]` (`headline_variants.csv`, `sims.csv`), `[TJ]`, `[WH]`, `[F]`. The LRG 1 and BGS ranges are over the
lensing-consistent samples of three FLAMINGO runs (fifteen and nine samples). LRG 2 and LRG 3 have no lensing-consistent
sample (no τ test), so their ranges are over every sample fitted to the lensing in the three runs, the HOD ones
included. LRG 4 has no sample that fits the lensing; its uncalibrated samples span 0.67–1.18. The ranges are of central
values. The temperature rows and their ranges were computed for this outline from `[TJ]` and `sims.csv` (ratios of
sums on both sides). The 5–15′ row uses each sample's like-for-like mock with the wide cluster mask (a host-capped one
for LRG 2 and BGS).

![F4](tsz_paper_outline_figs/fig4_data_over_sim.png)

**F4.** Data over FLAMINGO L1_m9 (the lensing-matched abundance-matching sample) outside the 1.96′ hole. Left: y on the
fiducial (filled) and CIB-deprojected (open) maps. Right: τ (open if below 3σ). Light grey: the same with the v2
filter, for reference. Bands (y: fiducial map): the range over the lensing-consistent mock samples of three FLAMINGO
runs (solid), or over all samples fitted to the lensing where none is lensing-consistent (hatched); no τ band where the
data's τ is below 1.5σ. For BGS the reference sample lies outside its band, because it is not among the BGS
lensing-consistent samples (§3.7). `[HC]`, `[F]`

**5.1 The Compton-y outside the hole, and why the mock sample decides it.**
- **Against the reference sample, y is low in every sample:** 0.54 ± 0.04 for LRG 1, 0.31 ± 0.03 for BGS. For LRG 1 the
  ratio is flat with radius over the six bins `[S §5.3]`.
- **But the ratio depends on the mock sample: 0.54–0.95 for LRG 1 and 0.37–1.16 for BGS.** In the simulations y comes
  from hosts about four times more massive than τ and ΔΣ do. Satellites of hosts above 10¹⁴ $M_\odot$ are 2.8% of the
  LRG 1 reference sample and carry 47% of its y but 18% of its ΔΣ `[S §5.4]`. Mock samples with indistinguishable
  lensing therefore differ by a factor of about 1.8 in y for LRG 1 and about 3 for BGS.
- **The lensing cannot narrow it.** Across mock samples that fit the LRG 1 lensing, the fraction of galaxies in hosts
  above 10^13.5 $M_\odot$ is the same to 5%, while the fraction above 10^14.3 $M_\odot$ varies by a factor of up to 46
  (`docs/tsz_paper_gaps.md` §4.1, exploratory). In six stellar-mass bins no mock sample fits the LRG 1 lensing bin by
  bin `[S §5.4]`.
- **Consequence.** The paper quotes the range and does not claim a y deficit outside the hole. For LRG 2 a
  lensing-allowed sample reaches 1.

**5.2 Optical depth and temperature outside the hole.**
- **τ is consistent with the simulations where it is measured:** 0.82 ± 0.44 (LRG 1), 0.69 ± 0.39 (LRG 3) and
  0.87 ± 0.27 (BGS) of the reference sample. Unlike y, the simulated τ barely depends on the mock sample for LRG 1
  (0.81–1.07).
- **Temperature.** LRG 1: 0.61 ± 0.33 keV against 0.92 keV for the reference sample and 0.63–1.07 keV over the allowed
  samples; consistent with all of them. LRG 3: 0.46 ± 0.27 keV against 0.48–0.65 keV. BGS: 0.41 ± 0.14 keV against
  1.17 keV for the reference sample (0.35 ± 0.12 of it) but 0.49–1.36 keV over the allowed samples, the coldest of
  with which it is consistent (0.41 ± 0.14 against 0.49). In all three samples the central value lies just below the
  coldest allowed sample. The simulated temperature inherits the full mock dependence of y, so the temperature is no more
  robust to the mock sample than y is.
- **Consequence.** No temperature deficit is claimed. The measurement is what the paper offers; BGS is where a better τ
  or a narrower mock range would first show a difference.

![F5](tsz_paper_outline_figs/fig5_scale.png)

**F5.** Data over simulation in y against radius, fiducial map: the 1–6′ bins (filled) and the 5–15′ apertures (open),
with and without the central hole, each against FLAMINGO L1_m9 with the cluster mask matched to that reach. The
reference is the lensing-matched abundance-matching sample, or the host-capped one for LRG 2 and BGS. `[HC]`, `[WH]`,
`[F]`

**5.3 Wide apertures.**
- **LRG 1 reaches the simulations by 10–15′:** 0.88–1.18 (CAP) and 1.02–1.43 (central-hole CAP) over lensing-consistent
  samples, errors about 0.2; the ratio rises from 0.50 ± 0.13 at 5′ to 1.14 ± 0.30 at 15′ (2.0σ). BGS is at 0.74–0.99
  `[WH]`.
- **It is not the object selection.** The 16.5% of objects kept at these apertures give the full sample's ratio at 1–6′
  `[S §5.6]`.
- **Not for the other samples.** LRG 2 stays at 0.40–0.52; LRG 3 depends on the y map (0.50 fiducial, 0.82
  CIB-deprojected); LRG 4 is not detected.
- **Caveats.** No τ at these apertures; the two y maps differ by 4–5σ there in the LRG bins (§6.2); the mock samples
  model only the cluster holes of the mask.

**5.4 The v2 filter, for reference.** Without the hole the y is 0.30–0.45 of the reference sample over three FLAMINGO
runs in LRG 1–3 `[S §5.1]`. That number includes the contaminated centre in every bin and is given only so that the
result can be set beside earlier small-scale measurements; the paper does not interpret it.

---

## 6. Validation and systematics

![F9](tsz_paper_outline_figs/fig9_validation.png)

**F9.** Each check as a factor on data over simulation in y (on τ for the kSZ row), against the factor that would bring
the y outside the 1.96′ hole up to the reference sample (grey; LRG 1–3). Rows marked "(v2 filter)" were measured with
the v2 filter only. The radio row is the change of y under the 2.1′ cut, which also changes the sample (§6.4), and is
not a correction. `[F]`

**6.1 The measurement chain.**
- **Pipeline amplitude.** 961 ACT DR5 clusters through the same driver and the v2 filter, against the Arnaud et al.
  pressure profile at the catalogue masses through the same beam and filter: 0.994 ± 0.006 over the six bins `[S §5.2]`.
  The summary records no such test with the hole filter (§8).
- **The simulated y maps** reproduce their own halo catalogue to 4–6% above 10¹⁴ $M_\odot$ `[S §5.2]`.
- **The kSZ estimator** run on the simulations as on the data (velocities reconstructed from the mock galaxies) returns
  1.02–1.13 of the true τ `[S §5.2]`.
- **Independent recomputation.** Code written from the documentation alone reproduces the LRG 1 and LRG 3 sums with and
  without the hole, the fractions kept and τ to parts in a million, and the errors to the scatter between patchings,
  about 10% `[REP]`.

**6.2 The choice of y map.** This is the largest systematic of the measurement itself.
- **Outside the hole the CIB-deprojected map gives 10–24% less y than the fiducial one** (table of §4.3: 0.88, 0.88,
  0.81, 0.90 and 0.76, at 2.5–7.9σ). With the v2 filter it gives 4–11% *more*. The extra y of the CIB-deprojected map is
  therefore at the centre, and outside the hole the two maps differ in the other direction. Which is closer to the
  truth is not known; the difference does not scale with the 220 GHz signal (`docs/tsz_paper_gaps.md` §3.4).
- **The headline is on the fiducial map** (decision of 2026-12-17): the result of a deprojected map depends on the
  spectrum assumed. Both maps are carried through every table.
- **At 5–15′** the CIB-deprojected map gives more y than the fiducial one by 4–5σ in the LRG bins, at galaxy positions
  and not at random positions, from 7′ outwards `[S §4.6]`.

**6.3 Dust outside the hole.**
- **Little of the 220 GHz signal is left:** 0.36 ± 0.10 μK of 1.25 ± 0.13 μK for LRG 1, and 0.005 ± 0.049 μK for BGS
  `[HC]`.
- **The three-band fit agrees with the maps but constrains little.** Outside the hole it does not constrain the dust
  index; over the whole range of index the LRG 1 y moves between 0.90 and 1.29 times its value for the dust spectrum
  fitted with Planck (`docs/tsz_paper_gaps.md` §3.4, exploratory; `[FB]`).
- **No tested change of dust treatment moved the LRG y by more than about 20% with the v2 filter** (maps that deproject
  the CIB and its first moment; a Planck-anchored spectrum; a split by dust proxies) `[S §5.5]`. These were not all
  repeated with the hole filter.
- **Not excluded:** emission as extended as the halo (satellites, neighbours, clustered CIB beyond the hole), which the
  hole does not remove and one dust band at arcminute resolution cannot separate from the tSZ.

**6.4 Radio.**

![F8](tsz_paper_outline_figs/fig8_radio_clean.png)

**F8.** Change of y when galaxies with an NVSS source within 1′ (circles) or 2.1′ (squares) are removed, as a fraction of
the full-sample y on the fiducial map, with the random positions under the same cut. Open triangles: the 2.1′ cut with
uncut random positions. Left: the central-hole v2 filter (1.96′); right: the v2 filter. `[R21]`, `[F]`

- **Removing radio-matched galaxies lowers y outside the hole.** With the 2.1′ cut (19.5–21.1% of the galaxies;
  17.5–17.7% of random positions): −22% (4.5σ) for LRG 1, −11%, −16%, −9% for LRG 2–4 and −18% (4.9σ) for BGS `[R21]`.
- **The random positions must carry the same cut.** With uncut randoms the same selection would appear to *raise* the
  v2-filter y by 5–16σ in every sample, because the cut changes the random-position stack (19–24σ) `[R21]`. This bears on
  comparisons with radio-cleaned results in the literature **[CITE: arXiv:2609.08939; their treatment of random positions
  to be checked]**.
- **Not understood.** The excess of matched galaxies over chance is about 3.4% of LRG 1 at 1′ and 3.6% at 2.1′, so the
  wider cut removes almost only chance alignments, yet the y falls further (−13% → −22%). The step has no error yet and
  the result is a small difference of two large shifts (data and randoms). It needs a check before it is quoted (§8).
- **The three bands do not exclude a radio contribution outside the hole:** with a radio term at its 2σ limit the LRG 1
  and LRG 3 values reach the simulation `[FB]`.
- **The headline uses the full sample;** the radio-clean values are tabulated. There is no radio-clean sample in the
  simulations.

**6.5 The mock sample.** The spread of §5.1, the largest systematic of the comparison. The data's cluster mask changes
the simulated y by 3–12% once the sample is refitted to the lensing `[S §5.4]`.

**6.6 Conventions of the kSZ.** The companion paper's conventions are used unchanged, so that τ is the submitted
measurement. Two dependences are quoted as systematics: removing the stacked objects' own mean velocity instead of the
catalogue's changes the v2-filter τ by about 2% (LRG 1, LRG 3) `[REP]`; zeroing the BGS velocities per Galactic cap and
redshift slice instead of once over the catalogue raises its v2-filter kSZ by 10.2 ± 2.8% `[S §5.7]` (not computed with
the hole filter). $T_{\rm eff}$ scales with $r_V$, which the simulations bracket at 0.60–0.71.

**6.7 The hole radius.** With the 2.59′ hole the ratios to the simulation and the temperatures agree with the 1.96′ ones
within errors for LRG 1, LRG 3 and BGS (tables of §4.3 and §5). A point source at the galaxy leaks 4.0% past the 1.96′
hole and 0.3% past the 2.59′ one.

---

## 7. Discussion

**What is established.**
- A tSZ detection outside 1.96′ in five samples through the kSZ and lensing filter.
- Direct evidence that the y maps are contaminated inside that radius: the 220 GHz signal is confined there, the BGS
  central y is negative, and the central y depends on the map.
- y, τ and their ratio outside the hole for LRG 1, LRG 3 and BGS, on the same objects.
- Agreement with the simulations at 5–15′ for LRG 1 and BGS.

**What is not.**
- A y deficit outside the hole: 0.54–0.95 for LRG 1 and 0.37–1.16 for BGS over mock samples the lensing allows.
- A temperature deficit: the three measured temperatures lie just below the coldest allowed mock sample, each consistent with it within its uncertainty
  (0.61 against 0.63–1.07 keV, 0.46 against 0.48–0.65 keV, 0.41 against 0.49–1.36 keV; corrected 2026-12-17 from "lies
  within the range").
- Anything about the pressure or temperature inside the hole.
- Which y map is right outside the hole (they differ by 10–24%).

**What the result says about earlier small-scale deficits.** The deficits reported at small radii **[CITE:
arXiv:2502.08850, 2608.00164]** are measured where this work finds the contamination, and with the v2 filter this work
reproduces a deficit of the same size (0.30–0.45). Once the centre is masked on both sides, what remains is not
distinguishable from the freedom in the mock galaxy sample. The paper can say that the small-scale deficit is not
established by these data; it cannot say that it is absent.

**Against the literature.** The radio result set beside **[CITE: arXiv:2609.08939]**; the agreement at large scales set
beside the CMASS result **[CITE: arXiv:2009.05558]**, which found the simulations too *low* at large radii.

**What would decide it.** A second dust band at arcminute resolution (Simons Observatory, 280 GHz), which would allow
the centre to be used; a lower-noise τ, which limits every temperature; a constraint on the massive-host tail of the
samples, which is what would narrow 0.54–0.95.

---

## 8. Decisions and work

**Decided by the author, 2026-12-17:**
1. The central hole is there because the y maps are not trustworthy at the centre; the measurement outside the hole is
   the result, and no claim is made about the gas inside.
2. The fiducial y map carries the headline; the CIB-deprojected map is given beside it.
3. LRG 1 and BGS are the lead samples; all five are reported.
4. The kSZ keeps the companion paper's conventions (submitted); their effect is quoted as a systematic.
5. The BGS lensing in stellar-mass bins is not rerun; BGS is left out of the stellar-mass argument.
6. The cluster-membership fraction from an external catalogue is not pursued (leaning against).
7. The reference mock sample is the lensing-matched abundance-matching sample for every sample, BGS included.

Decided 2026-12-14: the mock-sample uncertainty is the spread over lensing-allowed samples; no prior from published HODs.

**Still open (the author's):**
1. Whether the abstract states the y-map difference outside the hole as a systematic of the headline, as drafted.
2. Whether the foreground bound on the centre (Appendix C) stays in the paper at all.

**Work, in order:**
1. Read every **[CITE]** against its paper, and how arXiv:2609.08939 treats random positions under its radio cut.
2. The checks that were made with the v2 filter only, repeated with the hole filter: the cluster known answer, the BGS
   velocity zeroing, the family of y maps.
3. The radio step from 1′ to 2.1′ (§6.4): its error, and whether chance alignments at galaxies and at random positions
   are statistically the same.
4. Why the LRG 2 kSZ outside the hole is consistent with zero.
5. What 1.96′ corresponds to for the hosts that dominate the BGS signal.
6. The temperature rows of §5 with full errors on the mock ranges; they are central values here.
7. A radio-clean sample in the simulations, or a sentence saying there is none.
8. Paper figures in final form; F1–F9 are drawn for this outline.
9. The outputs are on scratch (oldest from 2026-11-09): copy what the paper needs to permanent storage.

---

## Appendix A: where everything is

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI` (scratch).

| Key | File |
|---|---|
| `[S §x]` | `docs/tsz_project_summary.md`, section x (this checkout): the full account, with each number's table. Its abstract and discussion still carry the earlier framing of the central component |
| `[F]` | `desi/figures/2026-12/12-17/tsz_paper_outline/paper_outline_figures.txt` (git-ignored; rerun `desi/spec_Y3/tsz_paper_outline_figures.py` on `tsz` to regenerate) |
| `[HC]` | `$TSZ/hole/compare/`: `data_sums.csv`, `data_profiles.csv`, `data_tau.csv`, `retained_data.csv`, `retained_data_vs_sims.csv`, `headline.csv`, `headline_variants.csv`, `sims.csv`, `ratio_sums.csv`, `ratio_bins.csv`, and the jackknife samples in `joint_jk/` |
| `[WH]` | `$TSZ/wide_hole/compare_widemask/`: the 5–15′ sums and ratios |
| `[TJ]` | `$TSZ/hole/teff_joint/teff_{sums,fits,diff}_r2.csv`: temperatures with the joint jackknife |
| `[FB]` | `$TSZ/foreground_bound_r2/key_table.csv` (rows with route `sum`) and `README.md` |
| `[R21]` | `$TSZ/radio21/compare/{differences,sums,sample_stats}.csv` |
| `[REP]` | `$TSZ/reproduction/2026-12-14/reproduction.md`: the independent recomputation |
| code | branch `tsz` of this repository (`/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz`), `docs/STATUS.md` first; simulations: SimulationStacker branch `tsz` |
| decisions | `docs/tsz_decisions.md` on `tsz` |

---

## Appendix B: vocabulary and code names

- **Samples.** LRG 1–4 = `DESIY3_LRG_z1`…`z4`; BGS = `DESIY3_BGS`. In the simulations: `LRG_z1`, `LRG_z2`, `LRG_z34` (one
  snapshot for LRG 3 and 4), `BGS`.
- **Filters.** The v2 filter = `DSigma_lensing`; the central-hole v2 filter = `DSigma_lensing_hole1.96`, `…_hole2.59`;
  the CAP = `diskring`; the central-hole CAP = `diskring_hole1.96`, `…2.59`. The v1 filter (`DSigma`) is the companion
  work's earlier filter and is not used.
- **Maps.** Fiducial y = `nilc-fid`; CIB-deprojected y = `nilc-cib_b1.6_T24.0`; the bands = `f090`, `f150`, `f220`
  (tapered ACT+Planck night coadds); `hILC` = the kSZ temperature map.
- **Mock samples.** `lensfit` = the lensing-matched abundance-matching sample, the reference; `scatter0.2`; `cap2e14`,
  `cap1e14` (host caps); `centrals`; `hod`, `hod_fit` (the published HOD, and with a mass offset fitted to the lensing);
  `mask_*` (with the data's cluster mask at 12.3′); `widemask_*` (at 27.2′); `paper` = the companion paper's number
  density, not fitted to the lensing and not used. `lensing_consistent` = the rule of §3.7.
- **Random sets.** `random-s1`, `random-s2`; pooled as `random-s1+s2`.
- **Lensing v2.1.** The lensing measurement without DESI completeness weights, matching the unweighted kSZ.
- **Quantities.** Outside the hole; fraction kept; inner part; "sum" = over $R_0\ge2.875′$ (`outer6` in the files).

---

## Appendix C: the centre, for the record

Supporting material only. Nothing here is a claim of the paper: the central y is the contaminated quantity (§4.2).

**The inner part against the simulations** (FLAMINGO L1_m9, reference sample, fiducial map) `[HC]`, `[TJ]`:

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Inner y over the simulation | 0.23 ± 0.02 | 0.21 ± 0.02 | 0.18 ± 0.02 | 0.24 ± 0.04 | −0.10 ± 0.02 |
| Inner τ over the simulation | 0.87 ± 0.14 | 0.43 ± 0.10 | 0.45 ± 0.10 | 0.41 ± 0.15 | 0.74 ± 0.15 |

The inner τ of LRG 2 and LRG 4 over the simulation was computed for the previous outline and is not in the summary. The
inner τ is not exposed to dust or radio emission; the inner y is. For LRG 2–4 no mock sample reproduces the data's τ.

![F7](tsz_paper_outline_figs/fig7_foreground_bound.png)

**F7.** y over the simulation (FLAMINGO L1_m9, reference sample) for the inner part (left) and outside the hole (right)
under each foreground model of the three bands. Coloured markers: models with degrees of freedom left. Grey stars: radio
amplitude free, as many amplitudes as bands, a grid maximum and not a bound. Open coloured markers (BGS, inner part): the
dust fit is not usable. `[FB]`, `[F]`

**How far a modelled foreground can raise the inner y** (three-band fits on the six-bin sums, 3 × 3 covariance blocks)
`[FB]`:

| Inner y over the simulation | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| tSZ + dust, spectrum fitted with Planck | 0.30 ± 0.03 | 0.32 ± 0.03 | 0.26 ± 0.02 | 0.29 ± 0.05 | 0.05 ± 0.03 |
| tSZ + dust, any index in 0–3.5 | 0.71 | 0.56 | 0.47 | 0.65 | 0.36 |
| + radio at its 2σ limit (index −0.7 / 0) | 0.78 / 0.81 | 0.88 / 0.98 | 0.72 / 0.80 | 0.98 / 1.10 | 0.96 / 1.34 |
| radio amplitude free | no limit | no limit | no limit | no limit | no limit |

The bound assumes one modified blackbody for the dust of these galaxies and is lost once the radio amplitude is free.
It shows how model-dependent the centre is, not that the centre is understood. The bands are at a 1.88′ beam and the
simulations at 1.6′; the difference is stated, not corrected.
