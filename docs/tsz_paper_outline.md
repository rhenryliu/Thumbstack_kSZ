# The thermal SZ of DESI galaxies with the kSZ and lensing filter: paper outline

*Draft outline, 2026-12-15, written for R. H. Liu to read before drafting, and meant to be readable by someone who does
not know the project. Not a record and not a decision. **Every number is provisional**: all of it comes from one
pipeline, most of it from delegated sessions. Numbers are quoted from the files named in square brackets (key in
Appendix A); `[S §x]` is a section of `docs/tsz_project_summary.md` ("the summary"), which traces each number to its
table. Anything marked **[CITE: …]** is a reference recorded by arXiv identifier and not yet checked against the paper.
Passages marked **[interpretation, mine]** were written by Claude for this outline and are not in any project document.
Project vocabulary (filter names, mock-sample names) is explained where it first appears and collected in Appendix B.
The open choices are in §8.*

Figures F1–F9 are made by `desi/spec_Y3/tsz_paper_outline_figures.py` on branch `tsz` (plotting only, from stored
tables), which checks each against a number quoted here and writes the plotted values to `[F]`.

---

## The argument in seven steps

1. **Three probes of the same galaxies.** Galaxy-galaxy lensing measures the total mass around galaxies, the kinematic
   Sunyaev-Zel'dovich effect (kSZ) the mass of ionised gas, and the thermal SZ effect (tSZ) the gas pressure. Pressure
   over gas mass is a temperature.
2. **One filter for all three.** We measure the tSZ of DESI galaxies with exactly the galaxies, mask and filter of an
   existing kSZ and lensing measurement, so the three can be divided without a model of the gas profile (§3).
3. **The tSZ is detected in five samples** (7–14σ), and is well below what hydrodynamical simulations predict for mock
   galaxies that reproduce the lensing: 0.30–0.45 of the simulated Compton-y in the three lower-redshift LRG samples (§4,
   §5.1).
4. **A filter with a central hole locates part of the deficit.** Removing the central 1.96′, about the radius $R_{500c}$ of
   the haloes that dominate the signal, shows that the part of y coming from inside it is at about a fifth of the
   simulated one in every LRG sample. The kSZ from inside the hole is detected at 4–6σ in the three lower-redshift LRG
   samples: the gas mass there is at 0.87 ± 0.14 of the simulated one in the lowest bin and at about 0.4 in the others,
   and in every LRG sample the temperature of that gas, y over τ, is 0.3–0.6 of the simulated one. Gas is detected
   inside the haloes, and it is colder than simulated (§5.2).
5. **Two things could fake that, and each is bounded.** A foreground at the galaxy (dust, radio) and the choice of mock
   galaxies. Dust of any spectral index cannot close the gap; radio emission can only if its amplitude is left entirely
   free; for the lowest LRG bin no mock sample allowed by the lensing brings the central y above 0.41 of the simulation
   (§5.2, §6.2, §6.3).
6. **Outside the hole the answer depends on the mock galaxies.** The lowest LRG bin is at 0.54–0.95 of the simulations over mock
   samples the lensing cannot tell apart, because y is dominated by rare massive hosts that lensing barely constrains.
   The paper quotes that spread as its systematic (§5.3).
7. **At 5–15′ the deficit is gone** for the two samples detected there (§5.4). The picture is a pressure deficit confined
   to the halo interior.

---

## Abstract (draft)

We measure the thermal Sunyaev-Zel'dovich (tSZ) effect of DESI spectroscopic luminous red galaxies (LRG; four redshift
bins over 0.4 < z < 1.1) and Bright Galaxy Survey galaxies (BGS) by stacking ACT DR6 Compton-y maps with the galaxies,
mask and lensing-matched filter of the kinematic SZ (kSZ) and galaxy-galaxy lensing measurements of the same samples.
The tSZ is detected at 7.0–14.3σ per sample. Against FLAMINGO mock samples that reproduce the lensing, the Compton-y at
2.9–6′ is 0.30–0.45 of the simulated one in the three lower LRG bins, while the kSZ optical depth of the lowest bin
agrees. A version of the filter with a central hole of 1.96′, about $R_{500c}$ of the hosts that dominate the signal,
locates part of the deficit: for the lowest LRG bin the signal the hole removes is at 0.23 ± 0.02 of the simulation in y
and 0.87 ± 0.14 in optical depth, and stays at or below 0.41 for every mock sample the lensing allows. Fitting the 90,
150 and 220 GHz stacks, dust of any spectral index leaves that central y at or below 0.71 of the simulation; the bound
holds with radio emission at its 2σ limit and is lost only if the radio amplitude is left free. In the three higher LRG
bins the central optical depth is itself at about 0.4 of the simulated one, but y is lower still: in all four LRG bins
the ratio of the central y to the central optical depth, a gas-mass-weighted temperature, is 0.27–0.60 of the simulated
one (0.30 ± 0.05 keV against 0.9–1.3 keV over the allowed mock samples in the lowest bin). In BGS the central signal is dominated by a foreground.
Outside the hole the lowest LRG bin is at 0.54–0.95 of the simulations over mock samples the lensing cannot tell apart,
and in 5–15′ apertures it agrees with them (0.88–1.18). The gas within about $R_{500c}$ of LRG haloes is colder than in
simulations calibrated on gas fractions; the deficit outside is not separable from the choice of mock sample with lensing
alone; and for the lowest bin it is gone by 10–15′.

*Note on the draft abstract: it is written on the fiducial y map, and it gives numbers for LRG 1 first because that is
the one sample whose mock samples pass both the lensing and the τ test. Both are choices (§8). The central-temperature
statement for all four LRG bins is new in this outline (2026-12-15, §5.2): it was computed from the stored tables for the
outline and is not in the summary.*

---

## 1. Introduction

- **Problem.** Feedback from active galactic nuclei moves gas out of haloes and changes the matter distribution that
  weak-lensing cosmology relies on; simulations disagree on how much. Gas fractions are the usual constraint
  **[CITE: reviews]**; the thermal state of the gas is an independent one, since feedback that moves gas also heats or
  fails to heat it.
- **The kSZ results this builds on.** Stacked kSZ of DESI galaxies shows gas more extended than the dark matter and
  prefers strong feedback **[CITE: arXiv:2407.07152, 2503.19870, 2604.19744, 2604.19745]**. Combined with HSC lensing of
  the same galaxies through one filter it gives a gas fraction against simulations **[CITE: arXiv:2609.22466]** ("the
  companion paper"; its kSZ pipeline, catalogues and mask are used here unchanged).
- **The tSZ so far.** A deficit at small radii for photometric DESI LRGs against IllustrisTNG **[CITE:
  arXiv:2502.08850]** and against FLAMINGO with lensing-matched samples **[CITE: arXiv:2608.00164]**; tSZ-derived optical
  depths of DESI DR1 spectroscopic samples and a bias from radio sources **[CITE: arXiv:2609.08939]**; the joint tSZ and
  kSZ of BOSS CMASS **[CITE: arXiv:2009.05557, 2009.05558]**; the sensitivity of stacked tSZ to satellites and massive
  hosts in mocks **[CITE: arXiv:2603.04397]**.
- **This paper.** The tSZ of the companion paper's galaxies through its filter, so that y, τ and ΔΣ refer to the same
  objects and the same radial weighting. New: (i) the temperature measured on the same spectroscopic objects; (ii) a
  central-hole version of the filter, applied identically to data and simulations, which separates the halo interior
  from its outskirts and removes any source at the galaxy whatever its spectrum; (iii) the spread of lensing-calibrated
  mock samples carried as the systematic of every comparison; (iv) a comparison at 5–15′ that needs no dust model.
- **Not claimed.** The first tSZ + kSZ temperature (CMASS), the first DESI spectroscopic tSZ stack (DR1), or a
  constraint on feedback models.
- **Plan.** §2 data, §3 methods, §4 the measurement, §5 comparison with simulations, §6 validation and systematics, §7
  discussion.

---

## 2. Data

**2.1 Galaxies.** DESI Y3 spectroscopic LRGs in four redshift bins and the BGS sample, exactly the catalogues of the
companion paper's kSZ measurement, from which objects near bright sources and clusters were already removed. Each has a
reconstructed line-of-sight velocity (for the kSZ) and a stellar mass (photometric for LRG, CIGALE for BGS).

| Sample | Redshift | Mean z (lensing) | In catalogue | Stacked at 1–6′ | Stacked at 5–15′ | Simulation snapshot |
|---|---|---|---|---|---|---|
| LRG 1 | 0.40–0.60 | 0.51 | 597,109 | 436,690 | 98,458 | z = 0.5 |
| LRG 2 | 0.60–0.80 | 0.71 | 918,354 | 671,923 | 151,002 | 0.75 |
| LRG 3 | 0.80–0.95 | 0.87 | 731,638 | 535,470 | 121,106 | 1.0 |
| LRG 4 | 0.95–1.10 | 1.01 | 297,823 | 218,030 | 48,871 | 1.0 |
| BGS | 0.01–0.50 | 0.26 | 2,224,546 | 1,633,126 | 373,054 | 0.30 (FLAMINGO), 0.26 (TNG) |

`[S §2]`. The stacked number depends on the filter's reach because of the mask (§2.3): 73% of each catalogue at 1–6′,
16.5% at 5–15′.

**2.2 Maps.** All from ACT DR6, in the ACT footprint.
- *Compton-y maps* (for the tSZ): needlet internal-linear-combination (NILC) maps at a 1.6′ beam. Two are carried
  throughout: the **fiducial** map and a **CIB-deprojected** one (the combination is constrained to null a modified
  blackbody of index 1.6 and temperature 24 K, at the cost of more noise). Seven further variants (other dust spectra;
  deprojection of the spectrum's first derivative) are used only as a systematic (§6.2).
- *Single-frequency maps* (for an independent route to y and for the foreground tests): ACT+Planck coadds at 90, 150 and
  220 GHz, source-subtracted, tapered to one common effective beam of 1.88′. The tSZ is negative at 90 and 150 GHz and
  vanishes near 220 GHz, where dust dominates.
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
here only to choose the mock samples (§3.7), for the full samples and in six stellar-mass bins.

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
| $\langle\Delta y\rangle$, $\langle\Delta\tau\rangle$ | a y or τ map passed through the filter of §3.2 and stacked: the same combination of the map that ΔΣ is of the mass |
| $r_h$ | radius of the central hole: 1.96′ (primary) or 2.59′, both at bin edges |
| fraction kept | hole-filter sum divided by no-hole sum, same map and objects |
| inner part | no-hole sum minus hole-filter sum: the part of the signal that comes from inside $r_h$ |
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
  at the galaxy enters every bin**, falling roughly as $1/R^2$. ("v2" distinguishes it from the companion work's first
  filter, which is not used here.)
- **The central-hole v2 filter (`DSigma_lensing_hole`)** replaces the mean inside $R$ by the mean over the annulus
  $r_h<r<R$:
  $$\Delta f_h(R)=\frac{\pi R^2\bar f(<R)-\pi r_h^2\bar f(<r_h)}{\pi(R^2-r_h^2)}-f(R),\qquad R>r_h .$$
  It is compensated, has exactly zero weight inside $r_h$, reduces to the v2 filter at $r_h=0$, and stacks the same
  objects. A point source at the galaxy, after the 1.6′ beam, leaks 4.0% of its no-hole response past the 1.96′ hole and
  0.3% past the 2.59′ one (9.5% and 1.2% at the bands' 1.88′ beam) `[S §3.4]`.
- **What the hole removes physically.** 1.96′ is 0.74 Mpc (physical) at z = 0.5. In the simulations half of the stacked y
  of LRG 1 comes from hosts above $M_{500c}=10^{14.04}\,M_\odot$, whose $R_{500c}$ is 1.6′, and half of the lensing from
  hosts above $10^{13.43}\,M_\odot$ ($R_{500c}$ = 1.0′). So the hole removes the halo interior out to about $R_{500c}$,
  not only the galaxy. 2′, 6′ and 15′ are 0.76, 2.3 and 5.7 Mpc for LRG 1 and 0.50, 1.5 and 3.8 Mpc for BGS `[S §3.4]`.
- **Wide apertures: the CAP (`diskring`) and the central-hole CAP (`diskring_hole`).** The compensated aperture
  photometry filter at radius $R$ is the integral over the disc $r\le R$ minus that over the equal-area ring
  $R<r\le\sqrt2R$; the central-hole version integrates over $r_h<r\le R$ and rescales the ring to match. Used at
  $R$ = 5, 7, …, 15′ on the maps at native resolution, with no dust model. Only ratios (data over simulation, fractions
  kept) are compared between the 1–6′ filters and these apertures.

**3.3 The stacking estimator.** Each map is filtered around every object, giving one value per object and bin. The
stack is the unweighted mean over the objects kept by the mask (§2.3); the same is done at the random positions and
subtracted. Bins $R_0<2.875′$ are left out of every sum: the two innermost are negative on the fiducial map in every
sample (dust at the galaxy, which this filter places in the inner bins), and both hole filters are defined only from
there outwards.

**3.4 Two routes to y.**
- *The y maps:* stack the NILC maps. Headline numbers use the fiducial map; the CIB-deprojected one is always given.
- *The three-band fit:* stack the 90, 150 and 220 GHz maps and fit, per bin or on the sums,
  $$d_b=a_b\,y+g_b(\beta,T_d)\,D\;\;[\,+\,r_b(\alpha)\,R\,+\,c\,],$$
  with $a_b$ the known tSZ response of band $b$, $g_b$ a modified blackbody of index β and temperature $T_d$ (dust or the
  cosmic infrared background, CIB), and optionally a radio power law of index α and a term $c$ common to the bands
  (CMB-like). The 220 GHz band, where the tSZ vanishes, is the lever on dust. The dust spectrum is either scanned or
  fixed to a fit that adds the Planck bands at 5′ ("the six-band spectrum").

**3.5 Optical depth and temperature.** The kSZ stack weights each object's filtered temperature by its reconstructed
velocity (the companion paper's estimator, unchanged), and
$$\tau=\frac{T_{\rm kSZ}}{r_V\,T_{\rm CMB}\,v_{\rm los}/c},$$
with $v_{\rm los}$ = 300 km/s the assumed rms velocity and $r_V$ = 0.65 (LRG) or 0.64 (BGS) the correlation of
reconstructed and true velocities. $k_BT_{\rm eff}$ is quoted as the ratio of the sums and from a profile-likelihood fit
of one ratio to both profiles; a fit is used only if it is positive with a closed interval. $T_{\rm eff}$ scales linearly
with $r_V$. **Rule for quantities with τ in the denominator** (temperatures, the fraction of τ kept): they are quoted only
where that τ is above 1.5σ, and marked where it is below 3σ; quantities linear in τ are given for every sample. The
same ratio is formed for the v2 filter, for the signal outside the hole, and for the inner part, and each is compared
with the same ratio of the simulated sums.

**3.6 Errors.** Delete-one jackknife over 100 k-means sky patches (200 at 5–15′), the random positions assigned to the
data's patches. The tSZ and kSZ stacks share the patches, so covariances are joint across maps, filters and the two
probes; ratios (fractions kept, map over map, y over τ) are jackknifed as ratios. The Hartlap factor is applied to
every inverse. A bootstrap over objects underestimates the tSZ errors by up to 40% and is not used. Data over
simulation adds a 1,000-resample halo bootstrap of the simulated value in quadrature.

**3.7 The simulated side.** The simulated y and τ maps are smoothed to the 1.6′ beam and passed through the same filters
on the same stamps; the total-matter map gives a simulated ΔΣ. Mock galaxies are chosen in several ways, because the
choice matters (§5.3):
- **The standard lensing-calibrated sample (`lensfit`):** subhaloes ranked by stellar mass (abundance matching), taken
  down to the number density at which the simulated ΔΣ fits the measured one over the six bins.
- **Variants, each refitted to the lensing:** scatter in stellar mass (0.2 dex); a cap on host mass (2 × 10¹⁴ or
  10¹⁴ $M_\odot/h$); centrals only; a published DESI LRG halo occupation distribution **[CITE: arXiv:2306.06314]** with
  one host-mass offset fitted to the lensing.
- **The data's cluster mask:** mock galaxies near the simulated counterparts of the masked clusters are dropped, out to
  the reach of the filter in use (12.3′ at 1–6′, 27.2′ at 5–15′), so the comparison is like for like.
- **Lensing-consistent** means: fitted to the lensing, within Δχ² = 1 of the best fit among samples that differ in one
  ingredient, and with a simulated τ within 1σ of the data's. LRG 1 has five such samples per FLAMINGO run. For LRG 2 and
  LRG 3 no sample passes the τ criterion and the lensing criteria alone are used; LRG 4 has no sample that fits the
  lensing; for BGS the standard sample is excluded by the lensing and three others pass.

**The spread over the allowed samples is quoted as the systematic of each comparison.** No prior on the satellite
content of the mock samples is imposed (decision of 2026-12-14, §8).

![F1](tsz_paper_outline_figs/fig1_filters.png)

**F1.** Radial weights of the filters. Left: the v2 filter (black) and the central-hole v2 filter (orange) for the bins at
$R_0$ = 2.875′ (solid) and 6′ (dashed); grey: the two lensing bins. The v2 filter weights everything inside the bin
equally, the hole filter nothing inside 1.96′. Right: the CAP and the central-hole CAP at $R$ = 5′. Dotted: the 1.6′ beam,
scaled. `[F]`

---

## 4. Results: the measurement

![F2](tsz_paper_outline_figs/fig2_profiles.png)

**F2.** $\langle\Delta y\rangle$ against $R_0$ for the five samples, with the v2 filter and the two central-hole filters,
on the fiducial (top) and CIB-deprojected (bottom) y maps; jackknife errors; the summed bins shaded. On the fiducial map
the innermost v2-filter bins are negative in every sample; the hole filters start at the first bin outside their hole.
`[HC]`, `[F]`

- **Detected in all five samples.** With the v2 filter on the fiducial map the sums are detected at 14.0, 14.3, 11.0, 7.5
  and 7.0σ (LRG 1–4, BGS) `[HC]`.
- **It behaves as tSZ.** Across stellar-mass thirds of LRG 1 the y is 0.32, 0.47 and 2.2 times the full sample's, while
  the 220 GHz signal stays at 1.1, 0.9 and 1.0 `[S §4.2]`. The y maps and the three-band fit agree within about 10% for
  LRG 1, 3 and 4, not for LRG 2 and BGS `[S §4.3]`.
- **The hole changes the data more than it would change a tSZ halo.** The LRG samples keep 0.58–0.67 of their y outside
  1.96′ but only 0.09–0.32 of their 220 GHz signal. BGS keeps *more* than its no-hole y on the fiducial map: the part
  removed is negative at 5.9σ, with all of the 220 GHz signal inside the hole `[HC]`, `[S §4.5]`.
- **Wide apertures.** At 5–15′, LRG 1 and BGS are detected (5.4σ, 5.9σ); LRG 2–4 are below 3σ on the fiducial map. No τ is
  detected there `[WH]`.

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Detection, v2 filter, fiducial map | 14.0σ | 14.3σ | 11.0σ | 7.5σ | 7.0σ |
| Summed y (10⁻⁷) | 1.45 | 1.30 | 1.07 | 1.23 | 0.41 |
| CIB-deprojected over fiducial y | 1.074 ± 0.009 | 1.070 ± 0.010 | 1.075 ± 0.014 | 1.108 ± 0.020 | 1.044 ± 0.020 |
| Fraction of y kept by the 1.96′ hole | 0.669 ± 0.019 | 0.635 ± 0.018 | 0.581 ± 0.031 | 0.623 ± 0.031 | 1.296 ± 0.086 |
| Fraction of the 220 GHz signal kept | 0.29 ± 0.05 | 0.32 ± 0.05 | 0.18 ± 0.09 | 0.09 ± 0.18 | 0.01 ± 0.08 |
| τ detection, v2 filter | 2.9σ | 1.1σ | 2.6σ | 1.4σ | 3.9σ |
| τ detection, inner part | 6.0σ | 4.4σ | 4.8σ | 2.7σ | 5.1σ |
| $k_BT_{\rm eff}$, v2 filter (keV) | 0.46 ± 0.16 | τ < 1.5σ | 0.41 ± 0.16 | τ < 1.5σ | 0.21 ± 0.07 |
| $k_BT_{\rm eff}$, outside the 1.96′ hole (keV) | 0.61 ± 0.33 | τ < 1.5σ | 0.46 ± 0.27 | τ < 1.5σ | 0.41 ± 0.14 |
| $k_BT_{\rm eff}$, inner part (keV) | 0.30 ± 0.05 | 0.47 ± 0.11 | 0.36 ± 0.08 | 0.50 ± 0.19 | negative (y < 0) |
| CAP, 5–15′ (10⁻¹² sr) | 3.64 ± 0.68 | 1.38 ± 0.54 | 1.69 ± 0.63 | 0.55 ± 0.93 | 2.02 ± 0.34 |

`[HC]`, `[TJ]`, `[WH]`, `[YF]`.

![F6](tsz_paper_outline_figs/fig6_temperature.png)

**F6.** $k_BT_{\rm eff}$ from the ratio of sums for the v2 filter, the signal outside the 1.96′ hole, and the inner part;
joint-jackknife errors; open where τ is at 1.5–3σ, omitted below 1.5σ. Against the same ratio in the simulations: the
standard lensing-calibrated sample of FLAMINGO L1_m9 (black line) and the range over the mock samples of three FLAMINGO
runs (grey: lensing-consistent; hatched: fitted to the lensing where none is lensing-consistent; none for LRG 4). The
BGS inner value is negative because its inner y is. `[TJ]`, `[HC]`, `[F]`

- **The temperature is limited by τ.** y and τ are nearly uncorrelated (|ρ| ≤ 0.23), so the error of the ratio is that of
  τ: 34% for LRG 1 with the v2 filter. With the v2 filter and outside the hole, LRG 2 and LRG 4 have no usable value
  `[TJ]`.
- **The inner part is where τ is best measured**, because the two filters share most of their noise and it cancels in
  their difference: 6.0, 4.4, 4.8 and 2.7σ for LRG 1–4. Its temperature is 0.30 ± 0.05, 0.47 ± 0.11, 0.36 ± 0.08 and
  0.50 ± 0.19 keV `[TJ]`. For LRG 2 this is the only usable temperature; its kSZ is otherwise the least reliable of the
  five (the sum outside the hole is consistent with zero).
- **With the v2 filter the LRG 1 and LRG 3 values are 0.46 ± 0.16 and 0.41 ± 0.16 keV**; outside the hole 0.61 ± 0.33
  and 0.46 ± 0.27 keV. Removing the centre raises the BGS value by 0.21 ± 0.07 keV and the LRG ones not significantly
  (LRG 1: +0.15 ± 0.17 keV) `[TJ]`. The comparison with the simulations is in §5.2.

---

## 5. Results: comparison with simulations

Data over simulation, FLAMINGO L1_m9, fiducial y map; the standard lensing-calibrated sample unless a range is given:

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Status of the standard sample | lensing-consistent | fits; fails the stricter lensing rule; no τ test | fits the lensing; τ low | does not fit the lensing | excluded by the lensing |
| y, v2 filter | 0.38 ± 0.03 | 0.36 ± 0.03 | 0.30 ± 0.03 | 0.43 ± 0.06 | 0.14 ± 0.02 |
| τ, v2 filter | 0.84 ± 0.29 | 0.22 ± 0.20 | 0.55 ± 0.21 | 0.49 ± 0.36 | 0.82 ± 0.21 |
| y, inner part | 0.23 ± 0.02 | 0.21 ± 0.02 | 0.18 ± 0.02 | 0.24 ± 0.04 | −0.10 ± 0.02 |
| τ, inner part | 0.87 ± 0.14 | 0.43 ± 0.10 | 0.45 ± 0.10 | 0.41 ± 0.15 | 0.74 ± 0.15 |
| $T_{\rm eff}$, inner part | 0.27 ± 0.05 | 0.49 ± 0.11 | 0.41 ± 0.09 | 0.60 ± 0.23 | negative |
| the same, range over mock samples | 0.23–0.35 | 0.38–0.72 | 0.37–0.46 | 0.52–0.84 (uncalibrated) | – |
| $T_{\rm eff}$, v2 filter | 0.45 ± 0.15 | – | 0.54 ± 0.21 | – | 0.17 ± 0.05 |
| $T_{\rm eff}$, outside the hole | 0.66 ± 0.35 | – | 0.78 ± 0.46 | – | 0.35 ± 0.12 |
| y, outside the 1.96′ hole | 0.54 ± 0.04 | 0.61 ± 0.05 | 0.54 ± 0.07 | 0.79 ± 0.12 | 0.31 ± 0.03 |
| the same, range over mock samples (see below) | 0.54–0.95 | 0.50–1.08 | 0.47–0.66 | no calibrated sample | 0.37–1.16 |
| y at 5–15′, CAP → 1.96′ hole | 0.91 ± 0.17 → 1.13 ± 0.24 | 0.42 ± 0.16 → 0.46 ± 0.23 | 0.50 ± 0.19 → 0.63 ± 0.28 | 0.17 ± 0.29 → 0.06 ± 0.41 | 0.74 ± 0.13 → 0.90 ± 0.16 |

`[HC]`, `[WH]`, `[S §5.3–5.6]`, `[F]`. The LRG 1 and BGS ranges are over the lensing-consistent samples of three FLAMINGO
runs. LRG 2 and LRG 3 have no lensing-consistent sample (no τ test), so their ranges are over every sample fitted to the
lensing in the three runs, the HOD ones included, as F4 draws them; with the stricter lensing rule alone and FLAMINGO
L1_m9 only they are 0.62–1.08 and 0.53–0.66 `[S §5.4]`. LRG 4 has no sample that fits the lensing; its uncalibrated
samples span 0.77–1.18. The 5–15′ row uses each sample's like-for-like mock with the wide cluster mask (a host-capped one
for LRG 2 and BGS). The temperature rows are the data's ratio of sums over the same ratio of the simulated sums; their
mock ranges are central values over the lensing-consistent (LRG 1) or lensing-fitted (LRG 2, LRG 3) samples of three
FLAMINGO runs. The inner-part τ of LRG 2 and LRG 4, and all temperature rows against the simulation, were computed for
this outline from `[TJ]` and `[HC]` `sims.csv` and are not in the summary.

**5.1 With the v2 filter.** The y is 0.30–0.45 of the standard sample over three FLAMINGO runs in LRG 1–3, a factor
2.2–3.3, while τ is not low for LRG 1 and BGS. The simulations at the companion paper's number density do not fit the
LRG 1 lensing; the lensing wants 2.5–5 times that density `[S §5.1]`.

![F3](tsz_paper_outline_figs/fig3_fraction_kept.png)

**F3.** Fraction of the signal kept by the 1.96′ hole. Left: y, data on the fiducial (filled) and CIB-deprojected (open)
maps. Right: τ, data where the v2-filter τ sum is above 1.5σ (open if below 3σ). Bars: the range over all mock samples of
each simulation. `[HC]`, `[F]`

![F4](tsz_paper_outline_figs/fig4_data_over_sim.png)

**F4.** Data over FLAMINGO L1_m9 (standard lensing-calibrated sample) for the v2 filter, outside the 1.96′ hole, and the
inner part: y on the fiducial (filled circles) and CIB-deprojected (open circles) maps, and τ (diamonds; open if that τ
is below 3σ). Bands, fiducial map: the range over the lensing-consistent mock samples of
three FLAMINGO runs (solid grey), or over all samples fitted to the lensing where none is lensing-consistent (hatched).
`[HC]`, `[F]`

**5.2 The central component.**
- **The data keep more y outside the hole than any simulated sample.** LRG 1: 0.669 ± 0.019 against 0.28–0.52 over every
  sample of four simulations (7.5–17.7σ on the fiducial map; the gap narrows on the CIB-deprojected map). The same holds
  in every LRG bin `[HC]`.
- **τ does not show this in LRG 1.** Its fraction kept, 0.50 ± 0.10, is within 1.1σ of every simulated sample. So the
  inner part is at 0.23 ± 0.02 of the simulation in y and 0.87 ± 0.14 in τ. The inner τ is more precise (6.0σ) than
  either τ sum because the two filters share most of their noise `[HC]`.
- **The mock sample does not change this.** Over the fifteen lensing-consistent samples of three FLAMINGO runs the LRG 1
  inner y is at 0.23–0.41 of the simulation and the inner τ at 0.85–1.32; over all 27 FLAMINGO samples, including those
  the lensing excludes, the inner y never exceeds 0.56 (*derived for this outline from `[HC]` `ratio_sums.csv`, central
  values only; not in the summary*).
- **In LRG 2–4 the inner τ is low too, but the inner y is lower still.** Inner τ over the simulation: 0.43 ± 0.10,
  0.45 ± 0.10 and 0.41 ± 0.15; inner y: 0.21, 0.18 and 0.24. For these bins no mock sample reproduces the data's τ at
  all (§3.7), so their mock galaxies may simply sit in haloes with too much gas, and "y low, τ normal" cannot be said.
- **The temperature of the inner part says the same thing in every LRG bin, and does not need the mock's τ to be
  right.** $k_BT_{\rm eff}$ of the inner part is 0.30 ± 0.05, 0.47 ± 0.11, 0.36 ± 0.08 and 0.50 ± 0.19 keV (LRG 1–4),
  against 1.13, 0.98, 0.89 and 0.84 keV for the standard sample of FLAMINGO L1_m9: ratios of 0.27 ± 0.05, 0.49 ± 0.11,
  0.41 ± 0.09 and 0.60 ± 0.23. Over the mock samples the ratio is 0.23–0.35 (LRG 1), 0.38–0.72 (LRG 2) and 0.37–0.46
  (LRG 3); the coldest mock sample of any kind is at 0.68, 0.66 and 0.67 keV for LRG 1–3 (F6; *computed for this outline*).
  With the v2 filter and outside the hole the temperature is only constrained for LRG 1 and LRG 3: 0.45 ± 0.15 and
  0.54 ± 0.21 of the simulation with the v2 filter, 0.66 ± 0.35 and 0.78 ± 0.46 outside the hole.
- **BGS:** the inner y is negative on the fiducial map and about zero on the CIB-deprojected one, a foreground; its
  inner τ is at 0.74 ± 0.15.

**5.3 Outside the hole.** Every sample's ratio rises once the centre is removed, and for LRG 1 it is flat with radius at
about 0.54 of the standard sample. But its value depends on the mock sample: 0.54–0.95 for LRG 1.
- **Why the lensing does not fix it.** In the simulations y comes from hosts about four times more massive than τ and
  ΔΣ do. Satellites of hosts above 10¹⁴ $M_\odot$ are 2.8% of the standard LRG 1 sample and carry 47% of its y but 18% of
  its ΔΣ `[S §5.4]`. Mock samples with indistinguishable lensing and τ therefore differ by a factor of about 1.8 in y.
- **Across stellar mass.** In six stellar-mass bins the LRG 1 data over simulation is a step (0.14–0.20 below the 60th
  percentile, 0.53–0.58 above), and the lensing shows that the standard sample's mass dependence is itself wrong; no mock
  sample fits the lensing bin by bin `[S §5.4]`.
- **Consequence.** The paper quotes the range, and does not claim a deficit outside about $R_{500c}$.

![F5](tsz_paper_outline_figs/fig5_scale.png)

**F5.** Data over simulation in y against radius, fiducial map: the 1–6′ bins (filled; v2 filter black, 1.96′ hole orange)
and the 5–15′ apertures (open; CAP and central-hole CAP), each against FLAMINGO L1_m9 with the cluster mask matched to
that reach. The reference is the standard sample, or the host-capped one for LRG 2 and BGS. `[HC]`, `[WH]`, `[F]`

**5.4 Wide apertures.**
- **LRG 1 reaches the simulations by 10–15′:** 0.88–1.18 (CAP) and 1.02–1.43 (hole) over lensing-consistent samples, errors
  about 0.2; the ratio rises from 0.50 ± 0.13 at 5′ to 1.14 ± 0.30 at 15′ (2.0σ). BGS is at 0.74–0.99 `[WH]`.
- **It is not the object selection.** The 16.5% of objects kept at these apertures give the full sample's ratio at 1–6′
  (LRG 1: 0.43 ± 0.08 against 0.41 ± 0.03) `[S §5.6]`.
- **Not for the other samples.** LRG 2 stays at 0.40–0.52; LRG 3 depends on the y map (0.50 fiducial, 0.82
  CIB-deprojected); LRG 4 is not detected.
- **Caveats.** No τ at these apertures; the two y maps differ by 4–5σ there in the LRG bins (§6.4); the mock samples model
  only the cluster holes of the mask.

---

## 6. Validation and systematics

![F9](tsz_paper_outline_figs/fig9_validation.png)

**F9.** Each check as a factor on data over simulation in y (on τ for the kSZ row), against the factor that would close
the v2-filter gap (grey, 2.2–3.3). The cluster, hole and mock-sample rows are read from tables; the other rows and the
grey band are values quoted from the summary. `[F]`

**6.1 The measurement chain.**
- **Pipeline amplitude.** 961 ACT DR5 clusters through the same driver and filter, against the Arnaud et al. pressure
  profile at the catalogue masses through the same beam and filter: 0.994 ± 0.006 over the six bins `[S §5.2]`.
- **The simulated y maps** reproduce their own halo catalogue to 4–6% above 10¹⁴ $M_\odot$ `[S §5.2]`.
- **The kSZ estimator** run on the simulations as on the data (velocities reconstructed from the mock galaxies) returns
  1.02–1.13 of the true τ `[S §5.2]`.
- **Independent recomputation.** Code written from the documentation alone reproduces the LRG 1 and LRG 3 sums, fractions
  kept and τ to parts in a million, and the errors to the scatter between patchings, about 10% `[REP]`.

**6.2 Dust.**
- **No tested change of dust treatment raises the LRG y by more than about 20% at 1–6′:** maps that deproject the CIB and
  its first moment; a dust spectrum anchored on Planck; a split by dust proxies at fixed stellar mass and redshift
  `[S §5.5]`.
- **The fiducial map carries 10–19% more dust leakage than the CIB-deprojected one, inside the hole** `[S §5.5]`.
- **A bound on the inner part** from the three bands (§3.4), for stated families. The fits invert only 3 × 3 band blocks
  of the covariance; the bound is the profile over the dust index on the six-bin sums `[FB]`.

![F7](tsz_paper_outline_figs/fig7_foreground_bound.png)

**F7.** y over the simulation (FLAMINGO L1_m9, standard sample) for the inner part (left) and outside the hole (right)
under each foreground model of the three bands. Coloured markers: models with degrees of freedom left. Grey stars: radio
amplitude free, as many amplitudes as bands, a grid maximum and not a bound. Open coloured markers (BGS, inner part): the
dust fit is not usable. `[FB]`, `[F]`

| Inner y over the simulation | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| tSZ + dust, six-band spectrum | 0.30 ± 0.03 | 0.32 ± 0.03 | 0.26 ± 0.02 | 0.29 ± 0.05 | 0.05 ± 0.03 |
| tSZ + dust, within the index the bands allow (upper end) | 0.50 | 0.31 | 0.31 | 0.45 | fit not usable |
| tSZ + dust, any index in 0–3.5 | 0.71 | 0.56 | 0.47 | 0.65 | 0.36 |
| + radio at its 2σ limit (index −0.7 / 0) | 0.78 / 0.81 | 0.88 / 0.98 | 0.72 / 0.80 | 0.98 / 1.10 | 0.96 / 1.34 |
| radio amplitude free | no limit | no limit | no limit | no limit | no limit |

- **Dust alone cannot close the central gap in any sample.**
- **With radio at its 2σ limit the centre stays below the simulation for LRG 1–3.** With the radio amplitude free there
  are as many amplitudes as bands and no limit, so the bound is conditional and is worded so.
- **Outside the hole the bands do not constrain the dust index;** with radio at its 2σ limit the LRG 1 and LRG 3 values
  reach the simulation (0.87–0.98, 0.97–1.10).
- **Not bounded:** a spectrum outside these families; emission as extended as the halo; and the beam difference between
  the bands (1.88′) and the simulations (1.6′) is stated, not corrected.

**6.3 Radio.**

![F8](tsz_paper_outline_figs/fig8_radio_clean.png)

**F8.** Change of y when galaxies with an NVSS source within 1′ (circles) or 2.1′ (squares) are removed, as a fraction of
the full-sample y on the fiducial map, with the random positions under the same cut. Open triangles: the 2.1′ cut with
uncut random positions. Left: the v2 filter; right: the 1.96′ hole. `[R21]`, `[F]`

- **Removing radio-matched galaxies lowers y.** At 2.1′ (19.5–21.1% of the galaxies; 17.5–17.7% of random positions): LRG 1
  −13% (3.0σ) with the v2 filter and −22% (4.5σ) under the hole; under the hole the change is negative in every sample
  `[R21]`.
- **The random positions must carry the same cut.** With uncut randoms the same selection would appear to *raise* the
  v2-filter y by 5–16σ in every sample, because the cut changes the random-position stack (19–24σ) `[R21]`. This bears on
  comparisons with radio-cleaned results in the literature **[CITE: arXiv:2609.08939; their treatment of random positions
  to be checked]**.
- **The headline uses the full sample;** the radio-clean values are tabulated.

**6.4 The choice of y map.** The CIB-deprojected map gives 4–11% more y than the fiducial one at 1–6′ (table of §4). At
5–15′ the two differ by 4–5σ in the LRG bins, at galaxy positions and not at random positions, from 7′ outwards
`[S §4.6]`. Both maps are carried through every table; which carries the headline is open (§8).

**6.5 The mock sample.** The spread of §5.3. The data's cluster mask changes the simulated y by 3–12% once the sample is
refitted to the lensing `[S §5.4]`.

**6.6 Conventions of the kSZ.** Removing the stacked objects' own mean velocity instead of the catalogue's changes τ by
about 2% (LRG 1, LRG 3) `[REP]`; the BGS catalogue's velocity zeroing changes its τ by 10.2 ± 2.8% `[S §5.7]`.
$T_{\rm eff}$ scales with $r_V$, which the simulations bracket at 0.60–0.71.

---

## 7. Discussion

**What is established.**
- A tSZ detection in five samples through the kSZ and lensing filter, calibrated on clusters.
- A central y component in all four LRG bins: the signal from inside 1.96′ is at about a fifth of the simulated one.
- A central temperature, y over τ of that inner signal, at 0.27–0.60 of the simulated one in all four LRG bins, with τ
  detected at 4–6σ in three of them.
- For LRG 1, the central deficit is in y and not in τ; it survives every lensing-allowed mock sample (≤ 0.41), dust of
  any index (≤ 0.71) and radio at its 2σ limit (≤ 0.81).
- Agreement with the simulations at 5–15′ for LRG 1 and BGS.

**What is not.**
- A deficit outside about $R_{500c}$: 0.54–0.95 for LRG 1, and lensing-allowed samples reach 1 for LRG 2.
- A temperature deficit outside the hole: data over simulation is 0.66 ± 0.35 for LRG 1 and 0.78 ± 0.46 for LRG 3.
- That the central temperature deficit is gas and not foreground beyond the bound of §6.2: the central y is the part most
  exposed to dust and radio emission, and the foreground bound was made for y, not yet for the temperature.
- Anything about the BGS centre on the fiducial map; a recovery at large scales for LRG 2–4.

**Three readings of the central deficit, and what each predicts [interpretation, mine].** These are my reasoning for
the outline; none is tested beyond what §5–6 report.
1. *A foreground confined to the galaxy that the modelled families miss* (for example radio emission well above its
   2σ three-band limit, or two dust components). It would not appear in τ, as observed, since the kSZ estimator keeps only
   signal that correlates with velocity. It predicts a central deficit that follows galaxy properties (dust, radio
   power) and not halo mass, and an inner y that differs between the y maps and the three-band fit. Against it: dust at
   any index and radio at its three-band limit cannot do it (§6.2), and removing radio-matched galaxies lowers y instead
   of raising it (§6.3).
2. *The mock galaxies sit in the wrong haloes.* Fewer satellites of massive hosts in the data than in the mock lowers y
   far more than τ or ΔΣ, so this reading does produce "y low, τ normal". It predicts a deficit at all radii that scales
   with the massive-host share, and a mock sample exists that removes it. Against it for the centre: no lensing-allowed
   sample brings the LRG 1 inner y above 0.41, and no simulated sample of any kind reproduces the share of y the data
   keep outside the hole (0.67 against 0.28–0.52). It remains the leading reading outside the hole.
3. *Lower pressure at fixed gas mass inside about $R_{500c}$.* The gas the kSZ sees is cooler than in the simulations, or
   part of its support is not thermal. It predicts: τ normal and y low inside; convergence at large radii, where both
   data and simulations approach the mean; and a temperature below the virial one. A simulation in which the central gas
   is cooler, or partly supported by non-thermal pressure, at unchanged projected gas mass within 2′ would reproduce it.
   The runs used here go the other way: the simulated $T_{\rm eff}$ of LRG 1 is highest in the strongest-feedback run
   (1.26 keV in fgas−8σ against 1.10 keV in the fiducial one; ratio of sums, v2 filter, mock samples at the companion
   paper's density, `[KR]`). What would distinguish 3 from 1: a second dust band
   at arcminute resolution, and τ precise enough in the other bins.

**Against the literature.** The same sign and size as the small-scale deficits of **[CITE: arXiv:2502.08850,
2608.00164]**, now with τ on the same objects and a located radius; the radio result set beside **[CITE:
arXiv:2609.08939]**; the agreement at large scales set beside the CMASS result **[CITE: arXiv:2009.05558]**, which found
the simulations too *low* at large radii.

**What would decide it.** A second dust band at arcminute resolution (Simons Observatory, 280 GHz); a direct measurement
of the share of the sample in massive hosts (membership in optical cluster catalogues), which is what would narrow
0.54–0.95; a lower-noise τ.

---

## 8. Open decisions and work, in order

**Decisions (yours):**
1. Which y map carries the headline. Written here on the fiducial map with the CIB-deprojected one beside it.
2. Whether the abstract leads with LRG 1 (as here) or states the result for the LRG samples jointly.
3. The kSZ conventions: the mean velocity removed; the BGS velocity zeroing (10% on its τ; it also touches the companion
   paper).
4. Whether the exact BGS lensing in stellar-mass bins is run (about 410 GB of tables) or BGS is left out of that
   argument.
5. Whether to pursue the cluster-membership fraction (an external catalogue), the one route found to narrow the mock
   spread.

Decided 2026-12-14: the mock-sample uncertainty is the spread over lensing-allowed samples; no prior from published HODs.

**Work:**
1. Read every **[CITE]** against its paper, and how arXiv:2609.08939 treats random positions under its radio cut.
2. Recompute the three-band numbers of §4 with small covariance blocks (only the bound of §6.2 uses them so far).
3. The inner-part results of §5.2 that are new in this outline, checked and with full errors: the inner y, τ and
   temperature over each mock sample for all samples; the foreground bound of §6.2 carried to the inner temperature;
   and a look at why the LRG 2 kSZ outside the hole is consistent with zero.
4. A radio-clean sample in the simulations, or a sentence saying there is none.
5. The interpretation of §7 with a simulation-side test of reading 3 (the temperature profile of the mock samples).
6. Paper figures in final form; F1–F9 are drawn for this outline.
7. The outputs are on scratch (oldest from 2026-11-09): copy what the paper needs to permanent storage.

---

## Appendix A: where everything is

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI` (scratch).

| Key | File |
|---|---|
| `[S §x]` | `docs/tsz_project_summary.md`, section x (this checkout): the full account, with each number's table |
| `[F]` | `desi/figures/2026-12/12-15/tsz_paper_outline/paper_outline_figures.txt` (git-ignored; rerun `desi/spec_Y3/tsz_paper_outline_figures.py` on `tsz` to regenerate) |
| `[HC]` | `$TSZ/hole/compare/`: `data_sums.csv`, `data_profiles.csv`, `data_tau.csv`, `retained_data.csv`, `retained_data_vs_sims.csv`, `headline.csv`, `headline_variants.csv`, `ratio_sums.csv`, `ratio_bins.csv` |
| `[WH]` | `$TSZ/wide_hole/compare_widemask/`: the 5–15′ sums and ratios |
| `[TJ]` | `$TSZ/hole/teff_joint/teff_{sums,fits,diff}_r2.csv`: temperatures with the joint jackknife |
| `[FB]` | `$TSZ/foreground_bound_r2/key_table.csv` (rows with route `sum`) and `README.md` |
| `[R21]` | `$TSZ/radio21/compare/{differences,sums,sample_stats}.csv` |
| `[YF]` | `$TSZ/ymap_family/ymap_family.csv`: the family of y maps |
| `[REP]` | `$TSZ/reproduction/2026-12-14/reproduction.md`: the independent recomputation |
| `[KR]` | `$TSZ/ksz_ratio/sims/ksz_ratio_sims_more_randoms_sim_theta.csv`: the simulated temperatures (mock samples at the companion paper's density) |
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
- **Routes to y.** The y maps; the three-band fit (`L1six` when the dust spectrum is fixed to the six-band fit).
- **Mock samples.** `lensfit` = the standard lensing-calibrated sample; `scatter0.2`; `cap2e14`, `cap1e14` (host caps);
  `centrals`; `hod`, `hod_fit` (the published HOD, and with a mass offset fitted to the lensing); `mask_*` (with the
  data's cluster mask at 12.3′); `widemask_*` (at 27.2′); `paper` = the companion paper's number density, not fitted to
  the lensing. `lensing_consistent` = the rule of §3.7.
- **Random sets.** `random-s1`, `random-s2`; pooled as `random-s1+s2`.
- **Lensing v2.1.** The lensing measurement without DESI completeness weights, matching the unweighted kSZ.
- **Quantities.** Fraction kept; inner part; "sum" = over $R_0\ge2.875′$ (`outer6` in the files).
