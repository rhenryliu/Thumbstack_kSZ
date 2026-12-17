# The tSZ project: thermal SZ of DESI galaxies with the lensing-matched filter

*Status, 2026-11-24, with additions of 2026-11-30 (the checks run on 2026-11-29: sections 4.6, 5.4 and 5.6, carried into
the abstract and sections 6–8; marked "added 2026-11-30"; Appendix D), and of 2026-12-14 (four pre-draft checks: the
temperature with a joint y–τ jackknife, a clean-room reproduction and an audit of this document's numbers, the radio-clean
restack at 2.1′, and a reviewed foreground bound inside the hole: sections 4.5, 4.7 and 5.5, carried into sections 6–8;
marked "added 2026-12-14" or "corrected 2026-12-14"; Appendix D), and of 2026-12-17 (the author's decisions U49–U57: the
central hole is there because the y maps are not trustworthy within about 2′ of the galaxies, the measurement outside the
hole is the result, and nothing is claimed about the gas inside it; the abstract, the summary boxes and readings of
sections 1.1, 4, 5 and 6–8 and Appendix A reworded, the numbers unchanged; new numbers from `docs/tsz_paper_outline.md`,
which is the current statement of the paper; marked "2026-12-17"; Appendix D). A reading document that presents the whole tSZ project (2026-11-09 to 2026-11-24) as one
paper-structured account: what was measured, how it compares with simulations, what the tests show, and what it would take
to make a paper. **Every number is provisional**: all of it comes from one pipeline, most of it ran in delegated sessions,
nothing has been reproduced independently, and several conventions are still open (Appendix A). The work lives on branch
`tsz` (worktrees `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz` and `/global/u2/r/rhliu/projects/SimulationStacker-tsz`);
the results documents behind each section are listed in Appendix C. Readings and recommendations are mine and are labelled
as such. A few numbers were computed for this document from the output tables; they are marked "derived".*

**How to read this.** Each subsection opens with a short summary box; the abstract and the boxes take about fifteen
minutes. Sections 4 and 5 hold the evidence, each result followed by what it cannot show. Sections 6–8 are the ones to
decide from. Code names of filters and mock samples appear in backticks where they are defined (section 3) and in table
columns; every code name and decision label is collected in Appendix B, and the history of the document, with every
statement withdrawn or corrected, is in Appendix D.

---

## Abstract

We stacked the thermal Sunyaev-Zel'dovich (tSZ) signal of DESI Y3 spectroscopic luminous red galaxies (LRG, 0.4 < z <
1.1, four bins) and Bright Galaxy Survey galaxies (BGS) on two ACT DR6 Compton-y maps (the fiducial NILC map and a CIB-
deprojected one), with the lensing-matched filter, galaxies and mask of the f_gas paper's kSZ and lensing. *(Rewritten
2026-12-17 after the author's decisions U49–U57; the numbers new to this document are from `docs/tsz_paper_outline.md`
and are given with their tables in sections 4.8 and 5.3.)* Within about 2′ of the galaxies the y maps cannot be trusted:
a 1.96′ central hole removes 68–91% of the 220 GHz signal in the LRG bins and all of it in BGS, the BGS central y on the
fiducial map is negative (5.9σ), and the central y depends on the map. The primary filter is therefore the central-hole
v2 filter (`DSigma_lensing_hole`), with zero weight inside 1.96′ (0.74 Mpc at z = 0.5; corrected 2026-12-14), applied
identically to data and simulations. The measurement outside the hole is the result; nothing is claimed about the
pressure or temperature of the gas inside it. Outside the hole the tSZ is detected at 12.4, 12.2, 8.3, 6.7 and 11.6σ
(LRG 1–4, BGS; fiducial map), against 7.0–14.3σ with the v2 filter (`DSigma_lensing`). Against the standard
lensing-calibrated mock sample of FLAMINGO L1_m9, the y over 2.9–6′ outside the hole is 0.54 ± 0.04 of the simulated one
for LRG bin 1 and 0.31 ± 0.03 for BGS, the two lead samples, but 0.54–0.95 and 0.37–1.16 over the mock samples that the
lensing allows: the lensing fixes about three directions of a mock's host-mass content, and not the satellites of hosts
above 10¹⁴ M☉, which are 3% of the standard sample and carry about half of its simulated y (added 2026-11-30). That
spread is quoted as the systematic of the comparison (decision U46). Dividing y by the kSZ optical depth τ through the
same filter gives, outside the hole, 0.61 ± 0.33 keV for LRG bin 1 and 0.41 ± 0.14 keV for BGS, against 0.63–1.07 and
0.49–1.36 keV over the allowed mock samples. No y or temperature deficit is claimed: the y ratios span the mock range above, and the
temperatures lie just below the coldest allowed sample, consistent with it within their errors (corrected 2026-12-17). In 5–15′ apertures at ACT resolution, with no dust model and like for like (mock
samples with the data's cluster mask at those apertures), LRG bin 1 is at 0.88–1.18 of the simulations without a hole
and 1.02–1.43 with it (errors about 0.2), and BGS at 0.74–0.99, on 16.5% of the objects (Figure 25). Stacked at 1–6′,
those objects give the full sample's ratio (0.43 ± 0.08 against 0.41 ± 0.03 with the lensing-matched filter; Figure
25b), so the rise with scale is not their selection. Outside the hole the CIB-deprojected map gives 10–24% less y than
the fiducial one (it gives 4–11% more with the v2 filter): the largest systematic of the measurement itself. The
v2-filter numbers (a y at 0.30–0.45 of FLAMINGO's standard sample in LRG bins 1–3; y over τ of 0.39, 0.49 and 0.47 keV
for LRG bins 1, 3 and 4 against 0.8–1.6 keV simulated, corrected 2026-12-14) include the contaminated centre and are not
interpreted.

---

## 1. Introduction

> **Summary.** Lensing gives the total mass around the galaxies, kSZ the gas mass, tSZ the gas pressure. With one filter
> on one set of galaxies, tSZ over kSZ is a gas-mass-weighted temperature, with no X-ray selection, at group scales where
> feedback is supposed to matter. The question is whether the gas that the kSZ sees is as hot as the simulations say, and,
> if the y looks low, whether that is the gas, a foreground, or the way the simulated galaxies were chosen.

**The f_gas paper** is the DESI × HSC analysis that this project extends: it measures the kSZ optical depth τ (with ACT)
and the galaxy-galaxy lensing ΔΣ (with HSC Y3) of the same DESI galaxies, through one filter, and reads their ratio as a gas
fraction against simulations (submitted, as decision U52 of 2026-12-17 records). Its kSZ pipeline, catalogues and mask ("production" below) are used
here unchanged. Its filter, **the v2 filter**, is the second, lensing-matched version of its kSZ filter (section 3.1); the
first, the v1 filter (`DSigma`, the mean inside R minus a 0.75′ ring outside R), is the published one and is not used here.

The tSZ adds the third quantity: the line-of-sight integral of electron pressure, the Compton parameter y. For the same
filter on the same galaxies,

  k_B T_eff = m_e c² ⟨Δy⟩ / ⟨Δτ⟩

is a gas-mass-weighted electron temperature of whatever gas the kSZ sees, with no density model and no assumption of
hydrostatic equilibrium. Feedback strong enough to move gas out of haloes, which is what the kSZ measurements point to,
should also change how hot and how extended the pressure is; simulations calibrated on gas fractions make a definite
prediction for T_eff.

The project asks three questions in order: is the tSZ of these galaxies detected cleanly with the lensing-matched filter
(section 4); does it agree with hydrodynamical simulations whose mock galaxy samples reproduce the lensing (section 5); and,
where it does not, which of a foreground at the galaxies, the choice of mock sample, or a genuine pressure deficit is
responsible (sections 5.3–5.6 and 6).

### 1.1 Context in the literature

> **Summary (rewritten 2026-12-17, decision U49).** A thermal pressure deficit of about a factor of two at small
> scales has been reported for photometric DESI LRGs against TNG (Liu et al. 2025) and against FLAMINGO with
> lensing-matched samples (Siegel et al. 2026). Those deficits are measured within the radius where this work finds
> the y maps contaminated, and this work does not claim one. What is new here is a central-hole filter applied
> identically to data and simulations, y and the kSZ τ outside the hole on the same spectroscopic objects with one
> filter (hence a temperature), the spread of lensing-matched mock samples carried as the systematic, the validation
> chain, and the comparison at 5–15′ with no dust model.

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
- Do not claim a pressure or temperature deficit inside the haloes, or a constraint on feedback models (added
  2026-12-17, decision U49). With the v2 filter this work reproduces a small-scale deficit of the size reported
  (0.30–0.45), where the y maps are contaminated; once the centre is masked on both sides, what remains is not
  distinguishable from the freedom in the mock sample. The paper can say that the small-scale deficit is not established
  by these data; it cannot say that it is absent.
- Do not claim the first tSZ + kSZ temperature (Schaan et al. 2021) or the first DESI spectroscopic tSZ stack
  (Moore et al. 2026).
- State which simulation the "optical depth agrees" statement refers to, since the kSZ literature disagrees on
  the preferred FLAMINGO run.
- Discuss Moore et al.'s radio result: our radio-cleaned stacks (Figure 2) differ little from the full ones with the
  v2 filter, but under the central-hole v2 filter the NVSS cut lowers the LRG 1 y by 5.3σ (section 4.5), and that was a
  single NVSS-based cut.
- Amodeo et al. found the simulations too low at large radii for CMASS; at 5–15′ our LRG 1 and BGS agree with the
  simulations (section 5.6). The two should be set side by side (reworded 2026-12-17).
- Kadir et al.'s mask and satellite-fraction sensitivities are the same levers as our section 5.4. At a fixed sample, our
  removal of galaxies near massive hosts takes 36% of the simulated y, the same order as their 40%; once the sample is
  refitted to the lensing after the cut, the effect of the cluster mask falls to 3–12%. The comparison should be made
  explicit.

---

## 2. Data

> **Summary.** DESI Y3 spectroscopic LRG (four redshift bins) and BGS, 0.3–2.2 million galaxies per sample, exactly the
> objects and mask of the f_gas paper's kSZ measurement; about 73% of them are stacked at 1–6′ and 16.5% at 5–15′. ACT
> DR6 Compton-y maps (nine variants), ACT+Planck 90/150/220 GHz maps, Planck 353–857 GHz for the dust. Lensing v2.1 from
> HSC, also in stellar-mass bins and dust-proxy groups. Five hydrodynamical simulations, four in most comparisons.

**Galaxies.** The stacked objects are those of the production kSZ measurement: its catalogues, from which sources and
clusters were already masked, and its stacking mask ("the kSZ mask": the ACT mask with the Galactic cut and the point-source,
extended-source and cluster holes). The filters drop any object with a masked pixel inside their outermost radius, so the number stacked depends
on the filter's reach:

| Sample | Redshift | Catalogue | Stacked, 1–6′ filters | Stacked, 5–15′ apertures | Simulation snapshot |
|---|---|---|---|---|---|
| LRG 1 | 0.40–0.60 | 597,109 | 436,690 | 98,458 (16.5%) | z = 0.5 |
| LRG 2 | 0.60–0.80 | 918,354 | 671,923 | 151,002 (16.4%) | 0.75 |
| LRG 3 | 0.80–0.95 | 731,638 | 535,470 | 121,106 (16.6%) | 1.0 |
| LRG 4 | 0.95–1.10 | 297,823 | 218,030 | 48,871 (16.4%) | 1.0 |
| BGS | 0.01–0.50 | 2,224,546 | 1,633,126 | 373,054 (16.8%) | 0.30 (FLAMINGO), 0.26 (TNG) |

The 1–6′ count is the same for every 1–6′ filter (73% of the catalogue for LRG 1), and the 5–15′ count the same for every
aperture filter: an object is kept at 5–15′ only if no masked pixel lies within 21.2′ (√2 × 15′), so these are the objects
far from every masked cluster, bright source and the Galactic cut. They may therefore under-represent dense environments
and radio- or infrared-bright galaxies; whether that raises or lowers their y relative to the full sample is not known and
has not been tested.

**Subsamples.**
- *Stellar mass* (photometric for LRG, CIGALE for BGS): thirds, and six bins at the percentiles 0–20–40–60–80–90–100 among
  objects with a positive stellar mass.
- *Lensing subsamples:* the galaxies with HSC source pairs (8.7–9.0% of each sample) and with DES Y3 pairs (18.5% of LRG 1,
  17.3% of BGS).
- *Radio-clean:* no NVSS source within 1′ (92–94% of the stacked objects).
- *Dust and star-formation proxies (LRG only):* from the DESI DR2 FastSpecFit value-added catalogue (`loa` v2.0), the 4000 Å
  break Dn4000 (measured and from the continuum model; high = old) and the WISE flux ratio W3/W1 (12 μm over 3.4 μm; high =
  more warm dust). Groups (halves; Dn4000 also quartiles) are ranked inside 40 stellar-mass cells × 5 redshift slices, so
  they share their stellar-mass and redshift distributions to within 0.014 dex and 0.0007. BGS is excluded: its catalogues
  carry no identifier to match the spectroscopic catalogue.

**Maps.** ACT DR6.02 NILC Compton-y maps at a 1.6′ beam: the fiducial map and eight that deproject the CIB (at β = 1.6,
T = 24 K: "the CIB-deprojected map" below; and at β = 1.2, 1.6, 1.8 for T = 10.7 K) or the CIB and its first derivative in β
("moment-deprojected", four maps). ACT+Planck night coadds at f090, f150 and f220, source-free, tapered to a common
effective beam of 1.88′. Planck PR3 HFI at 353, 545 and 857 GHz, reprojected to the ACT geometry (not source-subtracted). The
kSZ uses the CMB temperature map of the production analysis, an internal-linear-combination map ("the hILC map").

**Masks.** Both masks cut holes of about 6′ radius at ACT clusters (88% of the ACT DR5 clusters in the footprint). The
simulated samples model only these cluster holes (section 3.8), not the point-source and extended-source holes that remove
most of the objects at 5–15′.

**Random positions.** Two disjoint sets, together five times the data. Every tSZ number is data minus random; the 1–6′
stacks use both sets, the 5–15′ stacks one (equal to the data in number).

**Lensing.** HSC Y3, lensing v2.1 (no DESI completeness weights on either probe), ΔΣ in comoving M☉/pc² through the v2
filter's bins; in stellar-mass thirds (a separate lensing run per third); in the six stellar-mass bins and the dust-proxy
groups as rows of the existing lensing tables, with a joint jackknife across groups. In that six-bin product the radial bins
are fixed in comoving units at the parent sample's mean redshift, while each mass bin has its own mean redshift: the radii
are off by 0.4–1.0% for LRG 1 but by 5–24% for BGS, so **the BGS six-bin lensing is provisional**; the exact version needs
about 410 GB of new tables (Appendix A). Only the 9% of lenses with HSC pairs enter the group lensing. The lensing
constrains the mock samples below 6.3′ only.

**Simulations.** FLAMINGO L1_m9 (fiducial), fgas−8σ and Jet fgas−4σ (1 Gpc boxes), IllustrisTNG300-1 and Illustris-1, with
y, τ and total-matter maps. All five enter the first comparison of temperatures and profiles (section 5.1; Illustris-1 has
210 LRG 1 haloes and is too noisy for subsamples); the mock-sample, central-hole, stellar-mass and wide-aperture comparisons
use the three FLAMINGO runs and TNG300-1. SIMBA was left out because its electron abundance biases temperatures about 14%
high.

---

## 3. Methods

> **Summary.** Four filters: the v2 filter and its central-hole version at 1–6′, the compensated aperture (CAP) and its
> central-hole version at 5–15′; the holes remove a source at the galaxy to 0.1–4% at the y maps' beam. Two routes to y
> (y maps; a tSZ + dust fit to three bands). τ from the velocity-weighted kSZ; T_eff from tSZ over kSZ. Jackknife errors.
> The same filters on the simulations, with mock galaxy samples chosen to fit the lensing, in several variants.

### 3.1 The v2 filter (`DSigma_lensing`)

With M(<R) the projected signal within R and Σ(R) the mean at R, the v2 filter averages

  ΔΣ(R) = M(<R) / (π R²) − Σ(R)

over each lensing bin [a, b] with the area weight 2πR dR, on 0.25′ stamps: nine bins with centres R0 = 1.0, 1.625, 2.25,
2.875, …, 6.0′ (edges 0.74, 1.35, 1.96, 2.59, 3.19, …, 6.34′). Applied to a y map it gives ⟨Δy⟩, a dimensionless
difference of mean Compton-y built as ΔΣ is built from Σ; applied to the kSZ it gives ⟨Δτ⟩. It is compensated, so a galaxy
next to a massive neighbour can contribute negatively. Each bin has constant weight inside its inner edge, so a source at the
galaxy enters every bin, falling roughly as 1/R². **All quoted sums are over the six bins R0 ≥ 2.875′**: the three inner
bins (R0 = 1.0, 1.625, 2.25′) are left out of every sum, and the innermost of them is negative on the fiducial map in
every sample, the two innermost in LRG 1, LRG 2 and BGS (dust-dominated; corrected 2026-12-17, Appendix D).

### 3.2 The central-hole v2 filter (`DSigma_lensing_hole`)

It replaces the mean inside R by the mean over the annulus r_h < r < R:

  ΔΣ_h(R) = [M(<R) − M(<r_h)] / (π (R² − r_h²)) − Σ(R),  R > r_h,

averaged over the same lensing bins. It is compensated at every R, gives exactly zero weight inside r_h, equals the v2
filter at r_h = 0, and stacks the same objects (unit-tested). The hole sits at a lensing bin edge: 1.96′ (primary) or
2.59′ (strict). It exists to test whether a negative CIB or dust residual at the galaxy mimics a tSZ deficit: such a source
is removed whatever its spectrum. Two derived quantities are used below: the **fraction kept** (hole-filter sum over
v2-filter sum, same map and objects) and the **inner part** (v2-filter sum minus hole-filter sum over the same six bins:
the part of the outer-bin signal that comes from inside the hole; not a stack of the inner bins). The lensing keeps the v2
filter: the hole's kernel on ΔΣ is not flat inside the lensing bins, so an exact hole-filter lensing would need finer bins.

### 3.3 The CAP (`diskring`) and the central-hole CAP (`diskring_hole`)

The CAP at aperture R is the integral over the disc r ≤ R minus the area-matched ring R < r ≤ √2 R, an aperture flux in map
unit × sr (10⁻¹² sr = 1.18 × 10⁻⁵ arcmin²). The central-hole CAP is

  CAP_h(R) = ∫_{r_h < r ≤ R} f d²r − (N_ann / N_ring) ∫_{R < r ≤ √(2R² − r_h²)} f d²r,

with N_ann and N_ring the numbers of stamp pixels in the annulus and in the ring (so the weights sum to zero exactly), and
the same two hole radii as above. Apertures R = 5, 7, 9, 11, 13 and 15′ on the maps at native resolution, with no dust
model; the three filters are computed in one pass and keep the same objects. Smoothing to the 5′ Planck beam (section 5.6)
spreads a central source into every aperture; at native resolution and with a hole a central source cannot reach them.
Only ratios (data over simulation, fractions kept) are compared with the 1–6′ filters.

### 3.4 What a point source leaves, and what the radii are in physical units

A unit source at the galaxy, convolved with a Gaussian beam and passed through the stamp path, as the fraction of the
no-hole filter's response that each hole keeps:

| Filter | Beam | 1.96′ hole | 2.59′ hole |
|---|---|---|---|
| Central-hole v2 filter, R0 = 2.875′ (6′) | 1.6′ (y maps) | 0.040 (0.026) | 0.0029 (0.0017) |
| Central-hole v2 filter, R0 = 2.875′ | 1.88′ (tapered bands) | 0.095 | 0.012 |
| Central-hole CAP, every R | 1.6′ | 0.022 | 0.0012 |
| Central-hole CAP, every R | 1.88′ | 0.059 | 0.0067 |

The data and simulation stamp paths agree to about 1%. A hole removes a source confined to the galaxy, not extended emission
from satellites, neighbours or a clustered CIB term beyond r_h.

**Angular radii in kpc** (derived for this document: astropy Planck 2018 flat ΛCDM, at each sample's lensing mean redshift;
physical / comoving):

| Sample | z | 2′ | 6′ | 15′ |
|---|---|---|---|---|
| LRG 1 | 0.51 | 763 / 1,152 | 2,288 / 3,455 | 5,721 / 8,637 |
| LRG 2 | 0.71 | 886 / 1,511 | 2,657 / 4,532 | 6,642 / 11,331 |
| LRG 3 | 0.87 | 952 / 1,779 | 2,855 / 5,336 | 7,137 / 13,341 |
| LRG 4 | 1.01 | 990 / 1,987 | 2,969 / 5,961 | 7,422 / 14,903 |
| BGS | 0.26 | 501 / 633 | 1,504 / 1,899 | 3,761 / 4,746 |

In the simulations half of the stacked lensing of LRG 1 comes from hosts above M500c = 10^13.43 M☉ and half of the stacked y
from hosts above 10^14.04 M☉ (section 5.4); their R500c at z = 0.5 are 387 and 617 kpc physical, 1.0′ and 1.6′ (derived).
So **the 1.96′ hole removes the whole halo out to about R500c of the hosts that dominate y** (and about twice R500c of the
typical lensing host), not only a core; at 1.6′ the beam alone is comparable.

### 3.5 Two routes to y

- *The y maps:* stack the NILC maps. Headlines use the fiducial map; the CIB-deprojected map is carried throughout.
- *The three-band fit:* stack f090, f150 and f220 at a common beam and fit each bin as tSZ plus one modified blackbody,
  d_b = a_b y + g_b(β, T_d) D. The 220 GHz band, where the tSZ vanishes, is the lever. Variants: β free at T_d = 20 K, or
  (β, T_d) fixed to a fit that adds Planck 353–857 GHz at 5′ ("the six-band spectrum"), or to a fit on the dust-dominated
  bands only (section 5.5).

### 3.6 kSZ, τ and the temperature

τ = T_kSZ / (r_V T_CMB v_los / c), with v_los = 300 km/s and r_V = 0.65 (LRG), 0.64 (BGS), the f_gas paper's constants; r_V
is the correlation coefficient between the reconstructed and the true line-of-sight velocity. T_kSZ is the production
velocity-weighted estimator on the hILC map. The estimator removes a mean line-of-sight velocity before weighting; if the
stacked objects keep a mean velocity v̄ and the filtered temperature a mean T̄, the stack picks up a term N v̄ T̄ that is not
kSZ. The **velocity-shuffle null** tests for it: the velocities are shuffled among the objects, so the true kSZ averages out
and the mean of the shuffled stacks should be zero. Two choices are carried: for a subsample, remove the whole catalogue's
mean velocity or the subsample's own (open until 2026-12-17; for the paper decision U52 keeps the f_gas paper's
conventions and quotes the dependence as a systematic); and zero the velocities once over the catalogue (the BGS production
convention), per Galactic cap, per cap and redshift slice, or over the stacked objects themselves (section 5.7).

k_B T_eff = θ m_e c² with θ = ⟨Δy⟩/⟨Δτ⟩, estimated two ways over R0 ≥ 2.875′: a profile-likelihood fit of θ to both profiles
with both covariances (the default for the quoted temperatures) and the plain ratio of sums. A **fit guard** draws a
temperature only where the fit is usable: θ > 0 and a closed Δχ² = 1 interval. It does not test goodness of fit. T_eff
scales linearly with r_V.

### 3.7 Errors

Jackknife over k-means sky patches: 100 for the 1–6′ stacks, 200 for the stellar-mass-bin test, the Planck fit and the
5–15′ apertures. Covariances are joint across maps, bins, filters and subsamples where a ratio or fit needs it, with the
Hartlap factor wherever a jackknife covariance is inverted. The object bootstrap underestimates the tSZ errors by up to 40%;
on the summed τ the jackknife is 1.25–1.35 times the bootstrap at 1–6′ and 1.5–1.9 times at 5–15′. Data over simulation
carries the data jackknife and a 1,000-resample halo bootstrap of the simulation in quadrature.

### 3.8 Simulations and mock samples

The simulated y and τ maps are smoothed with the 1.6′ beam and passed through the same filters on the same 0.25′ stamps;
the total-matter map gives the simulated lensing. The beam cancels in y/τ to 1–2%. Three simulated optical depths appear:
the *direct τ* (the stack of the τ map; the default), the *kSZ-style τ* (the simulated kSZ map weighted by each mock
galaxy's true velocity) and the *data-like τ* (weighted by velocities reconstructed from the mock galaxies, as DESI does).

Mock galaxies are drawn from each simulation's haloes and subhaloes in several ways (code name in brackets):
- **the sample at the f_gas paper's density** (`paper`): stellar-mass abundance matching at the number density of the f_gas
  paper's simulation curves (5 × 10⁻⁴ for LRG, 10⁻³ for BGS, in (Mpc/h)⁻³); not fitted to the lensing.
- **the standard lensing-calibrated sample** (`lensfit`): the same abundance matching at the number density that fits the
  full-sample lensing.
- **variants of it, each refitted to the lensing:** 0.2 dex stellar-mass scatter (`scatter0.2`); host (friends-of-friends)
  mass capped at 2 × 10¹⁴ or 10¹⁴ M☉/h (`cap2e14`, `cap1e14`); centrals only (`centrals`); in the mass-tail test also 0.4
  dex scatter, doubled satellites and M500c caps (Appendix B).
- **the data's cluster mask** (`mask_*`): galaxies within 12.3′ of the ACT-masked clusters (the reach of the 1–6′ filters)
  dropped, then the density refitted to the lensing; and **the wide-aperture cluster mask** (`widemask_*`): from that masked
  sample, every further galaxy within 27.2′ of the same clusters dropped (the data's rule at 5–15′), without a second refit
  (it changes the simulated lensing by at most 2.1%).
- **an HOD:** the Yuan et al. 2024 (arXiv:2306.06314) LRG HOD as published (`hod`, with parameter variants), and **the HOD
  fitted to the lensing** (`hod_fit`), with one host-mass offset fitted to lensing v2.1 (−0.39 dex for LRG 1, which raises
  the number density from 5.3 × 10⁻⁴ to 1.5 × 10⁻³ (h/Mpc)³ and the satellite fraction from 0.11 to 0.15). No HOD for BGS.

The fourteen LRG 1 samples of the stellar-mass test are listed in Appendix B. A sample is **lensing-consistent** if it is
fitted to the lensing, lies within Δχ² = 1 of the best fit of every family it belongs to (a family is a set of samples that
differ in one ingredient: scatter, satellite weighting, host-mass cap, M500c cap, mask), and has a simulated τ within the
data's 1σ. For LRG 2–3 no sample passes the τ criterion and the lensing criteria alone are used ("lensing-only"). **LRG 4 has
no lensing-calibrated sample** (every one fails the lensing fit, PTE about 0.002). For BGS the standard sample fits the
lensing, but the capped and centrals-only samples fit it better by more than Δχ² = 1, so it is outside the
lensing-consistent set; that, and not a failed lensing fit, is what "excluded by the lensing" means wherever this document
says it of a calibrated sample (reworded 2026-12-17). The BGS consistent samples (FLAMINGO L1_m9) are the centrals-only,
the 2 × 10¹⁴-capped masked and the 10¹⁴-capped ones. By decision U55 (2026-12-17) the standard sample (`lensfit`) is the
reference of the paper for every sample, BGS included, with the range over the lensing-allowed samples beside it.

### 3.9 The test across stellar-mass bins

**The offset model**, proposed as a test for a contamination of y that does not depend on mass: across stellar-mass bins k,

  data_k = α sim_k − c,

with α a common scale factor and c a term common to every bin. c > 0 means the data lie below α × simulation by the same
amount in every bin, as a uniform negative contamination of y would give, and also as a mock sample whose low-mass bins are
too massive would give. It is fitted on the six bins (the thirds as a cross-check) with the joint jackknife across bins
plus the simulation bootstrap and its goodness of fit; to y on both maps, each band, the three-band y, τ and the lensing
(where dust cannot enter), for each mock sample, under the v2 filter and the central-hole v2 filter. c/full is c over the
full sample's sum of the same tracer. Alongside it: the model without offset and a multiplicative trend
(data_k = α S_piv (sim_k/S_piv)^γ). The three bands are also fitted jointly, and their three offsets split into a
tSZ-shaped part c_y and a dust-shaped part D (in μK at 220 GHz) with the dust spectrum fixed to the six-band fit.

---
## 4. Results I: the measurement

> **Summary.** The tSZ is detected in all five samples, scales with stellar mass as tSZ should while the 220 GHz signal
> does not, and agrees between the y maps and the three-band fit for LRG bins 1, 3 and 4. A central hole changes the data
> more than it changes a tSZ profile: it removes most of the 220 GHz signal and keeps 0.58–0.67 of the LRG y; for BGS it
> *raises* the fiducial-map y. At 5–15′ only LRG 1 and BGS are detected (5–7σ), and the two y maps differ there by 4–5σ.
> y over τ with the v2 filter gives 0.39–0.49 keV for LRG bins 1, 3 and 4, a number that includes the contaminated centre
> and is not interpreted. Added 2026-12-17 (section 4.8): the centre is masked because the y maps are not trustworthy
> there; outside the 1.96′ hole the tSZ is detected at 6.7–12.4σ, and the two y maps change order.

### 4.1 Detection and profiles

> **Summary.** 7.0–14.3σ per sample with the v2 filter on the fiducial y map; the innermost bin is negative in every sample (the two innermost in
> LRG 1, LRG 2 and BGS; corrected 2026-12-17), dust-dominated.

With the v2 filter (`DSigma_lensing`), over R0 ≥ 2.875′, data minus both random sets, fiducial y map: the summed y is
1.45, 1.30, 1.07, 1.23 and 0.41 × 10⁻⁷ (LRG 1–4, BGS), with a signal-to-noise of the plain sum (jackknife, 100 patches) of
**14.0, 14.3, 11.0, 7.5 and 7.0σ**. These are the stacks of every comparison below, and the significances quoted from here
on. The same stacks give 14.8, 14.8, 12.0, 8.7 and 11.0σ as √χ² against zero over the six bins (Hartlap factor), a
statistic that does not require the bins to add up; the two differ most for BGS, whose first outer bin is near zero (section
4.5). The innermost bin (R0 = 1.0′) is negative on the fiducial map in every sample, and the second (1.625′) in LRG 1, LRG 2
and BGS (corrected 2026-12-17): dust, concentrated where
this filter puts a central source.

![y profiles by route](tsz_project_summary_figs/fig01_profiles_routes.png)

*Figure 1. ⟨Δy⟩ against R0 for the five samples. Top: the fiducial y map (blue) and the CIB-deprojected map (orange).
Bottom: y from the three-band fit. Errors: jackknife. The thing to take: the routes converge beyond about 3′ for the LRG
bins, and BGS is foreground-dominated inside 3′ on every map.*

### 4.2 Is it tSZ?

> **Summary.** The y amplitude follows stellar mass; the 220 GHz signal does not. Every number is data minus random,
> because the random-position null fails at 220 GHz.

Across the stellar-mass thirds of LRG bin 1 the y amplitude is 0.32, 0.47 and 2.2 times the full sample's, on the y maps
and at 90 GHz alike, while the 220 GHz amplitude stays at 1.1, 0.9 and 1.0. The other LRG bins show the same pattern. The
random-position null fails at 220 GHz (a survey-selection offset, also in the independent random set; the 220 GHz random
stack is negative at 1.1–4.6σ in every LRG bin), which is why everything is data minus random.

![y in stellar-mass thirds](tsz_project_summary_figs/fig02_mass_thirds_y.png)

*Figure 2. y profiles of the full samples (thick), a radio-cleaned version (no NVSS source within 1′), and the three
stellar-mass thirds (dashed). Errors: jackknife. The thing to take: the highest third carries most of the signal, and the
radio cut changes the v2-filter profiles little.*

### 4.3 The two routes to y and the family of y maps

> **Summary.** At one beam the three-band y agrees with the fiducial y map within about 10% for LRG 1, 3 and 4, not for
> LRG 2 and BGS. The CIB-deprojected map gives 4–11% more y than the fiducial one; maps that also deproject the first
> moment of the dust spectrum (β ≥ 1.6) stay within 16% of it for the LRGs; the β = 1.2 and T = 10.7 K maps give less y.
> No map can be singled out on the data alone.

The three-band y over the fiducial y map at the same beam (two beam choices): 0.92 ± 0.12 / 1.08 ± 0.14 (LRG 1),
0.69 / 0.81 (LRG 2), 0.92 / 1.04 (LRG 3), 0.95 / 1.05 (LRG 4), 0.72 / 0.68 (BGS). Matching the beams of the three bands was
essential: it moved LRG 1's dust index from 2.6–2.7 to 1.8–1.9. The three-band fit fails for BGS (χ² 87 for 9 degrees of
freedom with the six-band dust spectrum; β at the edge of its grid when free), so the BGS three-band y is not used.

Each y map over the fiducial y (v2 filter, sums over R0 ≥ 2.875′, joint covariance):

| Map | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| CIB-deprojected, β = 1.6, 24 K | 1.075 ± 0.012 | 1.067 ± 0.011 | 1.070 ± 0.019 | 1.107 ± 0.026 | 1.041 ± 0.023 |
| CIB + first moment, β = 1.6, 24 K | 1.039 ± 0.074 | 1.024 ± 0.084 | 1.040 ± 0.107 | 1.134 ± 0.144 | 0.802 ± 0.140 |
| CIB + first moment, β = 1.6, 10.7 K | 0.958 ± 0.085 | 0.976 ± 0.096 | 0.996 ± 0.121 | 1.115 ± 0.161 | 0.626 ± 0.168 |
| CIB + first moment, β = 1.8, 10.7 K | 1.028 ± 0.080 | 1.025 ± 0.091 | 1.052 ± 0.114 | 1.156 ± 0.155 | 0.727 ± 0.157 |
| CIB + first moment, β = 1.2, 10.7 K | 0.639 ± 0.107 | 0.685 ± 0.114 | 0.673 ± 0.148 | 0.816 ± 0.182 | 0.128 ± 0.219 |
| CIB only, β = 1.6, 10.7 K | 0.645 ± 0.042 | 0.476 ± 0.054 | 0.446 ± 0.073 | 0.531 ± 0.098 | 0.288 ± 0.111 |

The two other CIB-only maps at 10.7 K (β = 1.2 and 1.8) are not in the source's over-fiducial table; together with the
β = 1.6 one they give 0.33–0.72 of the fiducial y over β = 1.2–1.8, and the moment deprojection at the same temperature
brings them back to about 1 for β ≥ 1.6. Per bin, the nine maps disagree with each other by 5–16 times the fiducial error
for LRG 1 (3.7–34.5 over all samples, the top in BGS; corrected 2026-12-14: the range was quoted without its sample).
The first row of the table (CIB-deprojected over fiducial) uses the first random set only; with both random sets, as the
other headline numbers, it is 1.074 ± 0.009, 1.070 ± 0.010, 1.075 ± 0.014, 1.108 ± 0.020 and 1.044 ± 0.020 (LRG 1–4, BGS;
`ymap_family.csv`, rows `random-s1+s2`; noted 2026-12-14).
The sources do not single out a credible deprojection spectrum: the deprojection set follows Moore et al. (β = 1.6 at 10.7
and 24 K), the β = 1.2 map is described as the one most exposed to dust (its random-position stack is positive in the outer
bins for all five random catalogues), and the moment maps have about three times the per-bin errors.

*Source: `tsz_followup_checks.md` section 1 (`$TSZ/ymap_family/ymap_family.csv`); the route comparison from the
tSZ/kSZ ratio results.*

**What it cannot show.** A NILC map deprojects a spectrum on the whole sky, not the stacked galaxies' own; the moment maps
are noisier (1.3–1.6 times the summed error for LRG 1), so a shift of 10% or less is not excluded; no stellar-mass thirds
exist on the moment maps.

### 4.4 The lensing subsamples

> **Summary.** On the HSC lensing galaxies the tSZ amplitude agrees with the full sample's, except LRG 2 (2.4σ low).

On the HSC galaxies the tSZ is detected at 4.2, 1.6, 3.6, 3.4 and 2.8σ (LRG 1–4, BGS), with amplitudes relative to the full
sample of 1.03 ± 0.27, 0.34 ± 0.27, 1.19 ± 0.42, 1.63 ± 0.60 and 0.67 ± 0.34. On the DES galaxies both tSZ and kSZ reach
4–5σ per sample.

![DES subsample S/N](tsz_project_summary_figs/fig14_des_subsample_snr.png)

*Figure 3. Signal-to-noise on the DES-paired subsample per map, against what the full sample's amplitude predicts (black
ticks). The thing to take: the subsample behaves like the full sample.*

### 4.5 What a central hole does to the data

> **Summary.** In the LRG bins the 1.96′ hole keeps 0.58–0.67 of the fiducial-map y, 0.44–0.55 of the CIB-deprojected y,
> 0.09–0.32 of the 220 GHz signal, and half of the LRG 1 τ. In BGS it keeps *more* fiducial-map y than the filter without a
> hole (1.30): the part it removes is negative at 5.9σ, while the 220 GHz signal lies entirely inside the hole. A
> radio-clean cut lowers the hole-filter y (5.3σ in LRG 1, 6.1σ in BGS). Added 2026-12-17 (decision U49): these are the
> evidence that the y maps are contaminated within about 2′ of the galaxies, which is why the centre is masked; the
> numbers from inside the hole are not interpreted.

The central-hole v2 filter (`DSigma_lensing_hole`) on the data, sums over R0 ≥ 2.875′. Fraction kept (hole sum over
v2-filter sum; errors from the joint jackknife of the filters, which includes their strong correlation):

| Sample | y, fiducial: 1.96′ / 2.59′ | y, CIB-deprojected: 1.96′ / 2.59′ | 220 GHz: 1.96′ | τ: 1.96′ |
|---|---|---|---|---|
| LRG 1 | 0.669 ± 0.019 / 0.390 ± 0.023 | 0.548 ± 0.024 / 0.299 ± 0.027 | 0.285 ± 0.054 | 0.50 ± 0.10 (denominator 2.9σ) |
| LRG 2 | 0.635 ± 0.018 / 0.393 ± 0.024 | 0.521 ± 0.022 / 0.337 ± 0.026 | 0.322 ± 0.050 | not quotable |
| LRG 3 | 0.581 ± 0.031 / 0.314 ± 0.036 | 0.438 ± 0.037 / 0.240 ± 0.041 | 0.182 ± 0.094 | 0.52 ± 0.10 (denominator 2.6σ) |
| LRG 4 | 0.623 ± 0.031 / 0.423 ± 0.043 | 0.507 ± 0.037 / 0.329 ± 0.044 | 0.089 ± 0.175 | not meaningful |
| BGS | 1.296 ± 0.086 / 0.855 ± 0.064 | 0.947 ± 0.050 / 0.650 ± 0.050 | 0.008 ± 0.075 | 0.643 ± 0.041 |

- **The ordering is the same in every LRG bin:** the dust band keeps the least, the CIB-deprojected y 0.11–0.14 less than
  the fiducial y, and 90 GHz about as much as the fiducial y. Under the v2 filter the CIB-deprojected y is the larger of the
  two maps; under both holes the fiducial y is (section 5.5).
- **The 220 GHz signal falls by a factor 3.1–11** (LRG 1: 1.25 ± 0.13 → 0.36 ± 0.10 μK) and is consistent with zero for
  LRG 3–4; what remains, 0.16–0.38 μK in LRG 1–3, is comparable to the random-position term at 220 GHz.
- **Signal-to-noise.** The hole loses signal faster than noise in the LRGs (LRG 1: 14.0σ → 12.4σ and 9.6σ); for BGS it
  rises (7.0σ → 11.6σ and 10.1σ).
- **BGS.** The part removed by the 1.96′ hole on the fiducial map is −1.21 ± 0.20 × 10⁻⁸ (5.9σ), against +0.23 ± 0.23 ×
  10⁻⁸ on the CIB-deprojected map. The v2-filter y in the first outer bin is −0.96 ± 1.0 × 10⁻⁹, against 6.1 ± 0.8 × 10⁻⁹
  under the hole; by 6′ the two filters agree. The 220 GHz signal falls from 0.654 ± 0.069 μK (9.5σ) to 0.005 ± 0.049 μK,
  while the 90 and 150 GHz stacks become more negative (150 GHz: −0.059 ± 0.043 → −0.166 ± 0.034 μK), as a positive dust
  term inside the hole that offsets the tSZ decrement would make them. The random stack is 0.18 of the BGS v2-filter sum,
  and without radio sources the fraction kept falls to 1.095 ± 0.055, so the fraction above 1 depends on both.
- **Radio-clean objects** (no NVSS source within 1′). The cut leaves the v2-filter y nearly unchanged (LRG 1: −1.9σ; BGS
  +1.4σ) but *lowers* the hole-filter y: LRG 1 by 1.26 ± 0.24 × 10⁻⁸ (5.3σ; 4.7σ under the 2.59′ hole), LRG 2 by 2.8σ, LRG
  3–4 by 1.5–1.7σ, BGS by 6.1σ. The removed objects carry more y outside 1.96′ than the average object. *My reading, not
  tested:* radio-loud galaxies sit in more massive haloes; under the v2 filter their extra tSZ and their central radio
  decrement roughly cancel, under the hole only the extra tSZ remains.
- **The wider radio cut (added 2026-12-14).** With the criterion of Moore et al. 2026 (no NVSS source within 2.1′), the cut
  applied to the data and to both random sets alike, 19.5–21.1% of the stacked galaxies are removed against 17.5–17.7% of
  the random positions: most removals are chance alignments. The y falls, as with the 1′ cut and further. Change relative
  to the full sample's y, fiducial map, sums over R0 ≥ 2.875′ (joint-jackknife significance of the difference):

  | Sample | v2 filter, 1′ cut | v2 filter, 2.1′ cut | 1.96′ hole, 1′ cut | 1.96′ hole, 2.1′ cut |
  |---|---|---|---|---|
  | LRG 1 | −4% (−1.9σ) | −13% (−3.0σ) | −13% (−5.3σ) | −22% (−4.5σ) |
  | LRG 2 | 0% (+0.1σ) | −4% (−1.4σ) | −6% (−2.8σ) | −11% (−2.8σ) |
  | LRG 3 | +3% (+1.3σ) | −4% (−0.8σ) | −6% (−1.7σ) | −16% (−2.4σ) |
  | LRG 4 | +1% (+0.2σ) | −3% (−0.6σ) | −5% (−1.5σ) | −9% (−1.3σ) |
  | BGS | +5% (+1.4σ) | −4% (−0.6σ) | −12% (−6.1σ) | −18% (−4.9σ) |

  The CIB-deprojected map gives the same (LRG 1: −12% and −27%), and so does the 90 GHz band, whose LRG 1 signal shrinks
  by 19% (1.9σ) with the v2 filter and 35% (2.7σ) under the 1.96′ hole. **The sign depends on the random correction:**
  with the full sample's randoms the same 2.1′ cut would *raise* the v2-filter y by 5.3, 10.3, 9.7, 6.9 and 16.3σ (LRG 1–4,
  BGS), because the cut changes the stack at random positions too (cut minus uncut randoms: 19–24σ with the v2 filter).
  Moore et al. report an upward shift of their 90 GHz signal with this cut; how their analysis treats the random
  positions was not checked here and must be read in their paper before the two results are compared. *Source:
  `checks/tsz_radio21_check.py` on `tsz` (`$TSZ/radio21/compare/{differences,sums,sample_stats}.csv`; stacks
  `$TSZ/stacks/radio21_*`, job 63199405).*

![BGS profiles under the three filters](tsz_project_summary_figs/fig17_hole_profiles_BGS.png)

*Figure 4. BGS, data minus random, bins R0 ≥ 2.875′: the v2 filter (blue), the central-hole v2 filter at 1.96′ (orange) and
2.59′ (green), jackknife errors. Panels: y on the fiducial and CIB-deprojected maps (10⁻⁸), the 90, 150 and 220 GHz bands
(μK), the three-band y (a fit that fails for BGS; 10⁻⁸) and τ (10⁻⁵). The thing to take: on the fiducial map the v2-filter y
at 2.875′ is about zero while the 1.96′-hole y is positive, and the 220 GHz signal vanishes under both holes.*

*Source: `tsz_hole_filter_results.md` sections 2.3, 4.1–4.6 (`$TSZ/hole/compare/data_sums.csv`, `retained_data.csv`).*

**What it cannot show.** A fraction kept cannot by itself tell a y suppressed inside 2′ (a foreground, or a genuine lower
pressure there) from a y profile broader than expected (under decision U49 of 2026-12-17 the project does not choose
between them: the centre is not interpreted). Extended dust
beyond the hole enters the annulus. A BGS fraction above 1 measures a negative contribution from inside the hole together
with the tSZ. The LRG τ fractions have v2-filter denominators below 3σ. The three-band hole rows are at a 1.88′ beam, where a
central source leaks 0.095 past the 1.96′ hole.

### 4.6 Wide apertures in the data, 5–15′

> **Summary.** At ACT resolution, keeping 16.5% of the objects, the CAP detects LRG 1 at 5.4σ and BGS at 5.9σ on the
> fiducial map; LRG 2–4 are below 3σ. The 1.96′ hole keeps 0.84 of the LRG 1 y and 0.92 of the BGS y. τ is not detected.
> The CIB-deprojected y exceeds the fiducial y by 4–5σ in every LRG bin (by 27–65% of the fiducial y in LRG 1–3), from
> scales beyond 5′; at random positions the two maps agree, so the difference is tied to the galaxies (added 2026-11-30).

The CAP (`diskring`) and the central-hole CAP (`diskring_hole`), R = 5–15′, native resolution, data minus one random set,
200-patch jackknife. Sums over the six apertures, 10⁻¹² sr:

| Sample | Map | CAP | 1.96′ hole | 2.59′ hole | Fraction kept, 1.96′ |
|---|---|---|---|---|---|
| LRG 1 | fiducial | 3.64 ± 0.68 (5.4σ) | 3.06 ± 0.64 | 2.71 ± 0.61 | 0.840 ± 0.027 |
| LRG 1 | CIB-deprojected | 4.62 ± 0.72 (6.4σ) | 3.91 ± 0.68 | 3.55 ± 0.64 | 0.846 ± 0.021 |
| LRG 2 | fiducial | 1.38 ± 0.54 (2.6σ) | 0.99 ± 0.51 | 0.79 ± 0.49 | (low S/N) |
| LRG 3 | fiducial | 1.69 ± 0.63 (2.7σ) | 1.31 ± 0.58 | 1.12 ± 0.56 | (low S/N) |
| LRG 4 | fiducial | 0.55 ± 0.93 (0.6σ) | 0.13 ± 0.88 | −0.08 ± 0.84 | – |
| BGS | fiducial | 2.02 ± 0.34 (5.9σ) | 1.85 ± 0.32 | 1.65 ± 0.31 | 0.916 ± 0.020 |
| BGS | CIB-deprojected | 2.43 ± 0.37 (6.6σ) | 2.18 ± 0.34 | 1.99 ± 0.32 | 0.898 ± 0.017 |

- On the CIB-deprojected map LRG 2–4 reach 4.1σ, 4.2σ and 2.2σ. The LRG 1 CAP grows from 1.94 ± 0.50 to
  10.51 ± 2.76 × 10⁻¹³ sr between R = 5′ and 15′.
- **τ is not detected** in any sample (|S/N| ≤ 1.9), so there is no τ or temperature at 5–15′.
- **The three-band y is not usable** here: the three bands move together (all negative in LRG 1, 220 GHz included; all
  positive in LRG 3 and BGS), a common offset read as primary CMB, which a fit with no CMB term absorbs.
- **The two y maps.** CIB-deprojected minus fiducial, CAP sums: +0.98 ± 0.23 (4.2σ), +0.90 ± 0.21 (4.3σ), +1.08 ± 0.22
  (4.9σ), +1.60 ± 0.32 (5.0σ) and +0.40 ± 0.14 (2.9σ) × 10⁻¹² sr (LRG 1–4, BGS), that is +27%, +65%, +64%, +290% and +20% of
  the fiducial-map CAP (against 4–11% at 1–6′). The difference is consistent with zero at R = 5′ in LRG 1–4, jumps at R = 7′
  (5.5–6.3σ in each LRG bin), grows to 15′, and is not removed by the hole.
- **The two y maps at random positions (added 2026-11-30).** With paired errors (the two maps are correlated at 0.91–0.94
  at random positions), the summed difference at the `random-s1` positions is +0.07 ± 0.23, +0.14 ± 0.22, −0.03 ± 0.22,
  −0.27 ± 0.30 and −0.05 ± 0.22 × 10⁻¹² sr (LRG 1–4, BGS): the maps agree there, and the difference above is tied to the
  galaxy positions. Over the six apertures its χ² against zero is 11.5, 8.7, 5.3 and 4.1 for 6 in LRG 1–4, and 22.7 in BGS
  (probability 0.0009, although the BGS sum is consistent with zero). At galaxy positions the difference first exceeds 3σ
  at R = 7′ in every sample, with and without the holes; at the samples' mean redshifts that is 2.6, 3.0, 3.3, 3.4 and
  1.7 physical Mpc (LRG 1–4, BGS): one angle, not one physical scale.
- **The random-position term** (one set only) is within 2σ of zero everywhere but comparable to the signal in LRG 2–4.

*Source: `tsz_wide_hole_results.md` sections 2.2, 4.2, 5.1–5.5, 7.5 (`$TSZ/wide_hole/compare_widemask/data_sums.csv`,
`retained_data.csv`, `data_tau.csv`); the random-position comparison: `checks/tsz_ymap_diff_wide.py` on `tsz`
(`$TSZ/wide_hole/ymap_diff/diff_profiles.csv`, `chi2.csv`, `first_3sigma.csv`).*

**What it cannot show.** Which y map is right at these apertures (CIB clustered around the galaxies leaking negatively into
the fiducial map, or a residual of the deprojected map's own construction that correlates with the galaxies; an onset at
one angle in every redshift bin does not look like a halo-scale component, but true differential annuli were not
measured); anything about τ. Whether the 16.5% of objects kept are representative in y was open here and is tested in
section 5.6.

### 4.7 Temperature

> **Summary.** With the v2 filter, k_B T_eff = 0.39, 0.49 and 0.47 keV for LRG bins 1, 3 and 4 on the fiducial map
> (likelihood estimate; 0.48–0.61 keV on the CIB-deprojected map). These include the contaminated centre (section 4.5),
> so they are not read as gas temperatures (reworded 2026-12-17, decision U49). Under the 1.96′ hole LRG 1 gives
> 0.61 ± 0.33 keV (τ at 1.9σ) and BGS 0.41 ± 0.14 keV (τ at 3.3σ), the values the paper quotes (section 4.8). With the v2
> filter LRG 2 and BGS have no reliable value.

With the v2 filter over R0 ≥ 2.875′ the likelihood estimate is **0.39, 0.47, 0.49, 0.47 keV** for LRG bins 1–4 on the
fiducial map and 0.48, 0.54, 0.61, 0.57 keV on the CIB-deprojected map. LRG bin 2's kSZ profile falls to zero beyond 4′ and
its y and τ shapes disagree (PTE 7 × 10⁻⁴), so its value depends on the estimator and is not quoted.

**Plain ratio of sums, with and without the hole** (derived for this document from `$TSZ/hole/compare/data_sums.csv` and
`data_tau.csv`: m_e c² Σy / Στ over the same six bins, fiducial map; the y and τ errors are propagated as independent, since
their jackknives are not known to share patches):

| Sample | v2 filter | 1.96′ hole | τ significance (v2 filter / hole) |
|---|---|---|---|
| LRG 1 | 0.46 ± 0.16 keV | 0.61 ± 0.33 keV | 2.9σ / 1.9σ |
| LRG 3 | 0.41 ± 0.16 keV | 0.46 ± 0.26 keV | 2.6σ / 1.8σ |
| BGS | 0.21 ± 0.06 keV | 0.41 ± 0.13 keV | 3.9σ / 3.3σ |

The plain ratio and the likelihood estimate differ (LRG 1: 0.46 against 0.39 keV) because the likelihood weights the bins
by both covariances. Removing the central 1.96′ raises the LRG 1 and BGS ratios, but the LRG errors are too large to say
by how much (reworded 2026-12-17: the clause reading this as a central component that lowers y only is withdrawn). The BGS v2-filter value is a ratio of sums only: its
likelihood fit fails on the fiducial map (below).

**With a joint y–τ jackknife (added 2026-12-14).** The statement above that the two jackknives "are not known to share
patches" is superseded: the tSZ and kSZ stacks use the same 100 k-means patches (bit-identical centres), so the joint
covariance of y and τ can be formed. The summed y and τ are nearly uncorrelated (ρ = +0.07 and +0.05 for LRG 1 with the v2
filter and the 1.96′ hole, +0.04 and −0.01 for LRG 3, −0.21 and −0.14 for BGS), and the jackknife error of the ratio
itself is within 10% of the independent one:

| Sample | v2 filter | 1.96′ hole | 1.96′ hole minus v2 filter | Inner part (v2 filter minus 1.96′ hole, of y and of τ) |
|---|---|---|---|---|
| LRG 1 | 0.46 ± 0.16 keV | 0.61 ± 0.33 keV | +0.15 ± 0.17 keV | 0.30 ± 0.05 keV (τ at 6.0σ) |
| LRG 3 | 0.41 ± 0.16 keV | 0.46 ± 0.27 keV | +0.05 ± 0.11 keV | 0.36 ± 0.08 keV (τ at 4.8σ) |
| BGS | 0.21 ± 0.07 keV | 0.41 ± 0.14 keV | +0.21 ± 0.07 keV | negative (the inner y is negative) |

What changes is the difference between the two filters, which share most of their noise: its error falls from 0.37 to
0.17 keV for LRG 1 and from 0.14 to 0.07 keV for BGS. Removing the central 1.96′ therefore raises the BGS ratio of sums at
2.8σ, and does not change the LRG ones significantly. The profile-likelihood estimate with the joint 12 × 12 covariance
gives 0.38 keV (0.33–0.44) for LRG 1 with the v2 filter and 0.65 keV (0.52–0.84) under the hole; the LRG 1 inner-part fit
has χ² 24.6 for 5 (the y and τ shapes of the inner part disagree), and the BGS v2-filter fit stays unusable. For the full
sample, removing the stacked objects' own mean velocity instead of the catalogue's raises the summed τ by 1.9% (LRG 1) and
2.5% (LRG 3) (from the clean-room reproduction, Appendix D). *Source: `tsz_hole_teff_joint.py` on `tsz`
(`$TSZ/hole/teff_joint/{teff_sums,teff_fits,teff_diff}_r2.csv`).* The inner-part column of the table is kept as computed;
under decision U49 (2026-12-17) no temperature is formed from the inner y, which is the contaminated quantity, and that
column is not a result of the project.

**Stellar-mass thirds.** In every LRG bin but LRG 2 the highest third is 3–4 times hotter than the middle third (LRG 1:
0.74 against 0.17 keV). In the simulations at the f_gas paper's density the same split gives 1.49 against 1.01 keV (FLAMINGO
L1_m9; TNG300-1 1.30 against 0.96), so the data's steep trend with stellar mass is not in the simulations: data over
simulation is 0.14–0.18 for the middle third and 0.41–0.57 for the highest. It is the same mass dependence as the y step
of section 5.4.

**The fit guard** rejects, on the fiducial map, the BGS full sample (θ = −0.0111, interval open towards −∞), the lowest and
middle BGS thirds, and the lowest LRG 4 third. The one BGS value on that map is the highest third, 0.33 keV (0.27–0.40). The
guard does not test goodness of fit: on the CIB-deprojected map the BGS full sample passes at 0.24 keV (0.19–0.30) with
χ² 22.4 for 5 degrees of freedom (PTE 4.5 × 10⁻⁴), and the highest BGS third on the fiducial map passes with PTE 0.0027.

![y and scaled tau profiles](tsz_project_summary_figs/fig03_y_tau_profiles_fitguard.png)

*Figure 5. y (blue circles) and θτ (orange squares: the τ profile scaled by the fitted θ), in units of 10⁻⁸, against R0,
fiducial y map, data minus random. The grey band marks the six bins of the fit. Columns: the full sample and the three
stellar-mass thirds; rows: LRG 1–4, BGS; panel titles give k_B T_eff. Where the fit is not usable the orange points are left
out and the panel names the reason. The thing to take: the BGS y profile on this map is negative inside about 2.9′, and LRG
2's θτ falls to zero beyond about 4′.*

![Temperature of the data](tsz_project_summary_figs/fig24_teff_data.png)

*Figure 6. k_B T_eff (likelihood estimate, v2 filter, R0 ≥ 2.875′) with Δχ² = 1 intervals, on the fiducial (left) and
CIB-deprojected (right) y maps, for the full samples and the stellar-mass thirds. Colours and shapes: LRG 1–4 and BGS.
For the thirds, filled markers remove the third's own mean velocity and open ones the whole catalogue's; the choice was open
until decision U52 of 2026-12-17 (the two agree here). Black rings: fits that pass the guard but have PTE < 0.01. Fits that fail the guard are listed under
each panel. Source: `$TSZ/ksz_ratio/ksz_ratio_more_randoms.csv`; script `scratch/tsz_summary_figs/fig24_teff_data.py`. The
thing to take: the highest stellar-mass third is several times hotter than the lower two in LRG 1, 3 and 4, and BGS has no
usable temperature on the fiducial map except its highest third.*

*Source: `tsz_ratio_results.md` and `tsz_followup_checks.md` section 5; the simulated thirds from `tsz_sims_results.md`.*

**What it cannot show.** Anything about the gas inside the hole: the v2-filter values include the contaminated centre
(reworded 2026-12-17); the temperature scales linearly with r_V, which
the simulations bracket (0.60–0.71, section 5.2) but cannot fix for the real survey; the BGS kSZ depends on the velocity
zeroing at the 10% level (section 5.7); the guard removes failed fits, not poor ones.

### 4.8 Outside the hole: detection, the two y maps, the temperature (added 2026-12-17)

> **Summary.** The numbers the paper leads with, all from `docs/tsz_paper_outline.md` section 4. Outside the 1.96′ hole
> the tSZ is detected at 12.4, 12.2, 8.3, 6.7 and 11.6σ on the fiducial map (LRG 1–4, BGS). There the CIB-deprojected map
> gives 10–24% less y than the fiducial one, against 4–11% more with the v2 filter. τ outside the hole is at 3.3σ for BGS
> and 1.9σ and 1.8σ for LRG 1 and LRG 3; y over τ is 0.61 ± 0.33, 0.46 ± 0.27 and 0.41 ± 0.14 keV.

The central-hole v2 filter (`DSigma_lensing_hole`) at 1.96′, sums over R0 ≥ 2.875′, data minus both random sets:

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Detection outside the hole, fiducial map | 12.4σ | 12.2σ | 8.3σ | 6.7σ | 11.6σ |
| the same, CIB-deprojected map | 10.1σ | 10.7σ | 6.6σ | 5.8σ | 8.8σ |
| Summed y outside the hole, fiducial (10⁻⁸) | 9.69 ± 0.78 | 8.28 ± 0.68 | 6.19 ± 0.75 | 7.69 ± 1.15 | 5.29 ± 0.46 |
| the same, CIB-deprojected (10⁻⁸) | 8.51 ± 0.84 | 7.27 ± 0.68 | 5.01 ± 0.76 | 6.93 ± 1.19 | 4.04 ± 0.46 |
| CIB-deprojected over fiducial y (paired jackknife) | 0.879 ± 0.024 | 0.878 ± 0.021 | 0.810 ± 0.040 | 0.901 ± 0.039 | 0.763 ± 0.030 |
| Summed τ outside the hole (10⁻⁵) | 8.1 ± 4.4 | −0.4 ± 3.3 | 6.9 ± 3.9 | 5.4 ± 5.9 | 6.5 ± 2.0 |
| τ detection outside the hole | 1.9σ | −0.1σ | 1.8σ | 0.9σ | 3.3σ |
| k_B T_eff outside the hole, fiducial (keV) | 0.61 ± 0.33 | τ < 1.5σ | 0.46 ± 0.27 | τ < 1.5σ | 0.41 ± 0.14 |
| the same, CIB-deprojected (keV) | 0.54 ± 0.29 | τ < 1.5σ | 0.37 ± 0.22 | τ < 1.5σ | 0.32 ± 0.11 |

- **The two y maps change order once the centre is removed.** With the v2 filter the CIB-deprojected map gives 1.04–1.11
  of the fiducial y (section 4.3); outside the hole it gives 0.76–0.90. Which map is closer to the truth outside the hole
  is not known. This is the largest systematic of the measurement itself (section 5.5). By decision U50 the fiducial map
  carries the headline and the CIB-deprojected map is given beside it.
- **The temperature is limited by τ.** y and τ are nearly uncorrelated (section 4.7), so the error of the ratio is that
  of τ: 53% for LRG 1 outside the hole, 33% for BGS. The rule of the outline: a quantity with τ in the denominator is
  quoted only where that τ is above 1.5σ, and marked where it is below 3σ. LRG 2 and LRG 4 have no usable value.
- **LRG 2's kSZ outside the hole is consistent with zero** (−0.1σ). This is unexplained and is listed as work (section 8).
- **The 2.59′ hole gives the same temperatures within errors** (LRG 1: 0.61 ± 0.45 keV; BGS: 0.39 ± 0.14 keV).
- **Lead samples.** BGS has the best-measured τ outside the hole (3.3σ). LRG 1 and BGS are the lead samples (decision
  U51: the highest kSZ signal-to-noise in the kSZ and lensing work), and all five are reported.

*Source: `docs/tsz_paper_outline.md` sections 4.1 and 4.3 (`$TSZ/hole/compare/data_sums.csv`, `data_tau.csv`, the
jackknife samples in `$TSZ/hole/compare/joint_jk/`; `$TSZ/hole/teff_joint/teff_sums_r2.csv`). The map-ratio row was
computed for the outline on 2026-12-17; none of these numbers was recomputed for this document.*

---
## 5. Results II: against simulations

> **Summary.** With the v2 filter the data's y is 0.30–0.45 of FLAMINGO's standard lensing-calibrated sample in LRG bins
> 1–3, a factor 2.2–3.3. The measurement chain is right to a few per cent. That v2-filter number includes the contaminated
> centre and is not interpreted (reworded 2026-12-17, decision U49). Outside the 1.96′ hole the y against the standard
> sample is 0.54 ± 0.04 (LRG 1) and 0.31 ± 0.03 (BGS), and its size depends on the mock sample (0.54–0.95 and 0.37–1.16
> over lensing-consistent samples): no deficit is claimed. The lensing across stellar mass shows the standard sample's mass dependence to
> be wrong. No dust test raises the LRG y by more than about 20%. At 5–15′ LRG 1 is at or above the simulations. τ agrees for
> LRG 1, with caveats for BGS, and is low for LRG 3.

### 5.1 The comparison with the v2 filter

> **Summary.** In y the data are at 0.38–0.45 (LRG 1), 0.36–0.40 (LRG 2) and 0.30–0.32 (LRG 3) of the three FLAMINGO runs'
> standard lensing-calibrated samples; in τ LRG 1 agrees (0.84–1.13), LRG 3 is low (0.55–0.63). Simulations predict
> k_B T_eff = 0.8–1.6 keV (0.83–1.55 over the five simulations for LRG 1, 3 and 4 at the f_gas paper's density, the top
> being FLAMINGO fgas−8σ for LRG 1; corrected 2026-12-14 from "0.8–1.4"), two to four times the data's v2-filter value. The samples at the f_gas paper's density do not fit
> the LRG 1 lensing. Added 2026-12-17: every number of this section includes the contaminated centre; it is given so that
> the result can be set beside earlier small-scale measurements, and is not interpreted.

With the v2 filter (`DSigma_lensing`) and the mock samples at the f_gas paper's density, T_eff (data) over T_eff
(simulation) is 0.25–0.34 (LRG 1), 0.38–0.46 (LRG 2), 0.49–0.59 (LRG 3) and 0.47–0.57 (LRG 4) across the five simulations.
The lensing wants a number density 2.5–5 times the paper's for LRG 1 (1.2–2.6 × 10⁻³ (Mpc/h)⁻³), 1.5–2 times for LRG 2, about
the paper's for LRG 3, and more than ten times for BGS; LRG 4 cannot be calibrated. At the f_gas paper's density FLAMINGO
L1_m9 fails the LRG 1 lensing (χ² 237 for 6 bins; the data's lensing is 0.60 ± 0.03 of the simulated one). With the
lensing-calibrated density, a kSZ-style τ and the likelihood estimator, the temperature ratio is 0.26–0.31 (LRG 1),
0.36–0.42 (LRG 2) and 0.40–0.45 (LRG 3) in FLAMINGO.

Plain sums over R0 ≥ 2.875′, standard lensing-calibrated sample, three FLAMINGO runs:

| Sample | y, fiducial map | τ, direct | τ, kSZ-style | Note |
|---|---|---|---|---|
| LRG 1 | 0.38–0.45 | 0.84–1.13 | 0.94–1.26 | y is low, τ is not (the centre included: not interpreted) |
| LRG 2 | 0.36–0.40 | – | – | kSZ sum unreliable (profile falls to zero beyond 4′) |
| LRG 3 | 0.30–0.32 | 0.55–0.63 (errors 0.21–0.24) | 0.73–0.85 | both low, y by more |
| LRG 4 | 0.43 ± 0.06 (L1_m9) | about 0.5 ± 0.3 | – | no lensing-calibrated sample |
| BGS | 0.14–0.21 | 0.82 ± 0.21 (L1_m9) | – | standard sample excluded by the lensing |

The CIB-deprojected map gives a y 4–11% higher (section 4.3). The plain-sum temperature ratio against FLAMINGO L1_m9 (y ratio
over direct-τ ratio, derived) is 0.45 ± 0.16 for LRG 1 and 0.54 ± 0.21 for LRG 3; it differs from the 0.26–0.31 above in the
estimator and the simulated τ. Under the 1.96′ hole it is 0.66 ± 0.36 (LRG 1) and 0.78 ± 0.45 (LRG 3): the τ error (about
55%) leaves it unconstrained. For BGS it rises from 0.17 ± 0.05 to 0.35 ± 0.11, against the standard sample, which fits
the BGS lensing less well than the capped and centrals-only samples (section 3.8; reworded 2026-12-17).

![Data over simulation, v2 filter](tsz_project_summary_figs/figA_data_over_sim.png)

*Figure 7. Data over simulation for the summed y (left) and direct τ (right) over R0 ≥ 2.875′, five samples, three FLAMINGO
runs (colours), for the standard lensing-calibrated sample and three variants (shapes: with the data's cluster mask; with
the mask and centrals only; with the mask and the host mass capped at 2 × 10¹⁴ M☉/h). Open markers: not calibrated on the
lensing, or not consistent with it and with the data's τ. The thing to take: with the v2 filter the y deficit is in every
sample, while τ is not low for LRG 1 and BGS.*

![Temperature against simulations](tsz_project_summary_figs/figB_temperature.png)

*Figure 8. k_B T_eff per sample, v2 filter: data on two y maps (circles) against each simulation's lensing-calibrated sample
(squares; open for LRG 4). Markers: the likelihood estimate; horizontal ticks: the plain ratio of sums. LRG 2 is hatched:
its two estimators disagree by a factor of three. The thing to take: the simulated values are two to four times
the v2-filter value, which includes the contaminated centre and is not read as a gas temperature.*

![Data against simulated profiles](tsz_project_summary_figs/fig05_data_vs_sims_profiles.png)

*Figure 9. Top: the data's y profile (black) against each simulation's, mock samples at the f_gas paper's density. Bottom:
the same for τ, each scaled by its own fitted temperature. The thing to take: the simulated y profiles lie above the data's
at every R0, while the τ profiles are comparable.*

**What it cannot show.** These v2-filter numbers include whatever lies within 2′ of the galaxies (section 5.3) and depend on
the mock sample (section 5.4); the temperature ratio inherits r_V; LRG 2 and BGS have no reliable τ sum with this filter.

### 5.2 Is the measurement chain right?

> **Summary.** Clusters through the same pipeline recover the expected pressure to 0.6% over R0 ≥ 2.875′ and 3.4% over
> all nine bins (corrected 2026-12-14 from "1–3%"); the simulated y maps reproduce
> their own halo catalogue to 4–6% above 10¹⁴ M☉; a kSZ estimator run on the simulations as on the data returns 1.02–1.13 of
> the true τ. None of these can produce a factor of two.

**Pipeline amplitude.** ACT DR5 clusters (S/N > 7, 961 clusters) through the same driver, stamps and v2 filter, against the
Arnaud et al. (2010) pressure profile at the catalogue masses through the same beam and filter: data over model
**0.966 ± 0.004** over nine bins and **0.994 ± 0.006** over R0 ≥ 2.875′.

**The simulated y maps.** Cylinder integrals of the FLAMINGO y maps reproduce the halo catalogue's own Compton-Y to
**0.96–1.06** at M500c ≥ 10¹⁴ M☉. The stacked temperature (1.02–1.26 keV for LRG 1) agrees with the catalogue's electron
temperatures (0.97–1.10 keV). FLAMINGO's Y500 is 0.70–0.88 of the observed Arnaud relation at cluster masses, so the
simulations are not too hot where they can be compared with clusters.

**The kSZ estimator.** The simulated kSZ, weighted with velocities reconstructed from the mock galaxies as DESI does and
converted with the paper's constants, gives **1.08, 1.06, 1.02 and 1.13** of the direct τ (LRG 1, LRG 2, LRG 3–4, BGS).
Weighting with each galaxy's own velocity gives 0.71–0.82 (satellite orbits are not gas motion). The simulated
reconstruction correlates with the true velocity at 0.60–0.71, bracketing r_V = 0.65; the true line-of-sight dispersion in
FLAMINGO is 321–352 km/s against the assumed 300.

![Checks as factors](tsz_project_summary_figs/fig25_checks.png)

*Figure 10. Each check as a factor on data over simulation in y (the kSZ row: on τ), against the factor that would close the
v2-filter gap (grey, 2.2–3.3 = 1/0.45–1/0.30). Blue: the measurement chain (this section); orange: the dust tests (section
5.5); green: the cluster mask in the simulations and the spread over lensing-consistent samples under the hole (section 5.4);
red: the 1.96′ hole for the standard sample, LRG 1–3 (section 5.3). The cluster-mask, hole and spread rows are ratios of
quoted numbers (derived); script `scratch/tsz_summary_figs/fig25_checks.py`. The thing to take: only the central hole and the
choice of mock sample move the ratio by tens of per cent, and neither alone reaches the gap.*

![Cluster known answer](tsz_project_summary_figs/fig06_cluster_check.png)

*Figure 11. ACT clusters through the pipeline (points) against the pressure-profile model variants (lines), and the ratio.*

![Simulated y against catalogue](tsz_project_summary_figs/fig07_sim_y_check.png)

*Figure 12. Left: map over catalogue Compton-Y against halo mass. Middle: catalogue and stacked temperatures. Right: the
simulations' Y–M against the observed relation.*

![kSZ estimator](tsz_project_summary_figs/fig08_ksz_estimator.png)

*Figure 13. τ from each velocity choice over the direct τ, per bin. Solid: FLAMINGO L1_m9; dashed: TNG300-1 (its box is too
small for the reconstruction). The two "datalike" curves (grey and olive, on top of each other just above 1) mimic the
data.*

**What it cannot show.** The catalogue check has power only above 10¹⁴ M☉ (0.86–0.96 at 10^13.5–10^14, nothing below
10^13.75), while half of the stacked y of LRG 1 comes from hosts above 10^14.04 M☉: it covers the upper half of the signal.
The estimator test validates the simulated pipeline, not r_V for the real survey.

### 5.3 Inside and outside the hole: the central-hole v2 filter on data and simulations

> **Summary (rewritten 2026-12-17, decision U49; the section was titled "A central component").** The data keep more y
> outside the 1.96′ hole than any simulated sample (LRG 1: 0.669 against 0.28–0.52), in every LRG bin, as a centre
> suppressed by emission from the galaxies would; in BGS the removed part is negative. The centre is the contaminated
> region. Its numbers (for LRG 1 the part the hole removes is at 0.23 ± 0.02 of the simulation in y and 0.87 ± 0.14 in τ)
> are kept below as measured and are not interpreted; the inner τ stands on its own as a statement about gas mass, and no
> temperature is formed from the inner y. The result is the measurement outside the hole: against the standard sample of
> FLAMINGO L1_m9 the y is 0.54 ± 0.04 for LRG 1, flat with radius, and 0.31 ± 0.03 for BGS, and τ 0.82 ± 0.44 and
> 0.87 ± 0.27. No deficit is claimed: the y ratio depends on the mock sample, and the temperatures lie just below the coldest
> lensing-allowed mock sample, consistent with it within their errors (corrected 2026-12-17)
> (the last table of this section; section 5.4). The hole removes the whole halo out to about R500c of the hosts that
> dominate y (section 3.4), so for LRG 1 the statements are about gas beyond about R500c of those hosts.

**Fractions kept, data against simulations** (the central-hole v2 filter, `DSigma_lensing_hole`, 1.96′ hole, fiducial map;
simulations over all sample variants):

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Data, fiducial | 0.669 ± 0.019 | 0.635 ± 0.018 | 0.581 ± 0.031 | 0.623 ± 0.031 | 1.296 ± 0.086 |
| Data, CIB-deprojected | 0.548 ± 0.024 | 0.521 ± 0.022 | 0.438 ± 0.037 | 0.507 ± 0.037 | 0.947 ± 0.050 |
| FLAMINGO L1_m9 | 0.349–0.475 | 0.298–0.382 | 0.273–0.323 | 0.286–0.347 | 0.433–0.591 |
| FLAMINGO fgas−8σ | 0.430–0.524 | 0.385–0.438 | 0.367–0.395 | 0.367–0.426 | 0.500–0.628 |
| FLAMINGO Jet fgas−4σ | 0.390–0.507 | 0.347–0.425 | 0.339–0.380 | 0.339–0.409 | 0.457–0.610 |
| TNG300-1 | 0.278–0.458 | 0.202–0.351 | 0.260–0.332 | 0.268–0.355 | 0.387–0.599 |

On the fiducial map the data exceed every simulated sample by 7.5–17.7σ (LRG 1–2), 6.0–10.6σ (LRG 3–4) and 7.8–10.4σ (BGS);
on the CIB-deprojected map the gap narrows for the LRGs (smallest 1.0σ for LRG 1 and 1.2σ for LRG 3, both against fgas−8σ
samples) but not for BGS (≥ 6.4σ). **τ does not show this in LRG 1:** its τ fraction (0.502 ± 0.102) is within 1.1σ of every
sample of every simulation (0.47–0.52 for FLAMINGO L1_m9, 0.54–0.57 for fgas−8σ). LRG 3 (0.522 ± 0.099 against 0.36–0.50)
and BGS (0.643 ± 0.041 against 0.54–0.61 in L1_m9) keep a little more τ than the simulations.

**Data over simulation, FLAMINGO L1_m9, standard lensing-calibrated sample** (sums over R0 ≥ 2.875′; errors data jackknife
and simulation bootstrap):

| Sample | v2 filter | 1.96′ hole | 2.59′ hole | Inner part (1.96′), y, fiducial / CIB-deprojected | τ: v2 filter / 1.96′ hole | Inner part (1.96′), τ |
|---|---|---|---|---|---|---|
| LRG 1 | 0.377 ± 0.027 | 0.541 ± 0.044 | 0.534 ± 0.056 | 0.234 ± 0.020 / 0.344 ± 0.021 | 0.84 ± 0.29 / 0.82 ± 0.44 | 0.87 ± 0.14 |
| LRG 2 | 0.361 ± 0.025 | 0.614 ± 0.051 | 0.697 ± 0.075 | 0.211 ± 0.016 / 0.296 ± 0.018 | not quotable | – |
| LRG 3 | 0.298 ± 0.027 | 0.539 ± 0.066 | 0.546 ± 0.097 | 0.184 ± 0.017 / 0.265 ± 0.018 | 0.55 ± 0.21 / 0.69 ± 0.38 | 0.45 ± 0.10 |
| LRG 4 (not calibrated) | 0.429 ± 0.057 | 0.790 ± 0.119 | 0.982 ± 0.177 | 0.244 ± 0.035 / 0.354 ± 0.036 | – | – |
| BGS (sample excluded by the lensing) | 0.140 ± 0.020 | 0.309 ± 0.027 | 0.306 ± 0.031 | −0.101 ± 0.017 / 0.019 ± 0.020 | 0.82 ± 0.21 / 0.87 ± 0.27 | 0.74 ± 0.15 |

- **Why the inner-part τ is more precise than either τ sum.** The two filters share almost all their noise (the same objects
  and the same sky beyond 2′), so in their difference the noise largely cancels; the joint jackknife of the two filters
  measures this. The LRG 1 inner-part τ is at 6.0σ against zero, against 2.9σ for the whole v2-filter τ.
- **The inner part in y and in τ.** In LRG 1 the inner part is at 0.23 of the simulation in y and 0.87 in τ. In LRG 3 it is
  0.18 in y and 0.45 ± 0.10 in τ: both low. LRG 2 and 4 have no usable τ. The low inner y (the inner part of
  y at 0.18–0.24, and fractions kept above the simulations) is in every LRG bin. Under decision U49 (2026-12-17) these
  ratios are not interpreted: the inner y is the contaminated quantity.
- **LRG 1 per radius.** The hole raises the ratio by +0.164 ± 0.021 on the fiducial map but only by +0.070 ± 0.023 on the
  CIB-deprojected map (0.41 → 0.48). Per bin, it rises with radius under the v2 filter (0.30 at 2.875′ to 0.43 at 6′) and is
  flat under both holes (0.56 to 0.53). The 1.96′ and 2.59′ holes give the same value, as a contribution removed by both
  would. The three-band y follows the y maps (0.366 → 0.469).
- **The same at 5–15′.** Under the central-hole CAP the inner part of LRG 1 is at 0.45 ± 0.07 of the like-for-like
  simulation, against 0.91 for the whole CAP (section 5.6), and the data keep 0.840 ± 0.027 of their y against 0.63–0.75 in
  every FLAMINGO sample (3.2–7.6σ; BGS 0.916 against 0.72–0.82).
- **BGS.** On the fiducial map the hole doubles data over simulation (0.140 → 0.309; CIB-deprojected 0.147 → 0.236); the
  removed part is *negative* against the simulation on the fiducial map, about zero on the CIB-deprojected map, and 0.74 ±
  0.15 in τ. Under the hole the BGS ratio is flat with radius (0.29–0.35 per bin; under the v2 filter −0.02 at 2.875′ rising
  to 0.21 at 6′).

![Central component per sample](tsz_project_summary_figs/fig22_central_component.png)

*Figure 14. The part of the outer-bin signal removed by the 1.96′ hole, data over FLAMINGO L1_m9 (standard
lensing-calibrated sample): y on the fiducial map (red circles) and the CIB-deprojected map (yellow squares), τ (blue
diamonds; LRG 2 and 4 omitted); grey bars: y outside the hole, for scale. Errors: data jackknife (joint across filters) and
simulation bootstrap. Source: `$TSZ/hole/compare/headline.csv`. The thing to take: in every LRG bin the central y is at about
a fifth of the simulation, below what lies outside the hole; the central τ is near the simulation only for LRG 1; in BGS the
central y is negative.*

![Retained fraction, LRG 1](tsz_project_summary_figs/fig15_hole_retained_LRG_z1.png)

*Figure 15. LRG 1: the fraction kept by the central-hole v2 filter, bin by bin. Left: y on the fiducial map; data (black;
circles 1.96′, squares 2.59′; joint-jackknife errors) against the standard lensing-calibrated sample of FLAMINGO L1_m9,
fgas−8σ and Jet fgas−4σ (blue, orange, green; solid 1.96′, dashed 2.59′). Right: the same for τ, simulations only (the data
τ fractions have a v2-filter denominator below 3σ). The thing to take: in every bin the data keep more y outside the hole
than the simulations.*

*Source: `tsz_hole_filter_results.md` sections 2.5, 5.3, 6.1, 7; `tsz_wide_hole_results.md` sections 6.3, 7.1.*

**Outside the 1.96′ hole against the simulations, with the range over mock samples (added 2026-12-17).** Data over the
standard sample (`lensfit`) of FLAMINGO L1_m9, the reference of the paper (decision U55); the ranges are over the mock
samples the lensing allows, in three FLAMINGO runs, and are ranges of central values:

| | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| Status of the reference sample | lensing-consistent | fits the lensing; fails the stricter rule; no τ test | fits the lensing; τ low | does not fit the lensing | fits the lensing; other samples fit better |
| y outside the hole, fiducial | 0.54 ± 0.04 | 0.61 ± 0.05 | 0.54 ± 0.07 | 0.79 ± 0.12 | 0.31 ± 0.03 |
| the same, CIB-deprojected | 0.48 ± 0.05 | 0.54 ± 0.05 | 0.44 ± 0.07 | 0.71 ± 0.12 | 0.24 ± 0.03 |
| y outside the hole, range over mock samples | 0.54–0.95 | 0.50–1.08 | 0.46–0.66 (a) | no calibrated sample | 0.37–1.16 |
| τ outside the hole | 0.82 ± 0.44 | −0.04 ± 0.33 | 0.69 ± 0.38 (a) | 0.60 ± 0.66 | 0.87 ± 0.27 |
| the same, range over mock samples | 0.81–1.07 | – | 0.66–0.71 | – | 0.96–1.50 |
| T_eff outside the hole | 0.66 ± 0.36 (a) | – | 0.78 ± 0.45 (a) | – | 0.35 ± 0.11 (a) |
| the same, range over mock samples | 0.57–0.97 | – | 0.71–0.95 | – | 0.31–0.84 |
| k_B T_eff outside the hole, data (keV; section 4.8) | 0.61 ± 0.33 | τ < 1.5σ | 0.46 ± 0.27 | τ < 1.5σ | 0.41 ± 0.14 |
| Simulated k_B T_eff outside the hole: reference; range (keV) | 0.92; 0.63–1.07 | 0.70; 0.42–0.94 | 0.59; 0.48–0.65 | 0.56 | 1.17; 0.49–1.36 |

(a) This document's earlier value is kept where the outline differs from it in the last digit: the outline gives
0.47–0.66 for the LRG 3 range (section 6 here: 0.46–0.66 over three FLAMINGO runs), 0.69 ± 0.39 for the LRG 3 τ (the
table above: 0.69 ± 0.38), and 0.66 ± 0.35, 0.78 ± 0.46 and 0.35 ± 0.12 for the temperature ratios (section 5.1:
0.66 ± 0.36, 0.78 ± 0.45, 0.35 ± 0.11). The differences were not traced.

The LRG 1 and BGS ranges are over the lensing-consistent samples of the three runs (fifteen and nine samples). LRG 2 and
LRG 3 have no lensing-consistent sample (no τ test), so their ranges are over every sample fitted to the lensing in the
three runs, the HOD ones included. LRG 4 has no sample that fits the lensing; its uncalibrated samples span 0.67–1.18.
For BGS the reference sample lies outside its own range, because it is not among the BGS lensing-consistent samples
(section 3.8).

- **No y deficit is claimed outside the hole.** Against the reference sample y is low in every sample, but the ratio
  depends on the mock sample: 0.54–0.95 for LRG 1 and 0.37–1.16 for BGS (section 5.4 says why). For LRG 2 a
  lensing-allowed sample reaches 1.
- **τ is consistent with the simulations where it is measured** (LRG 1, LRG 3, BGS), and for LRG 1 the simulated τ
  barely depends on the mock sample (0.81–1.07).
- **No temperature deficit is claimed.** LRG 1: 0.61 ± 0.33 keV against 0.92 keV for the reference sample and
  0.63–1.07 keV over the allowed samples. LRG 3: 0.46 ± 0.27 keV against 0.48–0.65 keV. BGS: 0.41 ± 0.14 keV against
  1.17 keV for the reference sample but 0.49–1.36 keV over the allowed samples. The simulated temperature inherits the
  full mock dependence of y, so the temperature is no more robust to the mock sample than y is.

*Source: `docs/tsz_paper_outline.md` section 5 (`$TSZ/hole/compare/headline_variants.csv`, `sims.csv`;
`$TSZ/hole/teff_joint/teff_sums_r2.csv`). The temperature rows and their ranges were computed for the outline; the mock
ranges of the temperature have no errors yet (section 8). None of these numbers was recomputed for this document.*

**What it cannot show.** The fraction kept cannot tell (a) a y suppressed inside 2′ (a negative foreground residual, or a
genuine lower pressure there) from (b) a data profile broader than the simulated one (miscentring, broader gas, more
two-halo y). τ separates them only in LRG 1, and only at the precision above; the BGS τ carries the production velocity
zeroing, whose effect under the hole was not computed. Extended dust beyond the hole enters the annulus. The lensing
calibrates the mock samples with the v2 filter, not with the hole's kernel. Since 1.96′ is beyond R500c of the hosts that
dominate y, "inside the hole" means the halo, not the galaxy alone; a source confined to the galaxy is the case the hole
removes most completely (section 3.4).

**Reading withdrawn (2026-12-17, decision U49).** The earlier text here read the LRG 1 inner part (low in y, not in τ) as
favouring a foreground at the galaxy or a lower pressure inside about R500c at the same gas density, and weighed the two.
That reading is withdrawn: the central y is the contaminated quantity, and nothing is claimed about the gas inside the
hole (Appendix D). What stands as measurement: outside the hole LRG 1 is at 0.54 of the standard sample, flat with radius,
which a point-like central source cannot produce (0.3% leak past 2.59′). For BGS the fiducial map carries a negative
component within about 2′, absent on the CIB-deprojected map, with all the 220 GHz signal inside the hole: CIB or dust at
the BGS galaxies leaking negatively into the fiducial y map, the clearest case of the contamination.

### 5.4 The mock sample: mass tail, cluster mask, HOD and the test across stellar mass

> **Summary.** y comes from hosts about four times more massive than τ and the lensing do, so mock samples with acceptable
> lensing fits give y differing by a factor of about 2. Under the 1.96′ hole, LRG 1 is at 0.54–0.95 of the lensing-consistent
> samples of three FLAMINGO runs and 0.44–0.53 of the HOD fitted to the lensing. In six stellar-mass bins the offset model
> fails for LRG 1 (χ² 23.9 for 4 degrees of freedom): data over simulation is a step (0.14–0.20 below the 60th percentile,
> 0.53–0.58 above), and the lensing has a step too, which shows the standard sample's mass dependence is wrong. With the HOD
> fitted to the lensing the lensing offset vanishes, and y keeps a scale factor of about 0.5. BGS behaves the same way, more
> strongly, with provisional lensing. Added 2026-11-30: written as weights on the simulated galaxies, the six-bin lensing
> fixes about three directions of a mock sample and leaves free the satellites of hosts above 10¹⁴ M☉, 3% of the standard
> sample with 47% of its y and 18% of its lensing signal; a fit of the lensing alone does not recover y.

**The mass tail.** In the simulations half of the stacked y of LRG 1 comes from hosts above M500c = 10^13.87 M☉/h
(10^14.04 M☉), against 10^13.30 M☉/h for τ and 10^13.26 M☉/h for the lensing. The variants of section 3.8, each refitted to
the lensing, all have acceptable lensing fits (χ² 4.7–7.0 for 5 degrees of freedom) and leave τ within 2%, yet their y
ranges from 0.54 to 1.14 times the standard sample's. The consistency rule is stricter (Δχ² ≤ 1 against the best fit of each
family): for LRG 1 it excludes the centrals-only and 10¹⁴-capped samples, while
for LRG 2 it excludes the standard sample and keeps the centrals-only and capped ones. Data over simulation in y, v2 filter,
fiducial map (FLAMINGO L1_m9 / fgas−8σ / Jet fgas−4σ):

| Mock sample | LRG 1 | LRG 2 | LRG 3 |
|---|---|---|---|
| standard, lensing-calibrated (`lensfit`) | 0.38 / 0.44 / 0.45 | 0.36 / 0.39 / 0.40 | 0.30 / 0.31 / 0.32 |
| with the data's cluster mask (`mask_lensfit`) | 0.41 / 0.47 / 0.48 | 0.37 / 0.41 / 0.42 | 0.32 / 0.33 / 0.34 |
| host cap 2 × 10¹⁴ M☉/h, with the mask (`mask_cap2e14`) | 0.52 / 0.64 / 0.63 | 0.44 / 0.50 / 0.50 | 0.35 / 0.37 / 0.37 |
| centrals only, with the mask (`mask_centrals`) | 0.58 / 0.70 / 0.67 | 0.48 / 0.54 / 0.54 | 0.41 / 0.46 / 0.48 |
| host cap 10¹⁴ M☉/h (`cap1e14`) | 0.70 / 0.91 / 0.89 | 0.55 / 0.64 / 0.64 | 0.39 / 0.44 / 0.47 |

In stellar-mass thirds the LRG 1 deficit is largest in the *lowest* third (0.19, 0.25, 0.53; each third calibrated on its own
lensing: 0.26, 0.23, 0.45), the opposite of a massive tail hiding in the sample. BGS is at 0.14–0.21 for the standard and
masked samples and 0.30–0.54 for the centrals-only and capped ones.

**The cluster mask.** Removing galaxies near ACT DR5 clusters changes the data's y by 1%, because the data were already masked
there. The equivalent cut in the simulations, before the lensing calibration, lowers their y by 3–12% and τ by under 1%. At a
fixed sample, without refitting, removing galaxies within 5′ of hosts above 2.3 × 10¹⁴ M☉ takes 36% of the simulated y, the
same order as Kadir et al.'s 40%.

**The HOD.** The published HOD over-predicts the LRG 1 lensing (χ² 102–235); one host-mass offset fitted to the lensing gives
−0.36 to −0.39 dex for LRG 1 over four simulations, −0.07 to −0.09 for LRG 2, +0.02 to +0.06 for LRG 3, all with acceptable
fits, while LRG 4 fails (PTE 0.002). With the v2 filter the HOD fitted to the lensing gives LRG 1 at 0.32–0.36, *below* the
standard sample.

**Over the mock samples, v2 filter and 1.96′ hole** (fiducial map; ranges over the listed samples):

| Sample | Mock samples | v2 filter | 1.96′ hole | 1.96′ hole, CIB-deprojected |
|---|---|---|---|---|
| LRG 1 | lensing-consistent, five per run (standard, masked, 2 × 10¹⁴-capped with and without mask, 0.2 dex scatter): L1_m9 / fgas−8σ / Jet fgas−4σ | 0.37–0.52 / 0.43–0.64 / 0.43–0.63 | 0.54–0.83 / 0.57–0.89 / 0.60–0.95 | 0.47–0.73 / 0.50–0.78 / 0.53–0.83 |
| LRG 1 | HOD fitted to the lensing, with and without host cap, L1_m9 | 0.32–0.36 | 0.44–0.53 | 0.39–0.47 |
| LRG 1 | excluded by the lensing (centrals only, with and without mask; 10¹⁴ cap), L1_m9 | 0.56–0.70 | 1.06–1.23 | 0.93–1.08 |
| LRG 2 | lensing-only (six), L1_m9 | 0.35–0.55 | 0.62–1.08 | 0.54–0.94 |
| LRG 3 | lensing-only (five), L1_m9 | 0.28–0.35 | 0.53–0.66 | 0.43–0.54 |
| LRG 4 | none calibrated, L1_m9 | 0.41–0.60 | 0.77–1.18 | 0.70–1.06 |
| BGS | lensing-consistent: L1_m9 (three) / fgas−8σ (one) / Jet fgas−4σ (five) | 0.22–0.35 / 0.18 / 0.18–0.48 | 0.52–0.89 / 0.37 / 0.37–1.16 | 0.40–0.68 / 0.29 / 0.29–0.89 |

The mass-tail test carried more variants (0.4 dex scatter, doubled satellites, M500c caps, half and double mask density);
over all those consistent with the lensing and τ, LRG 1 is at 0.33–0.53 (L1_m9), 0.38–0.65 (fgas−8σ) and 0.41–0.64 (Jet) with
the v2 filter, slightly wider than the five carried through the hole comparison above. The hole raises every sample's ratio
but does not narrow the spread. Only in LRG 1 do the samples the lensing excludes reach 1; in LRG 2 the lensing alone allows
the centrals-only (0.98 ± 0.09) and 10¹⁴-capped (1.08 ± 0.09) samples under the hole. For BGS the lensing does not separate
high from low ratios.

![Data over simulation by mock sample, LRG 1](tsz_project_summary_figs/fig16_hole_variants_LRG_z1.png)

*Figure 16. LRG 1: data over simulation (sums over R0 ≥ 2.875′) for every mock sample (x axis; code names in Appendix B).
Rows: y on the fiducial map, y on the CIB-deprojected map, the three-band y, τ; columns: the v2 filter, the 1.96′ hole, the
2.59′ hole. Colours: FLAMINGO L1_m9, fgas−8σ, Jet fgas−4σ; filled: lensing-consistent. The thing to take: the hole raises
every sample's ratio but does not narrow the spread; only samples that the lensing excludes reach 1.*

![Sample variants, LRG 1](tsz_project_summary_figs/fig11_mass_tail_variants_LRG_z1.png)

*Figure 17. LRG 1, v2 filter: data over simulation in y (left) and τ (right) for every mass-tail variant. Filled: consistent
with the lensing and the data's τ. The thing to take: y moves by a factor of about 2 across samples with acceptable lensing
fits, τ by a few per cent.*

![Thirds, LRG 1](tsz_project_summary_figs/fig12_mass_tail_thirds_LRG_z1.png)

*Figure 18. LRG 1 by stellar-mass third, v2 filter, at the f_gas paper's density (solid) and lensing-calibrated (dashed). The
thing to take: the deficit is largest in the lowest third.*

![Signal shares, LRG 1](tsz_project_summary_figs/fig13_signal_shares_LRG_z1.png)

*Figure 19. Share of the stacked y (red), τ (blue) and lensing (black) arising above a host mass, five mock samples. The thing
to take: y comes from hosts about four times more massive than the other two.*

**The test across six stellar-mass bins** (the offset model of section 3.9). LRG 1, v2 filter, fiducial map, FLAMINGO L1_m9:

| Mock sample | y: α | y: c/full | y: model χ² (4 dof), PTE | Lensing: α | Lensing: c/full | Lensing: model χ² (4 dof) |
|---|---|---|---|---|---|---|
| lensing-calibrated (`lensfit`) | 0.63 ± 0.04 | 0.67 ± 0.12 | 23.9 (8 × 10⁻⁵) | 1.25 ± 0.09 | 0.29 ± 0.09 | 23.3 |
| HOD fitted to the lensing (`hod_fit`) | 0.47 ± 0.03 | 0.31 ± 0.10 | 25.1 (5 × 10⁻⁵) | 1.01 ± 0.07 | 0.05 ± 0.08 | 13.0 |
| centrals only (`centrals`) | 0.31 ± 0.02 | −0.45 ± 0.08 | 26.5 (3 × 10⁻⁵) | 0.73 ± 0.05 | −0.26 ± 0.06 | 15.9 |
| at the f_gas paper's density (`paper`) | 0.24 ± 0.01 | 0.16 ± 0.10 | 16.5 (0.002) | 0.68 ± 0.05 | 0.16 ± 0.08 | 12.8 |

Data over simulation per bin (data jackknife errors), lowest to highest stellar mass:

| Mock sample | Tracer | 0–20% | 20–40% | 40–60% | 60–80% | 80–90% | 90–100% |
|---|---|---|---|---|---|---|---|
| lensing-calibrated | y | 0.19 ± 0.08 | 0.14 ± 0.08 | 0.20 ± 0.07 | 0.53 ± 0.06 | 0.58 ± 0.07 | 0.53 ± 0.03 |
| lensing-calibrated | lensing | 0.71 ± 0.12 | 0.72 ± 0.09 | 1.11 ± 0.10 | 1.17 ± 0.10 | 1.23 ± 0.11 | 1.07 ± 0.06 |
| HOD fitted to the lensing | y | 0.34 ± 0.15 | 0.14 ± 0.07 | 0.17 ± 0.06 | 0.48 ± 0.06 | 0.53 ± 0.06 | 0.44 ± 0.02 |
| HOD fitted to the lensing | lensing | 0.92 ± 0.16 | 0.77 ± 0.10 | 1.10 ± 0.10 | 1.12 ± 0.09 | 1.14 ± 0.10 | 0.95 ± 0.05 |

- **The model does not fit six bins** for any of the fourteen LRG 1 samples (PTE ≤ 0.002 for those above; the best, the
  10¹⁴-capped sample, has PTE 0.061); the multiplicative model fits only the centrals-only sample (PTE 0.10). With three bins
  the offset model fits (χ² 0.0 for 1 degree of freedom, c/full 1.13 ± 0.17): three points could not show the misfit.
- **What the data do is a step.** The data y is flat at 4–6 × 10⁻⁸ over the lowest 60% of stellar mass, the standard
  sample's at 27–29 × 10⁻⁸.
- **The lensing has a step one bin lower:** the standard sample puts too much mass in the lowest 40% and too little above,
  measured without any dust. That alone makes a positive c in every tracer that grows with halo mass.
- **With the HOD fitted to the lensing the lensing offset vanishes** (0.04–0.05 in every simulation), though the lensing is
  still not fitted bin by bin (χ² 13.5 for 5 without offset; the 20–40% bin at 0.77 ± 0.10). y keeps α = 0.47 ± 0.03 and an
  offset of 0.31 ± 0.10 of the full signal.
- **Spectrum of the offset.** Splitting the joint band offsets: the dust part is D = 1.22 ± 0.13 μK at 220 GHz, 0.97 of the
  full sample's 220 GHz signal, the same for every mock sample; removing the tSZ-shaped part costs Δχ² 26.3 (standard
  sample) and 12.4 (HOD). Given that dust spectrum, the LRG 1 offset is not dust alone.
- **Radius.** On the fiducial map the standard-sample offset falls from 1.88 ± 0.30 × 10⁻⁸ at 2.875′ to 0.36 ± 0.26 × 10⁻⁸ at
  6′; a constant is rejected (Δχ² 28.2), a 1/R0² fall (the far-field response to a central source) is not (Δχ² 0.1). Under the
  1.96′ hole the offset is constant with radius.
- **Under the central hole** α rises from 0.63 to 0.82 ± 0.07 (standard sample) and the offset is 0.53 ± 0.15 of the hole
  filter's own signal; with the HOD it is 0.14 ± 0.13 (α 0.60 ± 0.05) on the fiducial map but 0.44 ± 0.15 on the
  CIB-deprojected map.
- **Other simulations:** c/full spans 0.48–1.25 (standard sample) and 0.26–0.41 (HOD) over four simulations. **τ cannot
  discriminate** (α errors 0.33–0.94).
- **LRG 2–4.** With the standard sample the y offset is zero within errors (0.08 ± 0.10, −0.07 ± 0.13, 0.08 ± 0.20) and the
  deficit is a scale factor, α = 0.39, 0.27, 0.45. The model fits LRG 3 and 4 but not LRG 2 (χ² 14.2 for 4; its offset
  changes sign with radius). The LRG 2 lensing fits no sample across mass and has the same low tail (0.57 ± 0.17 and
  0.64 ± 0.15 below the 40th percentile); the LRG 3–4 lensing is too noisy to test the mock's mass dependence.
- **BGS** (six-bin lensing provisional). With the standard sample the model fits the y (χ² 3.7 for 4) with α 0.78 ± 0.06 and
  c/full 4.53 ± 0.43, inflated by a small full-sample y (4.08 ± 0.56 × 10⁻⁸). Data over simulation in y rises from
  −0.10 ± 0.04 (lowest 20%) to 0.44 ± 0.03 (top 10%); the lowest 40% have zero or negative y, which no mock sample
  reproduces. The same sample fails the BGS lensing in the same direction (offset c/full 1.13 ± 0.08; data over mock 0.35 to
  1.56, monotonic; no model fits any sample); the thirds, a separate lensing run per third, show the same trend. The
  centrals-only sample, lensing-consistent for BGS, has no y offset (−0.21 ± 0.15) but a negative lensing one
  (−0.32 ± 0.04). Under the hole the dust part of the BGS offset vanishes and an offset of 2.15 ± 0.30 of the hole filter's
  own signal remains, tSZ-shaped.

![Six stellar-mass bins, LRG 1](tsz_project_summary_figs/fig23_massbins_LRG1.png)

*Figure 20. LRG 1, v2 filter, sums over R0 ≥ 2.875′: data over FLAMINGO L1_m9 in each of the six stellar-mass bins, for y on
the fiducial map (left) and lensing v2.1 (right), for the lensing-calibrated sample (red circles), the HOD fitted to the
lensing (green squares) and the centrals-only sample (blue triangles; excluded by the lensing). Errors: data jackknife only.
Source: `$TSZ/mass_differential/full/fits.csv`. The thing to take: the y ratio is a step near the 60th percentile, the
lensing a smaller step near the 40th: the mock samples do not get the mass dependence right.*

![Mass-differential test, LRG 1](tsz_project_summary_figs/fig18_massdiff_y_LRG_z1.png)

*Figure 21. LRG 1: the data's summed y (fiducial map) against the simulated one (FLAMINGO L1_m9), one point per stellar-mass
bin, for the lensing-calibrated (blue), centrals-only (orange) and lensing-fitted HOD (green) samples. Top: six bins; bottom:
thirds. Columns: the v2 filter and the central-hole v2 filter at 1.96′ and 2.59′. Solid lines: the offset model; dotted:
without offset. The thing to take, top left: the three lowest bins sit together far below the line through the three
highest, a step rather than a line with an offset.*

**Reweighting the simulated galaxies: what the lensing can and cannot fix (added 2026-11-30; machinery only, no prior
chosen, nothing fitted to the data).** A mock sample can be written as a set of weights on the simulated galaxies that any
existing sample selects (944,575 for LRG 1 in FLAMINGO L1_m9), each with its own y, τ and ΔΣ under the three 1–6′ filters.
A forward model from weights to the six-bin y, τ and ΔΣ, and a likelihood on the six-bin lensing with its joint
covariance, now exist (`tsz_mock_reweight.py` on `tsz`). Validating them gave three results.

- *The machinery reproduces what exists.* With an existing sample's membership as weights it returns the simulation
  summaries for every target, simulation and sample (largest scaled difference 2.5 × 10⁻¹⁴) and the stored six-bin
  lensing fits to their six digits.
- *The lensing fixes few directions, and not the ones y depends on.* In the standard sample of LRG 1, satellites in hosts
  of M500c ≥ 10¹⁴ M☉ are 2.8% of the galaxies and carry 47% of the summed y, against 18% of the summed ΔΣ and 19% of the
  summed τ (2.9%, 49%, 19% and 20% in the HOD fitted to the lensing; Figure 21b). In a closure test, a four-parameter test
  family of weights (factors in three host-mass ranges and one for satellites; a test fixture, not a proposed prior) was
  fitted to synthetic six-bin lensing drawn with the data's covariance, 30 times. The Fisher eigenvalues of the fit are
  64.9, 14.2, 3.0 and 0.015: three directions are fixed, the fourth is free. ΔΣ and τ come back within 3% of the truth
  (scatter 4–8%); the summed y comes back 4–9% low with a scatter of 12–15%, and the fractions of galaxies in hosts above
  10^13.5, 10^14 and 10^14.3 M☉ come back at 1.22, 0.78 and 0.78 of the truth. The same family fitted to the simulated
  lensing of two existing samples with small tails (the 2 × 10¹⁴-capped and the centrals-only ones) matches their ΔΣ and τ
  to 2% and gives a y 22–44% too high. The check as defined fails for this reason (1 of 1,323 rows); the reviewer found
  no error in the code behind it. Two practical consequences: a posterior needs a sampler with an explicit prior, not a
  minimiser with linearised errors (which were 1.4–2.1 times the value for the y sums), and the bin edges make the objective
  piecewise constant in the weights, so gradient-based fits stop early.
- *Simulated stellar masses are heavily tied.* The LRG 1 pool has 5,772 distinct stellar-mass values among its 944,575
  galaxies, so the percentile cuts of the six bins fall inside groups of tied galaxies and the six-bin simulated values
  depend on the order within ties: by up to 1.4% in y for LRG 1 (centrals-only sample) and 13.7% in one BGS bin, and by at
  most 0.6% in ΔΣ and τ. In the largest tie groups of three samples the order does not correlate with host mass (|r| ≤ 0.07,
  derived), so this is noise and not a bias, but it is a convention to fix before any fit across stellar mass.

![Share of galaxies, lensing, y and tau per host-mass cell, LRG 1](tsz_project_summary_figs/fig27_mock_reweight_response_LRG1.png)

*Figure 21b (added 2026-11-30). LRG 1, FLAMINGO L1_m9: the share of the galaxies (blue), of the summed ΔΣ (orange), of the
summed y (green) and of the summed τ (red) in cells of host mass (log10 M500c in M☉) for centrals and satellites, for the
standard lensing-calibrated sample (top) and the HOD fitted to the lensing (bottom); sums over R0 ≥ 2.875′, the v2 filter.
Source: `$TSZ/mock_reweight/diagnostic/response_LRG_z1_FLAMINGO_L1_m9_67.csv`. The thing to take, standard sample: satellites
of hosts above 10^13.5 M☉ are 9% of the galaxies and hold 68% of the y against 37% of the ΔΣ and 38% of the τ; centrals of
hosts below 10¹³ M☉ are 64% of the galaxies and hold 5% of the y against 25% of the ΔΣ.*

*Source: `tsz_mass_differential_results.md` sections 3.1–3.11, 4, 5, 6; `tsz_hole_filter_results.md` sections 5.1–5.2, 6.2;
`tsz_mass_tail_results.md` summary and sections 1–2; the reweighting: `$TSZ/mock_reweight/checks/{checks,closure,recovery}.csv`
and `$TSZ/mock_reweight/diagnostic/` (no results document; `STATUS.md` on `tsz`, first block).*

**What it cannot show.** α and c are strongly correlated (+0.69 to +0.96); c depends on the mock sample as much as on the
data (−0.46 to +0.71 of the full signal over the LRG 1 samples); when the model does not fit, its offset is not a measured
mass-independent signal; the lensing offset has not been converted into the y offset it implies. No mock sample fits the
six-bin lensing of LRG 1 or LRG 2 bin by bin. The BGS six-bin lensing is provisional; LRG 4 has no calibrated sample. The
reweighting results are for one simulation and one target, with the six summed lensing numbers (the 36-number form, six
radial bins per stellar-mass bin, may fix more directions and was not tried), and a reweighting can only redistribute
galaxies that some existing sample selected.

**My reading (provisional).** Nothing here supports a mass-independent dust offset as the explanation: the offset depends on
the mock, is absent in LRG 2–4, and in LRG 1 its band spectrum needs a tSZ-shaped part. With the HOD fitted to the lensing,
most of the LRG 1 deficit is a scale factor of about 0.5–0.6, sitting on a mass dependence (the step near the 60th
percentile) that neither model describes. The spread over lensing-consistent samples outside the hole (a factor of about
1.8 for LRG 1) is the largest systematic in the comparison. Added 2026-11-30: the reweighting test says why that spread
cannot be closed with the lensing alone. What separates the samples is how many of the galaxies are satellites of hosts
above 10¹⁴ M☉, and the lensing barely sees it; it takes a prior on that occupation, or a measurement of it (the fraction
of the stacked galaxies in or near optical clusters, with the same definition in the mock). Closed since: no prior is
imposed and the spread is quoted as the systematic (decision U46, 2026-12-14); the cluster-membership fraction is not
pursued, and the exact BGS six-bin lensing is not run, so BGS is left out of the stellar-mass argument (decisions U54 and
U53, 2026-12-17).

### 5.5 Dust and foregrounds

> **Summary.** No dust test raises the LRG y towards the simulations by more than about 20% at 1–6′: a Planck-anchored dust
> spectrum, maps that deproject the first moment of the CIB spectrum, a dust spectrum fitted on dust-dominated bands, and a
> split by dust proxies at matched mass and redshift. The departures larger than that (the β = 1.2 and 10.7 K maps) lower
> y. The fiducial map carries 10–19% more dust leakage than the CIB-deprojected map, inside 1.96′. Not excluded: extended
> emission beyond the hole and the leakage common to both maps; at 5–15′ the two maps differ by 4–5σ. Added 2026-12-17:
> these tests are not taken as showing that the y maps can be trusted at the centre (decision U49), and most were made
> with the v2 filter only. Outside the 1.96′ hole the two maps change order: the CIB-deprojected map gives 10–24% less y
> than the fiducial one, the largest systematic of the measurement itself.

**The Planck-anchored six-band fit.** Planck 353, 545 and 857 GHz at a 5′ beam, in 5–15′ apertures, fitted jointly with
ACT's three bands:

| Sample | β | T_d observer frame [K] | χ²/dof |
|---|---|---|---|
| LRG 1 | 2.33 | 14.3 | 17.7/22 |
| LRG 2 | 1.31 | 25.4 | 17.8/22 |
| LRG 3 | 1.72 | 16.6 | 17.3/22 |
| LRG 4 | 2.93 | 7.9 | 23.4/22 |
| BGS | 1.92 | 18.0 | 33.5/22 |

At the v2 filter's scales (2.9–6′), this spectrum in the three-band fit gives a y that is 0.96, 1.03, 1.00 and 0.95 times the
fiducial y map (LRG 1–4; 0.87–0.98 times the CIB-deprojected one), against 0.96, 0.89, 0.91 and 1.02 with the spectrum free:
no sign of a dust bias there (for LRG 2 the anchored spectrum fits poorly, χ² 15.9 for 9). At 5–15′ the six-band y depends
on the CMB treatment (section 5.6).

![Planck dust fit, LRG 1](tsz_project_summary_figs/fig09_planck_dust_LRG_z1.png)

*Figure 22. LRG 1. Left: the six bands against the fit. Second: (β, T_d) contours, six bands (black) against ACT alone (red,
unconstrained). Third: six-band y against the y maps at 5′. Right: the ACT-resolution profile refitted with the anchored
spectrum. The thing to take: the anchored spectrum leaves the 1–6′ y unchanged.*

**Moment-deprojected y maps.** Data over FLAMINGO L1_m9 (standard sample, v2 filter), one random set:

| Map | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| fiducial | 0.378 ± 0.033 | 0.350 ± 0.029 | 0.272 ± 0.032 | 0.408 ± 0.069 | 0.159 ± 0.025 |
| CIB-deprojected, β = 1.6, 24 K | 0.406 ± 0.033 | 0.374 ± 0.030 | 0.291 ± 0.032 | 0.452 ± 0.070 | 0.166 ± 0.025 |
| CIB + first moment, β = 1.6, 24 K | 0.393 ± 0.044 | 0.359 ± 0.046 | 0.283 ± 0.043 | 0.463 ± 0.091 | 0.128 ± 0.032 |
| CIB + first moment, β = 1.6, 10.7 K | 0.362 ± 0.047 | 0.342 ± 0.049 | 0.271 ± 0.047 | 0.455 ± 0.097 | 0.100 ± 0.035 |
| CIB + first moment, β = 1.8, 10.7 K | 0.389 ± 0.045 | 0.359 ± 0.048 | 0.286 ± 0.045 | 0.472 ± 0.095 | 0.116 ± 0.034 |
| CIB + first moment, β = 1.2, 10.7 K | 0.242 ± 0.052 | 0.240 ± 0.051 | 0.183 ± 0.052 | 0.333 ± 0.103 | 0.020 ± 0.037 |

With both random sets the fiducial row is 0.377, 0.361, 0.298, 0.429, 0.140 and the CIB-deprojected row 0.405, 0.387, 0.320,
0.475, 0.147 (the values of section 5.3); the difference is the random set. Deprojecting the first moment does not raise y
towards the simulations for the LRGs; at β = 1.2 it lowers it. BGS reacts strongly (0.63–0.80 of the fiducial y).

**A dust spectrum from the dust-dominated bands only.** Fitted on 220 GHz plus Planck 353–857 GHz, or Planck alone, then
fixed in the three-band fit at ACT resolution. Three-band y over the fiducial y map (errors ±0.10 for LRG 1–2, ±0.13–0.17 for
LRG 3–4, ±0.18 for BGS, largely common to the columns):

| Sample | Six-band spectrum | 220 GHz + Planck | Planck only |
|---|---|---|---|
| LRG 1 | 0.958 | 1.019 | 1.005 |
| LRG 2 | 1.034 | 1.008 | 1.031 |
| LRG 3 | 0.997 | 1.064 | 1.169 |
| LRG 4 | 0.945 | 0.940 | 1.160 |
| BGS | 0.713 | 0.845 | 0.856 |

The spectrum is not pulled by the tSZ bands for LRG 1–2 (under 7%); for LRG 3–4 and BGS a Planck-only spectrum raises y by
17–23%. β fitted to the inner and outer bins alone agrees within 1σ (LRG 1: 2.18 against 2.09), and at 5′ separate spectra for
the inner and outer apertures improve χ² by only 3.1 (PTE 0.21, LRG 1; indicative, the covariances being poorly
conditioned).

**The dust and star-formation split (LRG).** Halves by Dn4000 or W3/W1 at matched stellar mass and redshift, with lensing
v2.1 in the same halves:
- The proxies separate the 220 GHz signal (2.8–6.2σ in LRG 1–3), but **the halves differ in halo mass**: in LRG 1 the old
  Dn4000 half has 26% ± 8% more lensing. With y ∝ (ΔΣ)^p, p fitted on the stellar-mass thirds (1.57 ± 0.32), the lensing
  explains the Dn4000 y difference to within 1σ (residual +0.14 ± 0.19 in ln y); the model-Dn4000 split leaves +0.50 ± 0.18
  (2.8σ), a sign that a dust deficit in the young group and any halo property that raises y in old galaxies both give.
- **The map-difference leakage.** In the difference fiducial − CIB-deprojected y the true tSZ cancels, so its change with the
  220 GHz signal between halves (it tracks W3/W1 at 7.2–9.4σ in LRG 1–4) measures how much more dust leaks into the fiducial
  map: −0.104 of the fiducial y for LRG 1 (W3/W1; 68% Fieller confidence set for this ratio, which need not be an interval:
  −0.126 to −0.086), −0.185 (−0.227 to −0.156) for LRG 2. Under the 1.96′ hole it is +0.006 (−0.008 to +0.023) for LRG 1:
  **the extra leakage lives inside the hole**, which is why the sign of fiducial − CIB-deprojected y flips under the hole.
  For the fiducial y itself there is one weak estimate (LRG 1, W3/W1, after the lensing term): −0.14, 68% set −0.30 to +0.007.

![Dust split, LRG 1](tsz_project_summary_figs/fig19_dust_split_LRG_z1.png)

*Figure 23. LRG 1: the difference in ln y between the extreme proxy groups (high − low), measured (blue the v2 filter, orange
and green the 1.96′ and 2.59′ holes) and expected from the lensing difference alone (grey squares, p fitted on the thirds;
ticks, p = 2 and 2.5). Rows: Dn4000 quartiles and halves, model-Dn4000 halves, W3/W1 halves; columns: the fiducial map, the
CIB-deprojected map, the three-band y. The thing to take: for the Dn4000 halves the measured difference is mostly halo mass;
the model-Dn4000 split exceeds it.*

**What the hole removes, the offset spectrum, the NVSS cut, the wide apertures.** The 1.96′ hole removes 68–91% of the 220 GHz
signal; 0.16–0.38 μK remains in LRG 1–3, comparable to the random-position term. The LRG 1 stellar-mass offset needs a
tSZ-shaped part besides dust (section 5.4). Removing NVSS sources lowers the hole-filter y (LRG 1 by 5.3σ) with no simulated
counterpart. At 5–15′ the two y maps differ by 4–5σ from R = 7′ outwards, untouched by the hole (section 4.6).

| Concern | Test | How far it goes |
|---|---|---|
| A dust residual whose spectrum is not the assumed one | Moment-deprojected maps; dust spectrum from dust-dominated bands; dust-proxy split | LRG y within 16% of the fiducial map for β ≥ 1.6, lower at β = 1.2 (0.64–0.82); spectrum changes under 7% (LRG 1–2), +17–23% (LRG 3–4, BGS); the split is confounded by halo mass. One modified blackbody per route; the maps remove a whole-sky spectrum |
| A central source at the galaxy | The central-hole filters | Removed to 0.1–4% whatever its spectrum; removing it raises LRG 1 from 0.38 to 0.54 of the standard sample |
| Extra leakage of the fiducial map | Map-difference split | −10% (LRG 1) and −19% (LRG 2) of y, inside 1.96′ |
| Extended emission beyond the hole | 220 GHz under the hole; the two maps at 5–15′ | Only partly: 0.16–0.38 μK left at 220 GHz; the maps differ by 4–5σ at 5–15′ |
| The leakage common to both maps | – | Not measured; one weak estimate, −0.14 (68%: −0.30 to +0.007) of the LRG 1 fiducial y |
| The 5′ beam and the six-band model at 5–15′ | The central-hole CAP at ACT resolution (section 5.6) | Replaces it for the y maps; the six-band numbers have no native counterpart |

**The two y maps outside the hole (added 2026-12-17).** CIB-deprojected over fiducial y outside the 1.96′ hole, with
paired jackknife errors: 0.879 ± 0.024, 0.878 ± 0.021, 0.810 ± 0.040, 0.901 ± 0.039 and 0.763 ± 0.030 (LRG 1–4, BGS),
against 1.04–1.11 with the v2 filter (section 4.3). The extra y of the CIB-deprojected map is therefore at the centre,
and outside the hole the two maps differ in the other direction, by 10–24% (2.5–7.9σ). Which is closer to the truth is
not known; the outline reports that the difference does not scale with the 220 GHz signal (`docs/tsz_paper_gaps.md`
section 3.4, not checked here). The headline is on the fiducial map and both maps are carried through every table
(decision U50). *Source: `docs/tsz_paper_outline.md` sections 4.3 and 6.2 (computed for the outline from the jackknife
samples in `$TSZ/hole/compare/joint_jk/`); table in section 4.8.*

**A bound on the foreground inside the hole (added 2026-12-14).** *Note of 2026-12-17 (decision U49): supporting
material only. The bound shows how model-dependent the centre is, not that the centre is understood; it would go to an
appendix of the paper, and whether it stays in the paper at all is open (Appendix A).* The three band stacks (90, 150, 220 GHz, at their common
1.88′ beam) were refitted for the inner part (the part of the outer-bin signal that the 1.96′ hole removes) and for the
signal outside the hole, as tSZ plus foregrounds from stated families: one modified blackbody with the dust index β
scanned from 0 to 3.5 at three dust temperatures (the six-band value, 20 K, 24 K); a radio power law (index −1 to 0); a
term flat across the bands (CMB-like). The fits invert only 3 × 3 band blocks of the jackknife covariance; the bound is
quoted from the six-bin band sums, where the Δχ² over β is a likelihood ratio (a per-bin route is a cross-check and
agrees to about 0.01). y over the standard lensing-calibrated sample of FLAMINGO L1_m9, inner part:

| Model of the three bands | LRG 1 | LRG 2 | LRG 3 | LRG 4 (not calibrated) | BGS |
|---|---|---|---|---|---|
| tSZ + dust, six-band spectrum | 0.30 ± 0.03 | 0.32 ± 0.03 | 0.26 ± 0.02 | 0.29 ± 0.05 | 0.05 ± 0.03 |
| tSZ + dust, largest fitted y within the β the bands allow (Δχ² ≤ 4) | 0.49 | 0.28 | 0.29 | 0.43 | not usable |
| the same, upper end of the profile interval | 0.50 | 0.31 | 0.31 | 0.45 | not usable |
| tSZ + dust, any β in 0–3.5 | 0.71 | 0.56 | 0.47 | 0.65 | 0.36 |
| + radio fixed at its 2σ limit, index −0.7 / 0 | 0.78 / 0.81 | 0.88 / 0.98 | 0.72 / 0.80 | 0.98 / 1.10 | 0.96 / 1.34 |
| radio amplitude and β both free (no degrees of freedom: a grid maximum, not a bound) | 1.03 | 0.95 | 0.79 | 1.11 | 1.43 |

- **Dust alone does not close the central gap in any sample**, at any index or temperature scanned (largest 0.71, LRG 1).
  The bands disfavour the low index that comes closest: β = 0 costs Δχ² 6.1 for LRG 1 and 9.9 for LRG 3, and the allowed
  sets are β = 0.70–2.60 and 1.25–3.15.
- **With a radio term fixed at its 2σ limit the inner y stays below the simulation for LRG 1 and LRG 3** (at most 0.81 and
  0.80; LRG 2 reaches 0.98), not for LRG 4 and BGS. The limit is taken at the six-band spectrum and held fixed while β is
  scanned; it is not a profiled worst case.
- **With the radio amplitude free as well, the three bands set no limit:** the model has as many amplitudes as bands, and
  the inner y of LRG 1 reaches 1.03 of the simulation at the edge of the grid (β = 0, flat radio spectrum). The bound on
  the centre therefore rests on an assumption about the radio emission, or on the dust index being inside the set the
  two-component fit allows. A CMB-like term in place of the radio term (also without degrees of freedom) gives at most
  0.69 for LRG 1.
- **Over the lensing-consistent samples of three FLAMINGO runs** the LRG 1 row "largest within the allowed β" is 0.47–0.85.
- **Outside the hole the bands do not constrain β** (the Δχ² ≤ 4 set is the whole grid in every sample, so the numbers are
  limited by the grid). The y there is 0.41 ± 0.09 (LRG 1) and 0.52 ± 0.14 (LRG 3) of the simulation with the six-band
  spectrum, at most 0.59 and 0.64 over β, with profile upper ends of 0.73 and 0.86; with radio at its 2σ limit it reaches
  0.87–0.98 (LRG 1) and 0.97–1.10 (LRG 3). Outside the hole the three bands therefore cannot exclude a radio fill-in that
  brings LRG 1 and LRG 3 to the simulation.
- **What the bands cannot tell apart:** the three dust temperatures (|Δχ²| < 0.01); a different β inside and outside the
  hole (Δχ² ≤ 0.6 for the extra parameter, as the run's summary reports it; not rechecked against the table); and y from
  a third component: where a radio term is fitted, y correlates with its amplitude at +0.90 to +0.98; where a CMB-like
  term is fitted, at +0.97 to +0.99 with it and at −0.90 to −0.97 with the dust amplitude (inner part, sum route).
- **The documented three-band y inverts covariances too large for 100 patches** (27 × 27 with the v2 filter, 21 × 21 and
  18 × 18 under the holes; condition numbers 2 × 10⁵ to 2 × 10⁷; the trap of decision S78). With 3 × 3 blocks the LRG 1
  three-band y over the simulation is 0.36–0.37 with the v2 filter (documented: 0.366) and 0.41–0.42 under the 1.96′ hole
  (documented: 0.469): inside the errors, but the three-band numbers of sections 4.3, 5.3 and 5.4 were not recomputed.
- The exploratory estimates of `docs/tsz_paper_gaps.md` (0.43 within the allowed β, 0.66 at any β) reproduce exactly with
  their own route and are superseded by the rows above.

*Source: `tsz_foreground_bound.py` on `tsz` (`$TSZ/foreground_bound_r2/{key_table,bounds,degeneracies,model_pairs,
conditioning_documented_route,exploratory_to_reviewed}.csv`, rows with route `sum`).* **What this bound cannot show:** a
spectrum outside these families (two dust components, an index that changes with radius beyond inside/outside);
emission as extended as the halo; the beam difference, which is stated and not corrected (the bands are at 1.88′, the
simulations at 1.6′: a central point source leaks 0.095 of its response past the 1.96′ hole at 1.88′ against 0.040 at
1.6′); the simulation side for any sample other than the mock samples listed.

*Source: the Planck dust results; `tsz_followup_checks.md` sections 1–3; `tsz_mass_differential_results.md` section 3.9.*

**What it cannot show.** Every spectral route assumes one modified blackbody; the Planck-only spectrum is poorly bounded
(one-sided intervals; Planck maps keep their point sources). The dust split assumes y depends on the proxy only through the
halo mass ΔΣ traces; W3 is mostly noise for LRGs (median S/N 1.21 in LRG 1, 0.29 in LRG 4); p comes from three points. BGS is
excluded from the split and its three-band fits fail.

**My reading (provisional; reworded 2026-12-17).** For the LRGs no tested dust residual is large enough to make the
factor 2.2–3.3; the fiducial map's extra leakage is real but central and 10–20% of y. Under decision U49 this is not
taken as showing that the centre is clean: every spectral route assumes one modified blackbody, and deprojecting a modified blackbody
fitted to the mean CIB does not guarantee that the emission of these galaxies is removed. A dust contribution beyond the
hole and common to both maps remains possible; for BGS a foreground dominates the fiducial map.

### 5.6 Wide apertures, 5–15′

> **Summary.** At ACT resolution and with no dust model, LRG 1 at 5–15′ is at 0.88–1.18 (CAP) and 1.02–1.43 (1.96′ hole) of
> the like-for-like lensing-consistent samples of three FLAMINGO runs (errors about 0.2). The ratio rises with aperture (2.0σ
> fiducial, 2.7σ CIB-deprojected), and the 5–15′ hole value exceeds the 1–6′ one by 2.2–3.6σ. BGS is at 0.74–0.99; LRG 2 stays
> at 0.40–0.52; LRG 3 depends on the map; LRG 4 is not usable. All of it rests on 16.5% of the objects; stacked at 1–6′,
> those objects give the full sample's ratios within their errors (LRG 1: 0.43 ± 0.08 against 0.41 ± 0.03), so the rise
> is with scale and not with the object selection (added 2026-11-30).

**At the 5′ Planck beam** the same apertures, objects and randoms, smoothed to 5′, give for LRG 1 over FLAMINGO (standard
sample without cluster mask) 1.21–1.27 ± 0.16 with the Planck-anchored six-band y, 0.96–1.01 ± 0.14 with a free CMB term per
aperture, and 0.76–0.79 and 0.97–1.02 on the fiducial and CIB-deprojected y maps (LRG 2: 0.53–0.55, 0.24–0.26, 0.33–0.35,
0.55–0.57; LRG 3: 0.78–0.85, 0.46–0.50, 0.40–0.43, 0.65–0.71; BGS: 0.40–0.43, 0.45–0.49, 0.41–0.45, 0.50–0.54). The six-band
numbers have no native-resolution counterpart, because the three-band y is unusable there without a CMB term (section
4.6); which CMB treatment to quote is an open decision. **At native resolution** the CAP (`diskring`) and the central-hole CAP
(`diskring_hole`) reproduce the 5′-beam y-map ratios within 5% (LRG 1: 0.79–0.83 and 1.00–1.06), and the 1.96′ hole raises
them (0.90–0.98 on the fiducial map).

![5 arcmin apertures, LRG 1](tsz_project_summary_figs/fig10_cap5_data_vs_sims_LRG_z1.png)

*Figure 24. LRG 1 in 5–15′ apertures at a 5′ beam: data (points, four versions) against simulations (lines), and the ratio.
The thing to take: the data's aperture-integrated y grows faster with R than every simulation's.*

**The cluster mask decides the comparison.** In the data no kept galaxy lies within 6.0 + 21.2 = 27.2′ of a masked cluster.
The mock samples with the 1–6′ cluster mask drop galaxies only within 12.3′, so their outer rings still contain masked
clusters (whose y is in the simulated map) and their simulated CAP collapses from R = 11′ on (LRG 1: data over simulation
1.74 → 3.51 → 6.21): they are not usable here. The wide-aperture mask (section 3.8) drops 4–7% more galaxies in FLAMINGO
(1.6% for LRG 4; 0–2.3% in TNG300-1). These samples give ratios 9–20% above the unmasked ones (LRG 1–3, BGS); the difference
combines the parent's lensing refit after the 12.3′ cut and the further 27.2′ drop, which is not refitted. They are the
like-for-like comparison.

**Data over simulation, like for like** (FLAMINGO L1_m9 unless stated; sums over 5–15′; CAP → 1.96′ hole → 2.59′ hole):

| Sample | Like-for-like sample (lensing status) | Fiducial map | CIB-deprojected | Three FLAMINGO runs, lensing-consistent: CAP → 1.96′ hole (fiducial) |
|---|---|---|---|---|
| LRG 1 | lensing-calibrated, wide mask (consistent) | 0.91 ± 0.17 → 1.13 ± 0.24 → 1.22 ± 0.27 | 1.16 ± 0.18 → 1.45 ± 0.25 → 1.60 ± 0.29 | 0.88–1.18 → 1.02–1.43 (CIB-deprojected 1.12–1.49 → 1.30–1.83) |
| LRG 2 | host cap 2 × 10¹⁴, wide mask (lensing-only) | 0.42 ± 0.16 → 0.46 ± 0.23 → 0.43 ± 0.27 | 0.69 ± 0.17 → 0.82 ± 0.24 → 0.84 ± 0.28 | 0.40–0.46 → 0.40–0.52 |
| LRG 3 | lensing-calibrated, wide mask (lensing-only) | 0.50 ± 0.19 → 0.63 ± 0.28 → 0.64 ± 0.32 | 0.82 ± 0.20 → 1.08 ± 0.29 → 1.17 ± 0.33 | 0.45–0.53 → 0.50–0.66 |
| LRG 4 | lensing-calibrated, wide mask (not calibrated) | 0.17 ± 0.29 → 0.06 ± 0.41 → −0.05 ± 0.46 | 0.67 ± 0.30 → 0.73 ± 0.44 → 0.71 ± 0.49 | – |
| BGS | host cap 2 × 10¹⁴, wide mask (consistent) | 0.74 ± 0.13 → 0.90 ± 0.16 → 0.95 ± 0.18 | 0.89 ± 0.13 → 1.06 ± 0.17 → 1.14 ± 0.19 | 0.74–0.85 → 0.90–0.99 (L1_m9 and Jet) |

- **The hole raises the ratio:** +0.22 ± 0.07 (LRG 1, fiducial; +0.29 ± 0.07 CIB-deprojected), +0.16 ± 0.03 (BGS), +0.04 ± 0.08
  (LRG 2), +0.12 ± 0.10 (LRG 3); the inner part is at 0.45 ± 0.07 (LRG 1) and 0.26 ± 0.07 (BGS) of the simulation.
- **Other simulations and samples.** TNG300-1: LRG 1 0.95 ± 0.18 → 1.30 ± 0.28; BGS 0.65 → 0.82. The HOD fitted to the
  lensing (without the wide mask, so not like for like): LRG 1 0.84 ± 0.16 → 1.06 ± 0.22, against 0.44–0.53 at 1–6′.

**The rise with aperture** (data over FLAMINGO L1_m9, lensing-calibrated sample with the wide mask, CAP):

| Sample | Map | R = 5′ | 7′ | 9′ | 11′ | 13′ | 15′ | 15′ − 5′ |
|---|---|---|---|---|---|---|---|---|
| LRG 1 | fiducial | 0.50 ± 0.13 | 0.64 ± 0.17 | 0.73 ± 0.22 | 0.90 ± 0.24 | 1.17 ± 0.27 | 1.14 ± 0.30 | +0.65 ± 0.32 (2.0σ) |
| LRG 1 | CIB-deprojected | 0.52 ± 0.13 | 0.82 ± 0.18 | 1.03 ± 0.22 | 1.21 ± 0.24 | 1.45 ± 0.28 | 1.42 ± 0.32 | +0.90 ± 0.34 (2.7σ) |
| LRG 2 | fiducial | 0.43 ± 0.11 | 0.44 ± 0.14 | 0.42 ± 0.17 | 0.39 ± 0.21 | 0.33 ± 0.23 | 0.32 ± 0.24 | −0.12 ± 0.26 |
| LRG 3 | fiducial | 0.49 ± 0.14 | 0.40 ± 0.19 | 0.49 ± 0.23 | 0.52 ± 0.26 | 0.56 ± 0.28 | 0.50 ± 0.32 | +0.02 ± 0.35 |
| LRG 3 | CIB-deprojected | 0.49 ± 0.15 | 0.64 ± 0.20 | 0.80 ± 0.24 | 0.89 ± 0.27 | 0.96 ± 0.29 | 0.90 ± 0.32 | +0.41 ± 0.35 (1.2σ) |
| BGS (capped, consistent) | fiducial | 0.42 ± 0.11 | 0.39 ± 0.14 | 0.64 ± 0.16 | 0.93 ± 0.17 | 0.88 ± 0.18 | 0.83 ± 0.21 | – |

The per-aperture errors are strongly correlated (each CAP contains the smaller ones); the last column uses the joint
jackknife of the data. For BGS against the standard sample (excluded) the rise is 2.0σ (fiducial) and 2.8σ
(CIB-deprojected); comparing the mean of R = 11–15′ with that of 5–7′ gives 1.9–2.4σ (LRG 1) and 2.7–3.1σ (BGS). The sample
changes the normalisation, not the shape.

**Against 1–6′** (the same samples, with the cluster mask sized for each scale, FLAMINGO L1_m9):

| Sample | Map | 1–6′: v2 filter → 1.96′ hole | 5–15′: CAP → 1.96′ hole | 5–15′ hole − 1–6′ hole |
|---|---|---|---|---|
| LRG 1 | fiducial | 0.405 ± 0.029 → 0.591 ± 0.048 | 0.91 ± 0.17 → 1.13 ± 0.24 | +0.54 ± 0.24 (2.2σ) |
| LRG 1 | CIB-deprojected | 0.435 ± 0.030 → 0.519 ± 0.051 | 1.16 ± 0.18 → 1.45 ± 0.25 | +0.93 ± 0.26 (3.6σ) |
| LRG 2 | fiducial | 0.441 ± 0.031 → 0.806 ± 0.067 | 0.42 ± 0.16 → 0.46 ± 0.23 | −0.35 ± 0.24 |
| LRG 3 | CIB-deprojected | 0.340 ± 0.029 → 0.468 ± 0.071 | 0.82 ± 0.20 → 1.08 ± 0.29 | +0.61 ± 0.30 (2.0σ) |
| BGS | fiducial | 0.220 ± 0.032 → 0.518 ± 0.045 | 0.74 ± 0.13 → 0.90 ± 0.16 | +0.38 ± 0.16 (2.3σ) |
| BGS | CIB-deprojected | 0.230 ± 0.032 → 0.395 ± 0.045 | 0.89 ± 0.13 → 1.06 ± 0.17 | +0.66 ± 0.17 (3.9σ) |

The error of the difference treats the two scales as independent. They are not: the 5–15′ objects are a 16.5% subset of the
1–6′ ones, on the same sky, so the true error of the difference is likely smaller and the significances understated; but the
object sets also differ, which adds a selection difference that no error here covers (the next block tests it). At R = 5′
LRG 1 (0.50 ± 0.13) meets the 1–6′ value under the hole (0.59 ± 0.05): the two scales join at about 0.5–0.6, and the rise
happens beyond 7′.

**The same objects at both scales (added 2026-11-30).** The objects kept at 5–15′ ("kept": no masked pixel within 21.2′;
98,458 of the 436,690 LRG 1 objects stacked at 1–6′) were stacked with the 1–6′ filters, next to the rest ("dropped") and
the full sample, and compared with the simulated wide-mask samples evaluated at 1–6′. Data over FLAMINGO L1_m9, fiducial y
map, the like-for-like sample of the table above; the v2 filter (or the CAP) → the 1.96′ hole:

| Sample | Full sample, 1–6′ | Kept objects, 1–6′, mask-matched randoms | Kept objects, 1–6′, full-sample randoms | Kept objects, 5–15′ |
|---|---|---|---|---|
| LRG 1 | 0.405 ± 0.029 → 0.591 ± 0.048 | 0.431 ± 0.079 → 0.570 ± 0.131 | 0.363 ± 0.059 → 0.476 ± 0.097 | 0.914 ± 0.170 → 1.131 ± 0.236 |
| LRG 2 | 0.441 ± 0.031 → 0.806 ± 0.067 | 0.421 ± 0.077 → 0.762 ± 0.167 | 0.364 ± 0.060 → 0.625 ± 0.131 | 0.417 ± 0.162 → 0.457 ± 0.233 |
| LRG 3 | 0.316 ± 0.029 → 0.578 ± 0.070 | 0.326 ± 0.080 → 0.579 ± 0.192 | 0.265 ± 0.055 → 0.462 ± 0.134 | 0.503 ± 0.188 → 0.627 ± 0.280 |
| LRG 4 | 0.438 ± 0.058 → 0.809 ± 0.121 | 0.493 ± 0.133 → 0.891 ± 0.309 | 0.383 ± 0.101 → 0.660 ± 0.230 | 0.170 ± 0.286 → 0.059 ± 0.413 |
| BGS | 0.220 ± 0.032 → 0.518 ± 0.045 | 0.258 ± 0.079 → 0.527 ± 0.110 | 0.110 ± 0.061 → 0.341 ± 0.087 | 0.742 ± 0.127 → 0.900 ± 0.157 |

On the CIB-deprojected map: LRG 1 0.435 ± 0.030 → 0.519 ± 0.051 (full), 0.450 ± 0.080 → 0.477 ± 0.135 (kept, mask-matched
randoms), 1.160 ± 0.182 → 1.446 ± 0.250 (kept, 5–15′); BGS 0.230 ± 0.032 → 0.395 ± 0.045, 0.273 ± 0.079 → 0.389 ± 0.115,
0.890 ± 0.135 → 1.059 ± 0.166.

- **The kept objects are not a high-y subset.** At 1–6′ they give the full sample's ratio to the simulations, with the
  hole and without it, in every sample. For LRG 1 the same objects are at 0.57 ± 0.13 under the 1–6′ hole filter and at
  1.13 ± 0.24 under the 5–15′ one (+0.56 ± 0.27; +0.97 ± 0.28 on the CIB-deprojected map; BGS +0.37 ± 0.19 and
  +0.67 ± 0.20; derived, the two errors treated as independent although the objects are the same). A selection effect
  would need the kept objects to carry about twice the full sample's y at 1–6′.
- **In the data alone**, kept over full with the v2 filter on the fiducial map is 0.89 ± 0.13, 0.83 ± 0.11, 0.82 ± 0.15,
  0.87 ± 0.20 and 0.50 ± 0.25 (LRG 1–4, BGS; joint jackknife) with the full sample's random correction, and 1.06, 0.95,
  1.01, 1.12 and 1.17 with the mask-matched one (derived; the kept stack's own error is 18–31% of its value). Kept minus
  dropped is negative in all five samples with the full-sample randoms (−0.8, −1.6, −1.2, −0.7, −2.1σ; the samples share
  the sky, so these are not five independent results). Kept and dropped have the same mean redshift (to 0.0004) and mean
  stellar mass (to 0.003 dex).
- **The random correction depends on the mask selection.** The mask-matched correction (`random-s1` positions that pass
  the same 5–15′ test) minus the full-sample one is positive in all twenty combinations of sample, filter and y map, at
  0.3–2.6σ each (1.3σ for LRG 1 and 2.6σ for BGS with the v2 filter on the fiducial map): random positions far from every
  mask hole give a lower stack than random positions overall. The mask-matched correction is the like-for-like one, and
  it is the one the 5–15′ stacks use; it has one random set.
- **Limit.** The simulated wide mask models only the cluster holes (it drops 0–7% of the simulated galaxies), while most
  of the data's loss comes from the other holes, so the simulated side of this comparison barely changes between the
  full and the wide-mask sample (0.97–1.00); the data-only comparison is the cleaner half.

![Data over simulation: full sample and kept objects at 1-6 arcmin, kept objects at 5-15 arcmin](tsz_project_summary_figs/fig26_wide_subset_data_over_sim.png)

*Figure 25b (added 2026-11-30). Data over FLAMINGO L1_m9 for the five samples: the full sample at 1–6′ (green triangles),
the objects kept at 5–15′ stacked at 1–6′ with the full-sample random correction (blue circles) and the mask-matched one
(purple diamonds), and the same objects at 5–15′ (orange squares). Top: the v2 filter and the CAP; bottom: the 1.96′ hole
versions; left: the fiducial y map; right: the CIB-deprojected one. Like-for-like samples as in the table. Source:
`$TSZ/widesel/compare/ratios.csv`. The thing to take: at 1–6′ the kept objects sit on the full sample; for LRG 1 and BGS the
same objects are higher at 5–15′.*

![Data over simulation against scale, LRG 1 and BGS](tsz_project_summary_figs/fig21_scale_LRG1_BGS.png)

*Figure 25. Data over simulation in y against filter radius, LRG 1 (top) and BGS (bottom), fiducial (left) and
CIB-deprojected (right) y maps. Filled markers, solid lines: the 1–6′ filters per lensing bin (black: v2 filter; orange,
blue: central-hole v2 filter at 1.96′, 2.59′); open markers, dashed lines: the 5–15′ apertures (black: CAP; orange, blue:
central-hole CAP). Reference: FLAMINGO L1_m9, the lensing-calibrated sample (LRG 1) or the 2 × 10¹⁴-capped sample (BGS, whose
standard sample the lensing excludes), each with the cluster mask matching the filter's reach. Errors: data jackknife and
simulation bootstrap, strongly correlated between apertures. Shaded: the per-bin range over the lensing-consistent samples
of three FLAMINGO runs for the 1.96′-hole filters (derived; only summed ranges are quoted in the text). The two scales use
different filters and object sets (73% and 16.5% of LRG 1). Source: `$TSZ/hole/compare/ratio_bins.csv`,
`$TSZ/wide_hole/compare_widemask/ratio_bins.csv`. The thing to take: within 6′ the data sit at about 0.5–0.6 of the
simulations once the central 2′ is removed, and by 11–15′ they reach or exceed them, more so on the CIB-deprojected map.*

*Source: `tsz_wide_hole_results.md` sections 5.6, 6.2, 7.1–7.4; the 5′-beam numbers from the Planck dust results; the kept
objects at 1–6′: `checks/tsz_wide_subset_check.py` on `tsz` (`$TSZ/widesel/compare/{ratios,data_sums,sample_stats}.csv`,
stacks `$TSZ/stacks/widesel_*`).*

**What it cannot show.** τ and temperature (not detected at these apertures). The 16.5% of objects are representative at 1–6′
only to the precision of that test (about 20% for LRG 1, with a random correction that itself depends on the mask
selection). The point-source and other mask holes that remove most of the data's 83% are modelled by no mock sample, and the
wide-mask samples are not refitted. Extended dust: no dust model, the 220 GHz band not detected, the three-band y unusable,
the two y maps 4–5σ apart. Precision: errors 16–22% of the ratio for LRG 1 and BGS, 25–65% for LRG 2–3. The lensing calibrates
the mock samples below 6.3′, not the 10–21′ that the apertures and rings reach (two-halo terms). One random set.

**My reading (provisional).** The LRG 1 agreement at 5–15′ is not made by the 5′ beam or the dust model, and removing the
central 2′ raises it. "A deficit at 3–6′ that is recovered by 10–15′" is supported at about 2σ within the test and 2.2–3.6σ
between scales for LRG 1, 2–4σ for BGS with its lensing caveats; not for LRG 2, map-dependent for LRG 3. A central
foreground cannot produce the rise (it persists under the hole); a large-scale component that differs between the y maps,
correlated CMB noise and untested two-halo terms can. The object subset no longer can (added 2026-11-30): the same objects
sit at the full sample's ratio at 1–6′. (2026-12-17: the closing sentence on where a genuine deficit would have to lie is
withdrawn. No deficit at 3–6′ is claimed, the ratio there depending on the mock sample; what the paper states is the
agreement with the simulations at 5–15′ for LRG 1 and BGS.)

### 5.7 The optical depth against simulations, and the velocity zeroing

> **Summary.** "τ agrees with the simulations" holds for LRG 1 (0.83–1.18), holds for BGS with the velocity-zeroing and
> calibration caveats (0.87–1.23), fails at about 2σ for LRG 3 (0.55–0.63), and cannot be made for LRG 2 and 4. The BGS
> production kSZ is 10.2% ± 2.8% lower than with per-cap and redshift-slice velocity zeroing; the LRG kSZ does not move.

Data over simulation in τ (v2 filter, sums over R0 ≥ 2.875′, three FLAMINGO runs, direct τ, over the lensing-consistent or,
for LRG 2–3, lensing-only samples):

| Sample | τ detection | Lensing calibration of the mock samples | τ, data over simulation |
|---|---|---|---|
| LRG 1 | 2.9σ | lensing-consistent samples exist (five per run) | 0.83–1.18 (errors 0.29–0.40) |
| LRG 2 | 1.1σ | calibrated, none lensing-consistent | not quotable (0.22 ± 0.20 for the standard sample) |
| LRG 3 | 2.6σ | calibrated on the lensing alone | 0.55–0.63 (errors 0.21–0.24): low at about 2σ |
| LRG 4 | 1.4σ | none calibrated | 0.49 ± 0.36 for the standard sample: not a calibrated comparison |
| BGS | 3.9σ | lensing-consistent samples exist, the standard one excluded; six-bin lensing provisional | 0.87–1.23 (errors 0.22–0.32) |

For LRG 1 the range over the standard sample alone is 0.84–1.13 (section 5.1). For BGS, 0.82 ± 0.21 is the standard sample
in L1_m9 (excluded by the lensing), 0.82–0.90 the same sample under the three filters (section 5.3), and 0.87–1.23 the
lensing-consistent samples of the three runs. All BGS values carry the production velocity zeroing.

**The velocity zeroing.** The BGS production catalogues are zeroed once over the whole catalogue (mean 28.76 km/s; cap means
14.67 and 42.08 km/s). Zeroing per Galactic cap and 0.1 redshift slice raises the BGS full-sample kSZ (0.177 ± 0.038 μK over
R0 ≥ 2.875′) by **10.2% ± 2.8% (3.7σ; 8.4% ± 1.6% over all nine bins)**; 0.91 of the change is the predicted N v̄ T̄ term
(slice mean velocities of −60.6 to +65.1 km/s times their mean filtered temperatures). Per cap alone changes nothing
(0.990 ± 0.011). No LRG full sample moves by more than 1.4σ (LRG 1: 0.999 ± 0.019); zeroing over the stacked objects
themselves gives small, resolved shifts (+1.9%, +3.4%, +2.5%, −0.25% for LRG 1–4). The velocity-shuffle null fails for the
BGS thirds (and for LRG 3's full sample and the lowest thirds of LRG 1–3) under the catalogue-mean convention, each failure matching its predicted N v̄ T̄, and
passes for the BGS thirds under the production subsample convention and per cap × slice.

![kSZ zeroing, BGS](tsz_project_summary_figs/fig20_ksz_zeroing_BGS.png)

*Figure 26. BGS: the kSZ summed over R0 ≥ 2.875′ under each zeroing scheme over the production one, for the full sample, the
stellar-mass thirds and the six percentile bins; one colour per scheme (code names, Appendix B); errors from the bootstrap
of the difference. The thing to take: zeroing per cap and redshift slice raises the full-sample kSZ by about 10%; per cap
alone (blue) leaves it unchanged.*

*Source: `tsz_hole_filter_results.md` sections 4.3, 5.1, 6.1 (`$TSZ/hole/compare/headline_variants.csv`);
`tsz_followup_checks.md` section 4 (`$TSZ/ksz_zeroing/`).*

**What it cannot show.** A difference between zeroing schemes says the choice matters, not which is right; only zeroing over
the stacked objects removes the N v̄ T̄ term exactly. The BGS zeroing under the hole filters was not computed. τ sums at
1.1–2.9σ cannot test the mock samples' mass dependence.

---
## 6. Discussion

> **Summary (rewritten 2026-12-17, decisions U49–U57).** The y maps are contaminated within about 2′ of the galaxies, so
> the centre is masked on data and simulations alike and is not interpreted. Outside the 1.96′ hole the tSZ is detected in
> all five samples. Against the standard sample the y there is low (LRG 1: 0.54 ± 0.04; BGS: 0.31 ± 0.03), but over the
> mock samples the lensing allows it spans 0.54–0.95 and 0.37–1.16, and in LRG 2 lensing-allowed samples reach 1; the
> temperatures outside the hole lie at the low end of the simulated ranges, consistent with them within their errors
> (corrected 2026-12-17). No y or temperature deficit is claimed. At 5–15′ LRG 1
> and BGS agree with the simulations. The two y maps differ by 10–24% outside the hole. LRG 1 and BGS are the lead
> samples; all five are reported. With the v2 filter the LRG y is below the simulations for every mock sample the lensing
> allows, a number that includes the contaminated centre. BGS is foreground-dominated on the fiducial map inside the hole.

**What the measurement supports (provisional; reordered and reworded 2026-12-17).**
- A tSZ detection outside the 1.96′ hole in five samples (12.4, 12.2, 8.3, 6.7 and 11.6σ on the fiducial map; section
  4.8), with y, τ and their ratio outside the hole for LRG 1, LRG 3 and BGS on the same objects (added 2026-12-17).
- Direct evidence that the y maps are contaminated inside that radius: the 220 GHz signal is confined there, the BGS
  central y is negative, and the central y depends on the map (section 4.5; added 2026-12-17).
- A tSZ detection at 7.0–14.3σ per sample with the v2 filter, with a pipeline amplitude calibrated on clusters to 0.6% over R0 ≥ 2.875′
  (3.4% over all nine bins; corrected 2026-12-14). A clean-room recomputation from the per-object filtering files
  reproduces the LRG 1 and LRG 3 sums, fractions kept and τ to parts in a million, and their jackknife errors to the
  scatter between patchings, about 10% (added 2026-12-14; Appendix D).
- With the v2 filter (`DSigma_lensing`), in LRG bins 1–3, a y below the simulations on every y map and for every mock sample
  that the lensing allows (0.28–0.65 over those samples and three FLAMINGO runs; 0.30–0.45 for the standard sample). This
  includes the contaminated centre and is given for comparison with earlier small-scale measurements, not interpreted.
- In every LRG bin the central-hole v2 filter (`DSigma_lensing_hole`) keeps more y than any simulated
  sample, and the part it removes is at about a fifth of the simulation; in LRG 1 that part is at 0.87 of the simulation in
  τ. These are measurements of the contaminated region and are not interpreted (reworded 2026-12-17; the sentence
  "something within 1.96′ lowers y and leaves τ alone" is withdrawn as a statement about the gas). The inner τ stands on
  its own as a statement about gas mass.
- For that central part, supporting material only: a bound for stated foreground families (added 2026-12-14, section 5.5): with tSZ plus one
  modified blackbody the three bands put the inner y of LRG 1 at no more than 0.50 of the simulation within the dust index
  they allow, and 0.71 at any index; with a radio term at its 2σ limit, 0.81 (LRG 3: 0.31, 0.47, 0.80). With the radio
  amplitude free the bands set no limit, so the bound is conditional on the radio emission.
- Under the hole, LRG 1 below the standard (0.54 ± 0.04) and HOD-fitted (0.44–0.53) samples, flat with radius; LRG 3 below
  its lensing-allowed samples (0.46–0.66 over three FLAMINGO runs).
- At 5–15′, at ACT resolution and with no dust model, LRG 1 at 0.88–1.18 (CAP) and 1.02–1.43 (hole) of like-for-like
  lensing-consistent samples, rising with aperture at about 2σ. The objects kept at those apertures give the full sample's
  ratios at 1–6′, so the rise is with scale and not with the object selection (added 2026-11-30).

**What it does not support.**
- Anything about the pressure or temperature of the gas inside the hole (added 2026-12-17, decision U49).
- A y deficit outside the hole (reworded 2026-12-17): for LRG 1 the ratio spans 0.54–0.95 over the lensing-consistent
  samples and for BGS 0.37–1.16; for LRG 2 the
  lensing-allowed samples reach 0.98 ± 0.09 and 1.08 ± 0.09.
- A temperature deficit: the three measured temperatures lie just below the coldest allowed mock sample, each consistent with it within its uncertainty (corrected 2026-12-17)
  (section 5.3; added 2026-12-17).
- Which y map is right outside the hole: they differ by 10–24% (added 2026-12-17).
- "The pressure is a factor 2.2–3.3 below the simulations" as a statement about the gas: that factor includes the
  contaminated centre and depends on the mock sample, and at 5–15′ there is none for LRG 1.
- The v2-filter temperatures (0.39–0.49 keV) as gas temperatures: they include the contaminated centre.
- A mass-independent offset: the offset model is rejected with six stellar-mass bins for LRG 1.
- "The gas is where the simulations put it" beyond LRG 1, and for BGS only with its caveats (section 5.7).
- A recovery at 5–15′ beyond LRG 1 and BGS; any BGS statement from the fiducial y map with the v2 filter.

**Questions a referee would ask of the simple reading, and what answers each.** The table is kept from the version of
2026-12-14; its test columns stand. Its last column weighed three explanations of a deficit: (1) a foreground at or
around the galaxies; (2) the mock samples' satellite and host-mass content; (3) a genuine pressure deficit. Under
decision U49 (2026-12-17) the centre is not interpreted and no deficit is claimed outside the hole, so that column is
withdrawn as a weighing of explanations and stays only as a record.

| Question | Test (section) | What it shows | What it cannot show | Bearing on (1), (2), (3) (withdrawn 2026-12-17; record only) |
|---|---|---|---|---|
| Could a negative CIB or dust residual at the galaxies mimic a tSZ deficit? | Central-hole v2 filter on data and simulations; dust-proxy split (4.5, 5.3, 5.5) | A low inner y in every LRG bin (in LRG 1 the inner τ is not low); the fiducial map's extra leakage (10–19% of y) lives inside 1.96′; for BGS a negative central y (5.9σ) | Extended dust beyond the hole; the leakage common to both maps; what the low inner y is (not interpreted: decision U49) | (1) supported for the central part; (2) not the central part (it would move τ too); (3) a lower central pressure also fits |
| Does smoothing to the Planck beam spread a central residual into the 5–15′ apertures? | Central-hole CAP at ACT resolution, like-for-like cluster mask (4.6, 5.6) | The 5′-beam y-map ratios reproduced within 5%; the hole raises them; LRG 1 at or above the simulations; the objects kept at 5–15′ give the full sample's ratios at 1–6′ (added 2026-11-30) | τ (not detected); extended dust (maps 4–5σ apart at galaxy positions and in agreement at random positions for LRG 1–4; for BGS 2.9σ apart, with a random-position shape of χ² 22.7 for 6; corrected 2026-12-14) | (1) a central foreground cannot make the rise with aperture; (2) moves the ratios by about 25%, not their shape; (3) for LRG 1 none at 5–15′ |
| Do the dust routes depend on assuming one modified blackbody? | Moment-deprojected maps; dust spectrum from dust-dominated bands; dust-proxy split; the hole (4.3, 5.5) | No test raises the LRG y by more than about 20%; the larger departures lower it | Each route is still one spectrum; the maps remove a whole-sky spectrum; the split is confounded by halo mass | (1) not excluded beyond the hole |
| Is the 5′ six-band comparison too model-dependent to support a large-radius recovery? | Planck-only spectrum; inner/outer spectra; wide apertures with a hole (5.5, 5.6) | The y-map result stands at native resolution without a dust model | The six-band numbers keep their CMB-term dependence and have no native counterpart | – |
| Does τ agree with the simulations in every sample? | τ per sample against lensing-consistent samples; velocity zeroing (5.7) | Yes for LRG 1; for BGS with caveats; low at about 2σ for LRG 3 | LRG 2 and 4 (τ at 1.1σ, 1.4σ; LRG 4 not calibrated) | In LRG 3 the deficit is partly in τ |
| Could the mock sample set the deficit? | Mass-tail variants, HOD, lensing across six stellar-mass bins (5.4) | y moves by a factor of about 2 between samples with acceptable lensing; the standard sample's mass dependence is wrong in the lensing; with the HOD fitted to the lensing y keeps a scale factor of about 0.5 | No sample fits the lensing bin by bin; the lensing offset not converted into a y offset; the lensing does not fix the satellites of hosts above 10¹⁴ M☉ (47% of the y, 18% of the ΔΣ; added 2026-11-30) | (2) the largest lever; (3) the y step near the 60th percentile does not line up with the lensing step near the 40th, so until a sample fits the lensing per bin a genuine deficit in the lower 60% cannot be separated from a mock-sample error: not interpretable yet |
| Could radio sources matter? | NVSS cuts at 1′ and at 2.1′, on data and randoms alike (4.5); a radio term in the three-band fit (5.5) | The 1′ cut lowers the hole-filter y (5.3σ in LRG 1) and leaves the v2-filter y unchanged; the 2.1′ cut lowers both (LRG 1: −13% at 3.0σ and −22% at 4.5σ), and would seem to raise y if the randoms did not carry the cut (added 2026-12-14) | No simulated radio-clean sample; the three bands set no limit on the central y once the radio amplitude and the dust index are both free (5.5) | (1), (2): radio-loud galaxies may sit in more massive haloes (untested) |

**The test that would separate them (my suggestion; not pursued, see the end of the paragraph).** A mock sample that fits the lensing of LRG 1 in each of the six
stellar-mass bins (none of the fourteen does now), compared with the y under the central-hole v2 filter. If the ratio outside
the hole goes to about 1, the deficit was the mock sample; if it stays near 0.5 while the 220 GHz signal under the hole and the
wide apertures show no extended foreground, the deficit is genuine. Added 2026-11-30: the machinery for this test exists
(section 5.4), and validating it showed that fitting the six-bin lensing is not enough. The lensing fixes about three
directions of a mock sample's host-mass content and leaves the satellites of hosts above 10¹⁴ M☉ free, and those carry
about half of the y. The test therefore also needs a stated prior on that occupation, or a second observable that
measures it (the fraction of the stacked galaxies in or near optical clusters). Not pursued: the paper quotes the spread
over the lensing-allowed samples with no prior (decision U46, 2026-12-14), and the cluster-membership fraction is not
pursued (decision U54, 2026-12-17; it can be reopened). The outline (its section 7) names what would decide the matter
instead: a second dust band at arcminute resolution, which would allow the centre to be used; a lower-noise τ, which
limits every temperature; a constraint on the massive-host tail of the samples, which is what would narrow 0.54–0.95.

**What is robust and what is not, per sample** (reworded 2026-12-17: "the contaminated centre" stands for the evidence
of section 4.5, which earlier versions listed as a "central y component"; LRG 1 and BGS are the lead samples, decision
U51).

| Sample | Robust | Not robust |
|---|---|---|
| LRG 1 | Detection (14.0σ; 12.4σ outside the 1.96′ hole); the contaminated centre (the hole keeps more y than any simulated sample and 0.29 of the 220 GHz signal); y, τ and their ratio outside the hole; y below every lensing-allowed sample with the v2 filter (which includes the centre), and below the standard and HOD samples under the hole; τ consistent with the simulations; at or above the simulations at 5–15′ | A y deficit outside the hole (0.54–0.95 over the lensing-consistent samples); a temperature deficit; anything about the gas inside the hole; the 5–15′ map dependence (the object subset is tested: section 5.6); the y step across stellar mass |
| LRG 2 | Detection (14.3σ; 12.2σ outside the hole); the contaminated centre | The two routes disagree (0.69–0.81); the HSC subsample is 2.4σ low; τ unreliable, and consistent with zero outside the hole (−0.1σ, unexplained); the standard sample outside the lensing-consistent set and lensing-allowed samples reach 1 under the hole; no recovery at 5–15′ |
| LRG 3 | Detection (11.0σ; 8.3σ outside the hole); the contaminated centre; y below every lensing-allowed sample under every 1–6′ filter (none of them lensing-consistent: no τ test) | τ low at about 2σ with the v2 filter and at 1.8σ against zero outside the hole; 5–15′ depends on the y map |
| LRG 4 | Detection (7.5σ; 6.7σ outside the hole); the contaminated centre | No lensing-calibrated sample; τ at 1.4σ; not detected at 5–15′ on the fiducial map |
| BGS | Detection (7.0σ; 11.6σ outside the hole); a negative central y on the fiducial map (5.9σ) with all the 220 GHz signal inside 2′, the clearest case of the contamination; τ outside the hole at 3.3σ; agreement with the simulations at 5–15′ (0.74–0.99) | The fiducial-map v2-filter y; the three-band fit; a y or temperature deficit outside the hole (0.37–1.16 over lensing-consistent samples; the standard sample fits the lensing less well than the capped and centrals-only ones); the six-bin lensing (provisional, not rerun: decision U53); the kSZ (10% zeroing dependence, quoted as a systematic: decision U52) |

Across samples, also not robust: which y map is right outside the hole (10–24%; added 2026-12-17); the spread of the y-map family (5–16 times the statistical error per bin for LRG 1,
3.7–34.5 over all samples; corrected 2026-12-14); the
temperature's linear dependence on r_V (0.60–0.71 in the simulations); the temperature fits, guarded against failure but not
tested for goodness of fit. Consequences for the f_gas paper are collected in Appendix E.

---

## 7. Is this a paper?

> **Summary (rewritten 2026-12-17, decisions U49–U57).** In substance yes, with this headline: the tSZ outside a 1.96′
> central hole through the kSZ and lensing filter, in five samples with LRG 1 and BGS leading; the centre masked because
> the y maps are contaminated there; y, τ and a temperature outside the hole that are consistent with the
> lensing-allowed mock samples within their errors (the temperatures at the low end; corrected 2026-12-17), the range of
> those samples being the quoted systematic; agreement with the simulations at 5–15′ for LRG 1
> and BGS. The earlier headline (a central y component that τ does not share, and a deficit outside 2′) is withdrawn
> (Appendix D). The current statement of the paper is `docs/tsz_paper_outline.md`; the remaining work is in section 8.

**Scientific value (my assessment; reworded 2026-12-17).** A small-scale pressure deficit for DESI
LRGs is already in the literature (section 1.1), most closely Siegel et al. 2026; it is measured where this work finds
the y maps contaminated: these data do not establish it, and cannot say that it is absent. What this work adds:
- the temperature *measured* on the same spectroscopic galaxies with one filter for tSZ, kSZ and lensing, quoted outside
  the hole (the v2-filter value includes the contaminated centre);
- filters with a central hole applied identically to data and simulations at 1–6′ and 5–15′, which remove the region
  where the y maps are contaminated, whatever the spectrum of the contaminant, which the closest prior work in section 1.1
  does not do in this form;
- the spread of lensing-matched mock samples carried as the systematic of every comparison;
- five simulations, each with its sample matched to the lensing, and a test of the mock samples' mass dependence on the
  lensing itself, across six stellar-mass bins;
- the validation chain (section 5.2) and the dust tests (section 5.5).

What it does not have: a deficit outside 2′ that is independent of the mock sample, and it does not claim one. The
wide-aperture result does not rest
on a dust model, but it has errors of about 20%, uses 16.5% of the objects, and has no τ. Framed as the measurement outside
the hole, with the mock spread as its systematic and no claim about the gas inside, it is a paper (decision U49:
"A more modest and true paper is better than a less modest and false paper"); framed as "the pressure is a factor 2.2–3.3
below the simulations", or as a central component read as gas, it is not supported.

**What a referee would still ask.**
1. Which mock sample, and why: none fits the lensing across stellar mass. (Decided 2026-12-17, U55: the standard sample
   as the reference for every sample, the range over the lensing-allowed samples beside it.)
2. Why the centre is masked, and what is lost with it: for LRG 1 the hole removes the halo out to about R500c of the hosts
   that dominate y, and the corresponding radius for BGS has not been worked out (reworded 2026-12-17); the simulations have
   no radio-clean sample.
3. The result in physical terms: Y against lensing mass, or a pressure profile, next to the cluster relation that the
   pipeline reproduces.
4. Which y map, and why (decided 2026-12-17, U50: the fiducial map for the headline, the CIB-deprojected one beside it);
   the 10–24% difference between the maps outside the hole (section 5.5); the 4–5σ difference between the maps at 5–15′
   (absent at random positions, with an onset at 7′ in every redshift bin: section 4.6).
5. Whether the 16.5% of objects kept at 5–15′ behave like the full sample: at 1–6′ they do, within about 20% (section 5.6;
   added 2026-11-30).
6. The temperature's dependence on r_V, the velocity reconstruction and the mean-velocity convention (decided 2026-12-17,
   U52: the f_gas paper's conventions, their effects quoted as systematics).
7. Independent reproduction; and how the result differs from Siegel et al. 2026, quantitatively.

**What could still overturn the result** (my ranking, most to least likely to matter):
1. *The mock sample*: a sample that fits the lensing in every stellar-mass bin could move LRG 1 outside the hole anywhere in
   0.5–1, and the lensing alone will not say where (section 5.4, added 2026-11-30).
2. *Extended foreground beyond the hole* (satellites, neighbours, two-halo CIB); the two y maps differ by 4–5σ at 5–15′.
3. *The object subset at 5–15′* (16.5%, far from every mask hole): tested at 1–6′, where it gives the full sample's ratios
   (section 5.6, added 2026-11-30); what remains is that no mock sample has the point-source holes.
4. *The simulations' y below 10¹⁴ M☉,* where the catalogue check loses power, and the lowest stellar-mass bins.
5. *r_V and the velocity reconstruction,* for the temperature (not for the y deficit).

Added 2026-12-17, not ranked: the y-map difference outside the hole (10–24%), and the change of y under the radio cut,
whose step from the 1′ to the 2.1′ cut is not understood (section 8).

**Outline.** Superseded by `docs/tsz_paper_outline.md` (rewritten 2026-12-17), which leads with the measurement outside
the hole, has LRG 1 and BGS as the lead samples with all five reported (decision U51), and moves the inner part and the
foreground bound to an appendix. The outline suggested here earlier (a section on "the central component and the deficit
outside the hole"; LRG 1, 3 and 4 as the headline, LRG 2 and BGS in an appendix) is withdrawn.

---

## 8. Next steps

> **Summary.** All suggestions below are mine. First a mock sample that fits the lensing across stellar mass, then two cheap
> checks of the wide-aperture result, the BGS lensing decision, and a radio-clean sample in the simulations. Added
> 2026-11-30: step 2 is done (sections 4.6 and 5.6), and for step 1 the machinery exists (section 5.4) and waits on a prior
> or a second constraint. The later planning document `docs/tsz_paper_gaps.md` has a fuller work list. Added 2026-12-14:
> the user decided that the paper quotes the spread over the lensing-consistent mock samples as the systematic, with no
> prior from published HODs and no posterior from the reweighting (decision U46), so step 1 is closed unless the
> cluster-membership fraction is approved later; steps 5 and 10 are done, and of step 4 the data side (sections 4.5, 4.7
> and 5.5, Appendix D). Added 2026-12-17: the author's decisions U49–U57 close steps 3, 8 and 11 and the
> cluster-membership part of step 1 (marked in the table); steps 6 and 7 are not in the outline's work list. The
> remaining work is the list under the table, taken from section 8 of `docs/tsz_paper_outline.md`.

| # | Step | Why | Cost | Needs from you |
|---|---|---|---|---|
| 1 | *Closed 2026-12-14 by decision U46 (the spread is quoted); the cluster-membership fraction is not pursued (decision U54, 2026-12-17); kept for the record.* **A mock sample fitted to the lensing in each stellar-mass bin** (e.g. an HOD with a free satellite fraction, or abundance matching with a mass-dependent scatter), then y under the central-hole v2 filter against it. *Machinery done 2026-11-29 (reweighting of the existing simulated galaxies); the fit is not run* | The one test that separates the mock sample from a genuine deficit; none of the fourteen samples fits the six-bin lensing | A sampler on the existing per-galaxy files; no new stacks | The prior: how far the satellite occupation of hosts above 10¹⁴ M☉ may move (an HOD-shaped satellite term, a satellite-fraction range), or approval of a second constraint (the cluster-membership fraction from an external catalogue) |
| 2 | *Done 2026-11-29.* **Two cheap checks of the wide-aperture result** from existing per-object files: (a) whether the 16.5% of objects kept at 5–15′ behave like the full sample at 1–6′ (a v2-filter and central-hole stack on them); (b) whether the jump between the two y maps at 7′ also appears at random positions | (a) separates object selection from scale; (b) says whether the 4–5σ map difference is tied to the galaxies | Offline stacks of existing filtering files; under an hour each | – |
| 3 | *Closed 2026-12-17 by decision U53: not run; BGS is left out of the stellar-mass argument.* **Decide on the exact BGS six-bin lensing** (a fresh lensing run per stellar-mass bin) | Every BGS six-bin lensing statement is provisional | About 410 GB of new tables on scratch | The decision |
| 4 | *Data side done 2026-12-14 with the 2.1′ NVSS cut (section 4.5); the simulated sample and a deeper catalogue remain.* **A radio-clean sample in the simulations**, and a deeper radio catalogue than NVSS on the data | The NVSS cut moves the LRG 1 hole-filter y by 5.3σ (BGS 6.1σ), with no simulated counterpart | One simulation selection and one restack | Which radio catalogue |
| 5 | *Done 2026-12-14 (section 4.7).* **A temperature under the hole with a joint y–τ covariance**, and the likelihood estimator under the hole | The v2-filter temperature includes the contaminated centre; the derived hole value treats errors as independent | Offline, existing files | – |
| 6 | **Convert the lensing offset into the y offset it implies** through each mock's y–mass relation | Says how much of the LRG 1 and BGS y offsets the mock's mass dependence explains | Analysis of existing outputs | – |
| 7 | **Y against lensing mass** and a pressure-profile fit, with and without the hole | Turns ratios into a result others can compare with | New code; a few days | Agree the form |
| 8 | *Decided 2026-12-17 by decision U50: the fiducial map carries the headline, the CIB-deprojected map is given beside it; the family of y maps under the hole filter remains (list below).* **Choose the y map** and quote the family spread as a systematic | Needed for any headline number | Analysis of existing stacks | The choice |
| 9 | **Complete the wide-aperture test:** a second random set; the point-source mask holes in the mock samples; the wide-mask samples refitted; a CMB term in the three-band fit | Each removes a caveat of section 5.6 | One to two allocations | – |
| 10 | *Done in part 2026-12-14: a clean-room recomputation by a fresh agent from the per-object filtering files, LRG 1 and LRG 3 (Appendix D); the filtering itself, the three-band route and the simulations are not covered.* **Independent reproduction** of the headline numbers, the hole filters included | Everything is from one pipeline | A day | Who does it |
| 11 | *Scope decided 2026-12-17 by decision U51: LRG 1 and BGS are the lead samples and all five are reported; the suggestion in brackets is withdrawn. The reading remains (list below).* **Scope** (LRG 2 and BGS in an appendix; BGS only with the hole) and **positioning** (read Siegel et al. 2026 and Moore et al. 2026 closely) | Keeps the headline clean; the closest prior work makes a similar claim | Reading | The decision |

**Remaining work, in the outline's order (added 2026-12-17; `docs/tsz_paper_outline.md` section 8).**
1. Read every citation against its paper, and how Moore et al. 2026 (arXiv:2609.08939) treat random positions under
   their radio cut.
2. The checks that were made with the v2 filter only, repeated with the hole filter: the cluster known answer (section
   5.2), the BGS velocity zeroing (section 5.7), the family of y maps (section 4.3).
3. The radio step from the 1′ to the 2.1′ cut (section 4.5): its error, and whether chance alignments at galaxies and at
   random positions are statistically the same. The excess of matched galaxies over chance is about 3.4% of LRG 1 at 1′
   and 3.6% at 2.1′, so the wider cut removes almost only chance alignments, yet the y outside the hole falls further
   (−13% → −22%). Not understood; it needs this check before it is quoted.
4. Why the LRG 2 kSZ outside the hole is consistent with zero (−0.1σ) while its inner part is detected at 4.4σ.
5. What 1.96′ corresponds to for the hosts that dominate the BGS signal.
6. The temperature rows of the last table of section 5.3 with full errors on the mock ranges; they are central values.
7. A radio-clean sample in the simulations, or a sentence saying there is none (step 4 of the table).
8. Paper figures in final form.
9. The outputs are on scratch (oldest from 2026-11-09): copy what the paper needs to permanent storage.

Still open, for the author (the outline's list): whether the abstract states the y-map difference outside the hole as a
systematic of the headline; whether the foreground bound on the centre (section 5.5) stays in the paper at all.

The f_gas paper items are in Appendix E.

---

## Appendix A. Open decisions

Labels in brackets are the entries of the decision log, `docs/tsz_decisions.md` on `tsz`: U for the user's decisions, S for
the session's, D for the pilot defaults. Added 2026-12-17: the author's decisions U49–U57 closed five rows for the paper;
each says so in bold, and the decisions with no earlier row are listed under the table.

| Decision | Options carried | Where it matters |
|---|---|---|
| Primary CMB in the six-band fit (S56) | Through the covariance only, or a free term per aperture | The 5′-beam numbers (section 5.6) |
| Which y map (D2) (**decided 2026-12-17, U50: the fiducial map carries the headline, the CIB-deprojected map is given beside it in every table**) | Nine carried; fiducial used for headlines | Every y number; the 5–15′ results most |
| Mean velocity for subsample kSZ stacks (S34, S80) (**closed for this paper 2026-12-17, U52: the f_gas paper's conventions, the catalogue's mean removed; about 2% on τ for LRG 1 and LRG 3, quoted as a systematic**) | The catalogue's mean or the subset's own; or zeroing over the stacked objects, or per cap × redshift slice | Thirds, lensing subsamples, stellar-mass bins |
| BGS production velocity zeroing (S80) (**closed for this paper 2026-12-17, U52: the production zeroing is kept, the 10.2% ± 2.8% quoted as a systematic; its effect under the hole filters is not computed**) | Keep the catalogue-wide mean (28.76 km/s), or rezero per cap × 0.1 redshift slice (+10.2% ± 2.8% on the BGS kSZ) | Every BGS kSZ and τ number; the f_gas paper's BGS kSZ |
| BGS six-bin lensing (S75) (**closed 2026-12-17, U53: the exact version is not run; BGS is left out of the stellar-mass argument**) | Keep the provisional version on the parent radial grid, or run the exact version per bin (about 410 GB) | Every BGS lensing statement of section 5.4 |
| Form of the extra freedom for a mock sample fitted per stellar-mass bin (**decided 2026-12-14, U46: none; the spread over the lensing-consistent samples is quoted as the systematic; 2026-12-17, U54: the cluster-membership fraction as a second observable is not pursued, and can be reopened**) | HOD with a free satellite fraction; abundance matching with mass-dependent scatter; reweighting the existing simulated galaxies (machinery exists). Whichever form: a prior on the satellite occupation of hosts above 10¹⁴ M☉, which the lensing leaves free, or a second observable for it | The separation of section 6 |
| Order within tied simulated stellar masses at the six-bin cuts (added 2026-11-30) | The stored order (current, as in the existing summaries), or a random order with a fixed seed (`tie_order`) | The six-bin simulated values: up to 1.4% in y for LRG 1, 13.7% in one BGS bin |
| Random correction for a mask-selected subset (added 2026-11-30) | The full sample's random stack, or random positions under the same mask selection | Kept over full at 1–6′ (LRG: 0.82–0.89 against 0.95–1.12); any future stack on a mask-defined subset |
| HOD satellite placement (S71) | Per host, the k most massive luminous satellites (primary), or a uniform draw among all satellite subhaloes | The HOD samples' stellar-mass bins |
| Hole-filter lensing (U38, deferred) | Lensing keeps the v2 filter (current), or a lensing measurement with the hole's kernel | The calibration of the mock samples under the hole |
| Wide-aperture mock samples (S87) | Inherit the parent's lensing calibration (current) or refit; model the point-source holes or not | Section 5.6 |
| A simulation split by stellar age at fixed stellar mass | Add one, to compare with the data's Dn4000 and W3/W1 halves, or not | Whether the dust split can be read as dust |
| Radius convention of the lensing fit (S41) | Angular or comoving; both carried | Calibrated densities |
| Published CAP profile file (S48) | Not identified | A photometric cross-check, stopped |
| Night or day+night maps (D5); ACT only or ACT+Planck (D6) | Both carried | The three-band route |

**Decided 2026-12-17 with no earlier row here** (`docs/tsz_decisions.md` on `tsz`): what the central hole is for and
what the paper claims (U49: the y maps are not trustworthy within about 2′; the measurement outside the hole is the
result; no claim about the pressure or temperature of the gas inside; the inner part only as evidence of the
contamination, the inner τ as a stand-alone gas-mass statement, no temperature from the inner y); the lead samples (U51:
LRG 1 and BGS, all five reported); the reference mock sample (U55: the standard sample, `lensfit`, for every sample, BGS
included; the sample at the f_gas paper's density is not used); the hole radius and detection numbers (U56: 1.96′ primary,
2.59′ as a check; significances quoted for the hole filter first, the v2 filter beside them).

**Still open, for the author (the outline's section 8):** whether the abstract states the y-map difference outside the
hole as a systematic of the headline; whether the foreground bound on the centre (section 5.5) stays in the paper at all.

## Appendix B. Names used in the files

**Filters.** The v2 filter = `DSigma_lensing` (the v1 filter = `DSigma`, not used); the central-hole v2 filter =
`DSigma_lensing_hole` (`DSigma_lensing_hole1.96`, `DSigma_lensing_hole2.59`; in the simulations `hole2`, `hole3`); the CAP =
`diskring`; the central-hole CAP = `diskring_hole` (`diskring_hole1.96`, `diskring_hole2.59`; the `ringring2` filter of the
older fork). **outer6** = the six bins at R0 ≥ 2.875′. Folders `spec_Y3_DSigma_lensing_hole{1.96,2.59}/`,
`spec_Y3_diskring{,_hole1.96,_hole2.59}_r5-15-n6/`.

**Maps and routes.** `nilc-fid` = the fiducial y map; `nilc-cib_b1.6_T24.0` = the CIB-deprojected map; `nilc-cib_*` and
`nilc-cib-dbeta_*` = the other CIB-only and moment-deprojected maps; route N = the y maps, route S = the three-band fit;
`L1six` = three-band y with (β, T_d) fixed to the six-band fit; `L1free`, `L1free_outer6` = β free at 20 K; `six`, `six_cmb` =
the six-band fit without and with a CMB term; `dust4` = 220 GHz + Planck, `dust3` = Planck only; T090, T150, T220 = the
tapered band stacks; hILC = the production kSZ temperature map.

**Random sets.** `random-s1`, `random-s2`; `random-s1+s2` their union.

**Mock samples.** `paper` (also `sham`) = the sample at the f_gas paper's density; `lensfit` = the standard lensing-calibrated
sample (`base` in the mass-tail files; `lensfit_comoving` with the comoving radius convention); `scatter0.2`, `scatter0.4`;
`centrals`; `sat_x2` = doubled satellites; `cap2e14`, `cap1e14` = FoF host-mass caps; M500c caps (mass-tail test only); `mask`,
`mask_half`, `mask_x2` and `mask_*` (`mask_lensfit`, `mask_centrals`, `mask_cap2e14`) = with the data's cluster mask at 12.3′ (at
the matched, half or double density of masked clusters); `widemask_*` (`widemask_lensfit`, `widemask_centrals`,
`widemask_cap2e14`) = the wide-aperture mask at 27.2′; `hod`, `hod_wp`, `hod_sigma_arxiv`, `hod_nocap`, `hod_uniformsat` = the
Yuan et al. 2024 HOD as published and its parameter and satellite-placement variants; `hod_fit`, `hod_fit_nocap` = the HOD with
one host-mass offset fitted to the lensing. **The fourteen LRG 1 samples of the stellar-mass test:** `paper`, `lensfit`,
`mask_lensfit`, `scatter0.2`, `cap2e14`, `mask_cap2e14`, `cap1e14`, `centrals`, `mask_centrals`, `hod`, `hod_wp`, `hod_fit`,
`hod_nocap`, `hod_fit_nocap`. **Families** of the consistency rule: scatter, satellite weighting, FoF cap, M500c cap, mask (the
samples that differ in one ingredient). **lensing-consistent** = decision S61; **lensing-only** = its lensing criteria alone.

**Quantities and tests.** fraction kept (retained fraction) = hole-filter sum over no-hole sum; inner part = no-hole sum minus
hole sum over the same bins; **M0, M1, M2** = the stellar-mass-bin models without offset, with offset (the offset model),
with a power-law trend; c/full; c_y, D = the tSZ-shaped and dust parts of the band offsets; `mstar-bin*of3`, `mstar-pct*` =
stellar-mass thirds and six bins; `wide-kept`, `wide-dropped` = the objects that pass and fail the 5–15′ mask test, as
selections for the 1–6′ stacks (stack tags `widesel_*`; "mask-matched randoms" = `random-s1` with its own `wide-kept`,
"full-sample randoms" = `random-s1+s2`); `radio-clean_nvss_r1.0` = the NVSS cut; `dust-{w3w1,dn4000,dn4000model}-m40-q*` = the
dust-proxy groups; lensing products `dropneg`, `all_mass`, the six-bin `rows` product (`spec_Y3_v2.1_masspct_rows/`), the dust
groups (`spec_Y3_v2.1_dustsplit_rows/`).

**kSZ conventions.** `catalogue_mean` = the whole catalogue's mean velocity removed; `subset_mean` = the subset's own (the
production stellar-mass-bin convention); zeroing schemes `catalogue` (production), `cap`, `cap_dz0.1`, `cap_dz0.05`, `stacked`,
`stacked_cap`, `stacked_cap_dz0.1`, `stacked_cap_dz0.05`, `subset_cap_dz0.1`, `cap_dz0.1_origin0`; `fit_usable` = the fit guard.

**Decision labels cited.** S61 lensing-consistent; S64 the 12.3′ cluster mask; S66 the LRG 3 α not reproduced; S69–S71 the HOD;
S75 the six-bin lensing; S79 the dust-split reading; S80 the velocity zeroing; S81 the fit guard; S82–S84 the central-hole CAP;
S85 corrections; S86 the offset model kept as proposed; S87 the wide-aperture mask; U22 SIMBA left out; U34–U45 the user's
decisions on the follow-up work (U38: the lensing keeps the v2 filter).

## Appendix C. Where everything is

**Results documents** (branch `tsz`, `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz/docs/`, commit `b8caa0b`):

| Section here | Document |
|---|---|
| 4.1–4.4, 4.7 | `tsz_pilot_results.md`, `tsz_phase1_results.md`, `tsz_ratio_results.md`, `tsz_hsc_lens_results.md`, `tsz_des_lens_results.md`; `tsz_followup_checks.md` sections 1, 5 |
| 4.5, 5.3 | `tsz_hole_filter_results.md` |
| 4.6, 5.6 | `tsz_wide_hole_results.md`; the 5′-beam test: `tsz_planck_dust_results.md` |
| 5.1 | `tsz_sims_results.md`, `tsz_sims_calibrated_results.md` |
| 5.2 | `tsz_amplitude_checks.md`, `tsz_ksz_velocity_results.md` |
| 5.4 | `tsz_mass_tail_results.md`, `tsz_mass_differential_results.md`, `tsz_hole_filter_results.md` sections 5–6 |
| 5.5 | `tsz_planck_dust_results.md`, `tsz_followup_checks.md` sections 1–3 |
| 5.7 | `tsz_hole_filter_results.md` sections 4.3, 6.1; `tsz_followup_checks.md` section 4 |
| Status, jobs, commits, decisions | `STATUS.md`, `tsz_decisions.md` |
| The additions of 2026-11-30 to 4.6, 5.4, 5.6 | No results document: `STATUS.md` at `02ed216` (first block), and the run summaries `tsz_ymap_diff_wide_summary.md`, `tsz_wide_subset_summary.md` and `tsz_mock_reweight_summary_LRG_z1_FLAMINGO_L1_m9_67.md` in this checkout's `desi/figures/2026-11/11-29/` (git-ignored) |

**Outputs** (`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI`, scratch, purged periodically):
central-hole v2 filter `$TSZ/spec_Y3_DSigma_lensing_hole{1.96,2.59}/`, `$TSZ/stacks/hole_*/`, `$TSZ/hole/{ksz,compare}/`;
simulations `$TSZ/sims/hole/`, `$TSZ/sims/wide_hole/`; stellar-mass test `$TSZ/mass_differential/`; y-map family, Planck-only
spectrum, dust split `$TSZ/{ymap_family,planck_dust_spectrum_only,dust_split}/`; kSZ zeroing `$TSZ/ksz_zeroing/`; temperatures
`$TSZ/ksz_ratio/`; central-hole CAP `$TSZ/spec_Y3_diskring*_r5-15-n6/`, `$TSZ/stacks/wide_hole_*`,
`$TSZ/wide_hole/{ksz,compare,compare_widemask}/`; group lensing
`/pscratch/sd/r/rhliu/projects/Weak_lensing/hsc/products/spec_Y3_v2.1_{masspct,dustsplit}_rows/`. Added 2026-11-30: the
y-map difference `$TSZ/wide_hole/ymap_diff/`; the kept and dropped objects at 1–6′
`$TSZ/selections/{data,random-s1}/full_no_src_with_cluster_mask/*/wide-{kept,dropped}.npz`, `$TSZ/stacks/widesel_*`,
`$TSZ/widesel/compare/`; the reweighting `$TSZ/mock_reweight/{checks,diagnostic}/`.

**Figures** (`docs/tsz_project_summary_figs/`). Made for this document by `scratch/tsz_summary_figs/*.py` (git-ignored), from the
tables named in their captions: Figure 6 (`fig24_teff_data.png`), Figure 10 (`fig25_checks.png`), Figure 14
(`fig22_central_component.png`), Figure 20 (`fig23_massbins_LRG1.png`), Figure 25 (`fig21_scale_LRG1_BGS.png`); the derived
numbers of sections 3.4, 4.7 and 5.1 come from `derived_numbers.py` there. Figures 7 and 8 come from
`desi/spec_Y3/tsz_summary_figures.py` on `tsz`; the others are copies of pipeline figures. Files no longer referenced:
`figC_validation_chain.png` (replaced by Figure 10), `figD_scale.png` (replaced by Figure 25), `fig04_teff_data_fitguard.png`
(replaced by Figure 6), `fig03_y_tau_profiles.png` and `fig04_teff_data.png` (superseded earlier). Added 2026-11-30, copies
of pipeline figures: Figure 21b (`fig27_mock_reweight_response_LRG1.png`, from `tsz_mock_reweight.py --diagnostic`) and
Figure 25b (`fig26_wide_subset_data_over_sim.png`, from `checks/tsz_wide_subset_check.py`).

**Code commits.** ThumbStack_kSZ `tsz`: `8947ed4` (hole weights), `0b5499a` (filter type, driver, stacks), `33a4729` (offline
kSZ), `64db62a`, `4815007`, `33ac112` (comparison), `06e64fb`, `c80bb71` (central-hole CAP), `8d87280`, `cbad840`
(stellar-mass fit), `f9da857` (y-map family, Planck-only spectrum), `8e24e3b` (kSZ zeroing, fit guard), `f6b83f9`
(selections), `3358a96` (joint stacks), `2191813`, `a28c917` (dust split), `674a886`, `b8caa0b` (documents); of 2026-11-29:
`3ba49a3` (y-map difference check), `0850c1a` (kept and dropped objects at 1–6′), `d8b87e2` (reweighting machinery),
`02ed216` (status); of 2026-12-14: `da43ce1` (decisions U46–U48), `1bf580d` (temperature with a joint y–τ jackknife),
`fd289e5` (clean-room reproduction), `467496c` (radio-clean restack at 2.1′), `6aaed7f` (foreground bound).
SimulationStacker `tsz`: `2a7b8f8`, `5b73916`, `34e8d8f`, `c541d36`. DESIxHSC-Lensing: `e9db4cc`, `7a9afdf`. Several runs used
working trees with uncommitted changes; the documents say which.

**Jobs** (interactive QOS, one node, account `desi`, all completed; about 17 node-hours for the hole, stellar-mass and
wide-aperture work): central-hole v2 filter 61895488, 61895554, 61898469, 61898664, 61902886, 61904159, 61905096, 61907590,
61908154, 61908657, 61909913, 61910804, 61911619; simulations 61901332, 61901639, 61912112; joint stacks 61903746; lensing
61905446, 61905916, 61906383, 61907088; FastSpecFit copy 61892481; central-hole CAP 61912571, 61912643, 61913424, 61914199,
61917879, 61924388, 61924598, 61931171; the kept and dropped objects at 1–6′ 62221132 (13 min 25 s).

## Appendix D. Document history and statements withdrawn or corrected

**Corrected 2026-12-17 (found by the review of the paper draft).** (i) "Every measured value lies within the range of the allowed mock samples" was wrong for the temperatures: the three measured values outside the hole (0.61, 0.46 and 0.41 keV) lie just below the coldest allowed sample (0.63, 0.48 and 0.49 keV) and are consistent with it within their errors; the statement was written into this document and the outline on 2026-12-17 and is corrected in both. (ii) "The two innermost bins are negative on the fiducial map in every sample" (sections 3.1 and 4.1, from earlier versions) holds for LRG 1, LRG 2 and BGS; in LRG 3 and LRG 4 only the innermost bin is negative (the second is +0.07 and +0.45 × 10⁻⁸; record of the outline's F2, `desi/figures/2026-12/12-17/tsz_paper_outline/paper_outline_figures.txt`).

**History.** Written 2026-11-23 as a reading document of the original results (detection, routes, lensing subsamples,
temperature, comparison with simulations, the validation chain, the Planck dust test, the mass-tail test); revised the same day
after the advisor's comments (`439aa00`); second revision 2026-11-24 after the central-hole, stellar-mass and further tests
(`eca4446`); third revision after the wide-aperture run (`bd3b39a`). This version (2026-11-24) rewrites the document once
against the final state, with the same sources, five new figures from existing tables, a few derived numbers (marked), and a
second pass after an outside reading (temperatures qualified by the central component; robustness statements made precise;
physical scales added; inconsistencies below resolved). Additions of 2026-11-30: the two checks of the wide-aperture result
and the mock-reweighting machinery, all run on 2026-11-29 (new text in sections 4.6, 5.4 and 5.6, marked "added
2026-11-30", carried into the abstract, sections 6–8 and Appendices A–C; Figures 21b and 25b). The rest of the document
is as of 2026-11-24 and was not re-read against its sources; the additions were written by the session that ran the
checks, from its output tables, and were not reviewed by an outside reader. Additions of 2026-12-14 (delegated session):
four pre-draft checks (the temperature with a joint y–τ jackknife, section 4.7; a clean-room reproduction and an audit of
the abstract and section 6 against their tables, below; the radio-clean restack at 2.1′, section 4.5; the foreground bound
inside the hole, section 5.5), the corrections below, and the user's decision U46 (section 8, Appendix A). Each unit was
written and tested by a subagent, checked by the orchestrating session against the output tables, and code-reviewed
before its commit; the text was written by that session and not reviewed by an outside reader. Outputs of 2026-12-14:
`$TSZ/hole/ksz_tszpatches/`, `$TSZ/hole/teff_joint/` (files `*_r2`), `$TSZ/reproduction/2026-12-14/`,
`$TSZ/stacks/radio21_*`, `$TSZ/radio21/compare/`, `$TSZ/foreground_bound_r2/`; run summaries and figures in this
checkout's `desi/figures/2026-12/12-14/` (git-ignored), with the audit tables `tsz_summary_audit.{csv,md}`. Job: 63199405
(interactive QOS, one node, account `desi`, COMPLETED, 33 min 47 s; the radio stacks). The other runs were on a login node.
Revision of 2026-12-17 (a subagent of the orchestrating session; no run, no new computation): the framing brought in line
with the author's decisions U49–U57 and with `docs/tsz_paper_outline.md` (commit `7c3043e`), from which every number new
to this document was copied (sections 4.8, 5.3 and 5.5). Rewritten or reworded: the abstract, the summary boxes and
readings of sections 1.1, 4, 4.5, 4.7, 5, 5.1, 5.3, 5.5 and 5.6, sections 6–8, Appendix A; section 5.3 retitled. The
results tables, figures, methods and data sections are as before, except for the notes on the mean-velocity convention
(section 3.6) and on "excluded by the lensing" (section 3.8). The text was not reviewed by an outside reader.

**The clean-room reproduction (2026-12-14).** A script that imports nothing from the repository
(`checks/tsz_headline_reproduction.py` on `tsz`) recomputed, from the per-object filtering files, the LRG 1 and LRG 3
numbers of sections 4.1, 4.5 and 4.7: the object counts, the summed y, the fractions kept by both holes on both y maps,
the ratio of the two y maps, the summed τ, the fraction of τ kept and the ratios in keV. All 42 central values agree with
the pipeline's tables to a few parts in a million; on the pipeline's own patch centres the jackknife errors agree to 4
parts in a million; on ten independent k-means patchings the errors scatter by about 10% around the pipeline's (ratios
0.84–1.28; the LRG 1 detection is 12.7–14.9σ against the quoted 14.0σ). Not covered: the filtering itself (stamps and
weights), the three-band route, the simulations, LRG 2, LRG 4 and BGS. Two conventions it measured: pooling the two random
sets (the pipeline's choice) against averaging their two means changes the LRG 3 summed y by 3.2% (0.4σ; 0.06% for LRG 1);
the mean velocity removed for the full-sample kSZ (the catalogue's, against the stacked objects' own) changes the summed τ
by 1.9% (LRG 1) and 2.5% (LRG 3).

**The headline.** The first version's headline, "a factor 2.5–3 deficit in the pressure", is replaced by "a central y
component that τ does not share, and a deficit outside 2′ whose size depends on the mock sample". The factor itself is 2.2–3.3
(the inverse of 0.30–0.45).

**The headline, withdrawn 2026-12-17 (decisions U49–U57).** The second headline above, and with it the readings that
followed from it, are withdrawn as claims: a pressure deficit inside about R500c while the gas is present; a central y
component or central deficit read as physics; gas within R500c colder than simulated; any "y low, τ normal" reading as a
physical statement; the weighing of a foreground, the mock samples and a genuine pressure deficit as readings of the
central deficit (section 6); the inner-part temperatures (section 4.7); LRG 1, 3 and 4 as the headline samples. The reason
is the author's: the central hole exists because the y maps are not trustworthy within about 2′ of the galaxies (dust and
radio emission of the galaxies themselves, which deprojecting a modified blackbody fitted to the mean CIB does not
guarantee to remove), so the centre cannot carry a claim; the measurement outside the hole is the result. The numbers
stay, as measurements of the contaminated region. The framing arose in a delegated session (2026-12-14/15) that treated
the foreground bound of section 5.5 as settling the centre and generalised the reading from LRG 1 to all four LRG bins,
in documents that had no review; the author did not decide it.

**Withdrawn or corrected statements.**
- The pilot's "0.75–0.85 of the published CAP amplitude": the reference file's origin is unknown. Withdrawn.
- "A velocity-weighted stack gives 0.70–0.83 of τ": true only for each galaxy's own velocity; as the data are treated it is
  1.02–1.13.
- "The CIB-deprojected map fails at cluster centres": an artefact of a covariance-weighted amplitude over correlated bins.
  Plain sums are quoted since.
- LRG bin 2's temperature (0.36–0.42 keV by one estimator, 1.2–1.4 by the other): not to be quoted.
- "The data thirds cover 597,109 of 1,052,151 objects": they cover 595,909 of 597,109.
- The half-signal host masses were first reported in M☉; the tables are in M☉/h (add 0.17 dex for M☉).
- "The offset is flat in radius beyond 2.9′ on both y maps" (S85 a): with the joint covariance the LRG 1 offset on the
  fiducial map falls as 1/R0² and is flat only under the 1.96′ hole.
- The point-source leak past the 1.96′ hole at a 1.6′ beam is 0.040 at R0 = 2.875′, not "about 2.2%" (S85 b; 2.2% is the
  central-hole CAP's value).
- The "inner" data-over-simulation ratio (0.23 for LRG 1) is the part of the outer-bin sum removed by the hole, not a ratio in
  the inner bins (S85 c).
- "Samples the lensing excludes reach ≥ 1 under the hole" holds for LRG 1 only (S85 d).
- The "implied dust bias of 50–90%" from the Dn4000 slope is withdrawn: the Dn4000 halves differ in halo mass (S79). The LRG 2
  W3/W1 residual (−0.51 ± 0.16) is not to be quoted.
- The quoted α = 0.31–0.39 for LRG bin 3 in the stellar-mass thirds does not reproduce (0.28–0.35); dropped (S66). The other
  quick-fit numbers reproduce (LRG 1: α 0.807, c/full 1.132).
- The preliminary three-point stellar-mass offset is superseded: the offset model that fitted three points is rejected with
  six for LRG 1.
- The expectation that an HOD sample would give "at most 0.56–0.70" for LRG 1 is contradicted: the HOD fitted to the lensing
  gives 0.32–0.36 with the v2 filter.
- arXiv:2606.28559 was pointed to as a newer DESI HOD; it is not an LRG HOD paper (S69). Dropped.
- The largest condition number of the three-band fits in the stellar-mass test is 5.6 × 10⁷ (LRG 3), not "up to 5.1 × 10⁷".
- The BGS kSZ-zeroing preview (400 resamples) is superseded by the full run; the `_fitguard` and `_fitguard2` temperature
  figures by `_fitguard3`, itself replaced here by Figure 6.
- The `binned` and `sampled` rows of the simulation-side point-source check: `binned` deposits the source in one pixel and then
  smooths it, `sampled` evaluates the beamed source at pixel centres; the data path matches `sampled`.
- The 5′-beam comparison used mock samples without the data's cluster mask; with the wide-aperture mask the 5–15′ ratios are
  9–20% higher (S87). The 5′-beam numbers are kept as computed.
- (2026-11-30) The significance of the map difference at R = 7′ was quoted as "5.5–6.4σ in each LRG bin"; unrounded it is
  5.5–6.3σ (the upper end had been formed from rounded table entries). Corrected in section 4.6.
- (2026-11-30) "The random stacks barely differ between the maps" rested on sums with unpaired errors; it is now a
  measurement with paired errors (section 4.6) and holds, with BGS as a partial exception in shape (χ² 22.7 for 6).
- (2026-11-30) "Whether the 16.5% of objects kept are representative" was listed as untested in sections 4.6, 5.6, 6 and
  7; it is tested at 1–6′ (section 5.6). "The object subset" is removed from the list of things that could produce the
  rise with aperture.
- (2026-11-30) Three slips found in `tsz_wide_hole_results.md` on `tsz`, which is not edited: in its section 5.5 the LRG 1
  random-position sum on the CIB-deprojected map is −0.51, not −0.52 (the table was built from bootstrap means), and "fid −
  cib between −0.27 and +0.13" has the sign label inverted (it is cib − fid); in its section 7.5 "5.5–6.4σ" is 5.5–6.3σ.
- (2026-12-14) From the audit of the abstract and section 6 against the output tables (83 numbers: 76 match, 3 differ in
  rounding, 4 were wrong or attributed too widely):
  - "1.96′ (0.76 Mpc at z = 0.5)" in the abstract: 1.96′ is 0.74 Mpc at z = 0.5 (Planck 2018); 0.76 Mpc is 2.0′ at
    z = 0.51, the entry of the section 3.4 table. Corrected in the abstract.
  - "0.8–1.4 keV simulated" (abstract, section 5.1): the table gives 0.83–1.55 keV over the five simulations for LRG 1, 3
    and 4 at the f_gas paper's density. Corrected to 0.8–1.6.
  - "The two y maps are 4–5σ apart at galaxy positions, in agreement at random positions" (section 6): holds for LRG 1–4;
    BGS is 2.9σ apart and its random-position shape has χ² 22.7 for 6 (as section 4.6 says). Corrected.
  - "The y-map family spreads over 5–16 times the statistical error per bin" (sections 4.3 and 6): that is LRG 1; over all
    samples 3.7–34.5. Corrected.
  - Rounding: "errors about 0.2" at 5–15′ holds for the CAP (0.16–0.22), the hole-filter errors being 0.21–0.30 (not
    changed); "calibrated on clusters to 1–3%" is 0.6% over R0 ≥ 2.875′ and 3.4% over nine bins (corrected); "a factor
    2.2–3.3" is 2.2–3.4 from the unrounded ratios 0.445 and 0.298 (not changed).
  - Ranges whose scope the text does not state (not changed): "HOD-fitted (0.44–0.53)" is FLAMINGO L1_m9 only (0.44–0.58
    over three runs); "0.98 ± 0.09 and 1.08 ± 0.09" for LRG 2 omits the masked centrals-only sample (1.03 ± 0.09), which the
    lensing also allows; "16.5%" is of the catalogue rows (22.5% of the objects stacked at 1–6′); "LRG 3 τ low at about 2σ"
    is 2.1σ against L1_m9 and 1.6σ against the other two runs.
- (2026-12-14) Section 4.7's "their jackknives are not known to share patches" is superseded: the tSZ and kSZ jackknives
  use the same patches, and the joint errors are given there.
- (2026-12-14) The CIB-deprojected over fiducial row of the section 4.3 table uses the first random set only, unlike the
  other headline numbers; the values with both sets are given under the table.
- (2026-12-14) The exploratory foreground numbers of `docs/tsz_paper_gaps.md` (inner y at most 0.43 of the simulation
  within the allowed dust index, 0.66 at any index, 0.74–0.80 with radio) are superseded by section 5.5 (0.49–0.50, 0.71,
  0.78–0.81, and no limit once the radio amplitude is free). That document is not edited.
- (2026-12-17) Withdrawn with the headline (above): "something within 1.96′ lowers y and leaves τ alone" (section 6);
  the reading of section 5.3 that favoured a foreground at the galaxy or a lower pressure inside about R500c; "as expected
  if the central component lowers y only" (section 4.7); "for LRG 1 a genuine deficit would have to be confined to the
  inner profile" (section 5.6); the last column of the referee table of section 6 as a weighing of explanations; the
  outline suggested in section 7.
- (2026-12-17) "Excluded by the lensing", said of a calibrated mock sample, means outside the lensing-consistent set by
  the Δχ² rule, not a failed lensing fit: the BGS standard sample fits the lensing, and the capped and centrals-only
  samples fit it better by more than Δχ² = 1 (section 3.8). The phrase is left in the tables and captions.
- (2026-12-17) "Its publication status is not recorded" (section 1, of the f_gas paper): it is submitted (decision U52).
- (2026-12-17) The outline and this document differ in the last digit of five numbers outside the hole (note (a) under
  the last table of section 5.3); this document's values are kept, and the differences were not traced.

**Sources that disagree, and how this version reads them** (not withdrawn by the sources).
- Detection significance: 14.8, 14.8, 12.0, 8.7, 11.0σ is √χ² against zero over the six bins; 14.0, 14.3, 11.0, 7.5, 7.0σ is
  the signal-to-noise of the plain sum; both on the stacks with both random sets. Earlier versions gave the first as the
  headline; this one uses the second, the statistic of every comparison.
- Earlier versions said the CIB-deprojected map gives "about 20%" more y than the fiducial one with the v2 filter; the y-map
  family table gives 4–11% (LRG 1: 0.406 against 0.378 of FLAMINGO L1_m9). This version quotes the table.
- The LRG 3 τ ratio was quoted with an error of 0.16 in the original comparison and 0.21–0.24 in the later tables (patch
  jackknife); this version quotes the latter.
- The LRG 1 lensing-consistent range with the v2 filter is 0.33–0.53 (L1_m9) over all mass-tail variants and 0.37–0.52 over
  the five carried through the hole comparison; both are given (section 5.4).
- Trimmed from section 1.1: the sentence "Ours holds after matching each run's sample to the lensing", which no longer holds
  for every sample; the Kadir et al. and radio bullets there (the document's own claims) were rewritten to match sections 4.5
  and 5.4.

## Appendix E. For the f_gas paper

None of this was changed there.
- The simulated samples at the f_gas paper's density do not fit the lensing of LRG 1 (FLAMINGO L1_m9: χ² 237 for 6 bins; the
  data's lensing is 0.60 ± 0.03 of the simulated one); the lensing wants 2.5–5 times that density.
- The paper's direct ionised-gas stacks are like for like with the kSZ data to 2–13% by the estimator test.
- The cluster mask lowers the simulated τ by 1–10% at a fixed sample (under 1% once the lensing is refitted).
- The true line-of-sight dispersion in FLAMINGO is 321–352 km/s against the assumed 300.
- Subsample kSZ stacks depend on which mean velocity is removed (for the tSZ paper the f_gas paper's convention is kept
  and the dependence quoted as a systematic: decision U52, 2026-12-17).
- The BGS production kSZ is 10.2% ± 2.8% lower than with per-cap and redshift-slice velocity zeroing.
- The lensing-calibrated mock samples have the wrong mass dependence across stellar mass for LRG 1 and BGS, which matters for
  any stellar-mass split of the f_gas ratios.
- SimulationStacker's `ksz_from_delta_sigma` omits (1+z)⁴ for covariances (reported, not edited).
