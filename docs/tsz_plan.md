# tSZ with the v2 filter (option C, `DSigma_lensing`): exploration and plan

*2026-11-09. A plan, not results: nothing here has been run, and nothing starts before approval.
It rests on a read of the three ThumbStack forks, SimulationStacker, DESIxHSC-Lensing, the
Weak_Lensing_kSZ draft (read-only), arXiv:2502.08850, arXiv:2608.00164 and arXiv:2609.08939, and an
inventory of the data on Perlmutter. Every number is traced in "Sources" at the end. The expected
significances are scalings from published numbers, not forecasts from maps; Phase 0 replaces them
with measured ones.*

*Revised the same day: the single-frequency route (section 5) and arXiv:2609.08939 added, and three
decisions recorded (section 8).*

## 1. The idea in one paragraph

The v2 filter (option C, `DSigma_lensing`) is linear in the map and knows nothing about the
observable. On a Compton-y map it returns $\langle\Delta y\rangle_{[a,b]}$, the lensing-bin average
of the "excess Compton-y", in the same nine bins and on the same objects as the kSZ
($\langle\Delta\tau\rangle$, ionised gas) and the lensing ($\langle\Delta\Sigma_{\rm tot}\rangle$,
total mass). Three filter-matched probes give two independent ratios: the paper's f (kSZ over
lensing) and a new one, tSZ over kSZ, which is an electron temperature. Siegel et al.
(arXiv:2608.00164) conclude that the gas in groups is about 2× too cold relative to FLAMINGO, but
they get there through FLAMINGO's own profiles and through kSZ analyses with other selections, at
one aperture (1.6′), and they defer the radial dependence. A filter-matched tSZ/kSZ ratio on our
samples would measure that split directly, per annulus. The tSZ profiles alone are not new: Moore,
Popik et al. (arXiv:2609.08939) already stack DESI DR1 spectroscopic LRGs and BGS on ACT DR6 with
CAP. What is new here is the filter matching and the ratios.

## 2. What the filter measures on a y map

With $y = (\sigma_T / m_e c^2) \int n_e k_B T_e \,\mathrm{d}l$ and
$\tau = \sigma_T \int n_e \,\mathrm{d}l$, and $w(r)$ the weights of equation (3) of
DESIxHSC-Lensing `docs/ksz_lensing_matched_filter.md`:

$$
\langle\Delta y\rangle_{[a,b]} = \int \mathrm{d}^2 r \; y(r)\, w(r), \qquad
\frac{\langle\Delta y\rangle}{\langle\Delta\tau\rangle} = \frac{k_B T_{\rm eff}}{m_e c^2}, \qquad
T_{\rm eff} = \frac{\int w\, n_e T_e \,\mathrm{d}V}{\int w\, n_e \,\mathrm{d}V},
$$

$$
\frac{\langle\Delta y\rangle}{\langle\Delta\Sigma_{\rm tot}\rangle}
= \frac{\sigma_T}{\mu_e m_p}\, \frac{k_B T_{\rm eff}}{m_e c^2}\,
\frac{\langle\Delta\Sigma_{\rm gas}\rangle}{\langle\Delta\Sigma_{\rm tot}\rangle} .
$$

Four properties decide what can be claimed:

- **$T_{\rm eff}$ is defined by the filter, not a weighted mean.** $w$ changes sign (positive disk,
  negative annulus), so $T_{\rm eff}$ is not bounded by the temperatures along the line of sight.
  It is exact, and exactly computable in a simulation, but it is not "the temperature at $R_0$".
- **The stack is mass-weighted differently in each probe.** The tSZ stack is a plain mean of
  $\Delta y \propto M^{5/3}$; the kSZ and lensing stacks scale as $M$. The ratio of stacks is
  $\langle M^{5/3}\rangle / \langle M\rangle$, not the temperature of the mean halo. For a
  log-normal mass distribution of width $\sigma_{\ln M}$ the excess over $T(\langle M\rangle)$ is
  $\exp(0.56\,\sigma_{\ln M}^2)$: 1.4 for $\sigma_{\ln M} = 0.8$ and 1.7 for 1.0 (my calculation,
  illustrative; the width for our samples is not measured). That is the size of the effect Siegel
  et al. report, so it has to be forward-modelled or narrowed with stellar-mass bins. The draft's
  argument that f is insensitive to the mass distribution (main.tex:1397-1401) does not carry over.
- **The beams match.** The kSZ map (`hilc_fullRes_TT_17000.fits`) and the ACT DR6.02 NILC y maps
  both carry a 1.6′ Gaussian beam, so the ratio needs only $B_C(y)/B_C(\tau)$, not either factor
  alone. Whether that ratio depends less on the simulation than $B_C$ itself is a hypothesis to
  test (Phase 2). The maps with three deprojections are band-limited to $\ell \approx 4000$
  (README, as read by the data inventory), which is extra smoothing: their beam factor differs.
  The single-frequency maps have other beams (section 5).
- **A central point source is a point mass.** Dust or radio emission from the galaxy itself adds
  $F\,w_i(0)$ to bin $i$, falling as $1/R_0^2$: the disk weights run from 0.300 arcmin⁻² at 1′ to
  0.009 at 6′ (filter doc, "The filter map"). The compensation removes a uniform background, not
  this. With CAP (`diskring`) the same dust was a near-constant offset at every aperture
  (2502.08850, App. C); here it is concentrated in the inner bins and has a known shape, the
  filter's response to the beam, which `gaussian_lensing_bin_profile` gives exactly for a Gaussian.

## 3. What already exists

### Code

| Where | State for tSZ |
|---|---|
| `thumbstack.py` (this repo) | Ready. The per-object filtering (`analyzeObject`, 780-804; `aperturePhotometryFilter`, 659-664) applies the v2 weights to any map; `tsz_uniformweight`, `tsz_hitweight` and `tsz_varweight` are intact (1319-1330) on the same path as the kSZ estimators, with the same mask and bootstrap. Output is in map units, not map units·sr. |
| `desi/spec_Y3/make_stacks_yaml.py` | Blocks it. `Obs = 'ksz'` (155), the map (172), the mask (173) and `nu=90e9, unitLatex='y'` (201-205) are hardcoded. |
| `~/projects/ThumbStack` (fork 2), `~/projects/ThumbStack_new` (fork 3) | The tSZ lineage: `ringring*` filters, y-map drivers, the zenodo release. Fork 3 contains fork 2's history and has the v1 filter (`DSigma`) but not the v2 filter. All three forks share the upstream base `e84cc61`. Fork 2 holds about 100 untracked paper-era scripts that exist nowhere else. |
| Single-frequency scripts in fork 3 | `scripts/ThumbStack_DustDeproject_zenodo.py` (tracked) is the Appendix C method of 2502.08850 on DR5 stacks. `ThumbStack_DR5_SingleFreq.py`, `ThumbStack_DR6_SingleFreq.py` and `ThumbStack_DR6_SingleFreq_y.py` are untracked drivers; the DR6 one needs masks that are gone from scratch. Reference only. |
| SimulationStacker | `particle_type: 'tSZ'` maps exist for TNG, SIMBA and FLAMINGO (`mapMaker.make_sz_field`) and were used with CAP for the unbound-gas work. Through the v2 filter the path should run from a config, but the output units are an open TODO (stacker.py:467-471) and it is untested. |
| DESIxHSC-Lensing | Built around two probes (`ksz:` and `dsigma:` sections, keys `ksz_uK`, `ds_uK`, `ratio`). The kSZ constants (`v_los`, `r_val`, α) are in `src/utils.py:201-311`. No tSZ anywhere. |

### Data

All ACT DR6.02 products are under `/global/cfs/cdirs/cmb/data/act_dr6/dr6.02/` (called `$DR6` below).

| Item | Path | Note |
|---|---|---|
| NILC y maps, 77 FITS files | `$DR6/nilc/published/` | Fiducial, `deproj_cib`, `cibdBeta`, `cibdT`, β = 1.0–1.8, T = 10.7 and 24 K; 0.5′ CAR, 1.6′ beam, BUNIT Compton-y |
| Single-frequency coadds | `$DR6/maps/published/{act,act-planck}_dr6.02_coadd_AA_{night,daynight}_{f090,f150,f220}_{map,map_srcfree,ivar}.fits` | μK, 0.5′ CAR, IQU. The same files as the LAMBDA coadd page lists, so no download is needed. Also `act_dr4dr6` coadds at f090 and f150 only |
| Per-array maps | `$DR6/maps/published/act_dr6.02_std_AA_night_{pa5_f090,pa6_f090,pa4_f150,pa5_f150,pa6_f150,pa4_f220}_4way_coadd_{map,map_srcfree}.fits` | Six maps, each with its own measured beam and passband |
| Beams | `$DR6/beams/main_beams/nominal/coadd_{array}_{freq}_night_beam_tform_jitter_cmb.txt` | Measured $B_\ell$ with error modes; excludes the pixel window. Nighttime only; daytime beams are separate files |
| Passbands | `$DR6/passbands/AdvACT_Passbands.h5`, `processed/passband_dr6_{array}_{freq}.dat`, `AdvACT_color_corrections.h5` | Per array, with systematic and statistical uncertainties. None for a frequency coadd |
| Local copies of 7 y maps and the masks | `/pscratch/sd/r/rhliu/projects/ThumbStack/ACT_DR6/` | `ilc_SZ_yy.fits` there is an earlier internal map, not DR6.02: use the CFS files |
| Catalogues, same as the kSZ | `/pscratch/sd/r/rhliu/projects/Weak_lensing/desi/spec_Y3/` | The ThumbStack `.txt` files carry placeholder masses (`Mvir` = 2.0e13 for every object). Real `LOGMSTAR` is only in the CSVs of `LRG_catalogues_zeroV/` and `BGS_CIGALE/` |
| Simulated y maps | `/pscratch/sd/r/rhliu/simulations/*/products/2D/` | Only z ≈ 0.5, only `xy`/`xz`. The f_gas production uses `yz`, and BGS needs z ≈ 0.26 |
| Older tSZ stacks | `/pscratch/sd/r/rhliu/projects/ThumbStack_ringring_v2/` | Photometric pz1–4 only. No tSZ stack exists for the spec-Y3 samples |
| A radio catalogue (NVSS or VLASS) | not located on Perlmutter | Needed for the radio split of section 5 |

Scratch is at 38.09 of 40 TiB. Several masks and maps the old tSZ drivers point at are gone
(`planck_mask/*`, Will's cluster and source masks, the DR5 coadds).

### The three papers

- **2502.08850** (CAP, photometric LRGs, NILC y maps): 19.4, 23.5, 27.6 and 22.1σ in the four bins
  with 332k–672k galaxies each. Dust is the limit: the fiducial map shows a central negative
  feature, single-β deprojection is unstable, and the CIB+dβ maps leave 10–20% scatter at a 30%
  noise cost. Appendix C is the single-frequency method (section 5), on ACT DR5 maps because the
  DR6 single-frequency maps did not exist yet.
- **2608.00164** (Siegel et al.; CAP, photometric LRGs in stellar-mass bins, HSC lensing,
  FLAMINGO): fits tSZ, dust and radio to stacked 90/150/220 GHz photometry on DR6.02 day+night
  coadds convolved to a common 1.6′. Dust is over 60% of the 150 GHz signal at 1.6′ in the lowest
  mass bin and about 20% in the highest; radio is ≲ 10%. The CIB+dβ NILC maps read systematically
  below the SED fit inside 3′. FLAMINGO overpredicts y by ≳ 2× at 1.6′, the fgas−8σ variant still
  by ≈ 2×. No formal significance is quoted.
- **2609.08939** (Moore, Popik et al.; CAP, DESI DR1 spectroscopic LRG and BGS, eROMaPPer
  clusters; ACT DR6+Planck single-frequency coadds and the NILC y maps). The closest precedent to
  this work, and the source of most numbers in section 5:
  - *Significances* (their Table X, one CAP aperture, jackknife, dust-removal uncertainty not
    included), in the order f090 / f150 / NILC fiducial / CIB-deprojected / dβ-deprojected. LRG
    (957,095 objects): 8.9 / 6.5 / 17.5 / 18.3 / 3.1. BGS (1,610,381): 13.5 / 5.9 / −1.3 / −2.0 /
    −1.6. No NILC map detects the full BGS sample at the lowest mass cuts.
  - *Radio matters more than Siegel et al. find.* Removing every object with an NVSS source inside
    the aperture (20–30% of the sample) raises the same significances to 38.4 / 19.5 / 30.2 / 28.5
    / 9.1 for LRG and 27.0 / 15.3 / 16.1 / 15.5 / 9.1 for BGS, and the LRG f090 amplitude from 0.19
    to 0.96 (×10⁻⁷).
  - *Beams.* The single-frequency maps are treated as Gaussians of 2.07′, 1.42′ and 1.01′ and
    corrected with a forward model: +21% (LRG) and +10% (BGS) for f090 against f150 at the nominal
    aperture.
  - *Single-frequency deprojection* as in Appendix C of 2502.08850, but on disk-ring profiles, with
    the core (R < 2′) fitted separately because it needs a lower β. Their caveats: the f220 tSZ
    response "may not be exactly zero"; the radio-clean f220 profiles turn negative beyond about
    2′; "further work is needed to develop a more robust single-frequency deprojection pipeline".

## 4. Keeping the paper reproducible

The revision of Weak_Lensing_kSZ is in progress and its products are not frozen (DESIxHSC-Lensing
`paper_update_tracker.md`: Phases 2–5 not started). The plan therefore adds files and changes none
of the production ones.

**Driver, this repo: a new script (decided).** `desi/spec_Y3/make_tsz_stacks_yaml.py` with configs
in `desi/spec_Y3/configs/tsz/`. It takes the map, the mask, the map's unit and a map tag from the
config, runs the per-object filtering only (`doOnlyFiltering`), and leaves the stacking to an
offline module. `make_stacks_yaml.py` and `thumbstack.py` get a zero-line diff. The cost is some
duplicated set-up code.

**Stacking offline from the per-object filtering.** For tSZ the estimator is a mean, so a new
module (say `desi/spec_Y3/tsz_stack.py`) reads `DSigma_lensing_filtmap` and `_filtmask` and forms
the mean, the bootstrap, a jackknife on the lensing patches, mass-bin stacks, radio splits and
stacks with the lensing's lens weights, all without touching `computeStackedProfile`.
DESIxHSC-Lensing's `ksz_reconstruct` does the same for the kSZ. The rows of every map's filtering
are the same objects in the same order, so resampling them jointly gives the covariance across
maps and frequencies for free. Two library behaviours become explicit choices in new code:

- **Outlier rejection: both reported (decided).** `catalogMask` drops any object whose filtered
  value is an extreme outlier in any aperture (`thumbstack.py:986-1010`). Harmless for kSZ; for tSZ
  the outliers include real massive clusters, and clipping them biases the mean low. Every tSZ
  stack is saved with and without the cut, and the simulations mirror whichever is compared (their
  5e14 M☉/h cap already mimics the cluster mask).
- **Overlap flag.** It is never computed in this fork (`if False`, line 147) and falls back to all
  ones (`loadOverlapFlag`); off-footprint objects are removed only by the mask test. Fine for the
  kSZ catalogues, which are already cut to the footprint; to be checked for any new catalogue.

**Outputs.** A new tree, `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/spec_Y3_DSigma_lensing/{map_tag}/{field}_{filter_cut}/`,
so nothing lands next to the kSZ products. Per-object filtering as text is roughly 2 GB per map for
the LRGs and as much again for BGS (my estimate from row counts); with the y maps and the
single-frequency maps that is tens of GB, so use the FITS output and check `showquota` first.

**The other repos.**

- SimulationStacker: new configs under a new folder (e.g. `scripts/configs/tsz/`) and new map
  products; `scripts/configs/lensing/dsigma_lensing/*`, `data/beam_factors/*` and
  `data/fit_dsigma_ksz/*` stay untouched. The 2D map cache name does not encode the beam
  (loadIO.py:784-794), so new y maps must not collide with the 26 cached ones.
- DESIxHSC-Lensing: new scripts that read the kSZ and lensing products read-only; nothing in
  `compare_combined_*.py` or the ratio NPZs changes. Anything that divides by ΔΣ should wait for
  the tracker's Phase 3 (frozen products on CFS).
- Forks 2 and 3: left as they are. They back the published 2502.08850 release.

**Checks that existing behaviour is unchanged**, after each unit: `python -m pytest tests/` here
and SimulationStacker's suite, and `git diff --stat` showing only new files.

## 5. Maps and foreground routes

Three routes to a clean $\langle\Delta y\rangle$, run side by side on the same objects. Their
disagreement is the foreground systematic.

### Route N: the NILC y maps

The fiducial DR6.02 map and its CIB-deprojected variants. One filtering run per map, the 1.6′ beam
of the kSZ map, and nothing to fit. Weaknesses: one assumed CIB SED for every galaxy and radius
(the stacked dust is the sample's own, not the mean CIB); the CIB+dβ maps read low inside 3′
against an SED fit (Siegel et al.); dβ deprojection costs most of the significance (17.5 → 3.1 for
LRG in 2609.08939); and no NILC variant detects the full BGS sample there.

### Route S: single-frequency maps

The v2 filter on the f090, f150 and f220 maps separately, then tSZ separated from dust in the
stacked data vectors by their spectra. The filter is linear, so the separation commutes with it.

**Data: ACT DR6.02, not the DR5 maps of Appendix C.** Repository:
<https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_maps_coadd_get.html>; the same
files are on CFS (section 3). The choices within DR6.02, with a proposal for each (open decisions
5–8):

| Choice | Options | Proposal |
|---|---|---|
| Time | `night`, `daynight` | `night`: the kSZ map is nighttime, the daytime beams are separate and deformed, and the daynight header is tagged `prelim`. Siegel et al. used day+night |
| Data | ACT only, ACT+Planck | ACT only for the fit: Planck adds its own passbands on the scales where it has weight. 2609.08939 used ACT+Planck; run it at f150 as a check |
| Sources | `map`, `map_srcfree` | `map` with the kSZ mask, plus `map_srcfree` at one frequency as a check. The subtraction threshold is not documented, and a subtracted source can be a stacked galaxy |
| Granularity | 3 frequency coadds, 6 per-array maps | Coadds first. Per LAMBDA's map notes they carry the PA5 beam at f090 and f150 and the PA4 beam at f220, but mix the arrays' passbands. The per-array maps are the rigorous version, at twice the filtering |

**Method, in three levels.** For band $b$ and bin $i$, with $a_b$ and $g_b$ the tSZ and
modified-blackbody spectra integrated over the measured passbands in CMB temperature units:

$$
d_{b,i} = T_{\rm CMB} \left[ a_b\, y_i + g_b(\beta, T_d)\, D_i \right] .
$$

- *Level 0, Appendix C as published.* f220 is the dust tracer ($a_{220} = 0$), scaled to 90 and
  150 GHz with the modified blackbody at $T_{\rm CIB} = 10.7$ K; β is the value that makes the
  corrected 90 and 150 GHz profiles agree. Same as equations 12–13 of 2609.08939. Kept for
  continuity with both papers.
- *Level 1, joint fit.* $y_i$ and $D_i$ free in every bin, one β, $T_d$ fixed at 10.7, 20 and 24 K
  in turn (β and $T_d$ are degenerate over 90–220 GHz), and $a_{220}$ from the passband rather
  than zero. That is 27 data points for 18 amplitudes and β. At the nominal frequencies the tSZ
  factor is −1.60, −0.95 and +0.04 at 90, 150 and 220 GHz (my arithmetic), so the f220 leak is
  small but not zero.
- *Level 2, variations that test the model.* A separate β for the core, as 2609.08939 needed; the
  dust profile tied to the point-source response with one amplitude, plus a free extended part;
  the passband uncertainty propagated with the Monte Carlo recipe in `README_passbands.txt`.

**Covariance.** The Appendix C script treats the three bands as independent. They are not: the
primary CMB inside the aperture is common to all three. The offline module resamples the objects
jointly across bands and gets the full 27 × 27 matrix.

**Beams.** The bands have different beams (about 2.1′, 1.4′ and 1.0′), and the filter's inner bins
start at 0.74′, below all of them. The measured beams are also not Gaussian: the PA5 f090 solid
angle is 489 nsr, against 411 nsr for a 2.07′ Gaussian (my arithmetic). Three ways to handle it:

1. *Reconvolve to a common 1.6′ Gaussian* with the measured $B_\ell$, as Siegel et al. did. The
   result matches the kSZ map and the y maps, so the same $B_C$ machinery applies. f090 has to be
   sharpened, which amplifies its noise by about 4 at $\ell = 10^4$ and 45 at $1.7 \times 10^4$
   (my arithmetic, Gaussian beams), so it needs a taper in ℓ. Proposed for Phase 1; a new script
   that writes derived maps to new scratch paths.
2. *Degrade everything to the f090 beam.* No sharpening, but the inner bins lose signal and the
   beam no longer matches the kSZ's.
3. *Native beams with a per-band forward model*, as 2609.08939 did with CAP. Fine for the pilot,
   where only the outer bins enter the β fit; model-dependent in the inner bins.

**Radio.** The two recent papers disagree: ≲ 10% at 150 GHz (Siegel et al.) against a fivefold
change in the LRG f090 amplitude when radio hosts are removed (2609.08939). Three bands cannot
constrain a free radio profile on top of dust, so radio is handled by splitting the sample on a
radio match, not by a third template. Two consequences: a radio catalogue has to be found or
downloaded, and a radio cut changes the sample (radio AGN sit in massive haloes), so the kSZ and
the lensing have to be restacked on the same cut before any ratio is formed.

**Significance and dominant systematic.** From 2609.08939, f090 is the most significant single
map, more so than NILC for BGS; scaled to our samples in section 7. Those numbers leave out the
dust-removal uncertainty. The dominant systematic of this route is the dust SED: β, $T_d$ and
their change with radius and redshift, with radio at 90 GHz next.

### Point-source nulling (new, untested)

Works on either route. The filter's response to a beam-convolved point source, $p_i$, is known, so
either fit its amplitude or form $\langle\Delta y\rangle_i - (p_i/p_k)\langle\Delta y\rangle_k$,
which cancels central unresolved emission, dust or radio, exactly, at the cost of one bin. It is a
linear combination of the nine bins, so it passes through the covariance and the simulation
pipeline unchanged. It does not remove extended dust (2502.08850 saw hints of it in pz3 and pz4).

## 6. Phases

### Phase 0: pilot, to replace the estimates below with measurements

0a. *Free diagnostic, no new code.* Restack the existing kSZ per-object filtering with
`stack.estimators: ['tsz_uniformweight']` and `filtering_dir` pointing at
`spec_Y3_DSigma_lensing/`, into a new output folder. This is the mean ΔT of the hILC map around the
galaxies through the v2 filter. It is not a y measurement (the hILC map is a CMB map), but it shows
the tSZ + dust that the velocity weighting has to cancel, which bears on main.tex:953. Untested;
the existing driver accepts both keys.

0b. *The pilot proper.* LRG bin 1 and BGS, catalogue cut `no_src_with_cluster_mask` (the kSZ
objects), the kSZ mask, the v2 filter, per-object filtering on:

- route N: the DR6.02 fiducial y map and one CIB+dβ map;
- route S (added on request): the night, ACT-only f090, f150 and f220 coadds (`map`), at their
  native beams, plus f150 `map_srcfree`.

Then offline: mean and bootstrap, with and without outlier rejection; a random-position null; the
level 0 and level 1 fits on route S, with β from the bins at $R_0 \ge 3'$ as in Appendix C; the
radio split if a catalogue is at hand. Also `diskring` on LRG bin 1 as a cross-check against
2502.08850's pz1 and 2609.08939's LRG profile.

Checks: a Gaussian known answer through the new driver (as `tests/test_dsigma_lensing.py` does for
the library), in y and in μK; the null consistent with zero; the `diskring` amplitude within the
errors of the published profiles at large apertures; the level 1 fit's χ² for its 8 degrees of
freedom.

Output: S/N per bin, per sample and per map; the sign and size of the 1′ dust feature in each
band; the effect of the outlier cut; how far routes N and S disagree. One interactive node; the
time bound comes from a comparable kSZ stack's `sacct`.

### Phase 1: the measurement (direction A)

All five samples on both routes, with the common-beam maps for route S, the deprojection family
for route N, the point-source nulling, nulls, NGC/SGC and DES/non-DES splits, stellar-mass bins and
the radio split. The spread between routes and between SED assumptions is the foreground
systematic of every direction below.

### Phase 2: simulations (direction E, and the beam factors for B and C)

y maps in the `yz` projection at the paper's snapshots (z ≈ 0.26, 0.5, 0.75, 1.0) for the six
simulations, then `filter_type: 'DSigma_lensing'` with `stamp_res: 0.25`, beamed and unbeamed.
First: settle the units (a Gaussian y blob through `stackMap` against
`gaussian_lensing_bin_profile`), then repeat the filter doc's six-simulation leave-one-out test for
$B_C(y)$ and for $B_C(y)/B_C(\tau)$.

### Phase 3: ratios (directions B, C, D)

New scripts in DESIxHSC-Lensing, after the lensing products are frozen.

## 7. Directions

| | Direction | Rough expected significance | Dominant systematic |
|---|---|---|---|
| A | $\langle\Delta y\rangle$ profiles, five samples | Per LRG bin: 6–12σ (NILC) and 3–6σ (f090) on the full sample; 10–20σ and 13–26σ radio-clean. BGS: none expected from NILC on the full sample, 7–13σ from f090; 8–16σ and 13–27σ radio-clean | Dust/CIB inside ~3′; radio at 90 GHz |
| B | $T_{\rm eff}$ from tSZ / kSZ | Capped by the kSZ: 5–11σ per sample, so 9–18% on an amplitude; ~6% for the LRG bins combined | Width of the halo-mass distribution ($M^{5/3}$ against $M$) |
| C | Thermal energy per unit mass, tSZ / lensing | Not estimated: the lensing S/N is not in the draft. On the HSC-overlap objects alone the tSZ falls to roughly a third of A | Different mass weighting of the two stacks |
| D | Mass scaling across stellar-mass bins | Weak: slope uncertainty ~0.3 per sample | Dust and radio fractions changing with stellar mass |
| E | Six simulations through the same filter | Systematics-limited: a 2× difference against 5–10% statistical errors | Halo selection in the simulations |

**A. The profiles.** The foundation; everything else divides it by something.
*Significance:* scaled from the single-aperture CAP significances of 2609.08939 (section 3) by
$\sqrt{N}$ to LRG bin 1 (436,690 stacked objects against 957,095; ×0.68) and to a BGS sample of
similar size to theirs, times an assumed 0.5–1 for CAP to the v2 filter. That factor is not
measured for tSZ; for the kSZ the v1 and v2 filters give nearly the same total S/N (7.69 → 8.04
and similar). The radio-clean numbers do not account for the objects the cut removes. A second
scaling, from 2502.08850's nine-aperture fits (19.4–27.6σ per photometric bin), gives 10–25σ per
LRG bin on the fiducial y map, consistent with the upper end. None of these include the
foreground-removal uncertainty, which both papers say dominates.
*Systematic:* dust in the inner bins, which are also where the kSZ and the beam correction are
hardest; radio at 90 GHz, where the tSZ is otherwise cleanest.

**B. The temperature.** The headline direction: the direct version of Siegel et al.'s inference,
with the radial dependence they deferred.
*Significance:* the kSZ S/N with the v2 filter is 8.04 (BGS) and 10.04, 10.95, 8.69, 5.41 (LRG
bins 1–4), so the ratio's amplitude is known to 9–18% per sample and about 6% for the four LRG bins
in quadrature, before tSZ errors and systematics. A factor-2 temperature deficit is then many σ
statistically. The radial shape is coarse: the kSZ has S/N of a few per bin, so two or three broad
radial bins.
*Systematic:* the mass weighting (factor 1.4–1.7 for plausible widths, section 2). Then foregrounds
in the numerator, and the kSZ normalisation: $T_{\rm eff} \propto r_V$ (0.65 for LRG, 0.64 for
BGS) enters linearly.
*Mitigation:* stellar-mass bins; the same ratio from each simulation with the same selection, so
the comparison is like for like even where the absolute $T_{\rm eff}$ is not interpretable. If a
radio cut is used, the kSZ is restacked on it from its per-object files.

**C. tSZ over lensing.** $\langle\Delta y\rangle / \langle\Delta\Sigma_{\rm tot}\rangle \propto f\,T_{\rm eff}$:
the thermal energy per unit total mass, against the self-similar expectation from the lensing mass.
With A and the paper's f it closes the triangle (C = B × f), which is a consistency test.
*Significance:* the tSZ uses the full ACT overlap (6,709 deg²), the lensing 546 deg²; about 9% of
each sample has HSC pairs. Restacking the tSZ on those objects with the lensing weights makes the
two stacks match but costs a factor ~0.3 in S/N.
*Systematic:* the two stacks weight haloes differently ($M^{5/3}$ with uniform weights against $M$
with source-count weights). Also: the tSZ–lensing covariance is not obviously zero. The kSZ–lensing
independence in the draft (main.tex:773-781) rests on the velocity weighting, which a tSZ stack
lacks; measure it with a common jackknife.

**D. Mass scaling.** $\langle\Delta y\rangle$ against the lensing amplitude across the three
stellar-mass bins of BGS and LRG bin 1 (`configs/masscut/`; `tab:mass_bins`). Self-similar is
$M^{5/3}$; feedback steepens it.
*Significance:* a back-of-envelope: per-bin tSZ errors of 7–20%, lensing amplitudes to 15%, a
factor ~4 in halo mass across the bins (assumed; the draft quotes no halo masses) give a slope
uncertainty near 0.3 per sample. Telling 5/3 from 2 is then about 1σ per sample.
*Systematic:* the dust fraction falls from over 60% to about 20% across Siegel et al.'s mass bins
at 1.6′, and the radio fraction rises with stellar mass; both tilt the slope directly. In
2609.08939 the NILC detection of BGS appears only above log M* = 10.75.

**E. Simulations.** The same six as the paper (Illustris-1, TNG300-1, SIMBA-100, FLAMINGO L1_m9,
fgas−8σ, Jet_fgas−4σ), forward-modelled through the beam, the stamp and the filter. The question
it answers: do the simulations that match f also match $T_{\rm eff}$? The revision's best fit to f
is Jet_fgas−4σ (tracker); Siegel et al. tested only L1_m9 and fgas−8σ.
*Significance:* limited by systematics, not noise.
*Systematic:* the selection. SimulationStacker ranks subhaloes by stellar mass to a target density
with a 5e14 M☉/h parent-halo cap and stacks satellites at their own positions; for
$y \propto M^{5/3}$ the cap, the scatter and the satellites set the answer. A radio cut on the
data has no counterpart in the simulations. Also: the small boxes hold few massive haloes; SIMBA's
`ElectronAbundance` biases temperatures 14% high in the affected gas (the fix is only in
`scripts/simba_test/`); FLAMINGO's `ComptonYParameters` is zero for star-forming gas.

**Later, not planned here:** a joint baryonification or halo-model fit to the three data vectors;
relativistic SZ; apertures matched to the lensing's comoving bins for each galaxy (filter doc,
"Optional"), which matters more for BGS.

## 8. Decisions

**Decided (2026-11-09):**

- Driver: a new script, `make_tsz_stacks_yaml.py`; the production driver is not edited.
- Outlier rejection: every tSZ stack reported with and without it.
- Pilot: the single-frequency route is in it, alongside the y maps.

**Assumed unless told otherwise:** the pilot covers LRG bin 1 and BGS; the code lives in this repo,
and forks 2 and 3 stay as the record of 2502.08850.

**Answered later the same day.** The open items below were answered as *pilot defaults*, not final
choices: (1) the kSZ objects and mask as they are; (2) the deprojections of 2609.08939 (β = 1.6 at
10.7 and 24 K); (3) radio skipped for now; (4) tag the repos, done as `pre-tsz-20261109`;
(5) `daynight`; (6) ACT+Planck; (7) `map_srcfree`; (8) the three frequency coadds; (9) the
10.7 / 20 / 24 K grid. Items 1, 2, 3, 5, 6, 7 and 8 are uninformed: each is a config key encoded in
the output map tag, and `docs/tsz_decision_tests.md` lists the test that would inform it. Note
that 5, 6 and 7 differ from the proposals in section 5, which stay as the alternatives. The
decision log with "pilot default" and "informed" labels is `NOTES/decisions.md` in the main
checkout; progress is in `docs/STATUS.md`.

**Open when the plan was written:**

1. **Selection:** keep exactly the kSZ objects and mask (identical samples across probes), even
   though 2608.00164 and 2609.08939 mask more aggressively (10–15′ around sources and S/N > 6
   clusters)?
2. **Route N baseline:** the fiducial map plus which deprojections? 2502.08850 used β = 1.7 and
   T = 10.7 K as the CIB default; 2609.08939 used β = 1.6 at 10.7 and 24 K.
3. **Radio:** which catalogue (NVSS as in 2609.08939, VLASS as in 2608.00164) and which match
   radius, and may I download it if it is not on Perlmutter? Is the radio-clean sample a null
   test or a candidate baseline? As a baseline it changes the kSZ and lensing samples too.
4. **Freeze:** tag the three repos at the paper state before the first tSZ commit?
5. **Route S, time:** `night` only (proposed), or `daynight` as Siegel et al.?
6. **Route S, data:** ACT only (proposed) or ACT+Planck as 2609.08939?
7. **Route S, sources:** `map` with masks (proposed) or `map_srcfree`?
8. **Route S, granularity:** the three frequency coadds (proposed for the pilot) or the six
   per-array maps?
9. **Route S, dust temperature:** the 10.7 / 20 / 24 K grid, or other values?

## 9. Suggested order

Phase 0a and 0b first: they settle the S/N per route, the size of the dust and radio problems and
how much the outlier cut matters, on two samples. Then A on all samples, with the common-beam
reconvolution for route S, in parallel with the simulation units test and y maps (Phase 2). B
follows as soon as both exist; it needs no lensing, so it does not wait for the revision. C and D
wait for the frozen lensing products.

## Sources

- Filter: DESIxHSC-Lensing `docs/ksz_lensing_matched_filter.md`; `dsigma_lensing.py`;
  `thumbstack.py` and `desi/spec_Y3/make_stacks_yaml.py` at `6f53ecb` (read directly).
- kSZ S/N with the v2 filter, and the 436,690 stacked objects in LRG bin 1: DESIxHSC-Lensing
  `docs/paper_update_plan_20261104.md` lines 343 and 348, which cite
  `v2f-runner-20261025-023727.log` (log not opened). v1-filter S/N: draft `tab:SNR`.
- 1.6′ beam of the y maps: `$DR6/nilc/README_nilc.txt:30`. Of the kSZ map: a code comment
  (`make_stacks_yaml.py:172`) and main.tex:373; not in the header.
- DR6.02 single-frequency products: `$DR6/maps/README_maps.txt`, `$DR6/beams/README_beams.txt`,
  `$DR6/passbands/README_passbands.txt` and directory listings (read directly); FITS headers of
  four coadds on CFS (FREQ, TELESCOP, ACTTAGS, BUNIT); the 489.17 nsr solid angle from the header
  of `coadd_pa5_f090_night_beam_tform_jitter_cmb.txt`. That the frequency coadds carry the PA5 and
  PA4 beams: LAMBDA's `act_dr6.02_maps_info.html`, via a subagent; it is not in the CFS READMEs.
- Appendix C method: `~/projects/ThumbStack_new/scripts/ThumbStack_DustDeproject_zenodo.py` (read
  directly) and the appendix text via a subagent.
- 2502.08850: Tables 1 and 2, Sec. IV.5, V.1, App. A and C. 2608.00164: Sec. II–III, V–VII.
  2609.08939: Sec. II–IV, Tables I, II, IV and X. All from the arXiv HTML text via subagents;
  figures were not read.
- Fork comparison, data inventory, SimulationStacker and DESIxHSC-Lensing survey: subagent reports
  of 2026-11-09. Copies of the first two are in the session scratchpad (`thumbstack_fork_comparison.md`,
  `inventory.md`), which is temporary. Spot-checked here: the tSZ estimators, the hardcoded driver
  settings, the overlap-flag fallback, the outlier cut, the README beam, the S/N lines above.
  Not re-checked: SimulationStacker line references, the catalogue mass columns, the simulation
  map list, the draft line numbers.
- Unverified by anyone: the units of the simulated y maps through the v2 filter; whether
  $B_C(y)/B_C(\tau)$ is stable across simulations; the point-source nulling; the noise cost of
  sharpening f090; every significance in section 7.
