# The central-hole v2 filter: tSZ and kSZ of LRG bins 1–4 and BGS in data and simulations

*Covers LRG bins 1–4 (2026-11-23) and BGS (added 2026-11-24); delegated run (decisions U34–U45, S66–S86 in
`docs/tsz_decisions.md`). The tables of both samples come from the comparison rerun of 2026-11-24 04:40 PST, which
reproduced every LRG number of the 2026-11-23 version (section 3). The advisor's objection: a negative
CIB/dust residual at the galaxy's position is degenerate with a tSZ deficit. The answer built here is a filter that gives
zero weight to the sky inside a hole radius around each galaxy, applied the same way to the data (tSZ and kSZ, galaxy and
random positions) and to the simulations. Every number below is read from the output file named under its table
(`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI`). All results are provisional;
interpretations are marked "provisional reading" and are the session's, not established.*

## 1. Summary

1. **The filter.** The central-hole v2 filter (`DSigma_lensing_hole`) is the v2 filter (`DSigma_lensing`) with the mean
   inside R replaced by the mean over the annulus r_h < r < R: compensated at every R, zero weight inside r_h, the same
   objects as the v2 filter. Hole radii 1.96′ (primary) and 2.59′ (strict); 94 tests pass; the stamp paths of data and
   simulations agree on a central point source (leak past the 1.96′ hole 0.0399 against 0.0397 at a 1.6′ beam).
2. **Data, LRG bin 1, fiducial y map:** the 1.96′ hole keeps 0.669 ± 0.019 of the v2-filter y (outer bins), the 2.59′
   hole 0.390 ± 0.023; on the CIB-deprojected map 0.548 ± 0.024 and 0.299 ± 0.027; at 220 GHz only 0.285 ± 0.054 and
   0.169 ± 0.053. LRG bins 2–4 are alike (0.58–0.64 under the 1.96′ hole on the fiducial map).
3. **The data keep more y outside the hole than every simulated sample variant**, in every LRG bin, on the fiducial map
   (LRG 1: 0.669 against 0.28–0.52 over four simulations and all variants; 7.5–16σ). The optical depth from the kSZ does
   not show this: its retained fraction (0.50 ± 0.10, LRG 1) matches the simulations (0.47–0.57, FLAMINGO).
4. **Data over simulation rises under the hole but stays below 1** for the lensing-calibrated samples: LRG 1 against
   FLAMINGO L1_m9 `lensfit`, fiducial map, 0.38 → 0.54 → 0.53 (v2 filter, 1.96′, 2.59′ hole); the part removed by the
   1.96′ hole is at 0.23 of the simulations. Over the lensing-consistent LRG 1 variants of three FLAMINGO runs the 1.96′
   value spans 0.54–0.95; variants that the lensing excludes reach 1.06–1.23.
5. **BGS behaves differently from the LRGs.** On the fiducial y map the 1.96′ hole keeps *more* y than the v2 filter
   (1.296 ± 0.086; 0.855 ± 0.064 under the 2.59′ hole): the part removed by the 1.96′ hole is negative
   (−1.21e-8 ± 0.20e-8, 5.9σ), and the v2-filter y in the first outer bin (R0 = 2.875′) is consistent with zero. On the CIB-deprojected map
   the 1.96′ hole keeps 0.947 ± 0.050, and the 220 GHz data-minus-random signal lies entirely inside the hole
   (0.008 ± 0.075 kept; outside the hole the galaxy and random stacks are equal, both about −0.07 μK). The
   simulated samples keep 0.39–0.63 of y, so the data exceed every variant by 7.8–10.4σ on the fiducial map and still
   by ≥ 6.4σ on the CIB-deprojected map. τ keeps 0.643 ± 0.041, a little above the simulated τ fractions (0.47–0.63).
   Data over FLAMINGO L1_m9 `lensfit`: 0.140 → 0.309 → 0.306 on the fiducial map, 0.147 → 0.236 → 0.243 on the
   CIB-deprojected map, τ 0.82 → 0.87 → 0.90; but `lensfit` is not lensing-consistent for BGS, and over the
   lensing-consistent variants of three FLAMINGO runs the 1.96′ value spans 0.37–1.16 (L1_m9: 0.52–0.89).
6. **Not done:** the central-hole CAP at 5–15′ (filtering running), the NVSS-clean selection in the simulations, the
   hole-filter τ under other velocity zeroings. Provisional reading (section 7): for the LRGs part of the deficit sits
   inside 2′ and affects y but not τ, as a foreground at the galaxy would; a deficit of about a factor 2 remains outside
   the hole, where a point-like central source cannot reach. For BGS a negative central component on the fiducial y
   map, absent on the CIB-deprojected map, cancels much of the v2-filter signal; removing it doubles data over
   simulation, which then depends mostly on the sample variant.

## Conventions used throughout

- **Filters.** "The v2 filter (`DSigma_lensing`)": the lensing-matched filter of the kSZ analysis. "The central-hole v2
  filter (`DSigma_lensing_hole`)": section 2. Column labels "hole 1.96′" and "hole 2.59′" are the central-hole v2 filter
  with r_h at lensing bin edge 2 (1.9556′) and edge 3 (2.5888′) (`DSigma_lensing_hole1.96`, `DSigma_lensing_hole2.59`).
- **y**: Compton-y (dimensionless), the filter output, data minus the union of the random sets `random-s1` and
  `random-s2` ("random-s1+s2"), **summed over the six bins R0 ≥ 2.875′** (valid for all three filters). Errors:
  jackknife over 100 k-means patches, linear propagation, no Hartlap factor. **T090, T150, T220**: the same on the night
  tapered single-frequency maps (effective beam 1.88′), in μK_CMB. **τ**: the kSZ optical depth (dimensionless) from the
  production velocity-weighted estimator on the hILC map, same six bins.
- **Retained fraction**: the hole-filter sum over the v2-filter sum (same map, same objects). Its error comes from the
  joint jackknife of the three filters (`fraction_err_joint`), which includes their strong correlation.
- **Inner part**: the v2-filter sum minus the hole-filter sum, over the same six outer bins: as the comparison defines
  it, the part of the outer-bin signal that comes from inside the hole radius (the difference of the weights also
  renormalises the annulus, so it is not a pure disc). It is *not* a stack of the bins R0 < 1.96′.
- **Data over simulation**: ratio of the sums; error = data jackknife and simulation halo bootstrap (1,000 resamples) in
  quadrature. Differences between filters use the joint jackknife and the paired bootstrap.
- **Three-band y**: tSZ plus one modified blackbody fitted per bin to T090/T150/T220 (`tsz_sed` level 1). `L1six`: (β,
  T_d) fixed to the sample's six-band Planck-anchored values (`planck_dust/fit_summary.csv`, variant `six`), the like-for-like
  comparison between filters; `L1free`: β free at T_d = 20 K on each filter's own valid bins (β then differs between
  filters). The three-band y is at the trio's 1.88′ beam, not the simulations' 1.6′ (flagged `beam_flag`).
- **Simulations**: FLAMINGO L1_m9, fgas−8σ, Jet fgas−4σ and TNG300-1, y and τ maps at a 1.6′ beam, filtered on 0.25′
  stamps (SimulationStacker). Sample variants are those of the mass-tail test (`docs/tsz_mass_tail_results.md`) plus the
  HOD samples (S69–S71). "Lensing-consistent" is decision S61 (calibrated, Δχ² ≤ 1 against the best fit of every family
  the variant is in, and τ within the data's 1σ); for LRG bins 2–3 no variant passes the τ criterion, so the lensing
  criteria alone are used there ("lensing-only"), as in the mass-tail test. For BGS (FLAMINGO snapshot 71, TNG300-1
  snapshot 80) the full S61 criterion is used, τ included (its v2-filter τ is at 3.9σ); there are no HOD variants for
  BGS (the HOD parameters are for LRGs).

---

## 2. The filter

### 2.1 Definition

With M(<R) the projected signal within R, the v2 filter (`DSigma_lensing`) averages ΔΣ(R) = M(<R)/(πR²) − Σ(R) over
each lensing bin [a, b] with the area weight 2πR dR. The central-hole v2 filter (`DSigma_lensing_hole`) uses instead

  ΔΣ_h(R) = [M(<R) − M(<r_h)] / (π (R² − r_h²)) − Σ(R),  R > r_h,

averaged the same way over each bin with a ≥ r_h. As a weight on Σ, ⟨ΔΣ_h⟩_[a,b] = ∫ d²r Σ(r) w_h(r) with

  w_h(r) = [ln((b² − r_h²) / (max(r, a)² − r_h²)) 1(r_h < r < b) − 1(a ≤ r < b)] / (π (b² − a²)).

- **Compensated at every R**: a uniform sheet gives ΔΣ_h(R) = 0 at each R, not only after the bin average; so a
  constant background (the mean of the map, a smooth large-scale foreground) cancels in every bin.
- **Zero weight inside r_h**: w_h(r) = 0 for r ≤ r_h, in every bin. Emission confined inside r_h (a central point source
  convolved with the beam, up to the beam's tail beyond r_h) does not enter.
- **Reduction**: at r_h = 0 it is the v2 filter exactly.
- **Pixel-exact weights** (`delta_sigma_lensing_hole_weights` in `dsigma_lensing_hole.py`): each pixel's content is
  treated as uniform over the pixel, with f_p(R) the exact fraction of pixel p inside radius R (`pixel_disk_overlap`,
  shared with the v2 filter), so

  W_p = [∫_a^b 2R (f_p(R) − f_p(r_h)) / (R² − r_h²) dR − f_p(b) + f_p(a)] / (π (b² − a²)),

  the R integral by 256-node Gauss–Legendre quadrature per bin. Pixels wholly inside the hole get exactly zero weight,
  pixels straddling r_h count by their part outside it, and a uniform sheet cancels to rounding error.
- **Gaussian known answer** (`gaussian_lensing_hole_bin_profile`): for a unit-flux circular Gaussian of width σ, with
  x = R²/(2σ²), u = x − x_h and Ein(z) = E1(z) + ln z + γ,
  ⟨ΔΣ_h⟩_[a,b] = {e^(−x_h) [Ein(u_b) − Ein(u_a)] + e^(−x_b) − e^(−x_a)} / (π (b² − a²)).

**Bins.** The nine aperture radii are R0 = 1, 1.625, 2.25, …, 6′ with lensing bin edges 0.7406, 1.3503, 1.9556, 2.5888,
3.1929, 3.8367, 4.4350, 5.0874, 5.6789, 6.3392′ (`/pscratch/sd/r/rhliu/logs/tsz-hole-compare-20261123-212719.log`). The
holes sit at edge 2 (r_h = 1.9556′, valid bins R0 ≥ 2.25′, 7 of 9) and edge 3 (r_h = 2.5888′, valid bins R0 ≥ 2.875′,
6 of 9) (U35). Bins inside the hole are written as exact zeros and are never stacked.

**The same objects.** The hole filters reuse the v2 filter's object mask (`filtMask`: masked pixels and the point-source
test) exactly, so every filter stacks the same galaxies. Shown by: `tests/test_thumbstack_hole.py` (bit for bit), the
smoke check (section 3), and the stack counts, identical across filters and maps (LRG 1: 436,690 data objects of 597,109
catalogue rows; LRG 2: 671,923 of 918,354; LRG 3: 535,470 of 731,638; LRG 4: 218,030 of 297,823; BGS: 1,633,126 of
2,224,546; the kSZ files report the same `n_stacked` for all three filters). Sources: `/pscratch/sd/r/rhliu/logs/tsz_hole_pstack_1.96_20261123-172434.log`,
`.../tsz_hole_stack_LRG_z{2,3,4}_{1.96,2.59}_20261123-210531.log`, `.../tsz_hole_stack_BGS_{1.96,2.59}_20261124-034538.log`,
`$TSZ/hole/compare/data_tau.csv` (`n_stacked`; it prints the BGS count rounded to six digits, 1.63313e6), and
`$TSZ/hole/ksz/BGS/*/ksz_hole.npz` (`n_stacked` 1,633,126 for each filter).

### 2.2 Relation to the ring-ring CAP and to the v2 filter's bins

The central-hole v2 filter is the analogue, for the v2 filter, of the `ringring2` variant of the CAP filter in the
older analysis (fork `~/projects/ThumbStack_new/src/thumbstack.py`, lines 415–432): there an inner ring r_h < r ≤ R0
minus an outer ring R0 < r ≤ √(2R0² − r_h²) rescaled to the same area, written "so that we can mask out the CIB from dust
contamination at the central pixel in galaxies" (comment in that file). Here the disc mean of ΔΣ(R) becomes an annulus
mean and the bin structure of the v2 filter is kept (U34).

It is a separate filter, not a linear combination of the v2 filter's bins (the user's decision, U34). On ΔΣ it reads
⟨ΔΣ_h⟩_[a,b] = ∫ d²r ΔΣ(r) Q(r) with

  Q(r) = [1(a ≤ r < b) − (r_h²/r²) ln((b² − r_h²) / (max(r, a)² − r_h²)) 1(r_h < r < b)] / (π (b² − a²)),

which is not piecewise constant on the lensing bins (`hole_lensing_kernel`). The matching lensing measurement would need
fine radial bins; the lensing therefore keeps the v2 filter and calibrates the simulated samples, while y and τ get the
hole filter on both sides (U38).

### 2.3 Noise against the v2 filter

The analytic white-noise variance (∫ w_h² against ∫ w²) was not computed. Two measured comparisons instead:

| Quantity | R0 | hole 1.96′ / v2 filter | hole 2.59′ / v2 filter |
|---|---|---|---|
| Per-object scatter, `nilc-fid` (20,000-row smoke set) | 2.875′ | 0.687 | 0.271 |
| | 6.0′ | 0.890 | 0.823 |
| Per-object scatter, hILC map (kSZ) | 2.875′ | 0.573 | 0.213 |
| | 6.0′ | 0.872 | 0.782 |
| S/N of the outer-bin y sum, `nilc-fid`, LRG 1 | sum | 12.43 against 13.95 | 9.61 against 13.95 |

Source: output of `python checks/tsz_hole_smoke_check.py` (rows `sd h/v2`), rerun by this write-up on 2026-11-23 (stdout
only); `$TSZ/hole/compare/data_sums.csv` (`snr`). The per-object scatter includes CMB, noise and signal, not white noise
alone. The jackknife error of the outer-bin y sum (`nilc-fid`) is 0.70–0.77 of the v2 filter's under the 1.96′ hole and
0.57–0.61 under the 2.59′ hole over LRG bins 1–4 (`retained_data.csv`, `sum_hole_err` / `sum_v2_err`); the hole loses
signal faster than noise, so S/N drops by 11% (1.96′) and 31% (2.59′) for LRG 1. For BGS the error ratios are 0.78
(1.96′) and 0.59 (2.59′), but the signal does not fall: the S/N of the `nilc-fid` sum rises from 7.0 (v2 filter) to
11.6 (1.96′) and 10.1 (2.59′) (`data_sums.csv`, `snr`).

### 2.4 Tests

`OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_dsigma_lensing_hole.py tests/test_thumbstack_hole.py
tests/test_tsz_hole_filtering.py -q`: **94 passed** in 30 s (this write-up, 2026-11-23, worktree at `a28c917`; the
working tree then had uncommitted changes by other sessions to `thumbstack.py`, `make_tsz_stacks_yaml.py` and
`tsz_stack.py`, so this is the state of that tree, not of a commit).

| File | What it establishes |
|---|---|
| `tests/test_dsigma_lensing_hole.py` | The weights: r_h = 0 gives the v2 filter; a uniform sheet cancels and a point mass inside the hole gives zero; pixel weights match the continuous w_h; a Gaussian (FWHM 1.6, 1.88, 2.07, 4′; both holes) on ideal stamps converges to the exact answer (relative error ≤ 14% of the small hole response on 0.25′ stamps, ≤ 1.8% on 0.125′; ≤ 2.6e-3 of the v2-filter response); an off-centre position; the exact answer against direct integration; the kernel Q on ΔΣ |
| `tests/test_thumbstack_hole.py` | Inside ThumbStack: hole names snap to a bin edge; one pass with the v2 filter and both holes gives the v2 filter's `filtMap` and `filtMask` bit for bit, and the v2 filter's `filtMask` for the hole names; `extractStamp` + `analyzeObject` equal the weights applied directly (to 1e-10) and the exact Gaussian at the beam broadened by the bilinear stamp interpolation (within 6% in the first valid bin, 2% beyond); existing filter names parse as before |
| `tests/test_tsz_hole_filtering.py` | The driver and the offline stack: config keys and refusals (`alsoStandard` refused under the production root); one pass writes one file per filter with `valid_bins`, `r_hole_arcmin`, `hole_edge_index`; the v2-filter block bit-identical to a plain v2-filter run; dry run and all-or-nothing `--skip-existing`; the stack keeps only the valid bins and equals a plain filter on those bins bit for bit; point-source nulling refused for the hole filter |

The stamp interpolation matters for a compact source: the test's comment records that bilinear interpolation of the
0.5′ map onto the 0.25′ stamp raises the hole response of a narrow Gaussian by +9% (1.96′) and +17% (2.59′) against the
exact answer at the map's width (`tests/test_thumbstack_hole.py`, `test_analyze_object_end_to_end_hole`).

### 2.5 Point-source response, data path and simulation path

A unit central point source convolved with a Gaussian beam, through ThumbStack's stamp path (100 random sub-pixel
positions, 0.5′ map, 0.25′ stamps), per R0, as the hole response over the v2-filter response:

| Beam FWHM | R0 | hole 1.96′ (stamp) | exact, beam only | exact, beam + pixel tent | hole 2.59′ (stamp) | exact, beam + pixel tent |
|---|---|---|---|---|---|---|
| 1.6′ | 2.25′ | 0.0292 | 0.0225 | 0.0293 | – | – |
| 1.6′ | 2.875′ | 0.0399 | 0.0281 | 0.0388 | 0.00294 | 0.00264 |
| 1.6′ | 6.0′ | 0.0259 | 0.0178 | 0.0251 | 0.00169 | 0.00158 |
| 1.88′ | 2.875′ | 0.0951 | 0.0798 | 0.0936 | 0.0116 | 0.0108 |
| 1.88′ | 6.0′ | 0.0683 | 0.0557 | 0.0670 | 0.00921 | 0.00884 |
| 2.07′ | 2.875′ | 0.1393 | 0.1245 | 0.1379 | 0.0213 | 0.0202 |

Source: `$TSZ/hole/compare/point_source.csv` (dec = 0°; columns `hole*_over_v2_stamp`, `*_exact_beam`,
`*_exact_broadened_square_pix`); at dec = −30° the stamp values are 0.0385 (1.96′) and 0.00278 (2.59′) at 1.6′ and
R0 = 2.875′. The v2 filter's own stamp response at R0 = 2.875′ is 0.989 of a unit source at 1.6′ (`v2_stamp`).

| Filter | R0 | FWHM | Data path (ThumbStack) | Simulation path (SimulationStacker) | Relative difference |
|---|---|---|---|---|---|
| hole 1.96′ | 2.875′ | 1.6′ | 0.039913 ± 0.000089 | 0.0397 | +0.0054 |
| hole 2.59′ | 2.875′ | 1.6′ | 0.002941 ± 0.000014 | 0.00291 | +0.0108 |

Source: `$TSZ/hole/compare/point_source_agreement.csv` (reported, not enforced; tolerance 3%). **The simulation-side
numbers are not from an output file**: they are entered in `desi/spec_Y3/configs/tsz/hole_compare.yaml`
(`point_source.sim_reference`, "as reported", from SimulationStacker's `scripts/tsz/check_hole_point_source.py`, 'sampled'
map), and no CSV of that script was found under `$TSZ/sims/hole/` or in the SimulationStacker worktree. It was not rerun
here (the SimulationStacker worktree has uncommitted changes to `src/filters.py` by another session).

In words: at the y maps' 1.6′ beam a source confined to the galaxy's position leaks 3–4% of its v2-filter response past
the 1.96′ hole and 0.2–0.3% past the 2.59′ hole; at the tapered single-frequency maps' 1.88′ beam, 7–10% and about 1%.

---

## 3. What was run

All jobs: interactive QOS, one CPU node, account `desi`, submitted by the orchestrating session.

| Job | What | Launcher, stage | State, elapsed |
|---|---|---|---|
| 61895488 | Smoke test: LRG 1, first 20,000 rows, `nilc-fid` and hILC, v2 filter written alongside (own root `$TSZ/hole_smoke/`) | `slurm/tsz_hole_filter.sh smoke` | COMPLETED 0:0, 00:01:32 |
| 61895554 | LRG 1 filtering: data (6 maps), `random-s1` and `random-s2` (5 maps each) | `tsz_hole_filter.sh pilot` | COMPLETED 0:0, 00:43:55 |
| 61898469 | LRG 1 stacks (both holes) and kSZ | `tsz_stack.py`, `tsz_hole_ksz.py` | COMPLETED 0:0, 00:03:04 |
| 61898664 | LRG 2–4 filtering: data and `random-s1` | `tsz_hole_filter.sh lrg234` | COMPLETED 0:0, 00:54:43 |
| 61901332 | Simulations: HOD offsets fitted to the lensing (SimulationStacker) | `scripts/tsz/runINT_hole.sh hod_fit` | COMPLETED 0:0, 00:08:30 |
| 61901639 | Simulations: selections, restack with three filters, summary (LRG targets) | `runINT_hole.sh all`, `SUMMARY=1` | COMPLETED 0:0, 00:34:37 |
| 61902886 | LRG 2 filtering, `random-s2` | `tsz_hole_filter.sh lrg234-s2a` | COMPLETED 0:0, 00:41:35 |
| 61904159 | LRG 3–4 filtering, `random-s2` | `tsz_hole_filter.sh lrg234-s2b` | COMPLETED 0:0, 01:00:08 |
| 61905096 | LRG 2–4 stacks (both holes), the joint-group stacks of the mass-differential test, LRG 2–4 kSZ | `tsz_massdiff_stack.sh hole-lrg1 hole-lrg234` and plain `tsz_stack.py` / `tsz_hole_ksz.py` steps | COMPLETED 0:0, 00:21:16 |
| 61907590 | BGS filtering: data (6 maps), from `06e64fb` | `tsz_hole_filter.sh bgs-data` | COMPLETED 0:0, 00:40:19 |
| 61908154 | BGS filtering, `random-s1` (5 maps) | `tsz_hole_filter.sh bgs-s1` | COMPLETED 0:0, 00:36:48 |
| 61908657 | BGS filtering, `random-s2`, maps 0–1 | `tsz_hole_filter.sh bgs-s2a` | COMPLETED 0:0, 01:05:57 |
| 61909913 | BGS filtering, `random-s2`, maps 2–3 | `tsz_hole_filter.sh bgs-s2b` | COMPLETED 0:0, 01:02:49 |
| 61910804 | BGS filtering, `random-s2`, map 4; beside it the BGS kSZ for the three filters, the BGS mass-bin kSZ for the three filters, the kSZ zeroing full run | `tsz_hole_filter.sh bgs-s2c`; `tsz_hole_ksz.py -p configs/tsz/hole_ksz_BGS.yaml` and `-p configs/tsz/massdiff_ksz_BGS.yaml`; `tsz_ksz_zeroing.py` | COMPLETED 0:0, 01:00:48 |
| 61911619 | BGS stacks (both holes), the BGS joint-group stacks (`hole-bgs`), the BGS joint jackknife | `tsz_stack.py -p configs/tsz/hole_stack_BGS_{1.96,2.59}.yaml`; `tsz_massdiff_stack.sh hole-bgs`; `tsz_hole_compare.py --joint-jk --samples BGS` | COMPLETED 0:0, 00:27:33 |
| 61912112 | Simulations: BGS selections, restack with three filters, summary | `runINT_hole.sh all`, `TARGETS=BGS`, with summary | COMPLETED 0:0, 00:25:49 |

Sources: `sacct` (state, elapsed); logs in `/pscratch/sd/r/rhliu/logs/`: `tsz-hole-{smoke,pilot,pilot-stack,lrg234,lrg234-s2a,lrg234-s2b,stacks-lrg}-*.log`
with per-step `tsz_hole_*_{jobid}.log`, `tsz-hole-sims-{hodfit,lrg}-*.log`; for BGS
`tsz-hole-bgs-{data,s1,s2a,s2b}-*.log`, `tsz-hole-bgs-s2c-plus-20261124-024419.log`, the per-map
`tsz_hole_bgs-*_map*_{jobid}.log`, `tsz_hole_ksz_BGS_20261124-024419.log`, `tsz_massdiff_ksz_BGS_20261124-024419.log`,
`tsz_ksz_zeroing_full_20261124-024419.log`, `tsz-hole-stacks-bgs-20261124-034538.log` with
`tsz_hole_stack_BGS_{1.96,2.59}_20261124-034538.log`, `tsz_massdiff_stack_BGS_hole{1.96,2.59}_61911619_20261124-040024.log`,
`tsz_hole_compare_jointjk_BGS_20261124-034538.log`, and `tsz-hole-sims-bgs-20261124-041349.log`. The LRG 2–4 kSZ log
(`tsz_hole_ksz_lrg234_20261123-210531.log`, 2 min 47 s) carries the time stamp of job 61905096's log, which is how it is
assigned to that job. The LRG comparison ran first on 2026-11-23, 21:27–21:33 PST (`tsz-hole-compare-jointjk-20261123-212719.log`,
`tsz-hole-compare-20261123-212719.log`); the comparison of all five samples was rerun on the login node on 2026-11-24,
04:40–04:42 PST (`tsz-hole-compare-20261124-044028.log`) and rewrote every file under `$TSZ/hole/compare/`; those
logs record no allocation.

**BGS steps** (`sacct` per step: elapsed, peak resident memory MaxRSS; `/usr/bin/time` in the step logs):

| Job | Step | Elapsed | MaxRSS |
|---|---|---|---|
| 61907590 | filtering, data, one step per map (6, four at once, 64 cores and 110G each) | 19:28–20:55 per map | 42.7–46.2 GiB |
| 61908154 | filtering, `random-s1` (5 steps, four at once) | 16:57–20:49 per map | 42.7–43.8 GiB |
| 61908657, 61909913 | filtering, `random-s2` (two maps at once, 100 cores and 230G each) | 1:02:19–1:05:31 per map | 158.2–158.4 GiB |
| 61910804 | filtering, `random-s2` map 4 | 1:00:32 | 160.1 GiB |
| 61910804 | BGS kSZ, three filters (10,000 joint resamples, 100 patches, 200 shuffles) | 3:23 | 8.9 GiB |
| 61910804 | BGS mass-bin kSZ, three filters (200 patches) | 4:41 | 8.9 GiB |
| 61910804 | kSZ zeroing full run (BGS, LRG 2–4) | 15:08 | 49.6 GiB |
| 61911619 | BGS hole stacks, 1.96′ and 2.59′ (in parallel) | 14:23, 14:36 | 34.5, 32.2 GiB |
| 61911619 | BGS joint-group stacks, 2.59′ and 1.96′ | 9:34, 10:02 | 24.8, 25.5 GiB |
| 61911619 | BGS joint jackknife | 2:43 | 15.6 GiB |
| 61912112 | simulations (select 1.2–1.3 min, stack 1.9–11.0 min, assemble ≤ 0.2 min, summary 12 min) | 25:44 | 51.2 GiB |

Source: `sacct -j <id> --format=JobID,JobName,State,ExitCode,Elapsed,MaxRSS`; the step-to-task assignment from the step
logs' `Elapsed (wall clock)` and from the launcher logs' start and end times. The launcher gives each data or `random-s1`
map 64 cores and 110G, each `random-s2` map 100 cores and 230G (launcher logs: "-c 64, 110G each", "-c 100, 230G
each"). The `sacct` MaxRSS covers the whole step (all processes of its task) and can exceed the largest single
process, which `/usr/bin/time` in the step logs gives as 3.2 GiB (BGS
kSZ), 3.9 GiB (mass-bin kSZ), 4.3 GiB (zeroing), 18.4 and 16.1 GiB (hole stacks, 1.96′ and 2.59′), 5.3 GiB (joint
jackknife). The per-task peaks of the simulation stage are 0.6–9.7 GB (`tsz-hole-sims-bgs-20261124-041349.log`).

**Configs** (`desi/spec_Y3/configs/tsz/`): filtering `hole_smoke_LRG.yaml`, `hole_LRG.yaml` (data; maps 0–5: `nilc-fid`,
`nilc-cib_b1.6_T24.0`, the night tapered f090/f150/f220, the hILC map), `hole_random_LRG.yaml` (`random-s1`),
`more_randoms_hole_LRG.yaml` (`random-s2`), and the BGS twins `hole_BGS.yaml`, `hole_random_BGS.yaml`,
`more_randoms_hole_BGS.yaml`. One pass writes both holes (`holeEdgeIndices: [2, 3]`). Stacks
`hole_stack_{LRG_z1..z4,BGS}_{1.96,2.59}.yaml` (selections: full, `radio-clean_nvss_r1.0`, the stellar-mass thirds;
10,000 bootstraps, 100 jackknife patches; no point-source nulling); kSZ `hole_ksz_{LRG,BGS}.yaml` (and
`massdiff_ksz_BGS.yaml` for the BGS mass bins); comparison
`hole_compare.yaml`. The v2-filter reference of the tSZ comparison is the 2026-11-19 stack
(`stack_more_randoms_{sample}.yaml`, `$TSZ/stacks/more_randoms_{sample}_DSigma_lensing/`), not a v2-filter block of the hole pass.

**Outputs**: per-object filtering `$TSZ/spec_Y3_DSigma_lensing_hole{1.96,2.59}/{map_tag}/kszmask/{data,random-s1,random-s2}/full_no_src_with_cluster_mask/DESIY3_{LRG_z1..z4,BGS}/`
(64 LRG and 16 BGS files per hole); stacks `$TSZ/stacks/hole_{LRG_z1..z4,BGS}_DSigma_lensing_hole{1.96,2.59}/`; kSZ
`$TSZ/hole/ksz/{LRG_z1..z4,BGS}/{DSigma_lensing,DSigma_lensing_hole1.96,DSigma_lensing_hole2.59}/ksz_hole.npz`; comparison
`$TSZ/hole/compare/`; simulations `$TSZ/sims/hole/{hod_fit,selections,per_halo,summary}/` (BGS: `selections/BGS/`,
`per_halo/BGS/`, `summary/summary_BGS*`; no `hod_fit` for BGS).

**Code recorded in the filtering files** (`meta.git_commit`, every file `git_dirty = true`):

| Files | Commit recorded |
|---|---|
| LRG 1 data, `random-s1`, one `random-s2` map | `f6b83f9` |
| LRG 1 `random-s2`, four maps | `33a4729` |
| LRG 2–4 data | `0b5499a` |
| LRG 2–4 `random-s1` | `8e24e3b` |
| LRG 2 `random-s2` | `64db62a` |
| LRG 3–4 `random-s2` | `3358a96` |
| BGS data (6 maps) | `06e64fb`, `git_dirty = true` |
| BGS `random-s1` (5 maps), `random-s2` maps 0–3 | `674a886`, `git_dirty = false` |
| BGS `random-s2` map 4 (f220; stage `bgs-s2c`) | `674a886`, `git_dirty = true` |

Source: `meta` of the 80 files under `$TSZ/spec_Y3_DSigma_lensing_hole1.96/`; the 80 files of the 2.59′ hole record the
same commits and flags. Every LRG file has `git_dirty = true`. The commit changed inside a job because
commits were made while it ran; S74 records that the LRG 1 pilot ran the reviewed pre-fix working tree (the review's
Warnings do not touch the filtering arithmetic). The simulation side ran SimulationStacker `5b73916` with a clean tree
for LRG (`code` in `$TSZ/sims/hole/hod_fit/*/*.json`) and `34e8d8f` with a clean tree for BGS (`commit`, `dirty_files`
in `$TSZ/sims/hole/per_halo/BGS/*.json`). The comparison ran at `2191813` on 2026-11-23 and at `33ac112` on 2026-11-24
(`$TSZ/hole/compare/run.json`, `git_commit`); `tsz_hole_compare.py` and `hole_compare.yaml` are unchanged between the
two commits (`git diff 2191813 33ac112`), and the LRG inputs were not rewritten, so the LRG tables are the same: this
write-up re-read 176 LRG numbers of sections 4–6 from the new tables and found every one unchanged.

**Checks that passed**

| Check | Result | Source |
|---|---|---|
| Smoke: v2-filter block of the one-pass filtering against production, `nilc-fid`, rows [:20,000] | `filtMap` and `filtMask` identical (exact equality) | `checks/tsz_hole_smoke_check.py`, rerun by this write-up (stdout); its docstring records the same for job 61895488 |
| Smoke: hole files against the v2 filter, both maps | `filtMask` and `filtarea` equal, bins inside the hole exactly 0, r_h at the bin edge; 14,654 of 20,000 objects pass the point-source test | same |
| Smoke: hILC v2-filter block against the production kSZ filtering | max difference / max 1.8e-16; `filtMask` difference 0 | `$TSZ/hole/ksz/checks/check_smoke_20261124T003905.json` |
| kSZ: v2 filter on the full sample against the production kSZ stack | max relative 2.9e-14 (LRG 1), 1.8e-14 (LRG 2), 3.9e-15 (LRG 3) | `tsz_hole_pstack_ksz_20261123-172434.log`, `tsz_hole_ksz_lrg234_20261123-210531.log`, `$TSZ/hole/ksz/checks/check_production_*.json` |
| Comparison, 2026-11-23 (LRG): the LRG 1 pilot numbers, the ACT-resolution three-band refits (`act_refit`), the kSZ joint files, the simulations against the mass-tail stacks (12 files), 576 mass-tail rows | 629 pass, 0 FAIL, 1 skipped (BGS kSZ), 2 reported (point source) | `tsz-hole-compare-20261123-212719.log` (its `checks.csv` was overwritten by the rerun) |
| Comparison, 2026-11-24 (five samples): the checks of the first run, with 154 BGS rows: the `act_refit` three-band refits (4), the kSZ joint file (1), the joint-jackknife file (1), the simulations against the mass-tail stacks (4 files, 72 equal values each), 144 mass-tail rows | 779 pass, 0 FAIL, 0 skipped, 2 reported (point source); 10 entries in `missing.md` | `$TSZ/hole/compare/checks.csv`; `tsz-hole-compare-20261124-044028.log` |
| Joint jackknife: profiles and errors of every stack file reproduced (LRG 2–4 in this log, 45 files; LRG 1's file written at 18:30 and re-verified by the comparison) | profile max relative ≤ 1.2e-13, errors ≤ 3.3e-15 | `tsz-hole-compare-jointjk-20261123-212719.log`; `checks.csv` (`joint_file`) |
| Joint jackknife, BGS (15 stack files: three filters × full, `radio-clean_nvss_r1.0`, three stellar-mass thirds; 100 patches each) | profile max relative ≤ 1.8e-13, errors ≤ 6.2e-15 | `tsz_hole_compare_jointjk_BGS_20261124-034538.log` |
| kSZ, BGS: v2 filter on the full sample against the production kSZ stack | max relative 6.2e-15 (tolerance 1e-10) | `tsz_hole_ksz_BGS_20261124-024419.log` |

The full-sample v2-filter block of the *same pass* was not written for LRG bins 1–4 or BGS (`alsoStandard` is refused under the
production root): the "v2 filter of the same pass equals production" statement rests on the 20,000-row smoke set for
the tSZ, and on the kSZ check above for the hILC map.

---

## 4. Data results, LRG bins 1–4 and BGS

### 4.1 y on the two y maps

| Sample | Map | v2 filter | hole 1.96′ | hole 2.59′ |
|---|---|---|---|---|
| LRG 1 | `nilc-fid` | 1.447e-7 ± 1.04e-8 (14.0σ) | 9.69e-8 ± 7.8e-9 (12.4σ) | 5.64e-8 ± 5.9e-9 (9.6σ) |
| LRG 1 | `nilc-cib_b1.6_T24.0` | 1.554e-7 ± 1.07e-8 | 8.51e-8 ± 8.4e-9 | 4.65e-8 ± 6.4e-9 |
| LRG 2 | `nilc-fid` | 1.304e-7 ± 9.1e-9 (14.3σ) | 8.28e-8 ± 6.8e-9 (12.2σ) | 5.12e-8 ± 5.4e-9 (9.4σ) |
| LRG 2 | `nilc-cib_b1.6_T24.0` | 1.396e-7 ± 9.2e-9 | 7.27e-8 ± 6.8e-9 | 4.71e-8 ± 5.5e-9 |
| LRG 3 | `nilc-fid` | 1.065e-7 ± 9.7e-9 (11.0σ) | 6.19e-8 ± 7.5e-9 (8.3σ) | 3.34e-8 ± 5.9e-9 (5.7σ) |
| LRG 3 | `nilc-cib_b1.6_T24.0` | 1.145e-7 ± 9.7e-9 | 5.01e-8 ± 7.6e-9 | 2.75e-8 ± 6.2e-9 |
| LRG 4 | `nilc-fid` | 1.233e-7 ± 1.64e-8 (7.5σ) | 7.69e-8 ± 1.15e-8 (6.7σ) | 5.22e-8 ± 9.4e-9 (5.6σ) |
| LRG 4 | `nilc-cib_b1.6_T24.0` | 1.366e-7 ± 1.64e-8 | 6.93e-8 ± 1.19e-8 | 4.49e-8 ± 9.9e-9 |
| BGS | `nilc-fid` | 4.082e-8 ± 5.83e-9 (7.0σ) | 5.29e-8 ± 4.6e-9 (11.6σ) | 3.49e-8 ± 3.5e-9 (10.1σ) |
| BGS | `nilc-cib_b1.6_T24.0` | 4.263e-8 ± 5.95e-9 | 4.04e-8 ± 4.6e-9 | 2.77e-8 ± 3.5e-9 |

Source: `$TSZ/hole/compare/data_sums.csv` (`selection = full`, `route = y:*`; `sum_outer`, `err_jk`, `snr`). Under the v2
filter the CIB-deprojected y is the larger of the two; under both holes the fiducial y is the larger (as in
`docs/tsz_followup_checks.md`, section 3.3). This holds for BGS too.

**BGS: the 1.96′ hole sum is larger than the v2-filter sum** on `nilc-fid`, at higher S/N. Per bin, the v2-filter
`nilc-fid` y at R0 = 2.875′ is −9.6e-10 ± 1.0e-9, consistent with zero, against 6.13e-9 ± 0.78e-9 under the 1.96′ hole
at the same R0 and 3.2e-9 ± 1.1e-9 for the v2 filter on the CIB-deprojected map; by R0 = 6′ the v2 filter and the 1.96′
hole agree on `nilc-fid` (9.1e-9 ± 1.1e-9 and 8.9e-9 ± 1.0e-9) (`$TSZ/hole/compare/data_profiles.csv`, `value`, `err_jk`).
**Provisional reading:** something negative inside about 2′ of the BGS positions cancels the tSZ in the v2 filter's
first outer bins on the fiducial map, less so on the CIB-deprojected map.

### 4.2 The three tapered bands and the three-band y

| Sample | Filter | T090 [μK] | T150 [μK] | T220 [μK] |
|---|---|---|---|---|
| LRG 1 | v2 filter | −0.479 ± 0.099 | −0.021 ± 0.101 | 1.248 ± 0.134 |
| LRG 1 | hole 1.96′ | −0.281 ± 0.077 | −0.100 ± 0.078 | 0.356 ± 0.100 |
| LRG 1 | hole 2.59′ | −0.143 ± 0.061 | −0.041 ± 0.062 | 0.211 ± 0.082 |
| LRG 2 | v2 filter | −0.501 ± 0.083 | −0.108 ± 0.081 | 1.194 ± 0.120 |
| LRG 2 | hole 1.96′ | −0.323 ± 0.064 | −0.143 ± 0.063 | 0.384 ± 0.095 |
| LRG 2 | hole 2.59′ | −0.207 ± 0.050 | −0.090 ± 0.051 | 0.309 ± 0.074 |
| LRG 3 | v2 filter | −0.417 ± 0.092 | −0.074 ± 0.092 | 0.881 ± 0.143 |
| LRG 3 | hole 1.96′ | −0.232 ± 0.074 | −0.098 ± 0.072 | 0.160 ± 0.106 |
| LRG 3 | hole 2.59′ | −0.134 ± 0.059 | −0.060 ± 0.059 | 0.115 ± 0.084 |
| LRG 4 | v2 filter | −0.581 ± 0.136 | −0.224 ± 0.135 | 0.717 ± 0.208 |
| LRG 4 | hole 1.96′ | −0.388 ± 0.107 | −0.216 ± 0.103 | 0.064 ± 0.142 |
| LRG 4 | hole 2.59′ | −0.263 ± 0.088 | −0.164 ± 0.082 | 0.066 ± 0.109 |
| BGS | v2 filter | −0.131 ± 0.046 | −0.059 ± 0.043 | 0.654 ± 0.069 |
| BGS | hole 1.96′ | −0.198 ± 0.037 | −0.166 ± 0.034 | 0.005 ± 0.049 |
| BGS | hole 2.59′ | −0.126 ± 0.030 | −0.106 ± 0.028 | 0.038 ± 0.039 |

Source: `$TSZ/hole/compare/data_sums.csv` (`route = T:f090/f150/f220`). The 220 GHz signal (dust; the tSZ is null there)
falls by a factor 3.1–11 under the 1.96′ hole and is consistent with zero for LRG bins 3–4. In BGS it falls from
0.654 ± 0.069 μK (9.5σ) to 0.005 ± 0.049 μK: all of the BGS 220 GHz data-minus-random signal of the outer bins comes
from inside the hole (the galaxy stack alone is about −0.07 μK there, as the random stack; section 4.5). At the same
time BGS T090 and T150 become more negative under the 1.96′ hole (T150 −0.166 ± 0.034 μK, 4.9σ, against
−0.059 ± 0.043 μK under the v2 filter). **Provisional reading:** a positive dust term inside the hole that offsets the
tSZ decrement under the v2 filter would do this.

| Sample | Filter | `L1six` y (β fixed) | χ² / dof | `L1free` y (β free, 20 K) | β (Δχ² = 1) | flags |
|---|---|---|---|---|---|---|
| LRG 1 | v2 filter | 1.40e-7 ± 1.88e-8 | 8.41 / 9 | 1.41e-7 ± 1.88e-8 | 2.15 (1.81–2.50) | |
| LRG 1 | hole 1.96′ | 8.40e-8 ± 1.45e-8 | 9.02 / 7 | 8.37e-8 ± 1.45e-8 | 2.19 (1.86–2.52) | beam |
| LRG 1 | hole 2.59′ | 4.69e-8 ± 1.19e-8 | 9.42 / 6 | 4.74e-8 ± 1.18e-8 | 2.37 (≥ 0.56, one-sided) | beam |
| LRG 2 | v2 filter | 1.36e-7 ± 1.51e-8 | 15.92 / 9 | 1.17e-7 ± 1.51e-8 | 2.44 (2.15–2.74) | |
| LRG 2 | hole 1.96′ | 7.05e-8 ± 1.16e-8 | 17.26 / 7 | 6.65e-8 ± 1.17e-8 | 2.45 (2.17–2.74) | beam |
| LRG 2 | hole 2.59′ | 4.81e-8 ± 9.1e-9 | 5.58 / 6 | 4.24e-8 ± 8.9e-9 | 3.09 (≥ 2.02, one-sided) | beam |
| LRG 3 | v2 filter | 1.07e-7 ± 1.73e-8 | 7.94 / 9 | 9.80e-8 ± 1.74e-8 | 2.44 (2.05–2.83) | |
| LRG 3 | hole 1.96′ | 4.93e-8 ± 1.40e-8 | 7.77 / 7 | 5.14e-8 ± 1.41e-8 | 2.55 (2.15–2.96) | beam |
| LRG 3 | hole 2.59′ | 3.30e-8 ± 1.16e-8 | 3.09 / 6 | 3.92e-8 ± 1.01e-8 | 0.50 (grid edge, no interval) | beam |
| LRG 4 | v2 filter | 1.18e-7 ± 2.70e-8 | 17.04 / 9 | 1.27e-7 ± 2.63e-8 | 3.35 (≥ 2.70, one-sided) | |
| LRG 4 | hole 1.96′ | 7.55e-8 ± 2.10e-8 | 14.04 / 7 | 8.44e-8 ± 2.04e-8 | 3.18 (≥ 2.58, one-sided) | beam |
| LRG 4 | hole 2.59′ | 5.50e-8 ± 1.74e-8 | 13.93 / 6 | 5.62e-8 ± 1.68e-8 | 3.50 (grid edge) | beam |
| BGS | v2 filter | 3.07e-8 ± 9.6e-9 | 87.10 / 9 | 2.68e-8 ± 9.2e-9 | 3.50 (grid edge; ≥ 3.45, one-sided) | |
| BGS | hole 1.96′ | 2.97e-8 ± 7.5e-9 | 92.06 / 7 | 3.83e-8 ± 7.1e-9 | 3.50 (grid edge; ≥ 3.45, one-sided) | beam |
| BGS | hole 2.59′ | 3.11e-8 ± 6.2e-9 | 11.25 / 6 | 2.80e-8 ± 6.0e-9 | 3.50 (grid edge; ≥ 2.85, one-sided) | beam |

Source: `$TSZ/hole/compare/data_sums.csv` (`route = L1six`, `L1free`; `sum_outer`, `err_jk`, `chi2`, `dof`, `beta`,
`beta_lo`, `beta_hi`, `beta_interval`, `free_at_grid_edge`, `beam_flag`). The fixed β of `L1six` is 2.33 (LRG 1), 1.31
(LRG 2), 1.72 (LRG 3), 2.93 (LRG 4), 1.92 at T_d = 18.0 K (BGS). y is conditional on β in every row. `L1six` fits LRG 2
poorly (χ² 15.9/9 and 17.3/7) and LRG 4 poorly (17.0/9, 14.0/7, 13.9/6). "beam": the three-band maps are at 1.88′, where a central source leaks
0.095 past the 1.96′ hole instead of 0.040 (section 2.5).

**BGS three-band y is not usable.** `L1six` fails under the v2 filter and the 1.96′ hole (χ² 87.1 for 9 and 92.1 for 7
degrees of freedom): the BGS six-band dust spectrum does not describe the BGS trio. `L1free` puts β at the upper bound
of its grid (3.5, `free_at_grid_edge`) in every BGS row, and its v2-filter sum is at S/N 2.9. The BGS three-band rows
below are listed for completeness, not for interpretation.

### 4.3 τ from the kSZ

| Sample | v2 filter | hole 1.96′ | hole 2.59′ | jackknife / bootstrap error (v2 filter) |
|---|---|---|---|---|
| LRG 1 | 1.61e-4 ± 5.5e-5 (2.9σ) | 8.1e-5 ± 4.4e-5 | 4.7e-5 ± 3.5e-5 | 1.32 |
| LRG 2 | 4.7e-5 ± 4.3e-5 (1.1σ) | −3.9e-6 ± 3.3e-5 | −1.75e-5 ± 2.6e-5 | 1.27 |
| LRG 3 | 1.32e-4 ± 5.0e-5 (2.6σ) | 6.9e-5 ± 3.9e-5 | 4.7e-5 ± 3.0e-5 | 1.33 |
| LRG 4 | 1.01e-4 ± 7.4e-5 (1.4σ) | 5.4e-5 ± 5.9e-5 | 3.3e-5 ± 4.7e-5 | 1.28 |
| BGS | 1.02e-4 ± 2.6e-5 (3.9σ) | 6.5e-5 ± 2.0e-5 | 4.6e-5 ± 1.6e-5 | 1.19 |

Source: `$TSZ/hole/compare/data_tau.csv` (`selection = full`, `convention = catalogue_mean`; `tau_sum_outer`, `err_jk`,
`err_boot`, `snr_jk`). Errors are the patch jackknife; on the summed τ it is 1.25–1.35 times the bootstrap over the
three filters and four LRG bins, 1.17–1.19 for BGS (same file); per bin, LRG 1, 1.07–1.36 times the production bootstrap
(`$TSZ/hole/ksz/checks/check_production_20261124T003113.json`, `err_jk_over_production_boot`). LRG bin 2's τ is not to
be quoted (S49: its kSZ profile falls to zero beyond about 4′).

**BGS velocity zeroing.** The BGS τ uses the production convention (`catalogue_mean`: one mean velocity over all
catalogue rows, 28.8 km/s removed; `mean_vR_removed_km_s` in `$TSZ/hole/ksz/BGS/*/ksz_hole.npz`). The BGS production
catalogues are not zeroed per cap or redshift slice, which leaves a mean-velocity term in the stack
(`docs/tsz_followup_checks.md`, section 4). The full zeroing run (job 61910804; that document's section 4.2 still shows
the 400-resample preview) gives, for the v2 filter, the per-cap, Δz = 0.1 zeroing (`cap_dz0.1`) at 1.102 ± 0.028 of
the production kSZ sum and the zeroing over the stacked objects (`stacked`) at 0.9970 ± 0.0005
(`$TSZ/ksz_zeroing/BGS/summary.csv`, `ratio_outer6_vs_catalogue`, set `full`). The zeroing run covers the v2 filter
only: how the term changes under the hole filters, and so the BGS τ fraction kept, was not computed.

### 4.4 Fraction kept by each hole

| Sample | Route | hole 1.96′ | hole 2.59′ |
|---|---|---|---|
| LRG 1 | `nilc-fid` | 0.669 ± 0.019 | 0.390 ± 0.023 |
| LRG 1 | `nilc-cib_b1.6_T24.0` | 0.548 ± 0.024 | 0.299 ± 0.027 |
| LRG 1 | T090 | 0.588 ± 0.050 | 0.298 ± 0.071 |
| LRG 1 | T220 | 0.285 ± 0.054 | 0.169 ± 0.053 |
| LRG 1 | `L1six` | 0.598 ± 0.031 | 0.334 ± 0.047 |
| LRG 1 | τ (v2-filter S/N 2.9, flagged) | 0.502 ± 0.102 | 0.293 ± 0.120 |
| LRG 2 | `nilc-fid` | 0.635 ± 0.018 | 0.393 ± 0.024 |
| LRG 2 | `nilc-cib_b1.6_T24.0` | 0.521 ± 0.022 | 0.337 ± 0.026 |
| LRG 2 | T090 | 0.645 ± 0.032 | 0.413 ± 0.041 |
| LRG 2 | T220 | 0.322 ± 0.050 | 0.259 ± 0.042 |
| LRG 2 | `L1six` | 0.517 ± 0.037 | 0.353 ± 0.037 |
| LRG 3 | `nilc-fid` | 0.581 ± 0.031 | 0.314 ± 0.036 |
| LRG 3 | `nilc-cib_b1.6_T24.0` | 0.438 ± 0.037 | 0.240 ± 0.041 |
| LRG 3 | T090 | 0.556 ± 0.063 | 0.320 ± 0.079 |
| LRG 3 | T220 | 0.182 ± 0.094 | 0.130 ± 0.080 |
| LRG 3 | `L1six` | 0.461 ± 0.064 | 0.309 ± 0.067 |
| LRG 3 | τ (v2-filter S/N 2.6, flagged) | 0.522 ± 0.099 | 0.357 ± 0.102 |
| LRG 4 | `nilc-fid` | 0.623 ± 0.031 | 0.423 ± 0.043 |
| LRG 4 | `nilc-cib_b1.6_T24.0` | 0.507 ± 0.037 | 0.329 ± 0.044 |
| LRG 4 | T090 | 0.668 ± 0.046 | 0.453 ± 0.060 |
| LRG 4 | T220 | 0.089 ± 0.175 | 0.092 ± 0.133 |
| LRG 4 | `L1six` | 0.639 ± 0.049 | 0.466 ± 0.065 |
| BGS | `nilc-fid` | 1.296 ± 0.086 | 0.855 ± 0.064 |
| BGS | `nilc-cib_b1.6_T24.0` | 0.947 ± 0.050 | 0.650 ± 0.050 |
| BGS | T220 | 0.008 ± 0.075 | 0.057 ± 0.056 |
| BGS | `L1six` (fit fails, section 4.2) | 0.967 ± 0.093 | 1.013 ± 0.154 |
| BGS | τ (v2-filter S/N 3.9) | 0.643 ± 0.041 | 0.454 ± 0.050 |

Source: `$TSZ/hole/compare/retained_data.csv` (`selection = full`; `fraction`, `fraction_err_joint`). The direct
jackknife of the ratio (`fraction_err_jk_direct`) agrees with the linearised error to 1e-4 for every full-sample LRG
y-map row and to 1.4e-4 for BGS; ignoring the correlation between filters (`fraction_err_if_independent`) would inflate
the `nilc-fid` errors by 2.8–4.0 (1.96′) and 1.7–2.2 (2.59′) for the LRGs, 2.5 and 2.3 for BGS. The table
file flags (`low_snr_flag`) every LRG τ row and every T150 row: the v2-filter denominator has |S/N| < 3 there (T150 is
near the tSZ null), so those fractions are not meaningful; the LRG 1 and LRG 3 τ rows are shown for comparison with the
simulations in section 6, LRG 2 and LRG 4 τ (denominator S/N 1.1 and 1.4) are left out. For BGS the τ row is not
flagged (S/N 3.9), but T090 (v2-filter S/N −2.8; 1.51 ± 0.27 and 0.96 ± 0.16), T150 and `L1free` (S/N 2.9) are, and are
left out.

The ordering is the same in every LRG bin: the dust band keeps the least (0.09–0.32 under the 1.96′ hole), the
CIB-deprojected y less than the fiducial y (by 0.11–0.14), and T090 about as much as the fiducial y. **BGS keeps the
first two orderings but not the scale**: the dust band keeps nothing (0.008 ± 0.075), the CIB-deprojected y keeps 0.35
less than the fiducial y, and the fiducial y keeps more than all of the v2-filter sum (1.296 ± 0.086): the part removed
by the 1.96′ hole is negative, −1.21e-8 ± 0.20e-8 (5.9σ; `inner_v2_minus_hole`, `inner_err_joint`), against
+2.3e-9 ± 2.3e-9 on the CIB-deprojected map. τ keeps 0.643 ± 0.041, half of the fiducial y fraction.

### 4.5 The random-position term

The y and band sums above are data minus the `random-s1+s2` stack under the same filter. The random stack alone, summed
over the same six bins:

| Sample | Map | v2 filter | hole 1.96′ | hole 2.59′ |
|---|---|---|---|---|
| LRG 1 | `nilc-fid` | 6.3e-9 ± 3.8e-9 (0.04) | 3.0e-9 ± 2.8e-9 (0.03) | 1.1e-9 ± 2.2e-9 (0.02) |
| LRG 1 | `nilc-cib_b1.6_T24.0` | −1.9e-9 ± 3.7e-9 | −3.5e-9 ± 2.9e-9 | −4.3e-9 ± 2.4e-9 |
| LRG 1 | T220 [μK] | −0.186 ± 0.068 (−0.15) | −0.144 ± 0.051 (−0.40) | −0.120 ± 0.043 (−0.57) |
| LRG 2 | `nilc-fid` | 3.2e-9 ± 3.9e-9 | 8e-10 ± 2.9e-9 | −1.6e-9 ± 2.4e-9 |
| LRG 2 | T220 [μK] | −0.271 ± 0.059 (−0.23) | −0.161 ± 0.046 (−0.42) | −0.116 ± 0.037 (−0.38) |
| LRG 3 | `nilc-fid` | 3.6e-9 ± 4.2e-9 | 6e-10 ± 3.2e-9 | −6e-10 ± 2.4e-9 |
| LRG 3 | T220 [μK] | −0.236 ± 0.065 (−0.27) | −0.152 ± 0.049 (−0.95) | −0.113 ± 0.040 (−0.98) |
| LRG 4 | `nilc-fid` | 1.03e-8 ± 6.6e-9 | 3.6e-9 ± 5.1e-9 | −4e-10 ± 3.9e-9 |
| LRG 4 | T220 [μK] | −0.194 ± 0.087 | −0.087 ± 0.067 | −0.059 ± 0.054 |
| BGS | `nilc-fid` | 7.5e-9 ± 2.7e-9 (0.18) | 5.0e-9 ± 1.9e-9 (0.09) | 2.8e-9 ± 1.4e-9 (0.08) |
| BGS | `nilc-cib_b1.6_T24.0` | 6e-10 ± 2.7e-9 (0.02) | −1.15e-9 ± 1.9e-9 (−0.03) | −2.3e-9 ± 1.5e-9 (−0.08) |
| BGS | T220 [μK] | −0.088 ± 0.049 (−0.13) | −0.076 ± 0.038 (−14.5) | −0.072 ± 0.032 (−1.9) |

Sources: `$TSZ/stacks/more_randoms_{LRG_z1..z4,BGS}_DSigma_lensing/DESIY3_{LRG_z1..z4,BGS}_random-s1+s2_none.npz` (v2 filter) and
`$TSZ/stacks/hole_{LRG_z1..z4,BGS}_DSigma_lensing_hole{1.96,2.59}/DESIY3_{LRG_z1..z4,BGS}_random-s1+s2_none.npz` (`profile`, the
six outer bins summed by this write-up, error from the `cov_jk` block; the same summation reproduces the data-minus-random
sums of section 4.1 exactly, for BGS as well). In brackets: random over data minus random. In LRG bins 1–4, on the y maps the random term is within 2.2σ
of zero (the largest, −2.2σ, on `nilc-cib_b1.6_T24.0` under the 2.59′ hole, LRG 2; rows not shown are in the same
files) and at most 8% of the signal (LRG 4, v2 filter, `nilc-fid`). At 220 GHz it is negative in every case (1.1–4.6σ;
the known random-position offset at f220, "Open issues" of `docs/STATUS.md`) and the hole does not remove it: from the
v2 filter to the 1.96′ hole it falls by a factor 1.3–2.2 while the data fall by 3.1–11, so under the holes the random
term is 0.4–1.4 times the 220 GHz data-minus-random signal and the T220 retained fractions depend on it.

**BGS.** On `nilc-fid` the random term is positive at 2.0–2.8σ and is 0.18 of the v2-filter data-minus-random sum
(0.08–0.09 under the holes), so the BGS v2-filter y, and with it the BGS `nilc-fid` fractions of section 4.4, depend on
the random subtraction at that level; on the CIB-deprojected map it is within 1.6σ of zero. At 220 GHz it is negative
under every filter (1.8–2.3σ) and changes little with the hole (−0.088 to −0.076 μK), while the galaxy-position stack
falls to about the same value: under the 1.96′ hole the data alone are about −0.07 μK (0.005 data minus random, −0.076
random), so the BGS T220 fraction kept (0.008 ± 0.075) is the difference of two nearly equal negative numbers and is set
by the random term.

### 4.6 The NVSS radio-clean selection inside the hole stacks

The hole stack configs carry `radio-clean_nvss_r1.0` (no NVSS source within 1′; data minus random under the same cut,
S21). It keeps 403,238 of 436,690 LRG 1 objects (92.3%), 626,555 of 671,923 (LRG 2), 502,235 of 535,470 (LRG 3),
204,618 of 218,030 (LRG 4) and 1,534,591 of 1,633,126 BGS objects (94.0%) (stack logs of section 2.1).

| Sample | Filter | y `nilc-fid`, radio-clean | radio-clean − full | T090 change [μK] | kept by the hole (radio-clean) |
|---|---|---|---|---|---|
| LRG 1 | v2 filter | 1.387e-7 ± 1.05e-8 | −6.1e-9 ± 3.1e-9 (−1.9σ) | +0.020 ± 0.024 | – |
| LRG 1 | hole 1.96′ | 8.43e-8 ± 8.0e-9 | −1.26e-8 ± 2.4e-9 (−5.3σ) | +0.053 ± 0.019 | 0.608 ± 0.022 |
| LRG 1 | hole 2.59′ | 4.78e-8 ± 5.9e-9 | −8.6e-9 ± 1.8e-9 (−4.7σ) | +0.023 ± 0.015 | 0.345 ± 0.026 |
| LRG 2 | v2 filter | 1.308e-7 ± 9.7e-9 | +3e-10 ± 2.4e-9 | −0.014 ± 0.020 | – |
| LRG 2 | hole 1.96′ | 7.78e-8 ± 7.2e-9 | −5.0e-9 ± 1.8e-9 (−2.8σ) | +0.016 ± 0.016 | 0.595 ± 0.019 |
| LRG 3 | v2 filter | 1.100e-7 ± 9.5e-9 | +3.5e-9 ± 2.7e-9 | −0.005 ± 0.022 | – |
| LRG 3 | hole 1.96′ | 5.85e-8 ± 7.5e-9 | −3.4e-9 ± 2.0e-9 (−1.7σ) | +0.025 ± 0.017 | 0.531 ± 0.033 |
| LRG 4 | v2 filter | 1.240e-7 ± 1.66e-8 | +7e-10 ± 3.8e-9 | +0.001 ± 0.030 | – |
| LRG 4 | hole 1.96′ | 7.28e-8 ± 1.19e-8 | −4.1e-9 ± 2.8e-9 (−1.5σ) | +0.035 ± 0.024 | 0.587 ± 0.033 |
| BGS | v2 filter | 4.272e-8 ± 5.57e-9 | +1.9e-9 ± 1.4e-9 (+1.4σ) | −0.024 ± 0.011 | – |
| BGS | hole 1.96′ | 4.68e-8 ± 4.4e-9 | −6.1e-9 ± 1.0e-9 (−6.1σ) | +0.018 ± 0.008 | 1.095 ± 0.055 |
| BGS | hole 2.59′ | 3.06e-8 ± 3.3e-9 | −4.3e-9 ± 0.8e-9 (−5.4σ) | +0.006 ± 0.006 | 0.716 ± 0.048 |

Sources: `$TSZ/hole/compare/data_sums.csv` and `retained_data.csv` (`selection = radio-clean_nvss_r1.0`); the
differences from `$TSZ/stacks/{more_randoms_*_DSigma_lensing,hole_*_DSigma_lensing_hole*}/DESIY3_*_data-minus-random-s1+s2_radio-clean_nvss_r1.0-minus-all_none.npz`
(six outer bins summed by this write-up, jackknife of the difference). The cut *lowers* the hole-filter y (5.3σ in
LRG 1), while it leaves the v2-filter y nearly unchanged. Removing a central radio source (negative in y) would raise y,
and its effect past the hole is limited by the leak of section 2.5; the drop says the removed objects carry more y
outside 1.96′ than the average object. **Provisional reading:** radio-loud LRGs sit in more massive haloes; under the v2
filter their extra tSZ and their central radio deficit roughly cancel, under the hole only the extra tSZ remains. Not
tested. BGS shows the same, more strongly: the cut removes 6.0% of the objects, raises the v2-filter y slightly
(+1.4σ) and lowers the 1.96′-hole y by 6.1σ (12% of it; −6.0e-9 ± 1.0e-9 on the CIB-deprojected map), so the BGS
fraction kept on `nilc-fid` falls from 1.296 ± 0.086 to 1.095 ± 0.055 (0.771 ± 0.038 on the CIB-deprojected map,
against 0.947 ± 0.050 for the full sample). The simulations have no radio-clean group (`$TSZ/hole/compare/missing.md`), so there is no data-over-simulation
number for this selection, and the kSZ was not stacked for it.

---

## 5. Simulations under the same filters

SimulationStacker branch `tsz`: `2a7b8f8` (the filter in `src/filters.py` and `src/stacker.py`: weights copied from
`8947ed4`, the hole at a bin edge on the direct and stamp paths, NaN in the bins inside the hole) and `5b73916` (the HOD
variants and the per-halo restack of y, τ and ΔΣ with the three filters). The y and τ maps are smoothed with a 1.6′
Gaussian and filtered on 0.25′ stamps, as the data; ΔΣ (the lensing) keeps the v2 filter (U38). Summaries:
`$TSZ/sims/hole/summary/summary_{LRG_z1,LRG_z2,LRG_z34}*` (LRG bins 3 and 4 share the target `LRG_z34`) and
`summary_BGS*` (job 61912112, SimulationStacker `34e8d8f`; FLAMINGO snapshot 71 at z = 0.3 (`z_used` in
`$TSZ/sims/hole/per_halo/BGS/FLAMINGO_L1_m9_71.json`), TNG300-1 snapshot 80). The BGS FLAMINGO variants stack 600,000
haloes each, the `paper` variant 315,821; in TNG300-1 the `paper` variant has 8,615 haloes and the others
26,833–551,368 (`summary_BGS.md`, column `n`). BGS has no HOD variants.

### 5.1 Sample variants and their lensing status

| Variant | What | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|---|
| `paper` | the kSZ paper's density, not refitted | not calibrated | not calibrated | not calibrated | not calibrated | not calibrated |
| `lensfit` | stellar-mass abundance matching at the density fitted to lensing v2.1 | consistent | calibrated, fails the satellites and cap families (lensing-only: no) | lensing-only yes | not calibrated | calibrated (PTE 0.14; 0.16–0.20 for fgas−8σ and Jet), fails the cap, cap-M500c and mask families: excluded (all three FLAMINGO runs) |
| `mask_lensfit` | the same with the data's cluster mask | consistent | lensing-only no | lensing-only yes | not calibrated | calibrated, fails the mask families: excluded |
| `scatter0.2` | 0.2 dex scatter | consistent | lensing-only yes | lensing-only yes (L1_m9) | not calibrated | lensing-only yes; τ just outside the data's 1σ (0.821 ± 0.178), so not S61-consistent on L1_m9; consistent on fgas−8σ and Jet |
| `centrals` / `mask_centrals` | centrals only | excluded by the lensing | lensing-only yes | not calibrated (L1_m9) | not calibrated | `centrals` consistent (L1_m9, Jet; fgas−8σ fails τ); `mask_centrals` excluded (mask family) |
| `cap2e14` / `mask_cap2e14` | host FoF mass capped at 2e14 M☉/h | consistent | lensing-only yes | lensing-only yes | not calibrated | `cap2e14` excluded (cap family; consistent on Jet); `mask_cap2e14` consistent (L1_m9, Jet; fgas−8σ fails τ) |
| `cap1e14` | capped at 1e14 M☉/h | excluded by the lensing | lensing-only yes | not calibrated (L1_m9) | not calibrated | consistent (L1_m9, Jet; fgas−8σ fails τ) |
| `hod`, `hod_wp`, `hod_nocap`, `hod_uniformsat` | Yuan et al. 2024 HOD as published (S69–S71) | lensing χ² 102–235 | lensing χ² 6.5–11.6 | lensing χ² 3.5–3.7 | lensing χ² 19.9–20.1 | not run |
| `hod_fit`, `hod_fit_nocap` | the HOD with one host-mass offset fitted to lensing v2.1 | calibrated, PTE 0.46 | calibrated, PTE 0.32–0.39 | calibrated, PTE 0.61–0.62 | not calibrated, PTE 0.002 | not run |

Sources: S61 flags from `$TSZ/hole/compare/headline_variants.csv` (`calibrated`, `lensing_consistent`), which reads
`$TSZ/mass_tail/summary/rows.csv`; the lensing-only lists from `$TSZ/mass_tail/summary/headline_range.csv`
(`lensing_only_variants`, map `nilc-fid`, fit `lensfit`; FLAMINGO L1_m9 unless stated; for LRG 3 the fgas−8σ and Jet
runs drop `scatter0.2`); HOD rows from `$TSZ/sims/hole/summary/summary_{LRG_z1,LRG_z2,LRG_z34}_hod_check.csv`
(`chi2_lensing` over the three FLAMINGO runs, `calibrated`). `hod_wp` exists for LRG bins 1–2, `hod_sigma_arxiv` for 3–4
(S69). Every LRG 4 variant fails the lensing fit (PTE about 0.002; `rows.csv`, `pte`): **LRG 4 is not lensing-calibrated**.
BGS cells: `rows.csv` (`sample = BGS`, map `nilc-fid`, fit `lensfit`; `calibrated`, `within_dchi2_1`, `tau_ratio`,
`tau_err`, `tau_within`, `consistent`, `pte`) and `headline_range.csv`. For BGS the `lensfit` sample itself is not
lensing-consistent, unlike LRG 1. In TNG300-1 the BGS `lensfit`, `mask_lensfit` and `scatter0.2` samples are not
calibrated (χ² 43–47 for 5 degrees of freedom), and no TNG300-1 variant is consistent (every one fails τ).

### 5.2 HOD mass offsets fitted to the lensing

| Sample | `hod_fit` offset [dex] (capped at 5e14 M☉/h) | `hod_fit_nocap` [dex] | χ² / dof | calibrated |
|---|---|---|---|---|
| LRG 1 | −0.392 (L1_m9), −0.357 (fgas−8σ), −0.357 (Jet), −0.366 (TNG300-1) | −0.387 to −0.449 | 4.6–5.3 / 5 | yes |
| LRG 2 | −0.087, −0.067, −0.065, −0.076 | −0.086 to −0.115 | 4.4–5.9 / 5 | yes |
| LRG 3 | +0.018, +0.024, +0.033, +0.059 | +0.016 to +0.059 | 3.5–3.6 / 5 | yes |
| LRG 4 | +0.256, +0.219, +0.242, +0.332 | +0.219 to +0.332 | 19.1–19.3 / 5 | no (PTE 0.0017–0.0019) |

Source: `$TSZ/sims/hole/hod_fit/LRG_z{1..4}/{sim}.json` (`fits.hod_fit.delta_best`, `chi2_actual`, `pte`, `calibrated`;
68% intervals ±0.04–0.05 dex for LRG 1, ±0.05–0.06 for LRG 2, ±0.06–0.13 for LRG 3). The published HOD over-predicts the
LRG 1 lensing (χ² 102–235); the fit lowers the host mass by about 0.39 dex in the HOD's mass parameters, which raises the
number density from 5.3e-4 to 1.5e-3 (h/Mpc)³ and the satellite fraction from 0.11 to 0.15 (L1_m9;
`summary_LRG_z1_hod_check.csv`, `density`, `satellite_fraction`). The published HOD needs no offset for LRG 3. There is
no HOD fit for BGS (the HOD parameters are for LRGs).

### 5.3 Fraction of y kept by the hole, per variant

| Variant (FLAMINGO L1_m9) | LRG 1: 1.96′ / 2.59′ | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| `paper` | 0.414 / 0.230 | 0.350 / 0.183 | 0.323 / 0.173 | 0.323 / 0.173 | 0.520 / 0.327 |
| `lensfit` | 0.467 / 0.275 | 0.373 / 0.204 | 0.321 / 0.171 | 0.338 / 0.185 | 0.589 / 0.393 |
| `mask_lensfit` | 0.459 / 0.268 | 0.368 / 0.200 | 0.317 / 0.170 | 0.338 / 0.184 | 0.586 / 0.389 |
| `scatter0.2` | 0.461 / 0.270 | 0.361 / 0.193 | 0.310 / 0.162 | 0.331 / 0.178 | 0.591 / 0.395 |
| `centrals` | 0.354 / 0.181 | 0.304 / 0.155 | 0.273 / 0.145 | 0.286 / 0.156 | 0.440 / 0.251 |
| `mask_centrals` | 0.349 / 0.178 | 0.298 / 0.150 | 0.279 / 0.150 | 0.288 / 0.158 | 0.433 / 0.242 |
| `cap2e14` | 0.423 / 0.237 | 0.350 / 0.188 | 0.302 / 0.160 | 0.327 / 0.181 | 0.552 / 0.353 |
| `cap1e14` | 0.382 / 0.203 | 0.326 / 0.172 | 0.280 / 0.150 | 0.318 / 0.180 | 0.510 / 0.313 |
| `hod` | 0.409 / 0.225 | 0.358 / 0.190 | 0.294 / 0.153 | 0.330 / 0.182 | – |
| `hod_fit` | 0.453 / 0.262 | 0.365 / 0.194 | 0.290 / 0.150 | 0.300 / 0.158 | – |
| `hod_fit_nocap` | 0.475 / 0.283 | 0.382 / 0.207 | 0.293 / 0.151 | 0.302 / 0.159 | – |
| **data, `nilc-fid`** | **0.669 / 0.390** | **0.635 / 0.393** | **0.581 / 0.314** | **0.623 / 0.423** | **1.296 / 0.855** |

Source: `$TSZ/hole/compare/retained_data_vs_sims.csv` (`sim_fraction`, route `y:nilc-fid`, full sample; the simulated
fraction does not depend on the data map), which recomputes `y_sum_ratio_to_v2` of the simulation summaries from the
shared bootstrap at any S/N. Bootstrap errors 0.0015–0.005 (LRG 1), 0.0014–0.0053 (BGS, L1_m9). The `paper` variant is
one simulated sample shared by LRG bins 3 and 4 (identical simulated fractions). The BGS simulated samples keep more y
than the LRG ones (0.43–0.59 against 0.27–0.48 under the 1.96′ hole, L1_m9).

Range over **all** variants per simulation, 1.96′ hole (same file):

| Simulation | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| FLAMINGO L1_m9 | 0.349–0.475 | 0.298–0.382 | 0.273–0.323 | 0.286–0.347 | 0.433–0.591 |
| FLAMINGO fgas−8σ | 0.430–0.524 | 0.385–0.438 | 0.367–0.395 | 0.367–0.426 | 0.500–0.628 |
| FLAMINGO Jet fgas−4σ | 0.390–0.507 | 0.347–0.425 | 0.339–0.380 | 0.339–0.409 | 0.457–0.610 |
| TNG300-1 | 0.278–0.458 | 0.202–0.351 | 0.260–0.332 | 0.268–0.355 | 0.387–0.599 |
| data, `nilc-fid` | 0.669 ± 0.019 | 0.635 ± 0.018 | 0.581 ± 0.031 | 0.623 ± 0.031 | 1.296 ± 0.086 |
| data, `nilc-cib_b1.6_T24.0` | 0.548 ± 0.024 | 0.521 ± 0.022 | 0.438 ± 0.037 | 0.507 ± 0.037 | 0.947 ± 0.050 |

The data exceed every simulated variant on `nilc-fid` by 7.5–17.7σ (column `diff_sigma`, LRG bins 1–2; 6.0–10.6σ for
LRG 3–4; 7.8–10.4σ for BGS). On the CIB-deprojected map the gap narrows for the LRGs: the smallest are 1.0σ (LRG 1) and
1.2σ (LRG 3), both for fgas−8σ variants. **For BGS it does not**: the smallest is 6.4σ (fgas−8σ `scatter0.2`).
Under the 2.59′ hole the same holds (LRG 1: data 0.390 ± 0.023 against 0.112–0.327 over all simulations; BGS: data
0.855 ± 0.064 against 0.200–0.435).

**τ**: the simulated τ retained fraction is 0.471–0.518 (LRG 1, L1_m9, all variants), 0.537–0.569 (fgas−8σ) and
0.395–0.453 (TNG300-1) under the 1.96′ hole; the data's 0.502 ± 0.102 is within 1.1σ of every variant of every
simulation (`diff_sigma` −0.7 to +1.1). LRG 3: data 0.522 ± 0.099 against 0.359–0.495 (0.3–1.6σ). BGS: data
0.643 ± 0.041 against 0.537–0.607 (L1_m9), 0.557–0.625 (fgas−8σ), 0.524–0.604 (Jet) and 0.473–0.598 (TNG300-1): the
data keep more τ than every variant, by 0.4σ (fgas−8σ `lensfit` and `scatter0.2`) to 4.2σ (TNG300-1 `mask_centrals`),
and by 0.9–2.6σ against L1_m9. In the simulations the BGS y and τ fractions are close (L1_m9 `lensfit`: 0.589 and 0.606);
in the BGS data the fiducial y keeps twice the τ fraction. Same file, route `tau`.

---

## 6. Data over simulation

### 6.1 FLAMINGO L1_m9, `lensfit` (the lensing-calibrated abundance-matched sample)

| Sample | Route | v2 filter | hole 1.96′ | hole 2.59′ | hole 1.96′ − v2 filter | inner part, 1.96′ | inner part, 2.59′ |
|---|---|---|---|---|---|---|---|
| LRG 1 | `nilc-fid` | 0.377 ± 0.027 | 0.541 ± 0.044 | 0.534 ± 0.056 | +0.164 ± 0.021 | 0.234 ± 0.020 | 0.318 ± 0.023 |
| LRG 1 | `nilc-cib_b1.6_T24.0` | 0.405 ± 0.028 | 0.475 ± 0.047 | 0.441 ± 0.061 | +0.070 ± 0.023 | 0.344 ± 0.021 | 0.392 ± 0.024 |
| LRG 1 | `L1six` (beam) | 0.366 ± 0.049 | 0.469 ± 0.081 | 0.444 ± 0.113 | +0.103 ± 0.035 | 0.276 ± 0.028 | 0.336 ± 0.034 |
| LRG 1 | τ | 0.841 ± 0.289 | 0.815 ± 0.439 | 0.756 ± 0.557 | −0.026 ± 0.157 | 0.869 ± 0.144 | 0.883 ± 0.174 |
| LRG 2 | `nilc-fid` | 0.361 ± 0.025 | 0.614 ± 0.051 | 0.697 ± 0.075 | +0.253 ± 0.029 | 0.211 ± 0.016 | 0.275 ± 0.019 |
| LRG 2 | `nilc-cib_b1.6_T24.0` | 0.387 ± 0.026 | 0.539 ± 0.051 | 0.640 ± 0.076 | +0.152 ± 0.029 | 0.296 ± 0.018 | 0.322 ± 0.020 |
| LRG 2 | `L1six` (beam) | 0.378 ± 0.042 | 0.523 ± 0.086 | 0.655 ± 0.124 | +0.145 ± 0.049 | 0.291 ± 0.026 | 0.307 ± 0.029 |
| LRG 3 | `nilc-fid` | 0.298 ± 0.027 | 0.539 ± 0.066 | 0.546 ± 0.097 | +0.241 ± 0.043 | 0.184 ± 0.017 | 0.246 ± 0.021 |
| LRG 3 | `nilc-cib_b1.6_T24.0` | 0.320 ± 0.027 | 0.437 ± 0.066 | 0.450 ± 0.103 | +0.116 ± 0.044 | 0.265 ± 0.018 | 0.293 ± 0.022 |
| LRG 3 | `L1six` (beam) | 0.299 ± 0.048 | 0.429 ± 0.122 | 0.540 ± 0.191 | +0.130 ± 0.077 | 0.237 ± 0.024 | 0.249 ± 0.028 |
| LRG 3 | τ | 0.552 ± 0.211 | 0.688 ± 0.385 | 0.782 ± 0.506 | +0.136 ± 0.179 | 0.454 ± 0.095 | 0.474 ± 0.120 |
| LRG 4 (not calibrated) | `nilc-fid` | 0.429 ± 0.057 | 0.790 ± 0.119 | 0.982 ± 0.177 | +0.361 ± 0.068 | 0.244 ± 0.035 | 0.304 ± 0.043 |
| LRG 4 (not calibrated) | `nilc-cib_b1.6_T24.0` | 0.475 ± 0.057 | 0.712 ± 0.123 | 0.846 ± 0.188 | +0.237 ± 0.072 | 0.354 ± 0.036 | 0.391 ± 0.041 |
| LRG 4 (not calibrated) | `L1six` (beam) | 0.411 ± 0.094 | 0.776 ± 0.216 | 1.035 ± 0.328 | +0.365 ± 0.126 | 0.224 ± 0.043 | 0.269 ± 0.056 |
| BGS (calibrated, not lensing-consistent) | `nilc-fid` | 0.140 ± 0.020 | 0.309 ± 0.027 | 0.306 ± 0.031 | +0.168 ± 0.010 | −0.101 ± 0.017 | 0.034 ± 0.019 |
| BGS (calibrated, not lensing-consistent) | `nilc-cib_b1.6_T24.0` | 0.147 ± 0.021 | 0.236 ± 0.027 | 0.243 ± 0.031 | +0.089 ± 0.011 | 0.019 ± 0.020 | 0.084 ± 0.020 |
| BGS (calibrated, not lensing-consistent) | `L1six` (beam; fit fails) | 0.106 ± 0.033 | 0.173 ± 0.044 | 0.273 ± 0.054 | +0.068 ± 0.015 | 0.009 ± 0.026 | −0.002 ± 0.026 |
| BGS (calibrated, not lensing-consistent) | τ | 0.822 ± 0.212 | 0.874 ± 0.267 | 0.895 ± 0.309 | +0.051 ± 0.066 | 0.744 ± 0.146 | 0.770 ± 0.156 |

Source: `$TSZ/hole/compare/headline.csv` (`selection = full`, `sim = FLAMINGO_L1_m9_{67,62,57,71}`, `variant = lensfit`,
τ with `convention = catalogue_mean`; columns `ratio_*`, `err_*`, `diff_hole1.96_minus_v2`, `diff_hole1.96_err`,
`inner_hole*_ratio`, `inner_hole*_err`). LRG 2 τ is omitted (S49; the table has 0.219 ± 0.197 for the v2 filter and
negative values under both holes); LRG 4 τ is 0.49 ± 0.36 to 0.61 ± 0.86. "beam": the `L1six` hole rows compare a 1.88′
data beam with 1.6′ simulations. The BGS τ ratios carry the production velocity zeroing (section 4.3).

Per bin (LRG 1, `nilc-fid`, `lensfit`), data over simulation rises with radius under the v2 filter, 0.298 ± 0.025 at
R0 = 2.875′ to 0.431 ± 0.048 at 6′, and is flat under the 1.96′ hole, 0.559 ± 0.051 to 0.531 ± 0.074; under the 2.59′
hole 0.577 ± 0.073 to 0.525 ± 0.095 (`$TSZ/hole/compare/ratio_bins.csv`). BGS shows the same shape more strongly: under
the v2 filter −0.019 ± 0.021 at R0 = 2.875′ rising to 0.210 ± 0.026 at 6′, under the 1.96′ hole flat at 0.29–0.35
(0.306 ± 0.039 to 0.290 ± 0.032), under the 2.59′ hole 0.28–0.37 (same file, `FLAMINGO_L1_m9_71`). The table holds
the six outer bins only; data over simulation in the bins R0 < 1.96′ alone is not tabulated.

**BGS in words.** Against L1_m9 `lensfit` the 1.96′ hole doubles data over simulation on the fiducial map (0.140 →
0.309) and raises it by 0.09 on the CIB-deprojected map (0.147 → 0.236); both holes give the same value. The part
removed by the hole is *negative* relative to the simulation on the fiducial map (−0.101 ± 0.017), about zero on the
CIB-deprojected map (0.019 ± 0.020) and 0.74 ± 0.15 in τ. τ is at 0.82–0.90 of the simulation under all three filters.
Even under the hole the fiducial-map y is at 0.31 of `lensfit`, but for BGS `lensfit` is excluded by the lensing
families (section 5.1), so the next table matters more.

### 6.2 Over the sample variants, hole 1.96′ (and the v2 filter for scale)

| Sample | Simulation | Variants | v2 filter, `nilc-fid` | hole 1.96′, `nilc-fid` | hole 2.59′, `nilc-fid` | hole 1.96′, `nilc-cib` |
|---|---|---|---|---|---|---|
| LRG 1 | L1_m9 | S61-consistent: `lensfit`, `mask_lensfit`, `cap2e14`, `mask_cap2e14`, `scatter0.2` | 0.37–0.52 | 0.54–0.83 | 0.53–0.87 | 0.47–0.73 |
| LRG 1 | fgas−8σ | same five | 0.43–0.64 | 0.57–0.89 | 0.53–0.86 | 0.50–0.78 |
| LRG 1 | Jet fgas−4σ | same five | 0.43–0.63 | 0.60–0.95 | 0.58–0.95 | 0.53–0.83 |
| LRG 1 | L1_m9 | `hod_fit`, `hod_fit_nocap` | 0.32–0.36 | 0.44–0.53 | 0.43–0.53 | 0.39–0.47 |
| LRG 1 | L1_m9 | excluded by the lensing: `centrals`, `mask_centrals`, `cap1e14` | 0.56–0.70 | 1.06–1.23 | 1.21–1.35 | 0.93–1.08 |
| LRG 2 | L1_m9 | lensing-only: `centrals`, `mask_centrals`, `cap2e14`, `mask_cap2e14`, `cap1e14`, `scatter0.2` | 0.35–0.55 | 0.62–1.08 | 0.71–1.26 | 0.54–0.94 |
| LRG 2 | fgas−8σ, Jet | same six | 0.38–0.64 | 0.57–1.08 | 0.61–1.16 | 0.50–0.95 |
| LRG 2 | L1_m9 | `hod_fit`, `hod_fit_nocap` | 0.31–0.35 | 0.52–0.60 | 0.59–0.70 | 0.46–0.53 |
| LRG 3 | L1_m9 | lensing-only: `lensfit`, `mask_lensfit`, `cap2e14`, `mask_cap2e14`, `scatter0.2` | 0.28–0.35 | 0.53–0.66 | 0.55–0.68 | 0.43–0.54 |
| LRG 3 | fgas−8σ, Jet | lensing-only, four (no `scatter0.2`) | 0.31–0.37 | 0.46–0.61 | 0.44–0.57 | 0.38–0.49 |
| LRG 3 | L1_m9 | `hod_fit`, `hod_fit_nocap` | 0.31 | 0.62–0.63 | 0.65–0.66 | 0.50–0.51 |
| LRG 4 | L1_m9 | none calibrated; `lensfit` … `cap1e14`, `hod_fit` | 0.41–0.60 | 0.77–1.18 | 0.98–1.47 | 0.70–1.06 |
| BGS | L1_m9 | S61-consistent: `centrals`, `mask_cap2e14`, `cap1e14` | 0.22–0.35 | 0.52–0.89 | 0.54–1.02 | 0.40–0.68 |
| BGS | fgas−8σ | S61-consistent: `scatter0.2` | 0.18 | 0.37 | 0.36 | 0.29 |
| BGS | Jet fgas−4σ | S61-consistent: `centrals`, `cap2e14`, `mask_cap2e14`, `cap1e14`, `scatter0.2` | 0.18–0.48 | 0.37–1.16 | 0.36–1.20 | 0.29–0.89 |
| BGS | L1_m9 | calibrated but excluded: `lensfit`, `mask_lensfit`, `mask_centrals`, `cap2e14` (lensing families), `scatter0.2` (τ) | 0.14–0.31 | 0.31–0.93 | 0.30–1.10 | 0.23–0.71 |

Sources: `$TSZ/hole/compare/headline_variants.csv` (data-over-simulation columns `y:nilc-fid v2`, `y:nilc-fid hole1.96`,
`y:nilc-fid hole2.59`, `y:nilc-cib_b1.6_T24.0 hole1.96`; `lensing_consistent`), lensing-only lists from
`$TSZ/mass_tail/summary/headline_range.csv`; ranges taken by this write-up over the listed variants. Errors per row are
0.04–0.07 (LRG 1, hole 1.96′) to 0.18 (LRG 4), 0.03–0.11 for BGS; see the source file.

**For BGS the lensing does not separate the high from the low ratios.** Over the S61-consistent variants of the three
FLAMINGO runs the 1.96′-hole value on `nilc-fid` spans 0.37 (fgas−8σ `scatter0.2`, that run's only consistent variant)
to 1.16 (Jet `cap1e14`); the excluded L1_m9 variants span 0.31–0.93, and `centrals` (consistent) and `mask_centrals`
(excluded by the mask family) give 0.88 and 0.93. Over all variants of the three runs, the centrals-only and
1e14-capped samples reach 0.88–1.24, the 2e14-capped ones 0.51–0.68, and `lensfit`, `mask_lensfit` and `scatter0.2`
stay at 0.31–0.40.

The statement "the variants the lensing excludes reach ≥ 1 under the hole" holds for LRG 1 only. In LRG 2 the lensing
alone does not exclude `centrals` (0.98 ± 0.09 under the 1.96′ hole, L1_m9) or `cap1e14` (1.08 ± 0.09), while it does
exclude `lensfit` itself (`within_dchi2_1`: satellites and cap families false, `rows.csv`); no LRG 2 variant passes the
τ criterion.

Figures: `$TSZ/hole/compare/figures/hole_compare_{profiles,ratio,retained,variants}_{LRG_z1,LRG_z2,LRG_z3,LRG_z4,BGS}.png`
(rewritten 2026-11-24 04:41–04:42; copies in the main checkout's `desi/figures/2026-11/11-24/`, the LRG set of
2026-11-23 also in `11-23/`).

---

## 7. What the hole test can and cannot show

**What it can show.** A source confined to the galaxy's position — a point source or anything inside about 1′, after the
1.6′ beam — enters the outer-bin sums at 3–4% of its v2-filter weight under the 1.96′ hole and 0.2–0.3% under the 2.59′
hole (section 2.5). If the deficit relative to the simulations were such a source in the y map, the hole would remove it
and data over simulation would rise to the value set by the gas alone, the same under both holes.

**What it cannot show.**

- *Extended dust beyond the hole.* CIB from satellites and neighbours, a correlated two-halo CIB term and dust in the
  galaxy's outskirts have support at r > r_h and enter through w_h. The 220 GHz signal under the 1.96′ hole is still
  0.16–0.38 μK in LRG bins 1–3 (section 4.2), not zero; part of it is the random-position term (section 4.5). In BGS
  it is 0.005 ± 0.049 μK, so extended dust beyond 1.96′ is not detected there at 220 GHz.
- *The beam.* The leak past the hole is beam dependent (0.040 at 1.6′, 0.095 at 1.88′, 0.139 at 2.07′ for the 1.96′
  hole at R0 = 2.875′), and the stamp interpolation adds to it (0.0399 through the stamp against 0.0281 for the beam
  alone). The three-band hole rows compare a 1.88′ data beam with 1.6′ simulations.
- *Which mock sample.* Under the 1.96′ hole, LRG 1 data over simulation spans 0.54–0.95 over the lensing-consistent
  variants of three FLAMINGO runs and 0.44–0.58 for the fitted HOD; for LRG 2 the lensing-only set spans 0.57–1.08. The
  hole raises every variant's ratio but does not narrow the spread, which comes from the host-mass tail (caps, satellites).
- *LRG 4 is not lensing-calibrated* (PTE about 0.002 for every variant, the HOD included); its 0.79 → 0.98 is not a
  calibrated comparison.
- *The lensing keeps the v2 filter* (U38): the mock samples are calibrated on ΔΣ in the v2 filter's bins, not on the
  hole kernel Q.
- *The data keep more y outside the hole than any simulated variant* (LRG: 0.58–0.67 against 0.20–0.52 on the
  fiducial map; BGS: 1.30 against 0.39–0.63; a BGS value above 1 is not a profile ratio, see the BGS item below).
  This can be read in either direction: (a) the data's y inside about 2′ is suppressed relative to the simulations — by
  a negative foreground residual at the galaxy (CIB/dust, radio) or by a real core pressure deficit — so the hole
  removes less than it removes in the simulations; or (b) the data's y profile is broader than the simulated one —
  miscentring of the galaxies on their haloes, a broader gas distribution (stronger feedback: the fgas−8σ and Jet runs
  keep more, 0.39–0.52 for LRG 1), or an extended contribution beyond the hole (two-halo y, massive neighbours) that
  the simulated samples under-represent. The retained fraction alone does not separate (a) from (b).
- The kSZ τ separates them only partly: it is velocity weighted, so a foreground uncorrelated with the velocities drops
  out, but its LRG v2-filter sums are at 1.1–2.9σ and its LRG retained fractions are flagged as not meaningful by the
  table. The BGS τ is at 3.9σ and its fraction is not flagged, but it carries the production velocity zeroing, whose
  effect on the hole filters was not computed (section 4.3).
- *BGS: a fraction above 1 is not a profile.* A hole filter can keep more than the v2 filter only if the v2 filter's
  outer bins carry a negative contribution from inside the hole; the BGS fiducial-map value (1.296 ± 0.086) measures
  that contribution together with the tSZ, not the tSZ profile alone. It also depends on the random subtraction, which
  is 0.18 of the BGS v2-filter sum on `nilc-fid` (section 4.5), and on the NVSS-loud objects (1.095 ± 0.055 without
  them, section 4.6).
- *BGS: the mock sample matters more than the filter.* Over the lensing-consistent BGS variants the 1.96′-hole data
  over simulation spans 0.37–1.16, and the lensing excludes `lensfit` itself (section 6.2); the three-band y is not
  usable for BGS (section 4.2), so the dust check rests on the 220 GHz band and the CIB-deprojected map.

**Provisional reading (the session's).**

1. Part of the deficit is central and affects y but not τ. For LRG 1 the part of the outer-bin signal that comes from
   inside the 1.96′ hole is at 0.23 ± 0.02 of the simulations in y (`nilc-fid`; 0.34 ± 0.02 on the CIB-deprojected map)
   but 0.87 ± 0.14 in τ (section 6.1, `lensfit`), and the τ retained fraction matches the simulations while the y one
   does not. Miscentring or a broader gas profile would change y and τ alike; a foreground at the galaxy, or a lower
   central pressure at the same gas density, would change y only. This favours (a) for the central part, with the
   caveat that τ's significance is low (the inner-part τ is 6σ, the full τ 2.9σ).
2. The central part does not explain the whole deficit. Outside the hole LRG 1 is at 0.54 ± 0.04 of `lensfit`
   (`nilc-fid`), 0.53 ± 0.06 under the 2.59′ hole, flat with radius (0.53–0.56 per bin), and 0.44–0.48 on the
   CIB-deprojected map. A point-like central source cannot produce this (0.3% leak past 2.59′); extended dust, the mock
   sample, or a genuine y deficit can. Over the lensing-consistent LRG 1 variants the range is 0.54–0.95, so whether a
   deficit remains outside the hole depends on the sample model more than on the filter.
3. The fiducial map's excess dust leakage over the CIB-deprojected map lives inside the hole (fid − cib changes sign
   under the hole: section 4.1 and `docs/tsz_followup_checks.md`, sections 3.3 and 3.6), and the hole removes 68–91% of the
   220 GHz signal. On the CIB-deprojected map the 1.96′ hole raises LRG 1 data over simulation only from 0.41 to 0.48,
   less than on the fiducial map (0.38 to 0.54).
4. The NVSS-clean drop of the hole-filter y (section 4.6) suggests that radio-loud LRGs carry more tSZ outside 1.96′;
   not tested. BGS shows the same drop at 6.1σ.
5. BGS: the fiducial y map carries a negative component confined inside about 2′ of the BGS positions, large enough to
   cancel the tSZ in the v2 filter's first outer bin (data over `lensfit` −0.02 ± 0.02 at R0 = 2.875′). It is absent
   on the CIB-deprojected map (the part removed by the hole is 0.02 ± 0.02 of the simulation there, against −0.10 ±
   0.02 on the fiducial map), and the 220 GHz data-minus-random signal of the outer bins lies entirely inside the hole
   (section 4.5 for the random term). That pattern
   points to CIB/dust emission at the BGS galaxies leaking negatively into the fiducial y map, more than in the LRGs.
   τ does not show it: it keeps 0.64 ± 0.04, slightly above the simulated τ fractions, and τ data over simulation is
   0.82–0.90 under all three filters (errors 0.21–0.31).
6. BGS outside the hole: data over simulation is flat with radius under the hole (0.29–0.35 per bin against `lensfit`),
   as expected if the hole removes a central contaminant; what remains depends on the BGS mock sample, from 0.31
   (`lensfit`, excluded by the lensing) to 0.89 (L1_m9 `cap1e14`, consistent) and 1.16 (Jet `cap1e14`). Whether BGS
   has a y deficit outside 2′ is therefore not decided by this test. On the CIB-deprojected map the values under the
   hole are lower (0.24 for `lensfit`; 0.40–0.68 for the consistent L1_m9 variants): outside the hole the two y maps
   differ by about a quarter for BGS (CIB-deprojected over fiducial y under the 1.96′ hole: 0.76 for BGS, 0.88 for
   LRG 1, from section 4.1), and which is closer to the true y at BGS positions is not settled here.

---

## 8. Not done / pending

| Item | State | Rows to be filled |
|---|---|---|
| The central-hole CAP at 5–15′ (wide apertures at ACT resolution with a hole, U45) | code committed (`06e64fb`, `c80bb71`; SimulationStacker `34e8d8f`); filtering running at the time of writing (job 61912643, `tsz-wh-a1`, interactive); nothing quoted here | – |
| NVSS-clean selection in the simulations; its kSZ | not available | 5 rows each in `missing.md` (LRG 1–4, BGS) |
| BGS hole-filter τ under other velocity zeroings | not computed (the zeroing run covers the v2 filter only) | – |
| BGS three-band y | `L1six` fails (χ² 87/9, 92/7), `L1free` at the β grid bound; no refit | – |
| Simulation-side point-source record | no output file; value only in `hole_compare.yaml` | a CSV of `check_hole_point_source.py --csv` at `5b73916` |
| Analytic white-noise variance of the filter | not computed | – |
| Data over simulation in the bins R0 < 1.96′ alone | not tabulated (`ratio_bins.csv` holds the outer bins) | – |
| Lensing with the hole kernel Q (U38, option deferred) | not started | – |
| Stellar-mass thirds (LRG 1–4 and BGS) | in `headline.csv`, `retained_data.csv` (`selection = mstar-bin*of3`), not summarised here; the mass-differential test uses them | – |

---

## 9. How to reproduce

From the worktree `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz`; environment
`module load python; eval "$(conda shell.bash hook)"; conda activate rhliu_tSZ`.

```bash
# filtering, one stage per allocation (from a login node; the launcher srun's the steps)
salloc -q interactive -C cpu -N 1 -t HH:MM:SS -A desi -J tsz-hole-smoke \
    bash desi/spec_Y3/slurm/tsz_hole_filter.sh smoke > LOG 2>&1      # also: pilot lrg234 lrg234-s2a lrg234-s2b
                                                                     # BGS: bgs-data bgs-s1 bgs-s2a bgs-s2b bgs-s2c
python desi/spec_Y3/checks/tsz_hole_smoke_check.py                   # login node, seconds

# stacks and kSZ (in an allocation; recorded runs used --nproc 32)
cd desi/spec_Y3
python -u tsz_stack.py -p configs/tsz/hole_stack_LRG_z1_1.96.yaml --nproc 32   # and _2.59, LRG_z2-z4
python -u tsz_hole_ksz.py -p configs/tsz/hole_ksz_LRG.yaml --nproc 32 --samples LRG_z1 LRG_z2 LRG_z3 LRG_z4
python -u tsz_hole_ksz.py -p configs/tsz/hole_ksz_LRG.yaml --check production --samples LRG_z1
python -u tsz_stack.py -p configs/tsz/hole_stack_BGS_1.96.yaml --nproc 32      # and _2.59 (job 61911619)
python -u tsz_hole_ksz.py -p configs/tsz/hole_ksz_BGS.yaml --nproc 32          # BGS, three filters (job 61910804)
python -u tsz_hole_ksz.py -p configs/tsz/massdiff_ksz_BGS.yaml --nproc 32      # BGS mass bins, three filters

# comparison: the joint jackknife (heavy: reads the per-object filtering), then the tables and figures
python tsz_hole_compare.py -p configs/tsz/hole_compare.yaml --joint-jk [--samples LRG_z1 ...]   # BGS: --samples BGS
python tsz_hole_compare.py -p configs/tsz/hole_compare.yaml    # login node, about 2 min for all five samples
cd ../..

# tests
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_dsigma_lensing_hole.py \
    tests/test_thumbstack_hole.py tests/test_tsz_hole_filtering.py -q
```

Simulations (SimulationStacker worktree `/global/u2/r/rhliu/projects/SimulationStacker-tsz`, from `scripts/`, the
cosmodesi DR1 venv; commands from the header of `scripts/tsz/runINT_hole.sh`):

```bash
salloc -q interactive -C cpu -N 1 -t 00:45:00 -A desi -J tsz_hodfit  srun bash tsz/runINT_hole.sh hod_fit
salloc -q interactive -C cpu -N 1 -t 01:15:00 -A desi -J tsz_holelrg srun env TARGETS="LRG_z1 LRG_z2 LRG_z34" SUMMARY=1 bash tsz/runINT_hole.sh all
salloc -q interactive -C cpu -N 1 -t 01:40:00 -A desi -J tsz_holebgs srun env TARGETS=BGS SUMMARY=1 bash tsz/runINT_hole.sh all   # job 61912112, 26 min
python tsz/check_hole_point_source.py --fwhm 1.6 --csv <new path>    # login node, seconds
```

The joint-group stacks used by the dust split and the mass-differential test (job 61905096):
`salloc ... bash desi/spec_Y3/slurm/tsz_massdiff_stack.sh hole-lrg1 hole-lrg234`; for BGS `... tsz_massdiff_stack.sh
hole-bgs` (job 61911619). The BGS allocations asked for 1 h 15 min (`bgs-data`, `bgs-s1`, stacks), 1 h 40 min
(`bgs-s2a`, `bgs-s2b`, simulations) and 1 h 45 min (`bgs-s2c` with the kSZ steps) (`sacct`, `Timelimit`).

---

## 10. Where the numbers are

Modification times are PST; "11-23" and "11-24" are 2026-11-23 and 2026-11-24. Every file under `$TSZ/hole/compare/`
was rewritten by the rerun at 11-24 04:41 (figures 04:41–04:42); its LRG numbers equal those of the 11-23 21:33 run.

| Section | Files (modification time) |
|---|---|
| 2.1, 2.5 | `dsigma_lensing_hole.py` (`8947ed4`); `$TSZ/hole/compare/point_source.csv`, `point_source_agreement.csv` (11-24 04:41); `desi/spec_Y3/configs/tsz/hole_compare.yaml` (`sim_reference`); logs `/pscratch/sd/r/rhliu/logs/tsz-hole-compare-20261123-212719.log` and `tsz-hole-compare-20261124-044028.log` (bin edges); BGS counts from `tsz_hole_stack_BGS_{1.96,2.59}_20261124-034538.log` and `$TSZ/hole/ksz/BGS/*/ksz_hole.npz` |
| 2.3, 3 | stdout of `checks/tsz_hole_smoke_check.py` (rerun 2026-11-23); `$TSZ/hole/ksz/checks/check_smoke_20261124T003905.json`, `check_production_*.json` (UTC time stamps); `$TSZ/hole/compare/checks.csv`, `run.json` (11-24 04:41; comparison code `33ac112`; the 11-23 run was at `2191813`); `sacct` for the BGS jobs; logs listed in section 3; filtering `meta` in `$TSZ/spec_Y3_DSigma_lensing_hole{1.96,2.59}/` (LRG 11-23 17:00–21:04, BGS 11-23 23:36 to 11-24 03:44) |
| 4.1–4.4 | `$TSZ/hole/compare/data_sums.csv`, `data_tau.csv`, `retained_data.csv`, `data_profiles.csv` (11-24 04:41); joint jackknife `$TSZ/hole/compare/joint_jk/{LRG_z1..z4,BGS}.npz` (LRG 1 11-23 18:30, LRG 4 11-23 21:32, BGS 11-24 04:13); stacks `$TSZ/stacks/hole_{LRG_z*,BGS}_DSigma_lensing_hole*/` (LRG 1 11-23 17:27, LRG 2–4 11-23 21:09–21:26, BGS 11-24 04:00) and `$TSZ/stacks/more_randoms_{LRG_z*,BGS}_DSigma_lensing/` (2026-11-19); kSZ `$TSZ/hole/ksz/{LRG_z*,BGS}/` (LRG 1 11-23 17:25, LRG 2–4 11-23 21:23, BGS 11-24 02:47); zeroing `$TSZ/ksz_zeroing/BGS/summary.csv` (11-24 02:52) |
| 4.5, 4.6 | `$TSZ/stacks/.../DESIY3_{LRG_z*,BGS}_random-s1+s2_none.npz` and `..._radio-clean_nvss_r1.0-minus-all_none.npz` (summed by this write-up) |
| 5 | `$TSZ/sims/hole/summary/` (LRG 11-23 19:09, SimulationStacker `5b73916`; BGS 11-24 04:39, `34e8d8f`), `$TSZ/sims/hole/per_halo/BGS/*.json` (BGS code, `z_used`), `$TSZ/sims/hole/hod_fit/LRG_z*/*.json` (11-23 18:31–18:34), `$TSZ/hole/compare/retained_data_vs_sims.csv` (11-24 04:41), `$TSZ/mass_tail/summary/rows.csv` and `headline_range.csv` (11-23 07:58) |
| 6 | `$TSZ/hole/compare/headline.csv`, `headline_variants.csv`, `ratio_bins.csv` (11-24 04:41); figures `$TSZ/hole/compare/figures/` (11-24 04:41–04:42) |

Code: ThumbStack_kSZ `tsz` — `8947ed4` (weights), `0b5499a` (filter type, driver, offline stack, configs, launcher,
smoke check), `33a4729` (offline kSZ), `64db62a` and `4815007` (comparison), `06e64fb` and `674a886` (code recorded in
the BGS filtering files), `33ac112` (the 11-24 comparison); SimulationStacker `tsz` — `2a7b8f8`, `5b73916`, `34e8d8f`
(BGS).
