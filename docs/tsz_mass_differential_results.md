# The mass-differential test: a mass-independent offset in the stacked y?

*2026-11-23, delegated run (decisions U40, U41, U43, S66, S69–S71 in `docs/tsz_decisions.md`). The question: across
stellar-mass bins the data looked like data_k = α sim_k − c, with an offset c about as large as the full-sample signal.
Is that offset real, is it in y only or also in the lensing (where dust cannot enter), what is its spectrum, and does it
come from the data or from the mock galaxy sample? Every number below is read from the output file named under its table
(`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI`; `$MD` = `$TSZ/mass_differential`). All
results are provisional; interpretations are marked "provisional reading" and are the session's, not established.*

## Summary

1. **Quick fit reproduced:** the user's LRG bin 1 numbers (FLAMINGO L1_m9, `lensfit`, thirds: α 0.81, c/full 1.13 on
   `nilc-fid`) reproduce, as do the other listed targets; the quoted α = 0.31–0.39 for LRG bin 3 does not (0.28–0.35;
   S66).
2. **LRG bin 1, six bins, joint covariance, `lensfit`:** α 0.63 ± 0.04 and c/full 0.67 ± 0.12 on `nilc-fid`, but no model
   fits (M1 χ² 23.9 for 4 degrees of freedom): data over simulation is a step, 0.14–0.20 below the 60th percentile and
   0.53–0.58 above. **The lensing shows a mass-independent offset with the same sample** (c/full 0.29 ± 0.09; ΔΣ 0.71–0.72
   of the mock below the 40th percentile).
3. **With the HOD sample fitted to the lensing (`hod_fit`)** the lensing offset vanishes (0.05 ± 0.08) while y keeps α
   0.47 ± 0.03 and an offset of 0.31 ± 0.10 of the full signal; under the central-hole v2 filter (1.96′) that offset
   falls to 0.14 ± 0.13 on `nilc-fid` but stays at 0.44 ± 0.15 on the CIB-deprojected map.
4. **Spectrum:** in LRG bin 1 the band offsets need a tSZ-shaped part (Δχ² 26.3 against a dust-only offset with
   `lensfit`, 12.4 with `hod_fit`) besides a dust term D = 1.22 ± 0.13 μK, 0.97 of the full sample's 220 GHz signal;
   in LRG bins 2–4 the offsets are dust-like and the y offset is zero within 1.7σ. τ cannot discriminate (α errors
   0.33–0.94 for these samples).
5. **Radius (LRG bin 1):** on `nilc-fid` the offset falls with radius like 1/R0² (a constant is rejected, Δχ² 28.2);
   under the central-hole v2 filter at 1.96′ it is constant with radius.

## Conventions used throughout

- y: Compton-y (dimensionless) stacked with the v2 filter (`DSigma_lensing`) or the central-hole v2 filter
  (`DSigma_lensing_hole`), data minus the full sample's stack at `random-s1+s2` positions, **summed over the six outer
  bins R0 ≥ 2.875′** (2.875–6′, valid for all three filters). Tables write "v2 filter", "hole 1.96′" and "hole 2.59′"
  for the v2 filter and the central-hole v2 filter with the hole at 1.96′ and 2.59′.
- Maps: `nilc-fid` (fiducial y; "y_fid"), `nilc-cib_b1.6_T24.0` ("y_cib": CIB deprojected at β = 1.6, T = 24 K), both
  at their native 1.6′ beam, as the simulated y maps.
- "full": the full sample's sum of the same tracer (y: the joint file's full profile; τ: the full set under
  `catalogue_mean`; lensing: the parent lensing v2.1 table). c/full = c / full; its error is c_err / full (the full sample's
  own error is not propagated).
- "Mass bins": the stellar-mass thirds (`mstar-bin{0,1,2}of3`) or the six bins at percentiles 0–20–40–60–80–90–100
  (`mstar-pct*`, U40) of the photometric stellar mass, among objects with LOGMSTAR > 0.
- Simulations: FLAMINGO L1_m9 first ("L1_m9"); FLAMINGO fgas−8σ, FLAMINGO Jet fgas−4σ and TNG300-1 given as the range
  over the four. Snapshots: 67 (LRG 1), 62 (LRG 2; TNG300-1 57), 57 (LRG 3 and 4; TNG300-1 50). LRG bins 3 and 4 share the
  simulated target `LRG_z34` (z = 1.0 haloes) with their own calibrated variants (`*_LRG_z3`, `*_LRG_z4`).
- PTE: probability to exceed the χ² under the model. "σ" for an offset: c / c_err.

---

## 1. The test

### 1.1 Models

Across the mass bins k of a sample, with D_k the data sum and S_k the simulated sum of the same tracer:

| Model | Form | Parameters | Degrees of freedom (thirds / six) |
|---|---|---|---|
| M0 | D_k = α S_k | α | 2 / 5 |
| M1 | D_k = α S_k − c | α, c | 1 / 4 |
| M2 | D_k = α S_piv (S_k / S_piv)^γ | α, γ | 1 / 4 |

S_piv is the geometric mean of the simulated sums, so α in M2 is data over simulation at the pivot and γ = 1 is M0; γ is
fitted inside |γ| ≤ 10 and a minimum at the bound is flagged. M1 and M2 have the same number of parameters:
χ²(M1) − χ²(M2) > 0 means the multiplicative trend fits better, < 0 the offset.

**What c means and its sign.** c is a term common to every mass bin, in the tracer's own units, that the scaled simulation
does not have. **c > 0: the data lie below α × simulation by the same amount in every bin** (a mass-independent
deficit); c < 0: the data lie above it. In y, a uniform negative contamination (for example dust that the y map reads as
negative y) gives c > 0; a mock sample whose low-mass bins are too massive gives c > 0 as well, in y and in the lensing
alike. c contains the full sample's random-position stack, subtracted from every mass bin (section 5.3).

### 1.2 Covariance

- **Data:** the joint jackknife covariance of the sums across the mass bins, from the 200 k-means patches shared by every
  member of the joint stack groups (`tsz_stack.py` joint groups for y and the bands; `tsz_hole_ksz.py` for τ; both 200
  patches). A joint bootstrap (10,000 resamples) is carried as a second column set (`boot_`). For LRG bin 1, six bins,
  `lensfit`, `nilc-fid`, the bootstrap gives c/full 0.664 ± 0.119 against 0.667 ± 0.120 with the jackknife
  (`$MD/full/fits.csv`, `boot_M1_c_over_full`); the verdicts use the jackknife.
- **Lensing:** six bins, the joint jackknife over the 100 HSC fields (`jkcov_LRG_bin*.fits`, checked against the tables'
  own `ds_jk` to ≤ 9.3e-16, `checks.csv`); thirds, no covariance across the thirds exists (block diagonal; the offset
  verdict then reads "undetermined").
- **Simulation:** the covariance across the mass bins of the 1000 shared halo-bootstrap resamples of the simulation summary.
- **Effective variance:** C_eff = C_data + J C_sim Jᵀ, J = ∂model/∂S_k (J = α I for M0 and M1), and χ² = rᵀ C_eff⁻¹ r is
  minimised directly over all parameters (the ln det C_eff term of a Gaussian likelihood is omitted, as in the quick fit).
- **Hartlap factor** (n − p − 2)/(n − 1), n patches, p the length of the vector fitted: applied to **every jackknife
  covariance that is inverted** (the inverse is multiplied by it), never to the bootstrap ones (factor 1). Values in
  `*_hartlap` of every row:

| Vector | n | p | Factor |
|---|---|---|---|
| y, a band, τ, three-band y: thirds / six | 200 | 3 / 6 | 0.980 / 0.965 |
| The three bands jointly (3K): thirds / six | 200 | 9 / 18 | 0.950 / 0.905 |
| Radial fit, per bin: thirds / six (6 radii × K) | 200 | 18 / 36 | 0.905 / 0.814 |
| Radial fit, two ranges: thirds / six | 200 | 6 / 12 | 0.965 / 0.935 |
| Lensing: thirds / six | 100 | 3 / 6 | 0.960 / 0.929 |
| Three-band fit of one mass bin (3 bands × 9 radii) | 200 | 27 | 0.859 |

Source: `$MD/full/fits.csv`, `bands.csv`, `radial.csv`, `l1_fits.csv` (`jk_hartlap`, `hartlap`).

A data covariance with condition number above 1e5 is not inverted (fit refused, flagged); none was refused. The largest
condition numbers among the fits are 2.6e4 (the 36-point radial fit, LRG 1, 2.59′ hole; `radial.csv`, `cond_data`) and
3.3e6 (the offsets' covariance of one band decomposition: LRG 2, 2.59′ hole, TNG300-1; at most 238 for FLAMINGO L1_m9;
`bands.csv`, `jk_dec_cond`). The three-band fit of each mass bin, upstream of the `L1*` tracers and outside that rule,
inverts 27 × 27 matrices with condition numbers up to 5.1e7 (`l1_fits.csv`, `cond_C`; section 3.8).

### 1.3 Tracers

| Tracer | What | Compared with |
|---|---|---|
| `y:nilc-fid`, `y:nilc-cib_b1.6_T24.0` | y on each map | simulated y |
| `L1six` | three-band y (night tapered f090/f150/f220, effective beam 1.88′) per mass bin, (β, T_d) fixed to the sample's six-band dust fit | simulated y (1.6′) |
| `L1free_outer6` | the same with β free at T_d = 20 K on the six outer bins (conditional on each bin's fitted β) | simulated y |
| `T:<band>` | each band alone, μK | a_b × simulated y |
| `bands` | the three bands jointly, one α, three offsets, then the decomposition below | simulated y |
| `tau\|catalogue_mean`, `tau\|subset_mean` | kSZ optical depth τ = T_kSZ / (r_V T_CMB v_los/c), v_los = 300 km/s, with the whole catalogue's or each selection's own mean velocity removed (S34, open) | simulated direct τ |
| `lensing` | lensing v2.1 ΔΣ (HSC Y3, combined source bin 0; lens magnification removed), comoving M☉/pc² without h, summed over the six lensing bins matching the outer tSZ bins | simulated ΔΣ, comoving M☉/pc² |

For τ, α carries the velocity normalisation (r_V and v_los) and is not expected to be 1. For the lensing, the nine
rows are compared with the simulation's nine angular bins by index (the angular convention of the `lensfit` calibration);
the data's bins are comoving at one redshift, the simulation's angular at the placed redshift, and h differs by 0.65% for
FLAMINGO (S45); not corrected (README of `$MD/full`).

**Lensing versions.** Six bins: the `rows` product (`hsc/products/spec_Y3_v2.1_masspct_rows/`, DESIxHSC-Lensing `e9db4cc`;
tables written 22:22–22:25 and joint covariances 22:42 on 2026-11-23): the rows of the unbinned lensing tables at the tSZ
six-bin edges, **on the parent sample's radial grid** (header `MP_BINS = parent`, comoving bins at the parent's
z = 0.510 for LRG 1). Thirds: the config lists `dropneg` first (`spec_Y3_v2.1_dropneg`: LOGMSTAR > 0 only, the population of
the tSZ thirds) and `all_mass` second (`spec_Y3_v2.1/mass_bins`: the LOGMSTAR ≤ 0 objects in the lowest third); the first
version whose tables all exist is the tracer `lensing`. `dropneg` exists for LRG bin 1 only, so **LRG 1 uses `dropneg`
(with `all_mass` carried as `lensing[all_mass]`) and LRG 2–4 use `all_mass`** (column `lensing_population`). For LRG 1
the two differ by 400 objects in the lowest third (198,636 against 199,036; `checks.csv`, header rows) and give the same
offset (c/full 0.474 ± 0.126 against 0.481 ± 0.126, `lensfit`; `fits.csv`).

### 1.4 The band decomposition of the offsets

The three bands jointly: T_b,k = a_b α S_k − c_b (one α, three free offsets c_b in μK_CMB), then

  c_b = a_b c_y − g_b D,

- a_b: the tSZ response of band b in μK per unit y, from the passbands (`tsz_sed.band_coefficients`);
- g_b: the modified-blackbody response of band b relative to a delta-function band at 220 GHz (g = 1 there), at the
  sample's six-band dust spectrum (β, T_d observer frame; `planck_dust/fit_summary.csv`, variant `six`);
- c_y: the tSZ-shaped part of the offset (dimensionless y, same sign convention as c);
- D: the dust-shaped part, **in μK_CMB at a delta-function 220 GHz band; D > 0 is dust emission added to the data stack**.

Fitted by generalised least squares on the offsets' covariance (3 offsets, 2 parameters: 1 degree of freedom).
Alternatives: D = 0 (a tSZ-shaped offset alone) and c_y = 0 (a dust-shaped offset alone), 2 degrees of freedom each.
**"Δχ² D = 0" is the χ² increase when the dust part is removed; "Δχ² c_y = 0" when the tSZ part is removed.** Worked example,
LRG 1, `lensfit`, six bins: c_220 = −1.23 μK with a_220 = 3.76e4 μK and g_220 = 1.035 fixes D ≈ 1.2 μK; then
a_090 c_y − g_090 D with g_090 = 0.074 must give c_090 = −0.72 μK, which dust at β = 2.33, T_d = 14.3 K cannot (it gives
about −0.09 μK): a tSZ-shaped part c_y = 1.45e-7 is needed. The verdict therefore depends on the fixed spectrum.

| sample | β | T_d [K] | a_090 | a_150 | a_220 | g_090 | g_150 | g_220 | c_090 [μK] | c_150 [μK] | c_220 [μK] | full T220 [μK] | corr(c_y, D) | cond | band fit χ²/dof |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| LRG 1 | 2.33 | 14.3 | −4.23e+06 | −2.69e+06 | 3.76e+04 | 0.074 | 0.252 | 1.035 | −0.72 ± 0.12 | −0.73 ± 0.11 | −1.23 ± 0.14 | 1.25 ± 0.14 | 0.33 | 30 | 23.4/14 |
| LRG 2 | 1.31 | 25.4 | −4.23e+06 | −2.69e+06 | 3.76e+04 | 0.155 | 0.355 | 1.019 | −0.16 ± 0.10 | −0.31 ± 0.09 | −1.26 ± 0.12 | 1.19 ± 0.12 | 0.42 | 38 | 26.5/14 |
| LRG 3 | 1.72 | 16.6 | −4.23e+06 | −2.69e+06 | 3.76e+04 | 0.118 | 0.314 | 1.023 | −0.03 ± 0.11 | −0.20 ± 0.10 | −0.80 ± 0.13 | 0.88 ± 0.13 | 0.49 | 44 | 10.5/14 |
| LRG 4 | 2.93 | 7.9 | −4.23e+06 | −2.69e+06 | 3.76e+04 | 0.056 | 0.226 | 1.037 | −0.08 ± 0.18 | −0.21 ± 0.16 | −0.66 ± 0.20 | 0.72 ± 0.20 | 0.42 | 38 | 13.3/14 |

Source: `$MD/full/bands.csv` (v2 filter, six bins, FLAMINGO L1_m9, `lensfit`; `six_beta`, `six_T_d_obs`, `a_f*`, `g_f*`,
`jk_c_f*`, `full_f220`, `jk_dec_corr`, `jk_dec_cond`, `jk_chi2`, `jk_dof`).

### 1.5 Mass bins and the simulated bins

The data bins are percentiles of the photometric stellar mass among LOGMSTAR > 0 objects (LRG 1: 119,181–119,182 objects in
each 20% bin, 59,591 in each 10% bin; from the lensing tables' headers, `n_selected`). **The simulated bins are the same fractions of each
variant's own mass proxy** (true stellar mass; the scattered one for `scatter0.2`; their own proxy for the HOD variants),
not the data's mass edges. `hod_uniformsat` has no valid mass bins (S71; `missing.md`).

### 1.6 Sample variants and their flags

| Variant | What | Flags |
|---|---|---|
| `paper` | abundance-matched at the number density of the simulation curves of the published kSZ measurement; not lensing calibrated (`docs/tsz_sims_calibrated_results.md`) | – |
| `lensfit` | abundance-matched at the density that fits the full-sample lensing | `calibrated`, `lensing_consistent` |
| `mask_*` | the same with the data's cluster mask applied to the mock (S64) | as above |
| `scatter0.2`, `cap2e14`, `cap1e14`, `centrals` | 0.2 dex scatter; FoF host caps 2e14 and 1e14 M☉/h; centrals only (S60) | as above |
| `hod`, `hod_wp`, `hod_sigma_arxiv`, `hod_nocap` | Yuan et al. 2024 (arXiv:2306.06314) HOD as published, its w_p fits, the σ of the arXiv version, without the host cap (S69, S70) | none |
| `hod_fit`, `hod_fit_nocap` | the HOD with one mass offset fitted to the lensing (U43) | `calibrated`, `hod_calibrated` |

`lensing_consistent` (S61): calibrated, Δχ² ≤ 1 against the best fit of every family the variant is in, and a simulated τ
within the data's 1σ. **For LRG bins 2–4 no variant passes the τ criterion, so `lensing_consistent` = 0 everywhere
there and `calibrated` is the criterion to read.** `hod_calibrated` = 1 where the HOD's one-parameter mass-offset fit to
the lensing is acceptable: offsets −0.39, −0.09, +0.02 dex with PTE 0.46, 0.39, 0.62 (LRG 1–3); LRG 4: +0.26 dex, PTE
0.0018, flag 0 (`fits.csv`, `hod_offset_dex`, `hod_lensing_pte`). The HOD as published does not fit the LRG 1 lensing
(`hod_chi2_lensing` = 133.1; 4.7 for `hod_fit`; the number of points is not in the table). In the tables the flags are
written `cal/cons/hod` = `calibrated` / `lensing_consistent` / `hod_calibrated` (– = not defined).

### 1.7 Checks enforced (`checks.csv`, 81 rows)

| Check | Result |
|---|---|
| Quick machinery: the full mode's diagonal path refits the quick fit's 30 rows (150 numbers) from their own inputs | ok, 9.0e-5 (tolerance 1e-3) |
| Quick reproduction: joint-file data and full-sample sums (200 patches) against `quick/sums.csv` (100-patch stacks), LRG 1 thirds | ok, 2.4e-6 (1e-5) |
| Quick reproduction: simulated sums of the hole-restack summary against the quick fit's | ok, 1.7e-6 (1e-5) |
| Quick reproduction: diagonal data errors, 200 against 100 patches | reported: ratio 0.94–1.05 |
| Quick reproduction: M1 fits with diagonal errors against `quick/headline.csv` | reported, within the quick tolerances (largest: χ² 0.018 against 0.02) |
| Lensing conversion: simulated ΔΣ of the summary against the `lensfit` calibration's (4 simulations × 3 thirds) | ok, ≤ 1.4e-9 (1e-6) |
| Lensing conversion: the calibration's per-third lensing amplitudes reproduced | ok, ΔA/σ within ±9.1e-4 (0.1) |
| Lensing joint covariance against the tables' `ds_jk` (six bins, LRG 1–4) | ok, ≤ 9.3e-16 (1e-8); 6 thirds rows SKIPPED (no joint file) |
| Lensing table headers (42 rows) | info |

Source: `$MD/full/checks.csv`, `quick_reproduction.csv`, `lensing_conversion.csv`. The reproduced amplitudes are 0.69,
1.06, 1.14 for the three LRG 1 thirds against FLAMINGO L1_m9 (`lensing_conversion.csv`, `A`): the `lensfit` calibration
already had the lowest third at 0.69 of the mock.

---

## 2. The quick reproduction of the user's numbers

`$MD/quick/` (`desi/spec_Y3/tsz_mass_differential.py`, config `mass_differential_quick.yaml`): the thirds, the v2 filter,
**diagonal data errors** from the 100-patch stacks of `tsz_ksz_ratio.py`, simulations exact or by effective variance.
Every target in the config's `check:` list reproduces within its tolerance (37 comparisons, `quick/check.csv`), among them
LRG 1, `lensfit`, `nilc-fid`: α 0.807 (target 0.81), α error 0.031 (0.03), c/full 1.132 (1.13), its error 0.090 (0.09),
χ² 0.097 (0.10) against FLAMINGO L1_m9; c/full 1.148, 0.952, 1.606 against fgas−8σ, Jet fgas−4σ, TNG300-1; LRG 2 α 0.442
(0.44) and LRG 3 α 0.311 (0.31). The full mode reproduces the quick LRG 1 fits with the same diagonal errors (α 0.807,
c/full 1.133, L1_m9; `quick_reproduction.csv`).

**The user's α = 0.31–0.39 for LRG bin 3 does not reproduce (S66):**

| variant | map | diag α range | sims |
|---|---|---|---|
| sham | nilc-fid | 0.297 to 0.389 | Jet_fgas-4sigma_57, L1_m9_57, fgas-8sigma_57, TNG300-1_50 |
| sham | nilc-cib_b1.6_T24.0 | 0.305 to 0.399 | Jet_fgas-4sigma_57, L1_m9_57, fgas-8sigma_57, TNG300-1_50 |
| lensfit | nilc-fid | 0.284 to 0.338 | Jet_fgas-4sigma_57, L1_m9_57, fgas-8sigma_57, TNG300-1_50 |
| lensfit | nilc-cib_b1.6_T24.0 | 0.292 to 0.348 | Jet_fgas-4sigma_57, L1_m9_57, fgas-8sigma_57, TNG300-1_50 |
| lensfit_comoving | nilc-fid | 0.387 to 0.422 | Jet_fgas-4sigma_57, L1_m9_57, fgas-8sigma_57, TNG300-1_50 |
| lensfit_comoving | nilc-cib_b1.6_T24.0 | 0.397 to 0.433 | Jet_fgas-4sigma_57, L1_m9_57, fgas-8sigma_57, TNG300-1_50 |

Source: `$MD/quick/sums.csv` (tracer y, LRG_z3, `diag_alpha`). With the lensing-calibrated sample (`lensfit`, the variant
the other targets use) α spans 0.28–0.35 over four simulations and both maps. Values up to 0.39 appear only with the
uncalibrated `sham` sample (the same as `paper` in the full run) and with `lensfit_comoving`; whether either was the
source is not known (the user did not know the origin of 0.39). Dropped as a target.

The quick fit's random term: the full sample's random stack subtracted from every third is 3.8% of c for LRG 1 on
`nilc-fid` (section 5.3).

---

## 3. Results, LRG bins 1–4, the v2 filter (`DSigma_lensing`)

### 3.1 LRG bin 1, FLAMINGO L1_m9, every sample variant

Six bins:

| variant | cal/cons/hod | y_fid α | y_fid c/full | y_cib α | y_cib c/full | lensing α | lensing c/full | Δχ²(M0−M1) y_fid | Δχ²(M0−M1) lensing |
|---|---|---|---|---|---|---|---|---|---|
| `paper` | –/0/– | 0.24 ± 0.01 | 0.16 ± 0.10 | 0.25 ± 0.01 | 0.11 ± 0.09 | 0.68 ± 0.05 | 0.16 ± 0.08 | 2.7 | 3.7 |
| `lensfit` | 1/1/– | 0.63 ± 0.04 | 0.67 ± 0.12 | 0.65 ± 0.04 | 0.60 ± 0.11 | 1.25 ± 0.09 | 0.29 ± 0.09 | 31.8 | 9.6 |
| `mask_lensfit` | 1/1/– | 0.64 ± 0.04 | 0.58 ± 0.11 | 0.67 ± 0.04 | 0.52 ± 0.11 | 1.24 ± 0.09 | 0.27 ± 0.09 | 26.2 | 8.7 |
| `scatter0.2` | 1/1/– | 0.63 ± 0.04 | 0.71 ± 0.12 | 0.65 ± 0.04 | 0.64 ± 0.11 | 1.33 ± 0.09 | 0.37 ± 0.10 | 34.9 | 14.3 |
| `cap2e14` | 1/1/– | 0.72 ± 0.04 | 0.40 ± 0.11 | 0.75 ± 0.04 | 0.35 ± 0.10 | 1.22 ± 0.09 | 0.25 ± 0.09 | 14.1 | 7.6 |
| `mask_cap2e14` | 1/1/– | 0.72 ± 0.04 | 0.37 ± 0.11 | 0.74 ± 0.04 | 0.32 ± 0.10 | 1.22 ± 0.09 | 0.24 ± 0.09 | 12.3 | 7.4 |
| `cap1e14` | 1/0/– | 0.91 ± 0.05 | 0.29 ± 0.10 | 0.94 ± 0.05 | 0.24 ± 0.10 | 1.28 ± 0.09 | 0.29 ± 0.09 | 7.9 | 9.9 |
| `centrals` | 1/0/– | 0.31 ± 0.02 | −0.45 ± 0.08 | 0.32 ± 0.02 | −0.48 ± 0.08 | 0.73 ± 0.05 | −0.26 ± 0.06 | 32.2 | 17.5 |
| `mask_centrals` | 1/0/– | 0.32 ± 0.02 | −0.46 ± 0.08 | 0.33 ± 0.02 | −0.48 ± 0.08 | 0.73 ± 0.05 | −0.25 ± 0.06 | 33.3 | 16.7 |
| `hod` | –/–/– | 0.24 ± 0.01 | 0.02 ± 0.09 | 0.25 ± 0.01 | −0.02 ± 0.09 | 0.67 ± 0.05 | 0.03 ± 0.08 | 0.1 | 0.2 |
| `hod_wp` | –/–/– | 0.20 ± 0.01 | −0.06 ± 0.09 | 0.21 ± 0.01 | −0.10 ± 0.09 | 0.60 ± 0.04 | 0.02 ± 0.08 | 0.4 | 0.1 |
| `hod_fit` | 1/–/1 | 0.47 ± 0.03 | 0.31 ± 0.10 | 0.49 ± 0.03 | 0.26 ± 0.10 | 1.01 ± 0.07 | 0.05 ± 0.08 | 9.2 | 0.5 |
| `hod_nocap` | –/–/– | 0.21 ± 0.01 | 0.02 ± 0.09 | 0.22 ± 0.01 | −0.02 ± 0.09 | 0.64 ± 0.04 | 0.02 ± 0.08 | 0.1 | 0.0 |
| `hod_fit_nocap` | 1/–/1 | 0.44 ± 0.03 | 0.40 ± 0.11 | 0.45 ± 0.03 | 0.35 ± 0.10 | 1.01 ± 0.07 | 0.06 ± 0.08 | 13.8 | 0.5 |

Thirds:

| variant | cal/cons/hod | y_fid α | y_fid c/full | y_cib α | y_cib c/full | lensing α | lensing c/full | Δχ²(M0−M1) y_fid | Δχ²(M0−M1) lensing |
|---|---|---|---|---|---|---|---|---|---|
| `paper` | –/0/– | 0.29 ± 0.02 | 0.40 ± 0.13 | 0.30 ± 0.02 | 0.35 ± 0.12 | 0.74 ± 0.06 | 0.24 ± 0.11 | 10.4 | 5.0 |
| `lensfit` | 1/1/– | 0.81 ± 0.06 | 1.13 ± 0.17 | 0.83 ± 0.06 | 1.05 ± 0.16 | 1.48 ± 0.13 | 0.47 ± 0.13 | 44.9 | 14.2 |
| `mask_lensfit` | 1/1/– | 0.82 ± 0.06 | 1.02 ± 0.16 | 0.85 ± 0.06 | 0.95 ± 0.15 | 1.45 ± 0.13 | 0.44 ± 0.12 | 40.2 | 12.8 |
| `scatter0.2` | 1/1/– | 0.78 ± 0.06 | 1.11 ± 0.17 | 0.80 ± 0.06 | 1.03 ± 0.16 | 1.54 ± 0.14 | 0.54 ± 0.13 | 44.0 | 16.9 |
| `cap2e14` | 1/1/– | 0.88 ± 0.06 | 0.72 ± 0.15 | 0.91 ± 0.06 | 0.65 ± 0.14 | 1.37 ± 0.12 | 0.36 ± 0.12 | 24.8 | 9.6 |
| `mask_cap2e14` | 1/1/– | 0.89 ± 0.06 | 0.71 ± 0.14 | 0.92 ± 0.06 | 0.64 ± 0.13 | 1.37 ± 0.12 | 0.36 ± 0.12 | 24.9 | 9.7 |
| `cap1e14` | 1/0/– | 1.00 ± 0.07 | 0.42 ± 0.13 | 1.03 ± 0.07 | 0.37 ± 0.12 | 1.36 ± 0.12 | 0.34 ± 0.11 | 10.8 | 8.7 |
| `centrals` | 1/0/– | 0.40 ± 0.03 | −0.28 ± 0.09 | 0.42 ± 0.03 | −0.31 ± 0.09 | 0.81 ± 0.07 | −0.21 ± 0.07 | 9.8 | 8.3 |
| `mask_centrals` | 1/0/– | 0.42 ± 0.03 | −0.29 ± 0.09 | 0.43 ± 0.03 | −0.32 ± 0.08 | 0.81 ± 0.07 | −0.20 ± 0.07 | 10.4 | 8.0 |
| `hod` | –/–/– | 0.30 ± 0.02 | 0.25 ± 0.12 | 0.31 ± 0.02 | 0.20 ± 0.11 | 0.73 ± 0.06 | 0.09 ± 0.09 | 4.7 | 1.0 |
| `hod_wp` | –/–/– | 0.24 ± 0.02 | 0.14 ± 0.11 | 0.25 ± 0.02 | 0.10 ± 0.10 | 0.65 ± 0.06 | 0.08 ± 0.09 | 1.6 | 0.7 |
| `hod_fit` | 1/–/1 | 0.58 ± 0.04 | 0.60 ± 0.14 | 0.60 ± 0.04 | 0.55 ± 0.13 | 1.14 ± 0.10 | 0.14 ± 0.10 | 19.2 | 2.1 |
| `hod_nocap` | –/–/– | 0.26 ± 0.02 | 0.25 ± 0.12 | 0.27 ± 0.02 | 0.20 ± 0.11 | 0.71 ± 0.06 | 0.08 ± 0.09 | 4.6 | 0.7 |
| `hod_fit_nocap` | 1/–/1 | 0.51 ± 0.04 | 0.61 ± 0.14 | 0.52 ± 0.04 | 0.55 ± 0.13 | 1.14 ± 0.10 | 0.14 ± 0.10 | 18.8 | 2.1 |

Source: `$MD/full/summary.csv` (filter `DSigma_lensing`, sim family `FLAMINGO_L1_m9`; `{tracer}_alpha`,
`{tracer}_c_over_full` with `_err`, `{tracer}_dchi2_M0_M1`; `calibrated`, `lensing_consistent`, `hod_calibrated`);
jackknife covariance, M1. Lensing: six bins `rows`, thirds `dropneg`.

- Every lensing-calibrated variant except `centrals` gives a positive y offset on `nilc-fid`: 0.29–0.71 of the full
  signal in six bins (2.9–5.8σ; `cap1e14` and, on `nilc-cib`, `hod_fit` and `cap1e14` are "marginal"), 0.42–1.13 in thirds.
  The two y maps agree in LRG 1 (section 3.10).
- The y offset and the lensing offset move together across variants: positive where the lensing's is (`lensfit`,
  `cap2e14`, `scatter0.2`), negative for `centrals` (y −0.45 ± 0.08, lensing −0.26 ± 0.06), zero for the HOD as published.
  `hod_fit` is the exception: lensing offset 0.05 ± 0.08, y offset 0.31 ± 0.10.
- The uncalibrated variants (`paper`, `hod`, `hod_wp`, `hod_nocap`) have no offset in six bins but α 0.20–0.24 and a
  lensing amplitude of 0.60–0.68: their mock galaxies are too massive at every stellar mass.
- The thirds give larger offsets than the six bins for the same variant (`lensfit`: 1.13 ± 0.17 against 0.67 ± 0.12);
  section 3.3 shows why.

### 3.2 Model comparison and goodness of fit (LRG bin 1)

| bins | variant | tracer | M0 χ²/dof (PTE) | M1 χ²/dof (PTE) | M2 χ²/dof (PTE) | M2 γ | χ²(M1) − χ²(M2) | corr(α, c) M1 |
|---|---|---|---|---|---|---|---|---|
| six | `paper` | y_fid | 19.2/5 (0.002) | 16.5/4 (0.002) | 18.4/4 (0.001) | 1.06 ± 0.07 | −1.9 | 0.64 |
| six | `paper` | lensing | 16.6/5 (0.005) | 12.8/4 (0.01) | 14.9/4 (0.005) | 1.09 ± 0.07 | −2.1 | 0.86 |
| six | `lensfit` | y_fid | 55.7/5 (1e-10) | 23.9/4 (8e-05) | 30.8/4 (3e-06) | 1.37 ± 0.09 | −6.9 | 0.78 |
| six | `lensfit` | lensing | 32.9/5 (4e-06) | 23.3/4 (0.0001) | 27.6/4 (2e-05) | 1.16 ± 0.07 | −4.3 | 0.89 |
| six | `cap2e14` | y_fid | 33.7/5 (3e-06) | 19.6/4 (0.0006) | 24.6/4 (6e-05) | 1.21 ± 0.08 | −4.9 | 0.71 |
| six | `cap2e14` | lensing | 25.1/5 (0.0001) | 17.5/4 (0.002) | 21.1/4 (0.0003) | 1.14 ± 0.07 | −3.6 | 0.88 |
| six | `centrals` | y_fid | 58.7/5 (2e-11) | 26.5/4 (3e-05) | 7.8/4 (0.1) | 0.57 ± 0.04 | 18.7 | 0.34 |
| six | `centrals` | lensing | 33.3/5 (3e-06) | 15.9/4 (0.003) | 9.3/4 (0.05) | 0.75 ± 0.05 | 6.6 | 0.71 |
| six | `hod` | y_fid | 19.7/5 (0.001) | 19.7/4 (0.0006) | 19.5/4 (0.0006) | 0.97 ± 0.06 | 0.2 | 0.59 |
| six | `hod` | lensing | 13.8/5 (0.02) | 13.6/4 (0.009) | 13.7/4 (0.008) | 0.99 ± 0.06 | −0.1 | 0.83 |
| six | `hod_fit` | y_fid | 34.3/5 (2e-06) | 25.1/4 (5e-05) | 26.9/4 (2e-05) | 1.20 ± 0.08 | −1.8 | 0.69 |
| six | `hod_fit` | lensing | 13.5/5 (0.02) | 13.0/4 (0.01) | 13.5/4 (0.009) | 1.00 ± 0.06 | −0.5 | 0.83 |
| thirds | `paper` | y_fid | 10.4/2 (0.005) | 0.1/1 (0.8) | 0.0/1 (0.9) | 1.44 ± 0.17 | 0.0 | 0.80 |
| thirds | `paper` | lensing | 9.2/2 (0.01) | 4.2/1 (0.04) | 4.9/1 (0.03) | 1.22 ± 0.11 | −0.8 | 0.93 |
| thirds | `lensfit` | y_fid | 45.0/2 (2e-10) | 0.0/1 (0.9) | 0.3/1 (0.6) | 2.17 ± 0.26 | −0.2 | 0.90 |
| thirds | `lensfit` | lensing | 20.1/2 (4e-05) | 5.9/1 (0.02) | 7.1/1 (0.008) | 1.44 ± 0.13 | −1.2 | 0.95 |
| thirds | `cap2e14` | y_fid | 24.8/2 (4e-06) | 0.1/1 (0.8) | 0.3/1 (0.6) | 1.75 ± 0.21 | −0.2 | 0.85 |
| thirds | `cap2e14` | lensing | 15.3/2 (0.0005) | 5.8/1 (0.02) | 6.8/1 (0.009) | 1.33 ± 0.12 | −1.0 | 0.94 |
| thirds | `centrals` | y_fid | 10.1/2 (0.006) | 0.3/1 (0.6) | 0.0/1 (0.9) | 0.62 ± 0.08 | 0.3 | 0.56 |
| thirds | `centrals` | lensing | 13.8/2 (0.001) | 5.5/1 (0.02) | 4.3/1 (0.04) | 0.78 ± 0.07 | 1.2 | 0.84 |
| thirds | `hod` | y_fid | 4.7/2 (0.09) | 0.0/1 (0.8) | 0.0/1 (1) | 1.28 ± 0.16 | 0.0 | 0.76 |
| thirds | `hod` | lensing | 5.3/2 (0.07) | 4.3/1 (0.04) | 4.6/1 (0.03) | 1.08 ± 0.10 | −0.3 | 0.91 |
| thirds | `hod_fit` | y_fid | 26.3/2 (2e-06) | 7.1/1 (0.008) | 1.9/1 (0.2) | 1.84 ± 0.25 | 5.2 | 0.84 |
| thirds | `hod_fit` | lensing | 3.5/2 (0.2) | 1.4/1 (0.2) | 1.9/1 (0.2) | 1.13 ± 0.10 | −0.4 | 0.92 |

Source: `$MD/full/fits.csv` (`jk_M0_chi2`, `jk_M1_chi2`, `jk_M2_chi2`, `_dof`, `_pte`, `jk_M2_gamma`, `jk_dchi2_M1_M2`,
`jk_M1_corr_alpha_c`).

- With three points M1 fits y for every variant in the table except `hod_fit` (PTE 0.008; M2 fits it, PTE 0.16); M0
  fits none of the calibrated ones.
- **With six points M1 fits y for none of the variants in the table** (PTE ≤ 0.002; the best of all fourteen variants is
  `cap1e14`, PTE 0.061), and M2 only for `centrals` (PTE 0.10). For `lensfit` the offset beats the multiplicative trend
  (χ²(M1) − χ²(M2) = −6.9; verdict "offset"); for `hod_fit` the two are close (−1.8); for `centrals` the trend wins (+18.7).
- **The six-bin lensing is not fitted well by any variant either** (over all fourteen: M0 PTE ≤ 0.034, M1 ≤ 0.049, M2
  ≤ 0.062). With `hod_fit` the lensing is fitted by α = 0.97 ± 0.04 alone (M0) with χ² 13.5 for 5 degrees of freedom: no
  offset, but no good fit.
- α and c are strongly and positively correlated (a larger α is compensated by a larger c): 0.69–0.90 in y and 0.83–0.95
  in the lensing for `lensfit`, `cap2e14` and `hod_fit`; 0.34–0.84 for `centrals`.

### 3.3 Where the misfit is: the six bins one by one

Data over simulation per mass bin (errors: data jackknife only):

| sample | variant | tracer | 0–20 | 20–40 | 40–60 | 60–80 | 80–90 | 90–100 |
|---|---|---|---|---|---|---|---|---|
| LRG 1 | `lensfit` | y_fid | 0.19 ± 0.08 | 0.14 ± 0.08 | 0.20 ± 0.07 | 0.53 ± 0.06 | 0.58 ± 0.07 | 0.53 ± 0.03 |
| LRG 1 | `lensfit` | lensing | 0.71 ± 0.12 | 0.72 ± 0.09 | 1.11 ± 0.10 | 1.17 ± 0.10 | 1.23 ± 0.11 | 1.07 ± 0.06 |
| LRG 1 | `hod_fit` | y_fid | 0.34 ± 0.15 | 0.14 ± 0.07 | 0.17 ± 0.06 | 0.48 ± 0.06 | 0.53 ± 0.06 | 0.44 ± 0.02 |
| LRG 1 | `hod_fit` | lensing | 0.92 ± 0.16 | 0.77 ± 0.10 | 1.10 ± 0.10 | 1.12 ± 0.09 | 1.14 ± 0.10 | 0.95 ± 0.05 |
| LRG 1 | `centrals` | y_fid | 1.59 ± 0.67 | 0.99 ± 0.53 | 0.95 ± 0.33 | 1.27 ± 0.15 | 0.84 ± 0.10 | 0.34 ± 0.02 |
| LRG 1 | `centrals` | lensing | 1.14 ± 0.20 | 1.06 ± 0.14 | 1.40 ± 0.13 | 1.19 ± 0.10 | 1.04 ± 0.09 | 0.77 ± 0.04 |
| LRG 2 | `lensfit` | y_fid | 0.17 ± 0.08 | 0.30 ± 0.07 | 0.37 ± 0.06 | 0.48 ± 0.05 | 0.45 ± 0.06 | 0.36 ± 0.02 |
| LRG 2 | `lensfit` | lensing | 0.57 ± 0.17 | 0.64 ± 0.15 | 1.26 ± 0.12 | 0.93 ± 0.11 | 1.19 ± 0.11 | 0.98 ± 0.07 |
| LRG 2 | `hod_fit` | y_fid | 0.16 ± 0.07 | 0.24 ± 0.06 | 0.34 ± 0.06 | 0.51 ± 0.06 | 0.47 ± 0.06 | 0.35 ± 0.02 |
| LRG 2 | `hod_fit` | lensing | 0.53 ± 0.16 | 0.61 ± 0.14 | 1.27 ± 0.12 | 0.98 ± 0.12 | 1.23 ± 0.11 | 0.96 ± 0.06 |
| LRG 2 | `centrals` | y_fid | 0.66 ± 0.30 | 0.82 ± 0.19 | 0.89 ± 0.16 | 0.88 ± 0.10 | 0.56 ± 0.07 | 0.26 ± 0.01 |
| LRG 2 | `centrals` | lensing | 0.76 ± 0.22 | 0.77 ± 0.18 | 1.36 ± 0.13 | 0.97 ± 0.12 | 1.08 ± 0.10 | 0.78 ± 0.05 |

Source: `$MD/full/fits.csv` (`data_k*`, `data_err_jk_k*`, `sim_k*`; v2 filter, six bins, FLAMINGO L1_m9).

The sums behind the LRG 1 rows:

|  | quantity | 0–20 | 20–40 | 40–60 | 60–80 | 80–90 | 90–100 | full sample |
|---|---|---|---|---|---|---|---|---|
| data | y_fid [1e-8] | 4.96 ± 2.11 | 3.92 ± 2.10 | 5.60 ± 1.97 | 16.92 ± 1.96 | 23.60 ± 2.71 | 59.37 ± 3.08 | 14.47 ± 1.07 |
| `lensfit` | y_fid [1e-8] | 26.51 | 27.54 | 28.69 | 32.13 | 40.98 | 112.79 | – |
| `hod_fit` | y_fid [1e-8] | 14.48 | 28.41 | 32.74 | 35.37 | 44.89 | 134.99 | – |
| `centrals` | y_fid [1e-8] | 3.13 | 3.97 | 5.89 | 13.32 | 28.13 | 177.06 | – |
| data | ΔΣ [M☉/pc²] | 5.88 ± 1.01 | 6.23 ± 0.81 | 10.52 ± 0.97 | 12.81 ± 1.07 | 17.41 ± 1.50 | 29.21 ± 1.61 | 11.73 ± 0.50 |
| `lensfit` | ΔΣ [M☉/pc²] | 8.29 | 8.70 | 9.45 | 10.93 | 14.10 | 27.33 | – |
| `hod_fit` | ΔΣ [M☉/pc²] | 6.41 | 8.09 | 9.55 | 11.44 | 15.28 | 30.79 | – |
| `centrals` | ΔΣ [M☉/pc²] | 5.14 | 5.90 | 7.54 | 10.78 | 16.71 | 38.03 | – |

Same source (simulation bootstrap errors in `sim_err_k*`: 0.55–1.24e-8 for y, 0.07–0.14 M☉/pc² for ΔΣ with `lensfit`).

- **In LRG bin 1 the y ratio is a step, not a line:** 0.14–0.20 in the three bins below the 60th percentile, 0.53–0.58 in
  the three above (`lensfit`). The data y is flat at 4–6e-8 across the lowest 60% while the mock is flat at 27–29e-8.
  A two-parameter model through six points with this shape gives the χ² of section 3.2.
- **The lensing has a step too, one bin lower:** 0.71–0.72 below the 40th percentile, 1.07–1.23 above (`lensfit`). The
  lensing-calibrated mock puts too much mass in the lowest 40% of LRG bin 1 and too little above. This is a property of
  the mock sample, measured without any dust.
- `hod_fit` lowers the mock's lowest bin (lensing ratio 0.92 ± 0.16) but its 20–40% bin is still at 0.77 ± 0.10. Its
  simulated y jumps from 14.5e-8 (0–20%) to 28.4e-8 (20–40%), unlike `lensfit` (26.5 to 27.5e-8); in LRG 2 its simulated y
  is not monotonic (23.0, 29.0, 26.7e-8 for the first three bins; `fits.csv`). This shape of the HOD mock is not checked
  here (one guess: the satellite proxy of S71).
- LRG bin 2 has the same low tail in the lensing (0.57 ± 0.17 and 0.64 ± 0.15 below the 40th percentile) but its y ratio
  rises gradually (0.17, 0.30, 0.37, 0.48) and falls in the two top bins (0.45, 0.36).

### 3.4 The other simulations (LRG bin 1)

Range over FLAMINGO L1_m9, fgas−8σ, Jet fgas−4σ and TNG300-1:

| bins | variant | y_fid α | y_fid c/full | y_cib c/full | lensing α | lensing c/full | lensing_consistent per simulation |
|---|---|---|---|---|---|---|---|
| six | `paper` | 0.24 to 0.29 | 0.06 to 0.33 | 0.01 to 0.27 | 0.68 to 0.75 | 0.10 to 0.27 | TNG300-1:0,L1_m9:0,fgas-8sigma:0,Jet_fgas-4sigma:0 |
| six | `lensfit` | 0.63 to 0.77 | 0.48 to 1.25 | 0.42 to 1.16 | 1.15 to 1.53 | 0.20 to 0.54 | TNG300-1:0,L1_m9:1,fgas-8sigma:1,Jet_fgas-4sigma:1 |
| six | `mask_lensfit` | 0.64 to 0.78 | 0.43 to 1.24 | 0.37 to 1.14 | 1.15 to 1.50 | 0.19 to 0.52 | TNG300-1:0,L1_m9:1,fgas-8sigma:1,Jet_fgas-4sigma:1 |
| six | `cap2e14` | 0.72 to 0.88 | 0.27 to 0.74 | 0.22 to 0.67 | 1.14 to 1.39 | 0.17 to 0.42 | TNG300-1:0,L1_m9:1,fgas-8sigma:1,Jet_fgas-4sigma:1 |
| six | `centrals` | 0.31 to 0.37 | −0.47 to −0.38 | −0.49 to −0.40 | 0.71 to 0.77 | −0.27 to −0.23 | TNG300-1:0,L1_m9:0,fgas-8sigma:0,Jet_fgas-4sigma:0 |
| six | `hod` | 0.24 to 0.29 | −0.02 to 0.16 | −0.05 to 0.11 | 0.67 to 0.71 | 0.02 to 0.06 | TNG300-1:–,L1_m9:–,fgas-8sigma:–,Jet_fgas-4sigma:– |
| six | `hod_fit` | 0.47 to 0.54 | 0.26 to 0.41 | 0.22 to 0.36 | 0.99 to 1.04 | 0.04 to 0.05 | TNG300-1:–,L1_m9:–,fgas-8sigma:–,Jet_fgas-4sigma:– |
| thirds | `paper` | 0.29 to 0.36 | 0.32 to 0.63 | 0.27 to 0.57 | 0.74 to 0.83 | 0.16 to 0.39 | TNG300-1:0,L1_m9:0,fgas-8sigma:0,Jet_fgas-4sigma:0 |
| thirds | `lensfit` | 0.81 to 0.95 | 0.95 to 1.60 | 0.88 to 1.50 | 1.36 to 1.79 | 0.37 to 0.79 | TNG300-1:0,L1_m9:1,fgas-8sigma:1,Jet_fgas-4sigma:1 |
| thirds | `mask_lensfit` | 0.82 to 0.97 | 0.92 to 1.64 | 0.84 to 1.53 | 1.36 to 1.71 | 0.35 to 0.71 | TNG300-1:0,L1_m9:1,fgas-8sigma:1,Jet_fgas-4sigma:1 |
| thirds | `cap2e14` | 0.88 to 1.10 | 0.61 to 1.22 | 0.54 to 1.13 | 1.28 to 1.62 | 0.27 to 0.61 | TNG300-1:0,L1_m9:1,fgas-8sigma:1,Jet_fgas-4sigma:1 |
| thirds | `centrals` | 0.37 to 0.49 | −0.29 to −0.27 | −0.32 to −0.30 | 0.79 to 0.84 | −0.22 to −0.19 | TNG300-1:0,L1_m9:0,fgas-8sigma:0,Jet_fgas-4sigma:0 |
| thirds | `hod` | 0.29 to 0.38 | 0.25 to 0.34 | 0.20 to 0.28 | 0.73 to 0.78 | 0.09 to 0.14 | TNG300-1:–,L1_m9:–,fgas-8sigma:–,Jet_fgas-4sigma:– |
| thirds | `hod_fit` | 0.49 to 0.67 | 0.46 to 0.60 | 0.40 to 0.55 | 1.10 to 1.15 | 0.10 to 0.15 | TNG300-1:–,L1_m9:–,fgas-8sigma:–,Jet_fgas-4sigma:– |

Source: `$MD/full/summary.csv` (min and max over `sim_family`). TNG300-1's `lensfit` is calibrated but not
lensing-consistent (its τ).

The offset depends on the simulation as much as on the sample: with `lensfit`, six bins, c/full spans 0.48–1.25 on
`nilc-fid` over the four; with `hod_fit` 0.26–0.41 and with `centrals` −0.47 to −0.38. The lensing offset of `hod_fit` is
0.04–0.05 in every simulation.

### 3.5 LRG bins 2–4

Six bins, FLAMINGO L1_m9 (last column: the range of y_fid c/full over the four simulations):

| sample | variant | cal/cons/hod | y_fid α | y_fid c/full | y_cib c/full | lensing α | lensing c/full | Δχ²(M0−M1) y_fid | y_fid c/full, 4 sims |
|---|---|---|---|---|---|---|---|---|---|
| LRG 2 | `paper` | –/0/– | 0.26 ± 0.02 | −0.04 ± 0.10 | −0.09 ± 0.09 | 0.95 ± 0.08 | 0.19 ± 0.12 | 0.2 | −0.09 to 0.24 |
| LRG 2 | `lensfit` | 1/0/– | 0.39 ± 0.03 | 0.08 ± 0.10 | 0.02 ± 0.10 | 1.19 ± 0.10 | 0.22 ± 0.12 | 0.6 | 0.01 to 0.33 |
| LRG 2 | `mask_lensfit` | 1/0/– | 0.39 ± 0.03 | 0.05 ± 0.10 | 0.00 ± 0.10 | 1.19 ± 0.10 | 0.22 ± 0.12 | 0.3 | −0.03 to 0.32 |
| LRG 2 | `cap2e14` | 1/0/– | 0.44 ± 0.03 | 0.01 ± 0.10 | −0.04 ± 0.09 | 1.22 ± 0.10 | 0.25 ± 0.12 | 0.0 | −0.06 to 0.12 |
| LRG 2 | `cap1e14` | 1/0/– | 0.59 ± 0.04 | 0.07 ± 0.10 | 0.01 ± 0.10 | 1.40 ± 0.11 | 0.43 ± 0.13 | 0.4 | 0.05 to 0.11 |
| LRG 2 | `centrals` | 1/0/– | 0.23 ± 0.02 | −0.50 ± 0.08 | −0.53 ± 0.07 | 0.81 ± 0.07 | −0.19 ± 0.09 | 42.7 | −0.52 to −0.50 |
| LRG 2 | `hod` | –/–/– | 0.32 ± 0.02 | 0.02 ± 0.10 | −0.04 ± 0.10 | 1.06 ± 0.09 | 0.17 ± 0.12 | 0.0 | 0.02 to 0.35 |
| LRG 2 | `hod_fit` | 1/–/1 | 0.37 ± 0.03 | 0.09 ± 0.11 | 0.04 ± 0.10 | 1.16 ± 0.10 | 0.18 ± 0.12 | 0.7 | 0.09 to 0.40 |
| LRG 3 | `paper` | –/0/– | 0.29 ± 0.03 | −0.06 ± 0.13 | −0.09 ± 0.12 | 0.66 ± 0.28 | −0.33 ± 0.32 | 0.2 | −0.09 to 0.15 |
| LRG 3 | `lensfit` | 1/0/– | 0.27 ± 0.03 | −0.07 ± 0.13 | −0.10 ± 0.12 | 0.63 ± 0.27 | −0.33 ± 0.32 | 0.3 | −0.17 to 0.09 |
| LRG 3 | `mask_lensfit` | 1/0/– | 0.28 ± 0.03 | −0.10 ± 0.13 | −0.13 ± 0.12 | 0.63 ± 0.27 | −0.34 ± 0.31 | 0.6 | −0.17 to 0.09 |
| LRG 3 | `cap2e14` | 1/0/– | 0.31 ± 0.03 | −0.09 ± 0.13 | −0.12 ± 0.12 | 0.66 ± 0.28 | −0.31 ± 0.33 | 0.5 | −0.17 to −0.08 |
| LRG 3 | `cap1e14` | 0/0/– | 0.37 ± 0.04 | −0.04 ± 0.13 | −0.07 ± 0.13 | 0.75 ± 0.31 | −0.19 ± 0.37 | 0.1 | −0.13 to 0.04 |
| LRG 3 | `centrals` | 0/0/– | 0.20 ± 0.02 | −0.49 ± 0.10 | −0.51 ± 0.10 | 0.49 ± 0.21 | −0.51 ± 0.25 | 21.8 | −0.50 to −0.47 |
| LRG 3 | `hod` | –/–/– | 0.21 ± 0.02 | −0.33 ± 0.11 | −0.35 ± 0.11 | 0.54 ± 0.22 | −0.45 ± 0.27 | 8.2 | −0.37 to −0.31 |
| LRG 3 | `hod_fit` | 1/–/1 | 0.21 ± 0.02 | −0.33 ± 0.11 | −0.36 ± 0.11 | 0.53 ± 0.22 | −0.45 ± 0.27 | 8.6 | −0.36 to −0.31 |
| LRG 4 | `paper` | –/0/– | 0.35 ± 0.06 | 0.01 ± 0.19 | −0.06 ± 0.17 | 0.86 ± 0.55 | −0.09 ± 0.61 | 0.0 | −0.05 to 0.20 |
| LRG 4 | `lensfit` | 0/0/– | 0.45 ± 0.07 | 0.08 ± 0.20 | 0.01 ± 0.18 | 1.02 ± 0.64 | −0.05 ± 0.63 | 0.2 | −0.01 to 0.25 |
| LRG 4 | `mask_lensfit` | 0/0/– | 0.45 ± 0.07 | 0.07 ± 0.20 | 0.01 ± 0.18 | 1.02 ± 0.64 | −0.05 ± 0.63 | 0.1 | −0.01 to 0.26 |
| LRG 4 | `cap2e14` | 0/0/– | 0.51 ± 0.08 | 0.06 ± 0.20 | −0.01 ± 0.18 | 1.03 ± 0.66 | −0.04 ± 0.64 | 0.1 | −0.03 to 0.13 |
| LRG 4 | `cap1e14` | 0/0/– | 0.64 ± 0.10 | 0.10 ± 0.20 | 0.03 ± 0.18 | 1.08 ± 0.72 | 0.00 ± 0.69 | 0.2 | −0.04 to 0.17 |
| LRG 4 | `centrals` | 0/0/– | 0.27 ± 0.04 | −0.45 ± 0.14 | −0.49 ± 0.13 | 0.71 ± 0.44 | −0.34 ± 0.46 | 10.0 | −0.46 to −0.44 |
| LRG 4 | `hod` | –/–/– | 0.43 ± 0.07 | −0.30 ± 0.16 | −0.34 ± 0.14 | 0.78 ± 0.56 | −0.43 ± 0.46 | 3.6 | −0.38 to −0.27 |
| LRG 4 | `hod_fit` | 0/–/0 | 0.28 ± 0.04 | −0.31 ± 0.15 | −0.35 ± 0.14 | 0.65 ± 0.44 | −0.39 ± 0.47 | 3.9 | −0.31 to −0.29 |

Thirds:

| sample | variant | cal/cons/hod | y_fid α | y_fid c/full | y_cib c/full | lensing α | lensing c/full | Δχ²(M0−M1) y_fid | y_fid c/full, 4 sims |
|---|---|---|---|---|---|---|---|---|---|
| LRG 2 | `paper` | –/0/– | 0.31 ± 0.03 | 0.12 ± 0.12 | 0.03 ± 0.11 | 1.05 ± 0.13 | 0.35 ± 0.17 | 1.0 | 0.08 to 0.67 |
| LRG 2 | `lensfit` | 1/0/– | 0.44 ± 0.04 | 0.22 ± 0.13 | 0.13 ± 0.12 | 1.30 ± 0.17 | 0.36 ± 0.18 | 3.0 | 0.22 to 0.42 |
| LRG 2 | `mask_lensfit` | 1/0/– | 0.45 ± 0.04 | 0.20 ± 0.13 | 0.11 ± 0.12 | 1.28 ± 0.16 | 0.35 ± 0.18 | 2.6 | 0.18 to 0.42 |
| LRG 2 | `cap2e14` | 1/0/– | 0.51 ± 0.05 | 0.15 ± 0.12 | 0.07 ± 0.12 | 1.31 ± 0.17 | 0.37 ± 0.18 | 1.6 | 0.13 to 0.25 |
| LRG 2 | `cap1e14` | 1/0/– | 0.62 ± 0.06 | 0.13 ± 0.12 | 0.04 ± 0.12 | 1.43 ± 0.18 | 0.50 ± 0.19 | 1.1 | 0.13 to 0.23 |
| LRG 2 | `centrals` | 1/0/– | 0.28 ± 0.03 | −0.40 ± 0.09 | −0.44 ± 0.08 | 0.91 ± 0.11 | −0.05 ± 0.13 | 21.4 | −0.41 to −0.38 |
| LRG 2 | `hod` | –/–/– | 0.41 ± 0.04 | 0.29 ± 0.14 | 0.19 ± 0.13 | 1.22 ± 0.16 | 0.39 ± 0.19 | 4.5 | 0.29 to 0.68 |
| LRG 2 | `hod_fit` | 1/–/1 | 0.47 ± 0.04 | 0.37 ± 0.14 | 0.26 ± 0.13 | 1.34 ± 0.18 | 0.41 ± 0.19 | 6.8 | 0.37 to 0.88 |
| LRG 3 | `paper` | –/0/– | 0.33 ± 0.05 | 0.06 ± 0.18 | 0.01 ± 0.16 | 0.70 ± 0.38 | −0.28 ± 0.38 | 0.1 | 0.06 to 0.13 |
| LRG 3 | `lensfit` | 1/0/– | 0.31 ± 0.05 | 0.04 ± 0.17 | −0.01 ± 0.16 | 0.69 ± 0.37 | −0.28 ± 0.39 | 0.0 | −0.06 to 0.08 |
| LRG 3 | `mask_lensfit` | 1/0/– | 0.31 ± 0.05 | −0.02 ± 0.17 | −0.06 ± 0.16 | 0.68 ± 0.36 | −0.29 ± 0.38 | 0.0 | −0.06 to 0.05 |
| LRG 3 | `cap2e14` | 1/0/– | 0.34 ± 0.05 | −0.01 ± 0.17 | −0.06 ± 0.16 | 0.71 ± 0.38 | −0.26 ± 0.40 | 0.0 | −0.09 to 0.04 |
| LRG 3 | `cap1e14` | 0/0/– | 0.38 ± 0.06 | −0.02 ± 0.17 | −0.07 ± 0.16 | 0.74 ± 0.40 | −0.20 ± 0.43 | 0.0 | −0.07 to 0.05 |
| LRG 3 | `centrals` | 0/0/– | 0.23 ± 0.04 | −0.43 ± 0.12 | −0.45 ± 0.11 | 0.53 ± 0.29 | −0.48 ± 0.29 | 13.3 | −0.44 to −0.41 |
| LRG 3 | `hod` | –/–/– | 0.24 ± 0.04 | −0.28 ± 0.13 | −0.31 ± 0.13 | 0.57 ± 0.30 | −0.42 ± 0.31 | 4.2 | −0.32 to −0.24 |
| LRG 3 | `hod_fit` | 1/–/1 | 0.23 ± 0.04 | −0.28 ± 0.13 | −0.31 ± 0.13 | 0.56 ± 0.29 | −0.42 ± 0.31 | 4.3 | −0.32 to −0.24 |
| LRG 4 | `paper` | –/0/– | 0.42 ± 0.08 | 0.19 ± 0.25 | 0.11 ± 0.22 | 0.76 ± 0.68 | −0.18 ± 0.75 | 0.6 | 0.17 to 0.26 |
| LRG 4 | `lensfit` | 0/0/– | 0.54 ± 0.10 | 0.29 ± 0.26 | 0.21 ± 0.24 | 0.92 ± 0.81 | −0.12 ± 0.78 | 1.2 | 0.24 to 0.36 |
| LRG 4 | `mask_lensfit` | 0/0/– | 0.56 ± 0.11 | 0.29 ± 0.26 | 0.21 ± 0.24 | 0.93 ± 0.81 | −0.12 ± 0.78 | 1.2 | 0.22 to 0.34 |
| LRG 4 | `cap2e14` | 0/0/– | 0.61 ± 0.12 | 0.25 ± 0.26 | 0.17 ± 0.23 | 0.93 ± 0.82 | −0.11 ± 0.79 | 0.9 | 0.19 to 0.31 |
| LRG 4 | `cap1e14` | 0/0/– | 0.75 ± 0.14 | 0.27 ± 0.26 | 0.19 ± 0.23 | 0.93 ± 0.86 | −0.12 ± 0.82 | 1.1 | 0.15 to 0.34 |
| LRG 4 | `centrals` | 0/0/– | 0.34 ± 0.07 | −0.35 ± 0.17 | −0.39 ± 0.15 | 0.63 ± 0.57 | −0.39 ± 0.57 | 4.4 | −0.37 to −0.34 |
| LRG 4 | `hod` | –/–/– | 0.47 ± 0.09 | −0.25 ± 0.17 | −0.30 ± 0.16 | 0.68 ± 0.65 | −0.48 ± 0.52 | 2.1 | −0.32 to −0.22 |
| LRG 4 | `hod_fit` | 0/–/0 | 0.32 ± 0.06 | −0.22 ± 0.18 | −0.27 ± 0.16 | 0.56 ± 0.53 | −0.45 ± 0.54 | 1.6 | −0.22 to −0.19 |

Source: `$MD/full/summary.csv` (as in 3.1). Lensing thirds: `all_mass` (no `dropneg` tables for LRG 2–4).

Goodness of fit:

| sample | bins | variant | y_fid M1 χ²/dof (PTE) | corr(α, c) | lensing M0 χ²/dof (PTE) | lensing M1 χ²/dof (PTE) |
|---|---|---|---|---|---|---|
| LRG 2 | six | `lensfit` | 14.2/4 (0.0067) | 0.76 | 22.1/5 (0.00049) | 18.8/4 (0.00088) |
| LRG 2 | six | `hod_fit` | 22.6/4 (0.00016) | 0.77 | 28.5/5 (2.9e-05) | 26.2/4 (2.9e-05) |
| LRG 2 | thirds | `lensfit` | 2.4/1 (0.12) | 0.85 | 13.0/2 (0.0015) | 8.9/1 (0.0029) |
| LRG 2 | thirds | `hod_fit` | 4.2/1 (0.041) | 0.88 | 17.6/2 (0.00015) | 12.9/1 (0.00033) |
| LRG 3 | six | `lensfit` | 5.7/4 (0.22) | 0.71 | 2.8/5 (0.74) | 1.7/4 (0.8) |
| LRG 3 | six | `hod_fit` | 5.0/4 (0.28) | 0.58 | 4.3/5 (0.51) | 1.4/4 (0.84) |
| LRG 3 | thirds | `lensfit` | 0.1/1 (0.78) | 0.85 | 1.6/2 (0.45) | 1.1/1 (0.3) |
| LRG 3 | thirds | `hod_fit` | 0.0/1 (0.92) | 0.73 | 2.8/2 (0.25) | 1.0/1 (0.33) |
| LRG 4 | six | `lensfit` | 4.7/4 (0.32) | 0.81 | 2.4/5 (0.78) | 2.4/4 (0.65) |
| LRG 4 | six | `hod_fit` | 3.6/4 (0.46) | 0.64 | 3.5/5 (0.62) | 2.8/4 (0.58) |
| LRG 4 | thirds | `lensfit` | 4.6/1 (0.032) | 0.89 | 0.6/2 (0.74) | 0.6/1 (0.45) |
| LRG 4 | thirds | `hod_fit` | 3.4/1 (0.065) | 0.75 | 1.5/2 (0.48) | 0.8/1 (0.38) |

Source: `$MD/full/fits.csv`.

- **With `lensfit` the y offset is zero within errors in LRG bins 2–4** (six bins 0.08 ± 0.10, −0.07 ± 0.13, 0.08 ± 0.20;
  thirds 0.22 ± 0.13, 0.04 ± 0.17, 0.29 ± 0.26), with α 0.39, 0.27, 0.45 (six bins).
- `centrals` gives a negative offset in every bin; `hod` and `hod_fit` a negative one in LRG 3 (six bins −0.33 ± 0.11).
- The LRG 2 lensing fits no variant in six bins (M0 χ² 17.3–28.7 for 5 degrees of freedom over the fourteen variants,
  PTE ≤ 0.004; `fits.csv`) and has a 1.8σ positive offset with `lensfit` (0.22 ± 0.12). The LRG 3 and 4 lensing α carries
  errors of 0.21–0.87 (`fits.csv`, `jk_M1_alpha_err`): these samples do not constrain the mock's mass dependence.
- None of the LRG 2–4 variants is `lensing_consistent` (the τ criterion, 1.6); `lensfit` is `calibrated` for LRG 2 and 3,
  not for LRG 4; `hod_fit` is `hod_calibrated` for LRG 2 and 3, not for LRG 4.

### 3.6 The lensing per radial bin (six bins)

M1 c/full of the lensing in each outer lensing bin alone (in brackets: M0 χ² for 5 degrees of freedom):

| sample | variant | 2.875′ | 3.5′ | 4.125′ | 4.75′ | 5.375′ | 6′ |
|---|---|---|---|---|---|---|---|
| LRG 1 | `lensfit` | 0.19 ± 0.13 (20.5/5) | 0.02 ± 0.15 (2.5/5) | 0.65 ± 0.22 (16.9/5) | 0.20 ± 0.23 (3.1/5) | 0.48 ± 0.30 (4.8/5) | 0.02 ± 0.22 (9.0/5) |
| LRG 1 | `hod_fit` | 0.00 ± 0.11 (14.9/5) | −0.13 ± 0.14 (2.1/5) | 0.33 ± 0.19 (9.3/5) | −0.05 ± 0.19 (1.4/5) | 0.18 ± 0.24 (2.5/5) | −0.19 ± 0.18 (9.2/5) |
| LRG 2 | `lensfit` | 0.12 ± 0.16 (9.7/5) | 0.57 ± 0.26 (10.7/5) | 0.02 ± 0.25 (1.1/5) | −0.04 ± 0.31 (8.1/5) | 0.95 ± 0.45 (8.2/5) | −0.39 ± 0.39 (9.5/5) |
| LRG 2 | `hod_fit` | 0.09 ± 0.16 (13.1/5) | 0.54 ± 0.26 (12.9/5) | 0.00 ± 0.25 (1.7/5) | −0.07 ± 0.30 (8.5/5) | 0.87 ± 0.43 (8.1/5) | −0.44 ± 0.38 (10.0/5) |

Source: `$MD/full/lensing_bins.csv` (`jk_M1_c_over_full`, `jk_M1_c_over_full_err`, `jk_M0_chi2`; FLAMINGO L1_m9).

In LRG bin 1 the `lensfit` lensing offset comes mostly from R0 = 4.125′ (0.65 ± 0.22; Δχ²(M0 − M1) 8.5); the other five
bins are within 1.6σ of zero. The M0 χ² is largest at 2.875′ (20.5 and 14.9 for `lensfit` and `hod_fit`) and 4.125′ (16.9,
9.3).

### 3.7 τ

| sample | bins | variant | α (catalogue mean) | c/full (catalogue mean) | α (subset mean) | c/full (subset mean) | Δχ²(M0−M1), catalogue mean | verdict |
|---|---|---|---|---|---|---|---|---|
| LRG 1 | six | `lensfit` | 0.56 ± 0.40 | −0.34 ± 0.59 | 0.54 ± 0.40 | −0.36 ± 0.59 | 0.33 | no |
| LRG 1 | six | `hod_fit` | 0.50 ± 0.33 | −0.41 ± 0.53 | 0.48 ± 0.33 | −0.42 ± 0.53 | 0.60 | no |
| LRG 1 | thirds | `lensfit` | 1.00 ± 0.66 | 0.20 ± 0.86 | 0.98 ± 0.66 | 0.18 ± 0.86 | 0.05 | no |
| LRG 1 | thirds | `hod_fit` | 0.77 ± 0.51 | −0.06 ± 0.71 | 0.76 ± 0.51 | −0.07 ± 0.70 | 0.01 | no |
| LRG 2 | six | `lensfit` | −0.15 ± 0.35 | −1.87 ± 1.84 | −0.14 ± 0.35 | −1.83 ± 1.85 | 1.02 | no |
| LRG 2 | six | `hod_fit` | −0.11 ± 0.35 | −1.69 ± 1.85 | −0.10 ± 0.35 | −1.65 ± 1.85 | 0.83 | no |
| LRG 2 | thirds | `lensfit` | 0.23 ± 0.46 | −0.04 ± 2.35 | 0.23 ± 0.46 | −0.03 ± 2.35 | 0.00 | no |
| LRG 2 | thirds | `hod_fit` | 0.33 ± 0.49 | 0.44 ± 2.49 | 0.33 ± 0.49 | 0.45 ± 2.49 | 0.03 | no |
| LRG 3 | six | `lensfit` | −0.22 ± 0.41 | −1.46 ± 0.83 | −0.24 ± 0.41 | −1.48 ± 0.83 | 3.05 | no |
| LRG 3 | six | `hod_fit` | −0.18 ± 0.34 | −1.39 ± 0.72 | −0.20 ± 0.34 | −1.41 ± 0.72 | 3.74 | no |
| LRG 3 | thirds | `lensfit` | 0.17 ± 0.59 | −0.72 ± 1.14 | 0.15 ± 0.59 | −0.74 ± 1.14 | 0.40 | no |
| LRG 3 | thirds | `hod_fit` | 0.13 ± 0.47 | −0.78 ± 0.94 | 0.12 ± 0.47 | −0.80 ± 0.94 | 0.69 | no |
| LRG 4 | six | `lensfit` | 0.41 ± 0.72 | −0.44 ± 1.58 | 0.35 ± 0.72 | −0.56 ± 1.58 | 0.08 | no |
| LRG 4 | six | `hod_fit` | 0.39 ± 0.50 | −0.47 ± 1.22 | 0.34 ± 0.50 | −0.55 ± 1.22 | 0.15 | no |
| LRG 4 | thirds | `lensfit` | 0.90 ± 0.94 | 0.64 ± 2.02 | 0.85 ± 0.94 | 0.54 ± 2.02 | 0.10 | no |
| LRG 4 | thirds | `hod_fit` | 0.69 ± 0.62 | 0.25 ± 1.46 | 0.66 ± 0.62 | 0.19 ± 1.46 | 0.03 | no |

Source: `$MD/full/summary.csv` (`tau_catalogue_mean_*`, `tau_subset_mean_*`, `offset_in_tau_catalogue_mean`).

The α errors are 0.33–0.94 for these rows (0.17–1.11 over every row of the v2 filter in the table), and c/full errors 0.5–2.5:
**τ cannot distinguish an offset from no offset**, nor test the mock's mass dependence. The two mean-velocity
conventions agree to well within the errors. LRG 2's kSZ profile falls to zero beyond about 4′ and its τ sums are flagged
unreliable (the quick config's `sample_flags`; `docs/tsz_amplitude_checks.md`, section 4).

### 3.8 The three-band y

| sample | bins | variant | L1six α | L1six c/full | Δχ²(M0−M1) | L1free_outer6 α | L1free_outer6 c/full |
|---|---|---|---|---|---|---|---|
| LRG 1 | six | `lensfit` | 0.67 ± 0.07 | 0.81 ± 0.22 | 13.6 | 0.63 ± 0.07 | 0.62 ± 0.21 |
| LRG 1 | six | `hod_fit` | 0.51 ± 0.05 | 0.46 ± 0.19 | 5.8 | 0.47 ± 0.05 | 0.23 ± 0.18 |
| LRG 1 | thirds | `lensfit` | 0.86 ± 0.11 | 1.35 ± 0.32 | 18.5 | 0.78 ± 0.11 | 1.02 ± 0.31 |
| LRG 1 | thirds | `hod_fit` | 0.62 ± 0.08 | 0.79 ± 0.25 | 9.9 | 0.56 ± 0.08 | 0.50 ± 0.25 |
| LRG 2 | six | `lensfit` | 0.41 ± 0.05 | 0.11 ± 0.16 | 0.5 | 0.41 ± 0.05 | 0.27 ± 0.19 |
| LRG 2 | six | `hod_fit` | 0.39 ± 0.04 | 0.12 ± 0.16 | 0.6 | 0.40 ± 0.05 | 0.28 ± 0.19 |
| LRG 2 | thirds | `lensfit` | 0.42 ± 0.07 | 0.06 ± 0.19 | 0.1 | 0.44 ± 0.07 | 0.30 ± 0.23 |
| LRG 2 | thirds | `hod_fit` | 0.45 ± 0.08 | 0.19 ± 0.21 | 0.8 | 0.47 ± 0.08 | 0.45 ± 0.25 |
| LRG 3 | six | `lensfit` | 0.29 ± 0.05 | −0.15 ± 0.22 | 0.4 | 0.29 ± 0.05 | −0.16 ± 0.23 |
| LRG 3 | six | `hod_fit` | 0.22 ± 0.04 | −0.42 ± 0.19 | 4.7 | 0.22 ± 0.04 | −0.42 ± 0.20 |
| LRG 3 | thirds | `lensfit` | 0.30 ± 0.08 | −0.04 ± 0.30 | 0.0 | 0.29 ± 0.08 | −0.12 ± 0.30 |
| LRG 3 | thirds | `hod_fit` | 0.22 ± 0.06 | −0.34 ± 0.23 | 2.1 | 0.21 ± 0.06 | −0.39 ± 0.23 |
| LRG 4 | six | `lensfit` | 0.40 ± 0.12 | −0.22 ± 0.31 | 0.5 | 0.44 ± 0.12 | −0.12 ± 0.30 |
| LRG 4 | six | `hod_fit` | 0.25 ± 0.07 | −0.54 ± 0.25 | 4.8 | 0.28 ± 0.07 | −0.47 ± 0.24 |
| LRG 4 | thirds | `lensfit` | 0.62 ± 0.18 | 0.33 ± 0.43 | 0.6 | 0.62 ± 0.18 | 0.35 ± 0.43 |
| LRG 4 | thirds | `hod_fit` | 0.36 ± 0.11 | −0.22 ± 0.30 | 0.6 | 0.36 ± 0.11 | −0.20 ± 0.29 |

Source: `$MD/full/summary.csv` (`L1six_*`, `L1free_outer6_*`).

The three-band y follows the y maps: in LRG bin 1 an offset with `lensfit` (0.81 ± 0.22, six bins) and `hod_fit`
(0.46 ± 0.19), none in LRG 2–4 with `lensfit`. Each mass bin's three-band fit inverts a 27 × 27 band covariance with
condition number 2.7e7–5.1e7 (`l1_fits.csv`, `cond_C`, LRG 1, v2 filter), the range at which the joint β fits of
`docs/tsz_followup_checks.md` (section 2, about 2e7) were blanked; the lowest LRG 1 six-bin y is −1.0e-8 on this route
(`y_sum_outer`), and with β free four of the six LRG 1 bins end at a grid edge (`free_at_grid_edge`). The three-band rows
are secondary to the y maps here.

### 3.9 Each band alone, and the band decomposition

Each band alone (`T:<band>`), T_b,k = A_b S_k − c_b in μK, six bins, v2 filter, FLAMINGO L1_m9; A/a is the fitted response
over the tSZ response a_b (comparable to α):

| sample | variant | A/a, f090 | c [μK], f090 | A/a, f150 | c [μK], f150 | A/a, f220 | c [μK], f220 |
|---|---|---|---|---|---|---|---|
| LRG 1 | `lensfit` | 0.71 | −0.67 ± 0.15 | 0.76 | −0.78 ± 0.15 | 18.33 | −0.99 ± 0.23 |
| LRG 1 | `hod_fit` | 0.55 | −0.46 ± 0.13 | 0.61 | −0.66 ± 0.13 | 12.37 | −1.07 ± 0.21 |
| LRG 2 | `lensfit` | 0.37 | −0.14 ± 0.11 | 0.31 | −0.23 ± 0.11 | 5.75 | −1.15 ± 0.17 |
| LRG 2 | `hod_fit` | 0.35 | −0.13 ± 0.11 | 0.27 | −0.22 ± 0.11 | 7.90 | −1.12 ± 0.17 |
| LRG 3 | `lensfit` | 0.31 | −0.02 ± 0.12 | 0.29 | −0.17 ± 0.12 | 1.24 | −0.82 ± 0.18 |
| LRG 3 | `hod_fit` | 0.24 | 0.11 ± 0.11 | 0.22 | −0.10 ± 0.11 | 0.44 | −0.83 ± 0.16 |
| LRG 4 | `lensfit` | 0.45 | 0.02 ± 0.21 | 0.41 | −0.11 ± 0.21 | 32.60 | −0.32 ± 0.32 |
| LRG 4 | `hod_fit` | 0.28 | 0.22 ± 0.16 | 0.25 | 0.01 ± 0.17 | 21.45 | −0.43 ± 0.25 |

Source: `$MD/full/fits.csv` (tracers `T:f090`, `T:f150`, `T:f220`; `jk_M1_A_over_a`, `jk_M1_c`, `jk_M1_c_err`). At 220 GHz
a_b is small (3.76e4 μK per unit y against −4.23e6 at 90 GHz), so A/a there is not a tSZ amplitude; the 220 GHz offset is
−0.32 to −1.15 μK (data above the scaled simulation), the 90 and 150 GHz offsets are negative in LRG 1 (−0.46 to
−0.78 μK: less decrement than the scaled simulation) and within 2.1σ of zero in LRG 2–4 (the largest: LRG 2 at 150 GHz). The band decomposition
fits the three bands jointly with one α:

| filter | sample | bins | variant | α | c_y [1e-8] | c_y / full (three-band y) | D [μK] | D / full T220 | χ² (1 dof) | Δχ² D = 0 | Δχ² c_y = 0 | PTE offsets = 0 | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| v2 filter | LRG 1 | six | `lensfit` | 0.73 ± 0.06 | 14.51 ± 2.83 | 1.03 | 1.22 ± 0.13 | 0.97 | 0.49 | 82.6 | 26.3 | 5e-19 | mixed |
| v2 filter | LRG 1 | six | `hod_fit` | 0.55 ± 0.04 | 8.91 ± 2.53 | 0.63 | 1.21 ± 0.13 | 0.97 | 1.28 | 82.2 | 12.4 | 6e-18 | mixed |
| v2 filter | LRG 1 | thirds | `lensfit` | 0.85 ± 0.09 | 18.78 ± 4.21 | 1.34 | 1.23 ± 0.14 | 0.98 | 1.37 | 82.6 | 19.9 | 9e-19 | mixed |
| v2 filter | LRG 1 | thirds | `hod_fit` | 0.62 ± 0.07 | 10.89 ± 3.47 | 0.77 | 1.24 ± 0.14 | 0.99 | 1.85 | 83.5 | 9.8 | 2e-18 | mixed |
| v2 filter | LRG 2 | six | `lensfit` | 0.41 ± 0.04 | −0.13 ± 2.24 | −0.01 | 1.15 ± 0.12 | 0.96 | 9.71 | 96.1 | 0.0 | 3e-27 | dust-like |
| v2 filter | LRG 2 | six | `hod_fit` | 0.40 ± 0.04 | 0.44 ± 2.28 | 0.03 | 1.16 ± 0.12 | 0.97 | 9.43 | 96.8 | 0.0 | 1e-26 | dust-like |
| v2 filter | LRG 3 | six | `lensfit` | 0.32 ± 0.04 | −1.32 ± 2.48 | −0.12 | 0.78 ± 0.13 | 0.88 | 0.03 | 36.6 | 0.3 | 2e-11 | dust-like |
| v2 filter | LRG 3 | six | `hod_fit` | 0.24 ± 0.03 | −4.67 ± 2.21 | −0.43 | 0.78 ± 0.13 | 0.88 | 0.02 | 36.7 | 4.5 | 8e-17 | mixed |
| v2 filter | LRG 4 | six | `lensfit` | 0.55 ± 0.10 | 0.18 ± 3.99 | 0.01 | 0.63 ± 0.19 | 0.88 | 0.44 | 10.5 | 0.0 | 0.004 | dust-like |
| v2 filter | LRG 4 | six | `hod_fit` | 0.35 ± 0.07 | −5.61 ± 3.30 | −0.42 | 0.64 ± 0.19 | 0.89 | 0.42 | 10.7 | 2.9 | 7e-06 | dust-like |
| hole 1.96′ | LRG 1 | six | `lensfit` | 1.14 ± 0.12 | 13.01 ± 2.65 | 1.56 | 0.32 ± 0.10 | 0.91 | 0.05 | 10.1 | 24.1 | 3e-06 | mixed |
| hole 1.96′ | LRG 1 | six | `hod_fit` | 0.86 ± 0.09 | 8.40 ± 2.23 | 1.01 | 0.34 ± 0.10 | 0.94 | 0.36 | 10.9 | 14.2 | 0.0002 | mixed |
| hole 1.96′ | LRG 1 | thirds | `lensfit` | 1.34 ± 0.21 | 16.65 ± 4.14 | 2.00 | 0.33 ± 0.10 | 0.94 | 0.14 | 10.6 | 16.1 | 6e-05 | mixed |
| hole 1.96′ | LRG 1 | thirds | `hod_fit` | 0.95 ± 0.15 | 9.90 ± 3.16 | 1.19 | 0.35 ± 0.10 | 0.97 | 0.56 | 11.3 | 9.8 | 0.0007 | mixed |
| hole 1.96′ | LRG 2 | six | `lensfit` | 0.75 ± 0.13 | 1.69 ± 2.10 | 0.22 | 0.38 ± 0.09 | 1.00 | 2.55 | 17.2 | 0.6 | 0.0002 | dust-like |
| hole 1.96′ | LRG 2 | six | `hod_fit` | 0.75 ± 0.13 | 1.88 ± 2.16 | 0.25 | 0.39 ± 0.09 | 1.00 | 2.64 | 17.4 | 0.8 | 0.0002 | dust-like |
| hole 1.96′ | LRG 3 | six | `lensfit` | 0.70 ± 0.16 | 1.66 ± 2.48 | 0.34 | 0.13 ± 0.10 | 0.82 | 0.00 | 1.7 | 0.4 | 0.6 | none |
| hole 1.96′ | LRG 3 | six | `hod_fit` | 0.50 ± 0.12 | −1.39 ± 1.96 | −0.28 | 0.13 ± 0.10 | 0.82 | 0.01 | 1.7 | 0.5 | 0.2 | none |
| hole 1.96′ | LRG 4 | six | `lensfit` | 0.56 ± 0.37 | −4.17 ± 4.10 | −0.51 | 0.07 ± 0.14 | 1.08 | 0.51 | 0.2 | 1.0 | 0.5 | none |
| hole 1.96′ | LRG 4 | six | `hod_fit` | 0.36 ± 0.23 | −6.35 ± 2.92 | −0.78 | 0.07 ± 0.14 | 1.10 | 0.54 | 0.3 | 4.7 | 0.03 | tSZ-like |
| hole 2.59′ | LRG 1 | six | `lensfit` | 1.26 ± 0.22 | 9.69 ± 2.57 | 2.09 | 0.22 ± 0.08 | 1.03 | 0.19 | 7.4 | 14.2 | 0.0005 | mixed |
| hole 2.59′ | LRG 1 | six | `hod_fit` | 0.94 ± 0.16 | 6.40 ± 2.07 | 1.38 | 0.22 ± 0.08 | 1.04 | 0.41 | 7.5 | 9.6 | 0.004 | mixed |
| hole 2.59′ | LRG 1 | thirds | `lensfit` | 1.36 ± 0.34 | 10.45 ± 3.80 | 2.25 | 0.21 ± 0.08 | 1.00 | 0.11 | 7.0 | 7.6 | 0.006 | mixed |
| hole 2.59′ | LRG 1 | thirds | `hod_fit` | 0.96 ± 0.24 | 6.25 ± 2.78 | 1.35 | 0.22 ± 0.08 | 1.02 | 0.30 | 7.3 | 5.1 | 0.02 | mixed |
| hole 2.59′ | LRG 2 | six | `lensfit` | 1.03 ± 0.25 | 2.10 ± 2.02 | 0.41 | 0.29 ± 0.07 | 0.95 | 1.93 | 16.2 | 1.1 | 0.0004 | dust-like |
| hole 2.59′ | LRG 2 | six | `hod_fit` | 1.03 ± 0.25 | 2.03 ± 2.02 | 0.39 | 0.29 ± 0.07 | 0.95 | 1.92 | 16.1 | 1.0 | 0.0004 | dust-like |
| hole 2.59′ | LRG 3 | six | `lensfit` | 0.99 ± 0.36 | 2.69 ± 2.48 | 0.84 | 0.11 ± 0.08 | 0.92 | 0.53 | 1.7 | 1.2 | 0.4 | none |
| hole 2.59′ | LRG 3 | six | `hod_fit` | 0.71 ± 0.25 | 0.25 ± 1.71 | 0.08 | 0.10 ± 0.08 | 0.90 | 0.48 | 1.7 | 0.0 | 0.5 | none |
| hole 2.59′ | LRG 4 | six | `lensfit` | 0.31 ± 0.71 | −4.40 ± 4.18 | −0.76 | 0.08 ± 0.11 | 1.20 | 0.01 | 0.5 | 1.1 | 0.5 | none |
| hole 2.59′ | LRG 4 | six | `hod_fit` | 0.20 ± 0.43 | −5.08 ± 2.74 | −0.88 | 0.08 ± 0.11 | 1.20 | 0.01 | 0.5 | 3.4 | 0.08 | none |

Source: `$MD/full/summary.csv` (`bands_alpha`, `bands_c_y`, `bands_c_y_over_full_L1six`, `bands_D_uK`, `bands_D_err_uK`,
`bands_D_over_full_f220`, `bands_dec_chi2`, `bands_dchi2_tsz_only`, `bands_dchi2_dust_only`, `bands_pte_offsets_zero`,
`offset_spectrum`); FLAMINGO L1_m9. Rows of the central-hole filters belong to section 4.

- **D is the same for every variant and equals 0.88–0.99 of the full sample's 220 GHz sum** (v2 filter). The 220 GHz
  signal is nearly the same in every mass bin (the joint band fit, in which the 220 GHz band is almost a constant, has
  χ² 23.4 for 14 degrees of freedom in LRG 1; section 1.4), so it is almost entirely "offset": D measures it, not a
  property of the mock.
- **LRG bin 1: "mixed".** Removing the dust part costs Δχ² 82–83; removing the tSZ-shaped part costs 26.3 (`lensfit`,
  six bins), 19.9 (thirds), 12.4 and 9.8 (`hod_fit`). The tSZ-shaped part c_y is 1.03 of the full three-band y with
  `lensfit` and 0.63 with `hod_fit` (six bins).
- **LRG bins 2–4: "dust-like".** c_y is consistent with zero with `lensfit` (−0.13 ± 2.24e-8, −1.32 ± 2.48e-8,
  0.18 ± 3.99e-8, six bins) and removing it costs Δχ² ≤ 0.3. LRG 2's decomposition fits poorly: χ² 9.4–9.7 for 1 degree of
  freedom (six bins), so its three offsets are not described by tSZ plus this dust spectrum.
- In LRG bin 3 with `hod_fit` c_y is negative (−4.67 ± 2.21e-8), as its y offset (section 3.5).

### 3.10 Does the offset differ between the y maps?

The signed ratio (c(fid) − c(cib)) / σ, σ the jackknife error of the difference (linearised at the fitted C_eff, both maps
on the same patches, simulation error left out; positive: the fiducial map has the larger offset; verdict "yes" at ≥ 2):

| filter | sample | six, `lensfit` | six, `hod_fit` | thirds, `lensfit` | thirds, `hod_fit` | verdict (six, `lensfit`) |
|---|---|---|---|---|---|---|
| v2 filter | LRG 1 | 1.4 | 2.4 | 0.3 | 1.0 | no |
| v2 filter | LRG 2 | 4.0 | 3.7 | 4.8 | 4.6 | yes |
| v2 filter | LRG 3 | 2.4 | 3.5 | 2.1 | 3.2 | yes |
| v2 filter | LRG 4 | 2.8 | 4.4 | 1.7 | 3.2 | yes |
| hole 1.96′ | LRG 1 | −5.5 | −6.4 | −4.3 | −5.7 | yes |
| hole 1.96′ | LRG 2 | −1.8 | −1.8 | −1.8 | −1.6 | no |
| hole 1.96′ | LRG 3 | −3.1 | −4.0 | −2.3 | −3.3 | yes |
| hole 1.96′ | LRG 4 | −0.4 | −1.2 | −0.3 | −1.1 | no |
| hole 2.59′ | LRG 1 | −2.7 | −4.0 | −2.4 | −3.4 | yes |
| hole 2.59′ | LRG 2 | −0.3 | −0.2 | −1.2 | −1.1 | no |
| hole 2.59′ | LRG 3 | −1.3 | −1.9 | −1.2 | −1.8 | no |
| hole 2.59′ | LRG 4 | −0.2 | −1.0 | −1.4 | −1.9 | no |

Source: `$MD/full/summary.csv` (`offset_y_maps_nsigma`, `offset_differs_between_y_maps`).

The offsets themselves, in units of 1e-8 (six bins):

| filter | sample | variant | c, nilc-fid [1e-8] | c, nilc-cib [1e-8] | full, nilc-fid [1e-8] | full, nilc-cib [1e-8] |
|---|---|---|---|---|---|---|
| v2 filter | LRG 1 | `lensfit` | 9.65 ± 1.73 | 9.36 ± 1.76 | 14.47 ± 1.07 | 15.54 ± 1.08 |
| v2 filter | LRG 1 | `hod_fit` | 4.54 ± 1.50 | 4.11 ± 1.53 | 14.47 ± 1.07 | 15.54 ± 1.08 |
| v2 filter | LRG 2 | `lensfit` | 1.00 ± 1.35 | 0.27 ± 1.37 | 13.04 ± 0.86 | 13.96 ± 0.88 |
| v2 filter | LRG 2 | `hod_fit` | 1.19 ± 1.38 | 0.50 ± 1.40 | 13.04 ± 0.86 | 13.96 ± 0.88 |
| v2 filter | LRG 3 | `lensfit` | −0.74 ± 1.39 | −1.17 ± 1.41 | 10.65 ± 0.96 | 11.45 ± 0.96 |
| v2 filter | LRG 3 | `hod_fit` | −3.53 ± 1.20 | −4.08 ± 1.21 | 10.65 ± 0.96 | 11.45 ± 0.96 |
| v2 filter | LRG 4 | `lensfit` | 0.97 ± 2.48 | 0.17 ± 2.46 | 12.33 ± 1.44 | 13.66 ± 1.43 |
| v2 filter | LRG 4 | `hod_fit` | −3.80 ± 1.91 | −4.80 ± 1.89 | 12.33 ± 1.44 | 13.66 ± 1.43 |
| hole 1.96′ | LRG 1 | `lensfit` | 5.15 ± 1.50 | 7.64 ± 1.57 | 9.69 ± 0.79 | 8.51 ± 0.82 |
| hole 1.96′ | LRG 1 | `hod_fit` | 1.39 ± 1.22 | 3.74 ± 1.29 | 9.69 ± 0.79 | 8.51 ± 0.82 |
| hole 1.96′ | LRG 2 | `lensfit` | 0.73 ± 1.30 | 1.46 ± 1.33 | 8.28 ± 0.64 | 7.27 ± 0.65 |
| hole 1.96′ | LRG 2 | `hod_fit` | 0.83 ± 1.34 | 1.55 ± 1.37 | 8.28 ± 0.64 | 7.27 ± 0.65 |
| hole 1.96′ | LRG 3 | `lensfit` | −0.06 ± 1.34 | 1.25 ± 1.38 | 6.19 ± 0.72 | 5.01 ± 0.74 |
| hole 1.96′ | LRG 3 | `hod_fit` | −2.33 ± 1.00 | −1.07 ± 1.03 | 6.19 ± 0.72 | 5.01 ± 0.74 |
| hole 1.96′ | LRG 4 | `lensfit` | −1.21 ± 2.60 | −0.95 ± 2.55 | 7.69 ± 1.09 | 6.93 ± 1.09 |
| hole 1.96′ | LRG 4 | `hod_fit` | −4.08 ± 1.70 | −3.55 ± 1.65 | 7.69 ± 1.09 | 6.93 ± 1.09 |
| hole 2.59′ | LRG 1 | `lensfit` | 4.71 ± 1.41 | 6.12 ± 1.47 | 5.64 ± 0.61 | 4.65 ± 0.61 |
| hole 2.59′ | LRG 1 | `hod_fit` | 1.57 ± 1.08 | 3.19 ± 1.14 | 5.64 ± 0.61 | 4.65 ± 0.61 |
| hole 2.59′ | LRG 2 | `lensfit` | 1.52 ± 1.22 | 1.65 ± 1.29 | 5.12 ± 0.50 | 4.71 ± 0.52 |
| hole 2.59′ | LRG 2 | `hod_fit` | 1.48 ± 1.22 | 1.58 ± 1.29 | 5.12 ± 0.50 | 4.71 ± 0.52 |
| hole 2.59′ | LRG 3 | `lensfit` | 1.80 ± 1.34 | 2.40 ± 1.39 | 3.34 ± 0.56 | 2.75 ± 0.60 |
| hole 2.59′ | LRG 3 | `hod_fit` | −0.30 ± 0.89 | 0.29 ± 0.93 | 3.34 ± 0.56 | 2.75 ± 0.60 |
| hole 2.59′ | LRG 4 | `lensfit` | −0.38 ± 2.43 | −0.23 ± 2.45 | 5.21 ± 0.87 | 4.49 ± 0.90 |
| hole 2.59′ | LRG 4 | `hod_fit` | −2.70 ± 1.47 | −2.23 ± 1.48 | 5.21 ± 0.87 | 4.49 ± 0.90 |

Source: `$MD/full/fits.csv` (`jk_M1_c`, `jk_M1_c_err`, `full`, `full_err`; tracers `y:nilc-fid`, `y:nilc-cib_b1.6_T24.0`).

- In LRG bin 1 the two maps give the same offset under the v2 filter (9.65 ± 1.73e-8 against 9.36 ± 1.76e-8, 1.4σ with
  `lensfit`).
- In LRG bins 2–4 the verdict reads "yes" (2.4–4.0σ with `lensfit`, six bins) although both offsets are consistent with
  zero: the difference is measured far better than either offset (the maps share patches, and their full-sample
  difference is itself −0.8 to −1.3e-8). It is the map difference of `docs/tsz_followup_checks.md`, section 3, not a detected offset.

---

## 4. The same under the central-hole v2 filter (`DSigma_lensing_hole`)

The data and the simulations both carry the hole (the simulation's `hole2`, `hole3` filters); the lensing keeps the v2
filter (U38), so the lensing columns of sections 3.1–3.6 apply unchanged. c/full is relative to the hole filter's own
full-sample sum, which is 0.67 (1.96′) and 0.39 (2.59′) of the v2 filter's for LRG 1 `nilc-fid` (`fits.csv`, `full`),
so c/full is not comparable across filters; the absolute offsets are in section 3.10.

Hole at 1.96′:

| sample | bins | variant | y_fid α | y_fid c/full | y_cib α | y_cib c/full | L1six c/full | Δχ²(M0−M1) y_fid | verdict |
|---|---|---|---|---|---|---|---|---|---|
| LRG 1 | six | `lensfit` | 0.82 ± 0.07 | 0.53 ± 0.15 | 0.89 ± 0.08 | 0.90 ± 0.18 | 1.06 ± 0.36 | 12.2 | yes |
| LRG 1 | six | `mask_lensfit` | 0.86 ± 0.08 | 0.46 ± 0.15 | 0.93 ± 0.08 | 0.81 ± 0.18 | 0.94 ± 0.34 | 9.8 | yes |
| LRG 1 | six | `cap2e14` | 1.03 ± 0.09 | 0.27 ± 0.14 | 1.11 ± 0.10 | 0.58 ± 0.16 | 0.70 ± 0.31 | 4.0 | some maps |
| LRG 1 | six | `centrals` | 0.41 ± 0.04 | −0.60 ± 0.09 | 0.45 ± 0.04 | −0.50 ± 0.10 | −0.49 ± 0.19 | 47.7 | negative |
| LRG 1 | six | `hod_fit` | 0.60 ± 0.05 | 0.14 ± 0.13 | 0.66 ± 0.06 | 0.44 ± 0.15 | 0.59 ± 0.29 | 1.3 | marginal |
| LRG 1 | thirds | `lensfit` | 1.07 ± 0.12 | 0.97 ± 0.23 | 1.17 ± 0.13 | 1.45 ± 0.28 | 1.65 ± 0.52 | 18.4 | yes |
| LRG 1 | thirds | `mask_lensfit` | 1.12 ± 0.12 | 0.89 ± 0.22 | 1.23 ± 0.13 | 1.36 ± 0.26 | 1.57 ± 0.50 | 16.5 | yes |
| LRG 1 | thirds | `cap2e14` | 1.26 ± 0.14 | 0.55 ± 0.19 | 1.38 ± 0.15 | 0.92 ± 0.23 | 1.08 ± 0.43 | 8.6 | some maps |
| LRG 1 | thirds | `centrals` | 0.57 ± 0.06 | −0.47 ± 0.10 | 0.62 ± 0.07 | −0.34 ± 0.12 | −0.28 ± 0.21 | 22.2 | some maps |
| LRG 1 | thirds | `hod_fit` | 0.72 ± 0.08 | 0.34 ± 0.17 | 0.81 ± 0.09 | 0.73 ± 0.21 | 0.91 ± 0.39 | 3.9 | some maps |
| LRG 2 | six | `lensfit` | 0.67 ± 0.08 | 0.09 ± 0.16 | 0.65 ± 0.09 | 0.20 ± 0.18 | 0.34 ± 0.29 | 0.3 | no |
| LRG 2 | six | `mask_lensfit` | 0.68 ± 0.08 | 0.05 ± 0.15 | 0.65 ± 0.09 | 0.16 ± 0.18 | 0.30 ± 0.29 | 0.1 | no |
| LRG 2 | six | `cap2e14` | 0.83 ± 0.10 | 0.04 ± 0.15 | 0.81 ± 0.11 | 0.15 ± 0.18 | 0.29 ± 0.28 | 0.1 | no |
| LRG 2 | six | `centrals` | 0.39 ± 0.05 | −0.60 ± 0.09 | 0.37 ± 0.05 | −0.57 ± 0.11 | −0.43 ± 0.19 | 39.7 | negative |
| LRG 2 | six | `hod_fit` | 0.66 ± 0.08 | 0.10 ± 0.16 | 0.64 ± 0.09 | 0.21 ± 0.19 | 0.34 ± 0.30 | 0.4 | no |
| LRG 2 | thirds | `lensfit` | 0.73 ± 0.11 | 0.20 ± 0.19 | 0.72 ± 0.11 | 0.35 ± 0.23 | 0.25 ± 0.36 | 1.1 | no |
| LRG 2 | thirds | `mask_lensfit` | 0.77 ± 0.11 | 0.20 ± 0.19 | 0.76 ± 0.12 | 0.35 ± 0.23 | 0.24 ± 0.36 | 1.1 | no |
| LRG 2 | thirds | `cap2e14` | 0.95 ± 0.14 | 0.20 ± 0.20 | 0.94 ± 0.15 | 0.35 ± 0.23 | 0.24 ± 0.36 | 1.0 | no |
| LRG 2 | thirds | `centrals` | 0.53 ± 0.08 | −0.46 ± 0.11 | 0.52 ± 0.08 | −0.39 ± 0.13 | −0.43 ± 0.21 | 15.4 | some maps |
| LRG 2 | thirds | `hod_fit` | 0.83 ± 0.12 | 0.38 ± 0.22 | 0.82 ± 0.13 | 0.56 ± 0.26 | 0.44 ± 0.41 | 3.1 | marginal |
| LRG 3 | six | `lensfit` | 0.53 ± 0.10 | −0.01 ± 0.22 | 0.53 ± 0.10 | 0.25 ± 0.27 | 0.26 ± 0.51 | 0.0 | no |
| LRG 3 | six | `mask_lensfit` | 0.53 ± 0.10 | −0.07 ± 0.21 | 0.54 ± 0.10 | 0.18 ± 0.26 | 0.20 ± 0.49 | 0.1 | no |
| LRG 3 | six | `cap2e14` | 0.64 ± 0.13 | −0.03 ± 0.22 | 0.65 ± 0.13 | 0.23 ± 0.28 | 0.24 ± 0.51 | 0.0 | no |
| LRG 3 | six | `centrals` | 0.38 ± 0.07 | −0.54 ± 0.14 | 0.38 ± 0.07 | −0.42 ± 0.18 | −0.51 ± 0.34 | 14.2 | some maps |
| LRG 3 | six | `hod_fit` | 0.38 ± 0.07 | −0.38 ± 0.16 | 0.39 ± 0.08 | −0.21 ± 0.21 | −0.26 ± 0.38 | 5.4 | marginal |
| LRG 4 | six | `lensfit` | 0.65 ± 0.24 | −0.16 ± 0.34 | 0.60 ± 0.24 | −0.14 ± 0.37 | −0.36 ± 0.53 | 0.2 | no |
| LRG 4 | six | `mask_lensfit` | 0.67 ± 0.25 | −0.16 ± 0.34 | 0.61 ± 0.25 | −0.14 ± 0.37 | −0.34 ± 0.53 | 0.2 | no |
| LRG 4 | six | `cap2e14` | 0.84 ± 0.31 | −0.10 ± 0.36 | 0.76 ± 0.31 | −0.09 ± 0.39 | −0.29 ± 0.57 | 0.1 | no |
| LRG 4 | six | `centrals` | 0.41 ± 0.16 | −0.64 ± 0.20 | 0.37 ± 0.16 | −0.63 ± 0.21 | −0.73 ± 0.32 | 10.1 | some maps |
| LRG 4 | six | `hod_fit` | 0.40 ± 0.15 | −0.53 ± 0.22 | 0.37 ± 0.15 | −0.51 ± 0.24 | −0.67 ± 0.36 | 5.7 | marginal |

Hole at 2.59′:

| sample | bins | variant | y_fid α | y_fid c/full | y_cib α | y_cib c/full | L1six c/full | Δχ²(M0−M1) y_fid | verdict |
|---|---|---|---|---|---|---|---|---|---|
| LRG 1 | six | `lensfit` | 0.98 ± 0.12 | 0.83 ± 0.25 | 1.01 ± 0.13 | 1.32 ± 0.32 | 1.97 ± 0.61 | 11.6 | yes |
| LRG 1 | six | `mask_lensfit` | 1.04 ± 0.13 | 0.76 ± 0.24 | 1.07 ± 0.14 | 1.22 ± 0.30 | 1.80 ± 0.57 | 10.4 | yes |
| LRG 1 | six | `cap2e14` | 1.30 ± 0.16 | 0.53 ± 0.22 | 1.34 ± 0.17 | 0.94 ± 0.27 | 1.45 ± 0.52 | 6.2 | some maps |
| LRG 1 | six | `centrals` | 0.50 ± 0.06 | −0.60 ± 0.12 | 0.51 ± 0.07 | −0.46 ± 0.14 | −0.36 ± 0.27 | 24.7 | negative |
| LRG 1 | six | `hod_fit` | 0.68 ± 0.09 | 0.28 ± 0.19 | 0.73 ± 0.09 | 0.69 ± 0.24 | 1.23 ± 0.46 | 2.1 | marginal |
| LRG 1 | thirds | `lensfit` | 1.25 ± 0.19 | 1.34 ± 0.38 | 1.34 ± 0.21 | 2.03 ± 0.48 | 2.65 ± 0.88 | 13.7 | yes |
| LRG 1 | thirds | `mask_lensfit` | 1.34 ± 0.20 | 1.27 ± 0.36 | 1.44 ± 0.22 | 1.96 ± 0.46 | 2.63 ± 0.85 | 13.0 | yes |
| LRG 1 | thirds | `cap2e14` | 1.53 ± 0.24 | 0.80 ± 0.30 | 1.63 ± 0.26 | 1.33 ± 0.38 | 1.81 ± 0.70 | 7.5 | some maps |
| LRG 1 | thirds | `centrals` | 0.69 ± 0.11 | −0.43 ± 0.14 | 0.74 ± 0.11 | −0.27 ± 0.17 | −0.11 ± 0.31 | 9.5 | some maps |
| LRG 1 | thirds | `hod_fit` | 0.81 ± 0.13 | 0.49 ± 0.26 | 0.90 ± 0.14 | 1.02 ± 0.33 | 1.57 ± 0.61 | 3.6 | some maps |
| LRG 2 | six | `lensfit` | 0.89 ± 0.15 | 0.30 ± 0.24 | 0.87 ± 0.16 | 0.35 ± 0.27 | 0.49 ± 0.42 | 1.6 | no |
| LRG 2 | six | `mask_lensfit` | 0.90 ± 0.16 | 0.25 ± 0.23 | 0.87 ± 0.16 | 0.28 ± 0.27 | 0.41 ± 0.41 | 1.2 | no |
| LRG 2 | six | `cap2e14` | 1.19 ± 0.21 | 0.31 ± 0.25 | 1.16 ± 0.22 | 0.36 ± 0.28 | 0.51 ± 0.42 | 1.6 | no |
| LRG 2 | six | `centrals` | 0.51 ± 0.09 | −0.55 ± 0.12 | 0.47 ± 0.10 | −0.57 ± 0.14 | −0.48 ± 0.23 | 18.5 | negative |
| LRG 2 | six | `hod_fit` | 0.89 ± 0.16 | 0.29 ± 0.24 | 0.86 ± 0.16 | 0.34 ± 0.27 | 0.48 ± 0.42 | 1.5 | no |
| LRG 2 | thirds | `lensfit` | 0.93 ± 0.20 | 0.34 ± 0.29 | 0.96 ± 0.20 | 0.51 ± 0.33 | 0.39 ± 0.52 | 1.4 | no |
| LRG 2 | thirds | `mask_lensfit` | 1.01 ± 0.21 | 0.38 ± 0.30 | 1.04 ± 0.22 | 0.55 ± 0.34 | 0.40 ± 0.54 | 1.7 | no |
| LRG 2 | thirds | `cap2e14` | 1.33 ± 0.30 | 0.46 ± 0.33 | 1.38 ± 0.31 | 0.64 ± 0.38 | 0.46 ± 0.59 | 2.0 | no |
| LRG 2 | thirds | `centrals` | 0.76 ± 0.16 | −0.36 ± 0.16 | 0.78 ± 0.17 | −0.28 ± 0.19 | −0.34 ± 0.29 | 4.3 | marginal |
| LRG 2 | thirds | `hod_fit` | 1.06 ± 0.23 | 0.51 ± 0.33 | 1.09 ± 0.23 | 0.70 ± 0.38 | 0.61 ± 0.59 | 2.6 | no |
| LRG 3 | six | `lensfit` | 0.84 ± 0.21 | 0.54 ± 0.40 | 0.83 ± 0.21 | 0.87 ± 0.51 | 0.72 ± 0.79 | 1.9 | no |
| LRG 3 | six | `mask_lensfit` | 0.82 ± 0.20 | 0.42 ± 0.37 | 0.81 ± 0.21 | 0.71 ± 0.47 | 0.63 ± 0.73 | 1.3 | no |
| LRG 3 | six | `cap2e14` | 1.06 ± 0.28 | 0.58 ± 0.43 | 1.05 ± 0.28 | 0.93 ± 0.54 | 0.87 ± 0.83 | 2.0 | no |
| LRG 3 | six | `centrals` | 0.55 ± 0.14 | −0.34 ± 0.23 | 0.54 ± 0.15 | −0.19 ± 0.29 | −0.31 ± 0.47 | 2.2 | no |
| LRG 3 | six | `hod_fit` | 0.59 ± 0.15 | −0.09 ± 0.27 | 0.58 ± 0.15 | 0.10 ± 0.34 | −0.02 ± 0.54 | 0.1 | no |
| LRG 4 | six | `lensfit` | 0.89 ± 0.43 | −0.07 ± 0.47 | 0.79 ± 0.44 | −0.05 ± 0.55 | −0.65 ± 0.76 | 0.0 | no |
| LRG 4 | six | `mask_lensfit` | 0.91 ± 0.44 | −0.07 ± 0.47 | 0.80 ± 0.45 | −0.06 ± 0.55 | −0.60 ± 0.76 | 0.0 | no |
| LRG 4 | six | `cap2e14` | 1.32 ± 0.64 | 0.15 ± 0.57 | 1.11 ± 0.64 | 0.11 ± 0.65 | −0.49 ± 0.92 | 0.1 | no |
| LRG 4 | six | `centrals` | 0.59 ± 0.29 | −0.58 ± 0.26 | 0.47 ± 0.30 | −0.61 ± 0.30 | −0.88 ± 0.43 | 4.7 | marginal |
| LRG 4 | six | `hod_fit` | 0.52 ± 0.25 | −0.52 ± 0.28 | 0.48 ± 0.27 | −0.50 ± 0.33 | −0.88 ± 0.47 | 3.3 | no |

Source: `$MD/full/summary.csv` (filters `DSigma_lensing_hole1.96`, `DSigma_lensing_hole2.59`, FLAMINGO L1_m9;
`offset_in_y`). The `L1six` rows carry a beam flag: the three-band maps are at an effective 1.88′ against 1.6′
simulations, and the hole filter's point-source response depends on the beam (leak 0.040 at 1.6′ against 0.095 at
1.88′ for the 1.96′ hole, R0 = 2.875′; `beam_flag` in `bands.csv`).

Goodness of fit, LRG bin 1, `nilc-fid`:

| filter | bins | variant | M0 χ²/dof (PTE) | M1 χ²/dof (PTE) | corr(α, c) |
|---|---|---|---|---|---|
| v2 filter | six | `lensfit` | 55.7/5 (9.5e-11) | 23.9/4 (8.5e-05) | 0.78 |
| v2 filter | six | `hod_fit` | 34.3/5 (2.1e-06) | 25.1/4 (4.8e-05) | 0.69 |
| v2 filter | thirds | `lensfit` | 45.0/2 (1.7e-10) | 0.0/1 (0.87) | 0.90 |
| v2 filter | thirds | `hod_fit` | 26.3/2 (2e-06) | 7.1/1 (0.0077) | 0.84 |
| hole 1.96′ | six | `lensfit` | 23.2/5 (0.0003) | 11.0/4 (0.026) | 0.84 |
| hole 1.96′ | six | `hod_fit` | 16.4/5 (0.0059) | 15.1/4 (0.0046) | 0.76 |
| hole 1.96′ | thirds | `lensfit` | 18.6/2 (9.3e-05) | 0.2/1 (0.68) | 0.93 |
| hole 1.96′ | thirds | `hod_fit` | 13.2/2 (0.0014) | 9.3/1 (0.0023) | 0.88 |
| hole 2.59′ | six | `lensfit` | 18.6/5 (0.0023) | 7.0/4 (0.14) | 0.90 |
| hole 2.59′ | six | `hod_fit` | 13.5/5 (0.019) | 11.4/4 (0.023) | 0.82 |
| hole 2.59′ | thirds | `lensfit` | 13.7/2 (0.0011) | 0.0/1 (0.89) | 0.96 |
| hole 2.59′ | thirds | `hod_fit` | 9.2/2 (0.01) | 5.6/1 (0.018) | 0.91 |

Source: `$MD/full/fits.csv`.

- **α rises under the hole.** LRG 1 `lensfit`, six bins: 0.63 (v2 filter), 0.82 ± 0.07 (1.96′), 0.98 ± 0.12 (2.59′);
  thirds 0.81, 1.07 ± 0.12, 1.25 ± 0.19. With `hod_fit`: 0.47, 0.60 ± 0.05, 0.68 ± 0.09 (six bins).
- **The offset on `nilc-fid` shrinks in absolute terms** (LRG 1, `lensfit`, six bins: 9.65, 5.15, 4.71e-8; `hod_fit`:
  4.54, 1.39 ± 1.22, 1.57 ± 1.08e-8, section 3.10). **With `hod_fit` it is no longer significant on `nilc-fid`**
  (c/full 0.14 ± 0.13 at 1.96′, 0.28 ± 0.19 at 2.59′) **but stays on `nilc-cib`** (0.44 ± 0.15, 0.69 ± 0.24).
- **The map difference changes sign under the hole** (LRG 1: −5.5σ and −2.7σ with `lensfit`, six bins; the CIB-deprojected
  map now has the larger offset), as the full-sample fid − cib difference does (`docs/tsz_followup_checks.md`, 3.3).
- The six-bin LRG 1 fits improve under the hole with `lensfit` (M1 χ² 11.0 and 7.0 for 4 degrees of freedom, against 23.9)
  but not with `hod_fit` (15.1, 11.4).
- Band decomposition under the hole (section 3.9 table): D falls to 0.32 ± 0.10 μK (1.96′) and 0.22 ± 0.08 μK (2.59′) in
  LRG 1, still 0.91–1.03 of the hole filter's own 220 GHz sum; LRG 1 stays "mixed" (dust-only costs Δχ² 24.1 and 14.2 with
  `lensfit`), LRG 2 "dust-like", LRG 3 and 4 "none" (offsets consistent with zero; one LRG 4 `hod_fit` row "tSZ-like").
- LRG 2–4 under the hole: no offset with `lensfit` on either map; `centrals` negative in LRG 1–4 (1.96′).

---

## 5. Radial dependence of the offset and the random-position term

### 5.1 c(R), LRG bin 1

One α and a free offset per outer radial bin across the mass bins (D[r, k] = α S[r, k] − c(r)), joint covariance over all
6 × K points, v2 filter. Offsets in units of 1e-8:

| bins | variant | map | c(2.875′) | c(3.5′) | c(4.125′) | c(4.75′) | c(5.375′) | c(6′) | α | cond |
|---|---|---|---|---|---|---|---|---|---|---|
| six | `lensfit` | nilc-fid | 1.88 ± 0.30 | 1.26 ± 0.30 | 0.87 ± 0.29 | 0.47 ± 0.28 | 0.55 ± 0.27 | 0.36 ± 0.26 | 0.52 | 231 |
| six | `lensfit` | nilc-cib_b1.6_T24.0 | 1.12 ± 0.31 | 0.97 ± 0.31 | 0.95 ± 0.30 | 0.85 ± 0.29 | 0.79 ± 0.28 | 0.59 ± 0.26 | 0.52 | 1.13e+04 |
| six | `hod_fit` | nilc-fid | 1.19 ± 0.27 | 0.52 ± 0.27 | 0.16 ± 0.26 | −0.12 ± 0.26 | 0.02 ± 0.26 | −0.12 ± 0.25 | 0.40 | 231 |
| six | `hod_fit` | nilc-cib_b1.6_T24.0 | 0.42 ± 0.28 | 0.24 ± 0.29 | 0.24 ± 0.27 | 0.23 ± 0.27 | 0.27 ± 0.27 | 0.14 ± 0.25 | 0.40 | 1.13e+04 |
| thirds | `lensfit` | nilc-fid | 3.19 ± 0.42 | 2.47 ± 0.39 | 1.96 ± 0.37 | 1.60 ± 0.35 | 1.36 ± 0.33 | 1.16 ± 0.31 | 0.69 | 91.5 |
| thirds | `lensfit` | nilc-cib_b1.6_T24.0 | 2.45 ± 0.42 | 2.16 ± 0.40 | 2.08 ± 0.37 | 1.87 ± 0.36 | 1.60 ± 0.35 | 1.26 ± 0.31 | 0.69 | 4.58e+03 |
| thirds | `hod_fit` | nilc-fid | 2.00 ± 0.35 | 1.27 ± 0.33 | 0.84 ± 0.31 | 0.61 ± 0.31 | 0.47 ± 0.29 | 0.36 ± 0.27 | 0.51 | 91.5 |
| thirds | `hod_fit` | nilc-cib_b1.6_T24.0 | 1.29 ± 0.36 | 1.00 ± 0.34 | 0.97 ± 0.32 | 0.88 ± 0.32 | 0.73 ± 0.31 | 0.49 ± 0.28 | 0.51 | 4.58e+03 |

Source: `$MD/full/radial.csv` (grouping `bins`, `cov = jk`, FLAMINGO L1_m9; `c`, `c_err`, `alpha`, `cond_data`).

The same over two radial ranges (2.875–4.125′ and 4.75–6′), as c/full:

| bins | variant | map | c/full, 2.875–4.125′ | c/full, 4.75–6′ | α |
|---|---|---|---|---|---|
| six | `lensfit` | nilc-fid | 0.59 ± 0.11 | 0.31 ± 0.12 | 0.55 |
| six | `lensfit` | nilc-cib_b1.6_T24.0 | 0.49 ± 0.10 | 0.43 ± 0.12 | 0.59 |
| six | `hod_fit` | nilc-fid | 0.31 ± 0.09 | 0.05 ± 0.11 | 0.42 |
| six | `hod_fit` | nilc-cib_b1.6_T24.0 | 0.22 ± 0.09 | 0.13 ± 0.12 | 0.45 |
| thirds | `lensfit` | nilc-fid | 1.10 ± 0.15 | 0.74 ± 0.15 | 0.73 |
| thirds | `lensfit` | nilc-cib_b1.6_T24.0 | 0.93 ± 0.14 | 0.88 ± 0.16 | 0.78 |
| thirds | `hod_fit` | nilc-fid | 0.63 ± 0.13 | 0.32 ± 0.13 | 0.54 |
| thirds | `hod_fit` | nilc-cib_b1.6_T24.0 | 0.51 ± 0.11 | 0.43 ± 0.13 | 0.57 |

Source: `$MD/full/radial.csv` (grouping `ranges`; `c_over_full`).

### 5.2 Shape tests

c(r) refitted as a constant and as b / R0² (the far-field response of the filter to a central point source; the exact
beam-convolved response is not used), against the free c(r); `lensfit`, FLAMINGO L1_m9, v2 filter:

| sample | bins | map | grouping | free c(R): χ²/dof (PTE) | constant: Δχ² (PTE) | 1/R0²: Δχ² (PTE) | cond |
|---|---|---|---|---|---|---|---|
| LRG 1 | six | nilc-fid | ranges | 40.9/9 (5.3e-06) | 28.2 (1.1e-07) | 0.1 (0.82) | 15.5 |
| LRG 1 | six | nilc-fid | bins | 74.2/29 (7.9e-06) | 51.8 (6e-10) | 7.7 (0.18) | 231 |
| LRG 1 | six | nilc-cib_b1.6_T24.0 | ranges | 38.6/9 (1.3e-05) | 8.6 (0.0034) | 2.9 (0.087) | 12.2 |
| LRG 1 | six | nilc-cib_b1.6_T24.0 | bins | 78.0/29 (2.2e-06) | 45.1 (1.4e-08) | 19.5 (0.0015) | 1.13e+04 |
| LRG 1 | thirds | nilc-fid | ranges | 5.0/3 (0.17) | 46.0 (1.2e-11) | 5.1 (0.024) | 6.92 |
| LRG 1 | thirds | nilc-fid | bins | 10.5/11 (0.48) | 57.5 (4.1e-11) | 4.5 (0.48) | 91.5 |
| LRG 1 | thirds | nilc-cib_b1.6_T24.0 | ranges | 3.0/3 (0.39) | 20.8 (5.2e-06) | 12.9 (0.00033) | 5.87 |
| LRG 1 | thirds | nilc-cib_b1.6_T24.0 | bins | 17.6/11 (0.091) | 61.6 (5.8e-12) | 23.7 (0.00024) | 4.58e+03 |
| LRG 2 | six | nilc-fid | ranges | 29.0/9 (0.00064) | 23.6 (1.2e-06) | 20.0 (7.8e-06) | 15.4 |
| LRG 2 | six | nilc-fid | bins | 52.0/29 (0.0055) | 49.2 (2e-09) | 34.3 (2.1e-06) | 177 |
| LRG 2 | six | nilc-cib_b1.6_T24.0 | ranges | 25.0/9 (0.0029) | 13.0 (0.00031) | 15.2 (9.8e-05) | 12.6 |
| LRG 2 | six | nilc-cib_b1.6_T24.0 | bins | 51.2/29 (0.0067) | 31.2 (8.6e-06) | 30.9 (9.7e-06) | 8.71e+03 |
| LRG 2 | thirds | nilc-fid | ranges | 7.3/3 (0.062) | 27.8 (1.3e-07) | 10.9 (0.00098) | 9.01 |
| LRG 2 | thirds | nilc-fid | bins | 27.5/11 (0.0039) | 55.9 (8.4e-11) | 24.4 (0.00018) | 112 |
| LRG 2 | thirds | nilc-cib_b1.6_T24.0 | ranges | 8.1/3 (0.045) | 12.9 (0.00032) | 8.3 (0.004) | 6.7 |
| LRG 2 | thirds | nilc-cib_b1.6_T24.0 | bins | 26.4/11 (0.0056) | 21.8 (0.00057) | 20.4 (0.0011) | 4.66e+03 |
| LRG 3 | six | nilc-fid | ranges | 16.6/9 (0.056) | 0.2 (0.66) | 1.8 (0.18) | 12.5 |
| LRG 3 | six | nilc-cib_b1.6_T24.0 | ranges | 13.1/9 (0.16) | 1.0 (0.33) | 0.2 (0.69) | 9.5 |
| LRG 3 | thirds | nilc-fid | ranges | 2.7/3 (0.44) | 1.2 (0.27) | 2.3 (0.13) | 7.55 |
| LRG 3 | thirds | nilc-cib_b1.6_T24.0 | ranges | 2.6/3 (0.46) | 0.1 (0.82) | 0.3 (0.56) | 6.63 |
| LRG 4 | six | nilc-fid | ranges | 9.3/9 (0.41) | 6.8 (0.0093) | 4.7 (0.03) | 14.8 |
| LRG 4 | six | nilc-cib_b1.6_T24.0 | ranges | 5.8/9 (0.76) | 2.6 (0.11) | 2.5 (0.11) | 13.8 |
| LRG 4 | thirds | nilc-fid | ranges | 5.2/3 (0.16) | 11.1 (0.00086) | 3.5 (0.06) | 7.33 |
| LRG 4 | thirds | nilc-cib_b1.6_T24.0 | ranges | 6.1/3 (0.11) | 4.4 (0.036) | 2.0 (0.16) | 6 |

Source: `$MD/full/radial_shape.csv` (`free_chi2`, `free_dof`, `free_pte`, `dchi2_const`, `pte_const`, `dchi2_invR2`,
`pte_invR2`, `cond_data`; `cov = jk`). Δχ² is against the free fit, with the number of radial groups minus one degrees of
freedom (5 for `bins`, 1 for `ranges`).

The same, LRG bin 1, under the central-hole filters (`ranges`):

| filter | bins | map | free χ²/dof (PTE) | constant: Δχ² (PTE) | 1/R0²: Δχ² (PTE) |
|---|---|---|---|---|---|
| hole 1.96′ | six | nilc-fid | 18.2/9 (0.033) | 0.0 (0.91) | 3.5 (0.062) |
| hole 1.96′ | six | nilc-cib_b1.6_T24.0 | 17.6/9 (0.04) | 0.0 (0.97) | 12.2 (0.00047) |
| hole 1.96′ | thirds | nilc-fid | 2.7/3 (0.44) | 0.0 (0.84) | 12.3 (0.00046) |
| hole 1.96′ | thirds | nilc-cib_b1.6_T24.0 | 0.6/3 (0.89) | 0.0 (0.94) | 24.9 (6.2e-07) |
| hole 2.59′ | six | nilc-fid | 9.1/9 (0.43) | 2.2 (0.14) | 7.3 (0.0068) |
| hole 2.59′ | six | nilc-cib_b1.6_T24.0 | 13.4/9 (0.14) | 3.6 (0.059) | 13.0 (0.00031) |
| hole 2.59′ | thirds | nilc-fid | 0.9/3 (0.82) | 5.1 (0.024) | 11.9 (0.00056) |
| hole 2.59′ | thirds | nilc-cib_b1.6_T24.0 | 0.5/3 (0.92) | 7.4 (0.0065) | 20.7 (5.4e-06) |

Source: as above (filters `DSigma_lensing_hole1.96`, `DSigma_lensing_hole2.59`).

- **Under the v2 filter the LRG 1 offset on `nilc-fid` falls with radius** (`lensfit`, six bins: 1.88 ± 0.30e-8 at
  2.875′ to 0.36 ± 0.26e-8 at 6′; `hod_fit`: 1.19 ± 0.27e-8 to −0.12 ± 0.25e-8). A constant is rejected (Δχ² 28.2 over the
  ranges, 51.8 over the bins), 1/R0² is not (0.1 and 7.7). On `nilc-cib` the offset is flatter (1.12 to 0.59e-8, six
  bins) and both shapes are disfavoured in most cases. LRG bin 2 rejects both shapes on both maps although its summed
  offset is zero: c(R) changes sign with radius (six bins, `nilc-fid`: +0.66 ± 0.24e-8 at 2.875′, −0.72 ± 0.21e-8 at
  4.75′; `radial.csv`). LRG 3 and 4 are noisier.
- **Under the 1.96′ hole the offset is constant with radius** on both maps (Δχ² < 0.05 for a constant, PTE 0.84–0.97),
  and 1/R0² is rejected (PTE < 0.001) in three of the four LRG 1 cases. At 2.59′ a constant is acceptable for the six bins
  (PTE 0.14, 0.059) and disfavoured for the thirds (0.024, 0.0065); 1/R0² is worse in all four.
- The free fit itself is poor for the six bins (χ² 40.9 for 9 and 74.2 for 29 degrees of freedom, LRG 1 `nilc-fid`): the
  mass-bin misfit of section 3.3 is present at every radius.
- This replaces the quick fit's reading "flat with radius beyond 2.9′ on both y maps" (`docs/STATUS.md`), which came from
  diagonal errors and c/full(R); with the joint covariance the `nilc-fid` offset is not flat.

### 5.3 The random-position term

Each mass bin is its data stack minus the **full sample's** random stack (`-rc-` joint files; the stack configs
`configs/tsz/massdiff_stack_*.yaml` say so in their header), so c = c_raw + r_full. From the quick fit (thirds,
`lensfit` or, for LRG 4, `sham`, FLAMINGO L1_m9; the full mode subtracts the same random stack):

| sample | map | r_full [1e-8] | S/N | r_full / full y | r_full / c | variant of c |
|---|---|---|---|---|---|---|
| LRG 1 | nilc-fid | 0.63 ± 0.38 | 1.66 | 0.043 | 0.038 | lensfit |
| LRG 1 | nilc-cib_b1.6_T24.0 | −0.19 ± 0.37 | −0.51 | −0.012 | −0.012 | lensfit |
| LRG 2 | nilc-fid | 0.32 ± 0.39 | 0.81 | 0.024 | 0.108 | lensfit |
| LRG 2 | nilc-cib_b1.6_T24.0 | −0.47 ± 0.40 | −1.18 | −0.033 | −0.259 | lensfit |
| LRG 3 | nilc-fid | 0.36 ± 0.42 | 0.86 | 0.034 | 0.906 | lensfit |
| LRG 3 | nilc-cib_b1.6_T24.0 | −0.37 ± 0.41 | −0.91 | −0.033 | 4.197 | lensfit |
| LRG 4 | nilc-fid | 1.03 ± 0.66 | 1.58 | 0.084 | 0.508 | sham |
| LRG 4 | nilc-cib_b1.6_T24.0 | 0.25 ± 0.67 | 0.38 | 0.018 | 0.228 | sham |
| BGS | nilc-fid | 0.75 ± 0.27 | 2.80 | 0.183 | 0.036 | lensfit |
| BGS | nilc-cib_b1.6_T24.0 | 0.06 ± 0.27 | 0.24 | 0.015 | 0.003 | lensfit |

Source: `$MD/quick/random_term.csv` (bin `sum R0>=2.875`; `random`, `random_err`, `random_snr`, `random_over_full_y`,
`random_over_c`).

For LRG bin 1, the only sample with a significant offset, the random term is 3.8% (`nilc-fid`) and −1.2% (`nilc-cib`) of
c: **it does not make the offset.** Where c ≈ 0 (LRG 3) the ratio is meaningless.

---

## 6. What the test can and cannot show

- **α and c are degenerate**: their correlation coefficient is +0.69 to +0.96 for `lensfit`, `cap2e14` and `hod_fit` (LRG 1,
  all three filters; `jk_M1_corr_alpha_c`): with three to six points a larger α with a larger c fits about as well as a
  smaller α with a smaller c, and the quoted errors are marginal over the other parameter.
- **c depends on which mock sample is used**, as much as on the data: −0.46 to +0.71 of the full signal for LRG 1 (six
  bins) over the variants, 0.48–1.25 over the four simulations for `lensfit` alone. An offset relative to one mock is a
  statement about that mock's mass dependence as much as about the data.
- **The mock's mass dependence can be tested on the lensing, where dust cannot enter.** It fails for `lensfit` in LRG 1
  (offset 0.29 ± 0.09, step in section 3.3) and passes for the offset with `hod_fit` (0.05 ± 0.08); but no variant fits
  the six-bin lensing of LRG 1 or LRG 2 bin by bin (LRG 1: PTE ≤ 0.06 for every model; LRG 2: M0 PTE ≤ 0.004). The lensing offset is not converted into the y offset it
  would imply (y depends on halo mass more steeply than ΔΣ); that conversion is not done here.
- **A model's offset is not a measured mass-independent signal** when the model does not fit: in six bins M1 and M2 are
  both rejected for LRG 1, the data showing a step near the 60th percentile.
- **τ is too noisy to discriminate** (α errors 0.33–0.94; section 3.7).
- **The six-bin lensing uses the parent radial grid** (`MP_BINS = parent`): each mass bin's ΔΣ is on comoving bins at the
  parent's redshift, while each simulated bin is at its own placed redshift. A fresh run per mass bin
  (`masscut_pct/`) is planned and not used.
- **Lensing calibration of LRG 2–4:** no variant is `lensing_consistent` (τ criterion), `lensfit` is not calibrated for
  LRG 4, `hod_fit` is not `hod_calibrated` for LRG 4, and the LRG 3–4 lensing errors are too large to test the mock's
  mass dependence (lensing α errors 0.21–0.87).
- **Covariance:** the thirds' lensing has no cross-covariance (block diagonal); the six-bin lensing jackknife uses 100
  fields with Hartlap 0.929. A full radial-by-mass lensing covariance (6 mass bins × 9 radii = 54 points) on 100 fields would
  have a Hartlap factor (100 − 54 − 2)/99 = 0.44 and a noisy inverse; it is not used. The three-band y routes invert
  27 × 27 covariances with condition numbers up to 5.1e7.
- The band decomposition holds the dust spectrum fixed to the six-band fit; another spectrum moves g_090 and g_150 and so
  the split between c_y and D (section 1.4).
- The effective-variance χ² omits ln det C_eff. The simulation errors are 0.26–0.40 of the data errors for y (before the
  factor α) and 0.07–0.09 for the lensing (LRG 1, six bins, `lensfit`; `sim_err_k*` against `data_err_jk_k*`), so the
  omission matters little here.

### Provisional reading

*(The session's reading, provisional.)*

- **Does the lensing itself show an offset with the `lensfit` sample? Yes, in LRG bin 1:** c/full 0.29 ± 0.09 (six bins)
  and 0.47 ± 0.13 (thirds), with ΔΣ at 0.71–0.72 of the mock below the 40th percentile of stellar mass and 1.07–1.23 above.
  The mock calibrated on the full-sample lensing has the wrong mass dependence across stellar mass, and that alone makes a
  positive c in any tracer that grows with halo mass. Part of the y offset seen with `lensfit` is this, not dust.
- **Does it vanish with `hod_fit`? The linear offset does** (0.05 ± 0.08 six bins, 0.14 ± 0.10 thirds, in every
  simulation), but the six-bin lensing is still not fitted bin by bin (χ² 13.5 for 5 degrees of freedom; 20–40% bin at
  0.77 ± 0.10).
- **What is left in y with `hod_fit` (LRG bin 1):** a multiplicative deficit α = 0.47 ± 0.03 (six bins; 0.58 ± 0.04 thirds)
  and an offset of 0.31 ± 0.10 of the full signal (0.60 ± 0.14 thirds) on `nilc-fid`, 0.26 ± 0.10 on `nilc-cib`. The band
  decomposition still wants a tSZ-shaped part (dust-only costs Δχ² 12.4). The offset falls with radius like a central
  source under the v2 filter, and under the 1.96′ hole it is gone on `nilc-fid` (0.14 ± 0.13, α 0.60 ± 0.05) but not on
  `nilc-cib` (0.44 ± 0.15). So with a lensing-matched mock most of the LRG 1 deficit is a scale factor of about 0.5–0.6;
  the remaining offset is 0.1–0.45 of the signal, depends on map and filter, and sits on a mass dependence that
  neither model describes (the step at the 60th percentile).
- LRG bins 2–4 show no y offset with the calibrated mocks; their deficit is multiplicative (α 0.27–0.45, six bins).
- Nothing here supports a mass-independent dust offset as the explanation of the factor 2–3: the offset is mock-dependent,
  absent in LRG 2–4, and in LRG 1 its band spectrum needs a tSZ-shaped part.

Figures (each also copied to the main checkout's `desi/figures/2026-11/11-23/`):
`$MD/full/figures/mass_differential_full_{LRG_z1,LRG_z2,LRG_z3,LRG_z4}_{data_vs_sim_y_nilc-fid,data_vs_sim_L1six,data_vs_sim_lensing,variants_y_fid,variants_lensing,band_offsets}.png`;
quick fit: `$MD/quick/figures/mass_differential_{thirds,cR}_{LRG_z1,LRG_z2,LRG_z3,LRG_z4,BGS}.png`.

---

## 7. Not done / pending

| Item | State |
|---|---|
| BGS, every filter | no simulation summary (`$TSZ/sims/hole/summary/summary_BGS.npz` missing): data vectors only, no fits |
| BGS, central-hole filters | no hole stacks (joint groups) and no hole kSZ (`missing.md`: 8 entries) |
| BGS, six-bin lensing | the `rows` BGS tables were being written during this write-up (two of six by 22:54, after the 22:47 run); no joint covariance yet |
| Lensing thirds `dropneg` for LRG 2–4 and BGS | missing; `all_mass` used for LRG 2–4 |
| Lensing, a fresh six-bin run per mass bin (`masscut_pct/`) | not run (BGS needs about 410 GB: the user's decision, `docs/STATUS.md`) |
| `hod_uniformsat` | no mass-bin fits by design (S71; 16 entries of `missing.md`) |
| Rows to fill once the inputs exist | BGS: 3 filters × 2 binnings × every BGS variant and simulation (no HOD for BGS, U33), all tracers; the lensing thirds of LRG 2–4 (and BGS) with `dropneg` |
| The y offset implied by the lensing offset (through the y–mass relation of each mock) | not done |
| The HOD mock's lowest-bin y (section 3.3) | not checked |

`$MD/full/missing.md` lists 30 items (BGS hole stacks and kSZ, BGS lensing, the `dropneg` thirds of LRG 2–4 and BGS,
`summary_BGS.npz`, and the `hod_uniformsat` mass bins); none was fatal.

---

## 8. How to reproduce

From the worktree `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz`, environment
`module load python; eval "$(conda shell.bash hook)"; conda activate rhliu_tSZ`.

```bash
# quick fit (login node, seconds); --check compares the targets only
python desi/spec_Y3/tsz_mass_differential.py -p desi/spec_Y3/configs/tsz/mass_differential_quick.yaml [--check]
# inputs of the full fit: joint-group stacks and the kSZ of the same groups (in a job)
python desi/spec_Y3/tsz_stack.py -p desi/spec_Y3/configs/tsz/massdiff_stack_LRG_z1_v2.yaml [--nproc P]   # and _hole1.96, _hole2.59, LRG_z2-4, BGS
python desi/spec_Y3/tsz_hole_ksz.py -p desi/spec_Y3/configs/tsz/massdiff_ksz_LRG.yaml [--nproc P]
# the full fit (reads only; missing inputs listed)
python desi/spec_Y3/tsz_mass_differential.py -p desi/spec_Y3/configs/tsz/mass_differential_full.yaml --nproc 4 \
    [--samples ...] [--filters ...] [--binnings ...] [--no-figures] [--check]
```

The simulation summaries come from SimulationStacker `tsz` (`scripts/tsz/hole_restack.py`,
`scripts/configs/tsz/hole_restack.yaml`, launcher `scripts/tsz/runINT_hole.sh`); the six-bin lensing from DESIxHSC-Lensing
`e9db4cc` (`scripts/configs/v2.1/masscut_pct_rows/`, commands in that repo's `scratch/masspct/run_commands.sh`, per
`docs/STATUS.md`). The full run's wall time is not recorded.

## 9. Where the numbers are

| Section | Files (modification time 2026-11-23, PST) |
|---|---|
| 1–6 | `$MD/full/` (22:47): `summary.csv` (wide: `{tracer}_alpha`, `{tracer}_c_over_full`, verdicts), `summary_by_sample/`, `fits.csv` (every fit, per-bin sums, χ², Hartlap), `bands.csv`, `l1_fits.csv`, `lensing_bins.csv`, `radial.csv`, `radial_shape.csv`, `sim_side.csv`, `checks.csv`, `quick_reproduction.csv`, `lensing_conversion.csv`, `missing.md`, `README.md` (definitions and verdict criteria), `run.json`, `figures/` |
| 2, 5.3 | `$MD/quick/` (16:21): `check.csv`, `sums.csv`, `models.csv`, `headline.csv`, `radial_*.csv`, `random_term.csv`, `README.md`, `run.json`, `figures/` |
| inputs | joint stacks `$TSZ/stacks/massdiff_{sample}_{filter}/` (LRG 1 v2 filter 19:57); kSZ `$TSZ/massdiff/ksz/{sample}/{filter}/ksz_hole.npz` (LRG 1 19:54); simulations `$TSZ/sims/hole/summary/summary_{LRG_z1,LRG_z2,LRG_z34}.npz` (19:09); lensing `hsc/products/spec_Y3_v2.1_masspct_rows/` (LRG tables 22:22–22:25, `joint_cov/` 22:42), `spec_Y3_v2.1_dropneg/`, `spec_Y3_v2.1/` |

Code: the full run's `run.json` records commit `a28c917` (timestamp 2026-11-24T06:47:44Z = 22:47 PST); the
mass-differential code was last changed in `cbad840` (20:19) and `git diff a28c917` of the two scripts and their configs is
empty today; whether the run's tree had other uncommitted changes is not recorded. The quick run's `run.json` records
`8947ed4` (16:21); the quick script was committed one minute later as `8d87280`. Scripts:
`desi/spec_Y3/tsz_mass_differential.py`, `desi/spec_Y3/tsz_mass_differential_full.py`; configs
`desi/spec_Y3/configs/tsz/mass_differential_{quick,full}.yaml` (the full config reads `configs/tsz/hole_compare.yaml` for
passbands, simulation pairing and the six-band fits).
