# Follow-up checks after the advisor's comments: y-map family, Planck-only dust spectrum, dust split, kSZ zeroing, the BGS figure

*2026-11-23, delegated run (decisions U34–U45, S66–S74 in `docs/tsz_decisions.md`). The advisor's objections: a negative
CIB/dust residual in y is degenerate with a tSZ deficit; every dust route so far assumes one modified blackbody; BGS has
problems. Five cheap checks follow, one section each. Every number below is read from the output file named under its
table (`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI`). All results are provisional;
interpretations are marked "provisional reading" and are the session's, not established.*

*2026-11-24: section 4 rewritten with the full kSZ-zeroing run for BGS and LRG bins 2–4 (10,000 resamples, 200 shuffles;
log `/pscratch/sd/r/rhliu/logs/tsz_ksz_zeroing_full_20261124-024419.log`); the BGS preview numbers are kept only as a
consistency check (4.2). Sections 1–3 and 5 are unchanged.*

## Summary

1. **y-map family:** on the moment-deprojected NILC maps LRG bin 1 is 0.36–0.39 of FLAMINGO L1_m9 (0.24 at β = 1.2), as on the fiducial (0.38) and CIB-deprojected (0.41) maps.
2. **Planck-only dust spectrum:** it moves the ACT-resolution y of LRG bins 1–2 by under 7%, of LRG 3–4 and BGS by 17–23%; inner and outer β agree within 1σ (LRG 1–3).
3. **Dust split (LRG):** the Dn4000 y difference is mostly halo mass (lensing +26% ± 8%, LRG 1); `nilc-fid` − `nilc-cib` tracks W3/W1 at 7–9σ (−0.10 of y_fid, LRG 1) and vanishes under the central-hole v2 filter (`DSigma_lensing_hole`).
4. **kSZ zeroing (full run 2026-11-24):** zeroing per cap × 0.1 redshift slice raises the BGS kSZ by 10.2% ± 2.8% (3.7σ;
   0.91 of the change is the predicted N × mean v × mean T term) and moves no LRG full sample by more than 1.4σ (LRG 1
   0.999 ± 0.019); the BGS thirds' shuffle-mean null fails under the catalogue-mean convention and passes per cap × slice.
5. **BGS figure:** θτ is now drawn only for usable fits; BGS has no usable temperature on the fiducial map except its highest stellar-mass third.

## Conventions used throughout

- y: Compton-y (dimensionless) from the v2 filter (`DSigma_lensing`), data minus random positions, **summed over the six
  outer bins R0 ≥ 2.875′** ("outer"; "inner" = the three bins R0 < 2.875′). T220: the same filter on the night tapered
  f220 map (effective beam 1.88′), in μK_CMB, summed the same way. τ: kSZ optical depth, same bins.
- "Data over simulation": the ratio of plain sums over the outer bins; error with the data jackknife and the simulation
  bootstrap in quadrature.
- PTE: probability to exceed the χ² under the model. CAP: compensated aperture photometry (ThumbStack's `diskring`).
- Group differences "hi − lo": highest-proxy group minus lowest (Dn4000: old − young; W3/W1: dustier − less dusty).
- Maps: `nilc-fid` (fiducial y), `nilc-cib_b1.6_T24.0` ("cib": CIB deprojected at β = 1.6, T = 24 K), `nilc-cib-dbeta_*`
  (CIB and its first moment in β deprojected, at the stated β and T). Unless stated, the y maps are at their native 1.6′
  beam.

---

## 1. The y-map family: does a moment-deprojected map remove the deficit?

**Question.** If a CIB residual with a spectrum other than the deprojected one biases y, deprojecting the CIB *and* its
first derivative in β should move y. Script `desi/spec_Y3/tsz_ymap_family.py`, config
`desi/spec_Y3/configs/tsz/ymap_family.yaml`. It reads the Phase 1 stacks of the nine NILC maps (data minus `random-s1`;
the fiducial and CIB-deprojected maps also minus `random-s1+s2`), the six outer bins, jackknife covariance (100 patches,
no Hartlap factor), and the mass-tail simulation stacks (FLAMINGO L1_m9, fgas−8σ, Jet fgas−4σ, TNG300-1; base variant;
lensing-calibrated density; smoothed with a 1.6′ Gaussian). Ratios between maps use the maps' joint covariance.

**Data over FLAMINGO L1_m9** (random-s1 unless marked):

| Map | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| `nilc-fid` | 0.378 ± 0.033 | 0.350 ± 0.029 | 0.272 ± 0.032 | 0.408 ± 0.069 | 0.159 ± 0.025 |
| `nilc-cib_b1.6_T24.0` | 0.406 ± 0.033 | 0.374 ± 0.030 | 0.291 ± 0.032 | 0.452 ± 0.070 | 0.166 ± 0.025 |
| `nilc-cib-dbeta_b1.6_T24.0` | 0.393 ± 0.044 | 0.359 ± 0.046 | 0.283 ± 0.043 | 0.463 ± 0.091 | 0.128 ± 0.032 |
| `nilc-cib-dbeta_b1.6_T10.7` | 0.362 ± 0.047 | 0.342 ± 0.049 | 0.271 ± 0.047 | 0.455 ± 0.097 | 0.100 ± 0.035 |
| `nilc-cib-dbeta_b1.8_T10.7` | 0.389 ± 0.045 | 0.359 ± 0.048 | 0.286 ± 0.045 | 0.472 ± 0.095 | 0.116 ± 0.034 |
| `nilc-cib-dbeta_b1.2_T10.7` | 0.242 ± 0.052 | 0.240 ± 0.051 | 0.183 ± 0.052 | 0.333 ± 0.103 | 0.020 ± 0.037 |
| `nilc-cib_b1.6_T10.7` | 0.244 ± 0.035 | 0.167 ± 0.032 | 0.121 ± 0.032 | 0.217 ± 0.074 | 0.046 ± 0.024 |
| `nilc-cib_b1.2_T10.7` | 0.225 ± 0.038 | 0.131 ± 0.035 | 0.089 ± 0.035 | 0.170 ± 0.080 | 0.019 ± 0.026 |
| `nilc-cib_b1.8_T10.7` | 0.271 ± 0.034 | 0.206 ± 0.030 | 0.155 ± 0.031 | 0.262 ± 0.072 | 0.070 ± 0.024 |
| `nilc-fid`, random-s1+s2 | 0.377 ± 0.027 | 0.361 ± 0.025 | 0.298 ± 0.027 | 0.429 ± 0.057 | 0.140 ± 0.020 |
| `nilc-cib_b1.6_T24.0`, random-s1+s2 | 0.405 ± 0.028 | 0.387 ± 0.026 | 0.320 ± 0.027 | 0.475 ± 0.057 | 0.147 ± 0.021 |

Source: `$TSZ/ymap_family/ymap_family.csv` (columns `FLAMINGO_L1_m9`, `FLAMINGO_L1_m9_err`; also `headline.csv`).
Over the four simulations the LRG bin 1 ratios span 0.338–0.446 (`nilc-fid`), 0.364–0.480 (`nilc-cib_b1.6_T24.0`),
0.352–0.464 (`dbeta_b1.6_T24.0`), 0.324–0.427 (`dbeta_b1.6_T10.7`), 0.348–0.459 (`dbeta_b1.8_T10.7`) and 0.216–0.285
(`dbeta_b1.2_T10.7`) (same file, the four simulation columns).

**Each map over the fiducial y** (same random set, joint covariance):

| Map | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| `nilc-cib_b1.6_T24.0` | 1.075 ± 0.012 | 1.067 ± 0.011 | 1.070 ± 0.019 | 1.107 ± 0.026 | 1.041 ± 0.023 |
| `dbeta_b1.6_T24.0` | 1.039 ± 0.074 | 1.024 ± 0.084 | 1.040 ± 0.107 | 1.134 ± 0.144 | 0.802 ± 0.140 |
| `dbeta_b1.6_T10.7` | 0.958 ± 0.085 | 0.976 ± 0.096 | 0.996 ± 0.121 | 1.115 ± 0.161 | 0.626 ± 0.168 |
| `dbeta_b1.8_T10.7` | 1.028 ± 0.080 | 1.025 ± 0.091 | 1.052 ± 0.114 | 1.156 ± 0.155 | 0.727 ± 0.157 |
| `dbeta_b1.2_T10.7` | 0.639 ± 0.107 | 0.685 ± 0.114 | 0.673 ± 0.148 | 0.816 ± 0.182 | 0.128 ± 0.219 |
| `nilc-cib_b1.6_T10.7` | 0.645 ± 0.042 | 0.476 ± 0.054 | 0.446 ± 0.073 | 0.531 ± 0.098 | 0.288 ± 0.111 |

Source: `$TSZ/ymap_family/ymap_family.csv` (`over_fiducial`, `over_fiducial_err`).

**What it can and cannot show.**
- The moment-deprojected maps at β ≥ 1.6 give the fiducial y within 16% (errors 7–16%) for the LRG bins; the
  first-moment deprojection does not raise y towards the simulations. The low values belong to the CIB-only maps at
  T = 10.7 K (0.33–0.72 of fiducial over β = 1.2–1.8), which the moment deprojection at the same T brings back to
  about 1 for β ≥ 1.6.
- The moment maps are noisier (errors 1.3–1.6 times the fiducial ones, LRG 1), so a shift of 10% or less is not
  excluded.
- A NILC map deprojects a spectrum on the whole sky, not the stacked galaxies' own spectrum: this checks only the
  family of spectra the maps were built for.
- BGS is the exception: its moment-deprojected y is 0.63–0.80 of fiducial (±0.14–0.17), and its CIB-only T = 10.7 K y
  is 0.29 ± 0.11.
- LRG bin 4's lensing fits are not calibrated (`_calibrated = 0` for all four simulations), BGS's TNG300-1 fit neither
  (`README.md`). The stellar-mass thirds were not computed for the moment maps (no stacks exist).
- The reproduction check (81 comparisons against `$TSZ/mass_tail/summary/rows.csv`) is enforced (`reproduce.csv`).

**Provisional reading.** For the LRG samples the deficit relative to the simulations is the same, within 10–15%, on
every NILC map that deprojects the CIB with β ≥ 1.6 or its first moment; a CIB residual of the kind these maps remove is
not its cause. BGS reacts more strongly to the deprojection than the LRGs.

Figures: `$TSZ/ymap_family/figures/ymap_family_{LRG_z1,LRG_z2,LRG_z3,LRG_z4,BGS}.png`.

---

## 2. Planck used only for the dust spectrum

**Question.** The six-band fit of `docs/tsz_planck_dust_results.md` fits the dust spectrum on all six bands, including
f090 and f150 where the tSZ lives. Here the spectrum comes from bands where dust dominates: `dust4` = f220 + Planck
353/545/857 GHz (tSZ term kept) and `dust3` = Planck 353/545/857 GHz alone; the six-band and `dust4` fits are also
repeated on the inner (R = 5–9′) and outer (11–15′) 5′ apertures separately. Each spectrum (β, T_d observer frame) is
then fixed in the three-band (f090/f150/f220) fit of the v2-filter profile at ACT resolution (night tapered trio,
effective beam 1.88′, data minus `random-s1+s2`). Script `tsz_planck_dust.py` (with `tsz_sed.py`), config
`desi/spec_Y3/configs/tsz/planck_dust_spectrum_only.yaml`; the 5′ CAP stacks, covariance, Hartlap factor and (β, T_d)
grid are those of `planck_dust_fit.yaml`.

**Three-band y at ACT resolution over the tapered fiducial y map** (sum over R0 ≥ 2.875′; first column β free at
T_d = 20 K; the others with (β, T_d) fixed to each 5′ spectrum; in brackets the change against the six-band spectrum):

| Sample | β free, 20 K | six-band | f220 + Planck (`dust4`) | Planck only (`dust3`) | error at fixed β |
|---|---|---|---|---|---|
| LRG 1 | 0.961 | 0.958 | 1.019 (+6.4%) | 1.005 (+4.9%) | ±0.10 |
| LRG 2 | 0.885 | 1.034 | 1.008 (−2.5%) | 1.031 (−0.3%) | ±0.10 |
| LRG 3 | 0.914 | 0.997 | 1.064 (+6.7%) | 1.169 (+17.2%) | ±0.13–0.14 |
| LRG 4 | 1.018 | 0.945 | 0.940 (−0.5%) | 1.160 (+22.7%) | ±0.15–0.17 |
| BGS | 0.623 | 0.713 | 0.845 (+18.4%) | 0.856 (+20.1%) | ±0.18 |

Source: `$TSZ/planck_dust_spectrum_only/act_refit_spectra.csv` (`sum_ratio_nilc-fid-cb1.6-t8400-11400` and `_err`).
The errors are at fixed spectrum and largely common to the columns (same data); the change between columns is driven
by the spectrum. Against the β-free row the changes are larger (up to +17% for LRG 2 with the six-band spectrum, +28%
for LRG 3 with `dust3`).

Caveats recorded in the table: the `dust3` spectrum's β profile does not reach Δχ² = 1 inside the grid on one side for
every sample, and `dust4` for LRG 1 and LRG 4 (only one end point propagated; `interval` column); the BGS β-free row sits
at the grid bound (β = 3.5); the Planck-only
spectra fit the ACT-resolution profile worse (level 1 χ² 12.7/9 against 8.4/9 for LRG 1, 30.7/9 against 17.0/9 for
LRG 4, 121.7/9 against 87.1/9 for BGS; `chi2_level1`). Rows at the grid bound (`at_grid_edge = 1`): `dust4_outer` for
LRG 1, LRG 3, LRG 4 and BGS; `six_outer` for LRG 3 and BGS. Those are not quotable (e.g. BGS `six_outer` gives 1.62 at
β = 0.49, T_d = 4 K, χ² 231/9).

**One spectrum at every scale?** At 5′, one spectrum for the inner and one for the outer apertures against a single
spectrum (2 more parameters):

| Sample | six-band: Δχ², PTE | `dust4`: Δχ², PTE |
|---|---|---|
| LRG 1 | 3.09, 0.21 | 3.53, 0.17 |
| LRG 2 | 5.27, 0.072 | 1.91, 0.39 |
| LRG 3 | 1.64, 0.44 | 2.46, 0.29 |
| LRG 4 | 3.73, 0.15 | 3.58, 0.17 |
| BGS | 4.56, 0.10 | 2.02, 0.36 |

Source: `$TSZ/planck_dust_spectrum_only/spectrum_split.csv` (`dchi2_two_vs_one`, `pte_two_vs_one`). The correlation
matrices inverted have condition numbers 1.6e6–2.1e6 (six-band, 36 × 36) and 4.9e4–7.6e4 (`dust4`, 24 × 24)
(`cov_corr_cond`), so these tests are indicative only (the file says so).

**β at ACT resolution, inner against outer bins** (T_d = 20 K, three bands, data minus random-s1+s2, jackknife with
Hartlap factor; each region fitted on its own covariance block):

| Sample | one β | β inner bins alone (R0 < 2.875′) | β outer bins alone (R0 ≥ 2.875′) | y outer, outer β over one β |
|---|---|---|---|---|
| LRG 1 | 2.15 (1.81–2.50) | 2.18 (1.86–2.50) | 2.09 (1.66–2.52) | 1.007 ± 0.022 |
| LRG 2 | 2.44 (2.15–2.74) | 2.40 (2.09–2.72) | 2.51 (2.18–2.86) | 0.997 ± 0.025 |
| LRG 3 | 2.44 (2.05–2.83) | 2.51 (2.14–2.87) | 2.07 (1.58–2.55) | 1.134 ± 0.056 |
| LRG 4 | 3.34 (2.70–grid) | 3.27 (2.63–grid) | 3.5 (grid bound; 2.92–) | 1.024 ± 0.045 |
| BGS | 3.5 (grid bound) | 3.5 (grid bound) | 3.5 (grid bound) | 0.941 ± 0.042 |

Source: `$TSZ/planck_dust_spectrum_only/beta_gradient/beta_gradient_summary.csv` (rows `one beta`, `inner bins alone`,
`outer bins alone`; intervals Δχ² = 1).

**What was blanked and why.** The joint fits (`split`: β_inner and β_outer fitted together on the full covariance;
`linear`: β linear in R0) invert the 27 × 27 jackknife correlation of three bands × nine bins, condition number about
2e7 with 100 patches. Their intervals and Δχ² are not reliable and are blanked in `beta_gradient_summary.csv` (flag
`joint_unreliable`; the raw values stay in `beta_gradient_summary_raw.csv` and must not be quoted). Usable: the
one-β rows (their interval agrees with the separate fits) and the inner-alone (9 × 9 block, condition number about 1e3)
and outer-alone (18 × 18 block, about 1e5, at the flag's threshold; the less secure of the two) rows.

**What it can and cannot show.** It removes the tSZ bands from the spectrum fit, which answers "is the six-band dust
spectrum pulled by the tSZ?" for LRG bins 1–2 (no: under 7%). It still assumes one modified blackbody, the same from 1′
to 6′ as at 5–15′, and the Planck maps are not source-subtracted while the ACT maps are (`README.md`). With Planck alone
the spectrum is poorly bounded (one-sided intervals), and for LRG 3, LRG 4 and BGS it moves y by 17–23%.

**Provisional reading.** For LRG bins 1 and 2 the ACT-resolution y is insensitive (under 7%) to where the dust spectrum
comes from; for LRG bins 3–4 and BGS a Planck-only spectrum raises y by about 20%, well short of the factor 2.5–3 to the
simulations (17–23%). No inner/outer difference in β is seen where it can be measured (LRG 1–3, within 1σ).

Figures: `$TSZ/planck_dust_spectrum_only/figures/planck_dust_spectrum_only_{sample}.png`,
`$TSZ/planck_dust_spectrum_only/beta_gradient/figures/beta_gradient_{sample}.png`.

---

## 3. The dust / star-formation split (LRG only)

**Question.** Without any spectral model: split each LRG sample into groups by a per-galaxy dust or star-formation
proxy at matched stellar mass and redshift, and ask whether the stacked y changes with the proxy as the stacked 220 GHz
signal (a dust tracer; the tSZ is null there) does. Script `desi/spec_Y3/tsz_dust_split.py`, config
`desi/spec_Y3/configs/tsz/dust_split.yaml`; selections from `make_tsz_extra_selections.py`
(`configs/tsz/extra_selections_LRG.yaml`); stacks from the joint-group configs `configs/tsz/massdiff_stack_{sample}_{v2,hole1.96,hole2.59}.yaml`
(`tsz_stack.py`, data minus `random-s1+s2`, 200 k-means jackknife patches shared by every group and the full sample)
and `configs/tsz/massdiff_ksz_LRG.yaml` (`tsz_hole_ksz.py`). BGS is excluded: its catalogues carry no TARGETID to match
the spectroscopic value-added catalogue (U42).

### 3.1 Proxies and matching

- **Dn4000** (4000 Å break; high = old stellar population): measured (`dn4000`) and from the continuum model
  (`dn4000model`), halves and quartiles. **W3/W1** (WISE 12 μm over 3.4 μm flux; high = more warm dust / star formation):
  halves only (S73).
- Source: DESI DR2 FastSpecFit value-added catalogue, `loa` v2.0, dark-time files, read from the checksum-verified
  scratch copy `/pscratch/sd/r/rhliu/projects/Weak_lensing/desi/fastspecfit_loa_v2.0/catalogs/` (never the CFS
  original); slim tables in `$TSZ/external/fastspecfit_loa_v2.0_slim/`.
- Matching: groups ranked inside 40 stellar-mass cells × 5 redshift slices (`-m40-` selections), so every group has the
  same stellar-mass and redshift distribution up to the residuals below.
- Objects whose FastSpecFit redshift differs from the catalogue's by more than 1e-3 are excluded from every proxy
  selection (unexplained; one unchecked guess in the README is different spectral coadds).

| Sample | Halves: n per group | Largest Δ mean log M* between groups (halves / quartiles), dex | Largest Δ mean z (halves) | Excluded for redshift | Median W3 S/N |
|---|---|---|---|---|---|
| LRG 1 | 296,694–297,817 | Dn4000 0.0067 / 0.0111; model 0.0078 / 0.0130; W3/W1 0.0009 | ≤ 0.0006 | 285 | 1.21 |
| LRG 2 | 456,018–457,616 | 0.0072 / 0.0126; 0.0082 / 0.0139; 0.0001 | ≤ 0.0004 | 592 | 0.65 |
| LRG 3 | 361,981–363,200 | 0.0042 / 0.0072; 0.0048 / 0.0080; 0.0016 | ≤ 0.0004 | 1,128 | 0.32 |
| LRG 4 | 146,477–147,174 | 0.0051 / 0.0086; 0.0051 / 0.0088; 0.0017 | ≤ 0.0007 | 754 | 0.29 |

Source: `$TSZ/selections/summary/extra/dust_matching_extra_selections_LRG.csv` (rows `cells_tag = m40`;
`group_counts`, `max_dmean_logmstar`, `max_dmean_z`, `n_z_mismatch_with_mass`, `w3_snr_p50`); redshift mismatch among all
matched objects (286, 595, 1,136, 762) in `README_extra_selections_LRG.csv`. The residual mass difference sits almost
entirely in the lowest mass slice (Dn4000 quartiles, LRG 1: 0.41 dex inside it, 0.0009 dex without it;
`max_dmean_logmstar_in_lowest_mass_slice`, `..._without_lowest_mass_slice`).

W3/W1 quartiles are not used: their extreme quartiles collect shallow WISE sky (median σ_W3 37.94 and 37.83 against
36.13 and 36.31 in the middle quartiles; fraction at |b| < 30° 0.088 and 0.087 against 0.078 and 0.079, LRG 1), while
the halves are symmetric (37.07 / 37.08; 0.083 / 0.083). Same file, `sigma_w3_median_by_group` (catalogue units, not
checked) and `frac_abs_b_lt30_by_group`.

### 3.2 Group differences, the v2 filter (`DSigma_lensing`), halves

| Sample | Proxy | Δy `nilc-fid` | Δy `nilc-cib` | ΔT220 [μK] | Δ(fid − cib) | Δτ (catalogue mean) |
|---|---|---|---|---|---|---|
| LRG 1 | Dn4000 | +7.85e-8 ± 1.84e-8 | +7.26e-8 ± 1.83e-8 | −1.11 ± 0.23 | +5.9e-9 ± 2.5e-9 | +1.1e-5 ± 9.3e-5 |
| LRG 1 | Dn4000 model | +1.035e-7 ± 1.74e-8 | +9.88e-8 ± 1.76e-8 | −0.48 ± 0.23 | +4.7e-9 ± 2.5e-9 | +1.4e-5 ± 8.3e-5 |
| LRG 1 | W3/W1 | −5.00e-8 ± 1.78e-8 | −3.18e-8 ± 1.78e-8 | +1.52 ± 0.24 | −1.83e-8 ± 2.3e-9 | +5e-6 ± 8.3e-5 |
| LRG 2 | Dn4000 | +5.70e-8 ± 1.52e-8 | +4.78e-8 ± 1.52e-8 | −0.55 ± 0.20 | +9.1e-9 ± 2.0e-9 | −5.2e-5 ± 7.2e-5 |
| LRG 2 | Dn4000 model | +6.96e-8 ± 1.36e-8 | +5.34e-8 ± 1.37e-8 | −0.99 ± 0.21 | +1.62e-8 ± 2.3e-9 | +4e-6 ± 6.6e-5 |
| LRG 2 | W3/W1 | −3.83e-8 ± 1.48e-8 | −1.81e-8 ± 1.48e-8 | +1.00 ± 0.21 | −2.02e-8 ± 2.3e-9 | −6.0e-5 ± 5.9e-5 |
| LRG 3 | Dn4000 | +2.92e-8 ± 1.48e-8 | +1.81e-8 ± 1.47e-8 | −0.77 ± 0.21 | +1.11e-8 ± 2.0e-9 | −6.4e-5 ± 7.3e-5 |
| LRG 3 | Dn4000 model | +3.70e-8 ± 1.57e-8 | +1.36e-8 ± 1.58e-8 | −1.02 ± 0.24 | +2.34e-8 ± 2.5e-9 | −3.2e-5 ± 7.5e-5 |
| LRG 3 | W3/W1 | −2.62e-8 ± 1.72e-8 | −4.3e-9 ± 1.71e-8 | +0.83 ± 0.25 | −2.19e-8 ± 2.3e-9 | +1.08e-4 ± 7.4e-5 |
| LRG 4 | Dn4000 | +4e-10 ± 2.52e-8 | −1.30e-8 ± 2.53e-8 | −0.09 ± 0.35 | +1.34e-8 ± 3.3e-9 | +9.3e-5 ± 1.12e-4 |
| LRG 4 | Dn4000 model | +4.88e-8 ± 2.59e-8 | +3.52e-8 ± 2.58e-8 | −0.34 ± 0.35 | +1.37e-8 ± 3.3e-9 | +1.70e-4 ± 1.24e-4 |
| LRG 4 | W3/W1 | +9e-10 ± 2.42e-8 | +2.73e-8 ± 2.39e-8 | +1.47 ± 0.37 | −2.64e-8 ± 3.7e-9 | +2.06e-4 ± 1.19e-4 |

Source: `$TSZ/dust_split/differences.csv` (`region = outer`, `filter = DSigma_lensing`, splits `dust_*_m40_q2`;
`hilo`, `hilo_err_jk`). Full samples for scale: y_fid 1.447e-7 ± 1.07e-8, 1.304e-7 ± 8.6e-9, 1.065e-7 ± 9.6e-9,
1.233e-7 ± 1.44e-8; T220 1.25 ± 0.14, 1.19 ± 0.12, 0.88 ± 0.13, 0.72 ± 0.20 μK; fid − cib −1.07e-8, −9.1e-9, −8.0e-9,
−1.33e-8 (LRG 1–4; `full`). Errors from the joint jackknife; the bootstrap errors (`hilo_err_boot`) agree within about
10%. The residual stellar-mass mismatch predicts Δy_fid = +4.5e-9 (LRG 1 Dn4000 halves; `mass_expected_hilo`), 6% of the
measured difference. Dn4000 quartiles (LRG 1, q3 − q0): Δy_fid +1.365e-7 ± 2.47e-8, ΔT220 −1.06 ± 0.35 μK (same file).

- The proxies separate T220 in LRG bins 1–3 at 2.8–6.2σ, except model Dn4000 in LRG 1 (2.1σ); in LRG 4 only W3/W1
  does (4.0σ).
- The map difference `nilc-fid` − `nilc-cib` changes with the proxy in every bin: with W3/W1 at −7.8, −8.8, −9.4,
  −7.2σ (LRG 1–4), with the two Dn4000 proxies in the opposite direction at 1.9–9.4σ. Since the true tSZ cancels in
  that difference, this is a proxy dependence of the *differential* foreground leakage between the two maps.
- τ does not discriminate: its group-difference errors (5.9e-5 to 1.2e-4) are comparable to the full-sample τ
  (4.7e-5 to 1.6e-4), so the 10–30% halo-mass differences of 3.4 are invisible; `y_over_tau.csv` has the high − low
  differences of y/τ at 0.7–1.1σ for LRG 1. Uninformative, not flat.

### 3.3 The same under the central-hole v2 filter (`DSigma_lensing_hole`, 1.96′ hole; column `DSigma_lensing_hole1.96`)

| Sample | Proxy | Δy `nilc-fid` | Δy `nilc-cib` | ΔT220 [μK] | Δ(fid − cib) |
|---|---|---|---|---|---|
| LRG 1 | Dn4000 | +2.61e-8 ± 1.37e-8 | +2.72e-8 ± 1.40e-8 | −0.58 ± 0.17 | −1.2e-9 ± 3.7e-9 |
| LRG 1 | Dn4000 model | +4.85e-8 ± 1.30e-8 | +5.34e-8 ± 1.35e-8 | −0.18 ± 0.18 | −4.9e-9 ± 4.2e-9 |
| LRG 1 | W3/W1 | −2.01e-8 ± 1.37e-8 | −2.14e-8 ± 1.40e-8 | +0.84 ± 0.17 | +1.4e-9 ± 3.4e-9 |
| LRG 2 | Dn4000 | +1.51e-8 ± 1.11e-8 | +1.60e-8 ± 1.13e-8 | −0.20 ± 0.14 | −9e-10 ± 3.1e-9 |
| LRG 2 | Dn4000 model | +1.69e-8 ± 1.07e-8 | +1.28e-8 ± 1.12e-8 | −0.52 ± 0.15 | +4.1e-9 ± 3.1e-9 |
| LRG 2 | W3/W1 | −5.5e-9 ± 1.15e-8 | −1.8e-9 ± 1.18e-8 | +0.43 ± 0.15 | −3.7e-9 ± 3.4e-9 |

Source: `$TSZ/dust_split/differences.csv` (`filter = DSigma_lensing_hole1.96`, outer, halves). Full samples: y_fid
9.69e-8 ± 7.9e-9 (LRG 1), 8.28e-8 ± 6.4e-9 (LRG 2); fid − cib **+**1.18e-8 and +1.01e-8 (the sign of fid − cib is the
opposite of the v2 filter's). For LRG 3–4 the W3/W1 map-difference trend under the 1.96′ hole is −2.4σ in both, and the
model-Dn4000 one +3.5σ in LRG 3 (same file). With the 2.59′ hole (LRG 1): W3/W1 +4.4e-9 ± 3.3e-9, Dn4000 −2e-10 ±
3.5e-9 (`DSigma_lensing_hole2.59`).

**Retained fraction** (y under the 1.96′ hole over y under the v2 filter, per group; joint jackknife):

| Sample | Proxy | `nilc-fid`: lo, hi, hi − lo | `nilc-cib`: hi − lo |
|---|---|---|---|
| LRG 1 | Dn4000 | 0.794, 0.598, −0.196 ± 0.043 | −0.085 ± 0.044 |
| LRG 1 | Dn4000 model | 0.782, 0.618, −0.164 ± 0.044 | −0.006 ± 0.047 |
| LRG 1 | W3/W1 | 0.631, 0.726, +0.095 ± 0.038 | −0.026 ± 0.041 |
| LRG 2 | Dn4000 | 0.741, 0.570, −0.172 ± 0.032 | −0.067 ± 0.037 |
| LRG 2 | Dn4000 model | 0.780, 0.553, −0.227 ± 0.038 | −0.112 ± 0.041 |
| LRG 2 | W3/W1 | 0.574, 0.722, +0.148 ± 0.035 | +0.055 ± 0.041 |

Source: `$TSZ/dust_split/retained.csv` (`filter = DSigma_lensing_hole1.96`, `over = DSigma_lensing`). Full samples: 0.669
± 0.018 (fid) and 0.548 ± 0.022 (cib), LRG 1.

The young and the dusty halves keep more of their fiducial y under the hole; on the CIB-deprojected map the difference
is smaller and mostly within 2σ. This is what central dust filling the fiducial map's centre would do; it is also what
a more centrally concentrated y profile in the more massive (old) half would do. The retained fractions alone do not
separate the two.

### 3.4 Lensing v2.1 in the same halves

Lensing v2.1 (DESIxHSC-Lensing, HSC Y3; product `/pscratch/sd/r/rhliu/projects/Weak_lensing/hsc/products/spec_Y3_v2.1_dustsplit_rows/`)
in the same groups: ΔΣ [comoving M☉/pc², lens magnification removed] summed over the six lensing bins matching the
outer tSZ bins (and over all nine), difference high − low over the groups' mean, jackknife over the 100 fields the groups
share. Only the lenses with HSC source pairs enter (about 9% of each group: 19,959 of 217,190 in the young Dn4000 half of
LRG 1); their mean log M* and z agree between halves to 0.010 dex and 0.0011 (quartiles: 0.015 dex and 0.0021)
(`logmstar_mean_with_pairs`, `z_mean_with_pairs`).

| Sample | Dn4000: outer six / all nine | Dn4000 model: outer six / all nine | W3/W1: outer six / all nine |
|---|---|---|---|
| LRG 1 | +0.258 ± 0.076 / +0.229 ± 0.043 | +0.136 ± 0.079 / +0.175 ± 0.041 | −0.111 ± 0.079 / −0.114 ± 0.044 |
| LRG 2 | +0.145 ± 0.088 / +0.261 ± 0.054 | +0.122 ± 0.089 / +0.247 ± 0.057 | +0.204 ± 0.096 / +0.015 ± 0.053 |
| LRG 3 | +0.078 ± 0.200 / +0.210 ± 0.118 | +0.177 ± 0.211 / +0.144 ± 0.114 | −0.144 ± 0.202 / −0.106 ± 0.114 |
| LRG 4 | −0.453 ± 0.510 / −0.593 ± 0.307 | −0.232 ± 0.421 / −0.308 ± 0.278 | +0.583 ± 0.442 / +0.354 ± 0.286 |

Source: `$TSZ/dust_split/lensing_groups.csv` (`diff_outer6_over_mean`, `diff_all9_over_mean` and errors). Dn4000
quartiles, LRG 1 (q3 − q0): +0.326 ± 0.100 / +0.282 ± 0.063. The model-Dn4000 quartile products are missing
(`$TSZ/dust_split/missing.md`).

The old half is more massive in LRG 1 (3.4σ in the outer bins, 5σ over all nine) and LRG 2 (all nine). **The Dn4000
split is therefore not a clean dust test**: part of its y difference is halo mass. In LRG 2 the W3/W1 outer-six value
(+0.20 ± 0.10: the dustier half *more* massive) disagrees with its all-nine value (+0.02 ± 0.05) and with LRG 1's sign;
the residual in 3.5 for that row rests on the outer-six number.

### 3.5 The mass-expected difference and the residual

Assumption of this step (stated in the outputs): y depends on the groups only through halo mass as traced by ΔΣ,
d ln y = p d ln ΔΣ. p is the least-squares slope of ln y against ln ΔΣ across the stellar-mass thirds of the same
sample, filter and map (tSZ thirds from the joint stack; lensing thirds from `spec_Y3_v2.1_dropneg` for LRG 1 and
`spec_Y3_v2.1` for the others, outer six bins, treated as independent); errors of the tSZ (jackknife, p refitted per
sample) and of the lensing (field jackknife; draws of the thirds) added in quadrature.

| Sample | p, `nilc-fid` | p, `nilc-cib` | p, three-band (six-band spectrum) | p, `nilc-fid`, 1.96′ hole |
|---|---|---|---|---|
| LRG 1 | 1.57 ± 0.32 | 1.50 ± 0.29 | 2.38 ± 1.24 | 0.99 ± 0.21 |
| LRG 2 | 1.06 ± 0.28 | 0.97 ± 0.25 | 1.06 ± 0.34 | 0.69 ± 0.21 |
| LRG 3 | 1.75 ± 1.89 | 1.65 ± 1.79 | 2.80 ± 2.85 | 1.33 ± 1.44 |
| LRG 4 | 0.86 ± 2.60 | 0.81 ± 2.30 | 1.62 ± 1.99 | 0.44 ± 1.55 |

Source: `$TSZ/dust_split/p_fit.csv`. LRG 1 lensing thirds: 5.82, 10.00, 19.21 M☉/pc² (outer-six sums). p is
unconstrained for LRG 3–4 (lensing thirds not monotonic in LRG 4), and NaN for the three-band route under the 2.59′
hole (LRG 1: lowest third negative).

**Measured, expected and residual d ln y** (high − low over the mean of the two halves; v2 filter, fitted p):

| Sample | Proxy | d ln ΔΣ | `nilc-fid`: measured / expected / residual | `nilc-cib`: residual |
|---|---|---|---|---|
| LRG 1 | Dn4000 | +0.258 ± 0.076 | +0.539 ± 0.125 / +0.404 ± 0.145 / +0.135 ± 0.187 | +0.078 ± 0.175 |
| LRG 1 | Dn4000 model | +0.136 ± 0.079 | +0.710 ± 0.127 / +0.214 ± 0.131 / +0.497 ± 0.177 | +0.428 ± 0.168 |
| LRG 1 | W3/W1 | −0.111 ± 0.079 | −0.343 ± 0.122 / −0.174 ± 0.129 / −0.170 ± 0.178 | −0.037 ± 0.168 |
| LRG 2 | Dn4000 | +0.144 ± 0.088 | +0.439 ± 0.123 / +0.153 ± 0.102 / +0.286 ± 0.152 | +0.205 ± 0.140 |
| LRG 2 | Dn4000 model | +0.122 ± 0.089 | +0.535 ± 0.112 / +0.129 ± 0.101 / +0.406 ± 0.143 | +0.265 ± 0.132 |
| LRG 2 | W3/W1 | +0.204 ± 0.096 | −0.294 ± 0.115 / +0.217 ± 0.117 / −0.511 ± 0.164 | −0.328 ± 0.151 |

Source: `$TSZ/dust_split/mass_vs_leakage.csv` (`p_kind = fitted on the thirds`, `grouping = q2`, `filter =
DSigma_lensing`). Under the 1.96′ hole (same file) the LRG 1 residuals on `nilc-fid` are +0.013 ± 0.166 (Dn4000), +0.362
± 0.157 (model Dn4000), −0.095 ± 0.162 (W3/W1); LRG 2: +0.083 ± 0.147, +0.120 ± 0.143, −0.208 ± 0.161. Dn4000 quartiles,
LRG 1, v2 filter: measured +0.997 ± 0.189, expected +0.489 ± 0.181, residual +0.509 ± 0.252. LRG 3–4 residuals have
errors of 0.4–1.6 (p unconstrained). The file also carries p fixed at 2 and 2.5 as brackets.

### 3.6 The leakage estimate from the map difference

For a route r, the leakage slope s = Δr / ΔT220 between the halves, and the implied bias of the full sample is
s × T220_full / y_full (a fraction of the fiducial full-sample y). Applied to r = `nilc-fid` − `nilc-cib`, where the
true tSZ and its halo-mass dependence cancel (no mass term), it measures how much more dust leaks into the fiducial
map than into the CIB-deprojected one; it says nothing about the leakage common to both maps. Intervals are Fieller
confidence sets of Δr/ΔT220 from the 2 × 2 joint-jackknife covariance (calibrated on synthetic splits at 3–4.5σ).

| Sample | Filter | Proxy (T220 separation) | Bias fraction of y_fid | 68% set | 95% set |
|---|---|---|---|---|---|
| LRG 1 | v2 filter | W3/W1 (6.2σ) | −0.104 | [−0.126, −0.086] | [−0.155, −0.072] |
| LRG 1 | v2 filter | Dn4000 (4.9σ) | −0.046 | [−0.068, −0.026] | [−0.096, −0.008] |
| LRG 2 | v2 filter | W3/W1 (4.9σ) | −0.185 | [−0.227, −0.156] | [−0.292, −0.134] |
| LRG 2 | v2 filter | Dn4000 (2.8σ) | −0.151 | [−0.229, −0.109] | [−0.462, −0.081] |
| LRG 1 | 1.96′ hole | W3/W1 (4.9σ) | +0.006 | [−0.008, +0.023] | [−0.022, +0.044] |
| LRG 2 | 1.96′ hole | W3/W1 (2.9σ) | −0.041 | [−0.074, −0.005] | [−0.121, +0.054] |

Source: `$TSZ/dust_split/mass_vs_leakage.csv` (`route = ydiff:fid-cib`, `T_f220_bias_frac`, `T_f220_bias_frac68_lo/hi`,
`T_f220_bias_frac95_lo/hi`, `T_f220_dx_snr`); the same values in `leakage.csv`. Only rows with |ΔT220|/err ≥ 5 are
"usable" for a slope in `leakage.csv`: LRG 1 W3/W1 halves, and the model-Dn4000 quartiles of LRG 2 (ydiff −0.127 ±
0.031) and LRG 3 (−0.147 ± 0.038), all with the v2 filter; the others are flagged "s not quoted, use the Fieller set"
(≥ 3σ) or "s unconstrained" (< 3σ). Both proxies give the same sign for the differential leakage.

For the fiducial y itself (route `nilc-fid`, T220 regressor), the usable halves row, LRG 1 W3/W1, gives −0.284 ± 0.124 of
y_fid before the mass term (`leakage.csv`) and −0.140, 68% [−0.298, +0.007], 95% [−0.473, +0.149] after subtracting the
lensing-expected part (`mass_vs_leakage.csv`); on `nilc-cib` −0.168 ± 0.105 and −0.031 [−0.174, +0.108]. The usable
model-Dn4000 quartile rows give −0.51 ± 0.14 (LRG 2) and −0.29 ± 0.12 (LRG 3) before any mass term; these quartiles have
no lensing (products missing), so the halo-mass part cannot be removed from them. The
model-Dn4000 rows under the 1.96′ hole (Fieller ends −242 and −308) must not be quoted: T220 is separated at 1σ there.

### 3.7 Caveats of the dust split

- Every leakage reading assumes the true y does not depend on the proxy at fixed M* and z, or only through the halo
  mass that ΔΣ traces. Quiescent galaxies sit in more massive haloes at fixed M* (seen here in the lensing for Dn4000)
  and carry less dust, which gives a negative y–T220 slope with no leakage.
- The proxies trace the stacked galaxy, not dust in satellites or neighbours inside the aperture. W3 is mostly noise for
  LRGs (median S/N 1.21 in LRG 1 down to 0.29 in LRG 4), so the W3/W1 split is diluted and partly a split on WISE depth.
- T220 (tapered map, 1.88′) and the y maps (1.6′) are not at one beam; the slope relates sums at two beams and assumes one
  linear leakage coefficient for the whole sample. T220 = 0 is not exactly the no-dust point.
- The three-band routes are conditional on β, and their fitted y and dust amplitude are anticorrelated by construction
  (noise slope of the sign "dust lowers y"; `null_expectation_mc`, `s_bc` in `leakage.csv`).
- The lensing uses the 9% of lenses with HSC pairs; the tSZ uses all of them; the lensing keeps the v2 filter's radial
  bins for the central-hole filters.
- Group descriptions are over every member; the stacks keep about 73% of them (masks).
- p comes from three points (the stellar-mass thirds) and is noisy; the residuals carry its error.

### 3.8 Provisional reading

- y depends on Dn4000 at fixed stellar mass and redshift, mostly through halo mass: in LRG 1 the lensing difference
  explains the measured Dn4000 difference to within 1σ (residual +0.14 ± 0.19 in ln y; +0.01 ± 0.17 under the hole). The
  model-Dn4000 split leaves +0.50 ± 0.18 (2.8σ; +0.36 ± 0.16 under the hole) and the Dn4000 quartiles +0.51 ± 0.25: the
  older group has more y than its lensing predicts. A dust deficit in the younger (dustier) group gives this sign, and
  so does any halo property at fixed ΔΣ that raises y in old galaxies; the split does not tell them apart.
- The fiducial map carries a dust leakage that the CIB-deprojected map does not, of about −10% of y_fid in LRG 1 and
  −19% in LRG 2 (68% sets above), and it lives inside 1.96′: the central-hole filter removes it (+0.006 [−0.008, +0.023]
  in LRG 1). This is a statement about the difference between two maps; the leakage common to both is not measured by it.
- For the fiducial y itself, the one usable estimate (LRG 1, W3/W1, after the mass term) is −0.14 with a 68% set reaching
  zero. Nothing here supports a dust deficit of the size of the factor 2.5–3 to the simulations; the LRG 2 W3/W1
  residual (−0.51 ± 0.16) depends on a lensing difference whose outer-six and all-nine values disagree.

Figures: `$TSZ/dust_split/figures/dust_split_{LRG_z1,...,LRG_z4}_{groups,y_vs_T220,mass_vs_leakage}.png`.

---

## 4. kSZ mean-velocity zeroing

**Question.** The kSZ estimator removes a mean line-of-sight velocity before weighting; if the stacked objects keep a
non-zero mean velocity v̄ and the filtered temperature has a non-zero mean T̄ (tSZ, CIB residuals), the stack picks up
a term N v̄ T̄ that is not kSZ. BGS production catalogues are not zeroed per cap or per redshift slice. Script
`desi/spec_Y3/tsz_ksz_zeroing.py`, config `desi/spec_Y3/configs/tsz/ksz_zeroing.yaml`, offline on the production
per-object files of the v2 filter (read only). Estimator: T = std(v) Σ v_i T_i / Σ v_i², v_i = −(vR_i − μ_i)/c, over
the stacked objects; τ = T / (r_V T_CMB v_los/c) with r_V = 0.65 (LRG), 0.64 (BGS), v_los = 300 km/s.

| Scheme | Mean μ_i taken over | Groups |
|---|---|---|
| `catalogue` | all catalogue rows (production) | one |
| `cap`, `cap_dz0.1`, `cap_dz0.05` | catalogue rows | Galactic cap; cap × redshift slices of 0.1 / 0.05 |
| `stacked`, `stacked_cap`, `stacked_cap_dz0.1`, `stacked_cap_dz0.05` | the set's stacked objects | as above |
| `subset_mean`, `subset_cap_dz0.1` | the selection's catalogue rows (production mass-bin convention) | one; cap × 0.1 |

Errors: 10,000 object resamples shared by every scheme (differences from the same draws); 200 velocity shuffles. Source
of the scheme definitions: `$TSZ/ksz_zeroing/README.md`.

### 4.1 LRG bin 1 (full run)

kSZ summed over the six outer bins, and each scheme over the production one (`catalogue`), with the error of the
difference from the same resamples:

| Set | `catalogue` [μK] | `cap_dz0.1` | `cap_dz0.05` | `stacked` | `stacked_cap_dz0.1` | `subset_mean` |
|---|---|---|---|---|---|---|
| full | 0.286 ± 0.074 | 0.999 ± 0.019 | 0.989 ± 0.022 | 1.019 ± 0.003 | 1.019 ± 0.017 | – |
| M* third 0 | 0.178 ± 0.129 | 1.047 ± 0.052 | 1.024 ± 0.063 | 1.001 ± 0.010 | 1.042 ± 0.049 | 1.000 ± 0.001 |
| M* third 1 | 0.226 ± 0.128 | 0.969 ± 0.041 | 0.965 ± 0.048 | 1.016 ± 0.006 | 0.989 ± 0.036 | 1.003 ± 0.001 |
| M* third 2 | 0.444 ± 0.129 | 0.993 ± 0.021 | 0.985 ± 0.025 | 1.020 ± 0.002 | 1.026 ± 0.019 | 0.989 ± 0.001 |

Source: `$TSZ/ksz_zeroing/LRG_z1/summary.csv` (`ksz_sum_outer6_uK`, `ratio_outer6_vs_catalogue`,
`ratio_outer6_vs_catalogue_err`). `cap` equals `catalogue` exactly (the LRG catalogues were already zeroed per cap). The
`stacked` schemes move the full sample by +1.9% at 7.1σ (difference error from the same draws): small but resolved; the
stacked objects' mean velocity residual under `catalogue` is −2.32 km/s (`mean_vR_residual_stacked_km_s`). The
`subset_mean` against `catalogue` difference of the highest third is −1.1% at 9.8σ. Recomputing the group means inside
each resample (`stacked_cap_dz0.1`) changes the errors of the sums by under 0.1%, and those of the differences from
`catalogue` by up to 8% (highest third: 0.0083 to 0.0090 μK, significance 1.38 to 1.27) (`recompute.csv`).

Velocity-shuffle mean (outer six, μK) and its expectation N v̄ T̄: full sample +0.0016 ± 0.0051 against −0.0055
(PTE of measured against expected 0.77); third 0, `catalogue`: the mean is not null (PTE against zero 7.2e-5, all bins)
but equals its expectation (PTE 0.86). Source: same file (`shuffle_mean_outer6_uK`, `shuffle_mean_outer6_pred_uK`,
`shuffle_null_pte`, `shuffle_mean_vs_pred_pte`).

### 4.2 BGS (full run, 2026-11-24: 10,000 resamples, 200 shuffles)

kSZ summed over the six outer bins under the production convention (`catalogue`), and each scheme over it, with the error
of the ratio and, in brackets, the significance of the difference, both from the same resamples:

| Set | `catalogue` [μK] | `cap` | `cap_dz0.1` | `cap_dz0.05` | `stacked` | `stacked_cap_dz0.1` | `subset_mean` | `subset_cap_dz0.1` | `cap_dz0.1_origin0` |
|---|---|---|---|---|---|---|---|---|---|
| full | 0.177 ± 0.038 | 0.990 ± 0.011 (−0.9σ) | 1.102 ± 0.028 (3.7σ) | 1.076 ± 0.034 (2.2σ) | 0.997 ± 0.001 (−6.1σ) | 1.105 ± 0.028 (3.8σ) | – | – | 1.096 ± 0.032 (3.0σ) |
| M* third 0 | 0.088 ± 0.067 | 0.958 ± 0.041 (−1.0σ) | 1.231 ± 0.106 (2.2σ) | 1.232 ± 0.130 (1.8σ) | 1.021 ± 0.021 (1.0σ) | 1.212 ± 0.104 (2.0σ) | 1.018 ± 0.018 (1.0σ) | 1.207 ± 0.104 (2.0σ) | 1.171 ± 0.128 (1.3σ) |
| M* third 1 | 0.148 ± 0.066 | 0.995 ± 0.024 (−0.2σ) | 1.023 ± 0.059 (0.4σ) | 1.003 ± 0.074 (0.0σ) | 0.977 ± 0.007 (−3.5σ) | 1.010 ± 0.059 (0.2σ) | 0.982 ± 0.005 (−3.5σ) | 1.014 ± 0.059 (0.2σ) | 1.055 ± 0.069 (0.8σ) |
| M* third 2 | 0.292 ± 0.067 | 0.995 ± 0.011 (−0.5σ) | 1.098 ± 0.024 (4.0σ) | 1.063 ± 0.030 (2.1σ) | 1.058 ± 0.007 (8.4σ) | 1.108 ± 0.026 (4.1σ) | 1.059 ± 0.007 (8.4σ) | 1.102 ± 0.026 (4.0σ) | 1.087 ± 0.025 (3.5σ) |

Source: `$TSZ/ksz_zeroing/BGS/summary.csv` (`ksz_sum_outer6_uK`, `ksz_sum_outer6_err_boot_uK`,
`ratio_outer6_vs_catalogue`, `ratio_outer6_vs_catalogue_err`, `diff_outer6_vs_catalogue_signif`). For a selection,
`catalogue` is the catalogue-mean convention (`catalogue_mean`) and `subset_mean` the production mass-bin convention.
`cap_dz0.1` slices start at z = 0.01 (`definition`), `cap_dz0.1_origin0` at z = 0 as the 2026-11-20 scratch check.

Against the production mass-bin convention (`subset_mean`) instead (same file, `ratio_outer6_vs_subset_mean`): the
catalogue-mean scheme gives 0.983 ± 0.017 (−1.0σ), 1.019 ± 0.005 (+3.5σ), 0.945 ± 0.007 (−8.4σ) for thirds 0, 1, 2, and
`cap_dz0.1` gives 1.209 ± 0.102 (2.0σ), 1.042 ± 0.060 (0.7σ), 1.037 ± 0.022 (1.7σ).

**Consistency with the preview** (400 resamples, `$TSZ/ksz_zeroing/preview/nboot400_nshuffle200/BGS/summary.csv`,
2026-11-23 17:24): the full run reproduces the preview's `cap_dz0.1` ratio for the full sample (1.102 ± 0.028 against
1.102 ± 0.029) and for the thirds (1.231, 1.023, 1.098 in both), and `cap_dz0.1_origin0` gives 1.096 ± 0.032 against the
scratch check's 1.096 ± 0.035. The kSZ sums are identical (same objects, weights and means); only the errors change with
the number of resamples. The preview is superseded.

**Mechanism.** Write each scheme's change as p_k − p_catalogue = leak + norm, with leak = norm₀ (1/c) Σ_g δ_g N_g T̄_g
(δ_g the group's mean velocity minus the catalogue mean, N_g and T̄_g over its stacked objects) and norm the change of
normalisation; an identity checked to 1.2e-13 or better (`identity_max_rel`). For the BGS full sample under `cap_dz0.1` the
predicted leak is 0.0166 μK of the measured change of 0.0182 ± 0.0049 μK (0.91; norm 0.0016 μK); for the thirds 0.95,
0.62 and 0.92 (third 1's change, 0.0034 ± 0.0088 μK, is not significant). For LRG 1 `cap_dz0.1` the two terms are of
opposite sign and comparable (leak −0.0008, norm +0.0006 μK); for LRG 2–4 the norm term is small (leak over measured
change 1.13, 1.14, 1.02) but the changes themselves are within 1.4σ. Source: `$TSZ/ksz_zeroing/{BGS,LRG_z1,LRG_z2,LRG_z3,LRG_z4}/leakage.csv`
(`diff_outer6_measured_uK`, `leak_outer6_pred_uK`, `norm_outer6_uK`, `leak_over_measured`). The BGS catalogue mean
velocity is 28.76 km/s (cap means 14.67 and 42.08 km/s), and the stacked objects' mean velocity relative to it, per cap ×
0.1 slice, ranges from −60.6 to +65.1 km/s, against mean filtered temperatures of 0.094–0.618 μK at R0 = 1′; the
outer-six sums of the mean filtered temperature per slice run from −0.81 to +0.33 μK (`BGS/diagnostics.csv`, set `full`;
`ksz_zeroing.npz` metadata `mu_cat_km_s`, `checks.cap_means_catalogue_km_s`).

### 4.3 LRG bins 2–4 (full run, 2026-11-24)

Same columns as 4.2 (`cap` equals `catalogue` exactly for the LRG catalogues, which were zeroed per cap: amplitude ratio
1 within 1e-14, `A_vs_production_prodcov_all9`; not shown). † the reference sum is negative, so the ratio's direction is
reversed and the significance (sign of the difference) is the quantity to read.

LRG bin 2:

| Set | `catalogue` [μK] | `cap_dz0.1` | `cap_dz0.05` | `stacked` | `stacked_cap_dz0.1` | `subset_mean` | `subset_cap_dz0.1` |
|---|---|---|---|---|---|---|---|
| full | 0.084 ± 0.060 | 0.967 ± 0.069 (−0.5σ) | 1.003 ± 0.079 (0.0σ) | 1.034 ± 0.003 (9.7σ) | 1.001 ± 0.067 (0.0σ) | – | – |
| M* third 0 | 0.216 ± 0.103 | 1.046 ± 0.046 (1.0σ) | 1.063 ± 0.054 (1.2σ) | 1.007 ± 0.003 (2.2σ) | 1.049 ± 0.050 (1.0σ) | 1.003 ± 0.002 (2.3σ) | 1.046 ± 0.050 (0.9σ) |
| M* third 1 † | −0.109 ± 0.105 | 1.129 ± 0.094 (−1.4σ) | 1.061 ± 0.106 (−0.6σ) | 0.996 ± 0.001 (5.2σ) | 1.116 ± 0.088 (−1.3σ) | 1.016 ± 0.003 (−5.2σ) | 1.137 ± 0.092 (−1.5σ) |
| M* third 2 | 0.138 ± 0.102 | 0.971 ± 0.075 (−0.4σ) | 0.954 ± 0.084 (−0.5σ) | 1.049 ± 0.005 (9.4σ) | 1.027 ± 0.067 (0.4σ) | 0.999 ± 0.000 (−9.4σ) | 0.977 ± 0.071 (−0.3σ) |

LRG bin 3:

| Set | `catalogue` [μK] | `cap_dz0.1` | `cap_dz0.05` | `stacked` | `stacked_cap_dz0.1` | `subset_mean` | `subset_cap_dz0.1` |
|---|---|---|---|---|---|---|---|
| full | 0.234 ± 0.067 | 0.999 ± 0.005 (−0.2σ) | 0.997 ± 0.011 (−0.3σ) | 1.025 ± 0.003 (7.6σ) | 1.022 ± 0.006 (3.6σ) | – | – |
| M* third 0 | 0.224 ± 0.116 | 0.980 ± 0.010 (−2.0σ) | 0.965 ± 0.021 (−1.7σ) | 1.014 ± 0.009 (1.6σ) | 0.992 ± 0.014 (−0.6σ) | 1.005 ± 0.003 (1.6σ) | 0.982 ± 0.011 (−1.6σ) |
| M* third 1 | 0.225 ± 0.116 | 1.026 ± 0.010 (2.6σ) | 1.030 ± 0.021 (1.4σ) | 1.023 ± 0.005 (5.2σ) | 1.046 ± 0.011 (4.3σ) | 0.994 ± 0.001 (−5.2σ) | 1.019 ± 0.010 (1.8σ) |
| M* third 2 | 0.269 ± 0.116 | 0.995 ± 0.008 (−0.6σ) | 0.998 ± 0.017 (−0.1σ) | 1.018 ± 0.003 (6.9σ) | 1.013 ± 0.009 (1.4σ) | 0.985 ± 0.002 (−6.9σ) | 0.982 ± 0.008 (−2.2σ) |

LRG bin 4:

| Set | `catalogue` [μK] | `cap_dz0.1` | `cap_dz0.05` | `stacked` | `stacked_cap_dz0.1` | `subset_mean` | `subset_cap_dz0.1` |
|---|---|---|---|---|---|---|---|
| full | 0.179 ± 0.103 | 0.981 ± 0.014 (−1.4σ) | 0.957 ± 0.034 (−1.3σ) | 0.998 ± 0.000 (−6.7σ) | 0.975 ± 0.018 (−1.4σ) | – | – |
| M* third 0 † | −0.101 ± 0.182 | 1.053 ± 0.043 (−1.3σ) | 1.093 ± 0.104 (−0.9σ) | 0.964 ± 0.011 (3.1σ) | 1.055 ± 0.065 (−0.8σ) | 0.956 ± 0.014 (3.1σ) | 1.026 ± 0.054 (−0.5σ) |
| M* third 1 | 0.426 ± 0.181 | 0.989 ± 0.010 (−1.1σ) | 0.973 ± 0.024 (−1.1σ) | 0.999 ± 0.000 (−2.3σ) | 0.986 ± 0.012 (−1.2σ) | 0.999 ± 0.000 (−2.3σ) | 0.990 ± 0.009 (−1.2σ) |
| M* third 2 | 0.292 ± 0.180 | 0.998 ± 0.014 (−0.2σ) | 1.004 ± 0.036 (0.1σ) | 0.967 ± 0.005 (−6.2σ) | 0.970 ± 0.019 (−1.5σ) | 0.968 ± 0.005 (−6.2σ) | 0.964 ± 0.015 (−2.4σ) |

Source: `$TSZ/ksz_zeroing/{LRG_z2,LRG_z3,LRG_z4}/summary.csv` (columns as in 4.2). The LRG 2 full-sample kSZ is 1.4σ
(0.084 ± 0.060 μK), so its ratios carry errors of 7–8%.

- Zeroing per cap × slice (`cap_dz0.1`) moves no LRG full sample beyond 1.4σ (0.967 ± 0.069, 0.999 ± 0.005,
  0.981 ± 0.014 for LRG 2–4) and no LRG third beyond 2.6σ (LRG 3 third 1, 1.026 ± 0.010).
- Zeroing over the stacked objects (`stacked`) gives small, resolved shifts of the outer-six sum: +3.4% (9.7σ),
  +2.5% (7.6σ), −0.25% (−6.7σ) for LRG 2–4 (LRG 1 +1.9%, 7.1σ). In the LRG thirds with a positive sum the production
  mass-bin convention (`subset_mean`) and the catalogue-mean one differ by at most 3.2% (LRG 4 highest third,
  0.968 ± 0.005, −6.2σ; LRG 3 highest third 0.985 ± 0.002, −6.9σ).

### 4.4 Against production, the shuffle-mean null, and recomputed group means

**Amplitude against the production stack** (full samples; one amplitude fitted over all nine bins with the production
covariance, its error that of the difference from the same resamples; `catalogue` = 1 exactly is the self-check):

| Sample | `cap` | `cap_dz0.1` | `cap_dz0.05` | `stacked` | `stacked_cap_dz0.1` |
|---|---|---|---|---|---|
| LRG 1 | 1.000 (identical) | 0.987 ± 0.0077 | 0.986 ± 0.0089 | 1.000 ± 0.001 | 0.989 ± 0.0069 |
| LRG 2 | 1.000 (identical) | 1.014 ± 0.0091 | 1.010 ± 0.01 | 1.000 ± 0.00044 | 1.013 ± 0.0088 |
| LRG 3 | 1.000 (identical) | 1.000 ± 0.0019 | 1.003 ± 0.005 | 1.002 ± 0.0013 | 1.002 ± 0.0023 |
| LRG 4 | 1.000 (identical) | 0.998 ± 0.0039 | 0.990 ± 0.011 | 1.000 ± 0.00011 | 0.999 ± 0.0053 |
| BGS | 1.017 ± 0.0064 | 1.084 ± 0.016 | 1.064 ± 0.02 | 1.008 ± 0.00029 | 1.084 ± 0.016 |

Source: `$TSZ/ksz_zeroing/{sample}/summary.csv` (set `full`; `A_vs_production_prodcov_all9`,
`A_vs_production_prodcov_all9_diff_err`); BGS `cap_dz0.1_origin0` 1.089 ± 0.018. The production files are reproduced to
3e-14 or better (`checks.production_full_max_rel` in each `ksz_zeroing.npz`). Over all nine bins the BGS change under
`cap_dz0.1` is +8.4% ± 1.6% (5.3σ, computed here as 0.084/0.016), against +10.2% ± 2.8% in the outer six; for the LRG bins the all-nine and outer-six
numbers differ (e.g. LRG 2 `stacked`: 1.000 over all nine, 1.034 over the outer six): the `stacked` shifts do not show
in the nine-bin amplitude.

**Velocity-shuffle mean** (outer six, μK) under `catalogue`, its exact expectation N v̄ T̄, and the PTE of the shuffle
mean against zero (all bins) under four schemes; last column the stacked objects' mean velocity residual under
`catalogue`:

| Sample | Set | shuffle mean [μK] | N v̄ T̄ [μK] | PTE mean vs N v̄ T̄ | null PTE `catalogue` | `cap_dz0.1` | `stacked_cap_dz0.1` | `subset_mean` | v̄ residual [km/s] |
|---|---|---|---|---|---|---|---|---|---|
| LRG 1 | full | +0.0016 ± 0.0051 | −0.0055 | 0.77 | 0.12 | 0.076 | 0.73 | – | −2.32 |
| LRG 1 | M* third 0 | −0.0003 ± 0.0089 | −0.0002 | 0.86 | 7.2e-05 | 0.00075 | 0.85 | 0.00078 | −2.96 |
| LRG 1 | M* third 1 | −0.0113 ± 0.0087 | −0.0035 | 0.28 | 0.11 | 0.2 | 0.3 | 0.17 | −2.5 |
| LRG 1 | M* third 2 | −0.0123 ± 0.0095 | −0.0090 | 0.81 | 0.22 | 0.032 | 0.76 | 0.041 | −1.58 |
| BGS | full | +0.0011 ± 0.0025 | +0.0005 | 0.66 | 0.23 | 0.82 | 0.81 | – | 0.627 |
| BGS | M* third 0 | −0.0053 ± 0.0049 | −0.0018 | 0.55 | 2.5e-39 | 0.51 | 0.49 | 0.089 | 7.01 |
| BGS | M* third 1 | +0.0123 ± 0.0048 | +0.0034 | 0.21 | 1e-08 | 0.16 | 0.24 | 0.073 | 3.79 |
| BGS | M* third 2 | −0.0212 ± 0.0043 | −0.0167 | 0.15 | 4.1e-36 | 0.066 | 0.22 | 0.16 | −8.96 |
| LRG 2 | full | +0.0036 ± 0.0043 | −0.0028 | 0.17 | 0.097 | 0.079 | 0.15 | – | −1.04 |
| LRG 2 | M* third 0 | +0.0109 ± 0.0073 | −0.0015 | 0.38 | 0.046 | 0.061 | 0.43 | 0.17 | −1.42 |
| LRG 2 | M* third 1 | +0.0069 ± 0.0075 | −0.0004 | 0.41 | 0.41 | 0.26 | 0.28 | 0.33 | −0.16 |
| LRG 2 | M* third 2 | −0.0158 ± 0.0070 | −0.0068 | 0.79 | 0.37 | 0.38 | 0.77 | 0.35 | −1.5 |
| LRG 3 | full | −0.0108 ± 0.0046 | −0.0057 | 0.13 | 0.0017 | 0.0021 | 0.14 | – | −2.43 |
| LRG 3 | M* third 0 | −0.0046 ± 0.0085 | −0.0031 | 0.42 | 0.015 | 0.013 | 0.43 | 0.085 | −3.71 |
| LRG 3 | M* third 1 | −0.0031 ± 0.0081 | −0.0053 | 0.77 | 0.31 | 0.31 | 0.75 | 0.19 | −1.91 |
| LRG 3 | M* third 2 | +0.0028 ± 0.0083 | −0.0049 | 0.97 | 1 | 1 | 0.97 | 0.98 | −1.35 |
| LRG 4 | full | −0.0015 ± 0.0068 | +0.0004 | 0.21 | 0.24 | 0.24 | 0.22 | – | 0.129 |
| LRG 4 | M* third 0 | −0.0104 ± 0.0135 | −0.0036 | 0.39 | 0.41 | 0.42 | 0.38 | 0.37 | −1.3 |
| LRG 4 | M* third 1 | +0.0123 ± 0.0133 | +0.0003 | 0.54 | 0.52 | 0.54 | 0.57 | 0.55 | 0.158 |
| LRG 4 | M* third 2 | +0.0263 ± 0.0127 | +0.0096 | 0.15 | 0.055 | 0.056 | 0.16 | 0.15 | 1.81 |

Source: `$TSZ/ksz_zeroing/{sample}/summary.csv` (`shuffle_mean_outer6_uK`, `shuffle_mean_outer6_err_uK`,
`shuffle_mean_outer6_pred_uK`, `shuffle_mean_vs_pred_pte`, `shuffle_null_pte`, `mean_vR_residual_stacked_km_s`). The
`stacked*` schemes pass the null by construction.

- The BGS thirds fail the null under `catalogue` (PTE 2.5e-39, 1e-08, 4.1e-36) with stacked-object mean velocities of
  +7.0, +3.8 and −9.0 km/s; the measured shuffle means agree with N v̄ T̄ (PTE 0.55, 0.21, 0.15). The null passes under
  the production mass-bin convention (`subset_mean`: 0.089, 0.073, 0.16) and under `cap_dz0.1` (0.51, 0.16, 0.066). The
  BGS full sample passes under every scheme (0.23 under `catalogue`).
- Among the LRG bins only LRG 3's full sample (PTE 0.0017) and lowest third (0.015), LRG 1's lowest third (7.2e-05) and
  LRG 2's lowest third (0.046) fail the null under `catalogue`; each shuffle mean agrees with its N v̄ T̄ (PTE ≥ 0.13).

**Recomputed group means** (`recompute.csv`: the group means of `stacked_cap_dz0.1` recomputed inside each resample):
the errors of the sums change by under 0.1% in every sample; the errors of the differences from `catalogue` change by
under 0.7% for BGS, but by up to +29% for LRG 4 (highest third: 0.0056 to 0.0072 μK, significance 1.54 to 1.20), +23%
for LRG 3 (third 1: 4.35σ to 3.55σ) and +13% for the LRG 3 full sample (3.56σ to 3.17σ). The fixed-means bootstrap
therefore overstates the significance of the small LRG `stacked_cap_dz0.1` differences; the BGS ones stand.

### 4.5 What it can and cannot show; the BGS production catalogues

**What it can and cannot show.** A significant difference between two schemes says the choice matters given a non-zero
mean temperature; it does not say which is right. Only zeroing over the stacked objects of each group sets v̄ = 0 for
the objects actually stacked and so removes the N v̄ T̄ term exactly; for those schemes the shuffle-mean null passes by
construction and is no longer an independent test (`$TSZ/ksz_zeroing/README.md`). Ratios to a negative sum (LRG 2
third 1, LRG 4 third 0) are not informative, and those to a sum below 2σ (the LRG 2 and LRG 4 full samples, most LRG 2–4
thirds, BGS third 0) are noisy in their reference; the significance of the difference, from the same resamples, is the
quantity to read.

**What the run implies for the BGS production catalogues** (stated, not recommended; the convention and any rezeroing are
the user's decision, S80): the BGS production velocities are zeroed once over the whole catalogue (mean 28.76 km/s), not
per cap or redshift slice. Under that convention the BGS full-sample kSZ (0.177 ± 0.038 μK, outer six) is 10.2% ± 2.8%
below its value with per-cap × 0.1-slice zeroing (3.7σ; 8.4% ± 1.6% over all nine bins), and 0.91 of the difference is
the predicted N v̄ T̄ term of the slices' mean velocities (−60.6 to +65.1 km/s) times their mean filtered temperatures. Per
cap alone changes nothing (0.990 ± 0.011). The production mass-bin convention (`subset_mean`) already passes the BGS
thirds' shuffle null; the catalogue-mean convention does not. Every BGS kSZ or τ number computed from the production
catalogues (the mass-differential τ rows, the tSZ/kSZ ratios) carries this choice; the LRG ones are not affected beyond
their errors.

**Provisional reading** (the session's). BGS's kSZ amplitude is about 10% lower under the production convention than
with per-cap × redshift-slice zeroing, from the redshift dependence of the mean velocity; the LRG bins are unaffected by
catalogue-row zeroing at the 1.4σ level (full samples), and the stacked-object schemes move them by at most 3.4% of the
outer-six sum.

Figures: `$TSZ/ksz_zeroing/figures/ksz_zeroing_{LRG_z1,LRG_z2,LRG_z3,LRG_z4,BGS}_{profiles,sums,shuffle}.png` (LRG 1
from 2026-11-23, the others from the 2026-11-24 run; not copied to the main checkout). The six stellar-mass percentile
bins are in the same `summary.csv` files (sets `mstar-pct*`) and are not tabulated here.

---

## 5. The BGS tSZ/kSZ figure

**What failed before.** The figure script drew θτ (the kSZ optical-depth profile scaled by the fitted θ = y/τ, the
profile-likelihood ratio of `tsz_ksz_ratio.py`; k_B T_eff = θ m_e c² with m_e c² = 510.99895 keV) whatever the status of
the fit. For the BGS full sample on the fiducial map the fit has θ = −0.0111 (k_B T_eff = −5.69 keV), its
Δχ² = 1 interval open towards −∞, and χ²_min = 45.79 against 45.97 for θ → ∞ (and 120.3 at θ = 0), five degrees of
freedom: no temperature at all, drawn as a negative orange curve. Source:
`$TSZ/ksz_ratio/ksz_ratio_more_randoms.csv` (`range = outer6`; `theta`, `interval_d1`, `chi2_min`, `chi2_inf`,
`chi2_theta0`, `kT_eff_keV`). Old figures (2026-11-19): `$TSZ/ksz_ratio/figures/ksz_ratio_more_randoms_{teff,profiles_nilc-fid,profiles_nilc-cib_b1.6_T24.0}.png`.

**The guard** (`fit_usable` in `desi/spec_Y3/tsz_ksz_ratio.py`, committed `8e24e3b`): a fit is usable if θ > 0 and its
Δχ² = 1 interval is closed. Otherwise the profile panel keeps y and says "temperature fit failed" with the reason, and
the T_eff figure lists the fit instead of drawing it. A figures-only mode rereads the 2026-11-19 tables and writes new
names (no table rewritten, nothing overwritten).

**What the figure shows now** (outer six bins; `_fitguard3`):

| Sample, set | `nilc-fid`: k_B T_eff [keV] | `nilc-cib_b1.6_T24.0` |
|---|---|---|
| LRG 1–4, full | 0.39, 0.47, 0.49, 0.47 | 0.48, 0.54, 0.61, 0.57 |
| LRG 4, M* third 0 | failed (θ < 0, open interval) | drawn |
| BGS, full | failed (θ < 0, open interval) | 0.24 (0.19–0.30), χ² 22.4/5, PTE 4.5e-4 |
| BGS, M* third 0 | failed (θ < 0: −0.83 keV, closed) | failed (θ < 0: −0.27 keV) |
| BGS, M* third 1 | failed (interval open upwards) | failed (interval open upwards) |
| BGS, M* third 2 | 0.33 (0.27–0.40), χ² 18.2/5, PTE 0.0027 | 0.33 (0.28–0.39), χ² 6.5/5, PTE 0.26 |

Source: `$TSZ/ksz_ratio/ksz_ratio_more_randoms.csv` (thirds under `subset_mean`; `catalogue_mean` gives the same
verdicts). Figures: `$TSZ/ksz_ratio/figures/ksz_ratio_more_randoms_teff_fitguard3.png`,
`.../ksz_ratio_more_randoms_profiles_nilc-fid_fitguard3.png`,
`.../ksz_ratio_more_randoms_profiles_nilc-cib_b1.6_T24.0_fitguard3.png` (copies in the main checkout's
`desi/figures/2026-11/11-23/`). The `_fitguard` and `_fitguard2` files are superseded (both profile figures are
byte-identical to `_fitguard3`; the T_eff figure differs).

**What the guard does not catch.** It does not test goodness of fit: the BGS full sample on the CIB-deprojected map
passes with χ² 22.4 for 5 degrees of freedom (the y and τ shapes disagree), and BGS third 2 on the fiducial map with
PTE 0.0027. In the T_eff figure the BGS full-sample failure on the fiducial map is labelled "BGS subset_mean", although
the full sample has a single convention (`catalogue_mean=subset_mean` in the table): a labelling slip.

**Provisional reading.** BGS has no usable temperature on the fiducial map except for its highest stellar-mass third;
its y profile on that map is negative inside about 2.9′ (`profiles_nilc-fid_fitguard3.png`), where the CIB or dust
residual dominates.

---

## Where the numbers are

| Section | Files (modification time, 2026-11-23, PST) |
|---|---|
| 1 | `$TSZ/ymap_family/` (`ymap_family.csv` 17:36, `headline.csv`, `sims.csv`, `reproduce.csv`, `inputs.json`, `README.md`, `figures/`) |
| 2 | `$TSZ/planck_dust_spectrum_only/` (`act_refit_spectra.csv`, `spectrum_split.csv`, `beta_gradient/beta_gradient_summary.csv` 17:51; `fit_summary`, `amplitude_cap5`, `README.md`, `figures/`) |
| 3 | `$TSZ/dust_split/` (`differences`, `retained`, `lensing_groups`, `p_fit`, `mass_vs_leakage`, `leakage`, `y_over_tau`, `missing.md`, `run.json`: 22:20, rewritten shortly before this document was written; `format_check_nboot300/` is a format check, not results); `$TSZ/selections/summary/extra/` (16:52) |
| 4 | `$TSZ/ksz_zeroing/LRG_z1/` (17:53; code `0b5499a` with uncommitted changes, per `ksz_zeroing.npz` metadata); `$TSZ/ksz_zeroing/{BGS,LRG_z2,LRG_z3,LRG_z4}/` (2026-11-24 02:52–02:59; code `674a886` with uncommitted changes, per each `ksz_zeroing.npz`): `summary`, `leakage`, `recompute`, `diagnostics`, `group_means`, `profiles` (`.csv`, `.md`), `ksz_zeroing.npz`; `$TSZ/ksz_zeroing/README.md` (2026-11-24 02:59), `figures/`; superseded preview `$TSZ/ksz_zeroing/preview/nboot400_nshuffle200/BGS/` (17:24; `f6b83f9`, uncommitted changes) |
| 5 | `$TSZ/ksz_ratio/ksz_ratio_more_randoms.csv` (2026-11-19), `$TSZ/ksz_ratio/figures/*_fitguard3.*` (17:46) |

## Not done / pending

- kSZ zeroing: the full run for BGS and LRG bins 2–4 is done (2026-11-24, section 4). Open: the convention, and whether
  the BGS production catalogues are rezeroed per cap × redshift slice (the user's decision, S80); the six percentile
  bins are computed but not written up; the run's code was `674a886` with uncommitted changes (the committed state that
  matches it is not recorded).
- Dust split: BGS (no TARGETID in its catalogues); the lensing of the model-Dn4000 quartiles (products missing,
  `$TSZ/dust_split/missing.md`); a check of the LRG 2 W3/W1 lensing difference (outer six against all nine bins).
- y-map family: the stellar-mass thirds on the moment-deprojected maps (no stacks).
- Planck-only spectrum: the ACT maps with sources (to match the Planck maps, which keep them); a reliable joint β-gradient
  fit (needs more jackknife patches or a regularised covariance).
- The BGS figure: a goodness-of-fit criterion in the guard; the label of the full-sample entry.
- Tests: `tests/test_tsz_ksz_ratio_fitguard.py` and `tests/test_tsz_ksz_zeroing.py` exist (commit `8e24e3b`); this
  write-up did not run them.

## How to reproduce

From the worktree `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz`, environment
`module load python; eval "$(conda shell.bash hook)"; conda activate rhliu_tSZ`.

```bash
cd desi/spec_Y3
# 1. y-map family (login node, seconds)
python tsz_ymap_family.py -p configs/tsz/ymap_family.yaml
# 2. Planck only for the dust spectrum, beta gradient included (login node)
python tsz_planck_dust.py -p configs/tsz/planck_dust_spectrum_only.yaml [--samples LRG_z1 ...]
# 3a. dust-proxy selections: extract in an interactive job (~100 GB of FITS columns), then select
python -u make_tsz_extra_selections.py -p configs/tsz/extra_selections_LRG.yaml --stage extract   # in a job
python -u make_tsz_extra_selections.py -p configs/tsz/extra_selections_LRG.yaml --stage select [--skip-existing]
# 5. BGS figure, figures only from the 2026-11-19 tables (choose a new suffix: existing names are refused)
python tsz_ksz_ratio.py -p configs/tsz/ksz_ratio_more_randoms.yaml --figures-only --suffix _fitguard3 [--figure-copy-dir DIR]
cd ../..
# 3b. joint-group stacks (in a job) and the kSZ of the groups, then the dust split
python desi/spec_Y3/tsz_stack.py -p desi/spec_Y3/configs/tsz/massdiff_stack_LRG_z1_v2.yaml [--nproc P]   # and _hole1.96, _hole2.59, LRG_z2-4
python desi/spec_Y3/tsz_hole_ksz.py -p desi/spec_Y3/configs/tsz/massdiff_ksz_LRG.yaml [--nproc P] [--samples ...]
python desi/spec_Y3/tsz_dust_split.py -p desi/spec_Y3/configs/tsz/dust_split.yaml [--samples LRG_z1 ...]
# 4. kSZ zeroing (LRG_z1 on a login node, 161 s at nproc 4; BGS and LRG 2-4 in a job)
python -u desi/spec_Y3/tsz_ksz_zeroing.py -p desi/spec_Y3/configs/tsz/ksz_zeroing.yaml --samples LRG_z1 --nproc 4
python -u desi/spec_Y3/tsz_ksz_zeroing.py -p desi/spec_Y3/configs/tsz/ksz_zeroing.yaml --samples BGS LRG_z2 LRG_z3 LRG_z4 --nproc 60
```

The BGS and LRG 2–4 zeroing run (2026-11-24, inside job 61910804 after the BGS filtering, launched from `desi/spec_Y3/`)
took 15 min 8 s of wall time (log `/pscratch/sd/r/rhliu/logs/tsz_ksz_zeroing_full_20261124-024419.log`); per sample 419 s
(BGS), 135 s, 103 s and 35 s (LRG 2–4) (`timing_s` in each `ksz_zeroing.npz`).

The lensing in the dust-proxy groups is a DESIxHSC-Lensing product (`dust_split.yaml`, `lensing:` section; that repo at
`7a9afdf` per the config comment); its run commands are not recorded here.
