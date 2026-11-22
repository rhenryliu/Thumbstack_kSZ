# Planck-anchored dust: is the data y biased low by dust, and how does it compare with simulations at 5′?

*2026-11-22. Follow-up of `docs/tsz_ksz_velocity_results.md` ("What is not established", last item), run delegated.
Compensated apertures (CAP, ThumbStack's `diskring`) of R = 5–15′ at a 5′ common beam; the v2 filter
(`DSigma_lensing`) only in section 3. Every number traces to a file under "Where the numbers are". Interpretations
are marked as such. All of it is provisional.*

## Summary

1. **Planck 353, 545 and 857 GHz constrain the dust spectrum of the stacks, which ACT alone cannot.** The six-band
   fit (ACT 90/150/220 + Planck 353/545/857, tSZ + one modified blackbody) gives β = 1.3–2.9 with an observer-frame
   T_d of 8–25 K per sample (strongly anti-correlated, correlation −0.98), χ²/dof = 17–23/22 for the LRG bins and
   33.5/22 (PTE 0.06) for BGS. The dust is detected at up to 10σ per aperture.
2. **Dust does not explain the factor 2.5–3 between the data y and the simulations.** At the 5′ beam the six-band y
   summed over the apertures is 1.6 ± 0.2–0.5 times the fiducial y map for LRG bins 1–3 and 0.97–1.25 times the
   CIB-deprojected map (β = 1.6, 24 K); BGS agrees with both (0.80–0.97). With a free CMB term per aperture in the fit
   these become 0.7–1.3 (fiducial) and 0.45–1.0 (CIB-deprojected). **Which sign the difference has depends on how the
   primary CMB is treated**; in no version is the y of the maps low by a factor of 2.
3. **At ACT resolution the Planck-anchored spectrum changes the single-frequency y by under 15%** (LRG bins; the
   v2 filter, R0 ≥ 2.875′, sum ratios against the y maps 0.87–1.03 before and after). For BGS and LRG bin 2 the
   spectrum fitted at 5–15′ does not fit the 1–6′ profile (χ² 87 and 16 for 9 degrees of freedom): one dust spectrum
   across scales does not hold there.
4. **Against simulations at the same 5′ beam and apertures** (FLAMINGO L1_m9, fgas−8σ, Jet fgas−4σ; lensing-calibrated
   samples), data over simulation, plain sums over 5–15′:

   | Sample | Six-band | Six-band + CMB term | Fiducial y map | CIB-deprojected y map |
   |---|---|---|---|---|
   | LRG 1 | 1.21–1.27 ± 0.16 | 0.96–1.01 ± 0.14 | 0.76–0.79 ± 0.15 | 0.97–1.02 ± 0.16 |
   | LRG 2 | 0.53–0.55 ± 0.13 | 0.24–0.26 ± 0.14 | 0.33–0.35 ± 0.13 | 0.55–0.57 ± 0.13 |
   | LRG 3 | 0.78–0.85 ± 0.16 | 0.46–0.50 ± 0.17 | 0.40–0.43 ± 0.16 | 0.65–0.71 ± 0.17 |
   | LRG 4 (paper density) | 0.42–0.44 ± 0.24 | 0.47–0.49 ± 0.27 | 0.16 ± 0.24 | 0.56–0.58 ± 0.25 |
   | BGS | 0.40–0.43 ± 0.08 | 0.45–0.49 ± 0.08 | 0.41–0.45 ± 0.07 | 0.50–0.54 ± 0.08 |

   (Errors at fixed dust spectrum; with the spectrum marginalised they are 1.3–3 times larger for the six-band
   columns.) **For LRG bin 1 the y inside 5–15′ apertures is consistent with the simulations in every version
   (0.76–1.27), where the v2 filter at 2.9–6′ gave 0.38–0.45.** The ratio rises with aperture, from 0.36–0.61 at
   R = 5′ to 0.86–1.40 at 15′. For the other samples the data stay at 0.2–0.85 of the simulations, with errors of
   0.13–0.27 that do not separate the versions.
5. **Interpretation (provisional):** for LRG bin 1 the thermal energy is there but more extended than in any of the
   five simulations, the strongest-feedback FLAMINGO variants included; for LRG bins 2–4 and BGS the 5′ measurement
   does not settle whether y is low at all scales or only more extended.

## Method

**Maps.** Planck PR3 HFI full-mission maps at 353, 545, 857 GHz (HEALPix, Galactic) are transformed to harmonic
space (ℓ ≤ 6143), rotated to equatorial coordinates and synthesised on the ACT DR6.02 geometry
(`make_tsz_planck_car.py`); 545 and 857 GHz are converted from MJy/sr to K_CMB with the published factors (58.0356
and 2.2681 MJy/sr per K_CMB). Those three maps, the night ACT+Planck source-free coadds at f090, f150, f220 and the
two y maps (`nilc-fid`, `nilc-cib_b1.6_T24.0`) are reconvolved to one beam, a 5.0′ Gaussian
(`common_beam_planck_dust.yaml`; Planck input beams 4.94′, 4.83′, 4.64′).

**Stacks.** ThumbStack's `diskring` on 0.25′ stamps at R = 5, 7, 9, 11, 13, 15′ (disk r ≤ R, ring R < r ≤ √2 R), kSZ
objects and mask, data minus `random-s1`, 200 jackknife patches, joint covariance across the eight maps and six
apertures (`stack_planck_dust_*.yaml`).

**Fit** (`tsz_planck_dust.py`). d_b,i = a_b y_i + g_b(β, T_d) D_i per band b and aperture i, with band-integrated
responses (ACT DR6 passbands; Planck RIMO bandpasses with the published unit conversion), y_i and D_i free per
aperture, β and T_d global; profile likelihood on a (β, T_d) grid refined by a minimisation; jackknife covariance
with the Hartlap factor. T_d is in the observer frame. Variants: without 857 GHz; apertures 7–15′ only; the 545/857
GHz calibration moved by ±1%/±3%; the 857 GHz bandpass response scaled; the other reading of the ACT passbands; ACT
bands alone; and **`six_cmb`: a free blackbody amplitude c_i per aperture** (response 1 in the K_CMB maps, 1.00088
and 0.98890 at 545 and 857 GHz).

**Simulations** (SimulationStacker `tsz`, `stack_sz_sims.py --cap5`, `scripts/tsz/cap_filter.py`). The unbeamed y
maps of 2026-11-20 smoothed with a 5.0′ Gaussian at each snapshot's distance and filtered with the same stamp,
memberships and weights as ThumbStack (173 × 173 pixels of 0.25′; disk/ring pixel counts identical to the data's),
for the same samples as `docs/tsz_sims_calibrated_results.md` (paper density and lensing-calibrated; LRG bin 4 is
not calibrated), with the same bootstrap resamples. Comparison: `tsz_planck_dust_sims.py`.

## Results

### 1. The dust spectrum

| Sample | β (six bands) | T_d observer frame [K] | χ²/dof | with CMB term: β, T_d, χ²/dof |
|---|---|---|---|---|
| LRG 1 | 2.33 (1.77–3.02) | 14.3 (10.8–20.6) | 17.7/22 | 1.43, 26.6, 11.2/16 |
| LRG 2 | 1.31 (1.02–1.61) | 25.4 (19.3–37.9) | 17.8/22 | 0.78, 60 (grid bound), 11.6/16 |
| LRG 3 | 1.72 (1.31–2.20) | 16.6 (12.9–22.8) | 17.3/22 | 1.23, 22.9, 5.7/16 |
| LRG 4 | 2.93 (2.12–…) | 7.9 (6.1–10.1) | 23.4/22 | 2.99, 8.0, 15.9/16 |
| BGS | 1.92 (1.47–2.45) | 18.0 (13.4–27.7) | 33.5/22 | 0.99, 60 (grid bound), 22.5/16 |

The ACT bands alone do not constrain it (best fits at the grid's edge or with unbounded intervals). Moving the
545/857 GHz calibration, the 857 GHz bandpass or the ACT passband reading changes β by under 0.05 and T_d by under
1.5 K (LRG bin 1). Dropping R = 5′ (where the Planck beam uncertainty changes the response by up to −2% to +5%) or
857 GHz moves (β, T_d) along the degeneracy by about 1σ.

### 2. The six-band y against the y maps, same beam and apertures

Six-band y over y map, sum over 5–15′ (errors at fixed dust spectrum):

| Sample | over fiducial | over CIB-deprojected | with CMB term: over fiducial | over CIB-deprojected |
|---|---|---|---|---|
| LRG 1 | 1.61 ± 0.24 | 1.25 ± 0.14 | 1.27 ± 0.14 | 0.99 ± 0.09 |
| LRG 2 | 1.60 ± 0.35 | 0.97 ± 0.14 | 0.74 ± 0.25 | 0.45 ± 0.19 |
| LRG 3 | 1.98 ± 0.51 | 1.21 ± 0.18 | 1.17 ± 0.27 | 0.71 ± 0.17 |
| LRG 4 | 2.7 ± 2.8 | 0.75 ± 0.23 | 3.0 ± 3.1 | 0.84 ± 0.22 |
| BGS | 0.97 ± 0.14 | 0.80 ± 0.10 | 1.10 ± 0.09 | 0.91 ± 0.09 |

**The CMB term.** The three ACT bands share an offset from the tSZ + dust model at these apertures (LRG bin 1: all
below, including f220 where the tSZ vanishes; LRG bin 3: all above): primary CMB common to the bands. Without the
term the fit handles it through the covariance only. With it, the summed y changes by factors 0.79 (LRG 1), 0.46
(LRG 2), 0.59 (LRG 3), 1.12 (LRG 4), 1.13 (BGS), each within about 1σ of the marginalised errors; the term itself is
not required (χ² of c = 0 for 6 parameters: 9.9, 10.5, 13.8, 8.1, 16.4; PTE 0.13, 0.11, 0.03, 0.23, 0.012). It is
strongly degenerate with the dust spectrum: on synthetic data it opens a second minimum (cold, steep dust plus a
large blackbody term), and on the data it sends T_d to the 60 K bound of the grid for LRG bin 2 and BGS (flagged
`at_grid_edge` in `fit_summary`). For LRG bin 2 the y of that fit is therefore the value constrained to T_d ≤ 60 K:
a probe during the code review found it falling further when the bound is raised (numbers not kept); for BGS it did
not depend on the bound. The Fisher errors of those two fits are not reliable. **Both versions are carried; neither
is preferred here** (the user's decision, S56).

### 3. At ACT resolution: the v2 filter with the Planck-anchored spectrum

Single-frequency y (night tapered trio, 5× randoms) over the tapered y maps, sum over R0 ≥ 2.875′:

| Sample | β free at T_d = 20 K: fiducial / CIB-deprojected (χ²/dof) | (β, T_d) fixed to the six-band values (χ²/dof) |
|---|---|---|
| LRG 1 | 0.96 / 0.90 ± 0.10 (8.4/8) | 0.96 / 0.90 (8.4/9) |
| LRG 2 | 0.89 / 0.84 ± 0.10 (2.9/8) | 1.03 / 0.98 (15.9/9) |
| LRG 3 | 0.91 / 0.86 ± 0.13 (4.1/8) | 1.00 / 0.94 (7.9/9) |
| LRG 4 | 1.02 / 0.93 ± 0.16 (15.0/8) | 0.95 / 0.87 (17.0/9) |
| BGS | 0.62 / 0.63 ± 0.18 (15.8/8) | 0.71 / 0.72 (87.1/9) |

The ±1σ end points of the six-band β move these by under 0.08. The fixed cases assume one dust spectrum from 1′ to
15′.

### 4. Data against simulations at 5′

Per aperture, data over FLAMINGO L1_m9 (lensing-calibrated sample; LRG 4 at the paper density), R = 5, 7, 9, 11,
13, 15′; data errors at fixed dust spectrum, 0.06–0.4 as in `per_aperture.csv`:

| Sample | Six-band | Six-band + CMB term |
|---|---|---|
| LRG 1 | 0.61, 0.88, 1.12, 1.33, 1.48, 1.40 | 0.36, 0.65, 0.98, 1.14, 1.18, 1.05 |
| LRG 2 | 0.54, 0.68, 0.71, 0.60, 0.47, 0.45 | 0.34, 0.46, 0.48, 0.40, 0.16, 0.00 |
| LRG 3 | 0.58, 0.72, 0.77, 0.79, 0.91, 1.05 | 0.41, 0.67, 0.60, 0.40, 0.40, 0.56 |
| LRG 4 | 0.64, 0.72, 0.57, 0.31, 0.27, 0.40 | 0.88, 0.99, 0.62, 0.30, 0.27, 0.39 |
| BGS | 0.23, 0.30, 0.40, 0.47, 0.45, 0.39 | 0.19, 0.32, 0.39, 0.47, 0.52, 0.55 |

With the y maps for LRG bin 1: 0.46, 0.56, 0.66, 0.82, 0.94, 0.86 (fiducial) and 0.53, 0.70, 0.89, 1.07, 1.19, 1.10
(CIB-deprojected). TNG300-1 gives the same within 0.1–0.2. At the paper density BGS is 0.23–0.34 (sums) instead of
0.40–0.54.

**The covariance-weighted amplitudes are 0.25–0.55 in every case and are not the numbers to quote**: the data
profile is steeper in R than the simulated one, so the amplitude leans on the inner apertures (flagged in 464 of
672 rows of `summary.csv`). Quote the sums and the R = 15′ ratios.

## What is not established

- **Which six-band version to quote** (with or without the CMB term): they differ by up to the marginalised 1σ, and
  the answer for LRG bins 2 and 3 (0.5 or 0.8 of the simulations) depends on it. The stability of the version with
  the CMB term on real data (second minimum, T_d at the grid bound) is shown on synthetic data only.
- **One modified blackbody** for a sample spread in redshift, and the same spectrum at every aperture (and, in
  section 3, down to 1′).
- **The extended profile of LRG bin 1** as physics: the same trend is in both y maps, so it is not the six-band
  fit's doing, but the two-halo contribution of the simulated samples at 10–15′ has not been checked against the
  data's clustering, and the lensing calibration used scales below that.
- **BGS**: the six-band fit is marginal (PTE 0.06), the ACT-resolution fit with the anchored spectrum fails, and
  the calibrated density is ten times the paper's.
- **Sources**: the Planck maps are not source-subtracted; the ACT maps are. The ACT maps with sources (maps 8–10 of
  the beam config) were not run.
- **The Planck y map** was left out (U29).

## Checks

| Check | Result |
|---|---|
| Planck maps on the ACT geometry | rotation direction, patches and bright sources validated per map against ACT f220 (correlation 0.96 with the rotation used, 0.01 without, −0.03 with the inverse; job 61784283, exit 3 on failure) |
| Common beam | the eight maps' output beams identical (sidecar comparison, 0 failures) |
| Planck beam uncertainty | CAP response changes −2% to +5% at R = 5′, under 0.6% at 7′, none beyond (`beam_effects`) |
| Calibration, bandpass, passband reading | variants in `fit_summary`: β within 0.05, T_d within 1.5 K (LRG bin 1) |
| Simulated CAP | stamp counts equal to ThumbStack's (1245/1264 … 11277/11304); Gaussian and point-source known answers to 4e-3 of Y at 5′ and 3e-4 from 11′; against independent pixel sums on a real map 0.988 (5′) to 0.9994 (15′) |
| Simulated samples | 18 of 18 files consistent with the 2026-11-21 lensing-calibrated stacks (sizes, seeds, resamples) |
| Explicit CMB term | injected blackbody offset recovered on synthetic stacks; without the term every earlier number is unchanged (4,426 table cells compared after the rerun) |
| Tests | ThumbStack_kSZ `tsz`: 400 passed; SimulationStacker `tsz`: the four stack test files, 104 passed |
| Code review | no Critical in any unit; warnings folded in |

## Where the numbers are

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`.

- Maps: `$TSZ/maps/planck_car/planck-pr3-f{353,545,857}.fits`, `$TSZ/maps/common_beam_planck_dust/`.
- Filtering and stacks: `$TSZ/spec_Y3_diskring_r5-15-n6/`, `$TSZ/stacks/planck_dust_*_diskring_r5-15-n6/`.
- Fit: `$TSZ/planck_dust/` (`fit_summary`, `y_cap5_{sample}`, `amplitude_cap5`, `cmb_term`, `act_refit_{sample}`,
  `act_refit_amplitude`, `beam_effects`: csv and md; `cap5_data_{sample}.npz`; `figures/`; `README.md`).
- Simulations: `$TSZ/sims/stacks_cap5/{target}/{sim}.npz` (+ `.json`); comparison in `$TSZ/planck_dust/sims/`
  (`summary`, `per_aperture`, `missing.md`, `figures/`).
- Figures also in the main checkout's `desi/figures/2026-11/11-22/` (`planck_dust_{sample}`,
  `planck_dust_sims_{sample}`), git-ignored.
- Jobs (account `desi`): 61784283 (reprojection, interactive), 61784385 (common beam; filtering of four maps at the
  data positions, interactive), 61784412 (the rest of the filtering, regular, 4 nodes, 1 h 09), 61791730 (stacks and
  fit, interactive, 5 min), 61791771 (simulated CAP stacks, interactive, 13 min); the fit and the comparison were
  rerun on the login node after the CSV fix and the CMB variant (7 min and 9 s).
