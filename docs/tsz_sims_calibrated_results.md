# tSZ/kSZ ratio against simulations: lensing-calibrated samples and a simulated kSZ estimator

*2026-11-21. Follow-up of `docs/tsz_sims_results.md`, addressing its first and third open items, run delegated.
The v2 filter (`DSigma_lensing`) throughout. Every number traces to a file under "Where the numbers are".
Interpretations are marked as such. **Provisional.***

*Update, 2026-11-22 (`docs/tsz_ksz_velocity_results.md`): the τ_kSZ/τ of 0.70–0.83 below is specific to weighting by
each galaxy's own velocity; with velocities reconstructed as the data's are and the paper's conversion, the
simulated data-like τ is 1.02–1.13 of the direct τ, so the paper's direct gas stacks are like for like with the kSZ
data to about 5–10%.*

*Correction, 2026-11-21 (`docs/tsz_amplitude_checks.md`, section 4): the LRG bin 2 temperature ratios below depend on
the estimator (0.36–0.42 by the covariance-weighted likelihood, 1.2–1.4 by plain sums, because its kSZ profile
falls to zero beyond about 4′) and should not be quoted; bins 1 and 3 are stable to within about 0.1.*

## Summary

1. **Calibrating the simulated samples on the lensing barely changes the temperature comparison.** The lensing
   (v2.1) wants a selection density 2.5–5 times the paper's 5e-4 for LRG bin 1 (1.2e-3 to 2.6e-3), 1.5–2 times for
   bin 2, about the paper's for bin 3, and more than ten times the paper's 1e-3 for BGS (1.1e-2 to 1.4e-2); LRG
   bin 4 cannot be calibrated (poor fit, noisy lensing). At the calibrated density the simulated temperature of
   LRG bin 1 falls by only 9–11% (FLAMINGO L1_m9: 1.28 → 1.17 keV), because the stack is dominated by its massive
   haloes: data over simulation moves from 0.25–0.34 to 0.28–0.38.
2. **A velocity-weighted kSZ stack does not measure the same optical depth as a direct stack.** In the
   simulations, τ from the kSZ estimator (each halo's own true velocity) is 0.70–0.83 of the direct τ over
   R0 ≥ 2.875′ (FLAMINGO: 0.82 at z = 0.30, 0.77 at 0.5, 0.74 at 0.75, 0.70 at 1.0), falling with radius (LRG bin 1,
   L1_m9: 0.84 at 1′ to 0.74 at 6′). Like for like, this makes the simulated temperatures higher and the deficit
   larger. **It also bears on the kSZ paper, whose simulation curves are direct ionised-gas stacks** (not checked
   against the draft; see "What is not established" for why the number is not final).
3. **The true velocity dispersion is above the 300 km/s the data assume**: 350, 342–347, 333 and 321 km/s at
   z = 0.30, 0.5, 0.75 and 1.0 in FLAMINGO (1 Gpc box; TNG300-1 gives 280–307 and Illustris-1 230–254, both limited
   by their boxes). If r_V is right, the data τ is too high by that ratio and the data temperature too low by
   7–17%.
4. **With all three applied (calibrated density, kSZ-estimated τ, the data's 300 km/s), the deficit stays.** Data
   over simulation, R0 ≥ 2.875′, FLAMINGO (L1_m9, fgas−8σ, Jet fgas−4σ), fiducial y map (24 K map): LRG bin 1
   0.31, 0.26, 0.29 (0.39, 0.33, 0.36); bin 2 0.42, 0.36, 0.38 (0.48, 0.41, 0.43); bin 3 0.45, 0.40, 0.41 (0.56,
   0.50, 0.51); BGS on the 24 K map 0.18, 0.17, 0.18. Statistical errors 0.04–0.10.
5. **In this like-for-like form the data τ is not below the simulations.** The fitted τ amplitude (data over
   simulation, LRG bin 1, calibrated, kSZ-estimated at 300 km/s) is 0.96 for L1_m9, 1.48 for fgas−8σ and 1.29 for
   Jet fgas−4σ, while the y amplitude is 0.33–0.42: the deficit is in y, not in τ.

## Method

- **Lensing calibration** (SimulationStacker `tsz`, `scripts/tsz/fit_sham_density_lensing.py`): for each sample
  and simulation the abundance-matching density is swept (2.5e-4 to 1.6e-2; to 6.4e-2 for BGS), the simulated
  total-mass profile is stacked as the paper's f_gas denominator (`total`, `DSigma_lensing`, 0.2′ pixels,
  unbeamed, no stamps) and fitted to the lensing v2.1 ΔΣ of the ratio NPZs (`ds_uK` converted back to comoving
  M☉/pc²; HSC combined for LRG bins 1–2 and BGS, HSC bin 4 for LRG bins 3–4) on the six bins R0 ≥ 2.875′, with
  the Hartlap-corrected lensing covariance plus the simulation's covariance of the mean. n_best from a parabola
  in log n; "not calibrated" if the minimum is at a grid edge or the fit has PTE < 0.01. Samples above 600,000
  haloes are a seeded random subsample.
- **Unit conversion**: ΔΣ [comoving M☉/pc²] = stack [M☉/h per arcmin²] × h / (10⁶ s²), s = ckpc/h per arcmin at
  the placed redshift (`fit_sham_density_lensing.py`, `msun_pc2_per_raw`). Known answer (a Gaussian mass blob)
  to 0.3%; the data inversion reproduces the lensing pipeline's ΔΣ tables to 2e-16; the paper-density profile
  reproduces the production curves to 4e-14 (9 of 9 FLAMINGO cases with a reference).
- **Two radius conventions, both carried.** Primary (`lensfit`): angular annuli at the snapshot's placed
  redshift, as production does and as y, τ and the kSZ are compared with the data. Secondary
  (`lensfit_comoving`): the data's comoving annuli. They differ where the snapshot and lens redshifts differ
  (simulation over data radius 1.11 for LRG bin 3, 1.13 for FLAMINGO BGS); the fitted densities differ by up to
  50% and the final ratios by at most 0.03 for the full samples (0.10 for the highest third of LRG bin 3).
- **kSZ field and estimator** (`make_sz_fields.py --ptype kSZ`, `stack_sz_sims.py --lensfit`): the field is
  τ v_los/c per pixel (`yz` projection, line of sight x; known answer kSZ/τ = +v/c for both suites); halo
  velocities are the catalogue's peculiar velocities (FLAMINGO's are stored comoving and multiplied by a, from
  the dataset's metadata). τ_kSZ = c Σ u_i K_i / Σ u_i², u_i = v_i − ⟨v⟩ over the selection, the simulated
  counterpart of ThumbStack's estimator; same halo bootstrap as y and τ.
- **Three simulation τ** in the comparison (`tsz_ksz_ratio_sims.py -p configs/tsz/ksz_ratio_sims_lensfit.yaml`):
  `tau` (direct), `tau_ksz`, and `tau_ksz_v300` = τ_kSZ σ_v/300, which is what the data pipeline would report for
  that simulation if r_V were right.

## Results

**Lensing fits** (angular; comoving in brackets), density in h³ cMpc⁻³; A_Σ is the amplitude by which the
paper-density profile must be scaled to fit the lensing:

| Sample | n_best | A_Σ at the paper density | Verdict |
|---|---|---|---|
| LRG 1 | 1.2e-3 to 2.6e-3 (1.0e-3 to 2.3e-3) | 0.59–0.71 | calibrated, 5 of 5 (PTE 0.25–0.50) |
| LRG 2 | 7.5e-4 to 9.5e-4 (8.6e-4 to 1.2e-3) | 0.82–0.87 | calibrated, 4 of 4 |
| LRG 3 | 3.7e-4 to 4.7e-4 (5.4e-4 to 7.3e-4) | 1.02–1.10 | calibrated, 4 of 4 |
| LRG 4 | 6.1e-4 to 9.2e-4 | 0.91–0.98 | not calibrated: PTE 0.002 in all four |
| BGS | 1.1e-2 to 1.4e-2 (1.2e-2 to 1.9e-2) | 0.33–0.45 | calibrated for Illustris-1 (PTE 0.014) and FLAMINGO; TNG300-1 at the grid edge |

At n_best the mean parent mass is log10 M ≈ 13.2–13.4 (M☉/h) in every sample and simulation.

**Data over simulation**, k_B T_eff, R0 ≥ 2.875′, full samples, fiducial y map (24 K map in brackets):

| Sample, simulation | paper density, direct τ | calibrated, direct τ | calibrated, τ_kSZ | calibrated, τ_kSZ at 300 km/s |
|---|---|---|---|---|
| LRG 1, L1_m9 | 0.30 (0.38) | 0.33 (0.41) | 0.27 (0.34) | 0.31 (0.39) |
| LRG 1, fgas−8σ | 0.25 (0.31) | 0.28 (0.35) | 0.23 (0.29) | 0.26 (0.33) |
| LRG 1, Jet fgas−4σ | 0.28 (0.35) | 0.32 (0.40) | 0.26 (0.32) | 0.29 (0.36) |
| LRG 1, TNG300-1 | 0.34 (0.42) | 0.38 (0.47) | 0.28 (0.35) | 0.28 (0.35) |
| LRG 2, L1_m9 | 0.44 (0.50) | 0.47 (0.54) | 0.38 (0.43) | 0.42 (0.48) |
| LRG 2, fgas−8σ | 0.38 (0.43) | 0.40 (0.45) | 0.32 (0.37) | 0.36 (0.41) |
| LRG 2, Jet fgas−4σ | 0.41 (0.47) | 0.43 (0.50) | 0.34 (0.39) | 0.38 (0.43) |
| LRG 3, L1_m9 | 0.54 (0.67) | 0.53 (0.66) | 0.42 (0.52) | 0.45 (0.56) |
| LRG 3, fgas−8σ | 0.49 (0.61) | 0.48 (0.59) | 0.38 (0.47) | 0.40 (0.50) |
| LRG 3, Jet fgas−4σ | 0.52 (0.64) | 0.50 (0.62) | 0.38 (0.48) | 0.41 (0.51) |
| BGS, L1_m9, 24 K map | (0.17) | (0.18) | (0.15) | (0.18) |

Errors on the last column: 0.03–0.05 (LRG bin 1), 0.05–0.07 (bin 2), 0.07–0.10 (bin 3). Highest stellar-mass
thirds, last column, FLAMINGO: LRG bin 1 0.46–0.56, bin 2 0.41–0.48, bin 3 0.58–0.66 (0.67–0.76 on the 24 K map),
BGS 0.22–0.26. LRG bin 4 stays at the paper density (0.47–0.57, `docs/tsz_sims_results.md`). The comoving-fit
variant differs from the angular one by at most 0.03 for the full samples. Illustris-1 with the 300 km/s scaling is not
meaningful (its box gives σ_v = 230–254 km/s).

**Profile amplitudes** (data over simulation, calibrated, τ_kSZ at 300 km/s, full samples, A_y / A_τ): LRG bin 1
TNG300-1 0.27 / 0.84, L1_m9 0.33 / 0.96, fgas−8σ 0.42 / 1.48, Jet 0.41 / 1.29; LRG bin 2 0.21–0.31 / 0.59–0.87; LRG
bin 3 0.22–0.27 / 0.46–0.63; BGS (FLAMINGO) 0.07–0.12 / 0.76–1.19.

**τ_kSZ over direct τ**, R0 ≥ 2.875′, calibrated samples: FLAMINGO 0.81–0.83 (BGS, z = 0.30), 0.76–0.78 (LRG bin 1),
0.73–0.75 (bin 2), 0.70–0.71 (bin 3); TNG300-1 0.69–0.70. Bootstrap errors below 0.01 for FLAMINGO.

**Velocity dispersion** of the selected haloes (line of sight; the three axes agree to 1 km/s in FLAMINGO):
FLAMINGO L1_m9 352 (BGS), 347 (LRG bin 1), 334 (bin 2), 321 (bin 3) km/s; TNG300-1 306, 293, 280; Illustris-1
230–250.

Remarks (interpretation):

- The mass calibration matters for the absolute profiles (the y amplitude for LRG bin 1, TNG300-1 and FLAMINGO, rises from
  0.13–0.23 to 0.27–0.42) but not for the ratio.
- With the calibrated selection and the like-for-like τ, the fiducial FLAMINGO run reproduces the data τ of LRG
  bin 1 (0.96) and the strong-feedback runs fall below it (the data are 1.3–1.5 times higher); for LRG bins 2
  and 3 every simulation is above the data (0.46–0.87). This is not the kSZ paper's comparison (that one is a
  ratio to the lensing with direct gas stacks at the paper density) and should not be read against it without
  the checks below.
- The redshift trend of the deficit weakens with calibration (LRG bin 1 0.26–0.31, bin 3 0.40–0.45) but does not
  disappear.

## What is not established

- **How much of τ_kSZ/τ = 0.7–0.8 applies to the data.** The simulated estimator weights each subhalo by its own
  velocity, satellites included; a satellite's orbital motion is not the bulk motion of the gas around it. The
  data use reconstructed large-scale velocities, and r_V (0.65, 0.64) is calibrated against galaxy velocities.
  The test to run: the same estimator with the host halo's velocity, and with a velocity field smoothed like
  the reconstruction; and the decomposition of the direct τ into the part correlated with the halo's velocity.
- **r_V itself.**
- **Whether the data y is biased low** (foregrounds): the deficit now rests on y alone.
- **LRG bin 4** (no calibration) and **BGS on the fiducial y map** (no data temperature).
- **The lensing fit's own systematics**: the h of the lensing (Planck18) against each simulation's (up to 4% in
  ΔΣ for Illustris-1, 0.65% for FLAMINGO), not corrected; the radius convention (both carried); satellites treated
  as independent in the simulation covariance.
- **Stellar-mass thirds against the lensing mass bins** (LRG bin 1 and BGS only): reported in the fit records, not
  used; the data bins are thirds of the objects with a stellar mass (57% of LRG bin 1).

## Side findings

- SimulationStacker `src/utils.ksz_from_delta_sigma` omits (1+z)⁴ when converting a covariance given as a
  Quantity (DESIxHSC-Lensing's copy applies it). Not used by the new code; which existing scripts use that path
  was not checked. Not edited.
- `src/mapMaker.make_sz_field` cannot make a 2-D `kSZ` field as it stands (a three-column array is passed to the
  binning) and divides km/s by c in cm/s; the new script works around both without editing `src/`.
- The v1 `DSigma` kernel's discretisation makes kpc/h-mode and arcmin-mode stacks differ by up to 2% per bin for
  narrow annuli; the v2 filter agrees between modes to 6e-8.

## Checks

| Check | Result |
|---|---|
| Paper-density total-mass profile against the production curve | max relative difference 4e-14, 9 of 9 with a reference |
| kpc/h-mode against converted arcmin-mode ΔΣ on real haloes | 1e-14, 18 of 18 |
| Data ΔΣ inversion against the lensing pipeline's tables | 2e-16 (mean), 6e-16 (covariance) |
| Calibrated stacks: τ maps, selection, halo counts against the fit records | identical; counts equal |
| Data fits recomputed against `ksz_ratio_more_randoms.csv` | 120 of 120 |
| Old comparison config through the new code, real data | seven tables byte-identical to the 2026-11-21 run |
| Tests | ThumbStack_kSZ `tsz`: 313 passed; SimulationStacker `tsz`: the three tSZ test files, 56 passed |
| Code review | Units F and G: one Critical each side of the interface (an empty calibrated variant read as −∞), fixed before any real run; the fixes after review were tested, not re-reviewed |

## Where the numbers are

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`.

- Lensing fits: `$TSZ/sims/lensfit/{sample}/{sim}.json` (+ `.npz`), `lensfit_summary.csv`, `checks/`.
- kSZ fields: `$TSZ/sims/products/*/products/2D/*kSZ*`. Calibrated stacks: `$TSZ/sims/stacks_lensfit/{target}/{sim}.npz`;
  checks `$TSZ/sims/checks_lensfit/`. The 2026-11-21 stacks in `$TSZ/sims/stacks/` are unchanged.
- Comparison: `$TSZ/ksz_ratio/sims_lensfit/ksz_ratio_sims_lensfit_{comparison,lensfit,velocity,tau_ksz_over_tau,sim_theta,mass,beam,beam_spread,sim_profiles,data_check}.csv`
  and `.json` (4,032 comparison rows); figures there and in the main checkout's
  `desi/figures/2026-11/11-21/ksz_ratio_sims_lensfit_*` (git-ignored).
- Jobs (interactive, one node, account `desi`): 61743824 (first lensing fits, superseded by the rerun), 61744580
  (18 kSZ fields, 1 h 07), 61746815 (lensing fits rerun, 15 min; calibrated stacks, 20 min). Comparison on a login
  node.
- Code: SimulationStacker `tsz` `91c5af7`; this repo `tsz` `9950437`.
