# The kSZ estimator with realistic velocities: does a velocity-weighted stack measure τ?

*2026-11-22. Follow-up of `docs/tsz_sims_calibrated_results.md` ("What is not established", first item), run
delegated. The v2 filter (`DSigma_lensing`) throughout; simulations as in that document. Every number traces to a
file under "Where the numbers are". Interpretations are marked as such.*

## Summary

1. **Treated exactly as the data are, the simulated kSZ gives an optical depth within 2–13% of a direct τ stack.**
   With velocities reconstructed from the galaxy distribution as DESI does and the paper's conversion
   (division by r_V × 300 km/s), the "data-like" τ over the direct τ, R0 ≥ 2.875′, FLAMINGO L1_m9, is 1.09 (LRG
   bin 1), 1.06 (bin 2), 1.02 (bins 3–4) and 1.13 (BGS), with bootstrap errors below 0.01 (Jet fgas−4σ: 1.05–1.06
   for LRG bin 1; the other cases are in the tables).
2. **The 0.70–0.83 reported on 2026-11-21 was specific to weighting by each galaxy's own velocity.** With the host
   halo's velocity the estimator gives 0.84–0.96 of the direct τ; with the true velocity field smoothed at 5–15
   Mpc/h, 1.04–1.24. A satellite's orbital motion is not the motion of the gas around it.
3. **The simulated reconstruction recovers the paper's r_V.** The reconstructed velocity correlates with the
   galaxies' own true velocities at 0.60–0.61 and with their host haloes' at 0.69–0.71, in every FLAMINGO case
   (the paper uses 0.65 for LRG and 0.64 for BGS). A periodic box has no mask, edges or redshift evolution, so
   these are upper bounds for the survey.
4. **Why the data-like value is close to 1:** the reconstruction recovers about 0.6 of the velocity while the
   true line-of-sight dispersion is 321–352 km/s against the assumed 300: 0.60 × 345 / (0.65 × 300) ≈ 1.06, and
   the smoothed velocity sees slightly more of the correlated gas than a direct stack weights.
5. **Consequences.** (a) The kSZ paper's simulation curves (direct ionised-gas stacks) are like for like with
   the kSZ data to about 5–10% by this test; the earlier flag that they might be 20–30% high is withdrawn. (b)
   For the tSZ/kSZ temperature, data over simulation with the data-like τ is 0.30–0.36 (LRG bin 1), 0.48–0.54
   (bin 3), 0.48–0.53 (bin 4, paper density), covariance-weighted, fiducial y map: the deficit is in y.

## Method

SimulationStacker `tsz`, `scripts/tsz/sim_velocities.py` and `stack_sz_sims.py --velocities`; the estimator is
τ_X = c Σ u_i K_i / Σ u_i², u_i = v_X,i − ⟨v_X⟩ over the selection, K the v2-filter value of the kSZ map
(τ v_los/c), for velocities X:

- `own`: the subhalo's own; `host`: the host halo's central for satellites;
- `smooth5/10/15`: the true velocity field (momentum over mass of all subhaloes with stellar mass, 2 Mpc/h
  cells) Gaussian-smoothed at 5, 10, 15 Mpc/h, excluding the galaxy's own contribution;
- `recon_paper`, `recon_cal`: reconstructed as the data are. Tracers (the stellar-mass abundance-matched sample
  at the paper density, or at the lensing-calibrated density; no parent-mass cap) are moved to redshift space
  along the line of sight; pyrecon's iterative FFT reconstruction (3 iterations, RecSym, 15 Mpc/h smoothing, 4
  Mpc/h cells; LRG b = 2.0, f = 0.834; BGS b = 1.5, f = 0.69: the DESI BAO papers, quoted in
  `scripts/configs/tsz/sim_velocities.yaml`; the reconstructed catalogues' headers carry no settings); the
  velocity is a H f × (line-of-sight shift) / (1 + f(0.78)), the operations of
  `desi/spec_Y3/catalogue/prepare_catalogue_yaml.py` in the same order.
- **Data-like optical depth**: [std(v_rec) Σ u K / Σ u²] / (r_V × 300 km/s / c), with r_V = 0.65 (LRG), 0.64 (BGS):
  ThumbStack's `ksz_uniformweight` and the paper's conversion in simulation units.

Differences from the survey pipeline: a periodic box with a plane-parallel line of sight, no randoms, mask or
padding, CIC rather than TSC assignment; the growth-factor rescaling of the catalogue velocities
(`VEL_LOS_RENORM`) is a constant here and cancels in the data-like τ and in the correlations (it does not cancel
in the dispersion of the reconstructed velocity, which is therefore not comparable with the catalogue's).

## Results

Simulated τ over the direct τ, R0 ≥ 2.875′, full samples, FLAMINGO L1_m9, paper-density selection (the calibrated
selections agree to 0.02; bootstrap 16–84% intervals are ±0.005–0.01):

| Velocity | LRG 1 (z = 0.5) | LRG 2 (0.75) | LRG 3–4 (1.0) | BGS (0.30) |
|---|---|---|---|---|
| own | 0.79 | 0.75 | 0.71 | 0.82 |
| host | 0.91 | 0.87 | 0.84 | 0.93 |
| true field, 5 / 10 / 15 Mpc/h | 1.07 / 1.14 / 1.21 | 1.08 / 1.15 / 1.21 | 1.07 / 1.14 / 1.20 | 1.09 / 1.16 / 1.22 |
| **data-like, tracers at the paper density** | **1.08** | **1.06** | **1.02** | **1.13** |
| data-like, tracers at the calibrated density | 1.09 | 1.06 | 1.02 | 1.13 |

Jet fgas−4σ, LRG bin 1: own 0.77, host 0.88, data-like 1.05–1.06.

Velocities (FLAMINGO L1_m9, full samples): line-of-sight dispersion of the galaxies' own velocities 342–352
(BGS, LRG 1), 333 (LRG 2), 321 (LRG 3–4) km/s; of the host velocities 292–312; correlation of the reconstructed
velocity with the own velocity 0.60–0.61 and with the host velocity 0.69–0.71; of the 15 Mpc/h smoothed true
field with the own velocity 0.67.

Sensitivity to the reconstruction settings (point estimates, sidecar `velocity_sensitivity`): for BGS, f = 0.682
(DR1) and b = 1.2 or 2.0 (unsourced bracket; no source gives the settings for the BGS_BRIGHT-20.2 sample) leave the
correlation (0.603) and the data-like ratio (1.126) unchanged and rescale the reconstructed dispersion (239,
201, 159 km/s for b = 1.2, 1.5, 2.0); for LRG bins 3–4, the DR2 LRG+ELG settings (b = 1.6, f = 0.86) give 1.024
against 1.024.

Data over simulation with the data-like τ (covariance-weighted likelihood, fiducial y map, six outer bins,
FLAMINGO L1_m9 / fgas−8σ / Jet fgas−4σ):

| Sample, selection | direct τ | data-like τ (calibrated tracers) | τ amplitude, data-like |
|---|---|---|---|
| LRG 1, calibrated | 0.33 / 0.28 / 0.32 | 0.36 / 0.30 / 0.33 | 0.84 / 1.30 / 1.13 |
| LRG 2, calibrated (not robust: `docs/tsz_amplitude_checks.md`) | 0.47 / 0.40 / 0.43 | 0.49 / 0.42 / 0.44 | 0.54 / 0.74 / 0.71 |
| LRG 3, calibrated | 0.53 / 0.48 / 0.50 | 0.54 / 0.48 / 0.49 | 0.40 / 0.52 / 0.53 |
| LRG 4, paper density | 0.52 / 0.47 / 0.50 | 0.53 / 0.48 / 0.49 | 0.38 / 0.50 / 0.53 |

The y amplitude (data over simulation) for the same rows is 0.33–0.42 (LRG 1), 0.26–0.31 (LRG 2), 0.23–0.27
(LRG 3), 0.23–0.32 (LRG 4).

## What is not established

- **The survey's r_V.** The box gives 0.60–0.70 without mask, edges, redshift evolution or the survey's density
  variations; the paper's 0.65 and 0.64 are inside that range, and T_eff (data) is linear in r_V.
- **Only FLAMINGO's reconstruction is meaningful**: Illustris-1's box (75 Mpc/h, an 18-cell mesh) and partly
  TNG300-1's (205 Mpc/h) are too small for a 15 Mpc/h reconstruction; their rows are in the tables and should
  not be quoted.
- **The τ amplitudes** (0.84–1.30 for LRG bin 1, 0.4–0.5 for bins 3–4) are generalised least squares amplitudes
  over six correlated bins; quote them with the sum ratios of `docs/tsz_amplitude_checks.md`, section 4.
- **Whether the data y is biased low** by foregrounds: the remaining candidate on the data side.

## Checks

| Check | Result |
|---|---|
| Linear-theory box, no shot noise: reconstructed against true velocity | correlation > 0.99, slope 1 ± 0.03, sign positive (test) |
| Data-like formula on synthetic haloes | τ r σ_true / (r_V × 300), any rescaling of v_rec (test) |
| Operations against `prepare_catalogue_yaml.py` | same order and sign (code review, line by line) |
| `tau_ksz_own` against the 2026-11-21 `tau_ksz` | equal to 1e-11; y and τ arrays identical |
| Mesh sizes | all even after the fix (340 and 170 cells for FLAMINGO); the first job failed on an odd mesh (341) |
| pyrecon | the non-MPI cosmodesi build (the MPI build fails to import: CUDA library mismatch); nothing installed |
| Tests | SimulationStacker `tsz`: velocity, stack and lensing-fit test files, 89 passed; ThumbStack_kSZ `tsz`: 345 passed with the comparison extension |
| Code review | Unit K: no Critical; warnings folded in (self-exclusion in the smoothed field, uncapped tracers). The comparison extension was tested (both earlier configs byte-identical on real data), not reviewed |

## Where the numbers are

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`.

- Stacks: `$TSZ/sims/stacks_vel/{target}/{sim}.npz` (+ `.json`: settings, sources, formulae, sensitivity runs).
- Comparison: `$TSZ/ksz_ratio/sims_vel/ksz_ratio_sims_vel_{tau_source_over_tau,velocity_sources,source_summary,comparison,...}.csv`
  (13,392 comparison rows); figures there and in the main checkout's `desi/figures/2026-11/11-22/` (or the run
  date's folder), git-ignored.
- Jobs (interactive, one node, account `desi`): 61770110 (first attempt: the probe failed on the odd mesh after
  0.8 min; nothing written), 61771397 (18 stacks, 25 min), 61772564 (comparison).
- Code: SimulationStacker `tsz` `6ecbaec`; this repo `tsz` `37bc498`.
