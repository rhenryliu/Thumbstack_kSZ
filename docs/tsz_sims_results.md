# tSZ/kSZ ratio: data against simulations

*2026-11-21. Phase 2 of `docs/tsz_plan.md` ("Next" item 3 of `docs/STATUS.md`), run delegated. The data ratio of
`docs/tsz_ratio_results.md` (section 3) against the same ratio measured in simulations with the same filter (the
v2 filter, `DSigma_lensing`, on 0.25′ stamps), the same 1.6′ beam and the kSZ paper's halo selection. Every number
traces to a file under "Where the numbers are". Interpretations are marked as such. **Provisional: the halo
masses of the simulated samples are not calibrated against the lensing, and the data-side caveats of the ratio
(the y-map choice, v_los = 300 km/s, r_V) all carry over.***

## Summary

1. **The data temperature is below every simulation, in every sample.** k_B T_eff (data) / k_B T_eff
   (simulation) over R0 ≥ 2.875′, full samples, fiducial y map (24 K map in brackets), range over the simulations:
   LRG bin 1 0.25–0.34 (0.31–0.42); bin 2 0.38–0.46 (0.43–0.53); bin 3 0.49–0.59 (0.61–0.73); bin 4 0.47–0.57
   (0.57–0.69); BGS, 24 K map only, 0.14–0.19. Statistical errors on each ratio are 0.04–0.2 (table below).
2. **The deficit is largest at low stellar mass.** In LRG bin 1 the highest third is at 0.41–0.57 of the
   simulations, the middle and lowest thirds at 0.14–0.24 and 0.09–0.15. The simulations' highest third is 1.35–1.6
   times hotter than their middle third; the data's is about 4 times hotter. At z ≈ 0.87–1.0 the highest thirds
   reach 0.72–0.86 (bin 3) and 0.83–0.99 (bin 4), consistent with 1 within the errors.
3. **Both profiles are below the simulations, y by more.** Fitting each simulation's profiles to the data (LRG
   bin 1, full): y amplitude 0.13–0.37, τ amplitude 0.35–1.23 (FLAMINGO fgas−8σ: 0.23 ± 0.02 and 0.84 ± 0.10; Jet
   fgas−4σ: 0.23 ± 0.02 and 0.72 ± 0.09; L1_m9: 0.16 ± 0.01 and 0.49 ± 0.06). So part of the difference may be
   that the simulated samples are more massive than the data's: the selection is an abundance, not calibrated on
   the lensing (my reading; see "What is not established").
4. **The beam cancels in the ratio.** θ(1.6′ beam)/θ(no beam) is 0.99–1.01 on average with a spread over the
   simulations of 0.5–1.7%, for every sample: no beam correction is needed for the ratio, and it does not depend
   on the simulation.
5. **Scatter in stellar mass changes little.** With 0.2 dex scatter (in the thirds only, or before the abundance
   matching) the simulation temperatures move by a few per cent for FLAMINGO and up to about 8% for TNG300-1; it does not produce the
   data's steep mass trend. Illustris-1 (70 haloes per third) is too noisy to say anything about thirds.
6. **The simulation side reproduces the paper's products exactly**: new τ maps equal the paper's cached maps
   (10 of 10 with a reference), the new stacking path reproduces the production v2-filter curves (9 of 9), the
   selection is identical halo by halo (18 of 18).

## Method

- **Simulations** (SimulationStacker branch `tsz`, `scripts/tsz/`, config `scripts/configs/tsz/sim_sz_ratio.yaml`):
  FLAMINGO L1_m9, fgas−8σ, Jet_fgas−4σ, TNG300-1 and Illustris-1 (SIMBA left out, the user's decision), `yz`
  projection, 0.5′ pixels, placed as the kSZ paper places them: LRG bin 1 at z = 0.5 (snapshots 67 / 67 / 103), BGS
  at 0.26 (TNG300-1 80, Illustris-1 116; FLAMINGO 71 at 0.30), LRG bin 2 at 0.75 (FLAMINGO 62; TNG300-1 57 at its
  header z = 0.757), LRG bins 3 and 4 at 1.0 (FLAMINGO 57; TNG300-1 50 at 0.997). LRG bins 3 and 4 share one
  simulation target, so their thirds (different stellar-mass cuts in the data) are compared with the same
  simulated thirds.
- **Fields.** `tSZ` and `tau` from the existing `mapMaker`, cached unbeamed under `$TSZ/sims/products/`; the
  1.6′ beam is applied at stacking as `makeMap` does. Both fields are dimensionless per-pixel means with the same
  area, scale-factor and h factors (TNG-type: `mapMaker.py:545-554`; FLAMINGO: `:395-404`, `:523`), so y/τ is
  k_B T/(m_e c²) weighted by electron number; constant-temperature and mixed-temperature known answers pass at
  1e-6 (float32 inputs). For FLAMINGO the ratio is exact only when a snapshot is placed at its header redshift
  (enforced; true for 57, 62, 67, 71).
- **Selection.** Subhaloes abundance-matched by stellar mass inside the 5e14 M☉/h parent-mass cap, 5e-4 (LRG) and
  1e-3 (BGS) h³ cMpc⁻³; thirds by stellar mass. Variants: `sham` (the paper's selection, thirds on true M*);
  `sham_thirds_scatter0.2` (thirds on M* with 0.2 dex scatter); `sham_scatter0.2` (scatter before the abundance
  matching). Halo bootstrap, 1000 resamples shared by y and τ.
- **Comparison** (`tsz_ksz_ratio_sims.py`): the simulation ratio is the same profile-likelihood estimator as the
  data's, with the data covariances of the matching sample, selection and y map as weights; its error from the
  halo bootstrap (resamples at infinity kept, intervals may be open). Data over simulation combines the data's
  Δχ² = 1 interval and the simulation's 16–84% interval in quadrature. The profile amplitudes A_y, A_τ are
  generalised least squares with the data covariance, with a simulation bootstrap term. The data fits are
  recomputed and must equal `ksz_ratio_more_randoms.csv` (120 of 120).
- The data τ is T_kSZ / (r_V T_CMB v_los / c) with v_los = 300 km/s and r_V = 0.65 (LRG), 0.64 (BGS); the
  simulations' τ is the true one. Data over simulation is like for like only up to that factor.

## Results

k_B T_eff [keV] over R0 ≥ 2.875′, `sham` variant; data on the fiducial y map (24 K map in brackets); data over
simulation on the fiducial map with its combined error:

| Sample | Data | TNG300-1 | L1_m9 | fgas−8σ | Jet fgas−4σ | Data/sim, range |
|---|---|---|---|---|---|---|
| LRG 1, full | 0.39 (0.48) | 1.14 | 1.28 | 1.55 | 1.36 | 0.25–0.34 (each ± 0.04–0.05) |
| LRG 1, highest third | 0.74 (0.85) | 1.30 | 1.49 | 1.81 | 1.62 | 0.41–0.57 (± 0.06–0.12) |
| LRG 1, middle third | 0.17 (0.22) | 0.96 | 1.01 | 1.21 | 1.03 | 0.14–0.18 (± 0.04–0.07) |
| LRG 2, full | 0.47 (0.54) | 1.02 | 1.07 | 1.25 | 1.14 | 0.38–0.46 (± 0.05–0.08) |
| LRG 2, highest third | 0.61 (0.63) | 1.14 | 1.25 | 1.44 | 1.34 | 0.42–0.53 (± 0.05–0.09) |
| LRG 3, full | 0.49 (0.61) | 0.83 | 0.91 | 1.01 | 0.95 | 0.49–0.59 (± 0.08–0.13) |
| LRG 3, highest third | 0.85 (0.97) | 0.98 | 1.07 | 1.17 | 1.12 | 0.72–0.86 (± 0.16–0.33) |
| LRG 4, full | 0.47 (0.57) | 0.83 | 0.90 | 1.00 | 0.95 | 0.47–0.57 (± 0.11–0.22) |
| LRG 4, highest third | 0.97 (1.20) | 0.98 | 1.07 | 1.17 | 1.12 | 0.83–0.99 (± 0.28–0.91) |
| BGS, full, 24 K map | (0.24) | 1.23 | 1.42 | 1.69 | 1.41 | 0.14–0.19 |
| BGS, highest third | 0.33 (0.33) | 1.37 | 1.61 | 1.98 | 1.70 | 0.16–0.24 (± 0.03–0.05) |

Illustris-1: 1.35 (LRG bin 1, 210 haloes) and 1.62 (BGS, 421 haloes). Simulation bootstrap intervals are 1% wide
for FLAMINGO, 3–4% for TNG300-1 and about 10% for Illustris-1 on the full samples. The lower thirds and the other
rows are in the comparison CSV; the lowest thirds of LRG bin 4 and BGS and the full BGS sample on the fiducial
map have no data temperature (negative or open, `docs/tsz_ratio_results.md`).

Profile amplitudes of the simulations fitted to the data, full samples, fiducial map (A_y / A_τ): LRG bin 1
TNG300-1 0.13 / 0.35, L1_m9 0.16 / 0.49, fgas−8σ 0.23 / 0.84, Jet 0.23 / 0.72, Illustris-1 0.37 / 1.23; LRG bin 2
0.16–0.25 / 0.36–0.65; LRG bin 3 0.22–0.31 / 0.36–0.58; LRG bin 4 0.22–0.32 / 0.32–0.52; BGS 0.01–0.09 / 0.16–1.02.

Simulated samples (`sham`, LRG bin 1, FLAMINGO L1_m9): mean log10 of the parent FoF mass 13.28, log10 of the mean
13.56 (M☉/h); thirds 13.05, 13.21, 13.59 in mean log10. TNG300-1: 13.29 and 13.55.

Remarks (interpretation):

- The discrepancy shrinks with redshift (LRG bin 1 to bin 4) and is worst for BGS, the sample whose y maps are
  most affected by foregrounds and whose two routes do not close (`docs/tsz_ratio_results.md`). A y biased low by
  dust would act in this direction; so would a real effect. The data here do not separate them.
- If the simulated haloes are too massive by a factor m, the simulated y, τ and T_eff are too high by about
  m^(5/3), m and m^(2/3). A τ amplitude of 0.72 (Jet fgas−4σ, LRG bin 1), if it were all mass, would be m = 1.4 and
  a temperature factor 1.25: the data-over-simulation of 0.28 would become 0.35. That is arithmetic, not a
  measurement: the τ amplitude also depends on the gas distribution, which is what the kSZ paper measures.
- The size of the effect (a factor 2–4 for the full LRG samples) is larger than the factor ≈ 2 of Siegel et al.
  (arXiv:2608.00164) at 1.6′; the filter, radii, selection and samples differ, so the numbers are not comparable
  one to one.

## What is not established

- **The halo mass of the simulated samples against the data.** The third probe does it: the simulated ΔΣ of the
  same haloes against the lensing v2.1 ΔΣ (the kSZ paper's own comparison), or a selection tuned to the lensing
  as Siegel et al. do. Until then data over simulation mixes temperature and sample mass.
- **Whether the data y is biased low.** The single-frequency route is not used in the ratio; the y-map choice
  moves T_eff by 20–25%; nothing here tests a foreground bias of a factor 2.
- **v_los = 300 km/s and r_V** against the simulations' own velocity normalisation: T_eff (data) is linear in both.
  A simulated kSZ estimator (velocity-weighted stack, with reconstruction noise r_V) would close this.
- **Star-forming gas.** FLAMINGO sets y and n_e to zero for star-forming gas; TNG includes it in both: the
  electron-weighted temperature differs in definition between the suites.
- **Satellites, miscentring, the parent-mass cap against the data's cluster mask, the radio population**: as in the
  kSZ paper's simulation comparison; not varied here.
- **SIMBA** (left out), and Illustris-1 beyond the full samples.

## Checks

| Check | Result |
|---|---|
| New beamed τ map against the paper's cached map | identical (max relative difference 0.0), 10 of 10 with a reference; the cached maps carry the 1.6′ beam |
| New stacking path on the paper's cached ionised-gas map against the production curve | identical, 9 of 9 (FLAMINGO snapshots 67, 62, 57); no reference for TNG300-1, Illustris-1, FLAMINGO 71 |
| Selection against `stack_on_array`'s own, halo by halo | identical, 18 of 18; 157,910 (FLAMINGO LRG), 315,821 (FLAMINGO BGS), 4,307 / 8,615 (TNG300-1), 210 / 421 (Illustris-1) |
| Data fits recomputed against `ksz_ratio_more_randoms.csv` | 120 of 120 equal |
| Tests | ThumbStack_kSZ `tsz`: 301 passed; SimulationStacker `tsz`: the new file and the units test, 29 passed (its full suite was not run) |
| Code review | Unit D: no Critical; Unit E: one Critical (the at-infinity rule of the resample fits depended on the grid), fixed and tested before any real run |

## Where the numbers are

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`.

- Fields: `$TSZ/sims/products/{FLAMINGO,IllustrisTNG}/products/2D/` (36 fields with `.json` sidecars).
- Stacks: `$TSZ/sims/stacks/{LRG_z1,BGS,LRG_z2,LRG_z34}/{sim}.npz` (+ `.json`); checks `$TSZ/sims/checks/`.
- Comparison: `$TSZ/ksz_ratio/sims/ksz_ratio_sims_more_randoms_{comparison,sim_theta,beam,beam_spread,mass,sim_profiles,data_check}.csv`
  and `.json` (1,584 comparison rows: three ranges, both y maps, three variants); figures in `figures/` there and
  copies in the main checkout's `desi/figures/2026-11/11-21/ksz_ratio_sims_more_randoms_*` (git-ignored). In the
  T_eff figure the legend covers the simulations' full-sample points of some panels (cosmetic, not fixed).
- Jobs (interactive, one node, account `desi`): 61718116 (24 FLAMINGO fields, 1 h 03; 17 GB per pass, step peak
  465 GB of 476 GB), 61720955 (TNG300-1 and Illustris-1 fields, 1 h 24; a TNG300-1 pass 35–42 min, 4 GB),
  61723277 (18 stacks and checks, 6 min). Logs: `/pscratch/sd/r/rhliu/logs/tsz-sims-*.log` and SimulationStacker-tsz
  `Outputs_Perlmutter/tsz_sims-*`. The comparison ran on a login node (about 4 min).
- Code: SimulationStacker `tsz` `765fb20`; this repo `tsz`: `tsz_ksz_ratio_sims.py`, `configs/tsz/ksz_ratio_sims.yaml`.
