# Independent checks of the Compton-y amplitude

*2026-11-21. Two checks asked for after `docs/tsz_sims_calibrated_results.md` found the data's stacked y at about
a third of the simulations' at lensing-matched selection: is the simulated y right, and is the data pipeline's
amplitude right? Run delegated. Every number traces to a file under "Where the numbers are". Interpretations are
marked as such.*

## Summary

1. **The simulated y is right.** Cylinder integrals of our FLAMINGO y field reproduce the halo catalogue's own
   Compton-Y (SOAP, 5 × R500c) to 0.96–1.04 at M500c ≥ 10¹⁴ M☉ in all three runs and at z = 0.3, 0.5, 0.75 and 1.0
   (0.86–0.96 at 10^13.5–10^14 under the strict isolation rule; below 10^13.75 the test loses its power).
2. **The simulated temperature is what the catalogue says.** The electron-weighted temperature of the stacked
   samples from catalogue quantities alone, inside 5 × R500c and weighted per selected galaxy as a stack is, is
   0.97–1.10 keV for LRG bin 1; the stacked y/τ is 1.02–1.26 keV.
3. **FLAMINGO is not above the observed Y–M relation at cluster masses.** The catalogue's Y500 is 0.70–0.88 of the
   Arnaud et al. (2010) relation over M500c = 10¹⁴–10¹⁵ M☉ (1.04–1.32 if the observed masses are low by 20%).
4. **The data pipeline's amplitude is right to about 5%.** ACT DR5 clusters (S/N > 7, 961 clusters) through the
   same driver, mask handling and v2 filter (`DSigma_lensing`) on the fiducial DR6.02 y map, against the Arnaud
   et al. pressure profile at the catalogue masses through the same beam, stamp interpolation and filter: data over
   model 0.966 ± 0.004 over nine bins and 0.994 ± 0.006 over R0 ≥ 2.875′; 0.92–1.04 across the model variants with
   the uncorrected masses.
5. **So the low y of the galaxy stacks is not a units, map-making or pipeline error on either side.** With plain
   ratios of sums over R0 ≥ 2.875′ (no covariance weighting), the data y is 0.34–0.48 (LRG bin 1), 0.36–0.43
   (bin 2) and 0.30–0.35 (bin 3) of the lensing-calibrated simulations.
6. **Two earlier statements are corrected** (section 4): LRG bin 2's temperature ratio depends on the estimator,
   and the pilot's "0.75–0.85 of the published CAP amplitude" rested on a reference file that cannot be verified.

## 1. Simulated y against the halo catalogue

SimulationStacker `tsz`, `scripts/tsz/check_sim_y_catalogue.py`. Catalogue units from the file attributes (checked at
run time): `SO/*/ComptonY` in physical Mpc², no h; radii and centres comoving Mpc; masses 10¹⁰ M☉.

**Map against catalogue** (cylinder of 5 × R500c, background from a 5–7 × R500c annulus, over the catalogue's
spherical Y inside 5 × R500c; ratio of sums per mass bin):

| M500c | strict isolation (projected through the box) | isolation within ±10 R500c along the line of sight |
|---|---|---|
| 10^14.0–10^14.75, all runs and snapshots | 0.96–1.00 | 0.99–1.06 |
| 10^13.75–10^14.0 | 0.92–0.96 | 0.90–1.05 |
| 10^13.5–10^13.75 | 0.87–0.96 | 0.65–1.20 (scatter dominated) |

At 1 × R500c the cylinder reads 1.13–1.49 times the sphere (1.20 for the Arnaud profile; more for the
strong-feedback runs, whose gas is more extended): the expected geometric effect. Below 10^13.75 the rows do not
test the field: the strict rule leaves 12–111 haloes per bin, R500 is one to two pixels, and the projected
background of the 1 Gpc box dominates a single halo.

**Temperatures from the catalogue**, LRG bin 1, full samples (k_B T = m_e c² ΣY / (σ_T ΣN_e), N_e from the hot gas
mass, fully ionised with the file's helium fraction; each host counted once per selected galaxy, as a stack
does):

| Run, selection | inside R500c | inside 5 × R500c | each host once, 5 × R500c | stacked y/τ (ratio of sums, six outer bins) |
|---|---|---|---|---|
| L1_m9, paper density / calibrated | 2.27 / 2.38 | 0.97 / 1.00 | 0.69 / 0.57 | 1.10 / 1.02 |
| fgas−8σ | 2.76 / 2.87 | 1.06 / 1.10 | 0.76 / 0.65 | 1.26 / 1.17 |
| Jet fgas−4σ | 2.43 / 2.51 | 1.02 / 1.05 | 0.74 / 0.62 | 1.17 / 1.08 |

The stacked value is close to the catalogue temperature inside 5 × R500c with the same weighting; they are not
the same quantity (a spherical aperture against a compensated filter at 1–6′), so this is a consistency check,
not an equality. Inside R500c the gas is more than twice as hot: the filter measures gas well outside R500c.

**Against observations**: the catalogue's Y500 over Arnaud et al. (2010), Eq. 20 (quoted verbatim in the script,
with the paper's cosmology converted to the simulation's h = 0.681), medians per mass bin: L1_m9 0.88, 0.86, 0.81,
0.77 at log M500c = 14.0–14.75 (z = 0.5; the same within 0.02 at z = 0.3 and 1.0); fgas−8σ 0.70–0.77; Jet fgas−4σ
0.76–0.80. With the observed (hydrostatic) masses taken as 0.8 of the true ones the ratios are 1.04–1.32.

What this does not show: the samples in question have parent masses near 10^13.3 M☉, where neither the map test
nor the observed relation is constraining. The check rules out an error in the simulated y; it does not show that
FLAMINGO is right at group masses.

## 2. Cluster known answer for the data pipeline

`make_tsz_cluster_catalog.py`, `tsz_cluster_model.py`, `tsz_cluster_check.py`. Catalogue: ACT DR5 clusters (4,195;
`/pscratch/sd/b/boryanah/ACTxDESI/ACT/DR5_cluster-catalog_v1.1.fits`), conventions from the catalogue paper and
the cluster finder's code: H0 = 70, Ωm = 0.3; `M500cUncorr` is the mass before the selection-bias correction;
central y in units of 10⁻⁴; a relativistic factor (about 0.96) is part of its relation. The model's central y
reproduces the catalogue relation's normalisation to 0.9998, and the catalogue's own central y for 671 clusters
to 0.957, where the relativistic factor alone gives 0.956.

Data over model, fiducial y map, wide mask (the kSZ mask keeps 5 of the 985 clusters), Arnaud profile at
`M500cUncorr`, truncated at 5 × R500, with the driver's stamp-interpolation window and the relativistic factor:

| Selection | Clusters | GLS amplitude, nine bins | sum ratio, nine bins | GLS, R0 ≥ 2.875′ | sum ratio, R0 ≥ 2.875′ |
|---|---|---|---|---|---|
| S/N > 7 | 961 | 0.966 ± 0.004 | 0.980 | 0.994 ± 0.006 | 1.004 |
| S/N > 10 | 364 | 0.960 ± 0.006 | 0.959 | 0.980 ± 0.008 | 0.966 |
| S/N > 7, lower-mass half | 488 | 0.994 ± 0.006 | | 1.035 ± 0.009 | |
| S/N > 7, higher-mass half | 473 | 0.950 ± 0.005 | | 0.975 ± 0.007 | |
| S/N > 7, no subtracted source at the centre | 902 | 0.969 ± 0.004 | | 0.998 ± 0.006 | |

Model variants (S/N > 7, nine bins / outer six): the catalogue's own relation 1.009 / 1.036; with a 0.5′ pixel
window as well 0.981 / 1.002; no interpolation window 0.934 / 0.979; no relativistic factor 0.917 / 0.944; the
selection-bias-corrected masses 1.126 / 1.165 (expected: those masses are lower than the ones that reproduce the
measured signal). The shape is not fitted well over nine bins (PTE 1e-18 with 0.4% errors: miscentring and
profile scatter are not modelled); the outer six are acceptable (PTE 0.025).

On the β = 1.6, 24 K map the sum ratios are the same (0.976 over nine bins, 1.006 over the outer six), but the
GLS amplitude over nine bins is 0.03: with nine strongly correlated bins and a shape mismatch the generalised
least squares amplitude falls far outside the range of the per-bin ratios. That is a property of the estimator,
not of the map (see section 4).

Limits: the catalogue was selected on ACT data (another pipeline on overlapping data, not another instrument);
the model ignores the map pixels narrowing in right ascension away from the equator (a painted 2′ Gaussian at
dec −50° comes out 2.7% above the model at 1′ and under 0.25% beyond 2.9′); the relativistic factor is the
cluster finder's 148 GHz value.

## 3. What follows

Both ends are verified to a few per cent where they can be tested, at cluster masses. The data's
k_B T_eff of 0.4–0.5 keV against about 1.1 keV in the simulations is therefore either real, or a bias specific
to the galaxy stacks: foregrounds lowering y at group masses, or the τ normalisation (r_V, the velocity
weighting; `docs/tsz_sims_calibrated_results.md`). Not done: dust anchored above 220 GHz (Planck 353–857 GHz
stacks), Planck y maps at wide apertures, the kSZ estimator with host or smoothed velocities.

## 4. Corrections to earlier statements

- **Estimator dependence (new).** Plain ratios of sums over R0 ≥ 2.875′, data over calibrated simulation, FLAMINGO,
  fiducial map (computed in the session from `ksz_ratio_more_randoms_profiles.csv`,
  `ksz_ratio_sims_lensfit_sim_profiles.csv` and `ksz_ratio_sims_lensfit_velocity.csv`; not yet a script output):

  | Sample | y | τ (kSZ-estimated, 300 km/s) | temperature | covariance-weighted temperature (2026-11-21 table) |
  |---|---|---|---|---|
  | LRG bin 1 | 0.38–0.45 | 0.94–1.25 | 0.35–0.40 | 0.26–0.31 |
  | LRG bin 2 | 0.36–0.40 | 0.26–0.33 | 1.23–1.37 | 0.36–0.42 |
  | LRG bin 3 | 0.30–0.32 | 0.73–0.85 | 0.38–0.41 | 0.40–0.45 |

  Bins 1 and 3 agree between the two estimators to within about 0.1 (the covariance-weighted errors are 0.03–0.10). **LRG bin 2 does not**: its kSZ profile
  falls to zero and below beyond about 4′ (the shape test already failed there), so the sum of τ over the outer
  bins is small and the temperature ratio is 1.2–1.4 by sums against 0.36–0.42 by the likelihood. The LRG bin 2
  temperature should not be quoted; its y deficit (0.36–0.40) is unaffected.
- **The 24 K map and clusters.** An earlier message in this session read the nine-bin GLS amplitude of 0.03 on the
  24 K map as the map failing at cluster centres. The sum ratio is 0.98: it was the estimator.
- **The pilot's CAP cross-check** (`docs/tsz_pilot_results.md`, "CAP cross-check"; `docs/STATUS.md` open issue): the
  "0.75–0.85 of the published photometric amplitude" compared with `SimulationStacker/data/tSZ/fig4.csv`, whose
  origin is unknown (not in the Zenodo record; its null χ² with its own covariance is 553 for the first bin
  against the paper's 384.2). The Zenodo record's own `fig4.csv` and `fig3.csv` (record 14706729, as read by the
  subagent, not re-checked by the orchestrator) have identical values in all 16 columns, traced to a variable
  not reassigned in cell 8 of `scripts/ThumbStack_AllProfiles_zenodo.ipynb`. The photometric catalogue
  (`/global/homes/r/rhliu/projects/ThumbStack/output/catalog/DESI_pz1/catalog.txt`, 1,118,496 rows) and mask are
  identified; "Next" item 8 stopped for want of verified published numbers. Old ring-filter stacks of that
  catalogue on the DR6.02 and the earlier internal map agree to 0.95–1.02 per aperture.

## Checks

| Check | Result |
|---|---|
| Arnaud et al. profile integrals I(1), I(5), J(1) | within 0.1% of the paper's, in both repos' implementations |
| Model central y at 3 × 10¹⁴ M☉ against the catalogue relation | 0.9998; recomputed independently by the reviewer |
| Beam + filter chain against a direct 2-D convolution | 0.03% per bin (reviewer) |
| Painted Gaussians through the real driver against the model | 0.1% per bin at the equator |
| Rows: FITS, converted catalogue, sidecar | coordinates and redshifts bit-identical |
| Tests | ThumbStack_kSZ `tsz`: 339 passed; SimulationStacker `tsz`: the y-check and stack test files, 42 passed |
| Code review | Units H and I: no Critical; warnings fixed, the fixes tested but not re-reviewed |

## Where the numbers are

`$TSZ` = `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`.

- Simulation check: `$TSZ/sims/ycheck/ycheck_{map_catalogue,temperature,y_m500}.csv`, `ycheck.json`, `ycheck.png`.
- Cluster check: `$TSZ/cluster_check/cluster_check_summary.csv`, `cluster_check.md`, `cluster_check.png`; catalogue
  `$TSZ/catalogues/clusters_act_dr5/`; selections `$TSZ/selections/data/full_actdr5/ACTDR5_clusters/`; filtering
  under `$TSZ/spec_Y3_DSigma_lensing/{nilc-fid,nilc-cib_b1.6_T24.0}/{widemask,kszmask}/data/full_actdr5/`.
- Figure copies: the main checkout's `desi/figures/2026-11/11-21/` (git-ignored).
- Jobs (interactive, one node, account `desi`): 61762167 and 61762446 (simulation check, 2 min each; the second
  after the review fixes), 61762339 (cluster catalogue, filtering, model, comparison, 6 min), 61762974 (model and
  comparison with the added window variant, 4 min).
- Code: SimulationStacker `tsz` `1d82891`; this repo `tsz` `c398a0a`.
