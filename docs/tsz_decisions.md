# tSZ decisions log

Each decision is labelled **pilot default** (chosen to get going; the alternatives are untested and
are scheduled in `docs/tsz_decision_tests.md`) or **informed** (with the evidence). Newest entries
at the bottom of each section. Plan: `docs/tsz_plan.md` on branch `tsz`
(`/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz`).

## Decisions by the user (2026-11-09)

| # | Decision | Value | Label | Evidence / note |
|---|---|---|---|---|
| U1 | Driver | New script `make_tsz_stacks_yaml.py`; production driver untouched | informed | Revision of the kSZ paper in progress; reproducibility |
| U2 | Outlier rejection in tSZ stacks | Report both (none, and ThumbStack's cut) | informed | The cut can clip real clusters (`thumbstack.py:986-1010`); both are cheap offline |
| U3 | Pilot includes the single-frequency route | yes | informed | User request |
| D1 | Selection and mask | The kSZ objects (`no_src_with_cluster_mask`) and the kSZ mask, as they are now | **pilot default** | Untested against the 10-15' source/cluster masking of 2608.00164 and 2609.08939 |
| D2 | Route N deprojection set | As 2609.08939: beta = 1.6 at T = 10.7 and 24 K (CIB and CIB+dbeta), plus the fiducial map | **pilot default** | Follows the closest precedent; other beta untested |
| D3 | Radio | Skipped for now | **pilot default** | 2609.08939 finds a large effect; no catalogue located on Perlmutter |
| D4 | Freeze | Tags `pre-tsz-20261109` on `main` of ThumbStack_kSZ (55f1fc0), SimulationStacker (85ae8ed), DESIxHSC-Lensing (390b133) | informed | Done 2026-11-09, local tags, not pushed |
| D5 | Route S time | `daynight` | **pilot default** | Night beams only on CFS: see A1 |
| D6 | Route S data | ACT+Planck (`act-planck_dr6.02`) | **pilot default** | No passband for the coadd: see A2 |
| D7 | Route S sources | `map_srcfree` | **pilot default** | Subtraction threshold undocumented |
| D8 | Route S granularity | The three frequency coadds | **pilot default** | Per-array maps untested |
| D9 | Dust temperature grid | 10.7, 20, 24 K | informed (a grid, not a choice) | beta and T_d degenerate over 90-220 GHz |

All of D1-D3 and D5-D8 are config keys encoded in the output map tag; none is hardcoded.

## Working approximations made by the session (delegated run)

| # | Issue | Approximation | Alternatives | How to revert / test | Status |
|---|---|---|---|---|---|
| A1 | Beam of the daynight coadds: the beam files on CFS (`beams/main_beams/nominal/`) are nighttime only | Use the nighttime `coadd_{pa5_f090,pa5_f150,pa4_f220}_night_beam_tform_jitter_cmb.txt` beams for the daynight coadds (LAMBDA's map notes: the coadds are convolved to the PA5 beam at f090/f150 and the PA4 beam at f220; they do not distinguish daynight). In the pilot the beam enters only the point-source response and the interpretation of the inner bins, not the stacks | Daytime beam files (`beams/daytime_beams/beam_full_{array}_{freq}_day{deep,wide}_beam.txt`, per array and region); night-only coadds | Size of the error: compare day and night B_ell per array (to do in the pilot); decision test T-time | open |
| A2 | Passband of the ACT+Planck coadds: passbands exist per ACT array only | Band coefficients from the ACT array passbands (pa5 for f090 and f150, pa4 for f220), with the nominal (90/150/220 GHz) and NILC-nominal (93/148/225 GHz) delta functions as brackets. Level 0 does not use a_220; level 1 does | ACT-only coadds; per-array maps with their own passbands; adding the Planck HFI passbands with scale-dependent weights | The spread of the level 1 y between the three coefficient sets is reported in the pilot; decision tests T-data and T-granularity | open |

## Design choices by the session

| # | Choice | Label | Note |
|---|---|---|---|
| S1 | Worktrees `ThumbStack_kSZ-tsz` and `SimulationStacker-tsz`, branch `tsz` | informed | User instruction; follows the existing `-compweight`, `-fgas` siblings |
| S2 | Per-object filtering stored as `.npz` via a subclass of `ThumbStack` in the new driver (overrides only `saveFiltering`/`loadFiltering`) | informed | Text output would be ~5 GB per map for data + randoms; the per-object values still come from the unchanged `analyzeObject` and are tested equal to the text path |
| S3 | Pilot samples: `DESIY3_LRG_z1` and `DESIY3_BGS` (all z), the paper's two headline samples | **pilot default** | Assumed from the plan; the user did not answer the sample question explicitly |
| S4 | SED fits with scipy (profile likelihood on a beta grid), not emcee | informed | `rhliu_tSZ` has no emcee and environments are not to be changed without asking |
| S5 | Random-position null from a subsample of the existing kSZ random catalogues, N_random = N_data | **pilot default** | The full BGS randoms (14.1M) took 5 h as a kSZ job |

## Added during the build (2026-11-09)

| # | Choice | Label | Note |
|---|---|---|---|
| S6 | Outlier mode `per_map`: each map's profile is a ratio estimator over its own kept objects, and the joint covariance is the bootstrap of those estimators over objects kept by any map (not the intersection, as `NOTES/tsz/design.md` first said) | informed | Profile and covariance then refer to the same samples; confirmed by the code review. `union` mode is also available |
| S7 | Dust spectrum in CMB units: modified blackbody **divided** by dB/dT (equation 13 of arXiv:2609.08939) is the default (`dust_convention: eq13`) | informed | Intensity / (dB/dT) is a CMB temperature. The Appendix C reference script `~/projects/ThumbStack_new/scripts/ThumbStack_DustDeproject_zenodo.py` **multiplies** by dB/dT (`f_CIB`, lines 45-47); its behaviour is kept behind `dust_convention: zenodo_script` and `constants: zenodo_script`. The two change the band ratios by more than 10% (builder's test). The script was not edited. For the user: this may affect Figure 15 / Appendix C of arXiv:2502.08850 |
| S8 | Passband convention: `rj` (weight tau nu^-2 dB/dT) is the default; `intensity` (tau dB/dT) behind a key | **pilot default** | README: "response to a Rayleigh-Jeans source (the FTS measurement has not been divided by nu^2)". Effective f_tSZ for pa4_f220: +0.0138 (rj), +0.0776 (intensity), +0.0383 (nominal 220 GHz); values from `python tsz_sed.py`. Not cross-checked against published band centres. Decision test T3 reports the spread |
| S9 | Null errors: the jackknife of the data-minus-random difference is the reference; the bootstrap version (C_data + C_random) assumes independent catalogues | informed | Both catalogues share the map's large-scale noise (code review) |
| S10 | BGS random null uses the general BGS randoms (`spec_Y3_random/BGS_catalogues/`), not a CIGALE-specific set (none exists) | **pilot default** | Same pairing as the existing kSZ BGS nulls |
| S11 | Simulated tSZ through the v2 filter: divide SimulationStacker's `stackMap` output by f = (pixelSize / arcminPerPixel)^2 to get the dimensionless bin average | informed | Units test in `SimulationStacker-tsz` (`tests/test_tsz_dsigma_lensing_units.py`, `docs/tsz_units_test.md`); f = 1.0003-1.0074 for the production maps at 0.5'. `src/` not changed |

## After the pilot (2026-11-10)

Evidence: `docs/tsz_pilot_results.md` and `docs/tsz_decision_tests.md` on branch `tsz`.

| # | Decision | Label now | Evidence |
|---|---|---|---|
| U2 | Outlier rejection reported both ways | informed: it is a no-op | At most 3 (LRG bin 1) and 12 (BGS) objects removed per map; amplitude ratio 1.000 (T1) |
| D9 | Dust temperature grid | informed: y does not depend on it | Level 1 y moves by less than 1% across 10.7, 20, 24 K (T2) |
| S4/T4 | Joint covariance across bands | informed | Level 0 beta moves by +0.5 (LRG) and -0.9 (BGS) against the independent-band version, within its errors; y unchanged |
| T5 | Error estimate: patch jackknife, not object bootstrap | informed | Jackknife errors exceed bootstrap by up to 28% (y maps) and 40-66% (frequency maps) in the outer bins |
| S8 | Band coefficients: passband (`rj`) | still **pilot default** | Nominal against passband moves y by 10% (LRG) and 4% (BGS) (T3), so the choice matters; the convention is not cross-checked |
| A1 | Night beams for the daynight coadds | still open | T6: up to 3.8% (shape) or 12.6% (absolute response) at R0 >= 3', up to 31% inside; an upper bound if the coadds were reconvolved to the night beams |
| D1, D2, D3, D5, D6, D7, D8, S3, S5, S10 | Selection and mask; deprojection set; no radio cut; daynight; ACT+Planck; srcfree; frequency coadds; pilot samples; random subsample; BGS randoms | still **pilot default** | Not tested. The routes disagree (26-37% for LRG bin 1, a factor of several for BGS) and the fitted dust index is too steep to be dust, which makes D3, D5, D6 and D7 the first to test (T15, T8, T9, T7) |
| S12 | Random-position nulls filtered for all eight pilot maps, not only four | informed | The stack config needs a random stack per map; 8 extra filtering runs (job 61079144) |

## Phase 1 go-ahead (2026-11-10)

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U4 | Run decision tests T7, T8, T9 | yes | informed (user) | Filtering job 61084954 |
| U5 | Radio catalogue | NVSS, downloaded | **pilot default** (user: "may revisit") | VLASS is the alternative (2608.00164) |
| U6 | Phase 1 | go ahead | informed (user) | As `docs/tsz_plan.md` section 6 |
| S13 | Mode of the Phase 1 run | Continues under the delegated rules of the Phase 0 run | assumption of the session | The user gave the go-ahead without restating the mode |
| S14 | Pilot defaults in Phase 1 | Cheap alternatives are run alongside the defaults, not chosen between | informed | The defaults were given as the user's pilot defaults; the choice stays with the user |
| S15 | Radio match radii | 1.0, 2.1, 2.7 arcmin (as arXiv:2609.08939) and 6.34 arcmin (the filter's outer edge), all written as selections | **pilot default** | Offline, so every radius is available |
| S16 | Route N maps added in Phase 1 | beta = 1.2 and 1.8 at 10.7 K for `cib` and `cib-dbeta` (decision test T10's suggested set) | **pilot default** | The plan's "deprojection family"; other beta and the 24 K versions are one config line each |
| U7 | Session job cap | Does not apply to this session | informed (user, 2026-11-10) | Other job rules unchanged |
| S17 | Common-beam target and taper | Gaussian 1.6 arcmin with a cosine taper 8400-11400 (output beam 1.88 arcmin FWHM, all bands alike), and the f090-beam target with no sharpening | **pilot default** | A true 1.6 arcmin beam for f090 needs its beam beyond the measured range and 2-17 times the noise (builder's table); the taper is in every tag; alternative `taper: [10000, 13000]` |
| S18 | NVSS source | NRAO `FullNVSSCat.text` (1,773,488 sources); CDS/VizieR unreachable from the login node | informed | README in `$TSZ/external/nvss/`; the raw table has 37,184 more rows whose omission from the listing is not explained (fractions change by 0.0003-0.0008) |
| A1 (update) | Night beam for the daynight coadds | informed at f090, open at f150, matters at f220 inner bins | f090: the same 269 bright sources have daynight and night profiles agreeing to 0.4% in the core (common-beam validation, job 61088773, re-analysed by the builder). f220: T8 finds the night stack 4-6% brighter in the inner bins. f150: T8 consistent within errors (s = 1.008 +- 0.025 LRG) |
| S19 | Common-beam maps accepted for use | informed | Flux conserved to 0.3% (aperture photometry on the bright half of the validation sources); output beam matches the sidecar to 1-3% of the peak, limited by how well the input beam model fits radio sources; no positional shift |
| S20 | Phase 1 map set | 28 maps: 9 NILC; native trios default / night / ACT-only; common-beam trios for default and night (both targets). The `map` trio dropped | informed by T7 (equivalent), T8 and T9 (both matter, so both carried) | The choice among default, night and ACT-only stays with the user |
| S21 | Radio selection in Phase 1 | `radio-clean_nvss_r1.0`, always as data minus random under the same cut | informed by T15 | Larger radii remove mostly chance alignments and bias the stack |

## After Phase 1 (2026-11-10)

Evidence: `docs/tsz_phase1_results.md` on branch `tsz`; tables in `$TSZ/phase1/summary/`.

| # | Decision | Label now | Evidence |
|---|---|---|---|
| S22 | Measurement = data minus random (same selection on both) | informed | T15; and random-position stacks are not null at f220 (LRG bin 2 PTE down to 5e-8; negative in all five samples) |
| S23 | Common beam before any multi-frequency fit | informed | Fitted dust index for LRG bin 1 falls from 2.6-2.7 (native beams) to 1.8-1.9, with a good chi2 in all nine bins |
| D5 | Route S time (night / daynight) | still the user's pilot default (daynight); night carried alongside | Fitted y agrees within errors; night has the exact beam at every band |
| D6 | Route S data (ACT+Planck / ACT only) | still the user's pilot default; ACT-only carried alongside | ACT-only y lower for LRG bins 1-2 in the outer bins; f220 errors 2.3-2.9 times larger |
| D2 | Route N deprojection set | still **pilot default**; nine maps carried | The family spread is 5-16 times the fiducial error per bin (LRG bin 1): no y map can be singled out |
| D3 | Radio | NVSS 1 arcmin cut, random-corrected, carried as a selection | Changes the three inner bins only |
| D1 | Selection and mask | still **pilot default** | Not tested (T13, T14) |

## tSZ on the HSC lensing galaxies (2026-11-16)

Evidence: `docs/tsz_hsc_lens_results.md`.

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U8 | Task | A tSZ stack on exactly the galaxies of the HSC lensing measurement, for this session; DES lensing as an alternative later | informed (user) | The kSZ was not stacked on this set because of its S/N there |
| U9 | Weighting | Unweighted (option a); the lensing's lens weights (w_sys × Σ w_ls per radial bin) "maybe later" | informed (user) | Matches lensing v2.1 (no completeness weights) |
| U10 | "Used in the lensing" | At least one source pair in any radial bin of any HSC source bin the lensing combines (`sum 1` > 0 in its precompute tables) | informed (user) | With ThumbStack's point-source cut, exact against `SM_NLP` in all five samples |
| U11 | Samples and randoms | The five fiducial samples; existing randoms for now. For BGS, whose existing randoms are not rows of the lensing's random file: new randoms drawn from the lensing's own BGS random set with pairs | informed (user) | Alternatives offered: a nearest-neighbour proxy, exact pair counts with dsigma, LRG only |
| S23 | Position matching | KD-tree on the catalogue, tables streamed; every catalogue row matched once per table within 0.01″; a count mismatch stops the run | informed | Largest separation 4e-10″ |
| S24 | Number of new BGS randoms | 144,163, as many as the BGS data stacked (`SM_NLP`), seed 1, tag `random-lenshsc-s1` | session's choice, following S5 (N_random = N_data) | More randoms are cheap (about 1 min of filtering per map) |
| S25 | Jackknife | 100 k-means patches fitted on the subsample (inside HSC) | informed | Its errors scale as √N with the full sample's and agree with the bootstrap as in Phase 1 |
| S26 | Comparison statistics | Template S/N (the full sample's profile fitted to the subsample) next to Phase 1's √χ²; the amplitude against the full sample with the two stacks treated as independent | informed | √χ² is biased high at low S/N (5.1σ against 4.2σ for LRG bin 1); the independence makes the error conservative |

## tSZ and kSZ on the DES lensing galaxies (2026-11-17)

Evidence: `docs/tsz_des_lens_results.md`; DESIxHSC-Lensing branch `des-lensing`, `docs/des_pairs.md`.

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U12 | DES catalogues | Copy the DES Y3 working set (prepared metacal catalogue, 2pt n(z), SOMPZ v0.40) from the DESI-Lensing group folder to `/global/cfs/cdirs/m4031/rhliu/des_lensing_catalogues/desy3/`, read-only, SHA-256 checked | informed (user) | Nothing in the group folder is touched |
| U13 | DES source bins | The conservative cut of Heydenreich et al. (2025, Table 2): DES bin 4 behind LRG bin 1, bins 3–4 behind BGS | informed (user) | Pair tables for all four bins, so another choice is a config change; the selected set moves by at most 0.25% |
| U14 | Where and how much lensing | A new worktree and branch `des-lensing` in DESIxHSC-Lensing; pair tables only, no ΔΣ | informed (user) | |
| U15 | kSZ on the lensing-galaxy sets | Yes, on DES (and on HSC, cheap) | informed (user) | |
| U16 | DES ∪ HSC | Later | informed (user) | |
| U17 | `tombin` of the DES catalogue | Used as it is for the pair tables; to be settled before any DES ΔΣ | informed (user, on the session's recommendation) | Header: built on SOMPZ v0.50; whether it is the McCullough et al. (2024) assignment is open |
| S27 | DES randoms for BGS | New randoms drawn from the lensing's BGS random set with DES bin 3–4 pairs, as many as the BGS data stacked (281,899), seed 1, `random-lensdes-s1` | session, as for HSC (U11, S24) | |
| S28 | kSZ on a selection | The production driver unchanged, `ThumbStack.catalogMask` wrapped by an import hook (`make_ksz_selection_stacks.py`); the selection applied before the outlier cut (as a stack of the subset alone); unweighted estimator, 10,000 bootstraps, 200 velocity shuffles | session | A first version was undone by the driver's reload (job 61503858, no selection applied, outputs trashed). The outlier cut removes nothing in the four sets, so its order makes no difference (`ksz_lens_selection_snr.csv`) |
| S30 | Template-noise bias of the template S/N | Reported as computed (comparable with the HSC numbers of 2026-11-16), with the corrected kSZ values next to them; the tSZ ones not corrected | session | Corrected kSZ expectations 4–8% lower (`checks/ksz_lens_selection_snr.py`) |
| S29 | Comparison statistic for the kSZ | The template S/N with the bootstrap covariance, and √χ² over all nine bins (which reproduces the quoted 10.04σ / 8.04σ) | informed | The kSZ has no jackknife in the production pipeline |

## Routes at one beam, more randoms, first tSZ/kSZ ratio (2026-11-19, delegated)

Evidence: `docs/tsz_ratio_results.md`.

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U18 | Tasks | "Next" items 1 and 2 and a first tSZ/kSZ ratio in stellar-mass thirds; delegated; one interactive node plus debug and regular; Opus subagents write the code | informed (user) | Phase 2 (simulations) to be scoped next |
| U19 | kSZ to τ constants | From DESIxHSC-Lensing `src/utils.py`: v_los = 300 km/s, T_CMB = 2.7255 K; r_V = 0.65 (LRG), 0.64 (BGS) | informed (user) | T_eff is linear in r_V v_los; one v_los for all redshifts |
| S31 | y maps reconvolved | `nilc-fid` and `nilc-cib_b1.6_T24.0`, to the tapered 1.6′ Gaussian and to the f090 night beam; input beam a 1.6′ Gaussian, exp(−ℓ²σ²/2) | session, as approved in the plan | Pixel window of the NILC maps not stated by its README: Phase 1's assumption kept |
| S32 | More randoms | `random-s2`: 4 × N_data, seed 2, disjoint from `random-s1`; nine maps; the measurement uses the union | session, as approved in the plan | No new BGS randoms inside HSC or DES; no pre-veto randoms |
| S33 | Ratio estimator | Profile likelihood of θ = y/τ over R0 ≥ 2.875′, two broad ranges and all nine bins; Δχ² = 1 intervals; y maps `nilc-fid` and `nilc-cib_b1.6_T24.0`; probes independent | session, as approved in the plan | Joint bootstrap, LRG bin 1: correlation at most 0.015 |
| S34 | Mean velocity removed in a sub-sample kSZ stack | Both carried: the sub-sample's own mean (production mass-bin convention) as the primary row, the whole catalogue's mean (selection driver) next to it | **open: the user's choice** | Matters for BGS thirds (up to 0.78σ in a bin) and for the DES and HSC kSZ stacks of 2026-11-17 (up to 1.9σ in a bin), which were not redone |
| S35 | BGS random filtering after the out-of-memory failure | Refiltered once with 230 GB per step instead of 88 GB (job 61617454); nothing else changed | session (delegated rule: one minimal fix) | Peak 155 GB per step at 8.9 M positions |

## tSZ/kSZ ratio against simulations (2026-11-20/21, delegated)

Evidence: `docs/tsz_sims_results.md`.

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U20 | Phase 2 scope | The data ratio against simulations measured the same way; delegated; one interactive node; Opus subagents write the code | informed (user) | |
| U21 | Stellar-mass thirds in the simulations | A plain ranking and one with 0.2 dex scatter | informed (user) | The session ran the scatter two ways (S37) |
| U22 | SIMBA | Left out | informed (user) | Its electron abundance biases temperatures about 14% high |
| U23 | TNG300-1 at z ≈ 0.75 and 1.0 | Added next to FLAMINGO for LRG bins 2–4 | informed (user) | Snapshots 57 and 50 at their header redshifts 0.757 and 0.997 |
| S36 | Simulations, redshifts, selection | As the kSZ paper's v2-filter configs: `yz`, 0.5′ pixels, 1.6′ beam, 0.25′ stamps, abundance 5e-4 (LRG) and 1e-3 (BGS), parent-mass cap 5e14 M☉/h; LRG bins 3 and 4 share the z = 1.0 target | informed | τ maps and production curves reproduced exactly |
| S37 | Scatter variants | Three: none; 0.2 dex in the thirds only; 0.2 dex before the abundance matching | session | Both ways of applying the user's scatter; stacking only |
| S38 | τ maps | Rebuilt with the y maps into `$TSZ/sims/products/`, not taken from the paper's cache (whose beam is not recorded) | session | They turned out identical to the cached maps |
| S39 | Simulation ratio | The data's estimator with the data covariances as weights; halo bootstrap; profile amplitudes A_y, A_τ next to the ratio | session, as approved in the plan | |

## Lensing-calibrated simulation samples and a simulated kSZ estimator (2026-11-21, delegated)

Evidence: `docs/tsz_sims_calibrated_results.md`.

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U24 | Calibration target | A new v2-filter fit of the selection density against lensing v2.1 for all five samples; the existing v1-filter diagnostic as a cross-check | informed (user) | |
| U25 | Thirds | The lensing match of the thirds reported, not tuned | informed (user) | Lensing mass bins exist for LRG bin 1 and BGS only |
| S40 | Fit range and verdict | Six bins R0 ≥ 2.875′ (all nine reported); "not calibrated" at a grid edge or PTE < 0.01, never forced | session | LRG bin 4 and BGS TNG300-1 are not calibrated |
| S41 | Radius convention of the lensing fit | Both carried: angular annuli at the placed redshift (primary, `lensfit`) and the data's comoving annuli (`lensfit_comoving`) | **open: the user's choice**, both run | Final ratios differ by at most 0.03 (full samples) |
| S42 | Simulation covariance in the lensing fit | Added to the lensing covariance (satellites treated as independent: a lower bound) | informed (code review) | Matters for Illustris-1 |
| S43 | Sample cap | Calibrated samples above 600,000 haloes are a seeded random subsample | session | As the existing diagnostic at 400,000 |
| S44 | Simulation τ in the comparison | Three carried: direct, kSZ-estimated with each halo's own true velocity, and that at the data's 300 km/s | session, as approved in the plan | The halo's own velocity includes satellites' orbital motion: the host-velocity and smoothed-velocity versions are not done |
| S45 | h of the lensing against the simulations | Recorded, not corrected | session | 0.1% (TNG300-1), 0.65% (FLAMINGO), 4% (Illustris-1) in ΔΣ |

## Independent checks of the y amplitude (2026-11-21, delegated)

Evidence: `docs/tsz_amplitude_checks.md`.

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U26 | Cluster catalogue for the pipeline known answer | ACT DR5 clusters, S/N > 7 | informed (user) | SZ-selected on ACT data: another pipeline on overlapping data |
| U27 | Pressure profile | Arnaud et al. (2010), as the catalogue itself uses | informed (user) | Taken from the paper and the cluster finder's code; printed numbers reproduced |
| U28 | Photometric CAP cross-check ("Next" item 8) | Included | informed (user) | Stopped: the published profile numbers cannot be identified (S48) |
| S46 | Cluster model variants | Primary: the profile at `M500cUncorr`, 5 × R500 truncation, stamp-interpolation window, relativistic factor; carried: the catalogue's own relation, `M500c`, the windows, no relativistic factor | session | The profile at a cluster's own mass equals the catalogue relation only at 3e14 M☉ |
| S47 | Isolation in the simulation check | Both carried: no comparable halo within 10 R500c in projection through the box (as specified), and within ±10 R500c along the line of sight | session | The strict rule leaves 12–111 haloes per bin below 10^13.75 M☉ |
| S48 | Published CAP numbers | Not chosen: the Zenodo figure files have identical columns and the file the pilot used has unknown origin | **open: the user's** | The pilot's 0.75–0.85 is withdrawn as evidence |
| S49 | LRG bin 2 temperature | Not to be quoted: estimator dependent | informed | Plain sums 1.2–1.4, likelihood 0.36–0.42 |

## kSZ estimator with realistic velocities; Planck dust anchoring (2026-11-21/22, delegated)

Evidence: `docs/tsz_ksz_velocity_results.md`, `docs/tsz_planck_dust_results.md`.

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U29 | Planck y map | Left out (on tape only); the six-band fit at a common beam instead | informed (user) | |
| U30 | Apertures for the Planck dust test | Compensated apertures of 5–15′ at a 5′ common beam | informed (user) | Six radii and 200 jackknife patches: the session's choice |
| U31 | Reconstruction settings | Looked up read-only, reported with sources; variants where sources disagree or are silent | informed (user) | The subagents may write only in the user's worktrees and scratch |
| S50 | DESI reconstruction settings used | pyrecon iterative FFT, 3 iterations, RecSym, 15 Mpc/h, 4 Mpc/h cells; LRG b = 2.0, f = 0.834; BGS b = 1.5, f = 0.69 (DR2) | informed (DESI BAO papers) | The catalogue headers carry none; BGS f = 0.682 (DR1), b = 1.2 and 2.0, and the LRG+ELG settings run as sensitivity cases: no effect on the data-like τ |
| S51 | Reconstruction tracers | Abundance-matched by stellar mass without the parent-mass cap, at the paper density and at the calibrated density | session (code review) | Same data-like τ to 0.01 |
| S52 | Smoothed true velocity field | The galaxy's own contribution excluded | session (code review) | |
| S53 | Mesh sizes | Rounded to even cell counts | fix after the failed probe (job 61770110) | The library's real transforms drop a cell on odd axes |

| S54 | Planck maps | PR3 HFI full-mission 353, 545, 857 GHz, rotated to equatorial in harmonic space (ℓ ≤ 6143) onto the ACT geometry; 545/857 GHz converted with the published MJy/sr per K_CMB; input beams 4.94′, 4.83′, 4.64′ | session | Rotation direction, patches and sources validated against ACT f220 per map; beam alternatives change the CAP response by −2% to +5% at 5′ only |
| S55 | Six-band model | tSZ + one modified blackbody, y and dust free per aperture, β and observer-frame T_d global; data minus `random-s1`; reference variant `six` | session | Calibration, bandpass, passband-reading, no-857 and 7–15′ variants in `fit_summary` |
| S56 | Primary CMB in the six-band fit | **Open: the user's.** Both carried: through the covariance only (`six`) and with a free blackbody amplitude per aperture (`six_cmb`) | not chosen | The summed y differs by factors 0.46–1.13, within about 1σ marginalised; `six_cmb` has a second minimum and reaches the T_d bound for LRG bin 2 and BGS |
| S57 | Simulations at 5′ | Same stamp, memberships and weights as ThumbStack's `diskring`; 5.0′ Gaussian without the ℓ = 8400–11400 taper; snapshots and samples of the 2026-11-21 stacks | session | The taper's beam is 1e-6 at ℓ = 8400 |
| S58 | Numbers to quote at 5′ | Plain sums over the apertures and the R = 15′ ratio; the covariance-weighted amplitudes are not quoted | informed | The data profile is steeper in R than the simulated one |
| S59 | CSV writer | `write_table` quotes fields with commas, quotes or line breaks | fix | `ksz_ratio/sims_lensfit/..._lensfit.csv` and `ksz_ratio/sims_vel/..._lensfit.csv` (another writer) still misparse; not rewritten |

## The mass-tail test (2026-11-22/23, delegated)

Evidence: `docs/tsz_mass_tail_results.md`.

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U32 | Mass-tail test | Thirds, signal shares, lensing-recalibrated sample variants, cluster removal on both sides; delegated, one interactive node | informed (user) | The lensing in stellar-mass thirds found in `hsc/products/spec_Y3_v2.1_dropneg/mass_bins/` |
| U33 | HOD-based sample | Wanted as a further family; parameters to be approved first | **open: the user's** | Proposed: Yuan et al. 2024 (arXiv:2306.06314), as published and with one mass offset fitted to the lensing; no HOD for BGS; not run |
| S60 | Sample variants | Scatter 0.2 and 0.4 dex; centrals only; satellites × 2; FoF caps 2e14 and 1e14 M☉/h; M500c caps 2e14 and 1e14 M☉/h on top of the FoF 5e14 cap | session | Satellite = not the central of its FoF group; weights enter the lensing fit and the stacks alike |
| S61 | "Lensing-consistent" | Calibrated, Δχ² ≤ 1 against the best fit of every family the variant is in, and a simulated τ sum within the data's 1σ | session | For LRG bins 2–4 no variant passes on τ: ranges there use the lensing criteria alone |
| S62 | Cluster removal on the data | ACT DR5 v1.1, all 4,195 clusters and fixed-S/N > 5; 5′ and 10′; any redshift and within ±0.1 of the sample's range; both mean-velocity conventions (S34 stays open) | session | kSZ driver runs for two of the eight cuts only; the offline estimator covers all and equals the driver to 1e-10 |
| S63 | Cluster-removal thresholds in the simulations | True M500c above 2.3, 3.4, 5.4 × 10^14 M☉ | informed (DR5 masses) | 5th percentile and median of the DR5 M500cCal, and the 90% completeness mass of the S/N > 5 set |
| S64 | The data's cluster mask in the simulations | Holes at the most massive centrals, at the comoving density of masked DR5 clusters in the sample's redshift range (half and twice carried); galaxies within 12.3′ dropped before the lensing fit | session, found during the test | Carried next to the unmasked variants; lowers the simulated y by 3–12%. Applies to every earlier data-against-simulation comparison, including the kSZ paper's |
| S65 | Numbers to quote | Sums over R0 ≥ 2.875′ on the fiducial y map at 1.6′, FLAMINGO; TNG300-1 not used for the mask (0–4 holes) | session | |

## Follow-up after the advisor's comments: central-hole filter, mass-differential test, further checks (2026-11-23, delegated)

Context: the advisor's points that a negative CIB/dust residual is degenerate with a tSZ deficit and that smoothing
to the Planck beam spreads the central CIB into every aperture; every dust route so far assumes one modified
blackbody. Plans approved by the user on 2026-11-23; evidence will go in `docs/tsz_hole_filter_results.md`,
`docs/tsz_mass_differential_results.md` and `docs/tsz_followup_checks.md`.

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U34 | Central-hole filter | A separate filter, not a linear combination of v2-filter bins: ΔΣ_h(R) = Σ̄(r_h < r < R) − Σ(R), averaged over each lensing bin (the analogue of `ringring2`, fork `~/projects/ThumbStack_new/src/thumbstack.py:415-432`) | informed (user) | "One option"; compensated at every R, zero weight inside r_h, equal to the v2 filter (`DSigma_lensing`) at r_h = 0 |
| U35 | Hole radius | At a bin edge: edge 2 (1.96′) primary, edge 3 (2.59′) as the strict check, both filtered | informed (user, on the session's forecast) | Toy forecast (Gaussian beams): point-source response left 2–3% / 6–8% / 9–12% (1.96′; beams 1.6′, 1.88′, 2.07′) and under 2.5% (2.59′); extended signal kept 30–76% and 8–62% |
| U36 | Name | `DSigma_lensing_hole`, written "the central-hole v2 filter (`DSigma_lensing_hole`)"; folders `spec_Y3_DSigma_lensing_hole{r_h}/` | informed (user) | |
| U37 | Code location | A proper `filterType` in `thumbstack.py` of the `tsz` worktrees; the zero-diff rule is lifted for this | informed (user) | Existing filters must stay bit-identical (tested) |
| U38 | Lensing with the hole filter | Not now (option L0): the lensing stays as it is and calibrates the mock samples; y and τ get the hole filter on both sides | informed (user) | The exact lensing version needs fine radial bins (the kernel on ΔΣ is not flat inside the nine bins) |
| U39 | Scope of the hole analysis | LRG bins 1–4 and BGS; `nilc-fid`, `nilc-cib_b1.6_T24.0`, the night tapered f090/f150/f220 trio, the hILC map for the kSZ; data, `random-s1`, `random-s2` for the tSZ; data positions with velocity shuffles for the kSZ | informed (user) | LRG bin 1 first as a pilot |
| U40 | Mass bins of the mass-differential test | Six bins at percentiles 0–20–40–60–80–90–100 of stellar mass; the thirds kept as a cross-check | informed (user) | |
| U41 | Lensing in the new mass bins | New runs in the DESIxHSC-Lensing main checkout, new output folder, nothing overwritten | informed (user) | |
| U42 | Dust / star-formation split | DR2 FastSpecFit (`loa` v2.0), copied to scratch before use; W3 and Dn4000; LRG only (BGS has no TARGETID) | informed (user) | The CFS catalogue is never opened for writing |
| U43 | HOD sample (resolves U33) | Yuan et al. 2024 (arXiv:2306.06314) approved; enters the mass-differential test as one more sample variant | informed (user) | As proposed under U33: as published, and with one mass offset fitted to the lensing |
| U44 | Mode | Delegated; commits do not wait for the user; one interactive node; Opus subagents write and test the code | informed (user) | |
| U45 | Further checks | Wide apertures at ACT resolution with a central hole (ring-ring CAP); Planck used only for the dust spectrum (cheap version); the dust split; the NVSS cut inside the hole stacks (a deeper radio catalogue deferred); the BGS figure and velocity zeroing; the summary revised in two passes | informed (user, as recommended) | |
| S66 | The user's quick α = 0.31–0.39 for LRG bin 3 | Not reproduced: 0.28–0.35 over four simulations and both y maps (`lensfit_LRG_z3`); origin of 0.39 unknown to the user. Dropped | informed | The other quick numbers reproduce (`$TSZ/mass_differential/quick/`) |
| S67 | New filter types in `thumbstack.py` on `tsz` | U37 is taken to cover the ring-ring CAP of U45 as well (additive branches only) | assumption of the session | Revert: the branch is additive |
| S68 | Hole-radius gate after the pilot | A reported checkpoint, not a stop: both radii are filtered (U35) | session | |
| S69 | HOD parameter sets (U43) | Primary: the paper's baseline fits to ξ(r_p, r_π) for z < 0.8 (Table 3) and Table 4 for z > 0.8, MNRAS values; carried as named variants: the w_p fits for z < 0.8 (`hod_wp`) and the arXiv-v2 σ where it differs (`hod_sigma_arxiv`); f_ic applied as 1 (it only changes the density); host mass M200c | session; alternatives run | The arXiv and MNRAS σ differ by about √2 in the w_p-fitted columns and Table 4, unexplained in the paper; the paper's CompaSO masses are not available, so "as published" is approximate and `hod_fit` (one mass offset fitted to the lensing) absorbs it. arXiv:2606.28559 is not an LRG HOD paper (ELG and QSO mocks) |
| S70 | Host-mass cap of the HOD samples | Primary HOD variants carry the FoF 5e14 M☉/h cap of every other variant (S36); `hod_nocap` and `hod_fit_nocap` are the uncapped twins | session; both run | The published HOD has no cap; the data carry the cluster mask |
| S71 | Which subhaloes host an HOD satellite | Primary: per host, k ~ Poisson(⟨N_sat⟩) capped at the number of luminous satellites, the k highest in stellar mass; `hod_uniformsat` keeps the uniform draw among all satellite subhaloes (59% dark in a test case), full-sample rows only | session; both run | The paper places satellites on halo particles; with the uniform draw the stellar-mass bins of the HOD variants are meaningless. Full-sample y differs little between dark and luminous satellites |
| S72 | Objects stacked per filter in the offline kSZ | Each filter keeps the objects of its own outlier cut (as production; the v2 filter then equals production); the common-object version (`common_mask`) carried | session; both run | |
| S73 | Dust-split proxies and matching (U42) | Dn4000 (measured and model) primary, quartiles and halves; W3/W1 as halves only: its quartile extremes select shallow-WISE, low-latitude sky; groups matched in 40 stellar-mass cells × 5 redshift slices (`-m40`), the 10-cell set kept | informed (code review) | Residual mean-mass difference between Dn4000 groups ≤ 0.014 dex; FastSpecFit and catalogue redshifts differ by > 1e-3 for 286–1,136 objects per bin (excluded, unexplained) |
| S74 | Filtering code version of the LRG bin 1 pilot | Outputs of job 61895554 come from the reviewed pre-fix working tree (the review's three Warnings do not touch the filtering arithmetic); later stages use the committed code | session | The smoke test (61895488) showed the v2-filter block identical to production |
| S75 | Lensing v2.1 in the six mass bins and the dust groups (U41, U42) | The "rows" variant: each group is a set of rows of the existing unbinned lensing tables, on the parent sample's radial grid (`MP_BINS = parent`), with jackknife fields shared by the groups of one sample and a joint covariance across groups (DESIxHSC-Lensing `e9db4cc`, `7a9afdf`; products `spec_Y3_v2.1_masspct_rows/`, `spec_Y3_v2.1_dustsplit_rows/`). The exact variant (fresh tables per group, configs `masscut_pct/`) is not run | session; the exact variant needs the user's decision for BGS | BGS fresh needs about 410 GB of new tables on scratch. Validation (job 61906383): one bin over all masses reproduces the live lensing v2.1 products exactly (17 columns, LRG 1–4 and BGS); the rows version of the lowest LRG 1 third agrees with the existing `dropneg` product at χ² 0.56 for 9 bins (ΔΣ ratios 0.87–1.08 per bin). The parent grid's radii, set at the parent's mean redshift, are off from each mass bin's own by 0.4–1.0% for LRG 1 but by 5–24% for BGS (mean redshift 0.225 to 0.354 across its bins against 0.262; DESIxHSC-Lensing `scratch/masspct/results_dry_run.txt`, column `rp shift`): the BGS six-bin lensing is provisional |
| S76 | Lensing thirds used in the mass-differential fit | `spec_Y3_v2.1_dropneg` (LOGMSTAR > 0 only, the population of the tSZ/kSZ thirds) where it exists (LRG 1), otherwise `spec_Y3_v2.1` (`all_mass`; its lowest third includes LOGMSTAR ≤ 0 objects), labelled per row (`lensing_version`) | session; both carried where both exist | |
| S77 | Covariances of the mass-differential fit | Data: joint jackknife across the mass bins (shared patches), with the Hartlap factor on every inverse; simulations: the shared halo bootstrap; effective variance C_eff = C_data + J C_sim Jᵀ. A full radial-by-mass lensing covariance (54 points on 100 fields, Hartlap 0.44) is not inverted | session | Details and factors in `docs/tsz_mass_differential_results.md` section 1.2 |
| S78 | Joint β-gradient fits of the Planck-only dust check | Blanked in the summary table (flag `joint_unreliable`): they invert a 27 × 27 jackknife correlation with condition number about 2e7 on 100 patches. The one-β, inner-alone and outer-alone rows stand | informed (code review, Critical) | Raw values kept in `beta_gradient_summary_raw.csv`, not to be quoted |
| S79 | Reading of the dust split | The proxy halves differ in halo mass (lensing: Dn4000 old − young +26% ± 8%, LRG 1), so the split is not a clean dust test; the mass-expected difference uses the slope p = d ln y / d ln ΔΣ fitted on the thirds. The earlier "implied dust bias of 50–90%" from the Dn4000 slope is withdrawn. The LRG 2 W3/W1 residual (−0.51 ± 0.16) rests on an outer-six lensing difference that disagrees with the all-nine one and is not to be quoted | session, provisional | `docs/tsz_followup_checks.md` section 3 |
| S80 | kSZ mean-velocity zeroing | Reported only: no production catalogue or stack is changed; the convention (S34) and any rezeroing of the BGS production catalogues stay the user's decision | session | Schemes and results in `docs/tsz_followup_checks.md` section 4 |
| S81 | Fit guard of the tSZ/kSZ figures | A temperature fit is drawn only if θ > 0 and its Δχ² = 1 interval is closed (`fit_usable`, `8e24e3b`); figures-only mode, new file names (`_fitguard3`), no table rewritten. The guard does not test goodness of fit | session | `_fitguard` and `_fitguard2` figures are superseded |
| S82 | The central-hole CAP (`diskring_hole`; U45, S67) | Weight 1 on r_h < r ≤ R minus the ring R < r ≤ √(2R² − r_h²) rescaled to the annulus's pixel count (the fork's `ringring2`); hole radii only at lensing bin edges of the 1–6′, nine-radius grid (1.96′ and 2.59′ used, as for the central-hole v2 filter); `filtArea` is the annulus area (the fork keeps the disk area); in a pass with the CAP (`diskring`) the hole files carry the CAP's `filtMask` (masked pixels within √2 R), so the three filters keep the same objects. Apertures 5–15′, six radii, native-resolution maps (y maps at 1.6′, the tapered night trio at 1.88′, the hILC map for the kSZ) | session | `06e64fb`; existing filter types bit-identical to `a28c917` (tested). The continuous Gaussian answer is 3.5–5.3% above the pixelised response at these hole radii on a 0.5′ map: not a forward model |
| S83 | The central-hole CAP in the simulations | Applied on ThumbStack's stamp (`scripts/tsz/cap_filter.py`, as the existing 5′ CAP stacks), not through `stack_on_array`; weights equal the data function's exactly; samples, weights and bootstrap draws read from the hole run's selection files; SimulationStacker's `CAP_ringring` (ring to √2 R, hole fixed at 1′) is a different filter and is left as it is | session | SimulationStacker `34e8d8f`; outputs `$TSZ/sims/wide_hole/` |
| S84 | kSZ at the wide apertures | Each filter keeps the objects of its own outlier cut (`common_mask: false`, as S72); 200 jackknife patches; the standard filter is the new native-resolution `diskring` file, so the production-reproduction guard does not apply | session; `common_mask: true` is the one-key alternative | |
| S85 | Corrections to earlier statements of this session | (a) "The offset is flat in radius beyond 2.9′": with the joint covariance the LRG 1 offset on `nilc-fid` falls as 1/R0² (a constant is rejected, Δχ² 28.2) and is flat only under the 1.96′ hole. (b) The point-source leak past the 1.96′ hole at a 1.6′ beam is 0.040 at R0 = 2.875′ through the stamp (0.028 for the beam alone), not "about 2.2%". (c) The "inner" data-over-simulation ratio (0.23 for LRG 1) is the part of the outer-bin sum removed by the hole, not a ratio in the inner bins. (d) "Variants the lensing excludes reach ≥ 1 under the hole" holds for LRG 1 only | session | Sources in `docs/tsz_mass_differential_results.md` section 5 and `docs/tsz_hole_filter_results.md` sections 2.5, 6 |
| S86 | The offset model of the mass-differential test | Kept as specified by the user (data_k = α sim_k − c) and reported with its goodness of fit: with six bins it is rejected for LRG 1 (χ² 23.9 for 4 degrees of freedom with `lensfit`); the per-bin ratios are reported next to it | informed (the user's model, not replaced) | The step near the 60th percentile is a description, not a fitted model |
| S87 | Cluster mask of the simulated samples at the wide apertures | New `widemask_*` variants: the members of each `mask_*` variant minus every galaxy within 6.0′ + √2 × 15′ = 27.2′ of the same masked clusters, in all apertures, as the data's rule (an object is kept only if no masked pixel lies within the largest aperture's outer radius, 21.2′); the density fitted to the lensing is not refitted after the extra drop (of the galaxies of each masked sample: 4.3–6.6% in FLAMINGO for LRG 1–3 and BGS, 1.6–1.7% for LRG 4; 0–2.3% in TNG300-1, whose boxes hold 0–4 masked clusters; simulated lensing sum changed by 0.979–1.002). The existing `mask_*` variants (12.34′, sized for the 1–6′ filter, S64) are not usable at 5–15′: the remaining galaxies' compensating rings contain masked clusters and the simulated CAP is suppressed or negative. The unmasked variants are shown next to the `widemask_*` ones. The data's point-source holes are not modelled in any variant | session, found during the test; unmasked and wide-mask both carried | SimulationStacker `wide_hole_restack.py --widemask`, `--variant-set widemask`; `$TSZ/sims/wide_hole/{widemask,summary_widemask}/`, comparison in `$TSZ/wide_hole/compare_widemask/` (config `wide_hole_compare_widemask.yaml`). Applies also to the earlier 5′-beam comparison of `docs/tsz_planck_dust_results.md`, which used unmasked samples |
| S88 | Stages of the wide-aperture filtering | One-round stages `a1`, `a2`, then the two-round `b` and `c`, after the smoke test (job 61912571) measured 0.9–1.0 ms per object at 64 processes and stage `a1` confirmed the rate with four steps at once (41 min 54 s) | session | |

## Wrapping the measurement into a paper: mock spread, pre-draft checks (2026-12-14, delegated)

Context: the user returned to the project on 2026-12-14 after two weeks. A literature search of the same day (DESI HOD and
SHAM papers; a subagent's report, mostly through a summarising fetch, not checked against the papers by the session) found
overall LRG satellite fractions of 0.09–0.16 with a spread between models of ±0.03–0.05, no public DR1 or DR2 LRG HOD
posterior, no BGS satellite fraction with an error from DESI data near the sample's cut, and no direct measurement of the
fraction of DESI LRGs in hosts above 10¹⁴ M☉.

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U46 | Mock-sample uncertainty in the paper | The spread over the lensing-consistent mock samples is quoted as the systematic. No prior from published HODs (the Yuan et al. 2024 chains included) and no posterior from the reweighting machinery (`tsz_mock_reweight.py`, stage 2 not run) | informed (user) | "I'd rather not quote HOD priors from papers I don't understand well especially if they're not exactly what I'm looking for." The cluster-membership fraction (external catalogue) was neither approved nor rejected |
| U47 | Pre-draft checks, in this order | (1) the temperature under the hole with a joint y–τ jackknife; (2) a reproduction pass: a clean-room recomputation of the LRG 1 headline numbers by a fresh agent, and an audit of the summary's numbers against their tables; (3) the radio-clean restack with no NVSS source within 2.1′ (the aperture of Moore et al. 2026), the cut applied to data and random positions alike; (4) a reviewed foreground bound inside the hole over the model families of `docs/tsz_handoff.md` task 2 (main checkout) | informed (user, on the session's plan) | No radio-clean sample in the simulations (no radio model). The 1.88′ against 1.6′ beam difference of the bands stays a stated caveat of (4) |
| U48 | Mode | Delegated; commits per completed unit after a code-reviewer pass, without waiting for the user; subagents write and test, the orchestrating session checks their output; at most one interactive node | informed (user) | |

## Reframing the paper around the measurement outside the hole (2026-12-17, delegated for the outline rewrite)

The outline of 2026-12-15 (`da604c7` on `main`) led with the signal from inside the central hole and read it as gas
colder than simulated. The user did not decide that framing and does not trust the claim: the centre is masked because
the y maps are contaminated there. The session log of 2026-12-14/15 shows how it arose (the foreground bound of U47 (4)
was taken as settling the centre; "report all the bins" was turned into a claim for all four LRG bins; no review of the
document).

| # | Decision | Value | Label | Note |
|---|---|---|---|---|
| U49 | What the central hole is for, and what the paper claims | The hole is there because the y maps are not trustworthy within about 2′ (dust and radio emission of the galaxies, not removed by deprojecting a blackbody fitted elsewhere). The measurement outside the hole is the result. No claim about the pressure or temperature of the gas inside; the inner part is shown only as evidence of the contamination, with the inner τ as a stand-alone gas-mass statement and no temperature formed from it | informed (user) | "A more modest and true paper is better than a less modest and false paper." The foreground bound on the inner y goes to an appendix as supporting material |
| U50 | y map of the headline | The fiducial NILC map; the CIB-deprojected map given beside it in every table | informed (user) | The deprojected result depends on the deprojection parameters (the user's earlier paper, arXiv:2502.08850) |
| U51 | Lead samples | LRG 1 and BGS (the highest kSZ signal-to-noise in the kSZ + lensing work); all five samples reported | informed (user) | Under U49 the BGS centre is no obstacle: it is the clearest case of the contamination |
| U52 | kSZ conventions | The companion paper's (submitted), unchanged: the catalogue's mean velocity removed, the production BGS velocity zeroing. Their effects (about 2% on τ for LRG 1 and LRG 3; 10.2% ± 2.8% on the BGS kSZ) are quoted as systematics | informed (user) | Closes the open decisions on the mean velocity and the BGS zeroing (S34, S80) for this paper. The BGS zeroing effect under the hole filters is not computed |
| U53 | BGS lensing in six stellar-mass bins | Not rerun (the exact version needs about 410 GB); BGS is left out of the stellar-mass argument | informed (user, on the session's recommendation) | Closes S75's open part |
| U54 | Cluster-membership fraction (external catalogue) | Not pursued | informed (user: "I'd lean against") | Can be reopened |
| U55 | Reference mock sample | The lensing-matched abundance-matching sample (`lensfit`) for every sample, BGS included, with the range over the lensing-allowed samples beside it. The companion paper's number density (`paper`) is not used | informed (user) | For BGS `lensfit` fits the lensing but the capped and centrals-only samples fit better by more than Δχ² = 1, so it is the reference without being in the lensing-consistent set |
| U56 | Hole radius and detection numbers | 1.96′ primary, 2.59′ as a check; detection significances quoted for the hole filter first, the v2 filter (`DSigma_lensing`) beside them | informed (user) | |
| U57 | Mode | Delegated for the outline rewrite and its figures; a subagent edits the figure script, the orchestrating session checks its output; code-reviewer pass before the script's commit | informed (user) | |
