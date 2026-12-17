# tSZ work: status

*Edited only by the orchestrating session, after every milestone. A fresh session should be able
to resume from this file alone. Last update: 2026-12-14 (the first block below; the second is of 2026-11-29, the rest as of 2026-11-24). **Phase 0, decision tests T1–T9 and T15,
Phase 1, the tSZ stack on the HSC lensing galaxies ("Next", item 6), the tSZ and kSZ stacks on the DES
lensing galaxies (item 7), the routes at one beam and the larger random set (items 1 and 2), a first,
provisional tSZ/kSZ ratio (item 4), its comparison with simulations (item 3), that comparison with
lensing-calibrated samples and a simulated kSZ estimator, independent checks of the y amplitude on both
sides (2026-11-21), the kSZ estimator with realistic velocities and the Planck-anchored dust test with its
comparison with simulations at 5′ (2026-11-22), the mass-tail test of the simulated samples (2026-11-23), and the follow-up work after the advisor's
comments (central-hole filters, mass-differential test, further checks; 2026-11-23/24; next block) are
complete and waiting for review; nothing is running. Several decisions
are waiting on the user ("Waiting on the user", below).***

## Work of 2026-12-17 (decisions U49–U57: the paper is the measurement outside the hole)

**Read this block first when resuming.** The user reviewed the outline of 2026-12-15 and rejected its framing. The
central hole exists because the y maps are not trustworthy within about 2′ (dust and radio emission of the galaxies);
the measurement outside the hole is the result, and nothing is claimed about the pressure or temperature of the gas
inside (U49). The "gas colder than simulated inside the haloes" reading, the inner-part temperatures and the "three
readings of the central deficit" of the 2026-12-15 outline are withdrawn as claims; the block of 2026-12-15 below
records numbers, not conclusions. The same framing is still in the abstract and sections 6–7 of the main checkout's
`docs/tsz_project_summary.md`, which was not edited. Do not promote the inner part again without the user asking.

Further decisions: the fiducial y map carries the headline (U50); LRG 1 and BGS lead, all five samples reported (U51);
the companion paper's kSZ conventions, with their effects as systematics (U52); no exact BGS lensing in stellar-mass
bins (U53); no cluster-membership catalogue (U54); the reference mock sample is `lensfit` for every sample (U55).

| Unit | State | Where |
|---|---|---|
| Decisions U49–U57 | committed with this block | `docs/tsz_decisions.md` |
| Figure script refocused on the hole filter | committed `790fde6`; ran (login node, exit 0, 193 checks pass; test file 24 passed); one code-reviewer pass, no Critical finding, Warnings applied | `desi/spec_Y3/tsz_paper_outline_figures.py`, `tests/test_tsz_paper_outline_figures.py`; record in the main checkout's `desi/figures/2026-12/12-17/tsz_paper_outline/paper_outline_figures.txt` |
| Outline rewritten | committed `7c3043e` on `main` (document; no review) | main checkout `docs/tsz_paper_outline.md`, `docs/tsz_paper_outline_figs/` (F7 unchanged) |
| Summary brought in line with U49–U57 | committed `e4c00cf`, corrected in a later commit on `main` (document; diff read by the orchestrator) | main checkout `docs/tsz_project_summary.md` |
| `--format pdf` for the figure script | committed `2e1b781`; code-reviewer pass, no finding | `desi/spec_Y3/tsz_paper_outline_figures.py` |
| First draft of the paper | committed in the paper repository `~/overleaf/tSZ_kSZ_Lensing` (not pushed): `main.tex`, `refs.bib` (33 entries from INSPIRE records, checked by two independent agents), eight PDFs in `figures/`; compiles; latex-reviewer-diff and outside-reader passes applied | that repository's `CLAUDE.md` names sources and conventions |

New numbers in the outline (computed from stored tables and jackknife samples; provisional):

- **The two y maps change order once the centre is removed.** CIB-deprojected over fiducial y outside the 1.96′ hole,
  paired jackknife from `$TSZ/hole/compare/joint_jk/`: 0.879 ± 0.024, 0.878 ± 0.021, 0.810 ± 0.040, 0.901 ± 0.039 and
  0.763 ± 0.030 (LRG 1–4, BGS), against 1.04–1.11 with the v2 filter (`DSigma_lensing`). The largest systematic of the
  headline measurement itself.
- **Outside the hole, against `lensfit` of FLAMINGO L1_m9** (`headline_variants.csv`, `sims.csv`, `teff_sums_r2.csv`):
  y 0.54 ± 0.04 (LRG 1) and 0.31 ± 0.03 (BGS), ranges over lensing-consistent samples 0.54–0.95 and 0.37–1.16;
  τ 0.82 ± 0.44 and 0.87 ± 0.27; temperature 0.61 ± 0.33 keV against 0.92 keV (range 0.63–1.07) and 0.41 ± 0.14 keV
  against 1.17 keV (range 0.49–1.36). No deficit is claimed: the y ratios span the mock ranges, and the temperatures lie just
  below the coldest allowed sample (0.63 and 0.49 keV), consistent with it within their errors (corrected 2026-12-17).
- **Detection outside the hole:** 12.4, 12.2, 8.3, 6.7 and 11.6σ (fiducial map).

Open, listed in the outline's section 8: the checks made with the v2 filter only (cluster known answer, BGS velocity
zeroing, family of y maps) repeated with the hole filter; the radio step from the 1′ to the 2.1′ cut (the excess of
matched galaxies over chance is 3.4% and 3.6% of LRG 1, yet y falls from −13% to −22%; no error on the step); the LRG 2
kSZ outside the hole (−0.1σ); what 1.96′ means for the BGS hosts; the citations.

How the earlier framing arose (session log of 2026-12-14/15): the foreground bound of U47 (4) was treated as settling
the centre, "report all the bins" was turned into a claim for all four LRG bins, and the document had no review.

## Work of 2026-12-14 (delegated; decisions U46–U48: the mock spread as the systematic, four pre-draft checks)

The user returned to the project on 2026-12-14 and decided that the paper quotes
the spread over the lensing-consistent mock samples as the systematic: no prior from published HODs, no posterior from
`tsz_mock_reweight.py` (U46). Four pre-draft checks followed, each written and tested by a subagent, checked by the
orchestrator against the output tables, code-reviewed (no Critical finding; Warnings applied) and committed on `tsz`.
Nothing is running or queued. Every number is provisional. `$FIG` = the main checkout's `desi/figures/2026-12/12-14/`
(git-ignored). The results are written into the main checkout's `docs/tsz_project_summary.md` (sections 4.5, 4.7, 5.5,
Appendix D; marked 2026-12-14); there is no separate results document.

| Unit | State | Where |
|---|---|---|
| Decisions U46–U48 | committed `da43ce1` | `docs/tsz_decisions.md` |
| Temperature with a joint y–τ jackknife | committed `1bf580d`; kSZ rerun on the tSZ patch centres (login node) and the temperature run (`--tag r2`, 227 checks pass) | `tsz_hole_ksz.py` (optional `jackknife.centres_file`), `configs/tsz/hole_ksz_{LRG,BGS}_tszpatches.yaml`, `tsz_hole_teff_joint.py`, `configs/tsz/hole_teff_joint.yaml`, tests; `$TSZ/hole/ksz_tszpatches/`, `$TSZ/hole/teff_joint/*_r2.*`; `$FIG/tsz_teff_joint_*_r2.*` |
| Clean-room reproduction of the LRG 1 and LRG 3 headline numbers | committed `fd289e5`; ran (login node, 308 s) | `checks/tsz_headline_reproduction.py`; `$TSZ/reproduction/2026-12-14/`; `$FIG/tsz_headline_reproduction_summary.md` |
| Audit of the summary's abstract and section 6 against the tables | read-only; corrections applied to the summary | `$FIG/tsz_summary_audit.{csv,md}` |
| Radio-clean restack with no NVSS source within 2.1′ | committed `467496c`; stacks run (job 63199405, interactive, 33 min 47 s, COMPLETED 0:0), comparison run (525 checks pass) | `configs/tsz/radio21_stack_*.yaml`, `slurm/tsz_radio21_stack.sh`, `checks/tsz_radio21_check.py`, `tests/test_tsz_radio21.py`; `$TSZ/stacks/radio21_*`, `$TSZ/radio21/compare/`; `$FIG/tsz_radio21_*` |
| Foreground bound inside the central hole | committed `6aaed7f`; ran (login node, about 8 min, 142 checks pass) | `tsz_foreground_bound.py`, `configs/tsz/foreground_bound.yaml`, `tests/test_tsz_foreground_bound.py`; `$TSZ/foreground_bound_r2/`; `$FIG/tsz_foreground_bound_r2_*` |

Findings (sources: the tables named above):

- **Joint y–τ jackknife.** The tSZ and kSZ jackknives already used the same 100 patches (bit-identical centres; the rerun's
  kSZ samples equal the existing ones), so the earlier statement that they were not known to share patches is superseded.
  The summed y and τ are nearly uncorrelated (|ρ| ≤ 0.23), and the ratio's joint error is within 10% of the independent
  one: LRG 1 0.459 ± 0.157 keV with the v2 filter (`DSigma_lensing`) and 0.612 ± 0.326 keV under the 1.96′ hole
  (fiducial y map). The difference hole minus v2 filter is +0.15 ± 0.17 keV (LRG 1), +0.05 ± 0.11 (LRG 3) and
  +0.21 ± 0.07 (BGS), against ± 0.37, 0.31 and 0.14 with independent errors.
- **Clean-room reproduction.** All 42 central values of LRG 1 and LRG 3 agree with the pipeline's tables to a few parts in
  a million; errors agree to 4 parts in a million on the pipeline's patches and to about 10% over ten independent
  patchings. Not covered: the filtering itself, the three-band route, the simulations, LRG 2, LRG 4, BGS. The summed τ of
  the full sample changes by +1.9% (LRG 1) and +2.5% (LRG 3) if the stacked objects' own mean velocity is removed instead
  of the catalogue's; pooling against averaging the two random sets changes the LRG 3 summed y by 3.2%.
- **Audit.** Of 83 numbers, 76 match, 3 differ in rounding, 4 were wrong or attributed too widely (the hole radius in Mpc;
  the simulated temperature range; two statements made for all samples that hold for LRG 1–4 or LRG 1 only). Corrected in
  the summary, listed in its Appendix D. The CIB-deprojected over fiducial row of its section 4.3 uses `random-s1` only.
- **Radio-clean at 2.1′.** The cut removes 19.5–21.1% of the stacked galaxies and 17.5–17.7% of the random positions. With
  the cut at data and random positions alike, the y falls: LRG 1 by 13% (3.0σ) with the v2 filter and 22% (4.5σ) under
  the 1.96′ hole on the fiducial map; BGS by 18% (4.9σ) under the hole. With the full sample's randoms the same cut would
  appear to raise the v2-filter y by 5–16σ: the cut changes the random-position stack (19–24σ). The existing 1′ stacks
  had the cut at both random sets already (decision S21).
- **Foreground bound** (y of the inner part over FLAMINGO L1_m9 `lensfit`, sum route): tSZ plus one modified blackbody
  gives at most 0.50 (LRG 1) and 0.31 (LRG 3) within the dust index the bands allow, 0.71 and 0.47 at any index in
  0–3.5; with radio fixed at its 2σ limit 0.78–0.81 and 0.72–0.80; with the radio amplitude free (no degrees of freedom)
  the bands set no limit (LRG 1 reaches 1.03). The BGS dust bound is not usable (best-fit PTE 0.004). Outside the hole the
  bands do not constrain the dust index. The documented three-band (`L1six`) route inverts 18 × 18 to 27 × 27 jackknife
  covariances (condition numbers 2e5 to 2e7, the trap of S78); with 3 × 3 blocks the LRG 1 three-band y over the
  simulation is 0.36–0.37 with the v2 filter (documented 0.366) and 0.41–0.42 under the 1.96′ hole (documented 0.469).

**Added 2026-12-15 (delegated): the paper outline.** `docs/tsz_paper_outline.md` in the main checkout (`da604c7` on
`main`) is the stand-alone outline of the paper, with nine figures in `docs/tsz_paper_outline_figs/` made by
`desi/spec_Y3/tsz_paper_outline_figures.py` (`36fb523`; plotting only, 112 known-answer checks, record in the main
checkout's `desi/figures/2026-12/12-15/tsz_paper_outline/paper_outline_figures.txt`). Two things in it are new and not in
the summary: (i) the inner-part τ (the v2-filter sum minus the 1.96′-hole sum, joint jackknife) is detected at 6.0, 4.4,
4.8 and 2.7σ for LRG 1–4, and is at 0.87 ± 0.14, 0.43 ± 0.10, 0.45 ± 0.10 and 0.41 ± 0.15 of FLAMINGO L1_m9 `lensfit`;
(ii) the inner-part temperature, 511 keV × y/τ of that part, is 0.305 ± 0.053, 0.474 ± 0.111, 0.362 ± 0.080 and
0.504 ± 0.192 keV against 1.13, 0.98, 0.89 and 0.84 keV simulated (`$TSZ/hole/teff_joint/teff_sums_r2.csv` and
`$TSZ/hole/compare/sims.csv`). Simulated temperatures compared with the data's ratio of sums must be ratios of sums of
the lensing-calibrated samples (`sims.csv`), not the fitted `kT_sim_keV` of `$TSZ/ksz_ratio/sims/`, which is 13–26%
higher and from mock samples at the companion paper's density. Rule adopted in the outline: quantities with τ in the
denominator are quoted only where that τ is above 1.5σ.

Session's choices (S-type; revert by the config key named): the bound is quoted from the six-bin sums
(`bound_route: sum`), the per-bin route being a cross-check whose goodness of fit uses two radial halves
(`perbin_residual_groups`); the radio limit is taken at the six-band spectrum and held fixed over the dust index; the
2.1′ radius only (U47); the beam difference of the bands (1.88′ against 1.6′) is stated and not corrected.

Not done, waiting on the user: the cluster-membership fraction (external catalogue, neither approved nor rejected); a
radio-clean sample in the simulations; how Moore et al. 2026 treat random positions under their radio cut (to be read in
the paper); the three-band numbers of the earlier documents recomputed with small covariance blocks; the choice of y map,
the scope of the paper, the BGS velocity zeroing and the exact BGS six-bin lensing (as before).

Moved to trash (all created by this work, superseded by reruns after review): the first-run tables of
`$TSZ/hole/teff_joint/` and the folder `$TSZ/foreground_bound/` to the same paths under
`/pscratch/sd/r/rhliu/trash/projects/Weak_lensing/tsz_measurements/ACTxDESI/`; the first-run `tsz_teff_joint_*` and
`tsz_foreground_bound_*` files of `$FIG` to `~/trash/projects/repos/ThumbStack_kSZ/desi/figures/2026-12/12-14/`. Rehearsal
folder kept: `$TSZ/radio21_rehearsal/`.

## Work of 2026-11-29 (delegated; from `docs/tsz_handoff.md` in the main checkout: task 4 and task 1, stage 1)

Three units, each written and tested by a subagent, checked by the
orchestrator against the output files, reviewed (code-reviewer, no Critical findings) and committed on `tsz`. Nothing is
running or queued. Every number is provisional. `$FIG` = the main checkout's `desi/figures/2026-11/11-29/` (git-ignored).

| Unit | State | Where |
|---|---|---|
| Task 4b: the CIB-deprojected minus the fiducial y map at 5–15′ with paired errors | committed `3ba49a3`; ran (login node) | `desi/spec_Y3/checks/tsz_ymap_diff_wide.py`; `$TSZ/wide_hole/ymap_diff/`; `$FIG/tsz_ymap_diff_wide_*` |
| Task 4a: the objects kept at 5–15′ stacked at 1–6′ (`wide-kept`, `wide-dropped`) | committed `0850c1a`; selections written, stacks run (job 62221132, interactive, 13 min 25 s, COMPLETED 0:0), comparison run | `make_tsz_wide_selections.py`, `configs/tsz/wide_selections.yaml`, `configs/tsz/widesel_stack_*.yaml`, `slurm/tsz_widesel_stack.sh`, `checks/tsz_wide_subset_check.py`, `tests/test_tsz_wide_selections.py`; `$TSZ/selections/{data,random-s1}/…/wide-{kept,dropped}.npz`, `$TSZ/stacks/widesel_*`, `$TSZ/widesel/compare/`; `$FIG/tsz_wide_subset_*` |
| Task 1, stage 1: mock-sample reweighting machinery (no prior, no fit to the data) | committed `d8b87e2`; `--check` and `--diagnostic` run (login node) | `desi/spec_Y3/tsz_mock_reweight.py`, `configs/tsz/mock_reweight.yaml`, `tests/test_tsz_mock_reweight.py`; `$TSZ/mock_reweight/{checks,diagnostic}/`; `$FIG/tsz_mock_reweight_*` |

Findings (sources: the tables named above):

- **4b.** At `random-s1` positions the two y maps do not differ: the summed CAP (`diskring`) difference is within about
  1σ of zero in every sample (LRG 1: +0.07 ± 0.23 against +0.98 ± 0.23 at galaxy minus random positions, 1e-12 sr; paired
  jackknife errors). The six-aperture χ² of the random-position difference against zero is 4.1–11.6 for 6 in the LRG bins
  and 22.7 for BGS (PTE 0.0009). At galaxy positions the difference first exceeds 3σ at R = 7′ in every sample and filter
  (1.7–3.4 physical Mpc across the samples). Three slips in `docs/tsz_wide_hole_results.md` (not edited): the LRG 1
  CIB-deprojected random sum of section 5.5 is −0.51, not −0.52 (the table used bootstrap means); "5.5–6.4σ" at 7′ is
  5.5–6.3σ; "fid − cib between −0.27 and +0.13" has the sign label inverted.
- **4a.** The objects kept at 5–15′ do not carry more y at 1–6′ than the full sample. Kept over full, the v2 filter
  (`DSigma_lensing`), fiducial y map: 0.82–0.89 (LRG 1–4) and 0.50 (BGS) with the full sample's `random-s1+s2` correction,
  0.95–1.12 and 1.17 with the mask-matched one (`random-s1` restricted by its own `wide-kept`); the mask-matched minus the
  full-sample correction is positive in all 20 (sample, filter, y map) cases, at 0.3–2.6σ. Data over FLAMINGO L1_m9
  (`widemask_lensfit`), LRG 1, fiducial y map, kept objects at 1–6′ with mask-matched randoms: 0.431 ± 0.079 (v2 filter)
  and 0.570 ± 0.131 (central-hole v2 filter, 1.96′), against 0.405 ± 0.029 and 0.591 ± 0.048 for the full sample and
  0.914 ± 0.170 and 1.131 ± 0.236 for the same objects at 5–15′. So the rise from 1–6′ to 5–15′ is not the object
  selection. Limit: the simulated wide mask models only the cluster holes.
- **Task 1, stage 1.** The forward model reproduces `$TSZ/sims/hole/summary/` for every target, simulation and variant
  (largest scaled difference 2.5e-14) and the stored six-bin lensing fits of `$TSZ/mass_differential/full/` to their six
  digits. The closure test with noise FAILS as defined (1 FAIL of 1323 rows): with a simple test weight family the
  lensing constrains about three directions (Fisher eigenvalues 64.9, 14.2, 3.0, 0.015); τ and ΔΣ are recovered, y and the
  host-mass tail fractions are not, and the bin edges make the objective piecewise constant so a least-squares fit stops
  early. A posterior needs a sampler with an explicit prior, not a minimiser with linearised errors. Response table
  (`lensfit`, LRG 1, FLAMINGO L1_m9): satellites in hosts of M500c ≥ 10^14 M☉ carry 47% of the summed y and 18% of the
  summed ΔΣ. Simulated stellar masses are heavily tied (5,772 distinct values among 944,575 galaxies), so the six-bin
  rank cuts fall inside tie groups and the existing six-bin simulated y depends on the order within ties (up to 1.4% for
  LRG 1 `centrals`, 13.7% in one BGS bin; `tie_order` in the config).

Not done, waiting on the user: the prior for task 1, stage 2 (what a weight may depend on, its flexibility in host mass,
hard limits, the stellar-mass mapping); task 2 (foreground bound); task 3 (external cluster catalogue, needs approval);
a ring-filter run for true differential annuli of the y-map difference (only if wanted).

Moved to trash (all created by this work, superseded by reruns): `$TSZ/widesel/compare` (pre-stack tables) and
`$TSZ/mock_reweight/{checks,diagnostic}` (pre-fix runs) to the same paths under
`/pscratch/sd/r/rhliu/trash/projects/Weak_lensing/tsz_measurements/ACTxDESI/`; the pre-stack
`tsz_wide_subset_summary.md` and the pre-fix `tsz_mock_reweight_*` files of `$FIG` to
`~/trash/projects/repos/ThumbStack_kSZ/desi/figures/2026-11/11-29/`. Rehearsal folders kept: `$TSZ/selections_rehearsal_wide/`,
`$TSZ/widesel_rehearsal/`.

## Follow-up work in progress (2026-11-23/24, delegated; decisions U34–U45, S66–S88)

Three plans approved by the user after the advisor's comments (a negative
CIB/dust residual is degenerate with a tSZ deficit; smoothing spreads the central CIB into every aperture):

1. **Central-hole v2 filter (`DSigma_lensing_hole`)**: ΔΣ_h(R) = Σ̄(r_h < r < R) − Σ(R) averaged over the lensing
   bins, hole at bin edge 2 (1.96′, primary) and 3 (2.59′, strict); tSZ (data, `random-s1`, `random-s2`; `nilc-fid`,
   `nilc-cib_b1.6_T24.0`, the night tapered trio) and kSZ (hILC, data positions) for LRG bins 1–4 and BGS; the same
   filter on the simulations; the lensing keeps the v2 filter (U38).
2. **Mass-differential test**: data_k = α sim_k − c across six stellar-mass bins (percentiles 0–20–40–60–80–90–100),
   joint covariances, each y map and band, τ, lensing, each simulated sample variant (HOD included, U43).
3. **Further checks**: wide apertures at ACT resolution with a central hole (ring-ring CAP); Planck only for the
   dust spectrum; the dust split (W3/W1, Dn4000; DR2 FastSpecFit copied to scratch); the NVSS cut inside the hole
   stacks; the BGS figure and velocity zeroing; the summary revised in two passes.

Rules for this work: delegated, commits by the orchestrator after a code-reviewer pass per unit, without waiting
for the user; the zero-diff rule is lifted for filter types in `thumbstack.py` on `tsz` (U37, S67); one interactive
node, allocations under 1 h 50; Opus subagents write and test the code.

**State on 2026-11-24, midday: every run of the three plans is done; nothing is running or queued.** The results are in
four documents: `docs/tsz_hole_filter_results.md` (central-hole v2 filter, LRG 1–4 and BGS),
`docs/tsz_mass_differential_results.md` (LRG 1–4 and BGS), `docs/tsz_followup_checks.md` (y-map family, Planck-only dust
spectrum, dust split, kSZ zeroing, temperature-figure guard) and `docs/tsz_wide_hole_results.md` (the central-hole CAP at
5–15′ and ACT resolution). The reading summary in the main checkout, `docs/tsz_project_summary.md`, is at its third
revision (2026-11-24). Decisions since the plans: S69–S88 in `docs/tsz_decisions.md`.

| Unit | State | Where |
|---|---|---|
| Hole-filter weights | committed `8947ed4` | `dsigma_lensing_hole.py`, `tests/test_dsigma_lensing_hole.py` |
| Mass-differential quick fit (thirds) | committed `8d87280`; ran | `desi/spec_Y3/tsz_mass_differential.py`; `$TSZ/mass_differential/quick/` |
| Offline kSZ for the hole filters | committed `33a4729`; LRG 1–4 and BGS run | `desi/spec_Y3/tsz_hole_ksz.py`, `configs/tsz/hole_ksz_{LRG,BGS}.yaml`; `$TSZ/hole/ksz/` |
| Six mass bins and dust-proxy selections | committed `f6b83f9`; run | `desi/spec_Y3/make_tsz_extra_selections.py`; selections `mstar-pct*`, `dust-{w3w1,dn4000,dn4000model}[-m40]-q*`; `$TSZ/selections/summary/extra/`, `$TSZ/external/fastspecfit_loa_v2.0_slim/` |
| Central-hole v2 filter: filter type, driver, offline stack, configs, launcher | committed `0b5499a`; LRG 1–4 and BGS filtered (data, `random-s1`, `random-s2`) and stacked | `thumbstack.py`, `make_tsz_stacks_yaml.py`, `tsz_stack.py`, `configs/tsz/hole_*.yaml`, `more_randoms_hole_*.yaml`, `hole_stack_*.yaml`, `slurm/tsz_hole_filter.sh`, `checks/tsz_hole_smoke_check.py`; `$TSZ/spec_Y3_DSigma_lensing_hole{1.96,2.59}/`, `$TSZ/stacks/hole_*` |
| y-map family, dust spectrum from the dust-dominated bands, beta gradient | committed `f9da857`; ran | `tsz_ymap_family.py`, variants in `tsz_planck_dust.py` / `tsz_sed.py`; `$TSZ/ymap_family/`, `$TSZ/planck_dust_spectrum_only/` |
| kSZ zeroing schemes; temperature-figure guard | committed `8e24e3b`; full run for all five samples | `tsz_ksz_zeroing.py`, `configs/tsz/ksz_zeroing.yaml`; `$TSZ/ksz_zeroing/`; figures `*_fitguard3` in `$TSZ/ksz_ratio/figures/` |
| Data-against-simulation comparison for the three 1–6′ filters | committed `64db62a`, `4815007`; run for all five samples (779 checks pass) | `tsz_hole_compare.py`, `configs/tsz/hole_compare.yaml`; `$TSZ/hole/compare/` |
| Six-bin and dust-group tSZ/kSZ stacks with joint covariance | committed `3358a96`, `33ac112`; run for all five samples, three filters | `tsz_stack.py` joint groups, `tsz_joint_io.py`, `slurm/tsz_massdiff_stack.sh`, `configs/tsz/massdiff_stack_*.yaml`, `massdiff_ksz_*.yaml`; `$TSZ/stacks/massdiff_*`, `$TSZ/massdiff/ksz/` |
| Full mass-differential fit | committed `cbad840`; run for LRG 1–4 and BGS (2026-11-24 04:47) | `tsz_mass_differential_full.py`, `configs/tsz/mass_differential_full.yaml`; `$TSZ/mass_differential/full/` |
| Dust split (tSZ, bands, kSZ, lensing in the same groups) | committed `2191813`, `a28c917`; run for LRG 1–4 (BGS has no TARGETID) | `tsz_dust_split.py`, `configs/tsz/dust_split.yaml`; `$TSZ/dust_split/` |
| Central-hole CAP (`diskring_hole`), 5–15′ at native resolution | committed `06e64fb` (filter, driver, filtering configs), `c80bb71` (stacks, kSZ, comparison, launcher); run for all five samples | `thumbstack.py`, `make_tsz_stacks_yaml.py`, `configs/tsz/wide_hole_*.yaml`, `stack_wide_hole_*.yaml`, `wide_hole_ksz_*.yaml`, `wide_hole_compare{,_widemask}.yaml`, `tsz_wide_hole_compare.py`, `slurm/tsz_wide_hole_filter.sh`; `$TSZ/spec_Y3_diskring{,_hole1.96,_hole2.59}_r5-15-n6/{native map tags}/`, `$TSZ/stacks/wide_hole_*`, `$TSZ/wide_hole/{ksz,compare,compare_widemask}/` |
| SimulationStacker: hole filter | committed `2a7b8f8` (SimulationStacker `tsz`) | `src/filters.py`, `src/stacker.py` |
| SimulationStacker: HOD variants, per-halo restack with three filters, per-target summary | committed `5b73916`; run for LRG_z1, LRG_z2, LRG_z34 and BGS (no HOD variant for BGS) | `scripts/tsz/hole_restack.py`, `scripts/configs/tsz/hole_restack.yaml`, `scripts/tsz/runINT_hole.sh`; `$TSZ/sims/hole/` |
| SimulationStacker: central-hole CAP at 5–15′, wide-aperture cluster mask | committed `34e8d8f`, `c541d36`; run for all four targets | `src/filters.py`, `scripts/tsz/cap_filter.py`, `scripts/tsz/wide_hole_restack.py` (stages `--stack`, `--summary`, `--widemask`, `--summary --variant-set widemask`, `--summary-tables`), `scripts/tsz/runINT_wide_hole.sh`; `$TSZ/sims/wide_hole/{per_halo,summary,widemask,summary_widemask}/` |
| Lensing v2.1 in the six mass bins and the dust groups | committed `e9db4cc`, `7a9afdf` (DESIxHSC-Lensing `main`); validated; rows runs done for LRG 1–4 and BGS, with joint covariances | `scripts/configs/v2.1/masscut_pct_rows/`, `dustsplit_rows/`; products `hsc/products/spec_Y3_v2.1_masspct_rows/`, `spec_Y3_v2.1_dustsplit_rows/`; commands in that repo's `scratch/masspct/run_commands.sh`. The fresh variant (`masscut_pct/`) is not run: BGS needs about 410 GB, the user's decision; the BGS rows are provisional (S75) |
| Summary | committed on `main`: `439aa00` (first revision), `eca4446` (second), third revision with section 5.9 filled | `docs/tsz_project_summary.md` (main checkout) |
| Not done | | The exact (fresh) six-bin lensing; a radio-clean sample in the simulations; a mock sample fitted to the lensing in each stellar-mass bin (the summary's suggested next test); the point-source part of the data's mask in the simulations; a known labelling slip (`lensing_population` of the BGS lensing thirds in `$TSZ/mass_differential/full/summary.csv` says they include LOGMSTAR ≤ 0 objects; their headers say they do not) |

Jobs of this work (interactive QOS, one node, account `desi`, unless said), all COMPLETED 0:0, about 17 node-hours:
61892481 (xfer: FastSpecFit dark-time files copied to
`/pscratch/sd/r/rhliu/projects/Weak_lensing/desi/fastspecfit_loa_v2.0/catalogs/`, 96 GB, checksums OK, read-only);
61895488 (smoke test of the hole filtering, 1 min 32 s); 61895554 (LRG bin 1 pilot filtering, 43 min 55 s);
61898469 (pilot stacks, 3 min); 61898664 (`lrg234`, 54 min 43 s); 61901332 (simulations `hod_fit`, 8 min 30 s);
61901639 (simulations LRG `all` and summary, 34 min 37 s); 61902886 (`lrg234-s2a`, 41 min 35 s);
61903746 (`tsz_massdiff_stack.sh v2` and kSZ, 12 min 22 s); 61904159 (`lrg234-s2b`, 1 h 00 min);
61905096 (`hole-lrg1 hole-lrg234`, plain hole stacks and kSZ of LRG 2–4, 21 min 16 s);
61905446, 61905916 (lensing in the dust groups, 22 min 36 s, 15 min 41 s);
61906383 (lensing validation and six-bin rows for LRG, 33 min 48 s); 61907088 (six-bin rows for BGS, 33 min 48 s);
61907590 (`bgs-data`, 40 min 19 s); 61908154 (`bgs-s1`, 36 min 48 s); 61908657 (`bgs-s2a`, 1 h 05 min 57 s);
61909913 (`bgs-s2b`, 1 h 02 min 49 s); 61910804 (`bgs-s2c` with the kSZ zeroing full run and the BGS kSZ, 1 h 00 min 48 s);
61911619 (BGS hole stacks, `hole-bgs`, joint jackknife, 27 min 33 s); 61912112 (simulations BGS `all`, 25 min 49 s);
61912571 (smoke test of the central-hole CAP filtering, 1 min 35 s); 61912643, 61913424 (stages `a1`, `a2`, 41 min 54 s each);
61914199 (stage `b`, 1 h 15 min 07 s); 61917879 (stage `c`, 1 h 06 min 48 s);
61924388 (wide-aperture stacks, kSZ, joint jackknife, 4 min 17 s); 61924598 (simulations `runINT_wide_hole.sh all`, 59 min 01 s);
61931171 (simulations `widemask` and its summary, 15 min 23 s).

Findings (provisional; numbers and sources in the four results documents):

- Central-hole v2 filter, LRG bin 1, `nilc-fid`, sums over R0 ≥ 2.875′: the 1.96′ hole keeps 0.669 ± 0.019 of the
  v2-filter y, the 2.59′ hole 0.390 ± 0.023; more than any simulated variant keeps (0.28–0.52), while the τ retained
  fraction (0.50 ± 0.10) matches the simulations. Data over FLAMINGO L1_m9 `lensfit`: 0.38 → 0.54 → 0.53 (v2 filter,
  1.96′, 2.59′); the part removed by the 1.96′ hole is at 0.23 ± 0.02 of the simulation in y and 0.87 ± 0.14 in τ.
  Over the lensing-consistent variants of three FLAMINGO runs the 1.96′ value spans 0.54–0.95.
- BGS under the central-hole v2 filter: on `nilc-fid` the 1.96′ hole raises y (1.30 ± 0.09 of the v2-filter y; the part
  removed is negative) and removes the 220 GHz signal (0.01 ± 0.07 kept); on `nilc-cib` 0.95 ± 0.05; τ keeps 0.64 ± 0.04.
  `lensfit` is not lensing-consistent for BGS; over the consistent variants the 1.96′ value spans 0.37–1.16.
- Mass-differential test: the offset model is rejected with six bins for LRG 1 (χ² 23.9 for 4 degrees of freedom,
  `lensfit`); data over simulation is 0.14–0.20 below the 60th percentile of stellar mass and 0.53–0.58 above; the
  lensing of the `lensfit` sample is itself off across mass (0.71–0.72 below the 40th percentile, 1.07–1.23 above);
  with `hod_fit` the lensing offset vanishes and y keeps α 0.47 ± 0.03 and c 0.31 ± 0.10 of the full signal. LRG 2–4
  show no offset. The LRG 1 offset on `nilc-fid` falls as 1/R0² and is flat only under the 1.96′ hole (S85). BGS: no
  variant fits its (provisional) six-bin lensing.
- Central-hole CAP at 5–15′, ACT resolution, no dust model, like-for-like cluster mask (`widemask_*`, S87), FLAMINGO
  L1_m9, CAP → 1.96′ hole: LRG 1 0.91 ± 0.17 → 1.13 ± 0.24 on `nilc-fid` (0.88–1.43 over lensing-consistent variants of
  three runs); LRG 2 0.40–0.52; LRG 3 0.45–0.66; LRG 4 not usable; BGS 0.74 ± 0.13 → 0.90 ± 0.16 (`widemask_cap2e14`).
  The data keep 16.5% of the objects at these apertures. The CIB-deprojected y exceeds the fiducial y by 4–5σ at these
  apertures in every LRG bin, from scales beyond 5′. τ is not detected there.
- Follow-up checks: moment-deprojected y maps give the same deficit (β ≥ 1.6); the Planck-only dust spectrum moves the
  ACT-resolution y by under 7% (LRG 1–2) and 17–23% (LRG 3–4, BGS); the dust-proxy halves differ in halo mass
  (lensing), and the extra dust leakage of `nilc-fid` over `nilc-cib` is 0.10 (LRG 1) to 0.19 (LRG 2) of y; BGS
  per-cap and Δz = 0.1 zeroing raises its kSZ by 10.2% ± 2.8%.
- Technical: ThumbStack's bilinear stamp interpolation raises the response of the hole filters to compact profiles
  (point-source leak past the 1.96′ hole at a 1.6′ beam and R0 = 2.875′: 0.040 through the stamp, 0.028 for the beam
  alone; data and simulation stamp paths agree, 0.0399 against 0.0397; for the central-hole CAP 0.022 at every R); the
  kSZ patch jackknife gives errors 1.25–1.35 times the production bootstrap on the summed τ; the velocity-shuffle mean
  is not null for the stellar-mass thirds under the catalogue-mean convention. HOD parameters (Yuan et al. 2024) read
  from the paper: the arXiv and MNRAS tables differ in σ by about √2 in the w_p-fitted columns (MNRAS values used,
  arXiv ones carried).

Moved to trash by this work (all files this work created):
- the unprefixed quick-fit figures: 10 files in the main checkout's `desi/figures/2026-11/11-23/` to
  `~/trash/projects/repos/ThumbStack_kSZ/desi/figures/2026-11/11-23/`, and 10 in `$TSZ/mass_differential/quick/figures/` to
  `/pscratch/sd/r/rhliu/trash/projects/Weak_lensing/tsz_measurements/ACTxDESI/mass_differential/quick/figures/`;
- five fake-input `check_smoke_*.json` records from `$TSZ/hole/ksz/checks/` to
  `/pscratch/sd/r/rhliu/trash/projects/Weak_lensing/tsz_measurements/ACTxDESI/hole/ksz/checks/`;
- `$TSZ/dust_split/dev_lensing_check` to `/pscratch/sd/r/rhliu/trash/projects/Weak_lensing/tsz_measurements/ACTxDESI/dust_split/dev_lensing_check`;
- `$TSZ/massdiff/ksz/BGS` (the v2-filter-only first run, superseded) to
  `/pscratch/sd/r/rhliu/trash/projects/Weak_lensing/tsz_measurements/ACTxDESI/massdiff/ksz/BGS`;
- `/pscratch/sd/r/rhliu/projects/Weak_lensing/hsc/products/spec_Y3_v2.1_dustsplit_rows_tests` to
  `/pscratch/sd/r/rhliu/trash/projects/Weak_lensing/hsc/products/spec_Y3_v2.1_dustsplit_rows_tests`.
Not trash, but moved aside: 12 superseded text tables of `$TSZ/sims/wide_hole/summary_widemask/` are in its
`superseded_20261124/` subfolder (regenerated with two added columns).

## Scope

Done: Phase 0 (`docs/tsz_pilot_results.md`); decision tests T1–T9 and T15
(`docs/tsz_decision_tests.md`); Phase 1 (`docs/tsz_phase1_results.md`), approved by the user on
2026-11-10 and run under the rules of the delegated Phase 0 run (the session's assumption). The
stop conditions were not triggered, with one flagged exception: the random-position null fails at
f220 for LRG bin 2 (explained as a survey-selection effect that data minus random removes, not
tested directly; see the Phase 1 results, "Checks"). **Phase 2 (simulations), Phase 3 (ratios) and
the next steps listed in the Phase 1 results need the user's go-ahead.**

## Read these first

| What | Where |
|---|---|
| The mass-tail test: thirds, sample variants, the data's cluster mask (2026-11-23) | `docs/tsz_mass_tail_results.md` |
| Planck-anchored dust; data against simulations at a 5′ beam (2026-11-22) | `docs/tsz_planck_dust_results.md` |
| The kSZ estimator with realistic velocities (2026-11-22) | `docs/tsz_ksz_velocity_results.md` |
| Independent checks of the y amplitude: simulations against the halo catalogue, pipeline on clusters (2026-11-21) | `docs/tsz_amplitude_checks.md` |
| Lensing-calibrated simulation samples, simulated kSZ estimator (2026-11-21) | `docs/tsz_sims_calibrated_results.md` |
| tSZ/kSZ ratio against simulations (2026-11-21) | `docs/tsz_sims_results.md` |
| Routes at one beam, 5× randoms, first tSZ/kSZ ratio (2026-11-19) | `docs/tsz_ratio_results.md` |
| tSZ and kSZ on the DES lensing galaxies (2026-11-17) | `docs/tsz_des_lens_results.md`; DES pair tables: DESIxHSC-Lensing branch `des-lensing`, `docs/des_pairs.md` (worktree `/global/u2/r/rhliu/projects/DESIxHSC-Lensing-des`) |
| tSZ on the HSC lensing galaxies (2026-11-16) | `docs/tsz_hsc_lens_results.md` |
| Phase 1 results | `docs/tsz_phase1_results.md` |
| Pilot results | `docs/tsz_pilot_results.md` |
| Tests that would inform the pilot defaults, with measured costs | `docs/tsz_decision_tests.md` |
| Plan | `docs/tsz_plan.md` |
| Decision log (pilot default / informed) | `docs/tsz_decisions.md` (moved from the git-ignored `NOTES/decisions.md` of the main checkout on 2026-11-16; add new decisions here) |
| Design given to subagents | `docs/tsz_design_pilot.md`, `docs/tsz_design_phase1.md` |
| Earlier subagent reports; paper texts (git-ignored) | `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ/NOTES/tsz/reports/` |

## Where everything is

| What | Where |
|---|---|
| Code (this repo), branch `tsz` | `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz` (worktree of `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ`) |
| SimulationStacker, branch `tsz` | `/global/u2/r/rhliu/projects/SimulationStacker-tsz` |
| Paper-state tags (local, not pushed) | `pre-tsz-20261109` on `main` of ThumbStack_kSZ (55f1fc0), SimulationStacker (85ae8ed), DESIxHSC-Lensing (390b133) |
| Outputs (`$TSZ`) | `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/` |
| Logs | `/pscratch/sd/r/rhliu/logs/` (`tsz-*.log`, `tsz_{filter,stack,summary,0a}_*.log`) |

Inside `$TSZ`: `spec_Y3_{DSigma_lensing,diskring}/{map_tag}/kszmask/{data,random-s1}/...` (per-object
filtering, 33 `.npz` files plus 2 smoke-test ones under `_limit20000`; 6.3 GB in all), `catalogues/random-s1/`
(random subsamples with their row indices), `stacks/pilot_*/`, `pilot/pilot_*/` (tables, figures,
SED fits), `pilot/beams/` (T6), `pilot/digest/` (the compact tables behind the results doc),
`hilc_meanT/` (Phase 0a), `thumbstack_cwd/` and `figs/` (empty folders ThumbStack creates).
Since 2026-11-16 also: `hsc_lens/` (summary tables and figures of the tSZ on the HSC lensing galaxies),
`stacks/hsc_lens_*/`, `selections/{data,random-s1,random-lenshsc-s1}/.../hsc-paired.npz`,
`catalogues/source/lenshsc/` (the lensing's BGS random set with pairs, the source of the new randoms),
`catalogues/random-lenshsc-s1/` and the filtering at `random-lenshsc-s1` positions (28 maps, BGS).
Since 2026-11-17 also the same for DES: `des_lens/`, `stacks/des_lens_*/`, `.../des-paired.npz`,
`catalogues/source/lensdes/`, `catalogues/random-lensdes-s1/` and its filtering; the DES pair tables in
`/pscratch/sd/r/rhliu/projects/Weak_lensing/des/precomputed/spec_Y3_desy3/` (102 GB) and a scratch copy of the DES
catalogue in `.../Weak_lensing/des/data/`; the kSZ selection stacks in `ksz_measurements/ACTxDESI/`
`spec_Y3_DSigma_lensing_{deslens,hsclens,selcheck}/` and `lens_selection_summary/`.

Environment for this repo: `module load python; eval "$(conda shell.bash hook)"; conda activate rhliu_tSZ`
(python must be `/global/homes/r/rhliu/.conda/envs/rhliu_tSZ/bin/python`). Plain
`conda activate rhliu_tSZ` without the hook silently leaves NERSC's python active. Tests:
`OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/ -q` (215 passed on 2026-11-17). SimulationStacker: the
cosmodesi DR1 venv; its full suite (271 passed) costs about an hour of login-node CPU.

## How to run things

- Filtering (per-object, one `.npz` per map and catalogue), inside an allocation:
  `salloc -q interactive -C cpu -N 1 -t HH:MM:SS -A desi -J NAME bash desi/spec_Y3/slurm/tsz_pilot_filter.sh [-k K] [-s] CONFIG IDX... > LOG 2>&1`
  (`CONFIG` in `desi/spec_Y3/configs/tsz/`, `IDX` the 0-based map indices; `-s` skips outputs that
  already match). Dry run on a login node: `python make_tsz_stacks_yaml.py -p CONFIG --dry-run`.
  A new map is a new entry in a config's `maps:` list; its tag and output folder follow from its keys.
- Offline stacks: `python desi/spec_Y3/tsz_stack.py -p desi/spec_Y3/configs/tsz/stack_pilot_{LRG_z1,BGS,LRG_z1_diskring}.yaml [--nproc P]` (in a job).
- Summary tables and figures: `python desi/spec_Y3/tsz_pilot_summary.py -p <same stack config>`.
- Everything after the data filtering in one allocation: `desi/spec_Y3/slurm/tsz_pilot_finish.sh`.
- Phase 0a: from `$TSZ/hilc_meanT`, under `srun`:
  `python -u desi/spec_Y3/make_stacks_yaml.py -p desi/spec_Y3/configs/tsz/restack_hilc_meanT_{LRG,BGS}.yaml`
  (the existing production driver, unchanged; it loads the library from the main checkout).
- Measured costs: `docs/tsz_decision_tests.md`, "Measured costs".
- The tSZ stack on the HSC lensing galaxies, end to end (lensing random source, BGS randoms and their
  filtering, selections, stacks, summary, figures; 29 min in job 61449266):
  `salloc -q interactive -C cpu -N 1 -t 01:30:00 -A desi -J tsz-hsc-lens bash desi/spec_Y3/slurm/tsz_hsc_lens.sh [STAGE ...] > LOG 2>&1`
  (stages `source filter sel stack summary`; with `TSZ_LENS=des` the same stages run the DES configs). The `source` stage keeps an up-to-date BGS source catalogue
  (rewriting it would make `make_tsz_random_catalog.py --if-needed` refuse the randoms drawn from it); pass
  `--force` to `make_tsz_lensing_random_source.py` only together with redrawing and refiltering the randoms.

## Rules in force

- New files only: zero diff to existing tracked files in every repo
  (`git diff --diff-filter=M --stat pre-tsz-20261109` must be empty; it is). Production kSZ
  scripts, configs and outputs are not touched.
- Commits on the `tsz` branches only, by the orchestrator after reviewing the diff (and a
  code-reviewer pass per code unit). No pushes.
- Jobs: submitted and watched by the orchestrator only; account `desi`; one interactive slot;
  allocations under 1 h 50. The 10-job session cap was lifted by the user for this session.
- Overwrites allowed only inside `$TSZ`, temp-then-replace.
- Decisions are logged in `docs/tsz_decisions.md` (committed), not in `NOTES/`.

## Done

- **M1, set-up.** Reports copied to `NOTES/tsz/reports/`; tags and worktrees created;
  `NOTES/decisions.md` and `NOTES/tsz/design.md` written. Baseline tests: 22 passed.
- **M2, build.** Three Opus subagents, login node only. Each code unit was read by the orchestrator
  and reviewed by a code-reviewer agent; no Critical code findings, Warnings fixed before commit.
  Driver (`make_tsz_stacks_yaml.py`, `tsz_maps.py`, `make_tsz_random_catalog.py`), offline stacking
  and SED fits (`tsz_stack.py`, `tsz_sed.py`, `tsz_pilot_summary.py`), configs in
  `desi/spec_Y3/configs/tsz/`, launchers in `desi/spec_Y3/slurm/` (git-ignored by `*.sh`,
  force-added), tests `tests/test_tsz_*.py`.
- **Simulation units test** (SimulationStacker `tsz`): `stackMap(pType='tSZ', filterType='DSigma_lensing')`
  returns ⟨Δy⟩ × f, f = (pixelSize / arcminPerPixel)², 1.0003–1.0074 for the production maps at 0.5′.
  `tests/test_tsz_dsigma_lensing_units.py`, `docs/tsz_units_test.md`. `src/` untouched.
- **M3, smoke test.** 20,000 objects, 2 maps.
- **M4, pilot filtering.** LRG bin 1 and BGS; 8 maps at data and random positions; CAP on `nilc-fid`
  for LRG bin 1.
- **M5, stacks, SED fits, summaries, Phase 0a, CAP cross-check, decision tests T1–T6.**
- **M6, write-up.** `docs/tsz_pilot_results.md`; costs and results in `docs/tsz_decision_tests.md`.
- **Phase 1** (2026-11-10): `docs/tsz_phase1_results.md`.
- **tSZ and kSZ on the DES lensing galaxies** (2026-11-17, "Next" item 7): `docs/tsz_des_lens_results.md`.
  DES Y3 pair tables (DESIxHSC-Lensing `des-lensing`, `docs/des_pairs.md`); selection `des-paired` (conservative
  source bins: DES 4 behind LRG bin 1, 3–4 behind BGS) exact against the stacked-set count; new BGS randoms
  `random-lensdes-s1`; the kSZ through `make_ksz_selection_stacks.py` (production driver unchanged, an import hook
  wraps the mask; `slurm/ksz_lens_selection.sh`), also on the HSC set.
- **tSZ on the HSC lensing galaxies** (2026-11-16, "Next" item 6): `docs/tsz_hsc_lens_results.md`.
  Selection `hsc-paired` (`tsz_selections.py` kind `lensing`) exact against the lensing's `SM_NLP` in
  all five samples; new BGS randoms from the lensing's random set (`random-lenshsc-s1`,
  `make_tsz_lensing_random_source.py`); stacks `stack_hsc_lens_*.yaml`; figures in
  `$TSZ/hsc_lens/figures/` and the main checkout's `desi/figures/2026-11/11-16/`.

- **Routes at one beam, more randoms, first tSZ/kSZ ratio** (2026-11-19, "Next" items 1, 2 and a first look
  at 4): `docs/tsz_ratio_results.md`. y maps reconvolved to the single-frequency beams (`common_beam` on route N;
  `slurm/tsz_ymaps_cb.sh`); `random-s2` (4 × N_data, disjoint from `random-s1`) and union stacks (`data.unions`;
  `slurm/tsz_more_randoms_{filter,finish}.sh`); kSZ mass-third selection stacks (`slurm/ksz_mstar.sh`) and
  `tsz_ksz_ratio.py` (`configs/tsz/ksz_ratio_{phase1,more_randoms}.yaml`). Tests: 282 passed on 2026-11-19.

- **tSZ/kSZ ratio against simulations** (2026-11-21, "Next" item 3): `docs/tsz_sims_results.md`. SimulationStacker
  `tsz` (`765fb20`): `scripts/tsz/{make_sz_fields,stack_sz_sims,sz_sim_common}.py`, `scripts/tsz/runINT_sim_sz.sh`
  (stages `flamingo`, `tng`, `stack`; run from its `scripts/`), config `scripts/configs/tsz/sim_sz_ratio.yaml`;
  products in `$TSZ/sims/`. Here: `tsz_ksz_ratio_sims.py -p configs/tsz/ksz_ratio_sims.yaml` (login node, about
  4 min). Tests: 301 passed on 2026-11-20.

- **Lensing-calibrated samples and a simulated kSZ estimator** (2026-11-21): `docs/tsz_sims_calibrated_results.md`.
  SimulationStacker `tsz` (`91c5af7`): `scripts/tsz/fit_sham_density_lensing.py` (config
  `scripts/configs/tsz/sham_density_lensing.yaml`), `make_sz_fields.py --ptype kSZ`, `stack_sz_sims.py --lensfit`;
  launcher stages `lensfit`, `ksz`, `stack2`. Here: `tsz_ksz_ratio_sims.py -p configs/tsz/ksz_ratio_sims_lensfit.yaml`
  (login node, about 8 min). Tests: 313 passed on 2026-11-21.

- **Independent checks of the y amplitude** (2026-11-21): `docs/tsz_amplitude_checks.md`. SimulationStacker `tsz`
  (`1d82891`): `scripts/tsz/check_sim_y_catalogue.py`, launcher stage `ycheck`. Here (`c398a0a`):
  `make_tsz_cluster_catalog.py`, `tsz_cluster_model.py`, `tsz_cluster_check.py`, `slurm/tsz_ycheck.sh` (stages
  `catalog filter model check`). Tests: 339 passed on 2026-11-21.

- **The kSZ estimator with realistic velocities** (2026-11-22): `docs/tsz_ksz_velocity_results.md`. SimulationStacker
  `tsz` (`6ecbaec`): `scripts/tsz/sim_velocities.py`, `stack_sz_sims.py --velocities`, launcher stage `vel`. Here
  (`37bc498`): `tsz_ksz_ratio_sims.py -p configs/tsz/ksz_ratio_sims_vel.yaml` (in a job: about 30 min).
- **Planck-anchored dust and the comparison with simulations at 5′** (2026-11-22): `docs/tsz_planck_dust_results.md`.
  Here: `make_tsz_planck_car.py` (`configs/tsz/planck_car.yaml`), route P in `tsz_maps.py` and
  `make_tsz_common_beam_maps.py` (`common_beam_planck_dust.yaml`), the aperture-grid tag in the output folder
  (`make_tsz_stacks_yaml.py`), `planck_dust_*.yaml` and `stack_planck_dust_*.yaml`, `tsz_planck.py`,
  `tsz_planck_dust.py` (`planck_dust_fit.yaml`; login node, 7 min), `tsz_planck_dust_sims.py`
  (`planck_dust_sims.yaml`; login node, seconds), launcher `slurm/tsz_planck_dust.sh` (stages
  `reproject beam filter stack fit`; the filtering is about 3.6 node-hours). SimulationStacker `tsz` (`26520ec`):
  `scripts/tsz/cap_filter.py`, `stack_sz_sims.py --cap5` and `--cap5-check`, launcher stage `cap5` (13 min).
  Tests: 401 passed on 2026-11-22.

- **The mass-tail test** (2026-11-22/23): `docs/tsz_mass_tail_results.md`. SimulationStacker `tsz` (`a53d2d6`):
  `scripts/tsz/tail_test.py` (`configs/tsz/tail_test.yaml`; modes `--fit`, `--stack`, `--summary`, `--check`,
  `--variants` to add or refit named variants), launcher stages `tail_fit` (34 min for the 16 simulations) and
  `tail_stack` (LRG targets 20 min, BGS 30 min). Here (`b2b48aa`): `tsz_mass_tail.py` (thirds; login node, 4 min),
  `make_tsz_cluster_selections.py`, `tsz_cluster_cut_ksz.py`, `tsz_cluster_cut_summary.py`, launcher
  `slurm/tsz_noclusters.sh` (stages `sel stack`, 10 min; `ksz kszoff summary`, 59 min), `tsz_mass_tail_summary.py`
  (login node, 1 min). Tests: 423 passed on 2026-11-23.

## Running

- Nothing.

Finished since the last update:

- **tSZ on the HSC lensing galaxies:** job 61449266 (all stages), COMPLETED 0:0, 29 min 16 s; job
  61450704 (BGS selection rerun with the all-rows check, summary, figures after the code review),
  COMPLETED 0:0, 5 min 35 s. Results in `docs/tsz_hsc_lens_results.md`.

## Next (all need the user's go-ahead)

1. **Done (2026-11-19, `docs/tsz_ratio_results.md`).** The y maps reconvolved to the single-frequency beam, for a like-for-like comparison of the two
   routes. Needs a small extension of `make_tsz_common_beam_maps.py` (a route-N input with a 1.6′
   Gaussian input beam), one transform per map, about ten node-minutes of filtering per map for the
   five samples, and a restack.
2. **The larger random set: done (2026-11-19).** Still open: random catalogues drawn before the survey vetoes
   (the f220 random-position offset is real: it fails in the independent `random-s2` too; for BGS the y-map random
   stacks also fail with the new set).
3. **Done (2026-11-21, `docs/tsz_sims_results.md`):** Phase 2 of the plan, as the tSZ/kSZ ratio measured in the
   simulations like the data (the beam cancels in the ratio to 1–2%). Not done: the nulled combination, SIMBA.
   **Done too (2026-11-21, `docs/tsz_sims_calibrated_results.md`):** the simulated samples calibrated on the lensing
   and a simulated kSZ estimator; data over simulation stays at 0.26–0.45 for LRG bins 1–3 (FLAMINGO), and the
   deficit is in y, not τ. **Next:** the kSZ estimator with the host halo's velocity and with a velocity field
   smoothed like the reconstruction (a velocity-weighted stack gives 0.70–0.83 of the direct τ with each halo's
   own velocity; how much of that applies to the data, and to the kSZ paper's simulation curves, is open); and
   an independent test of the y amplitude (foregrounds). **Both done (2026-11-22):** the data-like kSZ estimator
   gives 1.02–1.13 of the direct τ (`docs/tsz_ksz_velocity_results.md`); with Planck 353–857 GHz anchoring the
   dust, the y maps are not low by more than about 1.6 at a 5′ beam, and inside 5–15′ apertures LRG bin 1 is
   consistent with the simulations (0.76–1.27) while the other samples stay at 0.2–0.85
   (`docs/tsz_planck_dust_results.md`). **Next, not started:** the primary CMB in the six-band fit (S56: the two
   versions differ by up to 1σ); the two-halo term of the simulated samples at 10–15′ against the data's
   clustering; the kSZ (τ) in the same 5′ apertures, for a temperature at fixed aperture; the ACT maps with
   sources (maps 8–10 of `common_beam_planck_dust.yaml`). **Done (2026-11-23,
   `docs/tsz_mass_tail_results.md`):** the simulated samples' host-mass tail does not absorb the y deficit (LRG bin
   1 stays at 0.33–0.65 of the simulations over lensing-consistent samples), and the data's cluster mask, which
   the simulations lacked, lowers their y by 3–12%. **Next, not started:** an HOD-based sample (parameters
   proposed, U33); the cluster mask in the other comparisons (the 5′ apertures, the kSZ paper's curves).
4. Phase 3: the tSZ/kSZ ratio, in stellar-mass bins. **A first data-level ratio exists (2026-11-19)**, without
   beam or mass-weighting corrections; it needs Phase 2 to be interpreted, and the user's choice of the
   mean-velocity convention for sub-sample kSZ stacks (decision S34), which also affects the DES and HSC kSZ
   numbers of 2026-11-17.
5. Decision tests still not run: T10 beyond the nine maps, T11–T14, T17–T19.
6. **Done (2026-11-16): the tSZ stack on the exact galaxies of the lensing measurement (HSC)**,
   unweighted, five fiducial samples, existing randoms for LRG and new ones for BGS
   (`docs/tsz_hsc_lens_results.md`; decisions U8–U11 in `docs/tsz_decisions.md`). Follow-ups, not
   started: the lensing-weighted version (U9, "maybe later"); more random positions inside HSC (a
   smaller error and a test of the LRG bin 1 f090 null); whether LRG bin 2's low amplitude
   (2.3–2.4σ) is a fluctuation.
7. **Done (2026-11-17): DES instead of HSC**, LRG bin 1 and BGS, tSZ and kSZ (`docs/tsz_des_lens_results.md`;
   decisions U12–U16). Follow-ups, not started: a DES ΔΣ (after settling the catalogue's tomographic
   assignment, `docs/des_pairs.md`), DES ∪ HSC (deferred by the user), the other LRG bins.
   Previously: the same with DES lensing instead of HSC (no DES lensing measurement on these samples
   exists yet).
8. The CAP cross-check (pilot): run the photometric pz1 catalogue through the new driver on the
   DR6.02 map and on the earlier internal map (`ilc_SZ_yy.fits`), two filtering runs, to separate the
   sample from the map as the cause of the 0.75–0.85 amplitude.
9. T4's fit range, not run: β fitted on the core and the outskirts separately (2609.08939 needed a
   lower β for R < 2′); interpretable now that the common-beam maps exist.
10. Cross-check the passband convention (`rj` against `intensity`, S8 and A2) against published
    band centres or colour corrections.

**Job cap:** lifted by the user for this session on 2026-11-10 ("the cap doesn't apply for this
session"). The other job rules stand: interactive first, one interactive slot, allocations under
1 h 50, account `desi`, only this session's jobs.

## Open issues

- **Sub-sample kSZ stacks and the mean velocity** (S34): the selection driver removes the whole catalogue's
  mean vR, production mass-bin stacks the sub-sample's own. `docs/tsz_des_lens_results.md` (kSZ on DES and HSC) uses
  the former and has not been redone; leakage up to 0.9σ (LRG bin 1) and 1.9σ (BGS) in a bin
  (`$TSZ/ksz_ratio/ksz_lens_selection_leakage.csv`).
- **BGS random filtering at 4 × N_data needs about 155 GB per step** (two steps per node; `-S BGS -c 100 -M 230`).
- **Random-position null at f220** (2026-11-19: confirmed in an independent random set, every LRG bin and BGS) fails for LRG bin 2 (PTE down to 5e-8) and the f220 random
  stacks are negative in all five samples. Interpreted as survey selection correlating with
  Galactic dust; not tested. The measurement is data minus random.
- **Routes compared at one beam (2026-11-19):** agree for LRG bins 1, 3, 4 against the fiducial map; LRG bin 2
  (0.69–0.81) and BGS (0.68–0.72) low. Before that: Single-frequency y over the fiducial y map: 0.77–1.13
  with the tapered maps (1.88′), 0.53–0.86 with the f090 beam (2.07′); the y maps are at 1.6′.
- **The y-map family disagrees** by 5–16 times the fiducial error per bin (LRG bin 1).
- **BGS**: the tSZ + dust model does not fit (dust index at the edge of the grid).
- A1 (night beam for day+night coadds): holds at f090 (0.4%), matters at f220 inner bins (T8),
  open at f150. A2 (passbands of the ACT+Planck coadds; `rj` convention not cross-checked).
- "cb1.6" maps are not at 1.6′: effective FWHM 1.88′ with the default taper (the taper is in the
  tag; the actual beam is in each map's `_beam.txt`).
- The Appendix C reference script multiplies the dust spectrum by dB/dT where the published
  equation divides (`docs/tsz_decisions.md`, S7). Not edited; reported to the user.
- SimulationStacker: the `tau` path carries the same nominal-pixel-area factor f (0.03–0.74%), by
  reading only; the 2D map cache does not record the beam. Nothing changed.
- NVSS: the raw table has 37,184 more rows than the listing used; fractions change by under 0.1%.
- No CIGALE-specific BGS randoms; BGS field selections verified by rule only.
- The CAP amplitude on the spectroscopic bin 1 is 0.75–0.85 of the published photometric pz1 one. **Withdrawn
  (2026-11-21):** the reference file has unknown origin and the Zenodo figure files have identical columns
  (`docs/tsz_amplitude_checks.md`, section 4); the pipeline's amplitude is instead verified on clusters (0.97–1.00).
- **LRG bin 2's tSZ/kSZ temperature is estimator dependent** (its kSZ profile falls to zero beyond about 4′): not
  to be quoted.
- **Generalised least squares amplitudes over strongly correlated bins can fall outside the per-bin ratios**
  (0.03 against a sum ratio of 0.98 on clusters, 24 K map): quote sum ratios next to them. At 5′ (2026-11-22) the
  amplitudes against simulations are 0.25–0.55 where the sums are 0.2–1.3: the profiles differ in shape.
- **The six-band fit with a free CMB term** (`six_cmb`) has a second (β, T_d) minimum and ends at the T_d = 60 K
  bound for LRG bin 2 and BGS; its y for LRG bin 2 depends on the bound.
- **The data stack excludes galaxies near ACT clusters** (6′ holes in both masks at 88% of the DR5 clusters, and
  ThumbStack's drop of objects with masked pixels inside 6.34′); every data-against-simulation comparison before
  2026-11-23 used unmasked simulated samples. Measured effect on the simulated y: −3% to −12% (v2 filter, lensing
  refitted); on τ under 1%.
- **Two labelling warnings left in `tsz_mass_tail_summary.py`**: the tapered-map rows compare an effective 1.88′
  beam with 1.6′ simulations (README only), and failed variants are not named per row.
- **Two CSV tables still misparse** (unquoted JSON fields, written by `tsz_ksz_ratio.py`):
  `$TSZ/ksz_ratio/sims_lensfit/ksz_ratio_sims_lensfit_lensfit.csv` and `.../sims_vel/ksz_ratio_sims_vel_lensfit.csv`;
  their `.md` copies are right. Not fixed.

## Waiting on the user

Nothing is blocked in the sense of a broken job, but these choices are the user's and are open
(labels and evidence in `docs/tsz_decisions.md`). Where an alternative is cheap, both are carried.

- **Route S time (D5):** night or day+night. Both carried; the fitted y agrees within errors; night
  has the exact beam.
- **Route S data (D6):** ACT+Planck or ACT only. Both carried; they differ in the outer bins; which
  is unbiased is not established.
- **Which y map (D2):** nine carried; the family spread is 5–16 times the fiducial error per bin.
- **Selection and mask (D1):** keep the kSZ objects and mask, or test the 10–15′ source and cluster
  masking of 2608.00164 and 2609.08939 (T13, T14).
- **Radio catalogue (U5):** NVSS, "may revisit"; VLASS is the alternative.
- **The Appendix C dust convention (S7):** the reference script multiplies by dB/dT where the
  published equation divides; whether this affects Figure 15 / Appendix C of arXiv:2502.08850 is
  for the user.
- **The HOD parameters (U33):** Yuan et al. 2024 (arXiv:2306.06314) proposed for LRG bins 1–4, as published and
  with one mass offset fitted to the lensing; none for BGS; a newer DR1/DR2 HOD (arXiv:2606.28559) was not opened.
- **The primary CMB in the six-band fit (S56):** through the covariance only, or a free blackbody term per
  aperture. Both carried; LRG bins 2 and 3 come out at 0.5 or 0.8 of the simulations depending on it.
- **The mean-velocity convention for sub-sample kSZ stacks (S34)**, the lensing-fit radius convention (S41) and the
  file holding the published CAP profile (S48): open since 2026-11-19/21.
- **Go-ahead** for every item under "Next".

## Jobs (all interactive QOS, 1 node, account `desi`)

| Job | What | State |
|---|---|---|
| 61077037 | smoke test | COMPLETED 0:0, 00:01:42 |
| 61077078 | LRG bin 1 filtering (data, random, CAP) | COMPLETED 0:0, 00:21:08 |
| 61077614 | BGS filtering (data, random) | COMPLETED 0:0, 00:57:01 |
| 61079144 | remaining randoms, stacks, summaries, Phase 0a | COMPLETED 0:0, 01:07:18 |
| 61080944 | CAP cross-check stack and summary | COMPLETED 0:0, 00:01:05 |
| 61084954 | T7/T8/T9 filtering, LRG bin 1 and BGS | COMPLETED 0:0, 01:09:08 |
| 61086566 | T7–T9 and T15 stacks and comparisons, pilot recheck | COMPLETED 0:0, 00:39:32 |
| 61088666 | common-beam smoke test (one map) | COMPLETED 0:0, 00:00:41 |
| 61088773 | common-beam maps (9 + 2) and bright-source validation | COMPLETED 0:0, 00:03:04 |
| 61094823 | Phase 1 data filtering, LRG bins 1–4 and BGS, 4 nodes | COMPLETED 0:0, 01:15:23 |
| 61098529 | Phase 1 random-position filtering, 4 nodes | COMPLETED 0:0, 01:20:22 |
| 61108180 | Phase 1 stacks and summary | COMPLETED 0:0, 00:20:05 |
| 61449266 | tSZ on the HSC lensing galaxies: all stages | COMPLETED 0:0, 00:29:16 |
| 61450704 | the same: BGS selection, summary, figures (after the review) | COMPLETED 0:0, 00:05:35 |
| 61486222, 61490032 | copy of the DES Y3 working set to CFS m4031 and its checksums | TIMEOUT (copy done), COMPLETED 0:0 |
| 61501297, 61501360 | DES pair tables: smoke test and timing | COMPLETED 0:0 |
| 61502167 | DES pair tables, production (DESIxHSC-Lensing `des-lensing`) | COMPLETED 0:0, 00:06:48 |
| 61502589 | tSZ on the DES lensing galaxies: all stages | COMPLETED 0:0, 00:29:29 |
| 61503858 | kSZ selection stacks: the selection did not act (wrapper undone by a reload); outputs trashed | COMPLETED 0:0, 00:34:41 |
| 61505638 | kSZ selection stacks, fixed (DES and HSC; no-selection check) | COMPLETED 0:0, 00:20:03 |
| 61606919 | y maps reconvolved and filtered (data, random-s1) | COMPLETED 0:0, 01:24:41 |
| 61614227 | y-map stacks, summary, Phase 1 reproduction check | COMPLETED 0:0, 00:09:17 |
| 61607221 (debug) | random-s2 draw and smoke test of its filtering | COMPLETED 0:0, 00:16:05 |
| 61607222 (regular, 4 nodes) | random-s2 filtering: LRG written; BGS out of memory at 88 GB per step | FAILED 1:0, 02:11:05 |
| 61617454 (regular, 5 nodes) | random-s2 filtering, BGS, 230 GB per step | COMPLETED 0:0, 01:01:19 |
| 61614634 | kSZ mass-third stacks, checks, joint resampling | COMPLETED 0:0, 00:51:26 |
| 61619405 | LRG selections, stacks and summary with random-s1+s2 | COMPLETED 0:0, about 21 min |
| 61621674 | BGS selections and stack, summary, ratio on random-s1+s2 | COMPLETED 0:0, about 28 min |
| 61718116 | 24 FLAMINGO y and τ fields (SimulationStacker `tsz`) | COMPLETED 0:0, 01:02:40 |
| 61720955 | TNG300-1 and Illustris-1 y and τ fields | COMPLETED 0:0, about 1 h 24 |
| 61723277 | 18 simulation stacks and checks | COMPLETED 0:0, about 6 min |
| 61743824 | Lensing density fits, first run (superseded) | COMPLETED 0:0, about 15 min |
| 61744580 | 18 kSZ fields | COMPLETED 0:0, 01:06:34 |
| 61746815 | Lensing density fits (rerun) and calibrated y, τ, kSZ stacks | COMPLETED 0:0, about 36 min |
| 61762167, 61762446 | Simulated y against the halo catalogue (the second after review fixes) | COMPLETED 0:0, 2 min each |
| 61762339, 61762974 | Cluster known answer: catalogue, filtering, model, comparison; then model and comparison with one more variant | COMPLETED 0:0, 6 and 4 min |
| 61770110 | Velocity stacks, first attempt: the probe failed on an odd mesh size after 0.8 min; nothing written | FAILED 2:0 |
| 61771397 | Velocity stacks (18), after the fix | COMPLETED 0:0, 25 min |
| 61772564 | Comparison with all velocity-based τ sources | COMPLETED 0:0 |
| 61784283 | Planck 353/545/857 GHz on the ACT geometry, with validation | COMPLETED 0:0, 00:08:20 |
| 61784385 | Eight 5′ common-beam maps; CAP filtering of four maps at the data positions | COMPLETED 0:0, 01:05:11 |
| 61784412 (regular, 4 nodes) | CAP filtering: the random positions and the other four maps | COMPLETED 0:0, 01:09:00 |
| 61791730 | 5′ CAP stacks and the six-band fit | COMPLETED 0:0, 00:04:34 |
| 61791771 | Simulated 5′ CAP stacks (18) and their consistency check | COMPLETED 0:0, 00:13:17 |
| 61799707 | Mass-tail test: lensing fits of the sample variants (16 simulations) | COMPLETED 0:0, 00:33:32 |
| 61800817 | Refit of the M500c-cap variants; LRG variant stacks | COMPLETED 0:0, 00:39:26 |
| 61802662 | Cluster-removal selections and tSZ stacks | COMPLETED 0:0, 00:09:42 |
| 61802935 | Cluster-removal kSZ (driver and offline) and summary | COMPLETED 0:0, 00:59:05 |
| 61805143 | BGS variant stacks | COMPLETED 0:0, 00:29:39 |
| 61806206 | Mask-variant fits and LRG stacks | COMPLETED 0:0, 00:49:24 |
| 61861524 | BGS mask-variant stacks | COMPLETED 0:0, 00:28:06 |

## Commits on `tsz` (ThumbStack_kSZ)

- `ae1ee40` Add the tSZ plan, the decision tests and the status file
- `2ca160f` Add the tSZ per-object filtering driver
- `c07b6e4` Add the offline tSZ stacking, the multi-frequency SED fits and the pilot summary
- `738ef94` Add the day-against-night beam check of the v2 filter's point-source response
- `33f614b` Update the tSZ status: build, smoke test and LRG filtering done
- `032f6a2` Add the deprojected y maps to the random-position configs and the pilot's finishing launcher
- `960ef3d` Add the tSZ pilot results, the CAP cross-check config and the decision-test results
- `10ed0c9` Add the filtering configs of decision tests T7, T8 and T9
- `c0e9cdf`, `f02559a` status updates
- `9932ea5` Add sub-sample selections, map and sample comparisons and point-source nulling to the tSZ stacking
- `bdfbc90` Add the NVSS cross-match and the sub-sample selection files for the tSZ stacks
- `9567e03` Add the common-beam reconvolution of the single-frequency maps and the tests-stack launcher
- `ebb38ac` status update
- `eba6b6a` Add the results of decision tests T7, T8, T9 and T15
- `d15f375` Add the Phase 1 filtering configs and let the filter launcher use several nodes
- `60f8945` status update
- `3eca342` Make the common-beam bright-source validation robust to non-flat backgrounds
- `07b47cf` Add the Phase 1 stack configs, per-variant fits, random-corrected selections and the summary tables
- `2e9c4b7` status update
- `3c2b391` List the Phase 1 random catalogues of LRG bins 2-4 in the selections config
- `5a1e82b` status update
- `43fe828` Add the tSZ Phase 1 results
- `7376e0d` status update
- `024481d` Add the tSZ decision log to the branch
- `36e3aa0` Add the tSZ design briefs of the pilot and Phase 1
- `775f7ca` Point the tSZ docs at the committed decision log and design briefs
- 2026-11-16/17: `8aa05c7`, `60d30c2`, `68c2054`, `b40d582`, `718282c`, `188c8b9`, `e5707a6` (pointer file, HSC and DES lensing galaxies, literature review; `git log`)
- `3aac3e2` Add the y maps reconvolved to the single-frequency common beams and the like-for-like route comparison
- `ac3d948` Add the tSZ/kSZ ratio in stellar-mass thirds
- 2026-11-19, after those: the larger random set and union stacks, then the results doc with this status update (`git log`)
- 2026-11-20/22: `4e4703a`, `9950437`, `c398a0a`, `37bc498` (simulation comparisons, cluster check, velocity sources) with their results docs; `b2b48aa` the data side of the mass-tail test; `720037a` the Planck-anchored dust test and the comparison with simulations at 5′ (`git log`)

- 2026-11-23/24 (follow-up work, in order): `8947ed4`, `8d87280`, `33a4729`, `f6b83f9`, `0b5499a`, `f9da857`, `8e24e3b`, `64db62a`, `4815007`, `3358a96`, `cbad840`, `2191813`, `a28c917`, `06e64fb`, `c80bb71`, `674a886`, `33ac112`, `0061d28`, then the wide-aperture results with this status update (`git log`); units and contents in the table of the block "Follow-up work in progress" above

## Commits on `tsz` (SimulationStacker)

- `ca78349` Add the units test of the v2 filter on simulated tSZ maps
- `765fb20` Add the simulated tSZ and tau stacks for the tSZ/kSZ ratio
- `91c5af7` Calibrate the simulated samples on the lensing and add a simulated kSZ estimator
- `1d82891` Add a check of the simulated Compton-y against the FLAMINGO halo catalogue and the observed Y-M relation
- `6ecbaec` Add velocity variants to the simulated kSZ estimator
- `26520ec` Add 5′ CAP (diskring) stacks of the simulated y and tau maps for the Planck-anchored comparison
- `a53d2d6` Add the mass-tail test of the simulated samples (variants, the data's cluster mask, cluster removal)
- 2026-11-23/24 (follow-up work): `2a7b8f8` (hole filter), `5b73916` (HOD variants, hole restack and summary), `34e8d8f` (central-hole CAP, wide-aperture restack), `c541d36` (wide-aperture cluster-mask variants)
