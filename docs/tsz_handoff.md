# tSZ project: handoff for a new session

*Written 2026-11-29 by the session that ran the follow-up work of 2026-11-23/24 and wrote the summary and the gaps
assessment. For an agent starting with no context. It tells you where everything is, what is established, the four pieces
of work to do next in priority order, what is still the user's decision, and what went wrong before so you do not repeat
it. Every number of the measurement is provisional; nothing here replaces the documents it points to.*

**How you are expected to work.** The user's global and repository `CLAUDE.md` files bind you: read them first. In
particular: bring clarifying questions and a plan and wait for approval before any edit; you are not in a delegated
(unattended) session unless the user says so; commits by file name only, after a code review, and attended commits wait for
the user; never `rm` (move to the trash on the same filesystem); never modify data files; one interactive SLURM slot, with
work inside `srun`; no pushes. The previous session worked as an orchestrator, with Opus subagents writing and testing code
and a code-reviewer pass before each commit; ask the user whether they want the same arrangement.

---

## 1. Read these, in this order

1. This file.
2. `docs/tsz_paper_gaps.md` (this checkout): what the measurement needs to become a paper, the two hard problems
   (foregrounds; the mass distribution of the sample), the other papers, the work list. The four tasks below come from it.
3. `docs/tsz_project_summary.md` (this checkout): the whole project as one paper-shaped document. Read the abstract and
   the summary box at the top of each section, then sections 3 (methods), 5.3 (the central component), 5.4 (the mock sample),
   5.5 (dust) and 5.6 (wide apertures). Its Appendix B lists every code name; Appendix A the open decisions.
4. In the `tsz` worktree (section 2): `docs/STATUS.md`, first block ("Follow-up work in progress"): units of code, commits,
   jobs, output folders; then `docs/tsz_decisions.md`, entries U34–U45 and S66–S88.
5. As needed, the four results documents in the `tsz` worktree's `docs/`: `tsz_hole_filter_results.md`,
   `tsz_mass_differential_results.md`, `tsz_followup_checks.md`, `tsz_wide_hole_results.md`.
6. `scratch/tsz_paper_gaps/estimates.md` (this checkout, git-ignored): six exploratory estimates with their scripts; the
   starting point of tasks 2 and 3. The notes on the three public papers and on external datasets are in the same folder.

## 2. Where everything is

| What | Where | Branch, state on 2026-11-29 |
|---|---|---|
| Main checkout (documents only for this project) | `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ` | `main`, `7982285`, clean. Shared with other sessions |
| tSZ data-side code, configs, tests, results documents | `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz` | `tsz`, `b8caa0b`, clean |
| Simulation-side code | `/global/u2/r/rhliu/projects/SimulationStacker-tsz` | `tsz`, `c541d36`, clean |
| Lensing (lensing v2.1, HSC Y3) | `/global/u2/r/rhliu/projects/DESIxHSC-Lensing` | `main`; shared with other sessions, which commit there (our units: `e9db4cc`, `7a9afdf`) |
| All tSZ outputs (`$TSZ`) | `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI` | scratch: purged periodically, never overwrite |
| Lensing products in stellar-mass bins and dust groups | `/pscratch/sd/r/rhliu/projects/Weak_lensing/hsc/products/spec_Y3_v2.1_masspct_rows/`, `spec_Y3_v2.1_dustsplit_rows/` | |
| Job logs | `/pscratch/sd/r/rhliu/logs/` | |

Environments (shells are non-interactive: activate explicitly, then check `which python`):
- Data side (`ThumbStack_kSZ-tsz`): `module load python; eval "$(conda shell.bash hook)"; conda activate rhliu_tSZ`.
  Tests: `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/ -q` (about 840 tests, 10–13 minutes).
- Simulation side and lensing: `source /global/common/software/desi/users/adematti/cosmodesi_environment.sh dr1` then
  `source ~/myenvs/cosmodesi_dr1/bin/activate`. Simulation tests: `python -m pytest tests/ -q` (about 526 tests, 16 minutes).

Terminology the user requires in every document, report and caption: "the v2 filter (`DSigma_lensing`)", "the central-hole
v2 filter (`DSigma_lensing_hole`)", "the CAP (`diskring`)", "the central-hole CAP (`diskring_hole`)", "lensing v2.1"; never a
bare "v2", never "paper filter", "default filter" or "old filter". Canadian English.

## 3. The state of the measurement in one page

Samples: DESI Y3 spectroscopic LRG in four redshift bins (LRG 1–4) and BGS, stacked on ACT DR6 maps with the filter,
galaxies and mask of the f_gas paper's kSZ and lensing. Simulations: three FLAMINGO runs and TNG300-1, with mock galaxy
samples fitted to the lensing. All sums are over the six lensing bins with centres R0 ≥ 2.875′.

- **Detection:** 7.0–14.3σ per sample with the v2 filter (plain-sum signal-to-noise).
- **With the v2 filter** the data's y is 0.30–0.45 of the standard lensing-calibrated mock sample in LRG 1–3; the kSZ
  optical depth τ agrees for LRG 1 and is low at about 2σ for LRG 3.
- **The central hole.** The 1.96′ hole is about R500c of the hosts that dominate y (0.76 Mpc at z = 0.5), so "inside the
  hole" is most of the halo. For LRG 1 the part the hole removes is at 0.23 ± 0.02 of the simulation in y and 0.87 ± 0.14 in
  τ; in LRG 3 both are low. Outside the hole LRG 1 is at 0.54 ± 0.04 of the standard sample and 0.54–0.95 over the
  lensing-consistent samples of three FLAMINGO runs. The data keep more y outside the hole (0.669 ± 0.019) than any
  simulated sample (0.28–0.52).
- **Six stellar-mass bins.** The offset model data = α × simulation − c is rejected for LRG 1; data over simulation is a
  step (0.14–0.20 below the 60th percentile, 0.53–0.58 above), and the lensing shows that the standard mock sample's mass
  dependence is itself wrong. No mock sample fits the six-bin lensing bin by bin.
- **Wide apertures, 5–15′**, at ACT resolution with no dust model and a like-for-like cluster mask: LRG 1 at 0.88–1.18 of
  the simulations (1.02–1.43 with the hole), errors about 0.2, on the 16.5% of objects that survive the mask at that reach.
- **Dust.** No dust test raises the LRG y by more than about 20%. The two y maps differ by 4–5σ at 5–15′.
- **BGS** carries a negative central component on the fiducial y map, and its standard mock sample is excluded by the
  lensing.
- **Exploratory, not reviewed** (`scratch/tsz_paper_gaps/estimates.md`): with dust alone, no dust index from 0 to 3.5 brings
  the inner y of any sample up to the standard sample; outside the hole the modelled foreground uncertainty is about 15%;
  the fraction of mock galaxies in hosts above 10^14.3 M☉ varies by a factor of up to 46 between mock samples that fit the
  lensing, and those galaxies carry 1–43% of the y.

What this means for a paper: every headline number is either exposed to foregrounds (inside the hole) or depends on the
mock sample (outside it). The four tasks below attack exactly those two exposures.

---

## 4. The work, in priority order

Each task needs its own questions-and-plan round with the user. None of them changes a production product; all new outputs
go to new folders under `$TSZ`, all new code to the `tsz` worktrees with tests and a code review.

### Task 1. A posterior on the mock sample (highest impact)

**Goal.** Replace "a handful of mock variants spanning 0.54–0.95" by a predicted y with an error, from mock samples that
fit the lensing in each of the six stellar-mass bins.

**Suggested first pass: reweight the simulated galaxies that already exist.** The form of the freedom is the user's
decision (section 5, decision 1); reweighting is my suggestion because it needs no new stacks. Do not treat any result as
final before the user has approved the prior.

**Inputs.**
- Per-galaxy simulation files: `$TSZ/sims/hole/per_halo/{LRG_z1,LRG_z2,LRG_z34,BGS}/{simulation}.npz` with a `.json`
  describing every column. For each simulated galaxy in the union of all variants (944,575 for LRG 1 in FLAMINGO L1_m9):
  `y` and `tau` of shape (N, 3 filters, 9 bins) for the v2 filter and the two hole filters, `ds` (N, 9) the lensing under
  the v2 filter, `mstar`, `is_central`, host masses (`host_fof`, `host_m200c`, `host_m500c`, `host_m500c_msun`), positions,
  and per variant `member__<name>`, `weight__<name>`, `proxy__<name>`. The 5–15′ equivalents are in
  `$TSZ/sims/wide_hole/per_halo/` (rows aligned with the above) and the wide-mask memberships in
  `$TSZ/sims/wide_hole/widemask/`.
- Data: the six-bin tSZ and kSZ joint stacks (`$TSZ/stacks/massdiff_{sample}_{filter}/`, `$TSZ/massdiff/ksz/`; reader
  `desi/spec_Y3/tsz_joint_io.py`) and the six-bin lensing with its joint covariance
  (`…/spec_Y3_v2.1_masspct_rows/mass_bins/mstar-pct*/` and `joint_cov/jkcov_{LRG_bin1..4,BGS_bin0}.fits`).
- The existing fit machinery, including the unit conversion between the data's lensing (comoving M☉/pc²) and the simulated
  one: `desi/spec_Y3/tsz_mass_differential_full.py` and its config `configs/tsz/mass_differential_full.yaml`.

**Method sketch.** A parametrised weight per simulated galaxy as a function of host mass, central or satellite, and stellar
mass; stellar-mass bins defined on the weighted sample as the data's percentiles are; fit to the six-bin lensing with the
joint covariance (Hartlap factor); sample the posterior; propagate to y and τ under the three filters, per bin and for
the full sample.

**Checks that show it worked.** (1) With weights equal to an existing variant's membership the code reproduces the
numbers in `$TSZ/sims/hole/summary/` exactly. (2) A recovery test: reweight towards a known variant and recover it. (3) The
posterior-predictive lensing fits the six bins (the current samples do not). (4) The result is shown for at least two
priors.

**Limits to state.** Reweighting can only redistribute galaxies that some variant already selected; the lensing errors in
the two lowest stellar-mass bins are 13–33%; LRG 4 has no lensing-calibrated sample; the BGS six-bin lensing is
provisional (its radial grid is off by 5–24%).

### Task 2. A reviewed bound on the foreground inside the hole

**Goal.** Turn the exploratory dust-index scan and three-component solve into an analysis that can be quoted: for stated
families of foreground spectra, how high can the y inside the hole be, per sample?

**Starting point.** `scratch/tsz_paper_gaps/est2_three_component.py` and `est6_beta_scan.py` (read `estimates.md`,
Estimates 2 and 6, including their stated limits). They work on six-bin sums with zero or one degree of freedom and a fixed
dust spectrum.

**What to add.** Per radial bin instead of sums; the full band covariance from the joint jackknife
(`$TSZ/hole/compare/joint_jk/{sample}.npz`, loaded with `tsz_hole_compare.py`'s `load_joint`); the model family scanned:
dust index and temperature, an index that differs inside and outside, a CMB-like term common to the three bands, a radio
power law with a free index; the band responses from `desi/spec_Y3/tsz_sed.py`; the six-band dust spectra from
`$TSZ/planck_dust/fit_summary.csv`.

**Checks.** Reproduce the documented three-band values first (the exploratory scripts do); report the χ² each model
assigns; show which models the bands can and cannot tell apart.

**Two known traps.** The three bands are at a 1.88′ beam while the y maps and the simulations are at 1.6′: a central
source leaks 0.095 of its response past the 1.96′ hole at 1.88′ against 0.040 at 1.6′, so any band-against-simulation
number under the hole carries a beam mismatch. And a 27 × 27 jackknife covariance from 100 patches is too poorly
conditioned to invert (condition number about 2 × 10⁷; decision S78): work per block or raise the number of patches.

**What it cannot do.** Bound a spectrum outside the families scanned, or emission as extended as the halo. Say so.

### Task 3. The cluster-membership fraction

**Goal.** Measure the part of the mass distribution that sets y: the fraction of the stacked galaxies that are members of,
or projected within, clusters above about 1–2 × 10¹⁴ M☉, in the data and in each mock sample with the same definition.

**Needs the user's approval first** (section 5, decision 2): it uses an external public catalogue. The candidate is Wen &
Han 2024 (arXiv:2404.02002), built on the DESI Legacy Surveys; its download page was named in the paper but has not been
opened. Details and alternatives: `scratch/tsz_paper_gaps/notes_external_data.md`. Store any download under a new folder
and treat it as read-only.

**What makes it hard.** The data are already masked around ACT clusters, so count on the stacked objects and give the mock
the same mask; richness-mass scatter (0.2 dex); projection and photometric cluster redshifts; miscentring. The mock needs a
richness drawn with scatter, the same projected radius and redshift window, and the same completeness. The simulation code
already finds galaxies near massive clusters for the cluster-mask variants (`SimSetup.mask_exclude` in
`scripts/tsz/tail_test.py`; the wide-mask stage of `scripts/tsz/wide_hole_restack.py`): reuse it.

**Why it is worth it** (Estimate 4, exploratory): across mock samples that fit the LRG 1 lensing, the fraction of galaxies
above 10^13.5 M☉ changes by 5%, the fraction above 10^14.3 M☉ by a factor of up to 46.

**Use.** A measured fraction with a jackknife error per sample; which mock samples it excludes; then a second constraint in
task 1.

### Task 4. Two cheap checks of the 5–15′ result

**(a) Do the 16.5% of objects kept at 5–15′ behave like the full sample at 1–6′?** The recovery of LRG 1 at 5–15′ mixes
scale with object selection. Build a selection of the objects kept at 5–15′ (the last-aperture mask flag in
`$TSZ/spec_Y3_diskring_r5-15-n6/nilc-fid/kszmask/data/full_no_src_with_cluster_mask/{catalogue}/diskring_filtering.npz`;
rows are catalogue rows), stack it with the v2 filter and the central-hole v2 filter from the existing per-object files
(`desi/spec_Y3/tsz_stack.py`; row-aligned selection files as `make_tsz_extra_selections.py` writes), and compare with the
simulated wide-mask members evaluated at 1–6′ from the per-galaxy files. Random positions at 5–15′ exist for one random set
only; decide with the user which random correction to use. Under an hour of compute.

**(b) What is the difference between the two y maps at 5–15′?** The CIB-deprojected y exceeds the fiducial y by 4–5σ in
every LRG bin, zero at 5′ and jumping at 7′ at the same angle in every redshift bin. The wide-aperture results document
reports that the random-position stacks barely differ between the maps; confirm that from the tables, then characterise the
difference in differential annuli and against redshift. A feature at fixed angle across redshift points to how the maps are
built and not to the haloes.

### Backlog, in rough order

- The radio-clean test with the wider criterion of Moore et al. 2026 (no NVSS source anywhere in the aperture), and a
  radio-clean sample in the simulations. Our present cut (within 1′) lowers the hole-filter y; theirs raises y.
- Stacks of radio survey cutouts (VLASS, FIRST) and of far-infrared maps (Herschel, a few per cent of the sample) on the
  galaxies: external data, user approval needed.
- A hole-radius scan with four radii of y, 220 GHz and τ.
- The result in physical units: Y inside and outside about R500c against lensing mass.
- The choice of y map, with the spread of the map family as a systematic.
- An independent reproduction of the headline numbers.

---

## 5. Decisions that are the user's and are still open

Do not settle these yourself; raise them with your plan.

1. **How the mock sample may vary** (task 1): reweighting under which prior, an HOD with a free satellite fraction, or
   abundance matching with a mass-dependent scatter.
2. **Whether to bring in external public data**, and in what order (task 3; the radio and far-infrared stacks).
3. **The exact BGS lensing in six stellar-mass bins**: about 410 GB of new tables on scratch, not written without approval.
4. **Scope and paper type**: the proposal is LRG 1 and LRG 3 as the headline, the others with caveats, and a measurement
   with an anatomy of its systematics.
5. Older ones, listed in the summary's Appendix A: which mean velocity is removed for subsample kSZ stacks; the BGS
   production velocity zeroing (it changes the BGS kSZ by 10.2% ± 2.8%); which y map to quote; the CMB term of the six-band
   fit.

## 6. What is reviewed and what is not

- Reviewed (code review before commit, tests): every unit of code on the three `tsz`/`main` branches listed in
  `docs/STATUS.md` of the `tsz` worktree.
- Checked against the output tables but not code-reviewed: the results documents and the summary (documents).
- Exploratory, unreviewed, uncommitted: everything in `scratch/tsz_paper_gaps/` and the numbers that
  `docs/tsz_paper_gaps.md` takes from it. The digests of the three public papers there paraphrase the papers: check the
  paper before anything enters a draft.
- Not reproduced independently: all of it.

## 7. Things that went wrong before

**Science and data.**
- **The cluster mask depends on the filter's reach.** An object is kept only if no masked pixel lies within the filter's
  outermost radius. The simulated samples with the 1–6′ cluster mask are not usable at 5–15′ (their rings contain masked
  clusters); use the wide-mask samples there. Any new filter or aperture needs its own rule on both sides.
- **The two beams.** Bands at 1.88′, y maps and simulations at 1.6′ (task 2).
- **Per sample:** LRG 2's kSZ sum is unreliable; LRG 3's τ is low; LRG 4 has no lensing-calibrated sample; for BGS the
  standard mock sample is excluded by the lensing, the three-band fit fails, the six-bin lensing is provisional and the kSZ
  depends on the velocity zeroing.
- **"In y, not in τ" is LRG 1 only.** Do not write it for "the LRGs".
- **Errors.** Use the patch jackknife, joint across whatever enters a ratio or a fit, with the Hartlap factor on every
  inverse; the object bootstrap underestimates the tSZ errors by up to 40%.
- **Surprising results are bugs until shown otherwise.** Twice a first reading had to be withdrawn (a "dust bias of
  50–90%" that was halo mass; an offset "flat with radius" that was not, once the covariance was joint). Check units,
  h-factors, binning and a known answer first.
- **Lensing units:** ΔΣ is comoving M☉/pc² on both sides; the conversion is checked in the mass-differential code.

**Mechanics.**
- `salloc <command>` runs the command on the login node; only `srun` steps run on the compute node.
- A background `salloc` dies at two hours: keep allocations under 1 h 50.
- Do not edit a launcher script, `thumbstack.py` or a driver while a job started from that worktree is running.
- The shell hook blocks `find` and `du` when the path is a shell variable: use literal paths. `sleep` is blocked: rely on
  the completion notice of a background task.
- Output tables often start with `#` comment lines (`comment="#"` in pandas).
- Outputs are never overwritten: new tags, new folders; superseded files of your own go to the scratch trash with the
  path mirrored, and every move is listed in your report.
- The lensing repository's `main` and this checkout are shared: commit only your own files by name, and check
  `git status` first.
