# tSZ work: status

*Edited only by the orchestrating session, after every milestone. A fresh session should be able
to resume from this file alone. Last update: 2026-11-10, decision tests T7–T9 and T15 done, common-beam maps made;
**the Phase 1 data filtering is running.***

## Scope

Phase 0 is complete (`docs/tsz_pilot_results.md`). On 2026-11-10 the user approved: decision tests
T7, T8 and T9; downloading NVSS for the radio split (T15; the catalogue choice may be revisited);
and Phase 1 of `docs/tsz_plan.md`. The run continues under the rules of the delegated Phase 0 run
(this is the session's assumption: the user gave the go-ahead without restating the mode). Stop
early only if a check fails that cannot be explained: a Gaussian known-answer test, a
random-position null, the pytest suites, or a non-empty diff to existing files.

The pilot defaults are still pilot defaults: in Phase 1 the cheap alternatives are run alongside
them, not chosen between. Design given to the Phase 1 builders:
`/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ/NOTES/tsz/design_phase1.md`.

## Read these first

| What | Where |
|---|---|
| Pilot results | `docs/tsz_pilot_results.md` |
| Tests that would inform the pilot defaults, with measured costs | `docs/tsz_decision_tests.md` |
| Plan | `docs/tsz_plan.md` |
| Decision log (pilot default / informed) | `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ/NOTES/decisions.md` (git-ignored, main checkout) |
| Design given to subagents; earlier reports; paper texts | `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ/NOTES/tsz/` |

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

Environment for this repo: `module load python; eval "$(conda shell.bash hook)"; conda activate rhliu_tSZ`
(python must be `/global/homes/r/rhliu/.conda/envs/rhliu_tSZ/bin/python`). Plain
`conda activate rhliu_tSZ` without the hook silently leaves NERSC's python active. Tests:
`OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/ -q` (95 passed). SimulationStacker: the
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

## Rules in force

- New files only: zero diff to existing tracked files in every repo
  (`git diff --diff-filter=M --stat pre-tsz-20261109` must be empty; it is). Production kSZ
  scripts, configs and outputs are not touched.
- Commits on the `tsz` branches only, by the orchestrator after reviewing the diff (and a
  code-reviewer pass per code unit). No pushes.
- Jobs: submitted and watched by the orchestrator only; account `desi`; one interactive slot;
  allocations under 1 h 50. The 10-job session cap was lifted by the user for this session.
- Overwrites allowed only inside `$TSZ`, temp-then-replace.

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

## Running

- **Phase 1 data filtering.** Job **61094823** (interactive, 4 nodes, `-t 01:35:00`), log
  `/pscratch/sd/r/rhliu/logs/tsz-phase1-data-20261110-085329.log`, per-map logs
  `tsz_filter_phase1_{LRG,BGS}_map{0..27}_61094823.log`: `configs/tsz/phase1_LRG.yaml` (LRG bins
  1–4) and `phase1_BGS.yaml`, 28 maps each, 16 steps at once, `-s` (maps already filtered are
  skipped). If it dies part-way, rerun the same lines (`git log -1 -- desi/spec_Y3/configs/tsz/phase1_LRG.yaml`
  for the commit; the command is in this session's log file header and below).
  `salloc -q interactive -C cpu -N 4 -t 01:35:00 -A desi -J tsz-phase1-data bash -c "(bash slurm/tsz_pilot_filter.sh -k 8 -c 64 -m 100 -s configs/tsz/phase1_LRG.yaml 0 .. 27) & (bash slurm/tsz_pilot_filter.sh -k 8 -c 64 -m 100 -s configs/tsz/phase1_BGS.yaml 0 .. 27) & wait"`
- `p1-commonbeam` (subagent, login node): interpreting the bright-source validation of the
  common-beam maps (flux out/in 0.957 where 1 is expected; core below the beam model).

Finished since the last update:

- **T7–T9 and T15 stacks and comparisons:** job 61086566, COMPLETED 0:0, 39 min 32 s. Pilot LRG
  stack reproduced exactly by the current code (9 of 9 files identical). Results in
  `docs/tsz_decision_tests.md` ("T7, T8, T9 and T15"), digests in `$TSZ/tests/digest/`.
  In short: T7 does not matter; T8 matters at f220 in the inner bins; T9 matters in the outer
  bins; a radio-clean cut biases the stack unless the same cut is applied to random positions and
  the difference is taken.
- **Common-beam maps:** smoke test job 61088666 (41 s; 34 s and 8.2 GB for one map), production
  and validation job 61088773 (COMPLETED 0:0, 3 min 04 s). Twelve maps in
  `$TSZ/maps/common_beam/` (the ten of `common_beam_pilot.yaml` and two f090 `map` coadds for the
  validation), each with a `_beam.txt` sidecar. Input and output agree in position (cross-correlation
  peak at zero lag in three boxes) and on large scales. Bright-source validation in
  `$TSZ/maps/common_beam/validation/`: night and daynight f090 profiles agree to better than 1%
  per bin inside 2′; flux out/in is 0.957 (expected 1) and the core is below the beam model, both
  under investigation.

## Next

1. Phase 1 random-position filtering, same form as the data job with
   `phase1_random_{LRG,BGS}.yaml` (the launcher draws the random catalogues of LRG bins 2–4 first).
2. Selection files for the new random catalogues (`python tsz_selections.py -p configs/tsz/selections_LRG.yaml`
   on a login node; it rewrites all LRG selections, check `n_keep` unchanged for the existing ones).
3. Phase 1 stack configs (`configs/tsz/stack_phase1_*.yaml`, still to be written): per sample, the
   28 maps at data and random positions; selections: all, `radio-clean_nvss_r1.0`, `field-NGC`,
   `field-SGC`, `des`, `nondes`, `mstar-bin{0,1,2}of3`; SED fits per variant (default, night, ACT
   only; native, `-cb1.6-t8400-11400`, `-cbf090`); nulling with each map's own beam. Then stacks,
   comparisons, summaries, and `docs/tsz_phase1_results.md`.

**Job cap:** lifted by the user for this session on 2026-11-10 ("the cap doesn't apply for this
session"). The other job rules stand: interactive first, one interactive slot, allocations under
1 h 50, account `desi`, only this session's jobs.

## Open issues

- **The foreground routes disagree** (26–37% for LRG bin 1, a factor of several for BGS), and the
  single-frequency fit returns a dust index too steep to be dust. Not attributed.
- A1: whether the day+night coadds carry the night beams. T6 bounds the error at up to 12.6% at
  $R_0 \ge 3'$ and 31% inside if they do not.
- A2: the passbands of the ACT+Planck coadds, and the passband convention (`rj` default against
  `intensity`), which is not cross-checked against published band centres.
- The Appendix C reference script (`~/projects/ThumbStack_new/scripts/ThumbStack_DustDeproject_zenodo.py`)
  multiplies the dust spectrum by dB/dT where the published equation divides
  (`NOTES/decisions.md`, S7). Not edited; reported to the user.
- No CIGALE-specific BGS randoms: the BGS null uses the general BGS randoms.
- SimulationStacker: the `tau` path multiplies by the same nominal pixel area, so the production
  kSZ predictions carry the same factor f (0.03–0.74%), by reading only; and the 2D map cache does
  not record the beam (`docs/tsz_units_test.md` there). Nothing changed.
- The CAP amplitude on the spectroscopic bin 1 is 0.75–0.85 of the published photometric pz1 one.

## Blocked (needs the user)

- Nothing.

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
| 61094823 | Phase 1 data filtering, LRG bins 1–4 and BGS, 4 nodes | running |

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
- (see `git log`) Add the Phase 1 filtering configs and let the filter launcher use several nodes

## Commits on `tsz` (SimulationStacker)

- `ca78349` Add the units test of the v2 filter on simulated tSZ maps
