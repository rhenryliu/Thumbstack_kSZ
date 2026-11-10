# tSZ work: status

*Edited only by the orchestrating session, after every milestone. A fresh session should be able
to resume from this file alone. Last update: 2026-11-10, Phase 0 complete, Phase 1 build committed; **the T7–T9
and T15 stacks are running.***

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

- **T7–T9 and T15 stacks and comparisons.** Job **61086566** (interactive, 1 node, `-t 01:45:00`),
  launcher `desi/spec_Y3/slurm/tsz_tests_stack.sh`, log
  `/pscratch/sd/r/rhliu/logs/tsz-tests-stack-20261110-053207.log`, per-step logs
  `tsz_{stack,compare}_tests_{T7T8T9_LRG_z1,T7T8T9_BGS,T15_LRG_z1,T15_BGS}_61086566.log` and
  `tsz_recheck_pilot_LRG_z1_61086566.log` (the pilot LRG stack redone with the current code; must be
  identical to the committed outputs). Outputs: `$TSZ/stacks/tests_*`, `$TSZ/tests/`,
  `$TSZ/stacks_recheck/`. Every step can be rerun on its own (commands in the launcher).

Finished since the last update:

- **T7/T8/T9 filtering:** job 61084954, COMPLETED 0:0, 1 h 09 min 08 s, 18 runs (nine alternative
  coadds on LRG bin 1 and BGS).
- **Phase 1 build**, three units, each read by the orchestrator and reviewed by a code-reviewer
  agent (no Critical findings; Warnings fixed before commit); suite at 192 passed:
  - `9932ea5` selections, comparisons and nulling in the stacking (`tsz_stack.py`,
    `tsz_compare.py`, `configs/tsz/stack_tests_*.yaml`)
  - `bdfbc90` NVSS and selections (`tsz_radio.py`, `tsz_selections.py`,
    `configs/tsz/selections_*.yaml`). NVSS from NRAO in `$TSZ/external/nvss/` (README with
    re-download commands and checksums). 106 selection files under
    `$TSZ/selections/{positions}/full_no_src_with_cluster_mask/{cat}/`, summary in
    `$TSZ/selections/summary/`. Match fractions within 1.0 / 2.1 / 2.7 / 6.34 arcmin: LRG bin 1
    8.0 / 21.9 / 31.8 / 85.1%, random positions 4.5 / 18.2 / 28.3 / 83.8% (Poisson for 52.3
    sources per square degree), so the cut is mostly chance alignment.
  - `9567e03` common-beam maps (`make_tsz_common_beam_maps.py`, `slurm/tsz_common_beam.sh`,
    `configs/tsz/common_beam_{pilot,validate}.yaml`, the `common_beam` key of `tsz_maps.py`). No
    map made yet. With the default taper (8400–11400) the "1.6 arcmin" output beam is 1.88 arcmin
    FWHM (tags carry the taper: `-cb1.6-t8400-11400`); the f090-beam target (`-cbf090`) needs no
    sharpening.

## Next

1. Read the T7–T9 and T15 results; write them into `docs/tsz_decision_tests.md`.
2. Common-beam maps: one-map smoke test, then the ten maps of `common_beam_pilot.yaml`, then
   `--validate` on `common_beam_validate.yaml` (commands in the launcher's header):
   `salloc -q interactive -C cpu -N 1 -t 00:30:00 -A desi -J tsz-cb-smoke bash desi/spec_Y3/slurm/tsz_common_beam.sh -k 1 -c 128 -m 100 desi/spec_Y3/configs/tsz/common_beam_pilot.yaml 0 > LOG 2>&1`
3. Phase 1 filtering: `DESIY3_LRG_z1..z4` and `DESIY3_BGS` on the full map set (route N: the
   pilot's five maps plus β = 1.2 and 1.8 at 10.7 K for `cib` and `cib-dbeta`; route S: the
   default trio and the T7–T9 alternatives that the tests do not show to be equivalent, native and
   common beam), data and random positions (random catalogues exist for every LRG bin under
   `spec_Y3_random/LRG_catalogues/`). About 9.6 node-minutes per map for the five samples; configs
   `configs/tsz/phase1_*.yaml` still to be written.
4. Phase 1 stacks: full samples, NGC/SGC, DES/non-DES, stellar-mass bins, radio selections;
   nulling; SED fits per variant. Write `docs/tsz_phase1_results.md`.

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
| 61086566 | T7–T9 and T15 stacks and comparisons, pilot recheck | running |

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

## Commits on `tsz` (SimulationStacker)

- `ca78349` Add the units test of the v2 filter on simulated tSZ maps
