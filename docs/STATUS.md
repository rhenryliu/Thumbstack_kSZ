# tSZ work: status

*Edited only by the orchestrating session, after every milestone. A fresh session should be able
to resume from this file alone. Last update: 2026-11-09, milestone M1 (set-up) done, M2 (build)
running.*

## Scope of the current run

Delegated, unattended. **Phase 0 of `docs/tsz_plan.md` only** (0a: mean-ΔT restack of the hILC
filtering; 0b: the pilot on route N and route S), plus the simulation units test of Phase 2. Stop
when the pilot results and `docs/tsz_decision_tests.md` are ready for review. Stop early only if a
check fails that cannot be explained: the Gaussian known-answer test, the random-position null, the
pytest suites, or a non-empty diff to existing files.

## Where everything is

| What | Where |
|---|---|
| Code (this repo), branch `tsz` | `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz` (worktree of `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ`) |
| SimulationStacker, branch `tsz` | `/global/u2/r/rhliu/projects/SimulationStacker-tsz` |
| Paper-state tags (local, not pushed) | `pre-tsz-20261109` on `main` of ThumbStack_kSZ (55f1fc0), SimulationStacker (85ae8ed), DESIxHSC-Lensing (390b133) |
| Plan | `docs/tsz_plan.md` (this branch) |
| Decision tests | `docs/tsz_decision_tests.md` (this branch) |
| Decision log (pilot default / informed) | `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ/NOTES/decisions.md` (git-ignored, main checkout) |
| Design and interfaces given to subagents | `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ/NOTES/tsz/design.md` |
| Earlier subagent reports, paper texts | `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ/NOTES/tsz/reports/` |
| Outputs | `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/` |
| Logs | `/pscratch/sd/r/rhliu/logs/` |

Environment for this repo: `module load python; eval "$(conda shell.bash hook)"; conda activate rhliu_tSZ`
(python must be `/global/homes/r/rhliu/.conda/envs/rhliu_tSZ/bin/python`). Plain
`conda activate rhliu_tSZ` without the hook silently leaves NERSC's python active.
SimulationStacker: the cosmodesi DR1 venv.

## Rules in force

- New files only: zero diff to existing tracked files in every repo. Production kSZ scripts,
  configs and outputs are not touched.
- Commits on the `tsz` branches only, by the orchestrator after reviewing the diff (and a
  code-reviewer pass per unit). No pushes.
- Jobs: submitted and watched by the orchestrator only; account `desi`; one interactive slot;
  allocations under 1 h 50; at most 10 jobs in the session.
- Overwrites allowed only inside the tSZ output tree, temp-then-replace.

## Done

- **M1, set-up (2026-11-09).** Reports copied to `NOTES/tsz/reports/`; tags created; worktrees
  created; `NOTES/decisions.md` and `NOTES/tsz/design.md` written; plan moved to this branch.
  Baseline `python -m pytest tests/ -q` in `rhliu_tSZ`: 22 passed.

## Running

- **M2, build** (three Opus subagents, login node only, no jobs):
  - `pilot-driver`: `desi/spec_Y3/tsz_maps.py`, `make_tsz_stacks_yaml.py`, `configs/tsz/`,
    `slurm/tsz_pilot_*.sh`, `tests/test_tsz_driver.py`
  - `pilot-stack`: `desi/spec_Y3/tsz_stack.py`, `tsz_sed.py`, `tsz_pilot_summary.py`,
    `tests/test_tsz_stack.py`, `tests/test_tsz_sed.py`
  - `sim-units`: SimulationStacker `tests/test_tsz_dsigma_lensing_units.py`, `docs/tsz_units_test.md`
- SLURM jobs: none yet.

## Next

1. Review the three diffs; code-reviewer on each unit; commit on `tsz`.
2. M3, smoke test under one interactive allocation: 20,000 LRG z1 objects on `nilc-fid` and one
   single-frequency map; timing and memory; `.npz` readable by the stack module.
3. M4, pilot filtering (route N: 5 maps; route S: 3 maps; data and random positions; LRG z1 and
   BGS; `diskring` on `nilc-fid`), then Phase 0a restack, then offline stacks, SED fits, summary.
4. Write up the pilot results; finish `docs/tsz_decision_tests.md`; final report.

## Open issues

- A1: beam model for the daynight coadds (night beam files used as a working approximation).
- A2: passbands of the ACT+Planck coadds (ACT array passbands used; nominal frequencies as brackets).
- Random catalogues for the BGS CIGALE sample: to be confirmed by `pilot-driver`.

## Blocked (needs the user)

- Nothing.

## Commits on `tsz`

- none yet
