# tSZ work: status

*Edited only by the orchestrating session, after every milestone. A fresh session should be able
to resume from this file alone. Last update: 2026-11-09, M2 (build) done and committed, M3 (smoke
test) running.*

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
| Outputs (`$TSZ`) | `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/` |
| Logs | `/pscratch/sd/r/rhliu/logs/` (`tsz-*.log`, `tsz_filter_*.log`) |

Environment for this repo: `module load python; eval "$(conda shell.bash hook)"; conda activate rhliu_tSZ`
(python must be `/global/homes/r/rhliu/.conda/envs/rhliu_tSZ/bin/python`). Plain
`conda activate rhliu_tSZ` without the hook silently leaves NERSC's python active. Run the tests
with `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/ -q` (91 passed at `c07b6e4`).
SimulationStacker: the cosmodesi DR1 venv; its full suite costs about an hour of login-node CPU.

## How to run things

- Filtering (per-object, one `.npz` per map and catalogue), inside an allocation:
  `salloc -q interactive -C cpu -N 1 -t HH:MM:SS -A desi -J NAME bash desi/spec_Y3/slurm/tsz_pilot_filter.sh [-k K] [-s] CONFIG IDX... > LOG 2>&1`
  (`CONFIG` in `desi/spec_Y3/configs/tsz/`, `IDX` the 0-based map indices; `-s` skips outputs that
  already match). Dry run on a login node: `python make_tsz_stacks_yaml.py -p CONFIG --dry-run`.
- Offline stacks: `python desi/spec_Y3/tsz_stack.py -p desi/spec_Y3/configs/tsz/stack_pilot_{LRG_z1,BGS}.yaml [--nproc P]` (in a job).
- Summary tables and figures: `python desi/spec_Y3/tsz_pilot_summary.py -p <same stack config>`.
- Phase 0a: from `$TSZ/hilc_meanT`, under `srun`:
  `python -u desi/spec_Y3/make_stacks_yaml.py -p desi/spec_Y3/configs/tsz/restack_hilc_meanT_{LRG,BGS}.yaml`
  (the existing production driver, unchanged; it loads the library from the main checkout).

## Rules in force

- New files only: zero diff to existing tracked files in every repo
  (`git diff --diff-filter=M --stat pre-tsz-20261109` must be empty). Production kSZ scripts,
  configs and outputs are not touched.
- Commits on the `tsz` branches only, by the orchestrator after reviewing the diff (and a
  code-reviewer pass per unit). No pushes.
- Jobs: submitted and watched by the orchestrator only; account `desi`; one interactive slot;
  allocations under 1 h 50; at most 10 jobs in the session.
- Overwrites allowed only inside `$TSZ`, temp-then-replace.

## Done

- **M1, set-up.** Reports copied to `NOTES/tsz/reports/`; tags and worktrees created;
  `NOTES/decisions.md` and `NOTES/tsz/design.md` written. Baseline tests: 22 passed.
- **M2, build.** Three Opus subagents, login node only. Each unit reviewed by the orchestrator and
  by a code-reviewer agent (no Critical findings; the Warnings were fixed before the commit).
  - Driver: `desi/spec_Y3/tsz_maps.py`, `make_tsz_stacks_yaml.py`, `make_tsz_random_catalog.py`,
    `configs/tsz/pilot_*.yaml`, `configs/tsz/restack_hilc_meanT_*.yaml`,
    `slurm/tsz_pilot_{smoke,filter}.sh` (git-ignored by `*.sh`, force-added), `tests/test_tsz_driver.py`.
  - Stacking and SED: `desi/spec_Y3/tsz_stack.py`, `tsz_sed.py`, `tsz_pilot_summary.py`,
    `configs/tsz/stack_pilot_*.yaml`, `tests/test_tsz_stack.py`, `tests/test_tsz_sed.py`.
  - Simulation units test (SimulationStacker-tsz, not yet committed, review running):
    `tests/test_tsz_dsigma_lensing_units.py`, `docs/tsz_units_test.md`. Result: `stackMap` returns
    ⟨Δy⟩ × f, f = (pixelSize / arcminPerPixel)², 1.0003–1.0074 for the production maps at 0.5′.
    New test file 10 passed; full suite 271 passed (261 before). `src/` untouched.

- **M3, smoke test (done).** Job 61077037, COMPLETED 0:0, 1 min 42 s. 20,000 LRG z1 objects per map
  in 9 s of filtering; 14,654 pass the mask. Outputs under `.../full_no_src_with_cluster_mask_limit20000/`.
- **Simulation units test committed** (SimulationStacker `tsz`, `ca78349`), after review.
- **Decision test T6 (day against night beams) done and committed** (`738ef94`). Recorded run:
  `$TSZ/pilot/beams/tsz_beam_day_night.md`. Largest change of the filter's point-source response:
  at R0 ≥ 3′, 3.8 / 3.3 / 2.3% (f090 / f150 / f220) if the day beams are rescaled to the night ones
  at ℓ 1000–2000, but 4.7 / 10.5 / 12.6% with the daytime files' absolute response; inner bins up
  to 31%. Upper bounds if the daynight coadds were reconvolved to the night beams (not verified).
- **M4a, LRG z1 filtering (done).** Job 61077078, COMPLETED 0:0, 21 min 08 s: 8 data maps, 4 random
  maps (597,109 of 3,177,544 random rows, seed 1), `diskring` on `nilc-fid`. 13 `.npz` files.
  4.7 min per map with 4 maps at once (`-k 4 -c 64`); 7.4 GB peak per step. 436,690 objects pass
  the mask, the number the kSZ stacks.
  Quick look (naive σ/√N errors, not the result): `nilc-fid` is negative in the 1′ and 1.6′ bins
  and positive beyond; f150 is positive inside 2.5′; f220 is positive in every bin; all random
  means are within 2σ of zero.

## Running

- **M4b, BGS filtering.** One interactive allocation (`-t 01:30:00`, job name `tsz-pilot-BGS`), log
  `/pscratch/sd/r/rhliu/logs/tsz-pilot-BGS-*.log` (the job ID is on its "Granted" line; per-map logs
  `tsz_filter_pilot_BGS_map*_<job>.log`): `pilot_BGS.yaml` maps 0–7, then `pilot_random_BGS.yaml`
  maps 0–3. Expected about 18 min per wave of 4 maps. If it dies part-way, rerun the same
  launcher line with `-s` (skips outputs that match).

## Next

1. M5, one more allocation: offline stacks (`tsz_stack.py` on `stack_pilot_LRG_z1.yaml` and
   `stack_pilot_BGS.yaml`), then Phase 0a (`restack_hilc_meanT_{LRG,BGS}.yaml` with the existing
   driver, from `$TSZ/hilc_meanT`), then `tsz_pilot_summary.py` (login node is enough).
2. M6: write up the pilot (`docs/tsz_pilot_results.md`), fill "Measured costs" and "Results" in
   `docs/tsz_decision_tests.md`, final report.

## Open issues

- A1: beam model for the daynight coadds (night beam files as a working approximation; T6 pending).
- A2: passbands of the ACT+Planck coadds (ACT array passbands; nominal frequencies as brackets);
  the passband convention (`rj` default, `intensity` behind a key) is itself not cross-checked.
- The Appendix C reference script multiplies the dust spectrum by dB/dT where the published
  equation divides (`NOTES/decisions.md`, S7). Not edited; to be reported to the user.
- No CIGALE-specific BGS randoms: the BGS null uses the general BGS randoms.

## Blocked (needs the user)

- Nothing.

## Jobs

| Job | QOS | What | State |
|---|---|---|---|
| 61077037 | interactive | smoke test | COMPLETED 0:0, 00:01:42 |
| 61077078 | interactive | LRG z1 filtering (data, random, CAP) | COMPLETED 0:0, 00:21:08 |
| (see log) | interactive | BGS filtering (data, random) | running |

## Commits on `tsz` (ThumbStack_kSZ)

- `ae1ee40` Add the tSZ plan, the decision tests and the status file
- `2ca160f` Add the tSZ per-object filtering driver
- `c07b6e4` Add the offline tSZ stacking, the multi-frequency SED fits and the pilot summary
- `738ef94` Add the day-against-night beam check of the v2 filter's point-source response

## Commits on `tsz` (SimulationStacker)

- `ca78349` Add the units test of the v2 filter on simulated tSZ maps
