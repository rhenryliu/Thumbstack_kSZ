# tSZ branch (`tsz`)

This worktree is branch `tsz` of ThumbStack_kSZ: the tSZ extension of the kSZ + lensing work (tSZ
stacks with the v2 filter, option C, `DSigma_lensing`). The repo's `./CLAUDE.md` still applies.

- Start at `docs/STATUS.md`. It is written so a fresh session can resume from it: scope, rules in
  force, what is done, next steps, decisions waiting on the user, jobs and commits.
- Decision log: `docs/tsz_decisions.md` (add new decisions there). Plan `docs/tsz_plan.md`; results
  `docs/tsz_pilot_results.md` and `docs/tsz_phase1_results.md`; decision tests
  `docs/tsz_decision_tests.md`; design briefs `docs/tsz_design_pilot.md` and
  `docs/tsz_design_phase1.md`.
- New files only: files that existed before the tSZ work (tag `pre-tsz-20261109`) stay
  byte-identical (`git diff --diff-filter=MDR --stat pre-tsz-20261109` must be empty). That is why
  this note is here and not in `./CLAUDE.md`.
- Environment: `module load python; eval "$(conda shell.bash hook)"; conda activate rhliu_tSZ`.
  A plain `conda activate` without the hook leaves NERSC's python active.
- SimulationStacker branch `tsz`: `/global/u2/r/rhliu/projects/SimulationStacker-tsz`. Outputs:
  `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`.
