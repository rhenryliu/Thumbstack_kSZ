# tSZ pilot (Phase 0): design and interfaces

*2026-11-09, written by the orchestrating session. Subagents build to this; if something here is
wrong or unworkable, say so in your report instead of silently deviating. The plan is
`docs/tsz_plan.md` in the worktree; decisions are in `NOTES/decisions.md`.*

## Where things are

- Main checkout (do not edit, read-only reference): `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ`
- **Worktree, branch `tsz` (all code goes here):** `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz`
- SimulationStacker worktree, branch `tsz`: `/global/u2/r/rhliu/projects/SimulationStacker-tsz`
- Notes (gitignored, main checkout only): `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ/NOTES/`
  - `NOTES/tsz/reports/`: earlier subagent reports (fork comparison, papers, data inventory, survey)
  - `NOTES/decisions.md`: the decision log
- Outputs: `/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/` (call it `$TSZ`).
  Inside it our own outputs may be overwritten, always temp-then-replace (`os.replace`). Nothing
  outside it is ever overwritten.
- ACT DR6.02 on CFS: `/global/cfs/cdirs/cmb/data/act_dr6/dr6.02/` (`$DR6`)

## Environments

- ThumbStack_kSZ (python 3.8, numpy 1.23.5, pixell 0.17.2, scipy 1.7.1; no emcee):
  ```bash
  module load python; eval "$(conda shell.bash hook)"; conda activate rhliu_tSZ
  # which python -> /global/homes/r/rhliu/.conda/envs/rhliu_tSZ/bin/python
  cd /global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz && python -m pytest tests/ -q   # baseline: 22 passed
  ```
- SimulationStacker: the cosmodesi DR1 venv (see its CLAUDE.md).
- No package installs, no environment changes.

## Hard rules for subagents

- Create new files only. **Zero diff to any existing tracked file** (`git diff --stat` must be
  empty; `git status --short` shows only `??` entries). `thumbstack.py`, `make_stacks_yaml.py` and
  everything else that exists stay byte-identical.
- No git command that changes state (no add/commit/checkout/stash/reset/...). The orchestrator
  reviews and commits.
- No SLURM commands (`salloc`, `sbatch`, `srun`, `scancel`). Login-node work only: small synthetic
  maps, at most a few thousand objects, never a full 43200 x 10320 map in memory (cut a small box
  with `enmap.read_map(path, box=...)` if you need real data).
- No `rm`/deletes. Scratch files go under `$TSZ/scratch_tests/` or the repo's git-ignored `scratch/`.
- Do not edit `docs/STATUS.md`, `docs/tsz_plan.md`, `docs/tsz_decision_tests.md` or anything in `NOTES/`.
- Nothing hardcoded: every map, mask, selection and analysis choice is a config key (below).
- Canadian English, Google-style docstrings, type hints on public functions. Match the style of
  `dsigma_lensing.py`, `desi/spec_Y3/weight_utils.py` and `tests/test_dsigma_lensing.py`.
- Never state a number you did not produce or read in this session.

## Pilot defaults (config values, not code constants)

| Key | Pilot default | Alternatives the code must accept |
|---|---|---|
| filter | `DSigma_lensing` (the v2 filter), 9 radii 1-6' | `diskring` (CAP cross-check), `DSigma` |
| samples | `DESIY3_LRG_z1` (cat_dir `.../spec_Y3/LRG_catalogues_zeroV/`), `DESIY3_BGS` (cat_dir `.../spec_Y3/BGS_CIGALE/BGS_catalogues/`), field `full`, filter_cut `no_src_with_cluster_mask` (exactly the kSZ objects: see `desi/spec_Y3/configs/LRG_dsigma_lensing_full_zeroV.yaml`, `BGS_dsigma_lensing_full_cigale.yaml`) | any cat_dir / cat_fn / cat_names / field / filter_cut |
| mask | the kSZ mask `/pscratch/sd/b/boryanah/ACTxDESI/ACT/wide_mask_GAL070_apod_1.50_deg_wExtended_srcfree_Will.fits`, tag `kszmask` | any path + tag |
| route N maps | `$DR6/nilc/published/act-planck_dr6.02_nilc_ComptonY.fits` (fiducial) and the beta = 1.6 family: `..._deproj_cib_1.6_{10.7,24.0}.fits`, `..._deproj_cib_cibdBeta_1.6_{10.7,24.0}.fits` | any deprojection / beta / T on disk |
| route S maps | `$DR6/maps/published/act-planck_dr6.02_coadd_AA_daynight_{f090,f150,f220}_map_srcfree.fits` (IQU: read Stokes I only) | data `act`/`act-planck` (also `act_dr4dr6`, `act-planck_dr4dr6`), time `night`/`daynight`, sources `map`/`map_srcfree`, granularity `coadd`/`array` (`act_dr6.02_std_AA_night_{array}_{freq}_4way_coadd_{map,map_srcfree}.fits`) |
| dust temperature grid | 10.7, 20, 24 K | any list |
| outlier rejection | reported both ways: `none` and ThumbStack's cut | |
| radio | skipped | |

## Map tags and output layout

A map is identified by a tag built **only** from its config keys (a pure function, unit-tested):

- route N: `nilc-fid`, `nilc-cib_b1.6_T10.7`, `nilc-cib-dbeta_b1.6_T24.0`, `nilc-cib-dT_b1.6_T10.7`, `nilc-cib-dbeta-dT_b1.6_T10.7`
- route S: `sf-{data}-{time}-{freq}-{sources}-{granularity}`, e.g.
  `sf-actplanck-daynight-f090-srcfree-coadd`, `sf-act-night-f150-map-coadd`,
  `sf-act-night-f150-map-pa5` (granularity `array` puts the array name there)

Per-object filtering of one map on one catalogue goes to

```
$TSZ/spec_Y3_{filterType}/{map_tag}/{mask_tag}/{positions}/{field}_{filter_cut}/{cat_name}/{filterType}_filtering.npz
```

with `positions` = `data` or `random-s{seed}`. The `.npz` holds:

- `filtmap` (N, nRAp) float64: per-object filter value in **map units** for `DSigma_lensing` and
  `DSigma` (y or uK), map units x sr for `diskring`, exactly what `ThumbStack.analyzeObject` returns
- `filtmask` (N, nRAp) float32: ThumbStack's masked-pixel count per aperture
- `RApArcmin` (nRAp,), `RApEdgesArcmin` (nRAp+1,) for `DSigma_lensing`
- `meta`: a JSON string (resolved config, map path, map unit, mask path, catalogue file, N, git
  commit of the worktree, timestamp)

Rows are the catalogue rows in catalogue order, so two maps filtered on the same catalogue are
row-aligned. N must equal the catalogue length; readers check it.

Stacks go to `$TSZ/stacks/{stack_tag}/...` (stack module, below). Logs to `/pscratch/sd/r/rhliu/logs/`.

## Components

### A. Driver: `desi/spec_Y3/make_tsz_stacks_yaml.py` (+ `desi/spec_Y3/tsz_maps.py`, `configs/tsz/`)

- `tsz_maps.py`: pure functions. `resolve_map(map_cfg) -> (path, unit, tag)` from the keys
  (`route`, and for route N `deproj`/`beta`/`T`; for route S `data`/`time`/`freq`/`sources`/
  `granularity`/`array`; `root`), with an explicit `path`+`tag`+`unit` override for anything else.
  `output_dir(cfg, ...)` builds the layout above. Raise on a missing file or an inconsistent key.
- Driver: `python -u make_tsz_stacks_yaml.py -p configs/tsz/<cfg>.yaml [--map-index i] [--cat-names ...] [--limit N] [--nproc P] [--dry-run]`.
  A config lists one or more maps (`maps:` list) and catalogues; the driver loops, or does one map
  with `--map-index` so several maps can run as parallel job steps. `--dry-run` resolves and
  prints every input and output path and exits without reading maps. `--limit N` keeps the first N
  objects and writes under a `_limitN` suffix directory (smoke tests).
- It builds the catalogue exactly as `make_stacks_yaml.py` does (same `Catalog` call, same
  placeholder columns), reads the map with pixell (Stokes I only for IQU files), and runs the
  per-object filtering through the **unchanged** library by subclassing in the new file:
  `class TszThumbStack(ThumbStack)` overriding only `saveFiltering` (same `analyzeObject` pool map,
  written as the `.npz` above, temp-then-replace) and `loadFiltering`. Construct it with
  `doOnlyFiltering=True, save=True`, `Obs='tsz'`. No stacking in the driver.
  `sys.path` must point at the worktree the script lives in (relative to `__file__`), not at the
  main checkout.
- Random-position null: a helper (in the driver or `desi/spec_Y3/make_tsz_random_catalog.py`)
  that draws `n_random` rows (default: the data catalogue's length) with a seed from the existing
  random catalogues under `/pscratch/sd/r/rhliu/projects/Weak_lensing/desi/spec_Y3_random/` (see
  `configs/null/*random*.yaml` for how the kSZ nulls use them) and writes a ThumbStack `.txt`
  catalogue under `$TSZ/catalogues/random-s{seed}/...`. If no suitable random catalogue exists for
  a sample, report it; do not invent one.
- Phase 0a config: `configs/tsz/restack_hilc_meanT_{LRG,BGS}.yaml` for the **existing**
  `make_stacks_yaml.py` (keys `stack.estimators: ['tsz_uniformweight']`, `stack.filtering_dir`
  pointing read-only at the production kSZ filtering under
  `/pscratch/sd/r/rhliu/projects/Weak_lensing/ksz_measurements/ACTxDESI/spec_Y3_DSigma_lensing/`,
  `save: false`, output under `$TSZ/hilc_meanT/`). Check by reading `make_stacks_yaml.py` that the
  config would write nothing outside `$TSZ` (note it also creates `./figures/thumbstack/...`
  relative to the cwd; say where to run it from).
- Tests `tests/test_tsz_driver.py`: tag/path resolution for every pilot default and each
  alternative; Gaussian known answer end to end through `TszThumbStack` on a small synthetic CAR
  map, once in y and once in uK, against `dsigma_lensing.gaussian_lensing_bin_profile` (follow
  `tests/test_dsigma_lensing.py::test_analyze_object_end_to_end` for tolerances and fixtures);
  the `.npz` values equal what the base class writes as text for the same tiny case; IQU input
  uses Stokes I.
- Launchers under `desi/spec_Y3/slurm/`: `tsz_pilot_smoke.sh` and `tsz_pilot_filter.sh`, plain bash
  scripts meant to be run by the orchestrator as `salloc ... bash script.sh` (so the script itself
  calls `srun` for each step; several maps as parallel `srun -n 1 -c C --exact` steps, then
  `wait`). They activate `rhliu_tSZ` as above, check `which python`, and take the config and the
  step list as arguments. Do not run them.

### B. Offline stacking and SED fits: `desi/spec_Y3/tsz_stack.py`, `desi/spec_Y3/tsz_sed.py`, `desi/spec_Y3/tsz_pilot_summary.py`

Pure numpy/scipy (no pixell, no ThumbStack import needed at run time), driven by a YAML.

- `tsz_stack.py`
  - `load_filtering(path)`; `object_mask(filtmask, filtmap, outlier)` reproducing
    `ThumbStack.catalogMask` exactly for our case (overlap all ones; point-source test
    `abs(filtmask[:, -1]) < 1`; `outlier='thumbstack'` is the cut at `thumbstack.py:986-1010`,
    `outlier='none'` skips it). With several maps the outlier cut has modes `per_map` (each map
    its own mask; the joint covariance then uses the intersection) and `union`.
  - `stack(...)`: uniform-weight mean per aperture and map; covariance by object bootstrap
    (`n_boot`, `seed`; resample the **same** object indices for all maps so the result is the
    joint (K x nRAp) covariance), parallel over resamples (`nproc`); optional delete-one jackknife
    over sky patches (`n_patch`, from RA/Dec k-means or HEALPix cells) as a second error estimate.
  - Writes `$TSZ/stacks/{stack_tag}/{cat_name}_{outlier}.npz` (profiles, full covariance, counts,
    map tags, radii, meta JSON) and a small CSV per map, temp-then-replace.
  - Difference of data and random stacks, chi2 against zero with a Hartlap factor, S/N per bin and
    total, for the null and the detection significance.
- `tsz_sed.py`
  - Spectra in CMB temperature units: the non-relativistic tSZ `f(x) = x coth(x/2) - 4`; the
    modified blackbody `nu^(3+beta) / (exp(h nu / k T_d) - 1) / (dB/dT at T_CMB)` (equation 13 of
    arXiv:2609.08939 and `~/projects/ThumbStack_new/scripts/ThumbStack_DustDeproject_zenodo.py`,
    which is the reference implementation of level 0).
  - Band coefficients three ways, selected by a key: `nominal` (delta functions at 90, 150,
    220 GHz), `nilc_nominal` (93, 148, 225 GHz), `passband` (integrate over
    `$DR6/passbands/processed/passband_dr6_{array}_{freq}.dat`, array per band configurable,
    default pa5/pa5/pa4; these passbands are the response to a Rayleigh-Jeans source, see
    `$DR6/passbands/README_passbands.txt`, so get the convention right and document it).
  - Level 0: f220 as the dust tracer (`a_220 = 0`), beta minimising the chi2 between the
    dust-corrected 90 and 150 GHz y profiles over a configurable bin range (default R0 >= 3'),
    with the proper joint covariance (not the independent-band approximation of the old script;
    keep that as an option for comparison).
  - Level 1: for fixed (beta, T_d), a linear generalised-least-squares fit of `y_i` and `D_i` in
    every bin to the 3 x nRAp data vector with the joint covariance; beta by profile likelihood on
    a grid; T_d from the config list. Returns y profile, its covariance, chi2 and dof.
  - Tests with synthetic data: exact recovery without noise; level 0 equals the old script's
    formulas at nominal frequencies with diagonal independent covariances; level 1 unbiased over
    noise realisations.
- `tsz_pilot_summary.py`: reads the stack outputs and writes tables (markdown/CSV) and figures
  (PNG + PDF) under `$TSZ/pilot/`: profiles per map with errors, data minus random, outlier on/off,
  the three bands in uK and as "raw y", level 0/1 results, route N against route S, S/N per bin.
- Tests `tests/test_tsz_stack.py`, `tests/test_tsz_sed.py`.

### C. Simulation units test (SimulationStacker worktree)

Settle what `stackMap(pType='tSZ', filterType='DSigma_lensing', ...)` returns and in what units
(the TODO at `src/stacker.py:467-471`), with a Gaussian known answer against the analytic
lensing-bin average. New files only; if a fix to `src/` is needed, describe it, do not make it.
