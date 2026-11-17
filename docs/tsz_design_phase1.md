# tSZ Phase 1 and decision tests T7-T9, T15, T16: design and interfaces

*2026-11-10, written by the orchestrating session. Read `NOTES/tsz/design.md` first: everything in
it still holds (locations, environments, hard rules, map tags, output layout, `.npz` format). This
file adds what Phase 1 needs. Context: `docs/tsz_pilot_results.md`, `docs/tsz_decision_tests.md`,
`docs/tsz_plan.md` (sections 5-7) and `docs/STATUS.md` in the worktree
`/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz` (branch `tsz`).*

## What the user approved (2026-11-10)

Run decision tests T7 (`map` against `map_srcfree`), T8 (night against daynight) and T9 (ACT only
against ACT+Planck); download NVSS and do the radio split (T15; the choice of catalogue may be
revisited); then Phase 1 of the plan: all five samples (`DESIY3_LRG_z1..z4`, `DESIY3_BGS`) on both
routes, with common-beam maps for route S, the deprojection family for route N, the point-source
nulling, nulls, NGC/SGC and DES/non-DES splits, stellar-mass bins and the radio split.

The pilot defaults are still pilot defaults. Where an alternative is cheap it is run alongside
the default, not chosen between: the choice stays with the user.

## Hard rules (unchanged, plus)

- Zero diff to files that existed before the tSZ work (`git diff --diff-filter=MDR --stat
  pre-tsz-20261109` must stay empty). Files created by the tSZ work (`tsz_*.py`,
  `make_tsz_*.py`, `configs/tsz/`, `slurm/tsz_*`, `tests/test_tsz_*`, `checks/tsz_*`) may be
  edited **only by the agent that is told it owns them** (ownership below), to avoid collisions.
- No git state changes, no SLURM commands, no deletes, login node only, nothing hardcoded, no
  package installs. Outputs only under `$TSZ`
  (`/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI/`), temp-then-replace.
- Run the tests with `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/ -q` in
  `rhliu_tSZ` (95 passed at `960ef3d`).
- Use the jackknife as the reference error; "the v2 filter (option C, `DSigma_lensing`)" in prose.

## Shared interface: selection files

A sub-sample (radio-clean, NGC, a stellar-mass bin, ...) is a row-aligned boolean file, made once
per catalogue and applied offline by the stacking module. No refiltering.

```
$TSZ/selections/{positions}/{field}_{filter_cut}/{cat_name}/{sel_name}.npz
```

- `keep` (N,) bool, rows = the rows of the ThumbStack `.txt` catalogue that was filtered
  (`positions` = `data` or `random-s{seed}`; the catalogue path is in every filtering `.npz`'s
  `meta['catalogue_file']`, with `catalogue_size` and `catalogue_mtime`)
- `meta`: JSON string with `sel_name`, a human-readable `definition`, every parameter, the source
  files (path, size, mtime), `catalogue_file`, `catalogue_size`, `catalogue_mtime`, `n_obj`,
  `n_keep`, git commit, timestamp
- optional extra arrays (e.g. `sep_arcmin`, `flux_mjy` of the nearest radio source, `logmstar`)
- `sel_name` is built only from the parameters, e.g. `radio-clean_nvss_r2.1`,
  `radio-clean_nvss_r1.0`, `radio-matched_nvss_r2.1`, `field-NGC`, `field-SGC`, `des`, `nondes`,
  `mstar-bin1of3`. The readers check N and the catalogue's size and mtime.

## Components and ownership

### R. Radio catalogue and selections (new files: `desi/spec_Y3/tsz_radio.py`, `desi/spec_Y3/tsz_selections.py`, `desi/spec_Y3/configs/tsz/selections_*.yaml`, `tests/test_tsz_selections.py`)

1. NVSS: find the authoritative source of the full NVSS source catalogue (Condon et al. 1998;
   VizieR VIII/65 and NRAO both distribute it), verify what you download (row count, sky
   coverage dec > -40 deg, flux column and units, the catalogue's stated completeness limit),
   and store it under `$TSZ/external/nvss/` with a `README.md` (URL, date, size, checksum,
   columns, citation as given on the download page: do not write citation details from memory).
   Scratch is purgeable: the README must let anyone download it again. If the login node cannot
   reach the server, report exactly what failed; do not look for mirrors of unknown provenance.
2. `tsz_radio.py`: cross-match any ThumbStack `.txt` catalogue (RA, Dec in columns 0, 1; see
   `catalog.py`) with NVSS; per object the separation to the nearest source and that source's
   flux, and the number of sources and summed flux within each of a list of radii. Selections:
   `radio-clean_nvss_r{R}` (no NVSS source within R arcmin, optional flux threshold in the name
   when used) and its complement `radio-matched_...`. Radii from the config; defaults 1.0, 2.1,
   2.7 (the apertures of arXiv:2609.08939) and 6.34 (the filter's outer edge). Fast enough for
   2.2 million objects on a login node (a KD-tree on unit vectors); state the timing.
3. `tsz_selections.py`: `field-NGC` / `field-SGC` (find how the existing kSZ NGC/SGC catalogues
   are defined in `desi/spec_Y3/catalogue/` and reproduce it from RA/Dec; verify by counting
   against the existing `catalog_NGC_*.txt` / `catalog_SGC_*.txt` files), `des` / `nondes` (find
   how the `SGC_DES` / `nonDES` catalogues under `spec_Y3/LRG_catalogues_zeroV/` are defined and
   reproduce it; verify by counts), and stellar-mass bins `mstar-bin{i}of{n}` using the same
   definition as `desi/spec_Y3/mass_filter_utils.py` and `configs/masscut/` (the CSVs with
   `LOGMSTAR` are row-aligned with the `.txt` catalogues: check the length and say how the kSZ
   configs handle zero masses). Where a definition cannot be reproduced exactly, report the
   mismatch in objects; do not approximate silently.
4. A CLI driven by a YAML (`selections_{LRG,BGS}.yaml`) that writes the selection files for
   `DESIY3_LRG_z1..z4` and `DESIY3_BGS` (data positions; the radio and field selections also for
   the random catalogues under `$TSZ/catalogues/random-s1/` that exist). Run it for the
   catalogues that exist and report the fractions (e.g. fraction of each sample with an NVSS
   source within each radius; compare with the 7% / 6% within 1 arcmin and 20-30% within the
   aperture that arXiv:2609.08939 quotes for DESI DR1 LRG and BGS).
5. Tests: cross-match against a brute-force match on a small synthetic sky (including the RA
   wrap and the poles), selection file round trip, alignment checks.

### K. Stacking with selections, map comparisons, nulling (owner of `desi/spec_Y3/tsz_stack.py`, `tsz_sed.py`, `tsz_pilot_summary.py`, `configs/tsz/stack_*.yaml`, `tests/test_tsz_stack.py`, `tests/test_tsz_sed.py`; new `desi/spec_Y3/tsz_compare.py`, `tests/test_tsz_compare.py`)

1. `selection.extra`: a list of selection names (or `null` for the full sample) with the path
   template above; each gives its own set of outputs, the name in the file name and in `meta`.
   Applied before the outlier logic, as `catalogMask`'s `extraSelection`. Default behaviour and
   existing outputs unchanged when the key is absent (test it).
2. `tsz_compare.py`: the decision-test observables of `docs/tsz_decision_tests.md` ("How a test
   is read") for configured pairs of maps X, X' stacked on the same objects, from the joint
   bootstrap samples and the joint jackknife: the difference per bin with its error, chi2 and
   PTE (Hartlap), the amplitude ratio s with its error, the four "matters" criteria evaluated,
   and for T7 the fraction of objects whose per-object values differ between the two maps and
   their share of the mean (needs the per-object files). Pairs across bands are grouped (a
   "variant" is a trio f090/f150/f220), and the level 0 and level 1 fits are run per variant so
   beta and y can be compared between variants. Also pairs of selections on the same map
   (radio-clean against full; note these are nested samples: the covariance of the difference
   must use the joint resampling over the parent sample, not C1 + C2). Markdown + CSV + one
   figure per test under `$TSZ/tests/{test_name}/`.
3. Point-source nulling: given per-band point-source responses p_i (from
   `$TSZ/pilot/beams/tsz_beam_day_night.npz`, or computed for a Gaussian beam of given FWHM for
   the y maps and the common-beam maps), form for a chosen reference bin k the combination
   `x_i - (p_i / p_k) x_k` for all i != k with its covariance, and alternatively fit and
   marginalise a point-source amplitude; both as linear operations on the stack vector so they
   apply to data and simulations alike. A function in `tsz_stack.py` or a small new module, a
   config key, and a test (an injected point source cancels to rounding error).
4. Stack configs for the tests: `stack_tests_T7T8T9_{LRG_z1,BGS}.yaml` (the three default
   single-frequency maps of the pilot plus the nine alternatives of
   `configs/tsz/tests_T7T8T9_*.yaml`, data positions only) with the comparison pairs, and
   `stack_tests_T15_{LRG_z1,BGS}.yaml` (the eight pilot maps, full sample against the radio
   selections, data and random positions).

### B. Common-beam maps (new files: `desi/spec_Y3/make_tsz_common_beam_maps.py`, `desi/spec_Y3/slurm/tsz_common_beam.sh`, `tests/test_tsz_common_beam.py`; owner of `desi/spec_Y3/tsz_maps.py` and `tests/test_tsz_driver.py` for the one change below)

1. Reconvolve a single-frequency map from its own beam to a target beam on the curved sky:
   `a_lm -> a_lm * B_target(l) / B_in(l)`, with `B_in` from an ACT beam file (default: the night
   `jitter_cmb` beam of the array the coadd is convolved to, pa5 for f090 and f150, pa4 for
   f220; config key), normalised to 1 at l = 0, and `B_target` either a Gaussian of given FWHM
   (default 1.6 arcmin, the beam of the kSZ map and of the NILC y maps) or another band's
   measured beam (variant "degrade everything to the f090 beam": no sharpening). An l_max and a
   smooth taper where the ratio would amplify noise (f090 has to be sharpened to reach 1.6
   arcmin: quantify the noise amplification as a function of l_max and propose a default; all
   keys). Stokes I only, float32 output, FITS with every parameter in the header, under
   `$TSZ/maps/common_beam/`, temp-then-replace. Never touch the input maps.
2. Use pixell 0.17.2 as installed (read its `curvedsky` source for `map2alm`/`alm2map` on a
   partial-sky CAR map with this geometry; ACT's DR6_Notebooks use the same calls). State how
   the map edges and masked or zero regions are handled, the memory and time expected for the
   43200 x 10320 maps at the chosen l_max, and what the pixel window does (the beam files exclude
   it, so the ratio leaves it in the map, which is what the y maps and the kSZ map also carry).
3. `tsz_maps.py`: a route-S key `common_beam` (e.g. `{target: 'gauss', fwhm: 1.6}` or
   `{target: 'band', band: 'f090'}`, plus `lmax`) that resolves to the reconvolved file and
   appends a suffix to the tag (e.g. `sf-actplanck-daynight-f090-srcfree-coadd-cb1.6`); absent
   key = unchanged behaviour and tags (test it; all 43 driver tests must still pass).
4. Tests on small synthetic CAR maps (low resolution, low l_max, login node): a point source or
   Gaussian blob with the input beam comes out with the target beam (profile and flux), the
   identity case returns the map, the taper does what it says.
5. A launcher (`salloc ... bash tsz_common_beam.sh CONFIG IDX...`, srun steps) that the
   orchestrator runs; a `--dry-run`. Do not run it on full maps yourself.

## After the builds (orchestrator)

T7-T9 and T15 results -> `docs/tsz_decision_tests.md`; Phase 1 filtering of all five samples on
the full map set; stacks, selections, nulling, SED fits per variant; `docs/tsz_phase1_results.md`.
