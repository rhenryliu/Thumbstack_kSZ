# The central-hole CAP at 5–15′ and ACT resolution: tSZ of LRG bins 1–4 and BGS in data and simulations

*2026-11-24; delegated run (decisions U45, S82–S84, S87–S88 in `docs/tsz_decisions.md`). The advisor's objection 2: the
earlier wide-aperture comparison (`docs/tsz_planck_dust_results.md`) smoothed every map to a 5′ beam and relied on a
six-band dust model, and smoothing spreads central CIB into every aperture. The answer run here: the same compensated
apertures (R = 5–15′) on the maps at their native resolution, with no dust model, for the CAP (`diskring`) and for the
central-hole CAP (`diskring_hole`), on the data (tSZ and kSZ, galaxy and random positions) and on the simulations. Every
number below is read from the output file named under its table (`$TSZ` =
`/pscratch/sd/r/rhliu/projects/Weak_lensing/tsz_measurements/ACTxDESI`), or computed by this write-up from a named file
(said so where it applies). All results are provisional; interpretations are marked "provisional reading" and are the
session's, not established.*

## 1. Summary

1. **The filter and the objects.** The central-hole CAP (`diskring_hole`) is the CAP (`diskring`) with zero weight inside
   r_h = 1.96′ or 2.59′ and an area-matched ring; a central point source keeps 2.2% (1.96′) or 0.12% (2.59′) of its CAP
   response at the y maps' 1.6′ beam, the same at every R (section 3). The data keep an object only if no masked pixel lies
   within 21.2′ (the largest ring): 98,458 of 597,109 LRG 1 objects (16.5%), the same objects as the 5′-beam analysis.
2. **Data.** LRG 1: CAP y summed over R = 5–15′ is 3.64e-12 ± 0.68e-12 sr (5.4σ) on the fiducial map; the 1.96′ hole keeps
   0.840 ± 0.027 of it, against 0.63–0.75 in every FLAMINGO sample variant (3.2–7.6σ); BGS 0.916 ± 0.020 against 0.72–0.82.
   LRG bins 2–4 are below 3σ on the fiducial map. τ is not detected (|S/N| ≤ 1.9) in any sample.
3. **Data over simulation, like for like** (FLAMINGO L1_m9, wide-aperture cluster mask, CAP → 1.96′ hole, fiducial map):
   LRG 1 0.91 ± 0.17 → 1.13 ± 0.24 (`widemask_lensfit`), 0.88–1.43 over the lensing-consistent variants of three FLAMINGO
   runs; LRG 2 0.40–0.52 and LRG 3 0.45–0.66 (lensing-only variants); LRG 4 not usable; BGS 0.74 ± 0.13 → 0.90 ± 0.16 (`widemask_cap2e14`). The
   existing cluster-masked variants (`mask_*`) are not usable at these apertures (section 6.2).
4. **Objection 2, LRG 1.** At ACT resolution and without a dust model the 5–15′ LRG 1 ratios reproduce the 5′-beam ones
   (unmasked `lensfit`: 0.79–0.83 against 0.76–0.79 on the fiducial map), and the hole raises them. Within 5–15′ the ratio
   rises from 0.50 ± 0.13 (R = 5′) to 1.14 ± 0.30 (15′), a 2.0σ rise (2.7σ on the CIB-deprojected map).
5. **Provisional reading** (section 9): the LRG 1 agreement at 5–15′ is not an artefact of the 5′ beam or of the dust model;
   a deficit at 3–6′ that is recovered by 10–15′ is supported at about 2–3.5σ for LRG 1 and about 2–3σ for BGS, not for
   LRG 2–4. The CIB-deprojected y exceeds the fiducial y by 4–5σ at these apertures in every LRG bin, from scales beyond 5′.

## Conventions used throughout

- **Filters.** "The CAP (`diskring`)": disc r ≤ R minus the ring R < r ≤ √2 R. "The central-hole CAP (`diskring_hole`)":
  section 2. Column labels "CAP", "hole 1.96′" and "hole 2.59′" are the CAP and the central-hole CAP with r_h at lensing
  bin edge 2 (1.9556′) and edge 3 (2.5888′) of the v2 filter's 1–6′ grid (`diskring_hole1.96`, `diskring_hole2.59`; the
  simulations' `hole2`, `hole3`). "The v2 filter (`DSigma_lensing`)" and "the central-hole v2 filter
  (`DSigma_lensing_hole`)" are the 1–6′ filters of `docs/tsz_hole_filter_results.md`.
- **Apertures.** R = 5, 7, 9, 11, 13, 15′. "Sum" is the sum of the six apertures (all of them are valid for all three filters).
- **Units.** The CAP outputs are in map unit × sr: the integral of the map over the inner region (disc or annulus) minus
  the area-matched ring, i.e. an aperture flux. For y it is a Compton-Y in sr; for the bands, μK × sr; for the kSZ, τ × sr.
  1 sr = 1.1818e7 arcmin² (`arcmin2_per_sr` in `$TSZ/sims/wide_hole/per_halo/*/*.npz`), so 1e-12 sr = 1.18e-5 arcmin².
  These are not the dimensionless lensing-bin means of the 1–6′ filters; only ratios compare across the two.
- **y**: Compton-y on `nilc-fid` (the fiducial y map) and `nilc-cib_b1.6_T24.0` (the CIB-deprojected y map), both at a
  1.6′ beam; data minus `random-s1` (one random set, 1 × N), jackknife errors on 200 k-means patches, no Hartlap factor.
  **T090, T150, T220**: the night tapered ACT+Planck single-frequency maps, effective beam 1.88′. **Three-band y**: tSZ
  plus one modified blackbody per aperture fitted to T090/T150/T220 (`L1free`: β free at T_d = 20 K; `L1six`: (β, T_d)
  fixed to the sample's six-band Planck-anchored values; no CMB term). **τ**: the production velocity-weighted kSZ
  estimator on the hILC map (`catalogue_mean` zeroing).
- **Retained fraction**: the central-hole CAP sum over the CAP sum (same map, same objects), with the joint jackknife of
  the three filters (`fraction_err_joint`). **Inner part**: the CAP sum minus the central-hole CAP sum (what lies inside r_h,
  plus the difference of the two rings). `low_snr_flag`: the CAP denominator has |S/N| < 3; such fractions are not
  meaningful.
- **Data over simulation**: ratio of sums; error = data jackknife and simulation halo bootstrap (1,000 resamples) in
  quadrature (`err`); the simulation part is 1–2% of the ratio for FLAMINGO. Simulations: FLAMINGO L1_m9, fgas−8σ, Jet
  fgas−4σ, TNG300-1, y and τ maps at a 1.6′ beam, filtered on ThumbStack's 0.25′ stamps.
- **Sample variants** are those of `docs/tsz_hole_filter_results.md` section 5.1, plus the new `widemask_*` (section 6).
  "Lensing-consistent" is S61; for LRG 2–3 the lensing criteria alone ("lensing-only"). `paper` is the mock sample at
  the f_gas paper's density, not refitted.

---

## 2. The filter

### 2.1 Definition and relation to the other filters

The CAP (`diskring`) at aperture R gives weight 1 to the disc r ≤ R and −N_disc/N_ring to the ring R < r ≤ √2 R (pixel
counts on the stamp), so it is compensated: a uniform sheet gives zero. The central-hole CAP (`diskring_hole`, S82) gives
weight 1 to the annulus r_h < r ≤ R and −N_ann/N_ring to the ring R < r ≤ √(2R² − r_h²); the ring and the annulus have the
same area in the continuum, and the rescaling to pixel counts makes the weights sum to zero exactly. At r_h = 0 it is the
CAP. Its `filtArea` is the annulus area. Gaussian known answer for a unit flux of width σ (`thumbstack.py`,
`ftheoryGaussianProfile`): exp(−h)(1 − exp(h − a))², h = r_h²/2σ², a = R²/2σ²; the pixelised response runs 3.5–5.3% below
it at these holes on a 0.5′ map (S82), so it is not a forward model.

- **Relation to the fork's ring-ring filter.** It is the `ringring2` filter of the older tSZ analysis
  (`~/projects/ThumbStack_new/src/thumbstack.py`), written there to mask the central CIB; the fork keeps the disc area as
  `filtArea`. SimulationStacker's `CAP_ringring` (hole fixed at 1′, ring to √2 R) is a different filter and is not used
  (S83).
- **Relation to the central-hole v2 filter (`DSigma_lensing_hole`).** Both remove the sky within r_h of the galaxy, with
  the same two hole radii (lensing bin edges 2 and 3 of the 1–6′ grid), so that the two tests remove the same central
  region. The central-hole v2 filter averages ΔΣ_h(R) over lensing bins at R0 = 2.875–6′ and is compensated at every R;
  the central-hole CAP is one annulus and one ring per aperture at R = 5–15′. They weight the profile differently and
  their outputs have different units; only data-over-simulation ratios are compared between them (section 7.4).
- **The same objects.** The three filters are evaluated in one pass over each stamp (`make_tsz_stacks_yaml.py`,
  `alsoStandard: true`); the hole files carry the CAP's `filtMask` (masked pixels within √2 R, then the object is masked in
  all apertures by the stack's last-aperture flag), so every filter stacks the same objects (section 4.2).

### 2.2 What the data's mask does at these apertures

`tsz_stack.py` keeps an object, in all six apertures, only if no masked pixel of the kSZ mask
(`wide_mask_GAL070_apod_1.50_deg_wExtended_srcfree_Will.fits`: Galactic cut, cluster holes, point-source and extended-source
holes) lies within the largest aperture's outer radius, √2 × 15′ = 21.2′. This keeps 16.5% of the LRG 1 catalogue
(section 4.2), against 73% for the 1–6′ filters (436,690 of 597,109; `docs/tsz_hole_filter_results.md` section 2.1). The
kept objects are those far from every masked feature. The simulations model only the cluster holes (section 6).

---

## 3. Point-source response

A unit central point source convolved with a Gaussian beam, as the fraction of the CAP's response that each hole keeps.
The CAP keeps the whole source at every R (stamp response 1.000). Data path: ThumbStack's own stamp path (bilinear
interpolation of a 0.5′ CAR map onto the 0.25′ stamp), 10 × 10 sub-pixel positions; simulation path: SimulationStacker's
stamp path on a 0.5′ map, 36 positions. The fraction is the same at every R from 5′ to 15′ (to 1e-6 in both files).

| Beam FWHM | hole 1.96′: data path (dec 0° / −30°) | sim path `sampled` / `binned` | exact, beam / beam + pixel tent | hole 2.59′: data path (dec 0° / −30°) | sim path `sampled` / `binned` | exact, beam / beam + tent |
|---|---|---|---|---|---|---|
| 1.6′ (y maps) | 0.02196 / 0.02111 | 0.02188 / 0.02517 | 0.0159 / 0.0224 | 0.00116 / 0.00109 | 0.00116 / 0.00147 | 0.00070 / 0.00129 |
| 1.88′ (bands) | 0.0591 / 0.0578 | 0.0590 / 0.0638 | 0.0498 / 0.0599 | 0.00673 / 0.00648 | 0.00672 / 0.00768 | 0.00521 / 0.00719 |
| 2.07′ | 0.0947 / 0.0932 | 0.0946 / 0.0998 | 0.0842 / 0.0956 | 0.0155 / 0.0151 | 0.0155 / 0.0170 | 0.0131 / 0.0163 |

Sources: `$TSZ/wide_hole/compare_widemask/point_source.csv` (`hole*_kept_stamp`, spread over source positions
0.0005–0.0009 for the 1.96′ hole; `hole*_kept_exact_beam`, `hole*_kept_exact_broadened`; identical in `compare/`);
`$TSZ/sims/wide_hole/checks/point_source_wide_hole.csv` (`hole2_frac_of_cap`, `hole3_frac_of_cap`; rows `map = sampled`
and `binned`). `sampled`: the beamed Gaussian evaluated at the pixel centres (what the data path does); `binned`: the flux
deposited in the pixel that holds the source and then smoothed (as the simulated particle maps are made)
(`scripts/tsz/check_wide_hole_point_source.py` docstring). The data path and `sampled` agree to 0.10–0.35%
(`checks.csv`, reported, tolerance 3%).

In words: at the y maps' beam a source confined to the galaxy keeps 2.2% of its CAP response past the 1.96′ hole and 0.12%
past the 2.59′ hole; at the bands' 1.88′ beam, 5.9% and 0.67%. The central-hole v2 filter leaks more at its first valid bin
(0.040 at R0 = 2.875′, 1.6′ beam; `docs/tsz_hole_filter_results.md` section 2.5).

---

## 4. What was run

### 4.1 Jobs

All jobs: interactive QOS, one CPU node, account `desi`, submitted by the orchestrating session; every one COMPLETED with
exit code 0:0.

| Job | What | Elapsed | Peak memory per step (MaxRSS) |
|---|---|---|---|
| 61912571 | Smoke: LRG 1, first 20,000 rows, `nilc-fid` and hILC, under `$TSZ/wide_hole_smoke/` | 00:01:35 | 10.6, 15.3 GiB |
| 61912643 | Stage `a1`: LRG data, maps 0–3 (`nilc-fid`, CIB-deprojected, T090, T150), four steps at once | 00:41:54 | 25.1–25.6 GiB, steps 40:12–41:46 |
| 61913424 | Stage `a2`: LRG data maps 4–5 (T220, hILC), `random-s1` maps 0–1 | 00:41:54 | 25.5–28.8 GiB, steps 39:59–41:40 |
| 61914199 | Stage `b`: LRG `random-s1` maps 2–4; BGS data maps 0–4 | 01:15:07 | LRG 24.8–25.5 GiB (39:48–41:16); BGS 43.6–46.9 GiB (33:08–37:32) |
| 61917879 | Stage `c`: BGS data map 5 (hILC); BGS `random-s1` maps 0–4 | 01:06:48 | 45.3–49.7 GiB, steps 33:07–37:23 |
| 61924388 | The 15 stacks, the kSZ (LRG, BGS), the joint jackknife across filters | 00:04:17 | ≤ 4.2 GiB; stacks 0:19–1:20, kSZ 1:12 (LRG) and 1:04 (BGS), joint jackknife 2:49 |
| 61924598 | Simulations: per-halo restack of the 16 (target, simulation) tasks, then the summary | 00:59:01 | 63.0 GiB (one step); per task 3.2–5.5 GB, 0.5–21.1 min; summary 37 min |
| 61931171 | Simulations: the wide-aperture cluster mask (`widemask_*`) and its summary | 00:15:23 | 9.4 GiB |

Sources: `sacct -j <id> --format=JobID,JobName%22,State,ExitCode,Elapsed,MaxRSS` (step lines; step 0 of `a2`, `b`, `c` is a
4–6 s random-catalogue check); per-step `/usr/bin/time` in `/pscratch/sd/r/rhliu/logs/tsz_wide_hole_stack_*_20261124-082950.log`,
`tsz_wide_hole_ksz_{LRG,BGS}_20261124-082950.log`, `tsz_wide_hole_compare_jointjk_20261124-082950.log`; simulation task
timings in `tsz-wide-hole-sims-20261124-083449.log`. Launcher logs: `tsz-wide-hole-{smoke,a1,a2,b,c}-*.log`,
`tsz-wide-hole-offline-20261124-082950.log`, `tsz-wide-hole-widemask-20261124-102656.log`; per-map logs
`tsz_wide_hole_{stage}_{config}_map{i}_{job}.log`. The comparison ran on the login node: `tsz-wide-hole-compare-20261124-093422.log`
(default) and `tsz-wide-hole-compare-widemask-20261124-104322.log`; their `run.json` time stamps are 09:35 and 10:44 PST.

**The smoke test's measured cost** (S88): the three-filter pass took 0.897 ms per object at 64 processes on `nilc-fid`
(57.4 CPU-ms per object) and 0.991 ms on the hILC map, plus 53–59 s of reads and set-up; the launcher implied 43 min per LRG
map step (2,544,924 rows) and 38 min per BGS map step (2,224,546 rows), so the one-round stages `a1`, `a2` (43 min each)
and the two-round `b`, `c` were used. Stage `a1` took 41:54 (source: the smoke log `tsz-wide-hole-smoke-20261124-044013.log`).

### 4.2 Objects kept

| Sample | Data kept / catalogue | `random-s1` kept |
|---|---|---|
| LRG 1 | 98,458 / 597,109 (16.5%) | 102,143 |
| LRG 2 | 151,002 / 918,354 (16.4%) | 156,704 |
| LRG 3 | 121,106 / 731,638 (16.6%) | 125,395 |
| LRG 4 | 48,871 / 297,823 (16.4%) | 50,993 |
| BGS | 373,054 / 2,224,546 (16.8%) | 390,091 |

Sources: the stack logs `tsz_wide_hole_stack_{sample}_{filter}_20261124-082950.log` (counts identical for the three
filters and the five maps); the kSZ `n_stacked` is the same number for all three filters (`retained_data.csv`,
`n_stacked_hole` = `n_stacked_cap`, `n_stacked_only_* = 0`). The counts equal those of the 5′-beam analysis
(`counts` in `$TSZ/stacks/planck_dust_{LRG_z1,BGS}_diskring_r5-15-n6/DESIY3_*_data_none.npz`: 98,458 and 373,054), so
the comparison of section 5.6 is on the same objects.

### 4.3 Code and configs

| Part | Code recorded |
|---|---|
| Filter type and driver path | `06e64fb` (`thumbstack.py`, `make_tsz_stacks_yaml.py`); the filtering files record HEAD `33ac112` (LRG data, maps 0–3, stage `a1`) and `0061d28` (all others), `git_dirty = false`; `git diff 06e64fb 0061d28` changes neither file (only the launcher was added) |
| Offline analysis (`tsz_wide_hole_compare.py`, the configs, the launcher) | `c80bb71`; the joint jackknife and both comparisons ran at HEAD `0061d28` (`meta` of `joint_jk/*.npz`, `run.json`); `git diff c80bb71 0061d28` is empty for `tsz_wide_hole_compare.py`, `tsz_hole_compare.py`, `tsz_stack.py`, `tsz_hole_ksz.py` |
| `wide_hole_compare_widemask.yaml` | untracked in the worktree at the time of writing |
| Simulations, per halo (job 61924598) | SimulationStacker `34e8d8f`, clean (`code_wide` in `$TSZ/sims/wide_hole/per_halo/*/*.json`); haloes from the hole run (`5b73916`) |
| Simulations, wide-aperture mask (job 61931171) | `34e8d8f` plus uncommitted changes to `wide_hole_restack.py`, `wide_hole_restack.yaml`, `runINT_wide_hole.sh` (`code.dirty_files` in `$TSZ/sims/wide_hole/widemask/*/*.json`) |

Configs (`desi/spec_Y3/configs/tsz/`): filtering `wide_hole_{smoke_LRG,LRG,BGS}.yaml`, `wide_hole_random_{LRG,BGS}.yaml`
(maps 0–5: `nilc-fid`, `nilc-cib_b1.6_T24.0`, the night tapered f090/f150/f220, the hILC map; `holeEdgeIndices: [2, 3]`);
stacks `stack_wide_hole_{LRG_z1..z4,BGS}_{diskring,diskring_hole1.96,diskring_hole2.59}.yaml` (full sample and stellar-mass
thirds; 10,000 bootstraps, 200 jackknife patches); kSZ `wide_hole_ksz_{LRG,BGS}.yaml` (S84: `common_mask: false`,
200 patches); comparison `wide_hole_compare.yaml` and `wide_hole_compare_widemask.yaml`. Launcher
`desi/spec_Y3/slurm/tsz_wide_hole_filter.sh`.

### 4.4 Checks

| Check | Result | Source |
|---|---|---|
| Joint jackknife: every stack file's profile and errors reproduced, 5 samples × 3 filters × 4 selections | profile max relative ≤ 1.8e-14, errors ≤ 1.1e-15 (LRG 1) | `meta.checks` of `$TSZ/wide_hole/compare/joint_jk/{sample}.npz`; `checks.csv` (`joint_file`, pass) |
| kSZ joint file against each filter's own file | difference 0 (tolerance 1e-10) | `checks.csv` (`ksz_joint`, pass) |
| Point source, data path against simulation path | +0.10% to +0.35% | `checks.csv` (`point_source`, reported) |
| Missing inputs | none | `missing.md` in both comparison folders |
| Sum of the joint-jackknife profile against the stack file | ≤ 4.5e-15 relative (LRG 1) | `retained_data.csv`, `check_sum_joint_vs_stack` |
| Default and wide-mask comparisons on their common rows | 2,835 rows of `headline.csv`, identical ratios | this write-up |

---

## 5. Data results

### 5.1 y on the two y maps

Sums over R = 5–15′, units 1e-12 sr:

| Sample | Map | CAP | hole 1.96′ | hole 2.59′ |
|---|---|---|---|---|
| LRG 1 | `nilc-fid` | 3.64 ± 0.68 (5.4σ) | 3.06 ± 0.64 (4.8σ) | 2.71 ± 0.61 (4.5σ) |
| LRG 1 | `nilc-cib_b1.6_T24.0` | 4.62 ± 0.72 (6.4σ) | 3.91 ± 0.68 (5.8σ) | 3.55 ± 0.64 (5.5σ) |
| LRG 2 | `nilc-fid` | 1.38 ± 0.54 (2.6σ) | 0.99 ± 0.51 (2.0σ) | 0.79 ± 0.49 (1.6σ) |
| LRG 2 | `nilc-cib_b1.6_T24.0` | 2.29 ± 0.56 (4.1σ) | 1.78 ± 0.53 (3.4σ) | 1.55 ± 0.51 (3.1σ) |
| LRG 3 | `nilc-fid` | 1.69 ± 0.63 (2.7σ) | 1.31 ± 0.58 (2.2σ) | 1.12 ± 0.56 (2.0σ) |
| LRG 3 | `nilc-cib_b1.6_T24.0` | 2.78 ± 0.66 (4.2σ) | 2.25 ± 0.61 (3.7σ) | 2.05 ± 0.58 (3.5σ) |
| LRG 4 | `nilc-fid` | 0.55 ± 0.93 (0.6σ) | 0.13 ± 0.88 (0.1σ) | −0.08 ± 0.84 |
| LRG 4 | `nilc-cib_b1.6_T24.0` | 2.15 ± 0.98 (2.2σ) | 1.56 ± 0.93 (1.7σ) | 1.29 ± 0.89 (1.4σ) |
| BGS | `nilc-fid` | 2.02 ± 0.34 (5.9σ) | 1.85 ± 0.32 (5.8σ) | 1.65 ± 0.31 (5.4σ) |
| BGS | `nilc-cib_b1.6_T24.0` | 2.43 ± 0.37 (6.6σ) | 2.18 ± 0.34 (6.4σ) | 1.99 ± 0.32 (6.1σ) |

Source: `$TSZ/wide_hole/compare_widemask/data_sums.csv` (`selection = full`, `route = y:*`; `sum_outer`, `err_jk`, `snr`).
For scale: the v2 filter detects LRG 1 at 14.0σ on 436,690 objects at 1–6′; here 5.4σ on 98,458 objects.

Per aperture, LRG 1, CAP, `nilc-fid` (1e-13 sr): 1.94 ± 0.50, 3.27 ± 0.88, 4.53 ± 1.33, 6.50 ± 1.71, 9.64 ± 2.18,
10.51 ± 2.76 at R = 5–15′; on the CIB-deprojected map 2.03, 4.20, 6.34, 8.72, 11.89, 13.02 (errors within 7% of these). In
LRG 4 the fiducial-map CAP turns negative at R = 13′ (−1.05 ± 3.06) while the CIB-deprojected one stays positive
(3.14 ± 3.18). Source: `data_profiles.csv` (`value`, `err_jk`).

### 5.2 The three bands and the three-band y

Sums, units 1e-5 μK sr:

| Sample | Filter | T090 | T150 | T220 |
|---|---|---|---|---|
| LRG 1 | CAP | −7.33 ± 2.28 | −6.48 ± 2.32 | −4.23 ± 2.33 |
| LRG 1 | hole 1.96′ | −6.76 ± 2.15 | −6.11 ± 2.18 | −4.28 ± 2.19 |
| LRG 2 | CAP | −1.18 ± 1.92 | −0.49 ± 1.92 | +1.70 ± 1.98 |
| LRG 3 | CAP | +2.81 ± 2.39 | +3.37 ± 2.37 | +5.72 ± 2.39 |
| LRG 4 | CAP | −0.69 ± 3.22 | −0.34 ± 3.30 | +2.18 ± 3.57 |
| BGS | CAP | +1.04 ± 1.32 | +1.13 ± 1.33 | +1.89 ± 1.35 |
| BGS | hole 1.96′ | +0.99 ± 1.25 | +1.05 ± 1.26 | +1.49 ± 1.28 |

Source: `data_sums.csv` (`route = T:f090/f150/f220`). The three bands move together: all negative in LRG 1, T220
included, where the tSZ is null; all positive in LRG 3 and BGS. The same pattern was seen at the 5′ beam and read there as
primary CMB common to the bands (`docs/tsz_planck_dust_results.md`, "The CMB term"). The hole changes the bands by under 10%
(LRG 1, BGS T090/T150) to 21% (BGS T220).

| Sample | Filter | `L1free` y [1e-12 sr], β | χ² / dof | `L1six` y [1e-12 sr] | χ² / dof |
|---|---|---|---|---|---|
| LRG 1 | CAP | 9.35 ± 2.90, β = 0.50 (grid edge) | 5.26 / 5 | 6.93 ± 2.50 | 5.74 / 6 |
| LRG 1 | hole 1.96′ | 8.22 ± 2.75, β = 0.50 (grid edge) | 5.43 / 5 | 5.93 ± 2.37 | 5.82 / 6 |
| LRG 2 | CAP | 3.31 ± 1.85, β = 3.25 (≥ 1.68) | 1.03 / 5 | 2.07 ± 2.52 | 2.51 / 6 |
| LRG 3 | CAP | −3.86 ± 3.24, β = 1.03 (≤ 1.95) | 1.15 / 5 | −2.37 ± 2.90 | 1.68 / 6 |
| LRG 4 | CAP | 0.29 ± 3.10, β = 2.71 (≥ 1.23) | 1.87 / 5 | −0.08 ± 3.28 | 1.90 / 6 |
| BGS | CAP | 0.37 ± 1.10, β = 3.50 (grid edge) | 11.12 / 5 | 0.17 ± 1.44 | 12.77 / 6 |

Source: `data_sums.csv` (`route = L1free`, `L1six`; `beta`, `beta_lo`, `beta_hi`, `beta_interval`, `free_at_grid_edge`,
`chi2`, `dof`); `L1free_outer6` equals `L1free` here. **The three-band y is not usable at these apertures**: with no
CMB term, the common offset of the three bands is absorbed by the dust and tSZ terms (LRG 3 negative; LRG 1 at 1.9–2.6 times
the fiducial y map, β at the lower grid edge in `L1free`; BGS consistent with zero and a poor fit). It is listed for completeness
and not used below. The hole rows also carry the beam mismatch (1.88′ bands, 1.6′ simulations).

### 5.3 τ from the kSZ

Sums, units 1e-8 sr:

| Sample | CAP | hole 1.96′ | hole 2.59′ | jackknife / bootstrap error (CAP) |
|---|---|---|---|---|
| LRG 1 | −1.57 ± 1.25 (−1.25σ) | −1.49 ± 1.18 | −1.42 ± 1.13 | 1.57 |
| LRG 2 | +1.54 ± 1.03 (1.5σ) | +1.42 ± 0.98 | +1.35 ± 0.94 | 1.60 |
| LRG 3 | +0.50 ± 1.38 (0.4σ) | +0.41 ± 1.30 | +0.37 ± 1.25 | 1.89 |
| LRG 4 | −0.22 ± 1.72 (−0.1σ) | −0.26 ± 1.62 | −0.27 ± 1.55 | 1.47 |
| BGS | +1.42 ± 0.74 (1.9σ) | +1.30 ± 0.70 | +1.22 ± 0.67 | 1.78 |

Source: `data_tau.csv` (`selection = full`, `convention = catalogue_mean`; `tau_sum_outer`, `err_jk`, `err_boot`,
`snr_jk`). **τ is not detected at these apertures in any sample**, so there is no τ or temperature check in this test; the
jackknife error is 1.5–1.9 times the bootstrap (1.17–1.35 at 1–6′), as expected if large-scale CMB fluctuations correlate
objects within a patch.

### 5.4 Fraction kept by each hole

| Sample | Route | CAP S/N | hole 1.96′ | hole 2.59′ | flag |
|---|---|---|---|---|---|
| LRG 1 | `nilc-fid` | 5.4 | 0.840 ± 0.027 | 0.744 ± 0.041 | |
| LRG 1 | `nilc-cib_b1.6_T24.0` | 6.4 | 0.846 ± 0.021 | 0.767 ± 0.031 | |
| LRG 1 | T090 | −3.2 | 0.922 ± 0.011 | 0.872 ± 0.017 | |
| LRG 2 | `nilc-fid` | 2.6 | 0.72 ± 0.10 | 0.57 ± 0.14 | low S/N |
| LRG 2 | `nilc-cib_b1.6_T24.0` | 4.1 | 0.777 ± 0.047 | 0.679 ± 0.065 | |
| LRG 3 | `nilc-fid` | 2.7 | 0.77 ± 0.07 | 0.66 ± 0.10 | low S/N |
| LRG 3 | `nilc-cib_b1.6_T24.0` | 4.2 | 0.809 ± 0.035 | 0.739 ± 0.048 | |
| LRG 4 | `nilc-fid` | 0.6 | not meaningful | not meaningful | low S/N |
| LRG 4 | `nilc-cib_b1.6_T24.0` | 2.2 | 0.72 ± 0.11 | 0.60 ± 0.15 | low S/N |
| BGS | `nilc-fid` | 5.9 | 0.916 ± 0.020 | 0.817 ± 0.032 | |
| BGS | `nilc-cib_b1.6_T24.0` | 6.6 | 0.898 ± 0.017 | 0.820 ± 0.027 | |

Source: `retained_data.csv` (`selection = full`; `fraction`, `fraction_err_joint`, `snr_sum_cap`, `low_snr_flag`). The
direct jackknife of the ratio (`fraction_err_jk_direct`) agrees with the linearised error to 1e-5 for LRG 1; ignoring the
correlation between filters (`fraction_err_if_independent`) would give 0.23 instead of 0.027. Every τ, T150 and T220 row,
every T090 row but LRG 1's, and every three-band row but LRG 1 `L1free` are flagged (CAP denominator |S/N| < 3) and are
left out.

At 5–15′ the fiducial and the CIB-deprojected maps keep the same fraction for LRG 1 (0.840 and 0.846), whereas at 1–6′ the
central-hole v2 filter kept 0.669 and 0.548 (`docs/tsz_hole_filter_results.md` section 4.4). The 220 GHz band, which at
1–6′ lost 68–91% of its signal to the hole, is not detected here (flagged).

### 5.5 The random-position term

The `random-s1` stack alone, CAP sums (1e-12 sr; the holes are within 0.1e-12 of these):

| Sample | `nilc-fid` | `nilc-cib_b1.6_T24.0` | in units of data minus random (fid / cib) |
|---|---|---|---|
| LRG 1 | −0.59 ± 0.63 | −0.52 ± 0.67 | −0.16 / −0.11 |
| LRG 2 | +1.09 ± 0.58 | +1.22 ± 0.63 | +0.79 / +0.53 |
| LRG 3 | +0.76 ± 0.61 | +0.73 ± 0.64 | +0.45 / +0.26 |
| LRG 4 | +1.43 ± 0.80 | +1.16 ± 0.85 | +2.61 / +0.54 |
| BGS | +0.74 ± 0.46 | +0.68 ± 0.54 | +0.36 / +0.28 |

Source: `$TSZ/stacks/wide_hole_{sample}_diskring_r5-15-n6/DESIY3_{sample}_random-s1_none.npz` (`profile` summed over the
six apertures by this write-up, error from the `cov_jk` block); the same summation of the data-minus-random file gives the
sums of section 5.1. Only one random set (1 × N) exists at these apertures. The random term is within 2σ of zero
everywhere, but positive at 1.3–1.9σ in LRG 2–4 and BGS and comparable to the signal in LRG 2–4, so the LRG 2–4
data-minus-random sums depend on it at the level of their own errors. It is nearly the same on both y maps (fid − cib
between −0.27 and +0.13 e-12 sr), so it does not drive the difference of section 5.7.

### 5.6 At native resolution against the 5′-beam values

The CAP of this run against the same CAP, apertures, objects and randoms at the 5′ common beam (`$TSZ/planck_dust/y_cap5_*.csv`),
y maps only:

| Sample | Map | native / 5′ per aperture, R = 5′ … 15′ | native / 5′, sum (this write-up) |
|---|---|---|---|
| LRG 1 | `nilc-fid` | 1.33, 1.16, 1.05, 1.02, 1.12, 1.15 (± 0.35–0.44) | 1.11 |
| LRG 1 | `nilc-cib_b1.6_T24.0` | 1.22, 1.18, 1.09, 1.04, 1.09, 1.12 (± 0.27–0.38) | 1.10 |
| LRG 2 | `nilc-fid` | 1.42, 1.13, 1.04, 1.01, 0.97, 0.92 | 1.04 |
| LRG 3 | `nilc-fid` | 1.63, 1.03, 1.10, 1.05, 1.08, 0.99 | 1.08 |
| BGS | `nilc-fid` | 1.65, 0.97, 1.06, 1.18, 1.05, 1.02 (± 0.29–0.63) | 1.08 |

Source: `$TSZ/wide_hole/compare_widemask/cap5.csv` (`native_over_5arcmin`, `err_if_independent`; sums of `native` and
`beam_5arcmin` by this write-up). **Different beams; the errors are treated as independent, which they are not (the same
objects on the same sky), so they are overestimates.** The CAP's response to a profile depends on the beam: at R = 5′ the
5′ beam moves signal from the disc into the ring, so the native value is higher (1.2–1.7); from R = 9′ the two agree to
0.92–1.18. The six-band y of the 5′ analysis has no native counterpart (section 5.2).

What matters for objection 2 is data over simulation, each at its own beam. For LRG 1 against the unmasked lensing-calibrated
sample `lensfit`, sums over 5–15′:

| Simulation | 5′ beam, `nilc-fid` / CIB-deprojected | native, CAP, `nilc-fid` / CIB-deprojected | native, hole 1.96′, `nilc-fid` |
|---|---|---|---|
| FLAMINGO L1_m9 | 0.77 ± 0.15 / 0.99 ± 0.16 | 0.81 ± 0.15 / 1.03 ± 0.16 | 0.98 ± 0.20 |
| FLAMINGO fgas−8σ | 0.76 ± 0.14 / 0.97 ± 0.15 | 0.79 ± 0.15 / 1.00 ± 0.16 | 0.90 ± 0.19 |
| FLAMINGO Jet fgas−4σ | 0.79 ± 0.15 / 1.02 ± 0.16 | 0.83 ± 0.16 / 1.06 ± 0.17 | 0.96 ± 0.20 |

Sources: `$TSZ/planck_dust/sims/summary.csv` (`range = all`, `variant = lensfit`, `data_source = nilc-*`; `sum_ratio`,
`sum_ratio_err`); `$TSZ/wide_hole/compare_widemask/headline.csv` (`variant = lensfit`; `ratio_cap`, `err_cap`,
`ratio_diskring_hole1.96`). The same comparison for the other samples: LRG 2 0.33–0.35 (5′) against 0.32–0.34 (native,
`lensfit`, fid), LRG 3 0.40–0.43 against 0.40–0.44, BGS 0.41–0.45 against 0.42–0.45 (`headline.csv`; the 5′ rows
from the same `summary.csv`).

---

## 6. Simulations

### 6.1 Sample variants

The simulated samples are the hole run's selections (`$TSZ/sims/hole/selections/`, read only), restacked per halo with the
three filters on ThumbStack's stamp (SimulationStacker `scripts/tsz/wide_hole_restack.py`, S83). Variants carried: `paper`,
`lensfit`, `centrals`, `cap2e14`, their cluster-masked twins `mask_lensfit`, `mask_centrals`, `mask_cap2e14`, and in the
default summary also `scatter0.2`, `cap1e14` and the HOD samples (LRG only); new here, `widemask_lensfit`,
`widemask_centrals`, `widemask_cap2e14` (S87). Targets: LRG_z1, LRG_z2, LRG_z34 (LRG 3 and 4 as `<variant>_LRG_z{3,4}`) and
BGS; FLAMINGO snapshots 67, 62, 57, 71 and TNG300-1 snapshots 67, 57, 50, 80.

**Lensing status.** Each `widemask_<v>` keeps the lensing-calibrated density and fit record of its parent `mask_<v>` (the
sidecar's `fit_record`, `tail_variant`), not refitted; so it inherits the parent's S61 status:

| Variant (parent) | LRG 1 | LRG 2 | LRG 3 | LRG 4 | BGS |
|---|---|---|---|---|---|
| `widemask_lensfit` (`mask_lensfit`) | consistent | lensing-only: no | lensing-only: yes | not calibrated | excluded (mask families) |
| `widemask_cap2e14` (`mask_cap2e14`) | consistent | lensing-only: yes | lensing-only: yes | not calibrated | consistent (L1_m9, Jet; fgas−8σ fails τ) |
| `widemask_centrals` (`mask_centrals`) | excluded by the lensing | lensing-only: yes | not calibrated (L1_m9) | not calibrated | excluded (mask family); `centrals` itself is consistent |

Sources: `$TSZ/hole/compare/headline_variants.csv` (`lensing_consistent`, `calibrated`) and
`docs/tsz_hole_filter_results.md` section 5.1 (the lensing-only lists from `$TSZ/mass_tail/summary/headline_range.csv`).

### 6.2 The cluster mask at these apertures

**The data's rule.** An object is kept in all six apertures only if no masked pixel lies within 21.2′ (section 2.2).
Cluster holes in the mask have a 6.0′ radius, so in the data no kept galaxy lies within 6.0 + 21.2 = 27.2′ of a masked
cluster.

**The existing `mask_*` variants are not usable here.** They drop galaxies within 6.0 + 6.339 = 12.339′ of the masked
clusters (S64), the reach of the 1–6′ filter. At 5–15′ the compensating ring of a remaining galaxy reaches 21.2′, so it can
contain a masked cluster (whose y is in the simulated map: the mask removes galaxies, not the cluster's signal), and the
simulated CAP of the masked sample is suppressed from R = 11′ on, or negative. Simulated CAP per aperture, FLAMINGO L1_m9,
full sample (1e-13 sr):

| Sample, variant | R = 5′ | 7′ | 9′ | 11′ | 13′ | 15′ |
|---|---|---|---|---|---|---|
| LRG 1 `lensfit` | 4.27 | 5.62 | 6.88 | 8.05 | 9.30 | 10.8 |
| LRG 1 `mask_lensfit` | 3.94 | 5.02 | 5.09 | 3.14 | 1.66 | 2.05 |
| LRG 1 `widemask_lensfit` | 3.92 | 5.11 | 6.17 | 7.20 | 8.23 | 9.20 |
| LRG 1 `mask_centrals` | 2.38 | 3.07 | 3.00 | 0.91 | −0.64 | −0.27 |
| BGS `mask_centrals` | 1.37 | 1.59 | 0.89 | −1.68 | −3.98 | −4.58 |
| BGS `widemask_centrals` | 1.41 | 1.86 | 2.48 | 3.26 | 4.04 | 4.72 |

Source: `$TSZ/sims/wide_hole/summary_widemask/summary_{LRG_z1,BGS}.npz` (`y[sim, variant, group = full, filter = cap, R]`).
Data over simulation with the `mask_*` variants (FLAMINGO L1_m9, `nilc-fid`, CAP → hole 1.96′ → hole 2.59′): LRG 1
`mask_lensfit` 1.74 → 3.51 → 6.21; LRG 1 `mask_cap2e14` 2.98 → 11.3 → −82; BGS `mask_centrals` −3.17 → −1.78 → −1.44
(`headline.csv`). For LRG 2–3 the `mask_*` ratios are less extreme but still inflated (0.52–0.75 for the CAP against
0.37–0.61 with `widemask_*`). The simulated hole fractions of the `mask_*` variants are as broken (LRG 1 `mask_centrals`
−0.04, BGS `mask_cap2e14` −0.66; `sims.csv`). **None of the `mask_*` rows is used below.**

**The new `widemask_*` variants** (S87) follow the data's rule: the members of each `mask_<v>` minus every galaxy within
27.213′ of one of the same masked clusters (projected, periodic), in all apertures; no refill; the density is not refitted.

| Target | Fraction dropped (FLAMINGO) | Fraction dropped (TNG300-1) | Masked clusters in the box (FLAMINGO / TNG) | Lensing ΔΣ sum, widemask / mask |
|---|---|---|---|---|
| LRG 1 | 0.065–0.066 | 0.022–0.023 | 111 / 3 | 0.996–0.999 (TNG 0.998–1.002) |
| LRG 2 | 0.060–0.062 | 0.019–0.023 | 51 / 1 | 0.996–1.001 (TNG 0.979–0.997) |
| LRG 3 | 0.048–0.050 | 0 | 25 / 0 | 0.993–0.998 (TNG 1) |
| LRG 4 | 0.016–0.017 | 0 | 9 / 0 | 0.999–1.002 (TNG 1) |
| BGS | 0.043–0.044 | 0.010 | 176 / 4 | 0.996–1.000 (TNG 1.001–1.002) |

Source: `$TSZ/sims/wide_hole/widemask/{target}/{sim}.json` (`fraction_dropped`, `n_clusters_box`, `ds_sum.ratio`: the v2
filter's simulated ΔΣ summed over R0 ≥ 2.875′, widemask over the masked parent). In TNG300-1 at the LRG 3–4 redshift there is
no masked cluster in the box, so `widemask_*` = `mask_*` there. The lensing changes by at most 2.1%, so the inherited
calibration is a fair approximation; the density not being refitted is an approximation.

**Three caveats on the like-for-like comparison.** (1) The data's mask removes 83% of the objects, mostly for reasons other
than clusters (point-source and extended-source holes, the Galactic cut); no simulated variant models those, and whether the
kept 16.5% are representative of the catalogue in y was not tested. (2) The unmasked variants are not like for like either:
the data have no objects within 27.2′ of a masked cluster. (3) The simulated CAP sum of `widemask_*` over that of the
unmasked twin is 0.83–0.92 in FLAMINGO for LRG 1–3 and BGS (0.97–0.98 for LRG 4, which loses 1.6% of its galaxies) and
0.84–1.00 in TNG300-1 (`sims.csv`, `y_sum`, CAP, full sample, ratio by this write-up). This compares different samples
(the masked parent, refitted to the lensing after its 12.3′ drop, then the 27.2′ drop), so it is not the effect of the wide
drop alone: at R = 5′, where no masked cluster can reach the ring, `mask_lensfit` and `widemask_lensfit` are already both
0.92 of `lensfit` (LRG 1, L1_m9; section 6.2 table), and TNG300-1 LRG 2 gives 0.85 with a 2% drop. The like-for-like
comparison is the `widemask_*` rows; the unmasked rows are shown next to them for the size of the effect.

### 6.3 Fraction of y kept by the hole in the simulations

| Sample | Data, `nilc-fid` | Data, CIB-deprojected | `widemask_lensfit` / `_centrals` / `_cap2e14`, L1_m9 | All non-`mask_*` variants: L1_m9 / fgas−8σ / Jet fgas−4σ / TNG300-1 | Data − simulation (fid; cib) |
|---|---|---|---|---|---|
| LRG 1 | 0.840 ± 0.027 | 0.846 ± 0.021 | 0.679 / 0.655 / 0.677 | 0.63–0.69 / 0.70–0.75 / 0.69–0.74 / 0.56–0.67 | 3.2–7.9σ; 4.4–10.0σ |
| LRG 2 | 0.72 ± 0.10 (flag) | 0.777 ± 0.047 | 0.646 / 0.642 / 0.656 | 0.63–0.68 / 0.69–0.73 / 0.69–0.73 / 0.56–0.65 | –; 1.0–3.9σ |
| LRG 3 | 0.77 ± 0.07 (flag) | 0.809 ± 0.035 | 0.619 / 0.628 / 0.623 | 0.62–0.65 / 0.67–0.72 / 0.68–0.72 / 0.59–0.60 | –; 2.5–5.3σ |
| BGS | 0.916 ± 0.020 | 0.898 ± 0.017 | 0.770 / 0.723 / 0.755 | 0.72–0.78 / 0.77–0.82 / 0.75–0.80 / 0.62–0.76 | 5.0–11.5σ; 4.7–11.9σ |

Sources: `retained_data.csv`; `$TSZ/wide_hole/compare_widemask/sims.csv` (`y_fraction`, `y_fraction_err` 0.002–0.007;
`group = full`, `filter = diskring_hole1.96`; LRG 3 rows exclude the `_LRG_z4` variants); the significance is
(data − simulation)/√(σ_data² + σ_sim²) by this write-up. Under the 2.59′ hole: data 0.744 ± 0.041 (LRG 1) and
0.817 ± 0.032 (BGS) against 0.55–0.56 and 0.62–0.65 for the `widemask_*` L1_m9 samples. **As at 1–6′, the data keep more y
outside the hole than every simulated sample**, for LRG 1 and BGS on both y maps (the 1–6′ test gave 0.669 against 0.28–0.52
for LRG 1). The simulated τ fractions are 0.74–0.78 (LRG 1, L1_m9; `tau_fraction`); the data τ fraction is not meaningful.

---

## 7. Data over simulation

### 7.1 FLAMINGO L1_m9, the like-for-like (`widemask_*`) variants, with the unmasked twins for scale

Sums over R = 5–15′, CAP → hole 1.96′ → hole 2.59′:

| Sample | Variant (lensing status) | `nilc-fid` | CIB-deprojected |
|---|---|---|---|
| LRG 1 | `widemask_lensfit` (consistent) | 0.91 ± 0.17 → 1.13 ± 0.24 → 1.22 ± 0.27 | 1.16 ± 0.18 → 1.45 ± 0.25 → 1.60 ± 0.29 |
| LRG 1 | `widemask_cap2e14` (consistent) | 1.16 ± 0.21 → 1.43 ± 0.30 → 1.53 ± 0.34 | 1.47 ± 0.23 → 1.83 ± 0.32 → 2.00 ± 0.36 |
| LRG 1 | `widemask_centrals` (excluded) | 1.32 ± 0.25 → 1.70 ± 0.36 → 1.78 ± 0.40 | 1.68 ± 0.26 → 2.17 ± 0.38 → 2.33 ± 0.43 |
| LRG 1 | `lensfit`, unmasked | 0.81 ± 0.15 → 0.98 ± 0.20 → 1.05 ± 0.24 | 1.03 ± 0.16 → 1.26 ± 0.22 → 1.38 ± 0.25 |
| LRG 1 | `paper` (not calibrated) | 0.53 ± 0.10 → 0.70 ± 0.15 → 0.77 ± 0.17 | 0.67 ± 0.11 → 0.90 ± 0.16 → 1.01 ± 0.19 |
| LRG 2 | `widemask_cap2e14` (lensing-only) | 0.42 ± 0.16 → 0.46 ± 0.23 → 0.43 ± 0.27 | 0.69 ± 0.17 → 0.82 ± 0.24 → 0.84 ± 0.28 |
| LRG 2 | `widemask_centrals` (lensing-only) | 0.46 ± 0.18 → 0.52 ± 0.26 → 0.48 ± 0.30 | 0.76 ± 0.19 → 0.93 ± 0.28 → 0.94 ± 0.31 |
| LRG 2 | `widemask_lensfit` (lensing-only: no) | 0.37 ± 0.15 → 0.42 ± 0.21 → 0.40 ± 0.25 | 0.62 ± 0.15 → 0.74 ± 0.22 → 0.78 ± 0.26 |
| LRG 2 | `lensfit`, unmasked | 0.34 ± 0.13 → 0.37 ± 0.19 → 0.35 ± 0.22 | 0.56 ± 0.14 → 0.66 ± 0.20 → 0.68 ± 0.22 |
| LRG 3 | `widemask_lensfit` (lensing-only) | 0.50 ± 0.19 → 0.63 ± 0.28 → 0.64 ± 0.32 | 0.82 ± 0.20 → 1.08 ± 0.29 → 1.17 ± 0.33 |
| LRG 3 | `widemask_cap2e14` (lensing-only) | 0.53 ± 0.20 → 0.66 ± 0.29 → 0.67 ± 0.33 | 0.87 ± 0.21 → 1.13 ± 0.31 → 1.22 ± 0.35 |
| LRG 3 | `lensfit`, unmasked | 0.44 ± 0.16 → 0.54 ± 0.24 → 0.54 ± 0.27 | 0.72 ± 0.17 → 0.92 ± 0.25 → 0.99 ± 0.28 |
| LRG 4 | `widemask_lensfit` (not calibrated) | 0.17 ± 0.29 → 0.06 ± 0.41 → −0.05 ± 0.46 | 0.67 ± 0.30 → 0.73 ± 0.44 → 0.71 ± 0.49 |
| BGS | `widemask_cap2e14` (consistent) | 0.74 ± 0.13 → 0.90 ± 0.16 → 0.95 ± 0.18 | 0.89 ± 0.13 → 1.06 ± 0.17 → 1.14 ± 0.19 |
| BGS | `widemask_centrals` (excluded; `centrals` consistent) | 1.14 ± 0.20 → 1.44 ± 0.25 → 1.50 ± 0.28 | 1.37 ± 0.21 → 1.70 ± 0.27 → 1.81 ± 0.30 |
| BGS | `widemask_lensfit` (excluded) | 0.46 ± 0.08 → 0.55 ± 0.10 → 0.58 ± 0.11 | 0.56 ± 0.08 → 0.65 ± 0.10 → 0.70 ± 0.11 |
| BGS | `centrals`, unmasked (consistent) | 0.97 ± 0.17 → 1.18 ± 0.21 → 1.21 ± 0.23 | 1.17 ± 0.18 → 1.39 ± 0.22 → 1.45 ± 0.24 |

Source: `$TSZ/wide_hole/compare_widemask/headline.csv` (`selection = full`, `sim = FLAMINGO_L1_m9_{67,62,57,71}`;
`ratio_cap`, `err_cap`, `ratio_diskring_hole1.96`, `err_diskring_hole1.96`, `ratio_diskring_hole2.59`,
`err_diskring_hole2.59`). The errors are 16–22% of the ratio for LRG 1 and BGS, 25–65% for LRG 2–3, and larger than the
ratio for LRG 4 on the fiducial map. LRG 4's fiducial-map ratios are those of a y sum at 0.6σ and are not interpreted.
The unmasked LRG 2 `lensfit` is not lensing-consistent either (lensing-only: no).

**The hole raises the ratio.** Hole 1.96′ minus CAP, LRG 1 `widemask_lensfit`: +0.22 ± 0.07 (fid), +0.29 ± 0.07 (cib);
BGS `widemask_cap2e14` +0.16 ± 0.03 and +0.17 ± 0.04; LRG 2 `widemask_cap2e14` +0.04 ± 0.08; LRG 3 `widemask_lensfit`
+0.12 ± 0.10 (`diff_diskring_hole1.96_minus_cap`, `diff_diskring_hole1.96_err`, joint jackknife and paired bootstrap).

**The inner part** (CAP minus hole 1.96′, data over simulation): LRG 1 `widemask_lensfit` 0.45 ± 0.07 (fid), 0.56 ± 0.07
(cib), against 0.91 and 1.16 for the whole CAP; BGS `widemask_cap2e14` 0.26 ± 0.07 and 0.37 ± 0.07 against 0.74 and 0.89
(`inner_diskring_hole1.96_ratio`, `_err`). As at 1–6′, what lies within 1.96′ is lower in the data, relative to the
simulations, than what lies outside.

### 7.2 Per aperture: does the ratio rise with R?

Data over FLAMINGO L1_m9, `widemask_lensfit` (LRG 1–4; BGS also `widemask_cap2e14`), CAP:

| Sample | Map | R = 5′ | 7′ | 9′ | 11′ | 13′ | 15′ | R15′ − R5′ |
|---|---|---|---|---|---|---|---|---|
| LRG 1 | fid | 0.50 ± 0.13 | 0.64 ± 0.17 | 0.73 ± 0.22 | 0.90 ± 0.24 | 1.17 ± 0.27 | 1.14 ± 0.30 | +0.65 ± 0.32 (2.0σ) |
| LRG 1 | cib | 0.52 ± 0.13 | 0.82 ± 0.18 | 1.03 ± 0.22 | 1.21 ± 0.24 | 1.45 ± 0.28 | 1.42 ± 0.32 | +0.90 ± 0.34 (2.7σ) |
| LRG 2 | fid | 0.43 ± 0.11 | 0.44 ± 0.14 | 0.42 ± 0.17 | 0.39 ± 0.21 | 0.33 ± 0.23 | 0.32 ± 0.24 | −0.12 ± 0.26 |
| LRG 2 | cib | 0.40 ± 0.11 | 0.64 ± 0.15 | 0.66 ± 0.17 | 0.68 ± 0.21 | 0.63 ± 0.24 | 0.62 ± 0.25 | +0.22 ± 0.26 |
| LRG 3 | fid | 0.49 ± 0.14 | 0.40 ± 0.19 | 0.49 ± 0.23 | 0.52 ± 0.26 | 0.56 ± 0.28 | 0.50 ± 0.32 | +0.02 ± 0.35 |
| LRG 3 | cib | 0.49 ± 0.15 | 0.64 ± 0.20 | 0.80 ± 0.24 | 0.89 ± 0.27 | 0.96 ± 0.29 | 0.90 ± 0.32 | +0.41 ± 0.35 (1.2σ) |
| LRG 4 | fid | 0.70 ± 0.23 | 0.60 ± 0.28 | 0.39 ± 0.34 | 0.10 ± 0.40 | −0.15 ± 0.44 | −0.03 ± 0.48 | −0.73 ± 0.52 |
| BGS (`widemask_lensfit`) | fid | 0.26 ± 0.07 | 0.23 ± 0.08 | 0.38 ± 0.09 | 0.57 ± 0.10 | 0.56 ± 0.12 | 0.56 ± 0.14 | +0.30 ± 0.15 (2.0σ) |
| BGS (`widemask_lensfit`) | cib | 0.22 ± 0.07 | 0.33 ± 0.08 | 0.48 ± 0.10 | 0.69 ± 0.11 | 0.66 ± 0.12 | 0.66 ± 0.15 | +0.44 ± 0.16 (2.8σ) |
| BGS (`widemask_cap2e14`) | fid | 0.42 ± 0.11 | 0.39 ± 0.14 | 0.64 ± 0.16 | 0.93 ± 0.17 | 0.88 ± 0.18 | 0.83 ± 0.21 | – |

Source: `$TSZ/wide_hole/compare_widemask/ratio_bins.csv` (`ratio`, `err`). The per-aperture errors are strongly correlated
(each CAP contains the smaller ones), so the last column is computed by this write-up from the joint jackknife samples
(`$TSZ/wide_hole/compare/joint_jk/{sample}.npz`, `samples_0_full`) with the simulated profile
(`summary_widemask/summary_*.npz`) held fixed: data error only, the simulation's bootstrap error is about 1%. Comparing the
mean of R = 11–15′ with that of 5–7′ instead gives 1.9σ (LRG 1 fid), 2.4σ (LRG 1 cib), 2.7σ (BGS fid) and 3.1σ (BGS cib).
Under the 1.96′ hole the LRG 1 rise is 0.59 ± 0.20 → 1.36 ± 0.39 (1.8σ fid; 2.5σ cib). The sample variant changes the
normalisation, not the shape: the BGS `widemask_cap2e14` row has the same profile as `widemask_lensfit`, scaled.

**Continuity with 1–6′.** At R = 5′ LRG 1 is at 0.50 ± 0.13 of `widemask_lensfit`; the central-hole v2 filter at
R0 = 2.875–6′ gave 0.59 ± 0.05 for its parent `mask_lensfit` (section 7.4). The two scales meet at about 0.5–0.6; the rise
happens beyond R = 7′.

### 7.3 The other simulations

Ranges over the lensing-consistent (LRG 1, BGS) or lensing-only (LRG 2, 3) `widemask_*` variants of the three FLAMINGO runs,
CAP → hole 1.96′ → hole 2.59′:

| Sample | Variants | `nilc-fid` | CIB-deprojected |
|---|---|---|---|
| LRG 1 | `widemask_lensfit`, `widemask_cap2e14` (six rows) | 0.88–1.18 → 1.02–1.43 → 1.07–1.53 | 1.12–1.49 → 1.30–1.83 → 1.40–2.00 |
| LRG 2 | `widemask_centrals`, `widemask_cap2e14` (six rows) | 0.40–0.46 → 0.40–0.52 → 0.37–0.48 | 0.66–0.76 → 0.72–0.93 → 0.73–0.94 |
| LRG 3 | `widemask_lensfit`, `widemask_cap2e14` (six rows) | 0.45–0.53 → 0.50–0.66 → 0.50–0.67 | 0.73–0.87 → 0.86–1.13 → 0.92–1.22 |
| LRG 4 | all three `widemask_*`, none calibrated | 0.15–0.20 → 0.05–0.07 → −0.05 to −0.04 | 0.60–0.77 → 0.61–0.84 → 0.59–0.79 |
| BGS | `widemask_cap2e14`, L1_m9 and Jet (fgas−8σ: none consistent) | 0.74–0.85 → 0.90–0.99 → 0.95–1.03 | 0.89–1.02 → 1.06–1.17 → 1.14–1.24 |

Source: `headline.csv` (FLAMINGO only; ranges by this write-up). Errors per row: 0.16–0.22 (LRG 1, CAP), 0.15–0.18
(LRG 2), 0.17–0.21 (LRG 3), 0.13–0.15 (BGS). For a given variant the three FLAMINGO runs agree within 0.05 on the CAP for
LRG 1–3 (fgas−8σ lowest); for BGS `widemask_cap2e14` is 0.74 (L1_m9) against 0.85 (Jet). TNG300-1 (`ratio_sums.csv`, `sim = TNG300-1_*`): LRG 1 `widemask_lensfit` 0.95 ± 0.18 → 1.30 ± 0.28
(fid), `widemask_cap2e14` 1.19 → 1.60; LRG 2 `widemask_cap2e14` 0.47 → 0.56; LRG 3 `widemask_lensfit` 0.45 → 0.57 (no
clusters in the box); BGS `widemask_cap2e14` 0.65 → 0.82 (`widemask_lensfit` not calibrated in TNG300-1).

With the HOD samples (default summary, unmasked, so not like for like; FLAMINGO L1_m9, fid, CAP → hole 1.96′): LRG 1
`hod_fit` 0.84 ± 0.16 → 1.06 ± 0.22, `hod_fit_nocap` 0.71 → 0.88; LRG 3 `hod_fit` 0.47 → 0.58 (`compare/headline.csv`).
At 1–6′ the same `hod_fit` gave 0.44–0.53 under the central-hole v2 filter (`docs/tsz_hole_filter_results.md` section 6.2).

### 7.4 Against the 1–6′ central-hole v2 filter

The same samples and the matching cluster mask at each scale (1–6′: `mask_*`, sized for that filter; 5–15′: `widemask_*`),
FLAMINGO L1_m9:

| Sample, variant | Map | 1–6′: v2 filter → hole 1.96′ | 5–15′: CAP → hole 1.96′ | 5–15′ hole − 1–6′ hole |
|---|---|---|---|---|
| LRG 1, `(wide)mask_lensfit` | fid | 0.405 ± 0.029 → 0.591 ± 0.048 | 0.91 ± 0.17 → 1.13 ± 0.24 | +0.54 ± 0.24 |
| LRG 1, `(wide)mask_lensfit` | cib | 0.435 ± 0.030 → 0.519 ± 0.051 | 1.16 ± 0.18 → 1.45 ± 0.25 | +0.93 ± 0.26 |
| LRG 1, `(wide)mask_cap2e14` | fid | 0.521 ± 0.037 → 0.831 ± 0.067 | 1.16 ± 0.21 → 1.43 ± 0.30 | +0.60 ± 0.31 |
| LRG 2, `(wide)mask_cap2e14` | fid | 0.441 ± 0.031 → 0.806 ± 0.067 | 0.42 ± 0.16 → 0.46 ± 0.23 | −0.35 ± 0.24 |
| LRG 2, `(wide)mask_cap2e14` | cib | 0.472 ± 0.031 → 0.708 ± 0.067 | 0.69 ± 0.17 → 0.82 ± 0.24 | +0.11 ± 0.25 |
| LRG 3, `(wide)mask_lensfit` | fid | 0.316 ± 0.029 → 0.578 ± 0.070 | 0.50 ± 0.19 → 0.63 ± 0.28 | +0.05 ± 0.29 |
| LRG 3, `(wide)mask_lensfit` | cib | 0.340 ± 0.029 → 0.468 ± 0.071 | 0.82 ± 0.20 → 1.08 ± 0.29 | +0.61 ± 0.30 |
| BGS, `(wide)mask_cap2e14` | fid | 0.220 ± 0.032 → 0.518 ± 0.045 | 0.74 ± 0.13 → 0.90 ± 0.16 | +0.38 ± 0.16 |
| BGS, `(wide)mask_cap2e14` | cib | 0.230 ± 0.032 → 0.395 ± 0.045 | 0.89 ± 0.13 → 1.06 ± 0.17 | +0.66 ± 0.17 |

Sources: `$TSZ/hole/compare/headline.csv` (`ratio_v2`, `err_v2`, `ratio_hole1.96`, `err_hole1.96`, `sim =
FLAMINGO_L1_m9_*`, `variant = mask_*`); `$TSZ/wide_hole/compare_widemask/headline.csv`. The last column treats the two
errors as independent (by this write-up). They are not: the 5–15′ objects are a 16.5% subset of the 1–6′ objects, on the
same sky, so the true error of the difference is likely smaller, but the object sets also differ (section 6.2), which adds
a selection difference that the error does not cover. In significance: LRG 1 2.2σ (fid), 3.6σ (cib); BGS 2.3σ and 3.9σ;
LRG 3 0.2σ and 2.0σ; LRG 2 −1.4σ and 0.4σ.

### 7.5 The fiducial and the CIB-deprojected maps at these apertures

| Sample | CIB-deprojected − fiducial, CAP sum [1e-12 sr] | CIB/fid, 5–15′ CAP | CIB/fid, 1–6′ v2 filter | Difference per aperture R = 5′, 7′, 15′ [1e-13 sr] |
|---|---|---|---|---|
| LRG 1 | +0.98 ± 0.23 (4.2σ) | 1.27 | 1.07 | +0.09 ± 0.09, +0.93 ± 0.17, +2.51 ± 0.87 |
| LRG 2 | +0.90 ± 0.21 (4.3σ) | 1.65 | 1.07 | −0.13 ± 0.08, +0.93 ± 0.15, +2.70 ± 0.76 |
| LRG 3 | +1.08 ± 0.22 (4.9σ) | 1.64 | 1.08 | +0.01 ± 0.09, +1.02 ± 0.16, +3.14 ± 0.83 |
| LRG 4 | +1.60 ± 0.32 (5.0σ) | 3.9 | 1.11 | +0.10 ± 0.14, +1.42 ± 0.23, +4.62 ± 1.24 |
| BGS | +0.40 ± 0.14 (2.9σ) | 1.20 | 1.04 | −0.13 ± 0.05, +0.59 ± 0.10, +1.01 ± 0.55 |

Sources: computed by this write-up from `$TSZ/wide_hole/compare/joint_jk/{sample}.npz` (`profile_0_full`,
`samples_0_full`: the jackknife of the difference, 200 patches; the same procedure reproduces `err_jk` of `data_sums.csv`);
the 1–6′ ratios from the v2-filter sums of `$TSZ/hole/compare/data_sums.csv` as quoted in `docs/tsz_hole_filter_results.md`
section 4.1. Under the 1.96′ and 2.59′ holes the difference is 0.85–0.87 of the CAP's in LRG 1–3 (3.9–4.8σ).

In words: at 5–15′ the two y maps differ by 4–5σ in every LRG bin, by about the same absolute amount in LRG 1–3
(0.9–1.1e-12 sr), so the fractional difference is largest where the fiducial y is smallest (LRG 2–4). The difference is
consistent with zero at R = 5′ in LRG 1–4 (within 1.6σ; BGS −0.13 ± 0.05), jumps at R = 7′ (5.5–6.4σ in each LRG bin) and
keeps growing to 15′; the hole does not remove it.
At 1–6′ the two maps differed by 4–11% under the v2 filter. The random-position stacks barely differ between the maps
(section 5.5).

**What it could mean** (provisional; not tested here). Something correlated with the galaxy positions on scales beyond about
5′ is present in one map and not the other. The NILC maps are built to respond to y with unit gain in both, so true tSZ
cancels in the difference. Two readings fit: (a) CIB clustered around the galaxies (from neighbouring galaxies over several
arcminutes), which the deprojection removes and which leaks into the fiducial y map with a negative sign, so the fiducial y
is biased low at these apertures; (b) a residual of the deprojected map's own construction (its higher noise, the assumed
CIB spectrum, other components that the extra constraint lets through) that correlates with the galaxies. Its near-equal
size in angle across LRG bins at different redshifts is not obviously the profile of a halo-scale component. This test
cannot tell (a) from (b), and the fid−cib difference is the only handle on extended dust here (no dust model, the 220 GHz
band not detected).

---

## 8. What this test can and cannot show

**What it can show.** A source confined to the galaxy — a point source or anything within about 1′ after the beam — keeps
2.2% (1.96′ hole) or 0.12% (2.59′) of its CAP response at the y maps' beam, at every aperture, with no assumption on its
spectrum and no smoothing to a 5′ beam (section 3). If the LRG 1 agreement with the simulations at 5–15′ had come from
central CIB spread by the 5′ beam, or from the six-band dust model, it would not survive at native resolution under the
hole. It does (section 5.6, 7.1).

**What it cannot show.**

- *Precision.* The data-over-simulation errors are 16–22% of the ratio for LRG 1 and BGS, 25–65% for LRG 2–3; LRG 4's
  fiducial-map y is at 0.6σ. The rise with R is a 2–3σ effect (section 7.2).
- *τ and temperature.* τ is not detected at these apertures (|S/N| ≤ 1.9), so there is no τ check and no temperature here,
  and the "y without τ" argument of the 1–6′ test cannot be repeated.
- *The mask.* The like-for-like simulated samples (`widemask_*`) model only the cluster holes, drop 0–7% of the galaxies
  without refitting the density (lensing changed by ≤ 2.1%), and inherit the parent's calibration. The data keep 16.5% of the
  objects; the point-source and other holes, which remove most of them, are modelled by no variant, and whether the kept
  objects are representative in y was not tested (a v2-filter stack on the same 16.5% would test it).
- *Extended dust.* The hole removes a central source, not CIB from neighbours or a correlated large-scale component; no dust
  model is applied, the 220 GHz band is not detected and the three-band y is not usable at these apertures (section 5.2).
  The fid−cib difference (section 7.5) is the only handle, and it is large.
- *Lensing calibration.* LRG 4 is not lensing-calibrated (every variant). For BGS `lensfit` is excluded by the lensing; only
  `widemask_cap2e14` is S61-consistent among the like-for-like variants (L1_m9, Jet), while `centrals` is consistent but its
  masked twin is excluded by the mask family. For LRG 2–3 the lensing-only criteria are used. The lensing calibrates scales
  below 6.3′, not the 10–21′ that the large apertures and their rings reach (two-halo terms).
- *The random-position term.* One random set; at 1.3–1.9σ and comparable to the signal in LRG 2–4 (section 5.5).
- *The beam.* The y maps and the simulations share the 1.6′ beam; the band rows (not used) do not.

---

## 9. Provisional reading (the session's): objection 2

1. **The 5′ result for LRG 1 does not rest on the 5′ beam or on the dust model.** At native resolution, without any dust
   model and on the same objects, LRG 1 data over the unmasked lensing-calibrated sample is 0.79–0.83 on the fiducial map
   and 1.00–1.06 on the CIB-deprojected map over three FLAMINGO runs, against 0.76–0.79 and 0.97–1.02 at the 5′ beam
   (section 5.6). Removing the central 1.96′ raises it (+0.22 ± 0.07 against `widemask_lensfit`), and a central point source
   could contribute at most 2.2% of its CAP response past the hole. Central CIB spread by the beam was not hiding a deficit;
   the centre is, if anything, low (inner part at 0.45 ± 0.07 of the simulation).
2. **Like for like, LRG 1 is at or above the simulations at 5–15′**: 0.88–1.18 (CAP) and 1.02–1.43 (1.96′ hole) over the
   lensing-consistent `widemask_*` variants of three FLAMINGO runs on the fiducial map, 1.12–1.49 and 1.30–1.83 on the
   CIB-deprojected map, each with an error of about 0.2. The like-for-like samples give ratios 9–20% above their unmasked
   twins (FLAMINGO, LRG 1–3 and BGS), from the parent's refit and the wide drop together.
3. **"A deficit at 3–6′ that is recovered by 10–15′"**: for LRG 1, supported at about 2σ within this test (the CAP ratio
   rises from 0.50 ± 0.13 at R = 5′ to 1.14 ± 0.30 at 15′, 2.0σ on the fiducial map, 2.7σ on the CIB-deprojected map) and at
   2.2σ (fid) to 3.6σ (cib) between the 1–6′ and 5–15′ hole filters, with the caveat that the objects differ. For BGS, 2.0σ
   (fid) to 3.1σ (cib) within the test and 2.3–3.9σ between scales, with the BGS lensing caveats. For LRG 2 not supported
   (flat or falling on the fiducial map; 0.40–0.52 throughout); LRG 3 is flat on the fiducial map and rises at 1.2σ on the
   CIB-deprojected one, so the map decides it; LRG 4 not usable.
4. **What else could produce the rise**: the object subset (16.5% of the catalogue, far from every mask hole), a large-scale
   component that differs between the y maps (section 7.5: the CIB-deprojected y grows faster with R than the fiducial y in
   every sample), CMB and noise correlated across apertures (the rise is a 2σ effect), simulated two-halo terms that the
   lensing calibration does not constrain beyond 6′, and the approximate cluster mask. A central foreground alone cannot
   make it: the rise persists under the hole.
5. **For the three remaining explanations.** (i) *Central foreground*: consistent with this test (the hole raises the ratio
   and the inner part is low), but this test adds no τ evidence. (ii) *Mock samples*: they move the 5–15′ ratios by about
   25% between lensing-consistent variants (LRG 1) and do not change the shape with R. (iii) *Genuine deficit*: for LRG 1 no
   deficit remains at 5–15′ against the lensing-consistent mocks, so a genuine deficit would have to be confined to the inner
   profile (a more extended pressure profile than in the simulations, as the 5′ analysis read it). For LRG 2 a deficit
   remains at 5–15′ on the fiducial map (0.40–0.46), less on the CIB-deprojected map (0.66–0.76).

## 10. Not done / pending

| Item | State |
|---|---|
| A v2-filter (or central-hole v2-filter) stack on the 16.5% of objects kept here | not run; it would separate the selection from the scale in section 7.4 |
| The point-source and other mask holes in the simulations | not modelled (S87) |
| Refitting the `widemask_*` densities to the lensing | not done (lensing changed by ≤ 2.1%) |
| A CMB term in the three-band fit at these apertures | not done; the three-band y is not usable without it |
| `random-s2` at these apertures | not run (one random set) |
| Stellar-mass thirds at 5–15′ | in `data_sums.csv`, `retained_data.csv`, `headline.csv` (`selection = mstar-bin*of3`), not summarised here |
| A test that separates the two readings of the fid−cib difference (section 7.5) | none run |
| Figures | the comparison script makes none; none were made |
| Commit of the SimulationStacker wide-mask changes and of `wide_hole_compare_widemask.yaml` | pending at the time of writing |

## 11. How to reproduce

From the worktree `/global/u2/r/rhliu/projects/repos/ThumbStack_kSZ-tsz`; environment
`module load python; eval "$(conda shell.bash hook)"; conda activate rhliu_tSZ`.

```bash
# filtering, one stage per allocation, from a login node (the launcher srun's the steps)
salloc -q interactive -C cpu -N 1 -t 00:20:00 -A desi -J tsz-wh-smoke \
    bash desi/spec_Y3/slurm/tsz_wide_hole_filter.sh smoke > LOG 2>&1   # prints the measured cost per object
# then a1, a2 (-t 01:00:00 or more), b, c (-t 01:45:00); each stage --skip-existing

# stacks, kSZ and joint jackknife (job 61924388; in an allocation)
cd desi/spec_Y3
python -u tsz_stack.py -p configs/tsz/stack_wide_hole_LRG_z1_diskring.yaml --nproc 12    # 15 configs
python -u tsz_hole_ksz.py -p configs/tsz/wide_hole_ksz_LRG.yaml --nproc 32                # and wide_hole_ksz_BGS.yaml
python -u tsz_wide_hole_compare.py -p configs/tsz/wide_hole_compare.yaml --joint-jk

# comparison, login node, after the simulation summaries exist
python tsz_wide_hole_compare.py -p configs/tsz/wide_hole_compare.yaml
python tsz_wide_hole_compare.py -p configs/tsz/wide_hole_compare_widemask.yaml
```

Simulations (SimulationStacker worktree `/global/u2/r/rhliu/projects/SimulationStacker-tsz`, from `scripts/`, the cosmodesi
DR1 venv; launcher `tsz/runINT_wide_hole.sh`): `wide_hole_restack.py --stack --only TARGET SIM` per task and `--summary`
(job 61924598), then `--widemask --only TARGET SIM` per task and `--summary --variant-set widemask` (job 61931171);
`check_wide_hole_point_source.py` for the point-source table.

## 12. Where the numbers are

Modification times are PST, 2026-11-24.

| Section | Files |
|---|---|
| 2, 3 | `thumbstack.py` (comment block of `diskring_hole`; `06e64fb`); `$TSZ/wide_hole/compare_widemask/point_source.csv`, `checks.csv` (10:44); `$TSZ/sims/wide_hole/checks/point_source_wide_hole.csv` (2026-11-23 22:42) |
| 4 | `sacct`; logs in `/pscratch/sd/r/rhliu/logs/` listed in section 4.1; filtering `meta` in `$TSZ/spec_Y3_diskring{,_hole1.96,_hole2.59}_r5-15-n6/{map_tag}/kszmask/{data,random-s1}/full_no_src_with_cluster_mask/DESIY3_*/` (04:52–08:28); stack logs (counts); `$TSZ/stacks/planck_dust_*_diskring_r5-15-n6/` (5′ counts) |
| 5.1–5.4 | `$TSZ/wide_hole/compare_widemask/data_sums.csv`, `data_profiles.csv`, `data_tau.csv`, `retained_data.csv` (10:44; identical in `compare/`, 09:35); stacks `$TSZ/stacks/wide_hole_{LRG_z1..z4,BGS}_{diskring,diskring_hole1.96,diskring_hole2.59}_r5-15-n6/` (08:30–08:31); kSZ `$TSZ/wide_hole/ksz/{sample}/{filter}/ksz_hole.npz` (08:30–08:31) |
| 5.5 | `$TSZ/stacks/wide_hole_*_diskring_r5-15-n6/DESIY3_*_random-s1_none.npz` (summed by this write-up) |
| 5.6 | `cap5.csv`; `$TSZ/planck_dust/y_cap5_*.csv`; `$TSZ/planck_dust/sims/summary.csv` |
| 6 | `$TSZ/sims/wide_hole/summary/` (09:33) and `summary_widemask/` (10:30–10:42), their `README.md`; `$TSZ/sims/wide_hole/widemask/*/*.json` (09:47–10:06); `$TSZ/sims/wide_hole/per_halo/*/*.json` (08:46–08:56); `sims.csv`; `$TSZ/hole/compare/headline_variants.csv` (lensing status) |
| 7.1–7.3 | `$TSZ/wide_hole/compare_widemask/headline.csv`, `ratio_sums.csv`, `ratio_bins.csv`; `$TSZ/wide_hole/compare/headline.csv` (HOD, `scatter0.2`, `cap1e14`); joint jackknife `$TSZ/wide_hole/compare/joint_jk/{sample}.npz` (08:34; the rise of section 7.2) |
| 7.4 | `$TSZ/hole/compare/headline.csv` (2026-11-24 04:41) |
| 7.5 | `$TSZ/wide_hole/compare/joint_jk/{sample}.npz` (differences by this write-up); `$TSZ/hole/compare/data_sums.csv` |

Code: ThumbStack_kSZ `tsz` — `06e64fb` (filter type, driver path), `c80bb71` (offline analysis, configs, launcher), run at
HEAD `33ac112` and `0061d28`; SimulationStacker `tsz` — `34e8d8f` (filter, restack), plus uncommitted reviewed changes for
the wide-aperture mask.
