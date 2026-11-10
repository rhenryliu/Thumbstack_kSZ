# tSZ pilot defaults: the tests that would inform them

*2026-11-09. Companion to `docs/tsz_plan.md`. The pilot runs on defaults that were chosen to get
going, not because they were shown to be right (`NOTES/decisions.md` labels each one). This file
lists, for each default, the alternatives, the observable that would decide between them, the size
of shift that matters, the cost and the dependencies. Tests are ordered by cost. Nothing here has
been run unless a "Result" line says so.*

## How a test is read

Every alternative is a config key, and its value is in the output map tag, so a test is a new
config, not new code. Two alternatives stacked on the same objects are row-aligned, and the offline
stack resamples the objects jointly, so the error on a *difference* comes from the joint bootstrap
and is far smaller than either stack's own error. For a default X and an alternative X′:

- $d_i = \langle\Delta\rangle_i(X') - \langle\Delta\rangle_i(X)$ in the nine bins, with covariance
  $C_d$ from the joint bootstrap; $\chi^2_d = d^{\rm T} C_d^{-1} d$ with the Hartlap factor.
- $s$ = the amplitude of X′ relative to X (one scale factor fitted across the bins), with its error.

**Detectable** means the PTE of $\chi^2_d$ is below 0.01. **Matters** means any of:

1. $|s - 1| > 0.05$. The target is direction B: the kSZ limits a temperature amplitude to 9–18%
   per sample and about 6% for the LRG bins combined, so a foreground or map choice that moves
   $\langle\Delta y\rangle$ by 5% is a leading term in the budget.
2. Any single bin moves by more than the stack's own 1σ.
3. The fitted β moves by more than its 1σ, or the level 1 $y$ in any bin by more than its 1σ.
4. The random-position null's PTE crosses 0.01.

Detectable but not mattering: keep the default and relabel it "informed". Mattering: the choice
needs a physical argument, or the difference is carried as a systematic.

Cost units: one **filtering run** is one map on one sample (per-object filtering of the v2 filter
(option C, `DSigma_lensing`), no stacking). Its measured cost is in "Measured costs" below. "Same
objects" means the run reuses the pilot's catalogues and mask, so nothing else has to be redone.

## Summary, ordered by cost

| Test | Decision | Extra filtering runs on the same objects | Only filtering runs? | In the pilot? |
|---|---|---|---|---|
| T1 outlier cut on/off | U2 | 0 (offline) | n/a | yes |
| T2 dust temperature grid | D9 | 0 (offline) | n/a | yes |
| T3 band-coefficient set | A2 | 0 (offline) | n/a | yes |
| T4 joint vs independent-band covariance; β fit range | method | 0 (offline) | n/a | yes |
| T5 bootstrap vs patch jackknife | method | 0 (offline) | n/a | yes |
| T6 day vs night beam files | A1 | 0 (reads beam text files) | n/a | yes |
| T7 `map` vs `map_srcfree` | D7 | 3 per sample | **yes** | no |
| T8 `night` vs `daynight` | D5 | 3 per sample | **yes** | no |
| T9 ACT only vs ACT+Planck | D6 | 3 per sample | **yes** | no |
| T10 other NILC deprojections | D2 | 1 per map per sample (4–6 suggested) | **yes** | no |
| T11 DR4+DR6 coadds | D6 (depth) | 2 per sample | **yes** | no |
| T12 per-array maps | D8 | 6 per sample | **yes** | no |
| T13 alternative mask map | D1 | 1 per sample (the mask count is map-independent) | **yes**, if the mask exists | no |
| T14 cluster-proximity cut | D1 | 0, but needs a cluster catalogue | no | no |
| T15 radio split | D3 | 0, but needs a radio catalogue (download) | no | no |
| T16 common-beam maps | route S beams | 3 per sample, after an SHT job that writes new maps | no | no |
| T17 other samples (LRG bins 2–4, BGS z bins) | S3 | 8 per sample, new objects | no (new objects) | no |
| T18 full random catalogues, more seeds | S5 | 4 per seed per sample, new positions | no | no |
| T19 the same cut on the kSZ and the lensing | D1, D3 | kSZ: offline; lensing: a rerun in DESIxHSC-Lensing | no | no |

T7–T13 are the ones that can be folded into a pilot rerun by adding maps to the config: nothing
else changes.

## Tier 0: offline, in the pilot

**T1. Outlier cut (U2).** Alternatives: none; ThumbStack's cut (`thumbstack.py:986-1010`), per map
or the union across maps. Observable: $d_i$ and $s$ between the two, the number and the mean
$\langle\Delta y\rangle$ of the rejected objects, and whether they are positive outliers (clusters)
or negative (bright sources). Matters by criterion 1 or 2. If it matters, the simulations must
apply the same cut, which they cannot do without noise: then "none" is the usable default and the
cut becomes a diagnostic. Dependencies: none.

**T2. Dust temperature (D9).** Alternatives: $T_d$ = 10.7, 20, 24 K (any list). Observable: level 1
$y_i$, β and χ² at each $T_d$. β and $T_d$ are degenerate over 90–220 GHz, so β should move and
$y$ should not: matters only by criterion 3 on $y$. Dependencies: T3.

**T3. Band coefficients (A2).** Alternatives: nominal 90/150/220 GHz; 93/148/225 GHz; integrals
over the ACT array passbands (pa5, pa5, pa4). Observable: level 1 $y_i$ and β under each set; the
size of $a_{220}$. Matters by criterion 3. If it matters, the ACT+Planck coadds cannot be used for
level 1 without a passband model, which points to T9 and T12. Level 0 does not use $a_{220}$.

**T4. Covariance and fit range (method).** Alternatives: joint covariance across bands (default)
against the independent-band approximation of the Appendix C script; β fitted on $R_0 \ge 3'$
(default) against all bins, and against core and outskirts separately (2609.08939 needed a lower
β for $R < 2'$). Observable: β and its error, χ² per degree of freedom, level 0 $y_i$. Matters by
criterion 3. Dependencies: native beams differ between bands, so an inner-bin result is not
interpretable before T16.

**T5. Error estimate (method).** Alternatives: object bootstrap (as the kSZ); delete-one jackknife
over sky patches. Observable: ratio of the two error bars per bin and per map. A y map has noise
correlated between neighbouring stamps, which an object bootstrap misses: matters if the jackknife
errors exceed the bootstrap's by more than 10% (the accuracy 2502.08850 quotes for its bootstrap).

**T6. Day and night beams (A1).** Alternatives: the nighttime `jitter_cmb` beams (default, the
only ones for the frequency coadds); the daytime per-array beams
(`beams/daytime_beams/beam_full_{array}_{freq}_day{deep,wide}_beam.txt`). Observable: the ratio of
$B_\ell$ at $\ell$ = 3000–15000 and the resulting change in the filter's point-source response
$p_i$ per bin. Matters if $p_i$ changes by more than 5% in a bin the β fit uses. This bounds the
error of the approximation but does not remove it: the daynight coadd's true beam is a
noise-weighted mix that varies over the sky. The clean answer is T8.

## Tier 1: extra filtering runs on the same objects

**T7. Source handling (D7).** Alternatives: `map_srcfree` (default); `map`. Runs: f090, f150, f220
`map` on each sample. Observables: (a) the per-object difference is zero except near a subtracted
source, so the fraction of stacked galaxies with a non-zero difference inside the outer edge is
the fraction of the sample affected, and their share of the mean follows directly; (b) $d_i$,
largest in the 1′ bin; (c) the sign: subtracted radio sources raise $y$ at 90 GHz when removed,
subtracted dusty sources lower the apparent dust. Matters by criterion 1 or 2. If the affected
galaxies are themselves the subtracted sources, `map_srcfree` has removed part of the foreground
in a flux-dependent way that a dust SED fit cannot describe, and `map` is the cleaner input.
Dependencies: interacts with T15 (the radio split does the same job with a known selection).

**T8. Time (D5).** Alternatives: `daynight` (default); `night`. Runs: three night coadds per
sample. Observables: the noise ratio per bin (night has less data); $d_i$ in the inner bins, where
a deformed daytime beam would suppress the signal; the level 0 β. Matters by criterion 1–3. Night
also removes approximation A1 (the night beams are then exact) and is the only time for which the
per-array maps of T12 cover the AA region. Dependencies: T6; decides what T12 and T16 use.

**T9. Data (D6).** Alternatives: ACT+Planck (default); ACT only. Runs: three `act_dr6.02` coadds
per sample. Observables: $d_i$, expected only in the outer bins, where Planck has weight; the
f220/f150 ratio of the dust-dominated inner bins, which moves if the effective passband does; the
level 1 result with passband coefficients. Matters by criterion 1–3. ACT only makes approximation
A2 exact up to the mix of arrays. Dependencies: T3.

**T10. NILC deprojection (D2).** Alternatives: β = 1.6 at 10.7 and 24 K (default, as 2609.08939);
other β (1.0–1.8 are on CFS; 1.7 was the default of 2502.08850); the `cibdT` moment. Suggested
set: β = 1.2 and 1.8 at 10.7 K for `deproj_cib` and `deproj_cib_cibdBeta` (4 runs per sample).
Observables: the spread of $\langle\Delta y\rangle_i$ across β as a fraction of the signal
(2502.08850: 10–20% for the dβ maps with CAP); the noise ratio; the distance of each variant from
the route S level 1 $y$. Matters by criterion 1. Caveat: maps with three deprojections are
band-limited to $\ell \approx 4000$, so they need their own beam factor before any comparison in
the inner bins.

**T11. Depth (D6).** Alternative: the `act-planck_dr4dr6` coadds at f090 and f150 (none at f220).
Runs: 2 per sample. Observable: the noise ratio. Matters only if the errors fall by more than 10%;
the price is a mixed-epoch beam and passband.

**T12. Granularity (D8).** Alternatives: the three frequency coadds (default); the six per-array
maps (`act_dr6.02_std_AA_night_{array}_{freq}_4way_coadd_*`), night only. Runs: 6 per sample.
Observables: consistency between arrays in the same band (pa5 against pa6 at f090; pa4, pa5, pa6
at f150) after each one's passband coefficients, as a $\chi^2_d$; the level 1 fit with six bands
and exact passbands and beams against the three-band fit. Matters by criterion 3. Dependencies:
T8 (night), T3.

**T13. Mask map (D1).** Alternatives: the kSZ mask (default); any other mask on disk (the NILC
`ilc_*_mask.fits`, the `wide_mask_*` variants). The masked-pixel count per object does not depend
on the map, so one filtering run per sample gives the alternative object selection, which the
stack module can then apply to every existing map (`mask_from` key). Observables: the number of
objects that change status and $d_i$. Matters by criterion 1 or 2. Dependencies: a change of
objects has to be mirrored in the kSZ and the lensing (T19).

## Tier 2: a new catalogue or product

**T14. Cluster-proximity cut (D1).** Alternatives: no extra cut (default); drop objects within 10′
(2609.08939) or 15′ (2608.00164) of an S/N > 6 ACT cluster. Offline on the existing filtering,
from the catalogue positions and a cluster catalogue (the DR5 catalogue is in the kSZ map folder;
a DR6 one has not been located). Observables: the fraction removed and $s$. This is a change of
sample, not a systematic: with $y \propto M^{5/3}$ a small fraction of objects near clusters can
carry a large share of the stack. Matters by criterion 1. Dependencies: T19, and the simulations'
5e14 M☉/h cap, which is the counterpart of whatever is chosen.

**T15. Radio (D3).** Alternatives: no cut (default); drop objects with an NVSS source within the
bin (2609.08939) or a VLASS source within 1.6′ (2608.00164). Offline, but the catalogue has to be
downloaded (needs approval). Observables: the fraction matched; $d_i$ and $s$ at 90 and 150 GHz
between the full and the radio-clean samples; whether the f220 profile changes (it should not).
2609.08939 found a fivefold change in the LRG f090 amplitude with CAP, 2608.00164 at most 10% at
150 GHz: this test says which holds for the v2 filter. Matters by criterion 1. Dependencies: T7,
T19.

**T16. Common beam (route S).** Alternatives: native beams (pilot); maps reconvolved to a 1.6′
Gaussian with the measured $B_\ell$; maps degraded to the f090 beam. Needs a new script and a job
that writes three new maps per variant, then 3 filtering runs per sample. Observables: the level 1
fit in the inner bins, and its χ², which a beam mismatch inflates; the noise cost of sharpening
f090. Required before any inner-bin result from route S is used. Dependencies: T8 (which beams),
T6.

**T17. Samples (S3).** LRG bins 2–4 and the BGS redshift bins: new objects, 8 filtering runs each
plus randoms. Not a test of a default; listed because its cost has the same unit.

**T18. Randoms (S5).** Alternatives: one random subsample of the size of the data (pilot); the
full random catalogues; several seeds. Observable: the null's χ² and whether the random mean is
non-zero at the level of the data errors (a large-scale offset the filter should cancel). Matters
by criterion 4.

## Tier 3: across probes

**T19. The same selection in the kSZ and the lensing.** Any change of objects (T13, T14, T15) has
to be applied to all three probes before a ratio is formed. The kSZ can be restacked offline from
its per-object files; the lensing needs a rerun in DESIxHSC-Lensing, after its products are frozen.

## Measured costs

From the pilot jobs (2026-11-09 and 10; logs under `/pscratch/sd/r/rhliu/logs/`, job IDs in
`docs/STATUS.md`). One CPU node has 256 logical CPUs; the launcher runs four maps at once on 64
each.

| Item | LRG bin 1 (597,109 objects) | BGS (2,224,546 objects) |
|---|---|---|
| One filtering run, wall time at a quarter node | 4.7 min | 17.5 min |
| One filtering run, node time | 1.2 node-min | 4.4 node-min |
| Peak memory per step | 7.4 GB | 13 GB |
| Disk per map and position set | 65 MB | 240 MB |
| Offline restack, all maps (8 maps, data and random, 3 selections, bootstrap and jackknife) | 2 min | 8 min |

So a test of three extra maps on the same objects (T7, T8 or T9) costs about 3.5 + 13 = 17
node-minutes of filtering for both samples, twice that if the random positions are filtered too,
plus a 10-minute restack. T7, T8 and T9 together (nine maps per sample, data positions) are about
50 node-minutes and fit in one interactive allocation of about 70 minutes. T12 (six per-array
maps) is about 34 node-minutes; T10 with four maps about 22. The whole pilot, including the
smoke test, the randoms, the stacks and Phase 0a, used 2.5 node-hours in five allocations.

## Results

Run in the pilot (details and numbers in `docs/tsz_pilot_results.md`):

| Test | Outcome | Label of the default now |
|---|---|---|
| T1 outlier cut | At most 3 (LRG) and 12 (BGS) objects removed per map; amplitude ratio 1.000 | informed: "none", the cut is a no-op at this depth |
| T2 dust temperature | y moves by less than 1% across 10.7, 20, 24 K | informed: any of the three |
| T3 band coefficients | Nominal against passband moves y by 10% (LRG) and 4% (BGS); NILC-nominal against passband by 2% | matters; passband is the default, its convention unverified (`NOTES/decisions.md`, S8) |
| T4 covariance | Level 0 β moves by +0.5 (LRG) and −0.9 (BGS), within its errors; y unchanged | informed: joint covariance. Fit range not tested |
| T5 error estimate | Jackknife errors exceed bootstrap by up to 28% (y maps) and 40–66% (frequency maps) in the outer bins | matters; informed: jackknife |
| T6 day and night beams | Point-source response at $R_0 \ge 3'$ changes by up to 3.8% (shape only) or 12.6% (absolute); up to 31% inside | open; T8 resolves it |

Not run: T7–T19. The pilot's main finding, that the single-frequency fit and the NILC maps
disagree by 26–37% for LRG bin 1 and by a factor of several for BGS, with a fitted dust index too
steep to be dust, makes T7 (`map` against `map_srcfree`), T8 (night only), T9 (ACT only) and T15
(radio) the tests to run first, and T16 (a common beam) the precondition for using any inner bin
of route S.
