# tSZ pilot defaults: the tests that would inform them

*2026-11-09. Companion to `docs/tsz_plan.md`. The pilot runs on defaults that were chosen to get
going, not because they were shown to be right (`docs/tsz_decisions.md` labels each one). This file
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
| T3 band coefficients | Nominal against passband moves y by 10% (LRG) and 4% (BGS); NILC-nominal against passband by 2% | matters; passband is the default, its convention unverified (`docs/tsz_decisions.md`, S8) |
| T4 covariance | Level 0 β moves by +0.5 (LRG) and −0.9 (BGS), within its errors; y unchanged | informed: joint covariance. Fit range not tested |
| T5 error estimate | Jackknife errors exceed bootstrap by up to 28% (y maps) and 40–66% (frequency maps) in the outer bins | matters; informed: jackknife |
| T6 day and night beams | Point-source response at $R_0 \ge 3'$ changes by up to 3.8% (shape only) or 12.6% (absolute); up to 31% inside | open; T8 resolves it |

### T7, T8, T9 and T15 (2026-11-10)

Filtering job 61084954, stacks and comparisons job 61086566; tables per test in `$TSZ/tests/{test}_{sample}/`,
compact digests in `$TSZ/tests/digest/tests_digest.txt` and `t15_random_digest.txt`. LRG bin 1 and
BGS, no outlier cut, jackknife. The pilot LRG stack redone with the current code is identical to
the committed one (9 of 9 files).

| Test | Outcome | Verdict |
|---|---|---|
| T7 `map` against `map_srcfree` | Detectable (PTE down to 6e-18 at f090) but small: amplitude ratio 0.976 ± 0.007 (LRG) and 1.022 ± 0.004 (BGS) at f090, within 0.5% at f150 and f220; no bin moves by more than 0.73 of its own error; level 1 y moves by 0.2–0.7σ, β by 0.02 | Does not matter. `map_srcfree` informed; the source subtraction is not what separates the routes |
| T8 `night` against `daynight` | f090 and f150 consistent (s = 1.06 ± 0.05 and 1.01 ± 0.03 for LRG). f220 differs: s = 1.061 ± 0.021 (LRG), 1.042 ± 0.010 (BGS), the night stack brighter in the 1′ bin by 0.053 μK (LRG) and 0.033 μK (BGS), 1.2 and 1.8 of the bin's own error. Level 1 y within 0.5σ; level 0 β 3.19 → 2.88 (LRG). Night errors larger by up to 19% (f090, inner bins) | Matters at f220 in the inner bins (criteria 1 and 2), in the direction T6 predicted for a broader daytime beam. Not at $R_0 \ge 3'$ for y. Both carried in Phase 1; night is the safe choice for anything that uses the inner bins |
| T9 ACT only against ACT+Planck | A coherent difference growing with radius in all three bands, 2 to 5σ per band as a single mode: +0.015 μK at 6′ at f090 against a signal of −0.055 μK (LRG). Level 1 y lower by 1.1–1.5σ at $R_0 \ge 2.9'$ for LRG (1.03 against 1.78 at 6′), unchanged for BGS. ACT-only f220 errors are 2.3–2.9 times larger in the outer bins | Matters in the outer bins (criteria 2 and 3). ACT+Planck has the lower noise; which is unbiased is not established (an inference: the ACT-only maps lose large-scale power). Both carried in Phase 1 |
| T15 radio | See below | The radio cut must be applied to random positions too |

**T15, the radio cut, in three results.**

1. *Radio-matched objects dominate the central contamination.* The 8% of LRG bin 1 objects with an
   NVSS source within 1′ have $\langle\Delta y\rangle = -24 \times 10^{-8}$ in the 1′ bin of the
   fiducial y map and +0.54 μK at f090, against −2.8 and +0.02 for the full sample. For BGS (6%)
   it is −29 and +0.65 μK.
2. *A radio-clean cut biases the stack, by as much as the signal.* Random positions under the same
   cut are no longer a null: with no NVSS source within 2.1′, the random-position stack on the
   fiducial y map is $+2.1$ and $+2.4 \times 10^{-8}$ in the 2.25′ and 2.9′ bins (11σ), and −0.08 μK
   at f090 (9σ); for BGS the null fails at up to 25σ per bin. The galaxy signal in those bins is
   2–3 × 10⁻⁸. The mechanism is geometric: the cut clears the filter's disc of unrelated sources
   (18–30% of positions have one by chance) but leaves them in the annulus, where they carry
   negative weight. The larger the cut radius, the further out the bias moves. A cut at the
   filter's outer edge (6.34′) keeps 15% of the objects, and its random stack is only marginally
   consistent with zero (PTE 0.03 on the fiducial y map and 0.008 at f090 for LRG bin 1).
3. *Data minus random under the same cut is stable.* For LRG bin 1 on the fiducial y map it is
   2.48, 2.65, 2.75 (cut at 1′), 2.26, 2.38, 2.50 (2.1′) and 2.28, 2.36, 2.45 (2.7′) in the 2.9′,
   3.5′ and 4.1′ bins, against 2.37, 2.73, 2.75 with no cut: the radio cut changes the outer bins
   by at most 15% (30% at 6′), downward. It raises the 1′ bin from −2.80 to about −1.9 to −2.0, so
   NVSS-detected radio accounts for about a third of the central deficit; the rest is not removed
   by any cut radius. The f090 decrement at $R_0 \ge 2.9'$ is unchanged (−0.06 to −0.08 μK). For
   BGS the centre stays strongly negative (−3.8 → −3.1) and f090 stays positive inside 2.25′.

So NVSS-detected radio is not what separates the routes at $R_0 \ge 2.9'$, and the large rise of
the tSZ signal under an in-aperture radio-clean cut reported with CAP in arXiv:2609.08939 has the
same geometry as the bias in result 2 (disc cleared, ring not); whether it explains that result
has not been tested with their filter. In Phase 1 the radio selection is stacked at data and
random positions and reported as the difference, with the 1′ cut as the working version (it
removes mostly physically associated sources: 8.0% of objects against 4.5% by chance).

Not run: T10–T14, T16–T19. T10 (other deprojections), T16 (common beam) and T17 (other samples)
are part of Phase 1.
