# Research reassessment — 2026-12-03

## Scope
Read current repository notes. Targeted searches for RF-GLS, Boost-S, orthogonal least squares, weak submodularity, separable optimal tree DP, hierarchical sparse selection, rank-one quadratic indicator optimization and Lagrangian convexification. [RandomForestsGLS implementation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10112657/) explicitly reports cubic-in-leaf-count split evaluation and identifies improving complexity as an issue; [Boost-S](https://pmc.ncbi.nlm.nih.gov/articles/PMC9615557/) Algorithm 1 optimizes each candidate's leaf weights jointly. [Das–Kempe](https://jmlr.org/papers/v19/16-534.html) is strong precedent on greedy regression approximation. Neither structured covariance nor general corrective construction is novel. R01 still lacks complete source/code audit; do not close G0 on these searches.

## Pilot A: regularized split bounds
Command python experiments/split_dual_pilot.py. NumPy 2.3.5, Linux 6.18.64 x86_64, AMD EPYC 9V74 host (5 visible CPUs), OpenBLAS/OMP one thread. Synthetic 2048 rows, 24 integer features, 24 bins, min child 8, 12 leaves forced, seeds 1–3, q=1,4,12, U strength .3,5,30, lambda=0,1. First U direction aligned with g plus noise, others random. Cache leaf statistics and generate actual threshold candidates. Same vectorized rank-2 exact evaluator and dual upper bound, exhaustive vs screen then evaluate survivors. Selected gains checked against separate dense restricted solves; identical selected sequence in all 54 pairs (594 chosen splits per method), maximum scaled error 1.329e-9. No actual interval rounding guarantee. Timings include initial and child histogram generation and state calculation plus selected dense check; exclude data creation; search time includes prepare + select only. Counts include extra initial incumbent evaluation. Fixed order exhaustive then screen, three seeds, exploratory not confirmatory. Full aggregate output (rounded below):

| q | strength | lambda | fraction exactly evaluated | median search speedup | median total speedup | max scaled gain error |
|---:|---:|---:|---:|---:|---:|---:|
|1|.3|0|.000690|1.549|1.069|1.58e-13|
|1|.3|1|.000690|1.926|1.166|1.14e-13|
|1|5|0|.001247|1.367|1.085|4.79e-14|
|1|5|1|.001231|1.529|1.087|7.70e-14|
|1|30|0|.002543|1.316|.978|1.33e-9|
|1|30|1|.002447|1.475|1.078|3.67e-10|
|4|.3|0|.000690|2.348|1.245|2.18e-13|
|4|.3|1|.000690|2.021|1.175|1.84e-13|
|4|5|0|.001387|2.084|1.160|1.13e-13|
|4|5|1|.001385|2.038|1.166|1.07e-13|
|4|30|0|.018266|1.601|1.137|1.08e-9|
|4|30|1|.016898|1.682|1.124|1.14e-9|
|12|.3|0|.000690|2.392|1.178|1.03e-13|
|12|.3|1|.000700|2.014|1.134|1.40e-13|
|12|5|0|.002027|1.973|1.135|5.78e-14|
|12|5|1|.001900|1.958|1.104|1.21e-13|
|12|30|0|.102871|1.465|1.072|3.81e-10|
|12|30|1|.108091|1.447|1.068|6.32e-10|

## Pilot B: stronger contrast baseline
Command python experiments/contrast_pilot.py. Same environment, 4096 rows, 48 features, 32 bins, 16 forced leaves, lambda=0, q=1,4,12,32, strength .3 and 30, seeds 1–3, alternate run order. Unregularized direct contrast formula baseline, upper bound drops denominator. All 24 pairs identical chosen sequences (360 splits per method); dense chosen gain errors <1e-8 by assertion, exact max not printed. Timing excludes data generation, includes dense checks and histogram overhead. Results:

| q | strength | fraction exactly evaluated | median search speedup | median total speedup |
|---:|---:|---:|---:|---:|
|1|.3|.000187996|1.28432|1.07092|
|1|30|.000472627|1.15201|1.03732|
|4|.3|.000187995|1.51972|1.04946|
|4|30|.004077885|1.29259|1.02270|
|12|.3|.000187996|1.42530|.99590|
|12|30|.028089583|1.32320|1.02404|
|32|.3|.000187996|1.66328|1.08957|
|32|30|.151926576|1.46928|1.03812|

Decision: negative practical evidence for cheap dual screening alone. Candidate counts do not predict total time; preparation, histograms, overhead dominate. Park elaborate dynamic split screening unless expensive nonlinear solves or larger realistic profiling show a real bottleneck. Not a benchmark of group-ball/stale screening or production systems; these pilots do not justify ruling out all future improvements. No claim of general speedup or standalone publication. Scripts are exact tested exploratory code except import filename adjusted for committed layout; no package infrastructure. Raw per-run timing vectors were not persisted, only printed aggregate metrics. No measured memory, no production comparison, no validation risk, fixed budget can force negative gain in regularized case, no rigorous rounding safety. NumPy single-thread is not optimized C++ tree construction. Reproducibility of timing inherently limited.

## Pilot C: fixed-hierarchy budgeted representation
Command python experiments/hierarchy_dual_pilot.py, seed 19, 31 complete binary contrast nodes, exactly 7 ancestor-closed nodes, 221 supports enumerated independently. 4 strengths × 2 alignment regimes × 30 draws = 240 cases. b standard normal; a independent standard normal or b+0.2 noise, scaled strength/sqrt(31). Compare exact exhaustive max gain, greedy coupled refinement, additive DP followed by full refit, dual DP with 45 bisection steps and bracket expansion. For each query, exact DP gives upper bound on gain and candidate refit feasible lower bound. Observed aggregate:

| strength | aligned | median (upper-opt)/opt | median recovered/opt | median separable/opt | median greedy/opt | worst bound excess | worst recovered/opt | worst greedy/opt | bound tight count | optimum recovered count |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|.1|no|0|1|1|.73162|0|1|.33357|30|30|
|.1|yes|0|1|1|.74680|0|1|.17237|30|30|
|1|no|0|1|1|.84050|.05115|1|.31787|26|30|
|1|yes|0|1|1|.83804|0|1|.18705|30|30|
|10|no|0|1|1|.83377|.05892|.99381|.28447|18|27|
|10|yes|.00042|1|.67620|.84326|.04730|.96361|.44893|14|28|
|100|no|.00056|1|.99446|.77506|.06117|.93212|.37374|14|27|
|100|yes|0|1|.50235|.76602|.13549|.91771|.39228|18|28|

Totals: 230/240 optimal recovery within relative 1e-8; 180/240 bound tight within same threshold. Small numerical negative gaps printed as -0 due to roundoff. Upper bound ≥ optimum minus additive 1e-8 and recovered ≤ optimum plus additive 1e-8 checked. Bound tightness counted against enumeration, not a rigorous numerical certificate or guarantee of recovery on every instance; practical certification compares achieved lower bound to upper bound. The bisection is oracle-based, not guaranteed scalable beyond these small cases, and no timing measured. Synthetic orthonormal coordinate instances rather than data-adaptive tree training. Relative gains, not residual-error ratios. Worst-case example and reduction in [theory note](../theory/BUDGETED_HIERARCHY_DUAL.md) invalidate universal tightness/exactness. Need independent proof and deeper closest-work audit.

## Decisions
- Standalone cheap split screening: 5.5/10 prospective (down from 8.5); park as standalone, retain supporting technique. Exact structured gain: 7/10 as enabling method, not standalone novelty. Expensive nonlinear screening remains open.
- Budgeted structured representations with dual certificates: 8/10 prospective, 6/10 tractability, demonstrated mathematical/experimental feasibility only, novelty uncertain. P2 near-best representation remains 8.5/10 long-term, operator-adapted geometry 8/10, P3 statistical geometry 8/10, P4 conditional 7.5/10. This is a shift of immediate investigation within P1/P2, not a commitment to a paper.
- Next decisive task: audit actual algorithms in separable DP, fair optimal trees, tree projection, rank-one convexification and principal component hierarchy; characterize certificate gap, compare larger fixed hierarchy against stronger B&B and local lookahead, quantify pricing effort, derive approximate/conditional guarantees, then test learned hierarchy or real objective. Consider budget augmentation with small ensembles, compare to existing corrective methods. If dual bound too weak or competitors subsume it, stop/narrow. No evidence yet for improved generalization or production performance. No broad research breakthrough established. No private data or repository settings changed.
