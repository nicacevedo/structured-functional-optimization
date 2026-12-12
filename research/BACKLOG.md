# Research backlog

| ID | Priority | Deliverable | Acceptance / dependency |
|---|---|---|---|
| R01 | P0 | Closest-work matrix: Boost-S, GLS trees, GPBoost, RGF, restricted Newton, safe screening | Full-text algorithm/theorem notes, precise overlap, G0 decision |
| R02 | P0 | Formal objective and oracle specification | Domains, complexity budgets, regularizers, candidate sets and certification scope |
| R03 | P0 | Dense reference evaluator and exhaustive split harness | Correctness against independent solve; R02 |
| R04 | P0 | Structured gain derivation and computational model | Include cache invalidation, stability, regularization; R01–R03 |
| R05 | P1 | Dual screening prototype and counterexamples | No false pruning; tolerances and strong duality; R03 |
| R06 | P1 | Controlled scaling pilot | Matched objective and candidate sets; full costs; R04–R05 |
| R07 | P1 | Nonlinear extension feasibility | Exact sufficient statistics or certified bounds; R06 |
| R08 | P1 | Objective geometry pilot | Invariance, initialization and scale controls; independent of R07 |
| R09 | P2 | Adaptive action framework and prior-art matrix | G1 and P2 literature; include variable-block methods |
| R10 | P3 | Learning-based allocation feasibility | G2 and reliable certificates; cost-aware baselines |

Priority labels P0/P1/P2/P3 here denote urgency, not project numbers. Convert to GitHub issues only after repository access is granted. Begin with R01 and R02; do not implement a production library yet.

## Updated execution order (2026-12-03)

| Task | Priority | Status / acceptance |
|---|---|---|
| R01 | Immediate | Partial [audit](notes/2026-12-03-closest-work.md); inspect algorithms/code for equivalent low-rank and dynamic search, close G0 only with defensible gap |
| R02/R04 | Immediate | [Derived state and gain](theory/STRUCTURED_SPLIT_SEARCH.md); complete regularization, numerical stability, cost model and prior-art comparison |
| R03 | Immediate | [Synthetic script](../experiments/verify_structured.py) checks dense gains; build independent exhaustive feature-threshold and histogram harness |
| R05a | Next | Group-ball/stale bounds, safe numerical margins, dynamic priority queue, child cache rebuild; compare vectorized exhaustive reference |
| R06 | Next | Matched-objective runtime including all preprocessing and updates; report speed losses, ties and failure cases |
| R09a | Parallel literature | Near-best adaptive tree approximation: Binev–DeVore, AFEM, Donoho, greedy discovery limits; identify restricted hierarchy and work measure |
| R09b | Conditional | Operator-adapted locality/orthogonality tradeoff and cost-aware lookahead; compare Owhadi and existing adaptive methods |
| R08 | Parallel | Invariance/estimand, spectral paths, auxiliary oracle controls; recover historical traces if available |
| R10 | Deferred | Learned effort allocation only after meaningful bottleneck and certificates |

First gate remains G0; sanity checks do not close it. No new GitHub issue or manuscript required before evidence warrants it.

## Reassessment execution order — 2026-12-03

- R04a: derived regularized exact gain and dual bounds; test rounding/degeneracy before production use. R05a/R06 simple screening: negative pilot evidence, PARK as standalone; group/stale and nonlinear screening remain untested, activate only if profiled bottleneck.
- R09c (immediate P1/P2): audit budgeted hierarchy DP, fair optimal trees, sparse quadratic rank-one convexification and tree projection; compare candidate objective, exact oracle and work guarantees. Pilot C complete; G0 remains open.
- R09d: larger fixed hierarchies, branch-and-bound or stronger conditional dual bounds, direct strong baselines, measure time-to-gap and worst-case failures, numerical certificate policy. Include coupling alignment and counterexample. Only then learned/dynamic hierarchies and actual statistical tasks.
- R09e: independently review complexity reduction and budget augmentation, compare existing convexification, mixtures, corrective ensembles; seek nontrivial conditional gap/error guarantees rather than classical proof restatement.
- R08/P3 parallel unchanged, P4 conditional. See [decision evidence](notes/2026-12-03-reassessment.md).

R09c refinement: prove/check the perspective equivalence, compare strong perspective and rank-one relaxations on matched hierarchy problems, and use exact/near-aligned regimes as cheap baseline. No generic novelty for Lagrangian DP or branch-and-bound. See [audit](theory/PERSPECTIVE_EQUIVALENCE.md).

### R09f — stable constraint-preserving representation (next discriminating task)
Read Fortin/supremizer/design and constrained omnipredictor theory in depth. Compare exact localized mandatory-support DP, strong direct constrained DP / perspective and rank-one methods, target projection/refit, adaptive trace and E/c-optimal selection at same charged budget. Work-to-certificate and nontrivial hard/near-hard instances; test diffuse failure, representation cost, held-out data and admissible correction functions. No speed claim yet. Do not overfit favorable synthetic localized cases. [Theory](theory/STABLE_MOMENT_APPROXIMATION.md), [experiments](notes/2026-12-03-stable-representation.md). Stop if existing methods cover the useful regimes or learned correction cost dominates. P3 population representers is a possible parallel theory, not assumed feasible.

### R09g — task-family learnable geometry
Compare reusable joint/normalized/robust design spaces against per-task tilted outcome regression, direct constrained tree refits and standard multivariate trees. Charge total leaves, coefficients, pilot learning, data splits and work; evaluate actual downstream constraints/risk on independent data, task families and weak/diffuse regimes. Audit B and Gram confidence bounds (not Gaussian Hoeffding), relative capture requires upper G bound; avoid claims from plug-in point estimates. Single-target direct fit is strong. [Theory](theory/LEARNABLE_MOMENT_GEOMETRY.md) and [pilot](notes/2026-12-04-learnable-geometry.md). Proceed only if a differentiated resource/statistical guarantee survives the strongest existing comparators; otherwise park. Correct scope of R08/R09f empirical full-target approach; all previous negative findings retained.

### R09g reassessment / R09h — certificate scope
R09g exploratory direct/shared/pooled comparison complete; no matched time/storage superiority. Park generic shared structure alone. R09h: investigate comparator-relative constrained approximation certificate with explicit admissible classes, existing constrained ERM/omniprediction and quadratic-functional inference; identify a real measurable bottleneck before further implementation. Full-population relative capture requires justified assumptions or repeated feature observations; absolute response audit different. [Theory](theory/TASK_FAMILIES_AND_CERTIFIABILITY.md). Task-family gain useful if future benchmark has many actual tasks.

### R09h computational reassessment
[Theory](theory/ORACLE_GAP_CERTIFICATES.md), [benchmark](notes/2026-12-04-computational-certification.md). Cached fixed hierarchy positive, raw learned CART routing negative speed evidence. Next gate: identify actual repeated/cached audit use, simultaneous confidence across predeclared tasks/budgets or fresh audits, quantify total work including data routing and training, compare optimized pruning-path and stronger betting/EB/empirical-likelihood bounds. Need valid comparator extension beyond single fixed hierarchy before claiming GBT generality. Preserve adverse chain, tied-stump and noisy strict-tolerance failures. No gate fully passed.

### R09h reusable audit refinement
[Theory](theory/COMPOSITIONAL_CERTIFICATE_CACHE.md), [evidence](notes/2026-12-04-reusable-certificates.md). Nested and arbitrary frozen-pruning cache validated. Next: concrete dense path certification/compression task vs ordinary validation and exact all-budget frontier where incumbent fixed, compare dynamic/incremental tree DP closest work; memory and height-aware selection of direct/cache, many independent seeds. Nonnested exact-decision fallback timing still open; actual real data audits and sequential fresh observations not tested. For ensembles first bound common-partition/intersection complexity and coefficient-refit locality; if no economical structure, park general extension. No universal speed claim.

### R09i — overlapping representations and comparator breadth
[Derivation](theory/TRANSPORTED_ENSEMBLE_CERTIFICATES.md), [evidence](notes/2026-12-05-overlapping-certification.md). Adaptive witness transport now positive under strong warm-start baseline; verify independent larger experiments and full closest reduced-basis/parametric optimization and statistical gap literature. Primary next gate: meaningful bounded shallow/interaction/atomic comparator that is broad enough for real boosting and statistically useful, with total training/audit/storage costs and strong validation/shifted projection alternatives. Larger radius, high interaction dimension, sparse queries and expensive refreshes are adverse regimes. Linear state and atom caches mathematically exact under assumptions but little extra measured benefit; no generic solver expansion without profiled need. Robust finite-precision and sequential audit validity open. Preserve all negative results.

### R09j — Statistical geometry of unrestricted frozen correction spaces (2026-12-12; current)

[Unified audit](notes/2026-12-12-integrated-geometry.md), [theory](theory/VALIDATED_SUBMEASURE_GEOMETRY.md). Immediate sequence: (1) independent mathematical review of C65–C94 and nearest-theorem novelty; (2) exact relaxation-defect / residual-cancellation diagnostics and residual-informed reference selection using independent pilot labels, budgeted fallback; (3) reduce/validate geometry and tail bounds; (4) confirmatory multi-seed public and adverse synthetic comparisons with matched estimand/information, explicit m0,m,n and runtime; (5) joint d,A,s sample lower/upper and semisupervised frontier. Retain matrix task-family capture/constraint repair, bounded-to-unrestricted conversion and shared geometry path/action decisions as conditional extensions. Park global-A solver engineering and generic caching without statistically useful workload. Maintain all prior records.

### Next decisive gate: relaxation-first certification (2026-12-12)

Prioritize a preregistered matched-budget benchmark with genuine high-noise/cancellation and under/overfit models, stronger baseline energy/refinement, external validation and stable numerical rank checks. Investigate intermediate blockwise relaxations and predeclared escalation/portfolio costs. Avoid further generic global-geometry refinements until a meaningful workload beats the simplest valid upper relaxations. [Evidence](notes/2026-12-12-geometry-validation-benchmark.md).

### Next closest-work gates — 2026-12-12

Prioritize independent proof and nearest-theorem audit of joint conditional consistency and split-averaged tails; known-geometry model-free control-variate and properly specified Gaussian/CHIVE benchmarks; strongest applicable SAA/empirical likelihood methods; realistic natural high-noise independent ensembles; joint geometry-mass confidence and blockwise consistency only where measured defect warrants; numerical safe containment and charged runtime. [Record](notes/2026-12-12-literature-consistency.md). No broader engineering until meaningful advantage survives these baselines.

### Support-free pooled next discriminating experiments — 2026-12-12

Prioritize omitted residual signal vs mass (singleton/occupancy/collisions), support-free joint confidence and exact observed raw leaf basis, residual-informed transfer vs Hoeffding with charged confidence, sparse exact overlapping defect with wall-clock/memory comparison, and variance-sensitive exponential inference for genuinely predictive independent auxiliary models. Mandatory natural residual defect distributions and held-out data, confirmatory power/calibration, external method replication and independent proof/novelty review. [Record](notes/2026-12-12-support-free-pooled.md).

### Verified computation and external decision-audit gates

Independent proof/code review, exact rank and sparse operator scaling, rigorous upstream residual/leaf encoding, memory/time-aware fallback, and representative larger real-world held-out audits with predeclared refit-versus-expand decisions and charged information budgets. Compare simple risk/refinement, full pooled and prior best adaptive transfer, appropriate external inference methods. Investigate risk-relative tolerance with joint risk lower confidence, grouped/temporal sampling and drift. [Record](notes/2026-12-12-numerical-deployment.md).

### Frozen-frame next gates

Validate a predeclared low-rank directional vs high-rank quadratic vs support-free/energy portfolio; optimize global caps for threshold groups and investigate genuine finite-population corrections, independent large deployment/temporal/person splits, actual action advantage, matched cost, external competitors and independent proof/software checks. Do not continue only favorable low-rank binary simulations; real-data expansion unestablished. [Evidence](notes/2026-12-12-frozen-frame-directional.md).

### Feasible-anchor action priorities

Measure actual refit + expansion cost, benchmark larger independent applications, predeclare action margins, include intentionally weak feasible refits and clear reverse-action alternatives, selection based on training only. Investigate shared variance validation and finite-pool known-covariate contrasts/stratification, singular and higher-rank paired remainder, repeated action decisions. Avoid further favorable tiny-stump simulations as substitute for representative deployment. [Evidence](notes/2026-12-12-paired-refit-action.md).

### Post-synthesis priorities

1. Independent proof/novelty and verified arithmetic contract audit; reconstruct earlier missing raw records and complete link audit. 2. Predeclare external action and stopping tests, acquisition plus compute cost, useful margin, reverse alternatives, strongest competitors. 3. Dimension/amplification upper/lower gap, active versus passive information and honest adaptive label design. 4. Joint full-pool action refinements and high-rank/singular regimes with explicit geometry cost. See [synthesis](PROJECT_SYNTHESIS.md) and [audit](CLAIM_AUDIT_2026_12_12.md).

### Higher-order / stratified priorities

Sharp rational-function best approximation and dual moment matching, finite A constants, exact-null vs tolerant regimes; label-only known geometry obstructions; validated generalized spectral proxy and allocation optimizing actual confidence bound; covariate cost, external workloads, classical survey baselines; sequential design only after proof. [Continuation](notes/2026-12-12-higher-order-stratified.md).


### Post-consolidation discriminating gates (C168–182)

1. Audit exact statements and closest prior theorems: C172 boundary tilt, C176 nonlinear moment functional conditions, C180 water-filled known-marginal exact-null test; independent reviewer, not another self-check. Separate classical polynomial/weighted chi-square and projection machinery from tree-specific contribution.
2. Seek general known-law projection-space instance complexity and a tolerant analogue of C180, with counterexamples; jointly characterize charged labeled and unlabeled observations without conflating oracle geometry and learned geometry.
3. Low-dimensional interface: finite repeated local types, uniform inverse stability, heterogeneous block masses, singular and growing interfaces. Prove or refute candidate general rates; no generic monotonic overlap claim.
4. Predeclare fixed action margins, both signs, adverse and natural learned dictionaries, independent training/population seeds, strongest information-matched baselines, cost/runtime and failure accounting. No further favorable toy sweeps without discriminating value.
5. Freeze first paper on unrestricted frozen squared-loss correction, exponential geometry obstruction, localized modulus, restricted rates and overlap example, known-law contrast. Develop manuscript and proof review in parallel; retain constructive action/active/nonquadratic work separately. [Audit](notes/2026-12-12-consolidated-certification-frontier.md). No G1/G2 pass.


### Tolerant known-partition follow-up

Review C183 proof with independent reviewer, especially fixed-threshold constant dependence and two-regime mixture contraction, and compare closest fixed-marginal tolerant Pearson chi-square testing. General known-law projection moment-body quadratic upper: test on genuinely overlapping spaces against sign-mixture witnesses, seek variance-aware tolerant analogue or counterexample to quadratic optimality. Joint labeled/unlabeled frontier: explicit experiments charging covariate pilot; avoid assuming oracle geometry. Include C184 as counterexample in theory paper only after independent review. No more generic synthetic sweeps without discriminating target. [Record](notes/2026-12-12-tolerant-known-partition.md).
