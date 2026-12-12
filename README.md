# Structured Functional Optimization for Machine Learning

> Current research priority (2026-12-12): validated population geometry and statistical certifiability of frozen unrestricted correction spaces. See the dated integration section below.

Research program, initialized 2026-12-02. Status: exploratory, not a claim of novelty or a software release.

**Mission:** jointly study objective geometry, functional representation, and the cost of discovering and refining that representation. Begin with gradient-boosted trees; generalize only when mathematically justified.

- [Roadmap and decision gates](docs/ROADMAP.md)
- [Literature and reading sequence](docs/LITERATURE.md)
- [Mathematical framework](docs/MATHEMATICS.md)
- [Experimental protocol](docs/EXPERIMENTS.md)
- [Research workflow](CONTRIBUTING.md)
- [Human/AI research rules](AGENTS.md)
- [Claims registry](research/CLAIMS.md)
- [Decision log](research/DECISIONS.md)
- [Prioritized backlog](research/BACKLOG.md)

P1: certified structured weak-learner construction (active). P2: adaptive functional subspaces (conditional). P3: objective-induced representation geometry (parallel, exploratory). P4: learning to allocate optimization effort (conditional). No commitment to a fixed number of papers.

Public-repository policy: do not upload private drafts, data, or unpublished detailed derivations without owner approval. Licensing and authorship are undecided. This starter contains planning documents only.

## Research update — 2026-12-03

- [Cross-disciplinary review and expanded reading program](docs/literature/CROSS_DISCIPLINARY_REVIEW.md)
- [Closest-work audit (R01, partial)](research/notes/2026-12-03-closest-work.md)
- [Structured split gains and dynamic screening derivations](research/theory/STRUCTURED_SPLIT_SEARCH.md)
- [Objective geometry and representation](research/theory/OBJECTIVE_AND_REPRESENTATION.md)
- [Synthetic verification record](research/notes/2026-12-03-verification.md) and [reproducible script](experiments/verify_structured.py)

The program now includes exploratory derivations and synthetic checks, not only planning documents. P1 remains immediate; near-best adaptive representation and operator-adapted geometry strengthen P2 as the long-term theoretical focus. G0 and G1 remain open. The owner authorized public release of this research update on 2026-12-03; raw private attachments and data are not included. No license, authorship or visibility changes.

## Reassessment — 2026-12-03

[Evidence and revised priorities](research/notes/2026-12-03-reassessment.md) include 78 paired synthetic split searches and a 240-instance fixed-hierarchy experiment. Cheap dual screening prunes many exact evaluations but shows little end-to-end speed advantage against the stronger vectorized baseline; park as a standalone direction. [Regularized split derivation](research/theory/REGULARIZED_SPLIT_DUAL.md), [budgeted hierarchy dual theory](research/theory/BUDGETED_HIERARCHY_DUAL.md), [split pilot](experiments/split_dual_pilot.py), [contrast pilot](experiments/contrast_pilot.py), [hierarchy pilot](experiments/hierarchy_dual_pilot.py). The current lead is certified budgeted representation construction with explicit counterexamples, not a novelty or publication claim. G0/G1 remain open.

Further [perspective-equivalence audit](research/theory/PERSPECTIVE_EQUIVALENCE.md): the hierarchy dual bound is a standard-type perspective relaxation with an ideal support polytope. Stronger existing convexification baselines are mandatory before novelty claims.

## Stable representation and constraint preservation
[Theory](research/theory/STABLE_MOMENT_APPROXIMATION.md) and [research reassessment](research/notes/2026-12-03-stable-representation.md): isolate coupling directions in an admissible coarse space with explicitly charged complexity; derive a penalty-independent approximation factor using smallest captured eigenvalue. Fortin/inf-sup/supremizer methods are direct prior art. New stronger x* target baseline recovers 189/240 previous hierarchy optima; fixed coarse augmentation rarely improves same-budget soft cases. Adaptive repair is feasible 300/300 and optimal 254/300 in synthetic hard constraints (same instances used to develop policy; not confirmatory). No established novelty, runtime or population guarantee. Next: direct constraint-aware comparator and tractable regimes of statistically learnable stable correction spaces.

## Learnable geometry — 2026-12-04
[Population theory](research/theory/LEARNABLE_MOMENT_GEOMETRY.md) and [reassessment](research/notes/2026-12-04-learnable-geometry.md): G_C<=G<=J separates admissible model capture, intrinsic predictability and observed geometry. Optimizing unrestricted observations then regressing may fail population moments even with infinite data; direct constrained fitting remains a strong baseline. 3600 finite-cell trials, 600 multivariate identity checks, and 400 shared-partition trials. New conditional focus: reusable representations for families of requirements, with charged complexity, information limits and independent audit. No paper-level novelty or performance superiority established.

## Task families and certifiability — 2026-12-04
[Theory](research/theory/TASK_FAMILIES_AND_CERTIFIABILITY.md) and [evidence](research/notes/2026-12-04-task-family-certification.md): exact task-average nested gain via small matrix; stronger direct and pooled partition baselines, 200 synthetic training instances; collision lower bound on honest relative capture and standard quadratic-functional upper estimator. Distinguish learning from certifying. Shared structures alone not a contribution; no measured speed advantage or original breakthrough.

## Computational certificate benchmark — 2026-12-04
[Consolidated theory](research/theory/ORACLE_GAP_CERTIFICATES.md), [new numerical evidence](research/notes/2026-12-04-computational-certification.md), [small reference script](experiments/certificate_reference.py). Bounded-loss log envelope compressed into five leaf polynomial statistics; penalty pruning permits threshold decisions without exact DP. 525 exploratory case records; cached large hierarchies show substantial speed/width gains, raw learned CART routing eliminates most total speed advantage. Full timed code and CSVs supplied in conversation archive, not in this commit. Previous attempted update had not reached main. No production boosting or generalization claim.

## Reusable statistical certificate states
[Theory](research/theory/COMPOSITIONAL_CERTIFICATE_CACHE.md), [benchmark record](research/notes/2026-12-04-reusable-certificates.md), [independent reference](experiments/reusable_certificate_reference.py). Frozen hierarchy and node values: exact same-grid composition for arbitrary prunings and incremental updates for nested paths; simultaneous confidence, exact nested decision fallback. Dense learned CART path 3.84x exact-decision audit speed at .03, arbitrary-pruning grid vs tuned 5.25x, raw routing included. Sparse/deep-chain/one-selection negative evidence retained. 185 exploratory setups; full timed archive provided separately. No publication-level novelty or unrestricted boosting claim.

## Overlapping ensemble certificates — 2026-12-05
[Theory](research/theory/TRANSPORTED_ENSEMBLE_CERTIFICATES.md), [experimental record](research/notes/2026-12-05-overlapping-certification.md), [strong-baseline summary](experiments/overlap_benchmark_summary.csv), [independent reference](experiments/certificate_transport_reference.py). Reuse certified support witnesses across changing incumbents, parameters and atomic radii; bounded low-order interaction projection and signed histogram state as conditional extensions. On 1424 implicit-tree certificate queries, exact prices 1677→393, all numerical tolerances resolved, median total audit speedup 1.23x (10/12 setups faster) vs strong warm-started baseline. Elaborate state caching shows limited additional benefit; comparator breadth and statistical width critical. Full experimental archive provided separately. No unrestricted GBT or paper-level novelty claim.

## Population-gap geometry and statistical certification — 2026-12-11

[Theory and evidence](research/theory/POPULATION_GAP_GEOMETRY.md), [verification](experiments/rare_cycle_verification.py), [conditional pilot](experiments/conditional_cycle_pilot.py), [results](experiments/conditional_cycle_pilot.csv). Agreed statistical redirection: declare the frozen additive correction space and audit population; separate known/unknown geometry and exact-null/tolerant certification. A rare closing edge of a bipartite cycle yields a derived Omega(d^2) passive total-sample lower bound for tolerant unrestricted two-tree certification, matched within its known-conditional-mean subfamily. A related exact-null example gives Omega(d), not a general exact-null rate. Edge-insertion and TV-stability identities identify the mechanism. A conditionally unbiased quadratic estimator under lower reference weights gives honest finite-sample certificates without population invertibility, but the pilot exposes a large uncovered-mass penalty. All synthetic, unreviewed, closest-work audit incomplete; no publication claim or broad boosting guarantee.

### Interpolation amplification and exponential certification obstruction — 2026-12-11 continuation

[Theory and evidence](research/theory/INTERPOLATION_AMPLIFICATION.md), [symbolic verification](experiments/amplification_verification.py), [LightGBM geometry pilot](experiments/frozen_tree_geometry_pilot.py), [raw results](experiments/frozen_tree_geometry_pilot.csv). Maximum basis interpolation row-sum A is a classical weighted-projection/circuit-imbalance geometry measure. Derived general circuit lower Omega(A+a A^2) for fixed separated tolerances a<=1/4, b=1/2; three-partition explicit rank d=3k circuit A=5*2^(k-1)-3 yields exponential passive total-sample obstruction. Derived matching-order Hellinger separation and finite-sample upper O((A+a A^2) min(s,d log(2+d(A+a A^2)))) using all labeled observations, fixed confidence. Not matching full minimax; no strong practical estimator evidence. Three-partition worst case exponential in rank, with known allowable finite support and unrestricted corrections. Six synthetic LightGBM fits/24 frozen prefixes: substantial sampled basis amplification but modest actual correction magnitude. No independent proof review, complete closest-work audit or publication-level claim.

### Amplification-aware certificate inversion — 2026-12-11 continuation

[Theory and pilot](research/theory/AMPLIFICATION_CERTIFICATE_INVERSION.md), [reproducible comparison](experiments/pointwise_amplification_pilot.py), [81 result records](experiments/pointwise_amplification_pilot.csv). Continuous inversion of uniform residual-moment bounds via scalar bisection and SOCP; alternative explicit pointwise Bernstein certificate requiring only empirical projection energy and a validated amplification bound. Derived null-expectation bounds distinguish conditional-mean null and misspecified comparator null. 54,000 synthetic audit datasets: pointwise method improves on conservative gain Bernstein, but global amplification is often too costly for informative positive-gap bounds; oracle known geometry substantially tighter. Symbolic circuit checks and 24 trained LightGBM geometry diagnostics rerun successfully. No new real-model certification, conic benchmark, independent proof review, or novelty claim.

## Research integration and validated submeasure geometry — 2026-12-12

[Mathematical development](research/theory/VALIDATED_SUBMEASURE_GEOMETRY.md) and [repository-wide audit, evidence and gates](research/notes/2026-12-12-integrated-geometry.md). The immediate theoretical and constructive focus is now the statistical certifiability of a frozen unrestricted correction representation, with explicit representation, optimization, information and certification costs. Preserve the amplification impossibility results; do not assume a favorable unknown population geometry or silently narrow the comparator.

Pilot-frozen leverage weighting on a frequent row span, independent matrix Bernstein validation, debiased quadratic residual inference, and a separately charged discarded-energy allowance yield a finite-sample upper certificate for the original unrestricted gap. Design-only selection avoids spending label confidence across unselected rules. Three exploratory pilots (3000 + 840 + 240 dataset runs, partly overlapping circuit seeds) provide conditional positive evidence on four synthetic trained LightGBM populations and decisive negative evidence on severe rare-circuit cancellation. Frequency-span rules eliminate spectral fallbacks in the follow-up but can still yield vacuous bounds because the relaxation destroys cancellation. All new scripts and aggregate CSVs are included. No established novelty, independent proof review, real-data effectiveness, total-sample optimality or G1 pass.

### Split curvature and residual-moment weights — 2026-12-12

[Theory and evidence](research/theory/SPLIT_WEIGHT_CERTIFICATES.md), [script](experiments/split_weight_geometry_pilot.py), [96 aggregate records](experiments/split_weight_geometry_pilot.csv). Decoupling curvature weights from residual-moment weights retains the unrestricted target, permits square-root moment weighting with the same worst-case variance coefficients, and exposes the trade-off with residual cancellation. A matched total-label-budget residual-informed selector resolved the adverse triple8 misspecified-null design-only failure in 30/30 runs, but remained weaker than the best fixed baseline on that configuration and did not solve the positive-gap case. 240 exploratory datasets and 1000 algebra sanity checks; no independent proof review or practical superiority claim.

### Broad geometry-validation benchmark — 2026-12-12

[Evidence and theory](research/notes/2026-12-12-geometry-validation-benchmark.md), [executed scripts and summaries](experiments/geometry_validation_2026_12_12/README.md). Main 13,600 audits, 9,200 allocation audits, 1,200 high-noise/cancellation stress audits, 300 additional portfolio audits (portfolio also reuses stress draws). Scalar eigenvalue confidence inversion reduces spectral fallbacks but sacrifices anisotropy. Mandatory simple residual-energy and common-refinement baselines beat elaborate methods on low-noise trained populations. In engineered high-noise cancellation on frozen learned dictionaries, validated geometry can materially improve upper bounds at large data budgets. 420,000 geometry confidence checks and numerical scaling stress; no general practical superiority, real deployment, or independent novelty claim.

### Closest-work and joint conditional consistency benchmark — 2026-12-12

[Theory, literature and evidence](research/notes/2026-12-12-literature-consistency.md), [executed experiments](experiments/consistency_literature_2026_12_12/README.md). Closest modern precedent: Livne, Azriel and Goldberg (2025) model-free best-linear signal estimation with known covariate distribution and control variates. New finite-support pooled joint estimator charges lower-weight uncertainty by estimated signal instead of full mass; a conditional split-averaging exponential bound sharpens Cantelli inference without physically splitting labels. 3,780 main audit runs, 100 additional SAA sensitivity runs, 49,280 method records total, 500 exact conditional enumerations (297,498 states). Partial disjoint cycles help block-structured cases but often leave substantial defect on learned dictionaries. Pooled exponential promising on engineered cancellation; not generally superior to matrix/refinement. No external deployment or full external-method implementation, independent proof review, or publication claim. Full conversation archive SHA256 d7375b55c16680b6c6aba29135dad09d8fbbee31e979212fba0f46d3de782eed.

### Support-free pooled inference and conditional variance — 2026-12-12

[Theory and evidence](research/notes/2026-12-12-support-free-pooled.md), [executed benchmark](experiments/support_free_pooled_2026_12_12/README.md). Size-biased occupancy inversion removes the known-support requirement for simultaneous lower cell masses; localized KL transfer shares the original design event; exact observed-row pivots address redundant integer leaf features. Overlapping ridge defect operators and two-source conditional control variates derived and tested, with aggregate variance validation. 2700 new audit runs, 16740 method records (1200 aggregate-variance replays), 24000 occupancy draws. Mixed performance; no universal superiority, independent proof review or deployment claim. Raw archive SHA-256 4bae9c88453affe949685cb58b83a7bf801e71b791eba873bd1795522125ecaf.

### Numerical verification and decision-level model audits — 2026-12-12

[Research record](research/notes/2026-12-12-numerical-deployment.md), [reference implementation and executed benchmarks](experiments/numerical_deployment_2026_12_12/README.md). Exact integer/rational checks of conservative pooled reference projection, support-free probability limits and confidence arithmetic; bounded leaf-row kernel and fail-closed block relaxation. 300 exact operator stress cases, paired integer preconditioning repair, 100 conditional moment and 100 leaf-kernel checks. 11,748 simulated/replay audits plus 60 public one-pass audit configurations; 7,200 joint refit-versus-addition decisions. Natural interaction misspecification on trained stumps gives meaningful conditional advantage, while public holdout resolution remains poor and simple energy/refinement win on low-defect natural ensembles. Research-grade exact reference, not production or external deployment validation. No G1 pass.

### Training-frozen directional inference and finite-pool audits — 2026-12-12

[Theory and evidence](research/notes/2026-12-12-frozen-frame-directional.md), [scripts and summaries](experiments/frozen_frame_2026_12_12/README.md). Integer-verified training whitening, global threshold-group norm caps, scalar spectral validation, direct population-moment mean and risk-localized empirical projection avoid cell occupancy in favorable low-rank frames. On six reused fair-affairs holdouts median upper bounds .0248/.0229 vs pooled .0673; other convenience datasets remain difficult. RAND HIE finite remaining row-pool audits (not independent people or deployment) validate small refit gaps, no positive expansion comparison; 900 scored learned-model draws plus 30 reused public holdouts, 72000 known-geometry dimension simulations. Direct mean loses to quadratic debiasing at high rank. No universal advantage or independent proof/production claim.

### Shared-confidence finite-pool audit — 2026-12-12

[Research note](research/notes/2026-12-12-shared-finite-audit.md), [executed scripts and summaries](experiments/shared_finite_audit_2026_12_12/README.md). A shared fixed-optimizer event allows honest minimum of coordinate-mean and empirical-projection certificates without duplicate moment confidence. Complement concentration and deterministic geometry/subset bounds exploit known finite-pool sampling fractions. Corrected finite-population quadratic U-statistic is unbiased and has explicit variance factors. In 306 new RAND row-pool audits shared inference improves stopping resolution at 2,048 labels (41/60 vs 28/60); quadratic branch never wins against the four-event shared certificate. 200 exhaustive checks and 8,000 oracle-Q simulations. Fixed row pools, not independent deployment evidence. Complete archive SHA-256: b00df2d3301bb10baffc119c81a0ddc1f66cae0c1c6d4cb5ceb8e894e7dfe3af.

### Feasible-anchor paired action certification — 2026-12-12

[Theory and evidence](research/notes/2026-12-12-paired-refit-action.md), [executed scripts and summaries](experiments/paired_refit_2026_12_12/README.md). Compare a frozen expansion g=v0+h to the entire original refit span through the paired loss contrast plus the remaining gap after feasible refit v0. At 8192 labels on 18 favorable new synthetic populations, paired 296/540 vs separate 120/540; no false expansion on six near-boundary unfavorable populations. Variance-sensitive SRS and tighter training caps yield 29/60 positive decisions (28/60 joint) on six favorable fixed RAND row populations at 8192 distinct labels; all successes on 4-stump models. Actual public holdouts: one individual upper resolves expansion, no joint interval resolves a decision; no population truth or representative deployment claim. Archive SHA-256 0c6532bf229671f530e9187d49d8c3a03d1195aef4d4cd7eeb8fef648a57f220. 2880 scored audit draws, 30 public holdouts; replays not counted again.

### Project-wide synthesis and audit — 2026-12-12

Start with [unified problem and research map](research/PROJECT_SYNTHESIS.md), [claim/evidence audit](research/CLAIM_AUDIT_2026_12_12.md), and [new proofs and experiments](research/notes/2026-12-12-project-wide-audit.md). Reconciled 399,438 selected archived records (398,748 scored), not an independent reproduction of all experiments. Derived direct-sum amplification lower bound and a two-event joint finite-pool action upper certificate with complete covariate access. All 315 direct-sum checks exact; 1,464 floating-point and 372 rational finite-pool audit records, 3,049 exhaustive subset checks. No new external deployment population or G1 pass. Full audit archive SHA-256 `39621d8294841635f62cf3e2d05824ff536dfb94cd3e4bb0dd45c6a5c50a7ee0`.

### Higher-order information and stratified full-pool audits — 2026-12-12

[Theory and evidence](research/notes/2026-12-12-higher-order-stratified.md), [experiments](experiments/higher_order_stratified_2026_12_12/README.md). Fixed-order moment matching strengthens tolerant passive circuit lower bounds to Omega_m(k^(m/(m+1)) a A²) under increasing amplification conditions; polynomial count estimator gives restricted direct-sum upper bound, not matching in general. Stratified known-pool joint action interval derived with frozen design, tested on 9600 draws (19200 records); selector improves some rare-action and RAND decisions but not universally; centered bound often worse. 936 exact moment-match, 72 exact polynomial and 611 exhaustive stratified checks. Archive SHA256 d6a1fc53bca27450abb85a6f03af25958f18e8addcc0aa77edb044c124f0eaa5. No independent review or G1 pass.


### Consolidated statistical certification frontier — 2026-12-12

[Audit and unified theory](research/notes/2026-12-12-consolidated-certification-frontier.md), [restricted rates](research/notes/2026-12-12-restricted-minimax.md), [moment geometry](research/notes/2026-12-12-moment-geometry.md), [shared-cell circuits](research/notes/2026-12-12-overlapping-circuits.md), [known-geometry power records](experiments/known_geometry_2026_12_12/known_geometry_power.csv). Three recent local exact verification programs replayed; known-law rank-worst-case upper and exact-null known-partition water-fill minimax result derived. 48 exact cases, 11,343 grid comparisons, 288 mixture checks and 54,000 exploratory draws. Seven restricted circuit rate regimes and a shared-cell counterexample, not general overlapping-ensemble minimax. Distinguish geometry uncertainty, signal uncertainty and sampling access. No independent proof/novelty review, full historical reproduction, G1/G2 pass or deployment claim.


### Tolerant known-partition certification — 2026-12-12

[Theory and evidence](research/notes/2026-12-12-tolerant-known-partition.md), [executed checks](experiments/tolerant_known_partition_2026_12_12/README.md). Derived/unreviewed matching fixed-positive-tolerance instance complexity via budget-dependent weighted water fill; explicit dominant-cell/rare-tail counterexample to replacing exact-null threshold with separation. General known-law projection moment-body quadratic upper only. 63 rational cases, 1,367 grid pairs, 450 numerical mixture checks and 48,000 exploratory draws. No general overlap lower, external deployment, independent review or G1/G2 pass.

### Consolidated research baseline and Paper 01 — 2026-12-12

[Baseline integrity audit and paper scope](research/BASELINE_AUDIT_2026_12_12.md). All C01–186 retained, five local ZIPs pass CRC, recent exact witnesses and 102000 same-seed audit draws replayed. Full historical clean-checkout reproduction remains incomplete. Paper 01 centers on tree-realizable amplification and population certification, not a general boosting algorithm or arbitrary-overlap minimax result. Independent proof and novelty review and paper-specific reproduction are outstanding. No G1/G2 pass.
