# Research roadmap

> Current research priority (2026-12-12): validated population geometry and statistical certifiability of frozen unrestricted correction spaces. See the dated integration section below.

## Long-term target

Build a theory and algorithms for optimizing over adaptively generated functional spaces, where the objective, the attainable directions, and the cost of discovering those directions are jointly considered. Separate approximation, optimization, computation and generalization. A useful result must change understanding or practice, not merely combine familiar tools.

## P0 — Foundations and adversarial literature review (active)

Reconstruct gradient/Newton boosting, atomic optimization, subspace correction, coupled trees, dual screening, and statistical regularization. Produce theorem-to-theorem and algorithm-to-algorithm comparisons with closest work; record assumptions, guarantees, complexity, implementations, and remaining gaps. Reproduce minimal reference algorithms. Review references backward and forward, search alternate terminology, and update before claims are made.

Gate G0: identify a precise obstruction not already resolved by closest work, and a credible test that could falsify the proposed advance. Otherwise narrow or terminate P1; do not start production engineering.

## P1 — Certified structured weak-learner construction (active; highest priority)

Question: can globally coupled objectives be handled in tree construction with exact or tolerance-certified candidate selection and useful computational cost?

Start with convex objectives F(f)=sum_i loss_i(f_i)+h(A^T f-b), fixed A, small coupling dimension q. Quadratic diagonal-plus-low-rank curvature first; nonsmooth and nonlinear composite objectives later. Distinguish exact local quadratic gains, true objective gains, and global ensemble optimality.

1. Derive dense reference restricted solve; compare with Boost-S, correlated trees and GPBoost. Establish diagonal and zero-coupling limits.
2. Analyze aggregate statistics and Schur-complement/Woodbury updates; include global invalidation of cached split scores, leaf regularization, singularity, memory and finite precision. Compare with equally optimized dense and low-rank alternatives.
3. Form primal/dual gain intervals under explicit feasibility, attainment and duality conditions. Certify only within enumerated candidates. Study screening tightness, worst cases and approximate dual errors.
4. Prototype exact exhaustive threshold search, then histogram acceleration; benchmark before modifying production libraries.
5. Extend to nonlinear losses only where sufficient statistics or rigorous evaluation bounds exist; test exact scalar solvers and ordinary line search first.
6. Establish outer convergence only under explicit oracle quality conditions; do not assume greedy trees meet them. Examine predictive risk and behavioral diagnostics independently.

Gate G1: rigorous correctness plus differentiating complexity or screening result, reproducible meaningful advantage over strong baselines in declared regimes, or a valuable impossibility result. If low-rank methods are known or overhead dominates, redirect to characterization or abandon. Paper candidate only after gate.

## P2 — Adaptive functional subspace optimization (conditional)

Question: when should an ensemble generate a new tree, refine a current tree, revisit earlier leaves, or jointly correct weights? Read subspace correction, variable-block coordinate descent, fully corrective matching pursuit and RGF before proposing algorithms.

- Define action family and comparable costs (time, memory, model budget). Separate coefficient corrections from representation expansion and account for rank redundancy.
- Establish reference policies: fixed tree depth, fixed learning rate, periodic correction, greedy block selection, fully corrective selection, cost-normalized greedy heuristic.
- For quadratics, analyze realized projection quality and cumulative contraction; seek guarantees for affordable adaptive actions, not generic projection identities.
- For smooth convex objectives, use sufficient decrease and certified oracle quality; investigate active-space identification and conditional superlinear convergence. Include counterexamples where bounded subspaces cannot attain it.
- Add finite-budget complexity and validation behavior; consider atom-norm constraints for meaningful stopping gaps.

Gate G2: a nontrivial theorem or computationally significant mechanism beyond existing corrective and greedy block algorithms; improvement must survive matched time and model capacity. If no, retain insights and stop.

## P3 — Objective-induced functional geometry (parallel, low initial cost)

Question: which objective modifications change preferred model structures, which change coefficients only, and which influence approximate search paths?

- Formalize value functions over families of admissible subspaces with explicit complexity, intercept and coefficient constraints. Characterize exact and approximate order invariance; seek necessary as well as sufficient conditions and counterexamples.
- Separate loss Hessian conditioning from learner-relative conditioning. Distinguish fixed linear smoother from adaptive discontinuous tree oracle.
- Evaluate auxiliary objectives as proposal mechanisms, accepting steps using a fixed primary objective. Include a primary oracle fallback; an exact best oracle cannot be beaten within its candidate set.
- Test initialization, gradient scaling, step lengths, diagonal majorizers, exact correction, fixed target vs changed estimand. Study regularization and generalization without claiming one implies the other.

Gate G3: a characterization with useful breadth or a reproducible mechanism that improves primary-objective computation beyond tuning; do not publish elementary special cases as broad discoveries.

## P4 — Learning to allocate optimization effort (conditional)

Question: can learned policies select promising operations, accuracy levels or candidate order while retaining deterministic acceptance and fallback guarantees?

Begin only after P1/P2 yield measurable operations and reliable certificates. Formulate state, action, cost and baseline. Compare simple rules, online learning, bandits and learned policies; train on disjoint task families. Evaluate out-of-distribution failure, overhead and robustness. Never allow a learned prediction alone to prune a candidate claimed safely eliminated. Seek consistency/robustness or regret guarantees relative to a declared comparator and budget.

Gate G4: net gain after inference/training overhead, robust fallback, and a theorem or credible new mechanism beyond online scaling and solver configuration.

## Sequencing and portfolio management

P0 -> P1 -> P2 -> P4 is the critical path; P3 can run in parallel using cheap theory and controlled tests. At every gate record proceed/pivot/park/stop, evidence, uncertainty, and next smallest discriminating task. No calendar deadlines or publication venue commitments until scope and resources are agreed. Broader model families enter only after a transfer example exposes a real unresolved problem.

## 2026-12-03 refinement — adaptive functional optimization

Read the [cross-disciplinary review](literature/CROSS_DISCIPLINARY_REVIEW.md) and [closest-work audit](../research/notes/2026-12-03-closest-work.md). Priorities are refined, not expanded into mandatory papers.

P1 (immediate): fixed quadratic dynamic candidate state, exact gain, group/stale-score bounds, adaptive accuracy, and full end-to-end costs. R01 nearest-work comparison remains open. Compare a highly optimized vectorized exhaustive evaluator before claiming any speed benefit; check candidate construction, global score invalidation, memory, ties, finite-precision margins and regularization. If screening overhead dominates, retain structured exact scoring or stop. [Derivations](../research/theory/STRUCTURED_SPLIT_SEARCH.md) and [sanity checks](../research/notes/2026-12-03-verification.md) exist; no gate passed yet.

P2 (principal long-term theory): add near-best adaptive approximation relative to declared representation budget and work, restricted hierarchies first. Read Binev–DeVore, Donoho, AFEM axioms, reduced bases and Temlyakov; examine greedy interaction-discovery limits, lookahead, coarsening and multiple corrective spaces. Add operator-adapted bases: quantify objective-metric orthogonality vs locality and sparsity. A correct local split is not a global approximation guarantee. Compare with Owhadi, block coordinate descent, greedy forests and selected-configuration methods. No arbitrary tree instance-optimality claim.

P3 (parallel): distinguish objective modification from metric change, estimand, coefficient correction, model selection, and statistical path. Add inverse-problem spectral filtering, infinitesimal boosting, shared reduced representations across related objectives, and auxiliary proposal-only search. [Theory notes](../research/theory/OBJECTIVE_AND_REPRESENTATION.md). P4 remains conditional: learn candidate ordering/accuracy/refinement only after measured bottleneck; acceptance remains certified.

Immediate sequence: close R01/R02 audit; dense and vectorized reference; implement group/stale search; benchmark matched objective and candidates; then evaluate restricted near-best and geometry branches. Overall prospective score 8.5/10; no demonstrated publication-level breakthrough. See review for scores and novelty threats.

## Evidence-driven reassessment (2026-12-03)

See [reassessment](../research/notes/2026-12-03-reassessment.md). P1 simple split screening is now supporting work, not primary paper candidate: stronger contrast baseline shows only ~0–9% total speed improvement in tested settings. Preserve negative results. Immediate investigation shifts within P1/P2 to fixed-hierarchy budgeted functional selection under low-rank coupling, using exact additive pricing DP plus dual bound and feasible refits. A small pilot suggests useful bounds and recovery, with explicit arbitrarily large gap example and NP-hardness boundary. Do not claim universal near-best, efficiency, or statistical performance. Next audit separability/DP, hierarchical sparsity, rank-one convexification, conditional gap and stronger exact/approximate solvers, then test scalable work-to-certificate. Investigate budget augmentation via at most q+1 representations under stated assumptions, compared with existing convexification/corrective methods. No gate passed. P3/P4 unchanged; no production fork or manuscript until a differentiating result survives.

### Stable representation refinement (2026-12-03)
The [stable moment approximation notes](../research/theory/STABLE_MOMENT_APPROXIMATION.md) give a conditional resource-augmented guarantee using stable right inverses, with exact arithmetic and explicit model costs. [Evidence](../research/notes/2026-12-03-stable-representation.md) weakens generic soft-penalty benefit; hard localized constraints are a conditional tractable class. P2 immediate branch: identify minimum admissible complexity of global moment directions, not rank alone; use full optimum target projection/refit as baseline, certify vs exact separable tail, add stable correction only when needed. Audit Fortin, reduced bases, spectral design, direct constrained trees, Riesz estimation, omnipredictors. Test same-budget adaptive repair on meaningful constraints, compare mandatory-node/constraint-aware DP and stronger convexification, charge all coarse/learned directions and work. If simple existing methods suffice, park. No population or speed claims; G0/G1 remain open.

### Learnable geometry refinement (2026-12-04)
[Theory and obstruction](../research/theory/LEARNABLE_MOMENT_GEOMETRY.md), [experiments](../research/notes/2026-12-04-learnable-geometry.md). Explicitly separate full empirical prediction-space optimization from population optimization over inference-time functions. G_C<=G<=J: weak intrinsic signal cannot be repaired by more model capacity; low rank and simple representer do not imply cheap statistical estimation. Single-target Lagrangian tilted regression is established and avoids learning all moment representers. Prioritize task-family/amortized reusable representation only if it improves charged representation/work and honest statistical guarantees vs direct per-target constrained fitting and standard multioutput trees/omniprediction. Use independent matrix audits with uncertainty, not point estimates. No automatic exact population feasibility or near-optimality certificate. P2/P3 intersection conditional, prior gates remain open.

### Task-family and certifiability refinement (2026-12-04)
[Reassessment](../research/notes/2026-12-04-task-family-certification.md): generic shared representations not established superior, direct per-task and pooled structures strong. Exact mean gain via low-dimensional state remains supporting tool. Explicitly charge statistical certification as distinct cost; collision lower bound for relative population capture, standard known-discrete quadratic estimator. Reframe certification around well-specified comparator classes and absolute response unless justified population regularity. Broad adaptive representation discovery remains conditional; no gate passed.

### Computational certification refinement
[Evidence](../research/notes/2026-12-04-computational-certification.md): positive numerical result for fixed hierarchy, polynomial sufficient-statistic envelope + penalized pruning, but end-to-end routing dominates learned CART. Focus on reusable statistical audits with charged total costs and justified simultaneous/sequential confidence; no claim for unrestricted boosting. Prospective 7.5–8/10 conditional, nearest literature audit still open. Park generic more complicated screening unless measured bottleneck warrants.

### Reusable certificate composition
[New evidence](../research/notes/2026-12-04-reusable-certificates.md) establishes conditional dense-path audit advantage with same-grid values and exact nested decision fallback. Separate numerical reuse (audit-adaptive lambda/reference safe on fixed functional) from statistical adaptation (incumbents frozen or valid prior). Arbitrary-pruning state composition extends beyond nested paths. Deep/sparse/one-selection negative cases. Focus on concrete dense compression/selection workload and overlapping-model tractability, not generic reusable holdout or generic tree DP novelty. No gate fully passed.

### Overlapping ensemble certification — 2026-12-05
[New theory](../research/theory/TRANSPORTED_ENSEMBLE_CERTIFICATES.md) replaces common-hierarchy composition with transferable support-function witnesses and small coordinatewise optimizations, geometry-based refresh conditions, and linear pricing-state composition when available. [Results](../research/notes/2026-12-05-overlapping-certification.md) establish conditional average audit speed advantage on implicit shallow-tree comparator and actual LightGBM/refit candidates. Direct training histogram cache mathematically exact but mostly redundant vs simple radius-only update; no generic training speedup. Broader bounded low-order graph comparators avoid atomic mass but can saturate statistically. Focus on comparator expressiveness, cost and honest usefulness; theorem-level novelty and independent validation gates remain open.

## 2026-12-11 — Statistical geometry of frozen corrections (immediate research focus)

See [formalization](../research/theory/POPULATION_GAP_GEOMETRY.md). The agreed redirection places statistically efficient population-gap inference before standalone computational caching. Preserve earlier gates and evidence; do not treat this as a new established paper.

G0a: squared loss, frozen incumbent and declared affine correction span, independent audit, bounded residuals; distinguish exact-null from tolerant confidence and labeled/unlabeled/active budgets. Known-geometry quadratic inference is an established benchmark, not novelty.

G0b: two-tree incidence space, forest/cycle decomposition and effective resistance. Derived rare-cycle Omega(d^2) passive total-sample obstruction with matching family upper procedure; exact-null variant Omega(d) only. Review proofs and nearest literature at theorem level. Bounded predictions are a separate target; characterize when rare-cycle obstruction disappears. No full minimax characterization yet.

G0c: evaluate directional geometry and actual boosting representations. Measure maximum implied correction, support, cycle structure, leverage, rare-edge sensitivity, and geometry sample requirements on independent covariates. Compare robust bounded correction, independent Gram, higher-order inference, original log certificate, direct refinement and conditional lower-envelope baselines at matched target and confidence. Current lower-envelope pilot is conservative; park standalone optimization unless a substantially sharper mass/spectral method emerges.

G1 candidate: differentiated upper/lower statistical characterization indexed by meaningful tree geometry, or an honest useful certificate for realistic overlapping spaces that survives strong statistical baselines and charged total cost. Simultaneous model paths and computational reuse are supporting directions only; do not compare different comparator scopes as the same quantity. No publication or production work until proof review, novelty audit and practical evidence.

### Amplification refinement — 2026-12-11 continuation

[New theory](../research/theory/INTERPOLATION_AMPLIFICATION.md). Use known allowable evaluation matrix B, rank d, cell count s, maximum basis interpolation row-sum A. It is a weight-independent circuit/weighted-projection condition measure, not newly invented linear algebra. New derived results: Omega(A+a A^2) geometry lower for fixed separated tolerances, explicit three-partition exponential circuit, matching Hellinger separation, finite-sample upper with min(s,d log(2+d(A+a A^2))) extra factor; three-tree worst-case exponential order, two-tree polynomial with remaining gap. Claims apply to unrestricted corrections and arbitrary passive population weights; do not transfer to bounded correction, active labeling or typical boosting.

Highest-value G0 follow-ups: (i) independent proof review and theorem-level comparison with scaled projections, circuit imbalance, transportation circuits, learnability, proper/improper regression, local stochastic optimization and robust optimal-value inference; (ii) reduce dimension/support multiplier and characterize labeled/unlabeled tradeoff; (iii) develop distribution-specific validated bounds for true optimal prediction amplitude or directional geometry, since global A can be huge; (iv) compare actual certificate widths, power and coverage on difficult population geometries and trained LightGBM, including current small synthetic pilot but independently specified stress sets. Exact-null and tolerant objectives distinct. Reference SDP and uniform SOC upper methods are existence proofs, not optimized practical procedures. Random basis maximum is lower diagnostic, not valid bound for certification. Maintain original bounded log, known-geometry quadratic, semisupervised and stochastic optimization competitors. No G1 pass; no manuscript/production investment until theory review and useful matched empirical evidence.

### Amplification-aware next gates

[Amplification theory](../research/theory/INTERPOLATION_AMPLIFICATION.md) and [certificate inversion](../research/theory/AMPLIFICATION_CERTIFICATE_INVERSION.md) establish candidate localized geometric complexity C=A+aA^2, pairwise separation, exponential three-partition worst-case obstruction, and upper bounds with support/rank factors. Global-A methods are theoretical baselines, not established deployable methods. Pointwise pilot negative for informative positive-gap certificates. Prioritize (1) independent proof and nearest-theorem review; (2) joint statistical complexity in d,A and labeled/unlabeled budgets; (3) validated distribution-specific leverage/correction bounds, including transfer from bounded to unrestricted target; (4) public and adversarial synthetic trained-dictionary geometry and certificate experiments against strong existing methods. No claim of sharp composite minimax rate, cheap A computation, or publication-level novelty.

## 2026-12-12 — Integrated geometry and statistical certification (current immediate priority)

[Repository integration](../research/notes/2026-12-12-integrated-geometry.md) and [new theorem](../research/theory/VALIDATED_SUBMEASURE_GEOMETRY.md). This dated priority supersedes earlier scheduling labels for immediate work, while retaining historical P1–P4 as the long-term portfolio. Unify the program through restricted functional optimal values, geometry discovery, and the four separately charged costs. The main candidate is a geometry-dependent theory of certifiability, plus distribution-specific validated submeasure inference. Global-A engineering remains parked. Strong conditional pilot evidence for frequent-span reference selection on correlated synthetic trained ensembles; severe misspecified and positive rare-circuit failures remain explicit. Design-only selection avoids label multiplicity but cannot identify residual cancellation from covariates alone.

G0a: independently review the amplification, localized Hellinger and submeasure arguments, including rank-deficient support, exact-null versus tolerant and all confidence budgets. Complete theorem-level nearest-work comparison; no G1 pass. G0b: develop and validate residual-informed reference choice and a predeclared cellwise fallback, using independent training/pilot response information at charged cost. Target smaller unlabeled budgets, tighter confidence procedures, support-free implementation with certified numerics. G0c: preregister multi-seed adverse synthetic and held-out public-data benchmarks with matched estimands, information and cost. G1: demonstrate useful, honest certification versus strongest applicable non-oracle baselines, or a differentiated sharp characterization of impossibility/achievability. Matrix task-family capture, constrained coarse spaces, bounded-to-unrestricted transfer, and path/action decisions are conditional extensions after single-target evidence. No publication or production claim.

### Split-weight refinement and next decisive gate — 2026-12-12

[Split-weight theorem and pilot](../research/theory/SPLIT_WEIGHT_CERTIFICATES.md): separate statistical curvature and residual-moment retention. Independent pilot-label selection can handle residual cancellation missed by design proxies, but consumes labels and does not uniformly improve on fixed baselines. Retain this as an option, not a default. Next: confirm on held-out synthetic and public benchmark dictionaries with charged training/pilot/validation/label costs, confidence diagnostics, sharper geometry and quadratic concentration, and strong statistical comparators. Require independent proof and novelty review; retain no G1 pass.

### Geometry-validation experimental gates — 2026-12-12

[Broad benchmark](../research/notes/2026-12-12-geometry-validation-benchmark.md) shifts constructive emphasis to relaxation-first certification. First test residual-energy and full-refinement bounds; escalate to geometry only when appropriate, with joint confidence or fresh audit. Main/alloc/stress experiments show conditional gains and strong negative evidence against default geometry. Next: preregistered realistic high-noise/cancellation workloads, independent model seeds and public datasets with honest external evaluation; geometry cost and numerical rank safeguards; intermediate blockwise upper relaxations, sharper quadratic confidence and strong external statistical competitors. Distinguish exact empirical-population evaluation from deployment. No G1 pass.

### Literature and conditional consistency gates — 2026-12-12

[Record](../research/notes/2026-12-12-literature-consistency.md). Immediate technical lead: pooled joint consistency with explicit exponential conditional quadratic confidence (no physical split). Scope: known allowable finite refinement, unknown probabilities, bounded independent audit, arbitrary misspecification. Strong direct precedents include model-free signal estimation, control variates, nonasymptotic SAA and decoupled quadratic concentration. Require theorem-level comparison, realistic independent model benchmarks, control-variate and applicable external statistical baselines, exact/numerically safe span containment. Partial disjoint cycles help constructed local blocks but are not default. All exploratory, no G1 pass.

### Support-free pooled inference gate — 2026-12-12

[Theory and evidence](../research/notes/2026-12-12-support-free-pooled.md): remove known-support cardinality and use observed exact integer rank; size-biased occupancy lower envelope, shared KL design event with localized transfer, overlapping ridge consistency and two-source control variates. Lead: support-free pooled joint inference, adapt transfer to refinement energy using honest pilot or confidence portfolio, improve omitted-signal inference, and implement exact sparse/validated numerical basis. Control variates need stronger variance-sensitive tails; overlapping partial operators need charged runtime advantage. Natural residuals, external methods, confirmatory 1000+ replications, independent proof/novelty audit and numerical safeguards remain gates; no G1 pass.

### Numerical verification and practical decision gates — 2026-12-12

[Benchmark and verified reference](../research/notes/2026-12-12-numerical-deployment.md) provides N3-style exact core arithmetic under a bounded integer-data contract, with block fallback and verified numerical direction; N4 production integration not reached. Natural trained interaction models provide action-separation evidence, public holdouts mostly unresolved. Next: independent mathematical/code audit; scalable sparse modular/verified linear algebra with measured memory and time; larger representative external audits, predeclared absolute and risk-relative decision tolerances, charged information budgets, strong applicable external comparators. Simple energy/refinement remain mandatory. No G1 pass.

### Frozen-frame directional inference gate — 2026-12-12

[New evidence](../research/notes/2026-12-12-frozen-frame-directional.md): direct moment mean and risk-localized empirical projection with training-only verified whitening can bypass occupancy and conditional transfer for small well-supported representations; negative high-rank and public-data evidence retained. Next gate: geometry/dimension-adaptive confidence-controlled portfolio, better global caps and finite-population correction, representative independent deployment splits with action advantage, external competitors and independent proof/software verification. No G1 pass.

### Shared-confidence and finite-pool continuation

[Theory and experiments](../research/notes/2026-12-12-shared-finite-audit.md). Two directional bounds share one population-optimizer moment event; exact SRS correction and finite-population variance factors enable a quadratic branch. Use complement concentration and deterministic subset fallback for known finite pools. Quadratic branch not recommended by default at low rank. Next gate: matched sequential acquisition, independent training geometry selection and large independent action-level workloads; independent proof and numerical review. No G1 pass.

### Paired action next gates

[Feasible-anchor benchmark](../research/notes/2026-12-12-paired-refit-action.md) supports conditional information savings and positive finite-row action results, not general deployment. Next large genuinely independent holdout data and application-specific action margins/costs; stronger reverse-action populations, training-only anchor selection including adverse refits, paired pooled/singular and higher-rank bounds; repeated decisions with fresh audits or sequential guarantees; independently review theory and software. Full-known-pool covariate design and stratified label acquisition are distinct information settings. No G1 pass.

### Consolidated current gate

Read [research synthesis](../research/PROJECT_SYNTHESIS.md) and [claim audit](../research/CLAIM_AUDIT_2026_12_12.md) before further extensions. Highest priority independent theorem/code review and confirmatory independent workloads with charged full costs, both action signs, conventional feasible-action/SAA comparators and regime-matched external methods. Theory: close dimension-amplification gap; distinguish passive, known geometry, and active full-pool labels; investigate honest allocation and high-rank/singular joint bounds. Park unsupported universal optimization speedup and generic portfolios. No G1 pass.

### Higher-order / fixed design gate

[New results](../research/notes/2026-12-12-higher-order-stratified.md) justify best-polynomial/dual-measure characterization of the rational circuit functional, explicit degree/range constants, exact-null and label-only obstructions. For full-pool acquisition, compare strong survey/model-assisted designs, validate sparse matrix/range computations, challenge weak centers and rare actions, then extend to actual sequential policies with valid confidence. Independent review and representative application/cost benchmarks remain highest gates. No G1 pass.

### Publication baseline — 2026-12-12

[Consolidation audit](../research/BASELINE_AUDIT_2026_12_12.md): start Paper 01 on frozen squared-loss population gap, explicit amplified three-partition geometry, localized separation and constructive reference certificate, known-Gram contrast. Restricted moment/overlap supplements conditional on independent proof review and exact-artifact availability. Known-partition C179–186 and practical action/acquisition remain separate research tracks. All C01–186 retained. Full clean-checkout replay, independent theorem/novelty review and paper-specific reproducibility required before submission. No G1/G2 pass.
