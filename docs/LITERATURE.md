# Literature map and reading sequence

Initial reading queue, not a completed systematic review. Links identify starting sources; verify metadata, versions and theorem statements against originals before citation. Recent preprints are not established consensus. Record full-text inspection separately from abstract discovery.

## Tier 1 — closest competing work (read before P1 implementation)

| Source | Extract / novelty test |
|---|---|
| [Boost-S: Gradient Boosted Trees for Spatial Data](https://pmc.ncbi.nlm.nih.gov/articles/PMC9615557/) | Full coupled split evaluation; actual complexity and code; determine overlap with structured computation. |
| [Saha, Basu & Datta, Random Forests for Spatially Dependent Data](https://arxiv.org/abs/2007.15421) | GLS splitting, covariance representations, efficient updates. |
| [Rabinowicz & Rosset, Tree-Based Models for Correlated Data (2022)](https://www.jmlr.org/papers/v23/21-0885.html) | Coupled criteria, prediction and stopping; inspect low-rank/sparse methods. |
| [Sigrist, Gaussian Process Boosting](https://arxiv.org/abs/2004.02653) | Structured covariance and scalable likelihood, distinctions from aggregate constraints. |
| [Grubb & Bagnell, Generalized Boosting Algorithms for Convex Optimization](https://arxiv.org/abs/1105.2054) | General convex functional optimization and oracle assumptions. |
| [Johnson & Zhang, Regularized Greedy Forest](https://arxiv.org/abs/1109.0887) | Corrective ensemble optimization and structural refinement. |
| [XGBoost custom objectives](https://xgboost.readthedocs.io/en/latest/tutorials/advanced_custom_obj.html) | Separability assumptions and diagonal upper bounds. |
| [Fercoq et al., Mind the Duality Gap (2015)](https://proceedings.mlr.press/v37/fercoq15.html) | Safe screening from dual regions; translate cautiously to split candidates. |
| [Ndiaye et al., Gap Safe Screening (2017)](https://jmlr.csail.mit.edu/beta/papers/v18/16-577.html) | Dynamic certificates and gap-dependent screening. |
| [Lin et al., GOSDT (2020)](https://proceedings.mlr.press/v119/lin20g.html) | Bounds and pruning in globally optimal trees; different certificate scope. |
| [Optimal Sparse Regression Trees](https://pmc.ncbi.nlm.nih.gov/articles/PMC11034802/) | Strong regression-tree lower bounds; exact small-case benchmark. |
| [Restricted Newton boosting (2026 preprint)](https://arxiv.org/abs/2605.00581) | Check current version, oracle edge assumptions and convergence; avoid redundant general theory. |
| [Affine-invariant cubic Newton with weak learners (2026 preprint)](https://arxiv.org/abs/2610.33516) | Verify current version and geometric damping/weak-oracle analysis. |

## Tier 2 — foundations, chronological route

| Work | What to learn |
|---|---|
| Frank & Wolfe (1956), An Algorithm for Quadratic Programming | Linear minimization oracle; constrained gaps. |
| Dantzig & Wolfe (1960), Decomposition Principle for Linear Programs | Pricing and restricted masters; convexification assumptions. |
| Friedman & Stuetzle (1981), Projection Pursuit Regression | Adaptive functional component generation. |
| Breiman et al. (1984), Classification and Regression Trees | Recursive partitioning and greedy approximation. |
| Jones (1992), A Simple Lemma on Greedy Approximation in Hilbert Space | Approximation rates. |
| [Xu (1992), Iterative Methods by Space Decomposition and Subspace Correction](https://doi.org/10.1137/1034116) | Subspace correction and stable decompositions. |
| Barron (1993), Universal Approximation Bounds for Superpositions of a Sigmoidal Function | Greedy approximation and rates. |
| Mallat & Zhang (1993), Matching Pursuits with Time-Frequency Dictionaries | Dictionary geometry. |
| Tibshirani (1996), Regression Shrinkage and Selection via the Lasso | Sparse representation and regularization. |
| Freund & Schapire (1997), A Decision-Theoretic Generalization of On-Line Learning and an Application to Boosting | Weak learning and additive models. |
| Mason et al. (1999), Boosting Algorithms as Gradient Descent | Functional gradient interpretation. |
| [Friedman et al. (2000), Additive Logistic Regression](https://doi.org/10.1214/aos/1016218223) | Newton-style boosting. |
| [Friedman (2001), Greedy Function Approximation](https://doi.org/10.1214/aos/1013203451) | General gradient boosting. |
| [Bühlmann & Yu (2003), Boosting With the L2 Loss](https://doi.org/10.1198/016214503000125) | Spectral dynamics and bias/variance. |
| Efron et al. (2004), Least Angle Regression | Stagewise and LASSO paths. |
| [Rosset et al. (2004), Boosting as a Regularized Path](https://www.jmlr.org/papers/v5/rosset04a.html) | Implicit regularization. |
| [Zhang & Yu (2005), Boosting with Early Stopping](https://doi.org/10.1214/009053605000000255) | Optimization versus consistency. |
| [Barron et al. (2008), Approximation and Learning by Greedy Algorithms](https://arxiv.org/abs/0803.1717) | Statistical approximation bounds. |
| Shen & Li (2010), On the Dual Formulation of Boosting Algorithms | Column generation and totally corrective boosting. |
| [Tibshirani (2015), A General Framework for Fast Stagewise Algorithms](https://www.jmlr.org/papers/v16/tibshirani15a.html) | General stagewise trajectories. |
| [Locatello et al. (2017), Generalized Matching Pursuit and Frank-Wolfe](https://proceedings.mlr.press/v54/locatello17a.html) | Atomic geometry and convergence. |
| [Locatello et al. (2018), On Matching Pursuit and Coordinate Descent](https://proceedings.mlr.press/v80/locatello18a.html) | Greedy oracle and accelerated methods. |
| [Lu et al. (2020), Accelerating Gradient Boosting Machines](https://proceedings.mlr.press/v108/lu20a.html) | Inexact weak learner and acceleration. |
| [Nutini et al. (2022), Let's Make Block Coordinate Descent Converge Faster](https://jmlr.org/papers/v23/18-045.html) | Variable blocks, greedy selection, active-set complexity, local superlinear results; direct P2 novelty threat. |

## Tier 3 — extensions

- P1: [XGBoost](https://arxiv.org/abs/1603.02754), [LightGBM](https://proceedings.neurips.cc/paper/2017/hash/6449f44a102fde848669bdd9eb6b76fa-Abstract.html), [ExactBoost](https://proceedings.mlr.press/v151/csillag22a.html), [FairGBM](https://arxiv.org/abs/2209.07850); compare cost, nonseparable loss handling, and constraint semantics. Convex analysis: Rockafellar, Convex Analysis (1970); Boyd & Vandenberghe, Convex Optimization (2004); Sun & Tran-Dinh, Generalized Self-Concordant Functions (2019). Review Fenchel duality, conjugates, primal-dual gaps, numerical stability.
- P2: [Nutini et al. (2015), Gauss-Southwell coordinate descent](https://proceedings.mlr.press/v37/nutini15.html); greedy vs random selection cost, adaptive blocks, fixed vs generated dictionary, Frank-Wolfe away steps and active-set identification.
- P3: [Du et al., Adapting Auxiliary Losses Using Gradient Similarity](https://arxiv.org/abs/1812.02224); compare objective shaping vs proposal-only oracle; continuation, spectral filtering and early stopping; investigate projection invariance, weighted regression, statistical estimands and regularization paths. Read Raskutti, Wainwright & Yu (2014) on early stopping in kernel regression.
- P4: [Gao et al. (2025), Gradient Methods with Online Scaling](https://proceedings.mlr.press/v291/gao25a.html), [Chu et al. (2025), Provable and Practical Online Learning Rate Adaptation with Hypergradient Descent](https://proceedings.mlr.press/v267/chu25a.html), [Optimal Robustness-Consistency Trade-offs for Learning-Augmented Online Algorithms (2020)](https://papers.neurips.cc/paper_files/paper/2020/hash/5bd844f11fa520d54fa5edec06ea2507-Abstract.html). Study regret, comparator cost, fallback and out-of-distribution robustness.

## Search and review protocol

Search Google Scholar, Semantic Scholar, arXiv, OpenReview, JMLR, PMLR, optimization journals and relevant software docs. Query synonyms: generalized least squares tree, structured Hessian, nonadditive objective, dual split bounds, dynamic screening, parametric tree optimization, greedy block selection, adaptive dictionary, subspace correction, atomic norm, oracle complexity. Follow backward and forward citations from nearest papers; search code and supplementary material; date and log queries, negative results and version IDs. Update searches at gates and before submission. A source note must include link, version/date, inspection level, exact theorem/algorithm location, assumptions, result, complexity, overlap, differences and unresolved questions. Never infer novelty from an unsuccessful keyword search. Track full-text review status rather than claiming every queued paper was read.

## Expanded historical and interdisciplinary reading map (2026-12-03)

See [cross-disciplinary review](literature/CROSS_DISCIPLINARY_REVIEW.md) for history of mathematics/statistics/physics, adaptive FEM and wavelets, nonlinear approximation, reduced bases, quantum selected-configuration algorithms, multigrid, operator-adapted geometry, stochastic descent, modern boosting and greedy-tree limitations. It includes a prioritized reading sequence and research implications. [Closest-work notes](../research/notes/2026-12-03-closest-work.md) record the specific P1 overlap. Do not mark the expanded reading queue as fully reviewed.

## Additional closest-work search — budgeted representations

[RF-GLS implementation paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10112657/) explicitly identifies cubic leaf-count candidate evaluation; [Das & Kempe](https://jmlr.org/papers/v19/16-534.html) weak submodularity; [tree DP separability (2023)](https://arxiv.org/abs/2305.19706), [fair optimal trees (2022)](https://proceedings.neurips.cc/paper_files/paper/2022/hash/fe248e22b241ae5a9adf11493c8c12bc-Abstract-Conference.html), [exact tree projection](https://optimization-online.org/2013/04/3835/), [model-based compressed sensing](https://arxiv.org/abs/0808.3572), [rank-one convexification](https://jmlr.org/papers/v26/19-159.html), [sparse quadratic hardness](https://doi.org/10.1007/s10957-024-02593-1), [principal component hierarchy](https://proceedings.mlr.press/v139/vreugdenhil21a.html), [proximal bundle dual methods](https://doi.org/10.1137/S1052623498332336), [Frank-Wolfe meets Shapley-Folkman](https://arxiv.org/abs/2406.18282), [decomposable branch-and-price optimal classification trees (2026)](https://doi.org/10.1007/s12532-026-00343-0). See [technical notes](../research/theory/BUDGETED_HIERARCHY_DUAL.md). These were targeted source discovery/selected passages, not complete algorithm/code audit; compare before claims.

See the [perspective equivalence audit](../research/theory/PERSPECTIVE_EQUIVALENCE.md) for additional nearest references in structured sparse estimation, quadratic knapsack Lagrangian reoptimization and low-rank binary optimization; the hierarchy relaxation is not new in convexification form.

## Stable constrained approximation: additional nearest sources
[Targeted review](../research/notes/2026-12-03-stable-representation.md) covers Fortin operators, inf-sup stability, supremizer enrichment, conservative model reduction, deflation, variable projection, tree projection, E/c-optimal experimental design, Riesz representers and constrained omnipredictors. These directly threaten novelty of generic stable repairs. Read actual theorem assumptions before pursuing new claims; not a completed full-text audit.

## Learnable moment geometry (2026-12-04)
[Review](../research/notes/2026-12-04-learnable-geometry.md): RieszNet/ForestRiesz, constrained learning reductions and near-PACC, omnipredictors, constrained tree postprocessing (Fitzsimons et al. 2019), outcome-calibrated regression, multivariate regression trees and Mahalanobis criteria, reduced-rank regression, statistical inverse problems, conditional covariance estimation and weak identification. These are direct novelty threats. No claim of a complete full-text audit.

## Task-family / certification literature
[New review](../research/notes/2026-12-04-task-family-certification.md): multitask transfer, random output projection boosting, constrained omniprediction, constrained widths, collision testing, quadratic-functionals and distribution-free regression inference. Closest work rules out generic novelty of sharing or U-statistics; targeted search, not full audit.

## Computational certification literature
[Review and experiments](../research/notes/2026-12-04-computational-certification.md): size-optimal DP pruning, cost-complexity pruning, modern optimal tree solvers, stochastic-programming optimality-gap bounds, empirical likelihood, betting confidence sets. Classical ingredients; direct theorem/code audit required before novelty. No claim to outperform arbitrary optimal tree solvers; fixed pruning family is different.

## Reusable audit and incremental computation
[Targeted review](../research/notes/2026-12-04-reusable-certificates.md): reusable holdouts, Learn then Test, paired optimality gaps, empirical Bernstein, dynamic tree contraction and incremental DP, exact pruning/knapsack, decision diagram caching. Strong novelty threats to generic reuse; audit actual algorithms and theorem scope before claiming differentiation.

## Overlapping representation / transported certificate literature
[Targeted review](../research/notes/2026-12-05-overlapping-certification.md): Frank-Wolfe/LPBoost/column generation; stochastic-programming optimality gaps and empirical likelihood; offline-online certified reduced bases 2010/2013/2025; shallow-tree pricing and ensemble verification/compression; functional ANOVA/GA2M. These are direct novelty threats to generic dual witness reuse, pricing, and low-order spans. Verify exact theorem/algorithm scope before any original claim.

## 2026-12-12 — Geometry-adaptive optimal-value inference

The [new validated-submeasure theorem](../research/theory/VALIDATED_SUBMEASURE_GEOMETRY.md) uses classical self-adjoint matrix Bernstein (Tropp, [User-friendly tail bounds](https://doi.org/10.1007/s10208-011-9099-z)), inverse PSD order, and quadratic U-statistics. Closest statistical precedents: [Kong–Valiant learnability estimation](https://arxiv.org/abs/1805.01626), [Cai–Guo semi-supervised explained variance](https://doi.org/10.1111/rssb.12357), [Duchi–Glynn–Namkoong robust optimization statistics](https://arxiv.org/abs/1610.03425), [Lam empirical likelihood for SAA](https://arxiv.org/abs/1604.02573), and [Goldenshluger–Juditsky–Nemirovski convex testing](https://arxiv.org/abs/1311.6765). Weighted projection/circuit imbalance, regularized covariance concentration, leverage sampling, trimming/robust covariance and distributionally robust optimization are mandatory novelty threats. Do not claim the concentration, clipping or diagonal debiasing as novel. Targeted searches/abstract review support directions, but theorem-to-theorem comparison of exact estimands, misspecification, unknown geometry, allowable-support/rank assumptions, and labeled plus unlabeled costs remains open. No established original result.

### Scalar geometry validation (2026-12-12)

The new fixed-frame scalar eigenvalue confidence bound uses classical Rayleigh quotient inequalities and bounded-mean Chernoff/KL inversion; see Tropp, An Introduction to Matrix Concentration Inequalities, and Waudby-Smith & Ramdas, Estimating means of bounded random variables by betting (JRSS B 2024). It is not a new concentration inequality. The relaxation hierarchy is also classical projection geometry; candidate value is the statistical/computational tradeoff in structured model audits. [Evidence](../research/notes/2026-12-12-geometry-validation-benchmark.md).

### Closest statistical benchmark refinement (2026-12-12)

[Detailed comparison matrix](../research/notes/2026-12-12-literature-consistency.md). Add Livne, Azriel & Goldberg (2025), https://doi.org/10.1016/j.jspi.2024.106207: direct model-free best-linear signal estimation with known covariate distribution and zero-estimator variance reduction. Also nonasymptotic optimal-value inference https://doi.org/10.1080/10556788.2017.1350177, HodgeRank https://doi.org/10.1007/s10107-010-0419-x, Hsu–Kakade–Zhang https://doi.org/10.1214/ECP.v17-2079, Gine–Latala–Zinn https://arxiv.org/abs/math/0003228, empirical Bernstein U-statistics, effective support, discrete functional estimation, recent 2024–2026 semisupervised/stochastic-optimization work. Classical ingredients, targeted review only; external code replication still required.

### Large-alphabet inference and prediction-powered control variates — 2026-12-12

Direct precedents include Painsky (2025), Confidence Intervals for Parameters of Unobserved Events, doi:10.1080/01621459.2024.2314318; Marton & Painsky (2024), Good-bootstrap, doi:10.1080/10485252.2024.2313706; Sison & Glaz (1995), doi:10.1080/01621459.1995.10476521; Angelopoulos et al. (2023), Prediction-Powered Inference, doi:10.1126/science.adi6000; PPI++ arXiv:2311.01453; StratPPI arXiv:2406.04291; Livne et al. (2025), doi:10.1016/j.jspi.2024.106207. Candidate integration is size-biased lower envelope + conditional joint consistency + honest conditional quadratic control-variate inference, not new generic simultaneous confidence or PPI. Targeted search/selected passages, no full theorem-level novelty verdict. [Record](../research/notes/2026-12-12-support-free-pooled.md).

### Verified numerical implementation

Classical foundations: Higham, *Accuracy and Stability of Numerical Algorithms* (SIAM); Rump, [Verified Bounds for Least Squares Problems and Underdetermined Linear Systems](https://doi.org/10.1137/110840248); [FLINT exact integer linear algebra](https://flintlib.org/doc/fmpz_mat/linear-algebra.html). The project combines classical Gershgorin, integer/modular rank, lattice preprocessing and rational concentration checks with one-sided statistical operator relaxation. No originality claim for the numerical algebra or probability inequalities. [Evidence](../research/notes/2026-12-12-numerical-deployment.md).

### Frozen-frame geometry and finite-pool inference (2026-12-12)

Classical optimal design (Kiefer–Wolfowitz equivalence; Acta Numerica 2024 Optimal experimental design: Formulations and computations) is relevant to global leverage but here population distribution fixed. Fixed-direction Bernstein/empirical Bernstein (Maurer & Pontil 2009, arXiv:0907.3740), scalar Rayleigh extremum inference and integer Sylvester checks are classical tools. Hoeffding (1963), Theorem 4, convex comparison and Bardenet & Maillard (2015), doi:10.3150/14-BEJ605, justify scalar MGF transfer to uniform finite-pool sampling without replacement. No generic new concentration claim; compare independent theorem conditions and finite-sample costs. [Record](../research/notes/2026-12-12-frozen-frame-directional.md).

### Paired action and finite-pool scalar inference

Mak, Morton & Wood (1999), DOI 10.1016/S0167-6377(98)00054-6, common-random-number SAA optimality gap; Bayraksan & Morton, Assessing Solution Quality in Stochastic Programs; Maurer & Pontil (2009), arXiv:0907.3740, empirical Bernstein. The new feasible-anchor shift is classical projection/optimization algebra. Candidate contribution is structured unrestricted remainder certification and verified finite-pool action integration. Finite-pool variance-sensitive scalar method uses Hoeffding convex comparison and Bernstein, not a new general concentration theorem. [Comparison and limitations](../research/notes/2026-12-12-paired-refit-action.md).

### Project synthesis: additional closest-work scope

Direct-sum rare-circuit obstruction uses classical moment matching/collision-mixture testing, not a new generic lower-bound technique. Full-known-covariate finite-pool difference estimation has direct precedents in model-assisted survey sampling (GREG/difference estimators), prediction-powered inference and paired optimality-gap inference. Compare their targets, design assumptions and confidence guarantees before claiming novelty; proposed integration is joint quadratic restricted value and paired action remainder with known geometry. [Proof and scope](../research/notes/2026-12-12-project-wide-audit.md).

### Higher-order functional estimation and survey sampling

Wu & Yang arXiv:1407.0381, Jiao et al. PMC5786426 and Valiant & Valiant discrete unseen estimation give direct moment-matching / polynomial functional precedents. Bethel (1989) stratified minimum variance, Wright (2020) DOI 10.1016/j.spl.2020.108829 exact bounded allocation, arXiv:2602.12992 model-assisted surrogate stratification: direct sampling-design precedents. Targeted source/abstract review, not exhaustive theorem-level differentiation; candidate contributions are amplified circuit and joint unrestricted action applications. [Record](../research/notes/2026-12-12-higher-order-stratified.md).

### Paper 01 novelty boundary

Ben-Tal & Teboulle (1990), [A geometric property of the least squares solution of linear equations](https://www.sciencedirect.com/science/article/pii/002437959090395S), is explicit weighted basis-average precedent. Kania et al., [Testing Imprecise Hypotheses v2](https://arxiv.org/html/2510.20717v2), Sec. 3.2.3 and Appendix D.2.2 (formulations 40–41 and D.280–282), give constrained moment matching and its polynomial dual with Canonne et al. 2022 precedent. Generic C170–172 methods not novel; tree-circuit-specific rate and boundary treatment require further comparison. Indexed abstract for former and selected primary sections for latter inspected. [Baseline audit](../research/BASELINE_AUDIT_2026_12_12.md).
