# R01: closest prior art and decision — 2026-12-03

Status: partial audit, G0 not closed. Sources identified in previous reviews; algorithm-level and code-level audit still required. A keyword search is not evidence of absence.

| Comparator | Established mechanism | Remaining differentiation test |
|---|---|---|
| [Boost-S](https://pmc.ncbi.nlm.nih.gov/articles/PMC9615557/) | Full non-diagonal curvature and joint leaf reoptimization for candidate splits | Compare actual candidate computation, sparse/low-rank updates, cache invalidation, total work. Algorithm 1 is direct overlap. |
| [RF-GLS](https://arxiv.org/abs/2007.15421), [RandomForestsGLS](https://cran.r-project.org/web/packages/RandomForestsGLS/index.html) | GLS splits, dependence and efficient sparse representations | Examine incremental GLS scoring code and complexity, not merely dense baseline. |
| [Rabinowicz & Rosset](https://www.jmlr.org/papers/v23/21-0885.html) | Correlation-aware tree/forest/boosting criteria and prediction | Identify exact objective vs statistical prediction criterion; assess structured implementation. |
| [GPBoost](https://arxiv.org/abs/2004.02653) | Structured covariance and mixed-effects boosting | Separate estimating covariance from fixed quadratic candidate optimization. |
| [Regularized Greedy Forest](https://arxiv.org/abs/1109.0887) | Corrective optimization and structural refinement | Generic joint reoptimization is not new. |
| [Grubb & Bagnell](https://arxiv.org/abs/1105.2054), [Locatello et al.](https://proceedings.mlr.press/v54/locatello17a.html) | General convex boosting and atomic greedy optimization | Do not claim general functional optimization framework. |
| [Restricted Newton](https://arxiv.org/abs/2605.00581), [Affine-invariant Cubic Newton](https://arxiv.org/abs/2610.33516) | Recent preprints on weak-learner geometry, regularization and convergence | Extract precise oracle-quality assumptions; generic Newton damping has high overlap. |
| [Gap Safe](https://jmlr.csail.mit.edu/beta/papers/v18/16-577.html), [GOSDT](https://proceedings.mlr.press/v119/lin20g.html) | Screening and tree search bounds | Compare certificate scope and cost, including exact one-step vs global tree. |
| [Ram–Gray](https://arxiv.org/abs/1202.6101), Minoux, orthogonal least squares | Geometric search, lazy greedy, incremental basis selection | Check equivalent dynamic ratio query, stale gains without diminishing returns. |
| [Binev–DeVore](https://doi.org/10.1007/s00211-003-0493-6), [Owhadi](https://doi.org/10.1137/15M1013894) | Near-best adaptive trees and operator-adapted bases | Transfer requires explicit hierarchy, locality and work assumptions. |

Rejected broad novelty: globally coupled splitting, structured covariance, generic corrective boosting, generic geometry-aware Newton, generic multilevel or conjugate-gradient boosting. Unresolved: global rescoring cost of unchanged leaves in a fixed structured quadratic objective, safe dynamic candidate bounds, real speed relative to optimized exhaustive scoring. Next: read algorithms/code and compare exact operations; then implement same-candidate vectorized reference and dynamic search. No claim that prior work lacks these techniques until audit complete.
