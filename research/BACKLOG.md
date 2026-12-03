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
