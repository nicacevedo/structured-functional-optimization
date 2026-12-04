# Structured Functional Optimization for Machine Learning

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
