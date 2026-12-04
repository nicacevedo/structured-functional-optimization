# Decision log

2026-12-02 — Initial scope: boosting as a testbed for functional optimization, not fairness-specific or generic Newton damping. Rationale: closest literature covers broad coupled splitting and corrective boosting; focus on structure-aware computational certificates and measurable oracle quality. P1 is active; P2/P4 conditional; P3 cheap parallel exploration. Revisit at G0. Public-safe documentation only; visibility, license, authorship, compute budget and venues remain owner decisions. No experiments or final novelty assessments completed in this initialization.

## 2026-12-03 — Broaden foundations, narrow first implementation

Proceed with R01/R02 and P1 feasibility; G0 remains open. Reject general novelty of coupled splitting, covariance structure, corrective boosting, adaptive Newton damping, generic multilevel and physics-inspired optimization. Expand P2 into principal long-term theoretical focus: near-best adaptive representations, operator-adapted geometry, interaction-aware refinement and correction. Keep P3 parallel, P4 conditional. Rationale: cross-disciplinary evidence and exact state/bound derivations, with important prior-art overlap and no timing results. Prioritize current-state/stale bounds and optimized exhaustive baseline, not production library fork.

New prospective priorities: P1 8.5/10, near-best P2 8.5/10, operator-adapted/interaction-aware 8/10, P3 geometry/statistical paths 8/10, P4 7.5/10. Subjective values only. See [review](../docs/literature/CROSS_DISCIPLINARY_REVIEW.md), [theory](theory/STRUCTURED_SPLIT_SEARCH.md) and [verification](notes/2026-12-03-verification.md).

Owner explicitly authorized public release of the research progress. This decision covers the consolidated notes and synthetic verification; raw drafts/data, unrelated personal material, credentials and future unapproved disclosure remain excluded. Repository settings and licensing unchanged. Documentation was appended to existing files, with separate dated notes rather than replacing history. Previous conversation's derivations remain unreviewed; literature list is a queue, not exhaustive full reading.

## 2026-12-03 — Negative screening pilot; refine toward budgeted representations

Proceed with focused P1/P2 intersection. 78 matched tree runs: high screening rate, limited total improvement; park standalone simple screening (5.5/10) and retain exact structured mathematics (7/10 enabling). Fixed hierarchy dual pilot (240 cases) recovers exact optimum in 230, tight upper bound in 180 against enumeration to numerical tolerance, with explicit adverse cases and cardinality hardness boundary. Prioritize budgeted representation certificates (8/10 prospective) as the next discriminating investigation; near-best long-term 8.5/10. Scope fixed hierarchy before general data-adaptive trees; compare exact DP/convexification/B&B, strong greedy/lookahead; assess cost to certificate, not just gain ratio. No speed or generalization claim for this branch. Need full prior-art audit and human review before promotion. No visibility/license change, no private data. [Record](notes/2026-12-03-reassessment.md).

### Additional novelty correction

The [perspective equivalence](theory/PERSPECTIVE_EQUIVALENCE.md) substantially narrows the new hierarchy direction: the dual bound is an established type of relaxation, evaluated by a structured oracle. Reassess prospective value to 7.5–8/10, conditional on a meaningful improvement beyond perspective and rank-one convexification. Do not invest in a generic branch-and-bound implementation before the stronger comparator audit. Exact target alignment is tractable by additive DP; test departures rather than treating coupling strength as sufficient. The broader adaptive representation goal remains unchanged.
