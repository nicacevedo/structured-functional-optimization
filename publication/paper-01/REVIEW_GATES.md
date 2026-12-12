# Paper 01 — scope and review gates

Research baseline: c50687a480b68da13f7c2304091884debffb90d3. Working title: Statistical certifiability of frozen boosted-tree representations: interpolation amplification and population optimality gaps. Draft started locally, not publicly released. No submission, independent proof review, or G1/G2 pass.

## Core claim-to-proof map

| Paper result | Repository source | Required review |
|---|---|---|
| Population value, projection and risk decomposition | research/theory/POPULATION_GAP_GEOMETRY.md | Check normalization, population quotient, frozen incumbent and residual contract |
| Weighted interpolation and circuit parameter | research/theory/INTERPOLATION_AMPLIFICATION.md sections 1,3 | Classical basis-average attribution; deficient support extension; minimum circuit coefficient and rank |
| Three-partition passive obstruction | same sections 2–3 | Verify exact-null vs tolerant witnesses, strict alternative, positive masses on circuit support, count all observations, fixed errors |
| Localized Hellinger separation | same section 4 | Verify soft law, square-root convention, Cauchy–Schwarz and uniform a range; do not equate pairwise separation with composite minimax |
| Constructive upper certificate | same section 5; AMPLIFICATION_CERTIFICATE_INVERSION.md | Validated feasible reference, confidence/power, singular G and SDP; no numerical solver performance claim |
| Known exact Gram contrast | research/notes/2026-12-12-consolidated-certification-frontier.md D1 | U-stat variance, oracle distinction, worst-case rather than pointwise rank lower |

Optional supplements only after independent review: C168–174 restricted moment geometry and phase boundaries; C175–178 overlap. C180/C183 known-partition instance results, action/active acquisition and adaptive optimization are separate work. No need to close general minimax or logistic-loss extensions before Paper 01.

## Evidence gate
Local independent-code-path check reconstructed 15 exact incidence matrices (j=2–16) and verified 120 weighted defect identities. All passed. This is internal algebra verification, not independent human review. See main baseline audit for replay results and missing raw archives. Before submission: self-contained clean-checkout exact witness suite, independently checked proofs, primary source comparison, generated figures/tables with provenance, data/license review; retain failure logs and negative controls. If optional supplement artifacts cannot be restored or novelty differentiated, omit supplement rather than weaken core.

## Novelty gate
Ben-Tal & Teboulle 1990 and Stewart 1989 weighted least-squares geometry; Ekbatani et al circuit imbalance; Kong & Valiant 2018 value estimation; distribution-free regression; Wu & Yang polynomial methods; Canonne, Jain, Kamath & Li 2022 (https://proceedings.mlr.press/v178/canonne22a.html) and Kania et al v2 constrained moment dual. No generic novelty claim. Review theorem-level equivalence and prior tree-related statistical lower bounds. No claim of improved training, empirical prevalence, or publication readiness.

## Branch policy
Private manuscript, author information and release decisions remain off public repository until specifically authorized. Track public scope and validation here; new general work on scoped research branches. Main is consolidated research record, not a peer-reviewed release.
