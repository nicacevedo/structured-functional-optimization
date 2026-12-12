# Claim and evidence audit, 2026-12-12

Audited baseline f4f7a8dc9192bc80ff57215fcc40b8bd4b8ac826. Scope: registry of all 155 existing claims, inventory of 16 theory notes and 18 research notes, selected core algebra/statistical/numerical code, eight recovered archives, and targeted reruns. This is an internal review by the same research assistant, not independent human verification. Not every historical proof or script has been re-executed. The bulk Markdown-link scan hit a connector call limit and was not completed; do not assert all links work. Older C01–62 pilots not completely archived in these eight ZIPs and not comprehensively rerun. No historical source or raw evidence overwritten.

## Claim-family review and gaps

| IDs | Internal review | Evidence/decision |
|---|---|---|
| C01–08 | Scope/registry and original optimization motivation | C01/02 prior work; hypotheses C03–08 remain conditional/open |
| C09–18 | Selected Schur complement, rank-one cache, spectral order, objective invariance and non-submodular example checked algebraically against notes | C11/18 negative boundaries retain; C12/14–16 no general speed or convergence claim; old diagnostic objective scaling still unresolved |
| C19–27 | Architecture review, not complete proof rerun | 0.996–1.090x earlier strong runtime pilot; perspective relaxation classical, loose C22, NP-hard reduction and augmentation C23/24 unreviewed |
| C28–33 | Coarse repair identity, inf-sup and complexity distinction checked in notes | Projection/refit stronger baseline; diffuse q=1 counterexample; resource augmentation not same-budget. 300 adaptive repair cases exploratory, not independent validation |
| C34–39 | Moment geometry scope review | Conditional expectation representer; empirical ambient projection != population regression; weak-signal barrier; simple tilted response baseline |
| C40–43 | Task-family rank-one/collision and matrix U-stat concepts reviewed | No measured general acceleration; known law/square integrability and independent draws essential |
| C44–50 | Scope review | Bounded comparator not unrestricted; cache evidence for declared hierarchy only; earlier local optimality vs global distinction retained |
| C51–56 | Scope review | 19180 decision agreement records previously reported, not rerun now; sparse/deep negative evidence retained |
| C57–62 | Scope review | 1424 tolerance-matched queries, median 1.23x not general end-to-end training speed; exact witness assumptions retained |
| C63–70 | Core projection/rare cycle and conditional variance, reran rare_cycle_verification.py | 500 graph insertion +500 conditional moment checks; no violations within float tolerance; original rare-circuit lower bound valid candidate, independent proof review pending |
| C71–80 | Read amplification proof and reran exact circuit/basis script | 8 symbolic constructions rank<=72, 300 basis/modulus checks; sharp pairwise separation is NOT full minimax, direct sum strengthens this. C78 empirical A diagnostic lower only; bounded-to-unrestricted conversion needs validated all-domain cap |
| C81–87 | Read conic inversion/pointwise notes | Conic solver untested; 54000 historical pointwise audits not rerun; retain severe positive-gap failures |
| C88–99 | Read submeasure/split-weight scope; inspect weighted geometry code | Clipping requires exact span and validated curvature; float prototype not rigorous; split weight lower loss not total-width domination; earlier pilots not fully rerun |
| C100–106 | Raw record/manifest reconciliation | 245500 recorded main/alloc/stress/portfolio rows; 14800 empirical negative-control entries incl replays, 2166 fail; one scored oracle failure. Not all records independent. Scalar spectral proof fixed frame only. No universal pilot/data gain |
| C107–113 | Read pooled consistency and exponential arguments; archive reconciliation | 49280 scored rows, no failures at reported truth/tolerance; SAA comparison partial, not entire literature; engineered cancellation not prevalence |
| C114–121 | Read occupancy/control-variate assumptions and archives | 16740 scored records cover; unsafe observed-support shortcut remains analytic counterexample. Counts-only vs within-cell auxiliary selection distinct; exact aggregate variance event still independently unreviewed |
| C122–131 | Inspect verified_pooled.py and manifest/summary replay | 20452 individual bounds of which 20272 scored, 7200 separate action bundles; no scored failures. Earlier timing placeholder corrected in 826d2c...; public holdouts unknown truth. Verified core not full data pipeline |
| C132–136 | Inspect factorized/leverage code context, raw record reconciliation | 20520 scored records no violations, factorized archive complete internally; repository only partial original upload; exact arithmetic speed shape-dependent. Leverage needs complete fixed frame and global bound; rare/singular fallback |
| C137–143 | Inspect frozen_frame.py, archive reconciliation | 5400 scored learned-model rows, 360 unscored public method rows; 72000 oracle simulations only summarized in archive, not raw re-scored. Public iid/person independence unverified. Spectral check relies on normalized bounded PSD observations |
| C144–148 | Inspect shared.py, SRS formulas and archives | 2448 learned-model rows and 8000 paired quadratic/mean Q bundles, no violations; quadratic branch did not win low rank. P>=4 for formula, uniform distinct rows required. Census deterministic fallback |
| C149–155 | Inspect exact_action.py, paired/SAA scripts and archive | 23388 scored rows/bundles incl 528 replays, 90 unscored rows incl 60 replays. Exact anchor membership; quantize coefficients not pointwise clip. Actual public one favorable individually nominal upper not familywise or joint decision. Previously unfavorable synthetic margins very small; new reversed candidates clear negative controls |

No historical claim upgraded to independent theorem verification. Scope of C155 remains not established even after full-covariate row-pool positive evidence. Mathematical and empirical checks cannot establish originality. Explicitly distinguish a deterministic counterexample from a finite negative pilot (which cannot refute a population-average benefit universally). This review does not replace the strongest external baseline implementations.

## Archive reconciliation

Eight ZIPs, all 239 manifest-listed internal hashes match; ZIP CRCs pass. `audit_archives.py` selects primary scored records and excludes duplicated shards/derived summaries, except declared replay bundles which remain separate records. Counts below are heterogeneous rows, not independent observations, method evaluations in all cases, or comparable coverage probabilities. Tolerance 1e-9 for comparing stored float scores; zero discrepancies in recomputed flags for handled schemas. One non-control failure is the original known-geometry oracle in geometry circuit raw records. Some files store multiple bound components per row, e.g. finite-pool Q or paired action intervals; score all applicable components for those schemas. Frozen-frame oracle dimension simulations only summaries and excluded from raw count. Older experiments outside archives not included. 399438 selected rows, 398748 scored, 14800 empirical negative-control rows (2166 violations), 1 non-control violation, 690 unscored rows incl replays. Do not pool into a binomial coverage estimate. Coverage near 100% is conservatism and repeated fixed-population sampling, not independent deployment evidence.

| Archive | Selected rows | Scored | Non-control failures |
|---|---:|---:|---:|
| geometry_validation | 245500 | 245500 | 1 |
| consistency_literature | 49280 | 49280 | 0 |
| support_free_pooled | 16740 | 16740 | 0 |
| numerical_deployment (corrected) | 27682 | 27472 | 0 |
| factorized_leverage | 20550 | 20520 | 0 |
| frozen_frame_directional | 5760 | 5400 | 0 |
| shared_finite_audit | 10448 | 10448 | 0 |
| paired_refit_action | 23478 | 23388 | 0 |

Numerical deployment rows include 7200 joint action records and 30 public portfolio rows in addition to 20452 individual bounds. The archive matching correction retains the earlier timing-field fix. Counts and flags check reported truth, not independent recomputation of all 398748 population optima. Scope/metric caveats are central to the audit, not an afterthought. Reproducibility manifest and audit outputs in experiments/project_audit_2026_12_12/.

## Literature reassessment and gates

Primary abstracts/metadata and selected notes reviewed again: Kong & Valiant 2018 https://arxiv.org/abs/1805.01626 (value-before-learning and covariance assumptions); Livne/Azriel/Goldberg 2025 https://arxiv.org/abs/2205.05341 (model-free known-covariate signal and zero-estimators); Mak/Morton/Wood 1999 https://doi.org/10.1016/S0167-6377(98)00054-6 (SAA and common random numbers); circuit imbalance https://arxiv.org/abs/2108.03616; finite-population decomposition https://doi.org/10.1214/aos/1009210694, finite-pop U-stat concentration https://www.sciencedirect.com/science/article/pii/S0167715222000992. Additional current design-based benchmark: model-assisted survey sampling/GREG (https://pmc.ncbi.nlm.nih.gov/articles/PMC7313320/), explicit PPI difference estimator relationship https://arxiv.org/abs/2603.19160 and https://doi.org/10.1177/0282423X261451320. New known-pool difference estimator uses classical model-assisted principles; direct joint nonlinear action bound is the specific candidate, originality unestablished. No generic debiasing, projection, coupling, stratification or concentration novelty claim.

Major remaining gaps: independent proof review of rare-circuit/direct-sum minimax and finite-sample certificate calculus; exact matching theorem scope vs closest work; missing CHIVE, EigenPrism, Kong-Valiant and model-free zero-estimator numerical replications; actual large independent deployment audits and acquisition costs; high-rank/singular structured remainder; repeat audit selection, statistical error under adaptive model updates; end-to-end numerical/data/solver verification; code/doc linkage complete audit. No G1 pass. Prioritize focused new evidence rather than more favorable toy model variants.
