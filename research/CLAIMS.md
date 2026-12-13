# Claim registry

| ID | Statement | Status | Required evidence |
|---|---|---|---|
| C01 | Boosting has a functional greedy optimization interpretation. | Established prior work | Mason; Friedman; Grubb & Bagnell |
| C02 | Coupled tree splitting and joint leaf optimization exist. | Established prior work | Boost-S; correlated-tree literature |
| C03 | Structured curvature may permit substantially cheaper exact candidate gains. | Hypothesis; classical algebra ingredients | Full prior-art audit, proof, end-to-end cost comparison |
| C04 | Dual candidate bounds can eliminate enough splits to reduce total work. | Hypothesis | Valid bounds, tightness analysis, exhaustive verification and runtime |
| C05 | Adaptive subspace selection improves time/complexity tradeoffs. | Hypothesis | Compare variable blocks and RGF; theorem or robust results |
| C06 | Certain objective modifications preserve optimal representation rankings. | Open general characterization | Conditions, necessity/counterexamples, prior-art audit |
| C07 | Auxiliary search objectives can improve approximate oracle output for a fixed primary objective. | Hypothesis | Exact-oracle impossibility baseline, fair compute comparison |
| C08 | Learned effort allocation improves net optimization cost with safe fallback. | Hypothesis | Comparator, regret or robustness analysis, held-out task evaluation |

No new theorem or benchmark is claimed as established here. Add evidence paths and review dates when status changes.

## 2026-12-03 additions

| ID | Statement | Status | Evidence / next step |
|---|---|---|---|
| C09 | Fixed D+UU^T model admits low-dimensional exact gain and rank-one state update for unchanged leaves | Derived; synthetic checked | [Proof notes](theory/STRUCTURED_SPLIT_SEARCH.md), [rerun](notes/2026-12-03-verification.md); prior-art audit and regularization |
| C10 | Group-ball and stale-gain inequalities bound current gains in exact arithmetic | Derived; synthetic checked | Same notes; numerical margins and tightness not established |
| C11 | Old gain remains an upper bound for arbitrary coupled quadratic greedy refinement | Refuted | Two-coordinate counterexample in structured notes |
| C12 | Dynamic screening reduces total work vs optimized exhaustive search | Hypothesis | Benchmark end-to-end; no runtime evidence |
| C13 | Outcome-aligned Direct quadratic penalty preserves fully optimized subspace ordering under unrestricted coefficients and intercept | Derived special case | [Objective notes](theory/OBJECTIVE_AND_REPRESENTATION.md); broader characterization and review |
| C14 | Adaptive tree representations can achieve near-best error at comparable work/budget under useful restrictions | Open | Binev–DeVore, AFEM, greedy-tree limitations; specify hierarchy and assumptions |
| C15 | Operator-adapted basis can preserve useful tree locality with improved numerical geometry | Hypothesis | Owhadi, hierarchical bases, corrective forests; quantify trade-off |
| C16 | Prior penalized learning curves demonstrate acceleration on the same objective | Open / not established | Older diagnostic scaling, initialization, step amplification and changed estimand confounds; recover traces |
| C17 | Spectral approximation transfers to multiplicative common-point subspace-gain quality | Derived classical consequence | Structured notes; not an incremental split-value difference guarantee |
| C18 | Exact local split choice guarantees good budgeted tree structure | Refuted in general | XOR zero first-split gain; literature on greedy discovery limitations |

No new verified research-level contribution claimed. C09/C10 checks are synthetic, not proof or runtime superiority. C13 previous numerical checks not rerun in this update.

## Reassessment additions — 2026-12-03

| ID | Statement | Status | Evidence |
|---|---|---|---|
| C19 | Regularized candidate exact gain = current-dual upper bound minus nonnegative quadratic correction | Derived; selected gains checked | [proof](theory/REGULARIZED_SPLIT_DUAL.md), 54 pairs |
| C20 | Cheap dual screen yields large end-to-end improvement over vectorized exact gains | Negative pilot evidence, not universal refutation | 78 pairs; stronger pilot 0.996–1.090x total |
| C21 | Fixed-hierarchy rank-one budget problem admits global gain upper bound via separable DP at each dual query | Derived; small synthetic check | [theory](theory/BUDGETED_HIERARCHY_DUAL.md), 240 instances |
| C22 | Dual bound universally relatively tight or exact | Refuted | two-choice rank-one example; ratio 1+c² |
| C23 | Exact budgeted refinement NP-hard even with rank-one PSD coupling on fixed skeleton | Derived reduction; prior-art overlap likely | cardinality subset-sum; independent review needed |
| C24 | At most q+1 active k-budget models can be combined to match or beat best single k-budget model under stated quadratic assumptions | Derived classical convexification consequence; novelty unassessed | Caratheodory/Danskin proof; resource augmentation not same budget |
| C25 | Certified budgeted representation selection scales and yields meaningful improvements beyond strong existing methods | Open | larger tests, branch-and-bound, competitor audit; no timing in pilot C |

C12 remains open specifically for untested dynamic group/stale bounds, but cheap one-pass screening deprioritized. See [reassessment](notes/2026-12-03-reassessment.md). No established original publication-level contribution.

## Additional audit

C26 — The hierarchy dual bound is exactly the diagonal perspective relaxation over the convex hull of feasible supports. **Derived classical equivalence**, not novelty; see [proof](theory/PERSPECTIVE_EQUIVALENCE.md). C27 — Exact target-aligned rank-one case preserves additive DP ranking; a spectral perturbation condition supplies a gain ratio in the near-aligned case. **Derived special case**, no empirical validation in this increment. The universal-tightness refutation C22 stands.

## Stable approximation additions — 2026-12-03
|ID|Statement|Status/evidence|
|---|---|---|
|C28|Full-optimum target projection/refit is a stronger separable baseline than original gradient-only scoring|Tested on previous 240 synthetic problems; 189 exact recoveries; no runtime comparison|
|C29|For quadratic base and convex aggregate, same-moment excess equals half squared distance to full optimum; stable coarse right inverse gives beta^-2 bicriteria bound|Derived classical projection/Fortin consequence; independent proof review pending|
|C30|Low rank implies inexpensive stable coarse representation|Refuted: diffuse rank-one coordinate beta²=m/n, uniform bound may require near full budget|
|C31|Fixed trace-based coarse augmentation improves general same-budget soft selection|Negative pilot: strict wins 20/360 vs full-optimum target/refit; not universal refutation|
|C32|Adaptive repair can restore feasibility and improve fixed-hierarchy hard moment selection at same total budget|Exploratory tested, 300/300 feasible, 254/300 optimal, 97/300 1% numerical certificate; same instances used for refinement, no general guarantee|
|C33|Statistically learnable cheap stable correction spaces give differentiated near-best adaptive learning algorithms|Open; direct constrained DP, Fortin, design and statistical prior art required|
See [theory](theory/STABLE_MOMENT_APPROXIMATION.md) and [pilot record](notes/2026-12-03-stable-representation.md). No new proof independently reviewed, no confirmatory benchmark or novelty established.

## Learnable geometry additions — 2026-12-04
|ID|Statement|Status/evidence|
|---|---|---|
|C34|Optimize unrestricted observations then condition on X always solves population aggregate-constrained regression|Refuted; analytic conditional-variance discrepancy; 3600 synthetic trials|
|C35|G_C<=G<=J decomposes correction difficulty into information and representation; normalized worst-case ratios are inverse minimum eigenvalues|Derived classical projection/design consequence; independent review pending|
|C36|A simple known moment representer ensures low statistical sample cost|Refuted by Gaussian two-point submodel; derived lower bound, not general minimax result|
|C37|Independent response-matrix bounds give uniform feasibility error control for frozen base and basis|Derived with explicit bounded iid assumptions; no Gaussian pilot certification|
|C38|Estimated geometry normalization improves reusable small representation across tasks|Conditional hypothesis; 400 synthetic partition trials show weak signal instability and signal tradeoff; no downstream risk or compute comparison|
|C39|Separate estimation of every moment direction is necessary for one fixed task|Refuted in full-space fixed multiplier case: tilted response regression is established baseline|
[Theory](theory/LEARNABLE_MOMENT_GEOMETRY.md), [evidence](notes/2026-12-04-learnable-geometry.md). No publication-level originality asserted.

## Task-family and certification additions
C40 — Exact hard-moment task-family gain from rank-one refinement and task moments, assuming existing full row rank: derived classical algebra, 12400 numerical checks. C41 — Shared task-mean partition beats direct per-task fitting at comparable complexity: not established; negative distance comparison at five leaves, pooled direct strong with larger budget; 200 exploratory cases. C42 — Uniform relative capture certification can require Omega(sqrt(M)) observations even for known stable intercept and q=1: derived collision mixture example; classical technique, not independently reviewed. C43 — Known finite feature law admits unbiased quadratic-functional matrix estimator with variance O(1/n+K/n²): classical projection U-statistic, derived bound, not new. See [notes](theory/TASK_FAMILIES_AND_CERTIFIABILITY.md) and [evidence](notes/2026-12-04-task-family-certification.md).

## Computational certificate audit
C44 — Bounded fixed-incumbent comparator gap via shifted-response or exact log envelope: derived classical concentration, independent audit. C45 — Fixed tilt always vanishes for optimal nonconvex model: refuted tied stumps. C46 — Gaussian orthogonal structural vs coefficient gap and sparse noise-budget obstruction: prior derivations retained, not rerun. C47 — Tight polynomial envelope needs five additive leaf statistics: derived and numerically checked. C48 — Penalized tree bound supports exact-certificate pass/fail shortcut: derived classical pruning/duality, tested decision agreement; chain counterexample rules out uniform tightness. C49 — Substantial cached-hierarchy audit advantage: exploratory verified timing and widths on declared configurations only. C50 — Same advantage for raw learned CART or full boosting: not established; observed raw routing dominates. [Proof](theory/ORACLE_GAP_CERTIFICATES.md), [record](notes/2026-12-04-computational-certification.md). No independent proof review or original theorem established.

## Reusable certificates
C51 — One shared anchor + paired statistical comparisons yields simultaneous path bounds under allocated confidence: derived classical, 44 setups; width tradeoff. C52 — Audit-adaptive pruning prior improves certified size over frozen path: negative pilot, 48 cases no improvement. C53 — Young reference and saturated mean analytical upper bound same direct polynomial certificate deterministically: derived, 53 completed setups, mostly loose for strict/first-selection. C54 — Nested path updates and homogeneous-subtree root memoization for arbitrary frozen prunings reproduce same penalty-grid state: derived and checked, 24 strong benchmark setups plus initial pilot and 640 independent exhaustive cases. C55 — Cached nested threshold procedure with exact fallback preserves direct certificate decision: checked all 19180 candidate/tolerance decisions; dense batch speed advantage including raw CART routing. C56 — Universal speedup: refuted in deep-chain/sparse regimes; general overlapping ensembles and refits open. See [theory](theory/COMPOSITIONAL_CERTIFICATE_CACHE.md), [record](notes/2026-12-04-reusable-certificates.md). No independent proof review or established originality.

## Overlapping ensembles — 2026-12-05
C57 — A certified support witness and coordinate maxima bound changing statistical objectives across overlapping model structures: derived classical weak Fenchel duality, numerical checks. C58 — Strongly concave bounded log objective yields quadratic transport inflation bound and geometric path reference-count bound under stated assumptions: derived, independent review pending. C59 — Adaptive witness cache reduces exact pricing calls and total audit time in declared implicit depth-two family: exploratory verified 1424 tolerance-matched queries, 76.6% fewer prices, median 1.23x, 10/12 wins. C60 — Signed mixtures of linear sufficient-statistic oracle states retain exact pricing; squared-loss refit state additive: derived and checked; little extra runtime gain in initial pilots vs simple methods. C61 — Bounded low-order interaction subspace supplies support-annihilator projection witness: classical span geometry, conditional empirical evidence; broad span/large radius can be trivial. C62 — Universal or unrestricted GBT statistical certification/training speedup: not established. [Theory](theory/TRANSPORTED_ENSEMBLE_CERTIFICATES.md), [evidence](notes/2026-12-05-overlapping-certification.md).

## Population-gap geometry — 2026-12-11

| ID | Statement | Status |
|---|---|---|
| C63 | Fixed-design optimization optimism and known-geometry projection-kernel debiasing differ from population unknown-geometry inference | Established/classical algebra; see new formalization and earlier C43 |
| C64 | Two-tree additive span is a weighted incidence space; forest refinement exact; cycle rank is the dimension of the cycle-constraint space, not the magnitude of the projection defect | Derived classical graph projection identity |
| C65 | Tolerant unrestricted two-tree population-gap certification can require Omega(d^2) passive observations even with bounded deterministic residuals, known support and known conditional means | Derived two-point lower bound, checked closed form; novelty and proof review pending |
| C66 | Matching Theta(d^2) within the rare-cycle one-parameter family, not full class; exact-null variant gives Omega(d) lower bound | Derived, exact binomial power for tolerant variant |
| C67 | Edge insertion sensitivity and global/localized TV stability in two-tree spaces | Derived classical rank-one update and cut argument; insertion numerically checked |
| C68 | Conditional quadratic estimator under validated lower-reference weights is unbiased for reference gap and has localized rank-dependent variance under misspecification | Derived; 500 exact conditional moment checks; independent proof review pending |
| C69 | Lower-envelope certificate useful across realistic overlaps | Not established; 12,000 null pilot datasets show severe mass-penalty conservatism |
| C70 | Known-geometry sublinear label guarantees transfer to sublinear total-sample resolution uniformly under arbitrary unknown overlap weights | Refuted by C65 under unrestricted corrections; not a refutation of bounded-comparator or active-sampling methods |

[Theory and limits](theory/POPULATION_GAP_GEOMETRY.md); [verification](../experiments/rare_cycle_verification.py); [pilot data](../experiments/conditional_cycle_pilot.csv). No independent human review, complete novelty audit, or real-model evidence. Do not upgrade to publication claim.

## Interpolation amplification — 2026-12-11 continuation

| ID | Statement | Status |
|---|---|---|
| C71 | Worst-case weighted fitted supnorm equals maximum basis interpolation row-sum A; bounded extension exists on deficient supports | Derived classical weighted-projection/volume-sampling result; 300 numerical checks, prior art explicit |
| C72 | General circuit lower bound Omega(A+a A^2) for normalized 0<=a<=1/4,b=1/2, fixed confidence and arbitrary passive distribution class permitting circuit support | Derived; no independent proof or novelty review |
| C73 | Three categorical partition spaces admit rank d=3k circuit A=5*2^(k-1)-3, exponential passive total-sample obstruction | Derived, exact symbolic checks through d=72; circuit combinatorics has substantial prior art |
| C74 | Localized Hellinger inequality q<=(sqrt(a)+2h)sqrt(q)+Ah(sqrt(a)+h); matching geometric separation Theta(1/(A+a A^2)) | Derived; pairwise separation, not full composite minimax characterization |
| C75 | Honest finite-sample upper O(s(A+a A^2)) via fractional counts and convex small-gap reference distribution | Derived; conservative existence result, numerical solver untested |
| C76 | Uniform residual-moment certificate reduces upper to O(d(A+a A^2) log(2+d(A+a A^2))) for fixed confidence | Derived via classical Bernstein and covering; exact/validated optimization assumed; no numerical coverage test |
| C77 | Worst-case three-tree unrestricted passive certification exponential 2^{Theta(d)} at fixed separated tolerances and confidence, known finite support | Derived combined lower/upper; not sharp exponent or typical behavior |
| C78 | Large worst-case amplification implies actual optimal corrective predictions are large in trained models | Not supported: 24 benign synthetic LightGBM prefixes with sampled basis A up to 158.58 but actual max correction/M <=.369 |
| C79 | New upper methods deliver practical width advantage on actual boosting models | Open; no certification benchmark this increment |

[Theory](theory/INTERPOLATION_AMPLIFICATION.md), [symbolic checks](../experiments/amplification_verification.py), [trained geometry diagnostic](../experiments/frozen_tree_geometry_pilot.py), [raw results](../experiments/frozen_tree_geometry_pilot.csv). No G1 pass or established original publication result.

C80 — A validated all-cell leverage bound and full support rank permit deterministic inversion of a bounded functional gap certificate into an unrestricted one; no inflation when U_R<=R^2/K. Derived elementary scaling result, proof review and practical geometry cost pending. See Section 9 of [amplification theory](theory/INTERPOLATION_AMPLIFICATION.md).

## Amplification-aware certificate inversion — 2026-12-11 continuation

| ID | Statement | Status |
|---|---|---|
| C81 | Minimum-gap reference in finite-support Hellinger region yields continuous honest upper certificate; block medians give logarithmic confidence overhead | Derived classical concentration and preceding localized modulus; conic implementation untested |
| C82 | Continuous rank-moment certificate via monotone SOCP inversion achieves O((A+aA^2)[d log(2+A+aA^2)+log(1/eta)]) at fixed separated thresholds | Derived; uses prior rank-test structure, exact or validated numerical upper solution required |
| C83 | Explicit pointwise Bernstein upper bound uses empirical projection energy and validated A, without population geometry inversion | Derived and tested on 54,000 synthetic datasets |
| C84 | At conditional-mean null E T<=d/n, and at comparator-optimal null E T<=(1+A)d/n via rank-robust leave-one-out identity | Derived, independent proof review pending; bounds not tight in general |
| C85 | Validated support leverage permits replacing global amplitude by sqrt(K Delta) in pointwise confidence inversion | Derived; geometry cost and experimental utility open |
| C86 | Global-A pointwise certificate routinely informative for small positive gaps | Negative pilot: none of three tested positive-gap configurations at n=65536 certified <=.25 |
| C87 | Amplification verification and frozen synthetic LightGBM geometry results reproducible | Rerun in current runtime: 8 exact circuits, 300 finite checks, 24 prefix records with zero numerical discrepancy |

[Theory and comparison](theory/AMPLIFICATION_CERTIFICATE_INVERSION.md). No independent proof/novelty audit, confirmatory study or G1 pass.

## Integrated validated-submeasure geometry — 2026-12-12

| ID | Statement | Evidence/status |
|---|---|---|
| C88 | For 0<=alpha<=1, unrestricted population gap <= weighted gap + discarded residual energy; exact relaxation defect identifies loss of cancellation | Derived; elementary risk decomposition, independently unreviewed |
| C89 | Pilot-frozen frequent-span reference and leverage clipping bound every weighted feature outer product; independent observable spectral sandwich validates retained population geometry without global A | Derived using classical matrix Bernstein; exact membership/numerics assumed |
| C90 | Independent quadratic residual audit plus lost-energy allowance gives honest unrestricted upper bound with variance localized by q, beta and tr(C^2) | Derived, exploratory implementation; no general sample optimality |
| C91 | Frequency-span reference eliminates full/soft-clip spectral fallback on tested correlated trained synthetic geometries | Exploratory pilot: 840 runs across 28 configurations, zero frequency spectral fallbacks; four trained synthetic populations, no scalability claim |
| C92 | Small removed mass guarantees small unrestricted relaxation loss | Refuted: triple8 misspecified null weighted gap ~.994/.986 despite removed mass ~.0063/.0141 in follow-up |
| C93 | Finite design-only selection spends label confidence once and can improve post-audit multiplicity cost | Derived conditional inference; 240-run exploratory follow-up positive on four trained populations, severe rare-circuit failure |
| C94 | Matrix task-family upper bound via weighted quadratic U-statistic, plus separately audited unweighted feasible lower bound | Derived extension only; not numerically tested |
| C95 | New geometry certificate is generally practically superior, total-sample optimal or publication-novel | Not established; validation budgets large, conservative coverage, limited data and comparator comparisons, independent review pending |

[Theory](theory/VALIDATED_SUBMEASURE_GEOMETRY.md), [integration and evidence](notes/2026-12-12-integrated-geometry.md), three new Python/CSV experiment pairs. Keep C65–C87 and earlier negative results unchanged. No G1 pass.

## Split-weight refinement — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C96 | Split curvature/moment weights yield unrestricted upper certificate with lost weight (1-b)^2/(1-alpha) and localized variance scaling kappa^2,kappa^4 | Derived by square completion and previous geometry/U-stat theorem; 1000 deterministic checks; independent review pending |
| C97 | Square-root moment weighting reduces pointwise loss allowance with same worst-case covariance bound | Derived; quadratic moment changes, no uniform total-width ordering |
| C98 | Residual-informed reference selection can mitigate residual-cancellation failure at matched total label budget | Exploratory: triple8 misspecified null useful in 30/30 vs 1/30 design-only, but cellwise/full fixed baselines narrower; no gain on adverse positive gap |
| C99 | Split weights or pilot-label selection uniformly improve practical performance | Not established; unfavorable variance and split costs, four synthetic trained-model dictionaries, 30 replicates/configuration |

[Theory and pilot](theory/SPLIT_WEIGHT_CERTIFICATES.md). Keep earlier negative results. No G1 pass.

## Broad geometry-validation benchmark — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C100 | Independent fixed-frame scalar Rayleigh extremum KL inversion yields a valid population spectral sandwich with no explicit dimension log term | Derived classical scalar concentration/variational argument; 420,000 validation draws, max failure .00205 at eta=.015; independent review pending |
| C101 | Scalar validation reduces matrix-sandwich fallbacks at moderate unlabeled budgets | Exploratory positive; 13,600 main audits, no universal width ordering |
| C102 | Validated geometry generally outperforms simple upper relaxations on trained models | Refuted as a universal claim by current low-noise pilot: residual-energy and direct refinement strong baselines |
| C103 | Large refinement relaxation defect makes faithful geometry potentially valuable in learned tree dictionaries | Conditional synthetic evidence: engineered cancellation on trained uniform/diabetes dictionaries, 1200 targeted stress audits; substantial unlabeled cost; not natural residual or external deployment evidence |
| C104 | More unlabeled pilot observations uniformly improve certificate | Refuted in tested allocation policy; 9200 audits, tradeoff between frame and validation, clipping cap and span |
| C105 | Joint-confidence portfolio combining energy, refinement and selected geometry is valid | Derived union-bound construction, 1500 evaluations (1200 reused stress +300 new); width cost material |
| C106 | Existing float64 rank decisions are invariant under equivalent rescaling | Refuted in 500 scaling stress cases; column equilibration repairs diagonal-scaling example, no generic numerical guarantee |

[Evidence, scripts, manifest](../experiments/geometry_validation_2026_12_12/README.md). All exploratory. No G1 pass.

## Literature and joint conditional consistency — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C107 | Model-free best-linear signal estimation and control-variate debiasing have direct prior art, especially Livne et al. 2025 | Verified targeted literature review; no generic originality claim |
| C108 | Pooled joint quadratic reference operator K=D_(a-q)+sqrt(D_q)P_q sqrt(D_q) yields honest original-gap upper bound charging a-q by conditional signal | Derived; conditional geometry selection and independent/iid audit assumptions; independently unreviewed |
| C109 | All-pairs conditional quadratic estimator admits localized exponential inference via balanced-split averaging, Gaussian integration and Chernoff | Derived classical machinery; 500 exact conditional configurations, no tested mgf violation; independent proof/closest theorem review required |
| C110 | Disjoint circuit relaxations can use local maximum amplification and conditional design inference without unlabeled covariates | Derived; positive block-structured cases, mixed/negative learned-dictionary pilot |
| C111 | Pooled exponential method improves tested faithful-geometry and refinement comparisons on some learned cancellation populations | Exploratory 3,780 matched audit datasets, not universal superiority; no real deployment |
| C112 | Bounded block SAA and conditionally debiased SAA are honest finite-sample baselines | Derived from classical optimism and bounded mean inference; fixed and six-size grid pilots, not replication of all external optimal-value methods |
| C113 | Conditional exponential refinement uniformly dominates Cantelli | Not established; no observed increases on tested draws, but no general uniform ordering; pooled selector changes with tail rule |

[Research record](notes/2026-12-12-literature-consistency.md), [scripts, summaries and manifest](../experiments/consistency_literature_2026_12_12/README.md). All exploratory. No G1 pass.

## Support-free pooled inference and conditional variance — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C114 | Size-biased binomial inversion gives simultaneous lower cell probabilities for arbitrary countable support, without support cardinality | Derived; 103519 threshold checks and 24000 occupancy simulations; closest large-alphabet literature audit pending |
| C115 | Ordinary CP at eta/M or eta/observed-support-size on observed cells is automatically a valid simultaneous lower envelope | Refuted: analytic repeated-cell counterexample gives .98924 failure at eta=.01; does not itself imply final gap undercoverage |
| C116 | Support-free pooled joint certificate needs only observed evaluation rows, unobserved cells handled by design transfer | Derived; 1080 new audits, comparable width to known-support CP in tested dictionaries; finite-sample intermediate geometry failures observed |
| C117 | Single one-sided KL design event supports affine localized transfer integrated into PSD joint operator | Derived; mixed width results, helps conditional null but hurts severe cancellation; count-only proxy not uniformly good |
| C118 | Overlapping exact dependency ridge operator lower-bounds population defect even with redundant columns | Derived, 500 algebra checks and 420 exploratory audits; full reference generally tighter, targeted allocation marginal benefit |
| C119 | Two-source within-cell control-variate quadratic estimator unbiased, conditional variance bounded by 4 beta J + 4 F^2 | Derived, 200 exact conditional configurations; pilot 1200 audits, no universal gain over exponential |
| C120 | Aggregate fixed-population-direction variance validation avoids per-cell confidence multiplicity | Derived using pair averaging and scalar concentration; replay of 1200 audits, modest conditional benefits, no universal dominance |
| C121 | Exact observed-row integer pivots remove redundancy without global support enumeration | Verified 90 artificially redundant dictionary trials; weighted projection remains float64, no rigorous numerical implementation or runtime scaling claim |

[Research record](notes/2026-12-12-support-free-pooled.md), [scripts, summaries and manifest](../experiments/support_free_pooled_2026_12_12/README.md). 2700 new audits, 16740 method records (replay not independent), all exploratory. No G1 pass.

## Numerical verification and practical decision audits — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C122 | Verified upper reference operator from exact-span integer transform and Gershgorin sandwich preserves unrestricted gap bound | Derived; 300 exact rational PSD-order checks; independent proof review pending |
| C123 | Exact arithmetic for support-free Chernoff lower envelope, rational conditional statistic and outward confidence inversion removes dependence on trusted floating roots | Derived and implemented under declared bounded integer input contract; 711 occupancy threshold and 1000 log/sqrt checks; not formal software verification |
| C124 | Integer gcd/LLL preprocessing can recover valid span conditioning without discarding directions | 120/120 repaired scaled/near-dependent cases; 60/60 injected faults still rejected; optional, not default |
| C125 | Block leaf-row kernel counts shared leaves and exactly preserves local evaluation span; block separation upper-relaxes original | Derived classical identity; 100 exact checks, deep 64-tree stress; no peak-memory or end-to-end speedup claim |
| C126 | Singleton squared-residual allowance can replace full mass charge using separate conditional bounded-mean confidence | Derived; mixed paired pilot, no universal improvement |
| C127 | Natural interaction misspecification on trained stumps can make exact-span pooled inference substantially more informative than refinement | Exploratory 2400 audits across 12 models; conditional advantage, not evidence of deployment prevalence |
| C128 | Joint confidence upper refit gap and lower fixed new-tree gain can certify action separation using shared independent audit | Derived union bound; 7200 synthetic decisions across matched budgets; strict decision resolved in all 1200 largest-budget draws, none at smaller budgets |
| C129 | Current certificates generally resolve useful decisions on actual public holdouts | Not supported: 60 one-pass configurations, no separated action in 30 joint portfolio audits; small and convenience data |
| C130 | Verified arithmetic resolves severe statistical amplification obstruction | Refuted as a general implication; 1600 adverse audits, rank24 positive gaps remain vacuous |
| C131 | Verified reference is production-ready or externally validated | Not established: exact core arithmetic under input contract, upstream data/leaf verification, sparse scalability, independent audit and real deployment remain open |

[Evidence, proofs, scripts and manifest](notes/2026-12-12-numerical-deployment.md). Exploratory, no G1 pass.

## Factorized computation and fixed-frame leverage — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C132 | Exact diagonal-plus-low-rank evaluation preserves the verified conditional statistic and concentration proxies | Derived classical algebra; 60 exact paired tests; low-rank isolated speedup, high-relative-rank slowdown; no end-to-end claim |
| C133 | Fixed audit-independent bounded frame and validated population leverage permit empirical-design transfer without lower population weights | Derived; independent proof review pending |
| C134 | Leverage transfer improves strict action resolution on favorable binary stump populations | Exploratory 720 audits on same six frozen models; all120 at 8192+32768 and 16384+0 vs prior 0/120; Historical exploratory summary; raw archive not available in Git for full replay, not publication-level evidence pending artifact recovery. |
| C135 | Leverage transfer uniformly improves pooled or actual public audits | Refuted; rare/singular all fallback, 2/30 public validations both worse than pooled; Preserve negative finding; raw archive not available in Git for full replay. |
| C136 | Stronger small-block paired SAA with frozen range and empirical Bernstein resolves relative action comparisons | Exploratory 360 new paired draws; fixed debiased EB b64 all60 at n16384,m0; honest grid32/60; not strict joint stopping; Historical exploratory summary; full raw archive recovery required before quantitative publication use. |

[Compact theory and evidence](notes/2026-12-12-factorized-leverage.md). 2,880 scored draws, 20,520 evaluations, 30 unscored public audits. Full local archive available; bulk artifact upload unconfirmed. No G1 pass.

## Frozen-frame directional inference — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C137 | Training-frozen invertible integer transformation with global threshold-group norm cap preserves comparator; exact shifted Gram positivity verifies proposed spectral bounds | Derived classical arithmetic, 420 exact checks, 16 guard/fallback checks; no formal software verification |
| C138 | Direct population residual-moment norm and risk-localized empirical projection can certify unrestricted gap using validated curvature and residual-weighted moment geometry | Derived fixed-direction scalar concentration; no cell occupancy required, full frozen frame and useful curvature required; classical ingredients, independent review pending |
| C139 | Direct frozen-frame methods materially improve certificates on favorable ordinal-interaction populations | Exploratory six new models, 180 draws; independent case relative separation 60/60 vs pooled 0/60; moderately correlated unresolved, strong correlation true negative |
| C140 | Preconditioning/direct inference resolves stopping on some actual public holdouts | Conditional evidence: six reused fair-affairs holdouts, mean 3/6, plug 4/6 at .025; other 24 not resolved at .05; no deployment claim; Exploratory best-method reporting on reused holdouts, not independent confirmation; any data-dependent certificate selection requires separate simultaneous confidence. |
| C141 | Fixed-direction scalar MGF mean certificate extends to uniform finite-pool sampling without replacement | Derived using Hoeffding convex comparison, conditional on fixed training and pool; RAND HIE 720 draws, finite row population only; iid quadratic/EB proof not transferred |
| C142 | Directional mean dominates quadratic debiasing at all ranks | Refuted by known identity covariance diagnostic, 72000 draws, high-rank mean noise dominates; not unknown-geometry benchmark |
| C143 | Current new methods establish representative external deployment or positive real-data expansion superiority | Not established; UCI download failed, RAND candidate gains below true refit gaps; actual holdouts reused and iid assumptions unverified |

[Detailed evidence and proofs](notes/2026-12-12-frozen-frame-directional.md). Exploratory; no G1 pass.

## Shared-confidence and finite-population continuation — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C144 | Coordinate mean and empirical projection upper bounds share the same fixed population-optimal direction and one moment event | Derived, tested; four-event simultaneous certificate; no free selection over other frames |
| C145 | Complement-based scalar concentration and deterministic geometry bounds improve fixed finite-pool inference at large sampling fractions | Derived classical SRS argument; 306 exploratory RAND audits; no new independent-person inference |
| C146 | Corrected pair statistic is exactly unbiased for finite-population squared mean; linear and degenerate variance factors explicit | Classical finite-population decomposition; 200 exhaustive checks, 7,748 states; independent review pending |
| C147 | Adding corrected quadratic branch improves low-rank finite-pool portfolio | Not supported: never beat four-event shared in 306 audits; confidence cost material. 8,000 oracle-Q simulations support conditional high-rank/near-census usefulness |
| C148 | Deterministic finite-subset relaxation certifies original finite-population gap without confidence expenditure | Derived; exact at census up to residual quantization, requires distinct row IDs; tested |

[Research note](notes/2026-12-12-shared-finite-audit.md), [scripts and summaries](../experiments/shared_finite_audit_2026_12_12/README.md). No G1 pass or external deployment superiority.

## Feasible-anchor paired action continuation — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C149 | For frozen v0 in V, the action contrast D=Delta_V(r)-G_r(g) equals E[(r-g)^2-(r-v0)^2]+Delta_V(r-v0), both for population and empirical measures | Classical shift identity, exact 200 rational checks; anchor membership essential; independently unreviewed integration |
| C150 | A feasible refit and paired scalar inference can substantially improve action resolution relative to separate gap/gain bounds | Exploratory 2160 new synthetic audits on 24 fresh models, g=v0+tree fixed for both; 296/540 vs 120/540 favorable n8192; no universal dominance |
| C151 | Generic block SAA cannot certify action dominance as efficiently on the tested populations | Conditional comparison only: 540 new draws, ordinary/debiased b8–512 and honest grid none resolve; specialized paired 79/135 favorable n8192; float prototypes, no comprehensive literature superiority |
| C152 | A bounded-second-moment upper validation combined with fixed-direction scalar Bernstein and complement transfer provides finite-pool contrast intervals | Derived classical SRS concentration, explicit per-tail failure allocation, 24 small populations/194 subsets each method; no iid EB transfer |
| C153 | Exact training threshold-group extrema and verified candidate-leaf values tighten global action caps | Derived and implemented, exact-arithmetic replays; numerical contract and upstream representation verification remain necessary |
| C154 | Paired variance-sensitive SRS resolves favorable actions in fixed RAND row pools at substantial sampling fractions | 132 draws; 528 replay bundles; 29/60 one-sided and 28/60 joint at 8192, all 4-stump models; six favorable pools, not independent-person or deployment evidence |
| C155 | Current methods establish general representative external action utility | Not established: 30 actual public holdouts, one individually valid fair-affairs upper after cap refinement, no joint interval resolves a decision; no scored truth, selection and iid assumptions unresolved |

[Theory, evidence and limitations](notes/2026-12-12-paired-refit-action.md). No G1 pass.

## Project-wide reassessment — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C156 | Eight-family map reconciles the first 155 claims and their information regimes; selected archive evidence can be checked against stored scores | Internal inventory and record-level audit only; eight ZIPs/239 listed hashes, 399438 selected records, not independent verification of all proofs or targets; Inventory and historical record checks only; missing referenced raw archives prevent full clean-checkout reconstruction; never pool these heterogeneous records into a coverage estimate. |
| C157 | Direct sums of k rare-circuit blocks require Omega(sqrt(k)(A+a A^2)) passive observations at fixed separated tolerances and suitable fixed confidence/power | Derived/unreviewed collision-mixture lower bound for specified family, 315 exact rational checks; six float artifacts retained; no general minimax equality |
| C158 | Full-known-covariate finite-pool difference estimator admits a joint action upper bound using two fixed-direction events and a third for an interval | Derived/unreviewed; binary bounded labels, uniform distinct-row SRS, frozen actions and auxiliary, exact full span; stronger information than passive audit |
| C159 | Full-pool projection of expansion onto existing span is feasible and makes cross variance proxy zero for midpoint auxiliary; plug-in action contrast invariant to feasible anchor | Derived classical projection and shift algebra; no optimal-anchor universal claim |
| C160 | Full-known-covariate joint bound improves action resolution in tested RAND finite-row populations | Exploratory 1464 new floating draws, 17568 method rows; 372 exact grid records, 3049 enumerated small-pool subsets; 179/180 vs 167/180 one-sided at n8192 matched full geometry; rational joint interval 60/60 trained and 60/60 reversed at n8192 |
| C161 | General external deployment superiority and independently verified mathematical originality | Not established; reused RAND row populations, no cost-matched incomplete-pool comparison, no independent review |
| C162 | Prediction auxiliary uniformly improves full-pool action certificates | Not supported; midpoint often tighter due to guaranteed residual cap; auxiliary quality and confidence must both be charged |

[Consolidated theory](PROJECT_SYNTHESIS.md); [claim audit](CLAIM_AUDIT_2026_12_12.md); [new evidence](notes/2026-12-12-project-wide-audit.md). Historical claims retained; no G1 pass.

## Higher-order and stratified continuation — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C163 | Fixed m moment matching yields tolerant passive lower Omega_m(k^(m/(m+1)) a A²) for disjoint amplified circuits | Derived/unreviewed, fixed positive a, admissible pL+t R^m<1 and sufficiently large k; 936 rational checks; no uniform m or exact-null extension |
| C164 | Restricted equal-mass known-block rare-rate family admits polynomial factorial-count upper of order k^(1-1/q)/t for fixed approximating degree q and bounded normalized rate | Classical functional estimation adaptation; exact 72 expectation/variance checks; coefficients, degree and range costs charged; not general matching upper |
| C165 | Known-pool stratified SRS joint action interval with frozen design and coordinate center | Derived/unreviewed using independent strata, complement Bernstein, fixed direction and midpoint auxiliary; 611 small exact enumerations and 60 census identities; numerical prototype distinct |
| C166 | Confidence-aware pre-label allocation improves some known-pool decisions at matched label budgets | Exploratory 9600 draws/19200 records, 24 finite action configurations, 50/50 vs34/50 rare favorable n8192; RAND favorable 75/150 vs66/150 n4096; no universal dominance or external deployment |
| C167 | Centering and aggressive targeting uniformly improve confidence width | Not supported: centered uniform often worse, fixed targeting loses at some budgets; selector pre-label heuristic only |

[Proof and evidence](notes/2026-12-12-higher-order-stratified.md). No G1 pass.


## Consolidated moment geometry and known-geometry frontier — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C168 | Reciprocal minimax approximation formula applied to circuit gap | Classical approximation; derived integration; fixed interval and degree |
| C169 | Five matching passive restricted-family exponents | Derived/unreviewed; exact rational witnesses, finite and limiting cases, known conditional laws and equal block masses; Publication evidence blocked: exact witness/separator artifacts not present in the accessible repository; printed margins alone insufficient. Recover or independently reconstruct before using the exponents. |
| C170 | Compact moment-set separation gives polynomial upper and strictly feasible moment matching gives lower | Derived/unreviewed; boundary caveat addressed in C172 |
| C171 | Constrained polynomial separator resolves B=4 and 256, completing seven tested ranges | Derived/unreviewed; exact continuous inequalities and strict witnesses; Publication evidence blocked pending recoverable exact rational witnesses and continuous separators, especially the thin B=256 margin; historical numerical summaries retained. |
| C172 | Fixed-parameter restricted decision-degree characterization including threshold boundaries | Derived/unreviewed; local prior tilt, bounded posterior contraction; not uniform at moving boundaries |
| C173 | First-order transition for limiting disjoint reciprocal model at B=5 | Derived/unreviewed; finite-A transition differs |
| C174 | Conditional block oracle gives Theta_B(A²) cost in specified family | Derived/unreviewed; stronger access than ordinary labels, rejection costs not hidden |
| C175 | Shared-cell three-partition construction, exact coupled gap and global amplification | Derived/unreviewed; 60 exact weighted-projection comparisons |
| C176 | Fixed-parameter shared-cell moment-degree characterization | Derived/unreviewed; compactness, monotone influence condition; not general overlap theorem |
| C177 | Restricted shared-vs-disjoint rate reversal at A=637 and B=5.25; limiting overlap phase transition | Derived/unreviewed; different ranks and population classes, not same-rank theorem |
| C178 | Low-dimensional interface reduction | Classical Woodbury identity; general statistical complexity is open |
| C179 | Known exact Gram: distinct-pair variance <=4Q/n+2d/[n(n-1)], rank-worst-case fixed-tolerance Theta(sqrt d) | Classical U-stat adaptation, derived/unreviewed; worst case over rank-d spaces/laws, no universal instance lower |
| C180 | Known partition exact-null label requirement Theta(1/norm_2(q*)), q*_i=min(p_i,lambda), sum q*=b | Derived/unreviewed; exact bounded-residual upper and binary sign-mixture lower; 48 exact cases, 11343 grid comparisons, 288 mixture checks; not tolerant or arbitrary span |
| C181 | Independent approximate Gram sandwich transfers known-geometry inference when eta<(b-a)/(a+b) | Classical matrix concentration/metric transfer; charge pilot rank, confidence and leverage cost |
| C182 | Three local proof-verification entry points rerun; 54,000 new exploratory known-partition draws | Verified execution, not independent proof or universal coverage; 216 aggregate rows, errors at finite sample multipliers heterogeneous |

[Consolidated proof/evidence](notes/2026-12-12-consolidated-certification-frontier.md); [restricted minimax](notes/2026-12-12-restricted-minimax.md), [moment geometry](notes/2026-12-12-moment-geometry.md), [overlapping circuits](notes/2026-12-12-overlapping-circuits.md). No G1/G2 pass.


## Tolerant known-partition frontier — 2026-12-12

| ID | Statement | Status |
|---|---|---|
| C183 | Known positive partition masses, fixed 0<a<b<1: minimax sample complexity is Theta of crossing D_n>=1, D_n=min sum q_i^2/(n^-2+p_i/n) with caps p_i and sum b-a | Derived/unreviewed, uniform in p,d for fixed thresholds/errors; exact weighted separator and two-regime Hellinger mixture lower; not uniform as a tends to zero |
| C184 | Substituting b-a into exact-null C180 can underestimate tolerant complexity by unbounded factor | Derived/unreviewed; dominant mass and m=ceil(epsilon^-4) equal tail cells, exact-null scale Theta(epsilon^-1) vs tolerant Theta(epsilon^-2) |
| C185 | General known-law finite-support exact-null quadratic test with Frobenius-minimal matrix in convex hull of feasible high-gap theta theta' | Derived upper only; O(1/norm_F(M)), reduces to C180 for partitions; efficient computation and matching general lower open |
| C186 | Tolerant partition validation | 63 rational cases, 1,367 low/high grid pairs, 450 numerical Hellinger checks, 48,000 exploratory draws; not uniform confidence, independent review or deployment |

[Proof and scope](notes/2026-12-12-tolerant-known-partition.md). No G1/G2 pass.
