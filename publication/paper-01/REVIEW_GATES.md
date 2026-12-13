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


## Second review increment — 2026-12-12

Status: manuscript v0.2 prepared privately. Public research baseline unchanged. Review below concerns already-public claims, and does not release the manuscript or new unpublished derivations. No independent human review or G1/G2 pass.

**Theorem-level differentiation (primary preprints checked):**

- Kong and Valiant, [Estimating Learnability in the Sublinear Data Regime, v3 (2019)](https://arxiv.org/abs/1805.01626), Theorems 1–3, 4 and Corollary 2. The unknown-covariance upper bounds in Theorem 1 and Corollary 1 assume a linear response plus independent noise, a transformed independent-coordinate design, and parameter/scale control for the sublinear rates. Theorem 3 gives a linear lower bound absent parameter restrictions. Theorem 4 is agnostic with known isotropic geometry and bounded fourth moments; Corollary 2 permits approximate geometry. Their discussion explicitly flags the general agnostic unknown-covariance setting. This is direct estimand precedent. The public circuit construction differs in allowing arbitrary dependence and misspecification, known conditional residual law, and unrestricted coefficients. Do not imply that the literature never studied unknown covariance.
- Livne, Azriel and Goldberg, [2022 preprint](https://arxiv.org/abs/2205.05341), equation (6) and Proposition 1 (published 2025). The quadratic estimator and variance identity are direct precedents for the known-Gram branch; label this a bounded-residual specialization, not original estimator theory.
- Guigues, Juditsky and Nemirovski, [2016 v2 / 2017 publication](https://arxiv.org/abs/1601.07592), Proposition 1 and Corollary 1: finite-sample SAA optimal-value bounds for compact convex domains with exponential objective/subgradient fluctuation controls. General optimal-value certification is established prior art; no direct localized circuit modulus was established by this comparison.
- Agrawal, [2020](https://arxiv.org/abs/1904.02291), Theorem I.3: multinomial empirical KL exponential moment control is established prior art; relevant to improving support-law confidence radii. Duchi, Glynn and Namkoong, [2021](https://doi.org/10.1287/moor.2020.1085), general empirical-likelihood optimal-value inference is another antecedent (abstract-level review only this increment).

**Internal proof assessment:** the public circuit witness uses fixed conditional residuals in each pair, varying only covariate probabilities. For sufficiently large amplification, the tolerant and exact-null witnesses have strict high-gap alternatives; the two regimes cover the threshold range, and TV coupling counts all passive observations. The localized modulus uses a bounded optimizer of the high law, the normal equations and root-density norm comparison; its quadratic root condition separates the hypotheses. Pairwise Hellinger separation is not a composite testing minimax theorem. Singular-support bounded extension needs basis completion on the allowable rows, not an arbitrary pseudoinverse extension. Both threshold and null branches remain derived/unreviewed.

**Reproducible public validation:** run `python verify_modulus.py` beside this file (SymPy 1.14.0, seed 20261212). Completed local execution: 200 rational law pairs checked in both directions; 400 exact projection/bounded-extension comparisons, including 12 singular supports; all passed. Lower-rounded right-hand sides were checked for the Hellinger inequality, rather than using a permissive numerical tolerance. This is finite regression testing, not proof. Existing verify_core.py remains unchanged.

**Private manuscript progress:** confidence-radius and constructive-certificate refinements incorporated; exploratory prototype did not improve binary resolution over its simple baseline. No practical superiority claim. Manuscript, new detailed derivations and private pilot code/data remain local pending release approval. Scope stays centered on the public circuit obstruction and localized separation. Independent proof review, broader theorem-level search and clean-checkout reproduction still block submission. No full historical rerun or production solver validation.


## Third increment — 2026-12-12

See [validation and claim map](VALIDATION_2026_12_12_V03.md) for public-source replays, closest-work corrections, and current scope decisions. Private v0.3 adds empirical-gap bias analysis, independent-block certificate and distribution-testing comparison; detailed unpublished results and scripts remain local. The public core and modulus checks passed; the original 24-configuration LightGBM pilot's diagnostic ranges reproduced, but output CSV bytes differ. Private v0.2 paper suite fully replayed in the same environment. New pilots are mixed; no practical dominance. Independent mathematical review, exhaustive theorem-level differentiation and clean paper-specific reproduction remain open. Historical raw-data reconstruction is incomplete. No G1/G2 pass or submission.


## Fourth increment — targeted review repairs (2026-12-12)

Freeze new claim IDs and unrelated research expansion. The following changes correct existing public statements only; no unpublished manuscript, review branch, private review text or new results are released.

- C165: define both stratified difference estimators explicitly in the higher-order stratified theory note; ordinary sample means do not imply the stated identity. Historical code/results not overwritten.
- Certificate inversion: identify the one-sided uncentered Bernstein MGF that yields the existing constants. No change to the displayed statistical bounds.
- Interpolation amplification: sharpen the two-tree support bound to floor((d+1)^2/4), including disconnected graphs. The original d^2 bound was valid but loose.
- Modulus validation: prior 400 directed random-law inequalities are not evidence of meaningful modulus stress testing (their RHS exceeds the universal gap cap of one). Preserve the historical script for projection/extension regressions. Run `python publication/paper-01/verify_modulus_targeted.py` from the root: 1,760 directed near-circuit checks, 1,202 nonvacuous (RHS < 1), all amplified; all passed with conservative rational rounding. Removing A*h^2 causes 67 detected failures and removing A*h*sqrt(a) causes 282, among nonvacuous cases. These are exact-formula regression tests, not an independent proof or a complete survey of laws. Core witness script verifies construction algebra, not the entire statistical theorem.
- Historical evidence: C169/C171 exact separators/witnesses and other missing raw archives must be recovered or removed from publication-level evidence. C140's reused holdouts remain exploratory, not independent confirmatory evidence. Null-only upper-bound coverage is automatic when the output is nonnegative. Report actual widths, coverage on positive-gap cases and continuous excess in future benchmarks; preserve historical negative results. Do not claim complete reproduction or delete historical records.

Originality gates: classical weighted projection geometry, Hellinger-modulus methodology, stochastic optimal-value inference and known-geometry testing are supporting foundations. Local geometry work must be compared against the existing C181 approximate-Gram transfer and C137–143 frozen-frame validation, including rare-cell single-partition controls. Do not claim a new estimator just for reusing classical concentration. Private manuscript remains unsubmitted; independent human proof review, artifact recovery and clean-environment reproduction are outstanding. No G1/G2 pass.


## Fifth increment — scope and evidence disposition

Existing claim IDs remain frozen. The registry now records explicit evidence downgrades for C134–136, C140, C156, C169 and C171. Missing historical raw archives or exact witness/separator files are publication blockers for those quantitative claims, not grounds for deleting or silently changing historical outputs. The two-tree support, Bernstein and C165 proof corrections and targeted regression suite remain on this scoped branch.

The local-certifiability review has been completed privately at the agreed stopping gate. Generalized resilience (Steinhardt–Charikar–Valiant, https://arxiv.org/abs/1703.04940; Zhu–Jiao–Steinhardt, https://arxiv.org/abs/1909.08755), classical regression group-deletion diagnostics and existing public submeasure/defect inference (C88, C118) are additional direct prior-art checkpoints. Do not claim novelty of trimming, subset stability, deletion algebra, or lower-weight geometry. No new public derivations, private review files or experimental outputs are released.

Decision: narrow the manuscript to a careful statistical-geometry result package; park further estimator engineering and unrelated claim expansion. No general instance-dependent composite minimax characterization, practical superiority or major novelty claim. Before submission: privately circulate the full manuscript and focused supplements for independent proof review; complete closest-theorem comparisons, restore or exclude missing evidence, and perform clean-environment reproduction of the selected manuscript-specific suite. Main and the private cluster review branch remain unchanged. No G1/G2 pass.


## Sixth increment — private manuscript refinement

Owner requested continued focused experimentation and refinement before their independent review. Existing claim IDs remain frozen; prior evidence downgrades and public proof corrections remain in force. Private manuscript has been consolidated and revised, with new theorem proofs and matched-budget synthetic experiments, including ordinary approximate normal and bootstrap baselines. The private package records negative results, restrictive information contracts, numerical limitations, and the distinction between pairwise and composite inference. New results, private review text, code, data and manuscript are not released on this public branch.

Additional prior-art checkpoints for the review: Acharya--Daskalakis--Kamath (https://arxiv.org/abs/1507.05952), Daskalakis--Kamath--Wright (https://arxiv.org/abs/1708.00002), Valiant--Valiant (https://doi.org/10.1137/151002526), and Mak--Morton--Wood (https://doi.org/10.1016/S0167-6377(98)00054-6). Classical distribution-testing techniques and stochastic-programming optimism are not novelty claims. Complete theorem-level differentiation remains open. Continue scoped validation without general minimax, practical superiority, or submission claims. No G1/G2 pass, no independent human review. Private cluster review branch and main remain unchanged.


## Seventh increment — manuscript review response

Private v0.4 received another LLM-based review, not independent human proof review. Owner requested assessment and revision. Private v0.5 narrows the main manuscript's scope, moves supporting calculations and experiments to appendices, clarifies proof domains, attributes classical techniques more precisely, and separates nontrivial positive-gap coverage denominators from exact-null trials. The private reproduction package preserves v0.4 unchanged and includes fresh focused proof-step checks and negative calibration evidence. No claim of general practical superiority, general minimax resolution, or publication-level novelty. The new private derivations, review text, results and draft are not released here.

Additional prior-art review checkpoints: Cressie--Read (https://doi.org/10.1111/j.2517-6161.1984.tb01318.x; Neyman modified chi-square), Mourtada--Vaškevičius--Zhivotovskiy (https://doi.org/10.4171/MSL/27; equation 11 and rank-loss case), Guntuboyina--Saha--Schiebinger (https://arxiv.org/abs/1302.0336), Berend--Harremoës--Kontorovich (https://arxiv.org/abs/1206.6544), Canonne (https://proceedings.mlr.press/v247/canonne24a.html). Classical divergence statistics, leverage identities and extremal-divergence methods must not be presented as new. Full theorem-level differentiation and independent expert review are still gates. Existing evidence downgrades and freeze on public claim IDs remain. No release, submission, G1/G2 pass, main update or private review branch change.


## Local expert-review freeze — 2026-12-13

Owner requested a publication-style private review edition and accurate repository reconciliation. The manuscript-specific mathematical scope remains frozen. Subsequent internal review and published-data empirical-law validation are retained privately; no new derivations, result tables, figures, source data, manuscript or private reviewer text are released by this entry. The public claim registry retains C01–C186. Markdown column repairs preserve the evidence qualifications of C134–136, C140, C156, C169 and C171; C64 distinguishes cycle-constraint dimension from defect magnitude; C70 distinguishes a known-geometry label guarantee from an unknown-geometry total-observation guarantee. C180/C185 norm notation is rendered without unescaped table delimiters.

Remaining gates: independent human distribution-testing proof and closest-theorem review; externally reproduce the selected manuscript suite; verify data permissions and exact numerical/input contracts; restore or exclude historical missing archives and exact separators; owner approval of authorship, target venue, declarations, and release. Published-data resampling is fixed empirical-law evaluation, not independent deployment. Numerical checks and reproducible outputs are not proofs. Keep the unresolved historical oracle failure and negative practical evidence visible. Do not restart broad theorem or certificate expansion to compensate for novelty concerns. No submission, G1/G2 pass, merge to main or publication authorization. Main and the private review branch remain unchanged.
