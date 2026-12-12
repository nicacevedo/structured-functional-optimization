# Mathematical framework

Let f in R^n denote training predictions; distinguish empirical vectors from out-of-sample functions. Let B be a leaf incidence matrix; its range is a candidate update space. For fixed partitions, fully corrective optimization uses the span of all selected leaf columns; redundancy is expected. An ensemble complexity budget is distinct from dimension of its span. The union of finite-complexity spaces is generally nonconvex even for convex prediction loss.

P1 starts with F(f)=sum_i ell_i(f_i)+h(A^T f-b). Assume convex proper closed terms and specify domain, coercivity/attainment, Slater or other qualification, and differentiability where needed. Smooth quadratic case H=D+UU^T with D positive diagonal and q columns in U. Compare exact restricted solves, structured low-rank solves, diagonal approximation and provable diagonal majorization. Use linear solves, not explicit matrix inverses; quantify ill-conditioning and tolerance.

Define gain of a candidate partition by the difference of optimized restricted objective values (including identical regularizers). Distinguish this from a Taylor-model gain and from a feasible update gain. A candidate's valid upper bound below another candidate's feasible lower bound permits screening; a numerical certificate needs error margins. A one-split certificate is not global tree or ensemble optimality. Refinement may change coefficient penalties; prove nesting or explicitly account for the cost change.

P2: for strictly convex quadratic objectives and exact unregularized subspace correction, the error reduction is the squared H-norm of the projection of error onto the chosen space, divided by two. This is classical. Any new convergence claim must establish nontrivial attainable alignment or a cost-aware oracle bound, with precise comparison space and step assumptions. A restricted optimum can retain a nonzero ambient gradient; use the correct optimality measure.

P3: define optimized value per model subspace under each objective. Study order preservation, approximation, coefficient restrictions, and counterexamples; do not assume invariance from low rank alone. Distinguish training loss modifications from optimization metrics that preserve the objective, and both from population estimands.

Proof workflow: define objects and units; state theorem with all quantifiers; independently derive proof; check degenerate and adversarial cases; identify prior result and exact difference; verify with small numerical checks; get independent human review before labeling a theorem established. Numerical checks are not proofs. Local bounds do not automatically imply global results. A nonsmooth composite may be nonconvex; an infimum of affine functions in penalty strength is concave, not convex.

## 2026-12-03 technical notes

See [structured split search](../research/theory/STRUCTURED_SPLIT_SEARCH.md) for exact rank-q gains, dynamic state updates, group/stale gain bounds, dual screening, spectral oracle quality and a counterexample to diminishing returns. See [objective and representation](../research/theory/OBJECTIVE_AND_REPRESENTATION.md) for rank-one covariance invariance, surrogate estimand, smoother-relative conditioning, subspace contraction, curvature-ranking reversal and auxiliary proposals. These are derived notes with stated assumptions and no independent novelty or proof review; do not treat as production numerical guarantees.

## New restricted quadratic derivations

[Regularized split dual](../research/theory/REGULARIZED_SPLIT_DUAL.md) accounts for changing per-leaf L2 penalties and gives exact upper-bound minus dual correction; [budgeted hierarchy dual](../research/theory/BUDGETED_HIERARCHY_DUAL.md) gives global support-family upper bound with exact additive DP, explicit relaxation gap counterexample, NP-hardness reduction and conditional budget augmentation by Caratheodory. These are internally derived, not independent novelty findings. Distinguish global certificate over fixed hierarchy from arbitrary tree ensemble, gain from error ratios, exact arithmetic from numerical tolerance.

### Stable moment approximation
[Theory](../research/theory/STABLE_MOMENT_APPROXIMATION.md): F(x)=||x-y||²/2+h(A^T x) with orthonormal A, convex aggregate; full optimum via q-dimensional problem. Exact same-moment excess equals half squared distance; best diagonal approximation supplies lower bound. For charged coarse C with beta²=lambda_min(A^T P_C A)>0, moment correction yields bicriteria error <=beta^-2 best error at smaller budget. Sharp repair operator bound, diffuse rank-one obstruction, soft/hard restricted error formulas, statistical caveats. Classical constrained approximation ingredients; no new general theory claim.

### Population information and representation
[Learnable moment geometry](../research/theory/LEARNABLE_MOMENT_GEOMETRY.md): r=E[psi|X], G=E[rr^T], J=E[psi psi^T], G_C=T P_C T*. Exact minimum norm correction cost, ambient-vs-deployable multiplier discrepancy, normalized information/capture ratios, partition scatter identity, independent response matrix audit, two-point weak-signal lower bound. Classical ingredients; previous empirical geometry remains valid for empirical optimization. Do not mistake regression to an ambient optimum for population constrained fitting. Bounds require explicit rank and sampling assumptions.

### Task families and certifiability
[Technical note](../research/theory/TASK_FAMILIES_AND_CERTIFIABILITY.md): exact nested rank-one task gain, average via small moment matrix, affine task heads, simple sphere-average/worst-case bound; collision mixture lower bound for honest relative capture, projection U-statistic upper confidence under known finite feature law. Classical ingredients; no original general inference or adaptive-tree theorem claimed.

### Oracle gap certificates
[Consolidated note](../research/theory/ORACLE_GAP_CERTIFICATES.md): fixed-comparator log envelope, sharp quadratic envelope in loss difference, five additive polynomial coefficients, exact/relaxed pruning and two-sided decision bounds on certificate (not true gap), chain and nonconvex tie obstructions. Conditional independent audit; no adaptive reuse or finite-precision proof.

### Compositional certificate caches
[Derivations](../research/theory/COMPOSITIONAL_CERTIFICATE_CACHE.md): fixed-list simultaneous bound, shared statistical anchor, prior-weighted adaptive pruning, deterministic Young and saturated reference majorizers, exact fixed-grid state composition from homogeneous subtree roots, complexity O(L[M(h+1)+sum candidate sizes]) for arbitrary frozen prunings, tighter nested update cost, two-sided threshold/fallback. Classical ingredients; exact arithmetic, no interval proof or unrestricted statistical adaptation.

### Transported ensemble certificates
[Technical note](../research/theory/TRANSPORTED_ENSEMBLE_CERTIFICATES.md): exact scalar support-function bound for log concentration including t<1/4 nonconcave range, strongly-concave quadratic transport inflation and path covering, conic vs signed linear-state composition, exact atom-histogram updates across global refits, and bounded interaction-span annihilator. Independent audit and predeclared comparator scope essential. Classical ingredients, float64 checks, no independently established novelty.

## Integrated population geometry — 2026-12-12

See [validated submeasure geometry](../research/theory/VALIDATED_SUBMEASURE_GEOMETRY.md) and [integration record](../research/notes/2026-12-12-integrated-geometry.md). Declare F_P, f, correction family C, Delta_P=F_P(f)-inf_{v in C}F_P(f+v), achievable candidate gain, empirical solver error, and representation budget separately. Distinguish nominal feature count, allowable-support rank, positive-population-support rank, empirical rank and selected reference rank; A is defined on a declared support. Do not equate a weighted measure with a nested space under P.

Squared-loss submeasure inequality: for 0<=alpha<=1, Delta_P<=Delta_alpha+E[(1-alpha)r^2]. The exact relaxation defect with conditional mean m_r equals inf E[(m_r-v)^2]-inf E[alpha(m_r-v)^2], and may be large at tiny removed mass. Pilot-frozen reference span and leverage cap ensure alpha zz'<=L I, permitting an observable independent spectral sandwich D_L<=D<=D_U. If D_L positive definite, q=c_alpha'D_L^-1 c_alpha upper-bounds Delta_alpha, and an independent quadratic U-statistic has localized variance <=4 M^2 beta q/n+2 M^4 tr(C^2)/(n(n-1)), where C=D_L^-1/2 D_U D_L^-1/2 and beta=lambda_max(C). Include lost energy and all confidence allocations; otherwise return a valid fallback. The matrix task-family extension is derived but untested. These are not claims of original linear algebra or concentration theory.

### Separate curvature and residual moment weights

[Split-weight theorem](../research/theory/SPLIT_WEIGHT_CERTIFICATES.md) extends the submeasure bound. For 0<=alpha<=b<=1, b=1 at alpha=1 and b^2<=kappa^2 alpha, original unrestricted gap <= c_b'G_alpha^+ c_b+E[(1-b)^2/(1-alpha) r^2] (zero ratio at alpha=b=1). Square-root b has kappa=1 and smaller pointwise loss than same-weight alpha; no uniform total-width dominance. Geometry confidence is shared across b, final label inference conditional on independent selection. Derived, independently unreviewed.

### Fixed-frame scalar spectral validation and relaxation hierarchy

[Derivation](../research/notes/2026-12-12-geometry-validation-benchmark.md): with independent pilot-fixed frame and 0<=alpha zz'<=LI, sample min eigenvalue <= empirical Rayleigh quotient along fixed population min eigenvector, and sample max >= counterpart at max eigenvector. Monotone scalar bounded-mean KL inversion gives ell I<=D<=u I with probability >=1-eta; no explicit log(d) confidence factor, but dimension affects cap and variance. Matrix sandwich can be tighter anisotropically. Also Delta_V<=Delta_ref<=E[r²]; exact refinement defect is projection energy in W orthogonal to V. Apply confidence budgets for adaptive min/escalation. Numerical equilibration necessary but not sufficient for rank-safe inference.

### Joint consistency inference and conditional exponential tails

[Full derivation](../research/notes/2026-12-12-literature-consistency.md). With q<=p validated and q<=a<=pooled empirical pbar, K=D_(a-q)+sqrt(D_q)P_q sqrt(D_q) PSD and <=D_a. Original gap <= mu'K mu +1-sum a + one-sided design error. Conditional all-pairs estimator T unbiased for J=mu'K mu. Decompose T-J into a subGaussian linear part and canonical quadratic part; latter is average of independent balanced within-cell split cross-products, yielding determinant mgf bound and explicit subgamma tail via Gaussian integration/Jensen. No physical splitting. This sharpens confidence using count-normalized matrix norms, not a claim of new generic concentration. Disjoint exact constraints upper-relax original span with max local amplification. Rank containment in float64 remains unresolved.

### Support-free lower measures and conditional two-source inference

[Derivations](../research/notes/2026-12-12-support-free-pooled.md). For pooled count k>=2 among M covariates, L_M(k)=BetaQuantile(eta*k/M;k-1,M-k+1), zero otherwise, is simultaneous lower mass over countable support by size-biased binomial inversion and probability-weighted union bound. Pooled joint operator uses observed q-positive rows only. Shared one-sided KL design event gives Rp<=c_t Rbar+b_t, c_t=t/(1-exp(-t)), b_t=log(1/eta_D)/(M(1-exp(-t))); K_t=c_t D_a-lower defect. For exact B'Z=0 and rho>0, Z(Z'D_q^-1Z+rho I)^-1 Z' lower-bounds defect, overlaps/redundancy allowed. Conditional control variate muhat=mean(r-lambda h)+mean(lambda h) on independent labeled/unlabeled source groups; subtract sample variance diagonals from muhat'K muhat. Var<=4 beta_v J+4 F_v^2 for variance geometry K^(1/2)diag(sum sigma_g^2/N_g)K^(1/2), validate norms by pair averaging and fixed population directions. Exact integer pivots on observed q-positive rows; remaining weighted computations not certified float64. Derived, independent review pending.

### Numerically conservative pooled operator

[Derivation](../research/notes/2026-12-12-numerical-deployment.md): exact basis span and verified l I <= C'D_q C <= u I imply K <= D_(a-q)+D_q CC'D_q/l <= (u/l) D_a. All arithmetic and tail proxies refer to the inflated upper operator; fallback to D_a if verification fails. Leaf-row kernel BB' exactly preserves row evaluation span on observed cells, block independence upper-relaxes original. Support-free Chernoff lower proposal verified using rational log bounds, exact statistic and upward square-root inversion. Quantized residual transfer via sqrt(Delta(r)) <= sqrt(Delta(round r))+eps. Singleton squared residuals with separate conditional confidence replace full mass charge. Derived, independently unreviewed; upstream contract not verified.

### Frozen-frame direct directional upper bounds

[Derivation](../research/notes/2026-12-12-frozen-frame-directional.md). For fixed normalized features w with ||w||<=1, Y=r w, D=E ww', A=E YY', validate ell I<=D and u>=||A|| via scalar Rayleigh quotient KL inference. Delta<=||E Y||²/ell. Fixed true mean direction gives ||E Y||<=||mean Y||+sqrt(2u t)+2t/3 with t=log(1/eta)/n. Risk-localized empirical projection uses normalized optimum h with E h²=1, E r²h²<=u/ell, h²<=1/ell. Use independent training frame, union over confidence events, exact integer spectral verification and rounding allowance. Scalar MGF proof extends to uniform finite-pool sampling without replacement via Hoeffding comparison; iid Ustat and EB require separate proof. Classical ingredients; independent review pending.

### Shared fixed-optimizer inference and finite-population quadratic functional

[Derivations](../research/notes/2026-12-12-shared-finite-audit.md). Both coordinate norm and empirical projection dominate the same empirical residual moment along the fixed normalized population optimizer, allowing an honest minimum with common geometry and moment events. For uniform SRS of n from P fixed rows, use complement Bernstein when n>P/2. Correct iid pair estimate T by T_f=(P-1)T/P+tau_hat/P, where tau_hat is mean squared vector norm. Finite-population linear and degenerate variance factors are (P-n)/(P-1) and (P-n)(P-n-1)/[(P-2)(P-3)], respectively. Classical decomposition and concentration, independently unreviewed integration. Deterministic subset upper gap <= (n/P)T_emp+(P-n)/P for bounded unit residuals; exact at census up to quantization. Distinct row IDs and frozen target required.

### Paired feasible-anchor action inference

For v0 in V, D=Delta_V(r)-G_r(g)=E Z+Delta_V(r-v0), Z=(r-g)^2-(r-v0)^2. Same exact identity empirically. A lower confidence bound on E Z and upper on E Z plus remainder U give a jointly valid interval with allocated confidence. Feasible anchor membership and training freeze are essential. For h=g-v0, Var(Z)=4E[h² Var(r|X)]+Var(h²-2h(E[r|X]-v0)). For SRS fixed pool use scalar bounded second-moment KL upper plus fixed scalar Bernstein with sample/complement variance factor min(n,P-n)/n², intersect deterministic completion; no iid empirical Bernstein transfer. [Proof and implementation details](../research/notes/2026-12-12-paired-refit-action.md).

### Consolidated functional value and direct-sum / full-pool action theory

[Unified scope](../research/PROJECT_SYNTHESIS.md) distinguishes loss normalization, information regimes, comparator containment and action decisions. [Proof note](../research/notes/2026-12-12-project-wide-audit.md) gives a collision-mixture lower bound Omega(sqrt(k)(A+a A^2)) on disjoint rare-circuit blocks, and joint finite-pool action inference with full covariates, a frozen auxiliary and two fixed-direction concentration events. Exact projection anchor eliminates midpoint auxiliary cross variance proxy; deterministic census exact. Derived/unreviewed, not universal minimax or active-label result.

### Higher-order direct-sum and stratified action bounds

[Derivations](../research/notes/2026-12-12-higher-order-stratified.md): m matched rare-rate moments cancel all within-block laws for at most m visits; total TV bounded by C_m t^(m+1) binom(N,m+1)/k^m, t=1/(a A²), under explicit positivity/amplification constraints. Factorial-count U-stat estimates power moments; overlap variance gives restricted polynomial upper. Known-pool stratified SRS uses C=sum W_j² min(n_j,N_j-n_j)/n_j² E_j ww', independent strata and max W_j/n_j range. Fixed coordinate center controls joint action fluctuation with three total events for interval. Not sequential adaptation or arbitrary unknown geometry.
