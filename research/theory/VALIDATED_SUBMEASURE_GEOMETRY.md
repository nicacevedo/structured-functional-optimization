# Validated submeasure geometry for unrestricted population-gap certification

Research increment, 2026-12-12. Status: derived (not independently proof-reviewed); exploratory synthetic pilots, including actual residuals of trained LightGBM models on known finite synthetic populations. This is not an established original publication result. All results are for frozen squared-loss correction spaces and independent iid audits; no automatic extension to general nonconvex tree discovery or adaptively reused audit outcomes.

## 1. Estimand, dimensions, and information

Let a frozen incumbent f have residual r=Y-f(X), with a known deterministic bound |r|<=M on the deployment population. Let V={theta'phi(X):theta in R^p} for a frozen, possibly redundant feature map. The target is the *unrestricted* comparator gap Delta_P=sup_{v in V} E[2rv-v^2]. With G=E[phi phi'], c=E[r phi], Delta_P=c'G^dagger c. Distinguish p (nominal feature count), d_allow (rank over declared allowable support), d_P (population positive-support rank), d_n (sample rank), and d_S (rank of a selected pilot row span). These need not agree. Structural A is calculated over a specified allowable support, not necessarily the observed support. The lower-bound distribution class in INTERPOLATION_AMPLIFICATION.md permits concentrated circuit-supported distributions. Never infer a valid upper A from sampled bases.

All population assertions concern P, not an empirical optimum, and not the gap over all possible future trees. Freeze training model and dictionary before the audit. Independently draw m0 unlabeled pilot covariates, m unlabeled geometry-validation covariates, and n>=2 labeled audit observations from P. They are additional to training. A selected reference may depend on the pilot; an audit-independent selection step may also depend on the geometry-validation covariates, with appropriate simultaneous design confidence. The labeled inference stage must be independent of design selection. A known residual bound is essential; do not substitute an observed max for it.

## 2. Deterministic submeasure principle, including exact relaxation defect

For any measurable 0<=alpha(X)<=1 define Delta_alpha=sup_{v in V} E[alpha(2rv-v^2)], without normalizing alpha to a probability. Let m_r(X)=E[r|X]. Then

    Delta_P <= Delta_alpha + E[(1-alpha)m_r^2]
            <= Delta_alpha + E[(1-alpha)r^2]
            <= Delta_alpha + M^2 E[1-alpha].

Proof: write 2m_r v-v^2=m_r^2-(m_r-v)^2 and use alpha<=1, then Jensen. Equivalently the pointwise bound 2rv-v^2<=r^2 suffices for the second inequality. Importantly, the target remains Delta_P over all V. The weighted problem is a relaxation, not a projection onto a smaller comparator under P. Delta_alpha alone can exceed Delta_P and is not a lower bound on it.

Let v_alpha be any weighted least-squares optimum, with a finite-risk extension in V (finite bounded tree features suffice). The exact nonnegative relaxation defect is

    D_alpha = Delta_alpha+E[(1-alpha)m_r^2]-Delta_P
            = inf_v E[(m_r-v)^2] - inf_v E[alpha(m_r-v)^2]
            <= E[(1-alpha)(m_r-v_alpha)^2].

For any v in V, D_alpha <= E[(1-alpha)(m_r-v)^2]+Delta_alpha(f+v), where the latter uses r-v as residual. This follows by evaluating the full risk at v and using the weighted gap identity. A frozen independently fitted v provides an observable upper diagnostic through E[(1-alpha)(r-v)^2] and a weighted residual-gap audit (new bound on r-v needed). This is not automatically a tighter primary upper certificate. A tiny omitted probability does NOT imply a tiny relaxation defect: rare circuit cells can force huge corrections or cancel residual moments. The prior impossibility results are consistent with this construction.

## 3. Pilot-frozen leverage control without global A or refinement enumeration

Let S be a pilot-selected row subspace in coefficient coordinates, with orthonormal basis Q_S and H positive definite on S. For rows phi in S let z=H^{-1/2} Q_S'phi and ell=||z||^2. Set alpha=min(1,L/ell) on S for a predetermined L>0 (alpha=1 at ell=0); alpha=0 and z=0 outside S. Then alpha zz' <= L I everywhere. The weighted optimization over all original coefficients equals the weighted optimization in z coordinates: outside S weight is zero and within S every linear functional on S is realized by some original coefficient vector. Neither known population support nor enumerating all joint leaf patterns is needed to define the rule. For a rigorous implementation row membership and matrix inequalities must be certified, not inferred from approximate QR tolerances; the reference scripts use float64 only. Empty S can return the trivial bound (or separately audit E r^2).

Frequency-span variant: take S=span of distinct pilot rows observed at least k times, and H=(1/m0) sum_{i: row count>=k} (Q_S'phi_i)(Q_S'phi_i)'. On S this is positive definite. Each frequent row b with count N_b>=k obeys H >= (N_b/m0) b_S b_S', hence ell_H(b)<=m0/N_b<=m0/k. With L=m0/k, all frequent rows have alpha=1 and the pilot covariance of weighted whitened features is >=I. Unseen rows in S may be retained after clipping, other directions are dropped and charged. Contrast with clipping on the full observed span: merely capping a rare rank-essential row can leave arbitrarily small weighted curvature. The frequency condition guarantees pilot curvature, *not* population curvature. The validation below decides whether curvature has been established.

## 4. Independent geometry validation: an observable spectral sandwich

Conditional on the pilot, D=E[alpha zz'], Dhat=m^{-1} sum alpha_i z_i z_i'. For W=alpha zz', 0<=W<=LI, ||W-D||<=L, E[(W-D)^2]=E[W^2]-D^2<=LD. Self-adjoint matrix Bernstein (Tropp 2012) yields with probability >=1-eta

    ||Dhat-D|| <= sqrt(2 L ||D|| t/m)+2 L t/(3m), t=log(2 d_S/eta).

Let a=2Lt/m, b=2Lt/(3m), s=||Dhat||, u=(sqrt(a)+sqrt(a+4(s+b)))/2, e=sqrt(a)u+b. Since ||D||<=s+sqrt(a||D||)+b on that event, sqrt(||D||)<=u. Therefore D_L=Dhat-e I <= D <= Dhat+e I=D_U. If D_L is not strictly positive definite, return M^2, or use a separately validated alternative; never invert a nonpositive bound. No unknown population leverage bound or global A appears in this test. This is classical matrix concentration plus algebraic inversion, not a claim of original concentration theory. For a reference with actual lambda_min(D)>=l>0 and ||D||<=u0, m of order L u0/l^2 times log(d_S/eta) suffices for a nontrivial additive sandwich, with a linear-in-L/l term when needed; constants/desired relative accuracy matter. This is a design-information cost, not a dimension-free total-sample result.

## 5. Independent residual quadratic audit, localized variance, lost energy

On the validated event, c_alpha=E[alpha r z], Delta_alpha=c_alpha'D^{-1}c_alpha, q=c_alpha'D_L^{-1}c_alpha. C=D_L^{-1/2}D_U D_L^{-1/2}, beta=lambda_max(C). Thus Delta_alpha<=q<=beta Delta_alpha. For Z_i=alpha_i r_i D_L^{-1/2} z_i, conditional on all design data the order-2 estimator T=(||sum Z_i||^2-sum ||Z_i||^2)/(n(n-1)) is unbiased for q. Cov(Z)<=M^2 C since alpha^2<=alpha. The iid Hoeffding decomposition gives

    Var(T)=4 mu_Z'Cov(Z)mu_Z/n + 2 tr(Cov(Z)^2)/(n(n-1))
          <=4 M^2 beta q/n + 2 M^4 tr(C^2)/(n(n-1)).

This holds for arbitrary conditional residual means (including misspecified comparator-optimal residuals), not only the correctly specified null. It does not need repeated labels in each retained cell. With k_delta=(1-delta)/delta, a=4 k_delta M^2 beta/n, b=2 k_delta M^4 tr(C^2)/(n(n-1)), Cantelli inversion yields U_q=T_+ + a/2 + sqrt(a T_+ + a^2/4+b). Coverage conditional on successful true geometry >=1-delta. A realized positive lower matrix is not proof that the confidence event is true; the geometry error probability remains in the total budget.

For W in [0,1], mean w, sample mean z, bounded-variable multiplicative lower-tail concentration gives U_mean=min(1,z+t+sqrt(t^2+2tz)), t=log(1/xi)/N. Use it either on (1-alpha) from validation covariates to bound lost mass, or on (1-alpha)r^2/M^2 from labeled audit to bound lost energy. With both bounds, use their minimum with separately allocated error probabilities. No independence between two labeled statistics is needed for union coverage. Return U=min(M^2,U_q+U_lost). Overall coverage >=1-eta-delta-xi_mass-xi_energy. If only one lost allowance used, its confidence allocation suffices. If alpha=1 identically there is no loss allowance. Conditional on a favorable reference, label resolution near q=0 is order M^2 sqrt(tr(C^2))/n plus the M^2 beta/n term, at fixed confidence; for q>0 add order sqrt(M^2 beta q/n). For a formal power bound allocate a second tail probability gamma to T<=q+sqrt(Var(T)/gamma) and substitute into the monotone U_q formula (and separately control loss-estimation error). This separates geometry validation and labeled cost. It makes no claim of matching minimax total cost or overcoming the exponential circuit lower bounds.

## 6. Geometry selection without multiplying the label confidence penalty

For a finite list of pilot-frozen weight rules, allocate design-error probability across rules so their geometry and mass events hold simultaneously. Select a single rule J using only pilot and unlabeled validation data, e.g. minimize a proxy for width at a prespecified small weighted gap a0 and an upper lost-mass estimate. No accuracy assumption about this proxy is needed for honesty. Conditional on the entire design data, only the selected rule is tested on independent labeled audit data. The label and lost-energy confidence allocations are spent once, not divided by list length. In contrast, taking the minimum of label-dependent certificates generally needs simultaneous label confidence. Reusing labels to select a reference without adjustment is invalid. A design proxy cannot identify residual cancellation on its own; a misspecified null with a rare influential circuit can make the selected valid certificate vacuous. Selection may alternatively use an independent training estimate of loss/relaxation, with no inferential guarantee for the proxy needed. This is a conditional sample-splitting principle, not a claim of new general selection theory.

## 7. Connection to the earlier task-family and constrained-representation theory

Derived extension, not numerically tested here. Let psi be a vector response with ||psi||_2<=M. For fixed V define the task-capture matrix H_P=E[phi psi']' G^dagger E[phi psi']. For a scalar task lambda, its projected energy is lambda'H_P lambda. The deterministic submeasure inequality for every lambda gives the Loewner bound

    H_P <= H_alpha + E[(1-alpha) psi psi'].

Use the same validated D_L,D_U for all tasks. Write Z_i=alpha_i D_L^{-1/2}z_i psi_i' (d_S by task dimension), B=E Z_i and Q=B'B, so H_alpha<=Q<=beta H_alpha. The symmetric matrix U-statistic Tmat=[(sum Z_i)'(sum Z_i)-sum Z_i'Z_i]/[n(n-1)] estimates Q unbiasedly. Frobenius Hoeffding decomposition yields

    E||Tmat-Q||_F^2 <=4 M^2 beta tr(Q)/n +2 M^4 tr(C^2)/(n(n-1)).

Indeed first-order kernel sym(B'(Z_i-B)) has squared Frobenius expectation <=tr(B' E[(Z_i-B)(Z_i-B)'] B)<=M^2 beta tr(Q); second-order term sym((Z_i-B)'(Z_j-B)) has squared Frobenius expectation <=tr(S_Z^2)<=M^4 tr(C^2). Since tr(H_alpha)<=E alpha||psi||^2<=M^2, tr(Q)<=beta M^2. Thus with probability >=1-delta, Q<=Tmat+I sqrt((4 M^4 beta^2/n+2 M^4 tr(C^2)/(n(n-1)))/delta). Bound the lost matrix above by an independently valid upper bound on E[(1-alpha)||psi||^2] times I, or a direct matrix confidence bound. This yields one simultaneous upper bound across all scalar task directions, subject to the vector norm bound (which may grow with task count). It is not a claim of task-dimension-free sample complexity under coordinatewise-only bounds.

For a *lower* matrix on H_P, independently fit a vector function v with each component in V. Then H_P>=E[psi v'+v psi'-v v'] by the scalar projection identity for every lambda. Audit this matrix under P. Do not use H_alpha as a lower bound for H_P: changing measure can break cancellation. This upper/lower pair can certify represented moment capture and feed the earlier stable coarse-space and constrained-task results. Additional validation is needed for relative capture when denominators are small and for population feasibility. See STABLE_MOMENT_APPROXIMATION.md, LEARNABLE_MOMENT_GEOMETRY.md, TASK_FAMILIES_AND_CERTIFIABILITY.md. This is an untested connection, not a new tested algorithm.

For a frozen path with all incumbents in the same affine space f0+V, Delta_P(f_j)=Delta_P(f_a)+R_P(f_j)-R_P(f_a) under squared loss. A validated weighted geometry can also be reused for arbitrary frozen residual tasks with appropriate simultaneous inference; path transport and cached sufficient statistics remain computational support, not an independent statistical gain. Use separate confidence for path selection. For action families V_j, compare independently achieved candidate gain lower bounds L_j to oracle-gap upper bounds U_j; L_j/cost_j>max_{k!=j} U_k/cost_k certifies a best gain-per-cost decision within declared families and validated costs. Stopping for each local family does not certify its joint span; audit the union or joint comparator explicitly. This reconnects to the original optimization and representation program without claiming global boosting optimality.

## 8. Evidence and limitations

See ../notes/2026-12-12-integrated-geometry.md. Sources and CSVs are in ../../experiments/. The key results are classical ingredients assembled into a distribution-specific unrestricted upper certificate; empirical advantages are conditional on the tested designs. Known-geometry learnability estimation, semi-supervised quadratic functionals (Kong & Valiant; Cai & Guo), empirical likelihood for optimal values (Lam; Duchi, Glynn & Namkoong), weighted projections/circuit imbalance, matrix concentration, and robust covariance/leveraged sampling are direct prior-art threats. A targeted review is not an exhaustive theorem-level novelty audit. Do not claim independent originality or production reliability. The primary unresolved question is whether one can adapt reference selection to the *residual cancellation* that controls the relaxation defect without spending as many labels as learning the optimal correction, and improve geometry bounds and quadratic concentration at charged total cost.
