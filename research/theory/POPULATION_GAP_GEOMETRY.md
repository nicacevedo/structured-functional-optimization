# Population-gap geometry: finite-sample foundations and rare-cycle obstruction

2026-12-11. Status: derived, independently unreviewed; synthetic numerical checks only. No claim of paper-level novelty. This note records the agreed statistical redirection, not a change to earlier evidence.

## Target and experiments

Freeze f and the correction dictionary before the audit. Assume independent observations, r=Y-f(X), |r|<=M, squared loss, and finite-dimensional correction space V. Define Delta_P=sup_{v in V} E_P[2rv-v^2]=||Proj_V E[r|X]||_P^2. No membership f in V or correct specification is needed. Distinguish this additive gap from approximation/Bayes risk and empirical optimization. An honest upper bound U satisfies P(U>=Delta_P)>=1-delta uniformly over the declared class. Useful certification at tolerance b>a requires inf_{Delta<=a} P(U<=b)>=1-gamma; honesty implies sup_{Delta>b} P(U<=b)<=delta. Record labeled, unlabeled, conditional/active sampling access separately. Exact-null and tolerant certification are distinct.

## Two-tree geometry

Two frozen categorical partitions yield a weighted bipartite overlap graph. Reverse the second partition's coefficients to express corrections as signed incidence predictions B theta. Signed residual means mu must be flipped consistently if the edge orientation changes. With weights w, D=diag(w), L=B' D B, c=B' D mu, Delta=c' L^+ c. Rank=V-C, refinement dimension=E, difference E-V+C. For a cycle basis Z in ker(B'), Delta=sum_e w_e mu_e^2 - mu' Z (Z' D^{-1} Z)^{-1} Z' mu on positive support. Forests have no cycle term, so refinement is exact. These are standard weighted projection identities, not new graph algebra.

### Rare-cycle lower bound (derived)

Let d=L be odd, with L path edges and one closing edge forming a bipartite cycle. Path edges each have probability (1-pi)/L and signed mean 1; the closing edge has mass pi and signed mean 0. All labels can be deterministic, bounded by 1; use opposite signs on alternating edges in ordinary bipartite orientation. Both partitions are frozen and the positive support is known. Intrinsic rank L. Projection onto the complement of the one-dimensional cycle yields
Delta_L(pi)=(1-pi)^2/(1-pi+pi L^2).
For pi0=c/L^2 and pi1=L^{-4}, c>0 fixed, the gaps converge to 1/(1+c) and 1, respectively. One-observation TV=|pi0-pi1|. Reveal mu and support to the algorithm; only pi unknown. With N=n+m independent passive covariates (labels supply no extra information), product TV <= 1-(1-|pi0-pi1|)^N by coupling. If b separates the gaps, useful certification under pi0 and honesty under pi1 imply TV>=1-gamma-delta. Therefore N>=log(1/(gamma+delta))/[-log(1-|pi0-pi1|)]=Omega(d^2), for gamma+delta<1. This is a tolerant lower bound, not an exact-null or general minimax theorem. It depends on unrestricted additive corrections; bounded predictions can eliminate this mechanism.

Within this particular known-mu one-parameter family, pi is estimated by its binomial count; Delta_L is decreasing on [0,1]. Evaluating Delta at a one-sided exact Clopper-Pearson lower bound for pi gives honest U. Chernoff concentration gives O(d^2) observations for fixed tolerance strictly above 1/(1+c), fixed power and confidence. Thus Theta(d^2) in this family, not in the full class. At c=9, b=.25, delta=gamma=.05, N=2d^2 gives exact binomial power about .970 for d>=15; sufficient, not optimized.

Exact-null variant: replace closing mean 0 with -1, giving Delta=1-(L+1)^2/[L^2/(1-pi)+1/pi]. At pi0=1/(L+1) gap zero; pi1=L^{-4} gap tends to one. This gives Omega(d) via the same argument, not an upper bound on general exact-null certification.

### Edge insertion (derived classical rank-one update)

Use unnormalized weights and add an edge (b,t,mu_e) whose endpoints already connected. R=b' L^+ b, v=b' L^+ c. Completing the square about an old optimum theta gives new gain
Delta_new=Delta_old+t mu_e^2 - t(mu_e-v)^2/(1+t R).
If endpoints in distinct components, shift their relative potentials to fit exactly, so gain increases by t mu_e^2. Thus low mass alone does not determine sensitivity: inconsistency and effective resistance matter. |v|^2<=R Delta_old. The identity is ordinary weighted least-squares rank-one algebra.

### Stability (derived)

For bounded |mu|<=M, there is an optimum with all vertex potentials in [0,(V-1)M]: in a connected component, a gap >M between consecutive sorted potentials would contradict the normal equations summed over the cut. Shift disconnected components separately to align minima; include isolated vertices. Let D=V-1. All possible bipartite predictions then bounded by DM. For any P,Q over a fixed dictionary with bounded residuals, t=TV(P,Q), |Delta_P-Delta_Q|<=(D+1)^2 M^2 t from the range of the gain evaluated at either optimal representative. The rare-cycle family attains quadratic order in global TV sensitivity. At exact null, E_P[rv]=0 for all v, and Delta_Q=E_Q[rv_Q], so Delta_Q<=2 D M^2 t. More generally a=Delta_P/M^2, q=Delta_Q/M^2 satisfy q<=sqrt(a(q+D^2 t))+2Dt by Cauchy-Schwarz and TV bounds; hence q<=a+2Dt+sqrt(a(D^2+2D)t). This is a modulus bound, not a finite-sample minimax rate.

## General finite-refinement conditional certificate

Let B be any frozen evaluation matrix on s known cells, not necessarily a graph; w their population probabilities, mu their conditional residual means. Let N_e be audit counts. Choose q>=0 using only audit cell assignments and independent unlabeled covariates; q_e=0 if N_e<2; q_e<=tau N_e/n. On an event of probability >=1-eta, q_e<=w_e simultaneously. Then Delta_w<=Delta_q+M^2(1-sum q) because each cell gain <=mu_e^2<=M^2. This does not require population invertibility.

On retained cells H=D_q^{1/2}B(B'D_q B)^+ B'D_q^{1/2} is orthogonal projection, K=D_q^{1/2} H D_q^{1/2}, d_q=rank H. Delta_q=mu'K mu. Let m_e=sum r/N_e, u_e=((sum r)^2-sum r^2)/(N_e(N_e-1)). T=sum_e K_ee u_e + sum_{e!=h} K_eh m_e m_h. Conditional on assignments and unlabeled data, E T=Delta_q, even under misspecification. Write T=r' F r with zero diagonal: between cells F_ij=K_eh/(N_e N_h), within cell off-diagonal F_ij=K_ee/[N_e(N_e-1)]. Conditional errors independent and mean zero. Variance=4 sum_i sigma_i^2(F mu_obs)_i^2 + 2 sum_ij F_ij^2 sigma_i^2 sigma_j^2. Since sigma_i^2<=M^2, ||F mu_obs||^2=sum_e (K mu)_e^2/N_e<=tau Delta_q/n (K D_q^{-1} K=K), and ||F||_F^2<=2 sum_eh K_eh^2/(N_e N_h)<=2 tau^2 d_q/n^2. Therefore Var<=4M^2 tau Delta_q/n+4M^4 tau^2 d_q/n^2. Empty retained support: Delta_q=T=d_q=0.

Cantelli: k=(1-delta)/delta, A=4k M^2 tau/n, C=4k M^4 tau^2 d_q/n^2, z=max(T,0), U_q=z+A/2+sqrt(Az+A^2/4+C). U=min(M^2,U_q+M^2(1-sum q)) covers with probability >=1-eta-delta. For example simultaneous one-sided binomial lower limits with Bonferroni eta/s, q=min(lower limit,N_e/n) for retained cells, tau=1. Valid even if same audit covariates used; labels not used to choose q. Selection over multiple q using outcomes needs simultaneous control or a fresh audit. This construction trades known geometry for explicit mass loss and can be extremely conservative. No general sublinear total-sample claim.

## Prior art and decisions

Closest targeted sources checked via abstracts/metadata: Kong & Valiant (2018), Estimating Learnability in the Sublinear Data Regime, https://arxiv.org/abs/1805.01626 (known geometry and structured unknown covariance; their unknown-covariance model assumptions differ); Jochmans & Weidner (2019), https://doi.org/10.3982/ECTA14605 (network fixed effects, graph Laplacian, degree/connectivity); Spielman & Srivastava (2011), https://doi.org/10.1137/080734029 (effective-resistance sparsification); Robins et al. (2008), https://arxiv.org/abs/0805.3040 (higher-order projection kernels); prior distribution testing and stochastic optimality-gap literature. None of the targeted search results establishes the specific rare-cycle population-gap separation; this is not an exhaustive theorem-level novelty audit. The graph algebra, rank-one update, quadratic variance and two-point argument are classical methods.

Proceed: theorem-level novelty check of rare-cycle bound and localized modulus; measure whether realistic tree overlaps contain long influential cycles; compare bounded corrections separately; seek adaptive directional/edge confidence with charged geometry cost. Park general geometry-free sublinear total-sample claims (refuted), and park lower-weight-envelope method as a primary algorithm if mass penalty dominates. Common-reference paths apply only when comparator optimum is common (same affine span). Retain known-geometry U-stat, original bounded log certificate, and strong statistical baselines. No gate G1 or paper-level novelty passed.

## Numerical verification

See experiments/rare_cycle_verification.py and experiments/conditional_cycle_pilot.py. All synthetic. Independent dense weighted least squares checks: max absolute closed-form error 5.70e-14; 500 random connected weighted graphs, insertion max error 2.78e-15; no range/lower-envelope violations; 500 conditional quadratic moment checks max expectation discrepancy 1.95e-16, max exact variance / derived bound .488. These are sanity checks, not proof. Conditional cycle pilot: 12 configurations x 1000 null datasets; compare median certificate width, not calibrated power or coverage. See CSV. Lower envelope very conservative, mass penalty dominates. No real LightGBM experiments, no independent review, no full prior-art audit.

## Bounded-correction distinction

For the rare-cycle construction with closing mean zero, impose |v_e|<=R on every possible edge, including the closing edge. By symmetry and Jensen, for fixed path sum the optimal path predictions are equal to a; the closing prediction is L a. Thus a*=min(R/L,(1-pi)/(1-pi+pi L^2)) for R>=0, and the bounded gap is (1-pi)(2a*-a*^2)-pi L^2 a*^2. For fixed R it is at most 2R/L in both populations, so the constant-gap separation disappears. This is a different estimand, not a solution to unrestricted certification. More generally bounded corrections have uniformly bounded gain, so standard uniform empirical-process or the original bounded log certificate is an applicable baseline. The unrestricted rare-cycle mechanism requires large implied correction predictions; measuring them on real dictionaries is a key falsification test.

## Explicit next tests (not executed)

1. Compare the new lower bound with exact theorem hypotheses in Kong–Valiant, network fixed-effect regression, regression testing, and stochastic optimality-gap estimation; no original publication claim until review.
2. Freeze real tree dictionaries using training only; measure supported common-refinement size, rare edge mass, effective resistance, cycle inconsistency, maximum implied prediction, and whether actual corrections respect reasonable functional bounds. Use independent covariates for geometry validation.
3. Evaluate known-geometry, independent Gram, conditional reference, bounded log and strong higher-order/statistical competitors at matched estimand, confidence and sampling access. Include rare cycles and near-null alternatives rather than only exact null. Report useful-certification probability and binomial CIs for coverage; account for unlabeled geometry and computation.
4. Study directional/cycle-specific bounds and coarse-space correction only if geometry data show favorable structure; generic worst-case full geometry cannot be assumed cheap. Simultaneous paths and computational reuse remain supporting work.
