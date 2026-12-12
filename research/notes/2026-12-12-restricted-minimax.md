# Restricted direct-sum circuit certification: matching sample-complexity exponents

2026-12-12. Derived, independently unreviewed. Local draft only; not a claim of novelty, acceptance, full minimax characterization or publication readiness. Baseline: `research/population-gap-geometry-2026-12-11`, `research/notes/2026-12-12-higher-order-stratified.md` (C163–C164). No repository mutation.

## 1. Model and result

Use k disjoint copies of the known circuit construction, equiprobable blocks, known conditional residuals, IID observations of block and cell (and optionally label). Conditional on block j, the distinguished-cell probability p_j lies in [A^-4, B/A²], with ordinary cells having fixed relative probabilities. The circuit has amplification A, and the target is the average of F_A(p)=(1-p)^2/[1+(A²-1)p]. The distribution of residual conditional on cell is fixed and known. This is a passive total-observation problem, not a label-only or active-query problem. Let B>0 be fixed, with interval nonempty and p_max<1. Audit a=1/4 versus b=1/2, requiring honesty P(U>=Delta)>=1-delta and useful certification P(U<=b)>=1-gamma for Delta<=a, with delta+gamma<1 fixed. Return 1 on failure to certify; 0<=Delta<=1.

**Derived restricted-family result:** For B in {8,16,32,64,128}, the minimax passive sample requirement is Theta(A² k^(1-1/q)), for q respectively {2,3,4,6,8}, for all sufficiently large k and A along the realizable circuit sequence. Constants and thresholds may depend on B, delta and gamma. The same exponent holds for A=637 with fixed-A constants. No assertion for arbitrary B, arbitrary residual laws, unknown block structure, or general ensembles. The result is an application of classical approximation and moment matching; original contribution status remains open.

## 2. Exact approximation

C=A²-1>0. F_A(p)=p/C-2/C-1/C²+(1+1/C)²/(1+Cp). For m>=1 the affine part can be absorbed in a polynomial. Set L=1+C p_min, H=1+C p_max, rho=(sqrt(H)-sqrt(L))/(sqrt(H)+sqrt(L)). The exact uniform approximation error on the declared interval is E_m=(1+1/C)²(1/L-1/H)rho^m/2. This follows from the classical reciprocal absolute minimax formula, e.g. Plonka and Tasche (2026), Theorem 3.4. For degree zero, use half the range of F_A (monotonically decreasing on [0,1]).

For any m, two probability measures with equal moments through m have a difference in F_A expectation of at most 2E_m. Conversely the maximum difference is exactly 2E_m by uniform approximation duality (signed measure annihilating degree-m polynomials, Jordan components normalized; constant annihilation ensures equal masses). The maximum separation alone does not ensure specified low and high thresholds are straddled. Hence the constrained witness checks below are necessary.

## 3. Lower bound and exact witnesses

For integer m=q-1, suppose there are two measures on the p interval, with matching moments up to m, whose F_A means satisfy strict inequalities low<a and high>b. Draw p_j IID from either prior. The average gap concentrates around its prior expectation by Hoeffding (F_A in [0,1]), so low and high hypotheses hold with probability approaching one exponentially in k. Conditional on t_j block visits, the observation law in block j is a mixture of M(p)^tensor t_j, where M(p)=(1-p)M0+p M1 is the single observation law within the block, including residuals. Its Taylor coefficients up to m cancel under the two priors. The remainder bound in the preceding repository note yields TV <= 2^(m+1) binom(t_j,m+1) p_max^(m+1) (a loose constant is sufficient). Conditional product TV is bounded by sum, then averaging over uniform block assignments gives TV <= 2^(m+1) binom(N,m+1) p_max^(m+1)/k^m. Testing with event U<=b requires TV >= 1-delta-gamma-o(1), by honesty when Delta>b and power when Delta<=a. Thus N=Omega(k^(m/(m+1))/p_max)=Omega_B(A² k^(1-1/q)). This is valid with known support, means, and block probabilities; label access reveals no additional information conditional on observed cell.

The files `exact_witnesses.json` and `verify_witnesses.py` give exact rational witnesses. Grid LP was used only to find candidate supports; nodes and free weights were rounded, then exact rational linear algebra solved the equal-moment equations. The independent stdlib checker verifies positive weights, normalization, interval support, moment equality, strict hypothesis inequalities, and an exact rational upper bound on E_q<1/8. At A=637 the witnesses have m=1,2,3,5,7 and are strictly feasible. A=637 is realized by the previous three-partition circuit with index 8, rank 24. For any A use the same normalized coordinates z=(p-A^-4)/(B/A²-A^-4) and weights. Moment equality persists under the affine transformation, and F_A(p(z)) converges uniformly to 1/(1+Bz) for fixed B as A increases. Exact rational checks of the limiting expectations and E_q show strict slack, so continuity implies the same conclusions for all sufficiently large A, with uniform margins. This does not establish an explicit minimum A threshold for every B.

## 4. Upper bound

For x_j=p_j/p_max in [0,1], choose degree-q polynomial P approximating f(x)=F_A(p_max x) on [p_min/p_max,1] with error E_q<1/8. For the j-th power (using h to avoid conflict with block index), define
Mhat_h=k^(h-1) sum_{block b} binom(C_b,h)/(binom(N,h) p_max^h),
where C_b counts distinguished observations in block b. E Mhat_h=mean x_b^h. For shared indices ell>=1, the joint kernel expectation is k^(ell-1) mean x_b^(2h-ell)/p_max^ell. Disjoint covariance is zero. Consequently Var(Mhat_h) is bounded by sum_{ell=1}^h [binom(h,ell) binom(N-h,h-ell)/binom(N,h)] k^(ell-1)/p_max^ell. For N>=2q and N>=K k^(1-1/q)/p_max, each term is O_q(K^-ell k^(ell/q-1))<=O_q(K^-ell). With fixed q, bounded polynomial coefficients, and fixed positive approximation slack, Chebyshev plus union controls the estimation error of the polynomial expectation within 1/8-E_q, with confidence >=1-min(delta,gamma). For a uniform-in-large-A bound, coefficients of the best approximation can be bounded uniformly: its sup norm on [p_min/p_max,1] is <=1+E_q, the interval contains [1/2,1] for large A, and fixed-dimensional Vandermonde inversion on q+1 distinct points in [1/2,1] bounds coefficients. A fixed limiting approximant with strict slack is an alternative.

Return U=b if estimated gap <=(a+b)/2, otherwise 1. With strict error <(b-a)/2, this is honest and useful under the specified hypotheses. Upper and lower match in k and A for the verified regimes. This is an existence/rate result, not a practical finite-constant estimator or production numerical certificate. Factorial-moment coefficients may be huge, and the constants may be prohibitive.

## 5. General criterion and remaining gap

For fixed p interval and thresholds define the compact convex moment images of probability measures satisfying E F<=a and E F>=b. If their degree-q moment images are disjoint, strict hyperplane separation gives a polynomial test with a positive margin; the same factorial-count estimator yields the q-degree upper rate. If degree-(q-1) images intersect via priors with strict hypothesis inequalities, the matching lower rate follows. If intersection exists only on a threshold boundary the concentration argument does not suffice; do not assert exact characterization without resolving that case. E_q<(b-a)/2 is an easily certified sufficient condition for disjointness, not a necessary condition. A constrained dual polynomial separator may improve it. B=4 and B=256 grid diagnostics do not yield matching proof by the tested sufficient criteria, and are intentionally not included in the theorem. No general d,A,s minimax equality, no uniform growing-degree analysis, no known-geometry extension.

## 6. Evidence and limitations

`check_approximation.py` executed 105 configurations (seven B values, degrees 1–15), solving a grid minimax LP and a constrained moment LP each. Grid size 2001; max absolute approximation formula/grid discrepancy 3.58e-6, max relative discrepancy 11.4% at very small error ~2.15e-7, max moment constraint residual 4.31e-12. Grid LP alone cannot certify continuous approximation error or exact matching. `exact_witnesses.py` reconstructed five pairs; `verify_witnesses.py` checked five finite-A and five limiting cases entirely with rational arithmetic. No Monte Carlo coverage, estimator power, wall time or external-data replication conducted. These are sanity checks and exact algebraic certificates, not independent peer review.

## 7. Closest literature and attribution

- Plonka & Tasche, Fast computation of best approximation polynomials for the reciprocal function, Numerical Algorithms (2026), https://doi.org/10.1007/s11075-026-02364-1. Inspected Theorem 3.4 and displayed error formula, directly used.
- Kraus, Vassilevski & Zikatanov, Polynomial of best uniform approximation to x^-1 and smoothing in two-level methods, https://arxiv.org/abs/1002.1859. Metadata/abstract checked; classical approximation precedent, not independent theorem audit.
- Wu & Yang, Minimax rates of entropy estimation on large alphabets via best polynomial approximation, https://arxiv.org/abs/1407.0381; Jiao et al., https://pmc.ncbi.nlm.nih.gov/articles/PMC5786426/. Abstract and relevant duality discussion checked; moment matching and polynomial estimation established methods.
- Kong & Valiant, Estimating Learnability in the Sublinear Data Regime, https://proceedings.neurips.cc/paper/2018/hash/8bd39eae38511daad6152e84545e504d-Abstract.html. Abstract checked; known covariance and unknown covariance under additional model assumptions. A full theorem-level comparison is required before claiming novelty.

## 8. Decision and proposed claim entries (not committed)

C168: reciprocal reduction and exact E_m formula, classical approximation applied to circuit gap. Derived/unreviewed integration.
C169: five matching restricted passive exponents at fixed tolerance, exact rational witnesses, fixed B and large A,k (and A=637). Derived/unreviewed; no claim of general minimax equality.
C170: compact moment-set separation criterion, strict-boundary caveat. Derived/unreviewed.
Proceed with independent proof review, constrained polynomial separation for arbitrary B and boundary regimes, and theorem-level novelty comparison. Do not expand benchmark suite before those gates. No change to G1.

**Archival update:** Added to the scoped research branch at the owner's request to maintain research records. Statements about local-only status describe the original increment. No independent proof review or publication readiness. See [consolidation audit](2026-12-12-consolidated-certification-frontier.md) for replay and revised scope. Original raw verification artifacts remain in the conversation archives.

