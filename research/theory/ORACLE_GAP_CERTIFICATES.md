# Oracle gap certificates — consolidated scope and new polynomial reduction
2026-12-04. Internal derivations; classical concentration, pruning and polynomial optimization ingredients. No independent proof review or established novelty. The previous attempted update did not reach main; this note consolidates its central mathematical result and the new extensions. Prior Gaussian experiments reported in conversation were not rerun or recovered in the current benchmark archive.

## Fixed comparator, independent audit
Normalize Y, incumbent f and every comparator g to [-1,1] (for general bound B, divide all by B and multiply risk gap by B²). Condition on training; f, comparator family M and t in (0,1/4) fixed before independent iid audit. Population risk R(g)=E(Y-g)²; gap Delta=R(f)-inf_M R(g). Assume population optimum attained, or take fixed deterministic approximating comparators and a limit. Set D_g=(Y-f)²-(Y-g)² in [-4,4]. For fixed population-optimal g*, mu=E D_g*. Define phi_t(D)=-log(1-t D)/t. Then E exp(t(mu-phi_t(D)))=exp(t mu)(1-t mu)<=1. Independence and Markov yield, at confidence 1-delta,
    Delta <= sup_M mean phi_t(D_g)+log(1/delta)/(nt).
A valid deterministic upper bound on the supremum suffices. Concentration is at one fixed unknown comparator, not simultaneous over M; optimization inflation still depends on class complexity. Selecting t after audit requires a joint confidence argument (not implemented). Repeated/adaptive audits or incumbent updates require fresh data or valid sequential control. Hard constraints need a justified outer feasible comparator relaxation and separate feasibility audit; not established here.

## Sufficient-statistic polynomial envelope
For x=tD, (-log(1-x)-x)/x² = integral_0^1 u/(1-u x) du is increasing on x<1. Therefore
    phi_t(D) <= D+c(t)D²,
    c(t)=(-log(1-4t)-4t)/(16t).
This is the smallest uniform quadratic coefficient on D in [-4,4]. A simpler coefficient a=t/[2(1-4t)] is an upper bound on c(t). At t=.05, a=.03125; at t=.1 c(t)~.06927. Replacing D² by 16(f-g)² gives the coarser shifted-response certificate. Put gamma=16a=8t/(1-4t). For gamma<1,
    D+gamma(f-g)²=(1-gamma)[(Z-f)²-(Z-g)²],
    Z=(Y-gamma f)/(1-gamma),
    Delta <= (1-gamma)[Rhat_Z(f)-L_Z]+(8/gamma+4)log(1/delta)/n,
where L_Z<=inf_M Rhat_Z is a certified lower bound. The previous 16/gamma constant is valid but looser. This improves the confidence term without changing the shifted oracle; t=.05 corresponds to gamma=.5. Both the polynomial and log envelopes use the same confidence event at fixed t.

For a constant candidate leaf value u in [-1,1], write d0=f²-2Yf; D=d0+2Yu-u². Then sum(D+cD²) on a region is a polynomial of degree four with coefficients
    C0=sum(d0+c d0²)
    C1=sum(2Y+4c d0 Y)
    C2=-n_leaf+c sum(4Y²-2d0)
    C3=-4c sum Y
    C4=c n_leaf.
These five coefficients aggregate additively over a fixed hierarchy. If f constant on each terminal cell, counts, sum Y and sum Y² suffice to form them. Otherwise accumulate per observation; no need f to be a pruning of the hierarchy for the statistical result. Only the tested implementations assume piecewise-constant incumbent. Each leaf score is max over bounded u. C4>=0, so the polynomial is convex outside the interval where its quadratic second derivative is negative, concave inside. Global maximizer is an endpoint or a maximizer on this interval. Solve the latter via safeguarded scalar Newton/bisection; its concave tangent is a valid upper bound in exact arithmetic. Numerical root tests are not interval certificates. Direct log leaf objective is also concave for t<=1/8: second derivative numerator = -2+2t[(Y-f)²+(Y-u)²]<=0. Its evaluation generally needs visiting outcomes, not only five coefficients. The polynomial envelope is a cheap approximation to this stronger statistical baseline, not a new concentration inequality. Betting and empirical likelihood literature are direct novelty threats.

## Budgeted pruning and decision equivalence
Fix a full binary hierarchy (frozen independently of audit); family all its prunings with at most k internal split nodes, i.e. k+1 leaves, bounded leaf coefficients. Let p_i be maximized additive score of treating node i as leaf. Split gain w_i=p_left+p_right-p_i>=0; objective p_root+sum_{i in S}w_i for ancestor-closed S. With valid upper leaf scores, telescoping still gives a valid upper and clamping small negative gains to zero only increases it. Exact budget DP is a strong baseline.

Define V(k)=max_{ancestor-closed |S|<=k}sum w_i. For lambda>=0, penalized recurrence
    F_i(lambda)=max(0,w_i-lambda+F_left(lambda)+F_right(lambda))
gives V(k)<=F_root(lambda)+lambda k. One bottom-up pass O(N), repeated chord updates tighten the bound. Any feasible selected support lower-bounds V(k). Ignoring ancestry, sum of k largest nonnegative weights also upper-bounds V(k); choosing lambda as kth largest weight makes the first penalized upper no worse than this top-k bound because unconstrained Lagrangian selection would attain it. No training-derived lambda needed. Inf over lambda is the concave envelope of achievable size/value frontier (standard Lagrangian dual). It need not be exact: chain L, only deepest node has positive gain W, k<L => exact gain zero, optimal dual kW/L. Strong worst-case counterexample. Prior exact pruning and cost-complexity pruning are established; no novelty of these primitives.

Write exact certificate as b+V(k), b includes root score and confidence term in consistent normalized units. If a deterministic upper <=epsilon, certify without exact solve. If a deterministic lower >epsilon, exact certificate cannot certify, but actual population gap might still be <=epsilon. Only in undecided cases need stronger relaxation or exact DP. Simple incumbent-support refit is an important lower bound and must be given to the exact decision baseline. All deterministic bound selections at fixed t need no statistical multiplicity adjustment. No implication that failure to certify justifies more training or establishes suboptimality.

## Earlier boundaries retained
For independent known Gaussian sequence y=theta+sigma Z and orthogonal support T of fitted f, fitted population gap splits exactly into ||f-P_T theta||² plus max_S sum_S theta_i² - sum_T theta_i². This isolates coefficient vs structural regret. At zero signal and complete k-level binary hierarchy, mixture of a single nonzero mu at any of M=2^(k-1)-1 leaves outside incumbent path has chi-square divergence (exp(mu²/sigma²)-1)/M; choosing mu²=sigma² log M prevents reliable honest certification below order sigma² k at fixed high confidence by total variation testing. Classical sparse detection argument; no general minimax novelty. Prior Gaussian certificate pilot not rerun. For nonconvex bounded regression, tied stumps f=X1/2 and g=X2/2 with independent symmetric signs and Y=(X1+X2)/2 are both optimal but squared distance 1/2; fixed positive shifted gamma can leave a nonzero width floor even as n increases. This counterexample remains valid; a variance-dependent envelope also can have positive inflation for distinct equal-risk models. Statistical certificate validity and useful shrinking width are distinct.

## Decision
The integration of bounded-mean concentration, polynomial sufficient statistics and pruning duals produces a materially stronger computational certificate in fixed hierarchical families. Need distinguish cached terminal-index audit from raw feature routing. See benchmark record. No evidence of improved full training time, global arbitrary-tree/boosting optimality, or exact statistical generalization under real-world shift. Closest work: stochastic-programming optimality-gap confidence bounds, betting, empirical likelihood, cost-complexity pruning and exact tree projection. Do not claim novelty until theorem/algorithm-level audit and independent review.
