# Regularized quadratic splits via a shared dual state

2026-12-03 — derived, internally reviewed, classical ingredients; no novelty claim. Extends STRUCTURED_SPLIT_SEARCH.md. Let D positive diagonal, H=D+UU^T, fixed quadratic within a tree, q columns in U. For a nonempty leaf j write s_j=sum D_ii+lambda>0, G_j=sum g_i, a_j=sum U_i (column), lambda>=0. Objective Q_B(w)=sum_j (s_j w_j²/2+G_j w_j)+||sum_j a_j w_j||²/2. No leaf-count penalty unless explicitly included.

## Derivation
Fenchel representation of squared norm gives dual
    d_B(t)=-||t||²/2-sum_j (G_j+a_j^T t)²/(2s_j).
Strict concavity and primal coercivity ensure attained optimum and equality. K=I+sum a_j a_j^T/s_j, t=-K^-1 sum a_j G_j/s_j. At t=t_B*, for replacing P by L,R, u_j=G_j+a_j^T t. Define
    ub=(u_L²/s_L+u_R²/s_R-u_P²/s_P)/2
    delta=a_L u_L/s_L+a_R u_R/s_R-a_P u_P/s_P.
The refined dual at t equals d_B(t)-ub; its gradient is -delta; negative Hessian is K'=K-a_P a_P^T/s_P+a_L a_L^T/s_L+a_R a_R^T/s_R. Completing square shows exact refined dual optimum =d_B(t)-ub+delta^T K'^-1 delta/2. Thus exact gain is ub-delta^T K'^-1 delta/2. ub is an upper bound. New multiplier t'=t-K'^-1 delta. This applies even when leaf-weight regularization destroys nesting and gain can be negative. Additional leaf-count penalty subtracts incremental charge from both bound and gain. A practical algorithm must stop if no positive penalized gain, unless intentionally forcing a budget.

Remove the parent contribution, leaving K0=I+sum unchanged positive terms, then add two rank-one terms. With M=K0^-1 and T=[a_L/sqrt(s_L),a_R/sqrt(s_R)], K'^-1=M-M T(I+T^T M T)^-1 T^T M. Compute vectorized 2x2 corrections; O(q²) per candidate after O(q³) factor per parent (can update factors). For lambda=0 use the simpler exact normalized contrast formula from earlier notes, not the more expensive regularized formula as sole baseline. Strong coupling may cause subtraction cancellation; use stable solves and error control/fallback. No floating-point certificate proved.

## Empirical finding
Two pilots in experiments/split_dual_pilot.py and experiments/contrast_pilot.py show exact same chosen sequences as vectorized exhaustive search on 78 paired runs. Vast reduction in correction evaluations did NOT translate to large total speed gains (stronger baseline 0.996–1.090x median across configurations). See research/notes/2026-12-03-reassessment.md. Screening as standalone contribution downgraded, retained as supporting method. Dynamic geometric groups and genuinely nonlinear expensive leaf solves were NOT benchmarked; do not generalize the negative finding to all such settings.
