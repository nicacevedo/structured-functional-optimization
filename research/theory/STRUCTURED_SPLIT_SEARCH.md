# Structured quadratic split selection and dynamic bounds

Status: derived, internally checked, not independently reviewed or novelty-established. Exact arithmetic. Fixed quadratic model within one tree; positive diagonal D, H=D+UU^T, U in R^{n x q}, nonempty leaves, unrestricted leaf coefficients, no separate changing coefficient penalty. See reproducible synthetic script. A certificate here is for the enumerated next-split candidates only.

## Exact gain
Let Q(d)=g^T d + d^T H d/2, B leaf incidence, w=-(B^T H B)^-1 B^T g, S=B^T D B, V=B^T U, K=I+V^T S^-1 V and t=U^T B w. S positive diagonal. For a split of parent into disjoint L,R, s_L=sum D_ii on L and s_R likewise, define v=(1_L/s_L-1_R/s_R)/sqrt(1/s_L+1/s_R). Then B^T Dv=0, v^T Dv=1 and span([B,v]) is the refined space. Set a=U^T v, b=v^T g. Eliminating existing weights using the Schur complement gives residual numerator v^T(g+HBw)=b+a^T t. Effective curvature is 1+a^T a-a^T V^T(S+VV^T)^-1 V a=1+a^T K^-1 a by Woodbury. Thus

    Delta(v) = (b+a^T t)^2 / [2(1+a^T K^-1 a)].

This accounts for reoptimization of all existing leaf weights. Aggregate D, g, U statistics suffice; rank-one scoring is constant work after aggregation, rank-q scoring O(q^2) with precomputed factor. Separate leaf-count penalty subtracts its increment; a leaf-weight L2 penalty changes upon splitting and requires rederivation. Not a claim that the full tree is optimal.

## Dynamic state
Use a D-orthonormal basis W of the current space. Write C=W^T U and c=W^T g. K=I+C^T C, t=-K^-1 C^T c. Adding normalized D-orthogonal contrast v_s with (b_s,a_s) augments C and c by one row. Hence K'=K+a_s a_s^T and K't'=Kt-a_s b_s. Rearrange:

    t'=t-K'^-1 a_s (b_s+a_s^T t).

Unchanged leaf candidates retain (b,a), while scores depend on only (t,K). Recompute candidates in the split leaf's children. New outer gradients or Hessians invalidate this cache. Factor updates rather than explicit inverse are preferred in production. State update O(q^2) using rank-one factor updates; total cost includes candidate construction, storage O(Mq) for M cached candidates, hierarchy maintenance, leaf recovery and rescoring.

## Group bounds
For candidate statistic z=(b,a) within Euclidean ball centered z_c=(b_c,a_c), radius R, M=K^-1, Cauchy–Schwarz and reverse triangle yield

    N=abs(b_c+a_c^T t)+R sqrt(1+||t||^2)
    L=max(0, ||M^(1/2) a_c||-R ||M^(1/2)||_op)
    Delta <= N^2/[2(1+L^2)].

A group can be skipped at the current state when its upper bound is strictly below a feasible incumbent gain. Hierarchical geometric branch-and-bound is a candidate algorithm; it may still visit every point. No sublinear complexity claimed. Feature-wise clustering, scaling, ball vs box bounds, and tighter ratio bounds require empirical comparison. The center and radius must enclose all group members.

## Stale gain bound
Let theta=a_s^T K^-1 a_s. Since K <= K' <= (1+theta)K, M/(1+theta) <= M' <= M in Loewner order. The new denominator sqrt(1+a^T M' a) is at least the old denominator /sqrt(1+theta) and at least 1. Triangle inequality gives

    sqrt(2 Delta') <= sqrt(1+theta) sqrt(2 Delta) + ||a|| ||t'-t||.

Thus for a group with ||a||<=R_a and old maximum <=G,

    new maximum <= [sqrt(1+theta)sqrt(2G)+R_a ||t'-t||]^2/2.

Bounds can be propagated but loosen; recompute as needed. Exact lazy submodular greedy is not directly valid: H=[[2,1],[1,2]], g=(1,0) in two orthonormal coordinates. Second direction has zero initial gain, then gain 1/12 after first direction optimized. Old gains can increase. This is PSD rank-one coupling over identity.

## Convex aggregate extension
For F(f)=sum_i ell_i(f_i)+h(A^T f-b), convex proper closed terms, define s=A^T f-b, a_j=A^T 1_j, psi_j(w)=sum_{i in leaf j}ell_i(f_i+w). Restricted primal min sum_j psi_j(w_j)+h(s+sum_j a_j w_j). Dual max_p p^T s-h*(p)+sum_j m_j(p), with m_j(p)=inf_w [psi_j(w)+p^T a_j w]. Under strong duality, attained finite parent dual p*, and finite relevant child quantities, the gain of P->L,R is at most m_P(p*)-m_L(p*)-m_R(p*). Proof: evaluate refined dual at p* to lower-bound refined optimum, subtract from exact parent value. A feasible refined w gives lower bound F_parent* - F_refined(w). With inexact parent primal/dual, use upper parent minus lower child for upper gain and lower parent minus upper child for lower gain. Hard constraints require feasibility and qualification; nonlinear losses may lack additive sufficient statistics; infinite bounds provide no pruning. This is classical duality, utility and novelty open.

## Spectral oracle quality
For H positive definite, (1-eps)H <= Htilde <= (1+eps)H, 0<=eps<1, same gradient and common current point, linear candidate spaces. Optimal gain Delta_H(V)=max_{d in V}[-g^T d-d^T H d/2]. By rescaling d and using spectral order, Delta_H/(1+eps)<=Delta_Htilde<=Delta_H/(1-eps). A tau-approximate maximizer of approximate gain has true optimal gain >=tau(1-eps)/(1+eps) times best true gain. This does not guarantee actual decrease of an approximate update without separate control, nor relative accuracy of subtracting independently approximated restricted optimal values. Classical consequence of spectral equivalence.

## Verification and open issues
[Script](../../experiments/verify_structured.py), [results](../notes/2026-12-03-verification.md). Float64 checks are not certified rounding bounds. Need ill-conditioned and regularized cases, outward error margins, tie policy, exact threshold/histogram harness and full timing vs vectorized exhaustive evaluator. Candidate selection is local, not global ensemble optimality. Prior art audit of incremental GLS, orthogonal least squares, dynamic maximum inner product, safe screening, non-submodular lazy greedy remains open. Do not publish novelty claims from these identities alone.
