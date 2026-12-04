# Perspective equivalence: critical novelty and scope correction

2026-12-03. Derived analytically; independent review pending. A direct consequence of established convex analysis and perspective reformulation, not a new convexification.

## Exact equivalence of the hierarchy bound to a perspective relaxation

Use the finite ancestor-closed support family S of the previous hierarchy note and let P=conv{1_S:S feasible}. Put A in R^(m x q), rows a_i^T. The original minimum is -max_S G(S) for Q(w)=b^T w+||w||²/2+||A^T w||²/2. Consider the relaxation

    min_{z in P, w} b^T w + sum_i w_i²/(2 z_i) + ||A^T w||²/2,

with the closed perspective convention at z_i=0 (0 if w_i=0, +infinity otherwise). For each binary z it equals the original restricted problem, so the convex relaxation is a lower bound. It has an attained finite minimum: z in compact P contained in [0,1]^m, perspective term is lower semicontinuous and bounds ||w||²/2, zero is feasible. Apply Fenchel duality to the last quadratic, whose conjugate is ||t||²/2 and which is finite continuous on all of R^q. The remaining convex function of (w,z) is proper closed; continuity qualification holds. For fixed t,z the minimizer is w_i=-z_i(b_i+a_i^T t) and the minimized expression is -sum z_i(b_i+a_i^T t)²/2. Linear optimization over P is exactly optimization over the support family. Therefore

    relaxation optimum = -min_t [||t||² + max_S sum_{i in S}(b_i+a_i^T t)²]/2 = -U*.

Thus the DP-coordinated hierarchy bound is exactly the diagonal perspective relaxation with the *ideal support polytope*. It is not a stronger relaxation than that formulation. It may be computationally convenient because a linear oracle over P avoids an explicit description, but that efficiency is unmeasured. Compare against perspective conic formulations, rank-one convexification, tree projection/knapsack, and existing Lagrangian methods rather than merely greedy. Rank-one convexification may strengthen this bound; prove any dominance for the actual formulation used rather than assuming it.

Equivalently, the bound optimizes a concave function of convexified additive sufficient statistics: E=sum_S b_i², h=sum_S a_i b_i, K=I+sum_S a_i a_i^T; objective (E-h^T K^-1 h)/2. Applying minimax to mixtures of supports gives the same U*. This explains both the gap counterexample and the q+1 model mixture result. The original discrete problem requires an integral support; a mixture with a larger budget cannot certify the original budget.

## A useful exact limiting regime and a conditional robustness bound

If q=1 and a=alpha b exactly, then G(S)=E_S/[2(1+alpha² E_S)] is strictly increasing in E_S=sum_S b_i². Additive tree DP selects the exact optimum, regardless of coupling strength. This is a version of the earlier Direct penalty invariance, not a novel result. Hence strong aligned coupling alone is NOT a reason to use the dual oracle. The pilot's aligned regime was approximate (b + 0.2 noise), not exact alignment.

For a=alpha b+e, let H0=I+alpha² bb^T and H=I+aa^T. Define u=H0^-1/2 alpha b, v=H0^-1/2 e. Then ||u||<=1, and H0^-1/2 (H-H0) H0^-1/2 =uv^T+vu^T+vv^T. Its operator norm is at most epsilon=2||u||||v||+||v||². If epsilon<1, (1-epsilon)H0<=H<=(1+epsilon)H0. The exact separable energy-maximizing support therefore has true gain at least (1-epsilon)/(1+epsilon) times the optimum for H, by the prior common-point spectral argument. Bound may be vacuous when perturbation is large in the H0 metric; no claim about changing intercept, arbitrary tree search, or generalization. This provides a cheap conditional decision rule for when more expensive selection might be unnecessary, rather than unconditional claims from rank or alignment.

## Updated novelty threats

- [Atamtürk & Gómez, Rank-one Convexification for Sparse Regression (JMLR 2025)](https://jmlr.org/papers/v26/19-159.html): stronger relaxations based on indicator rank-one epigraphs; essential comparator.
- [Atamtürk, Gómez & Han, Sparse and Smooth Signal Estimation (JMLR 2021)](https://jmlr.org/beta/papers/v22/18-745.html): Lagrangian decomposition of structured sparse optimization.
- [Caprara et al., Exact Solution of the Quadratic Knapsack Problem (1999)](https://doi.org/10.1287/ijoc.11.2.125), [Reoptimization in Lagrangian methods](https://www.sciencedirect.com/science/article/pii/S030505481000256X), and [A PTAS for a class of binary non-linear programs with low-rank functions](https://www.sciencedirect.com/science/article/pii/S0167637721001012): strong precedents for relaxation, reoptimization and low-dimensional aggregate optimization. Do not claim these solve our exact problem without checking assumptions.
- [Necessary and Sufficient Conditions for Optimal Decision Trees using Dynamic Programming (2023)](https://arxiv.org/abs/2305.19706) and [Fair and Optimal Decision Trees (2022)](https://proceedings.neurips.cc/paper_files/paper/2022/hash/fe248e22b241ae5a9adf11493c8c12bc-Abstract-Conference.html): separability and nondominated partial solutions; compare explicitly.
- [Factorized Binary Polynomial Optimization](https://doi.org/10.1007/s10107-025-02274-5): fixed-rank structured tractability under its specific factorization assumptions. Check objective sign, rational function and hierarchy conditions before claiming applicability.

These are targeted searches, not a completed theorem/code audit. No numerical implementation of the perspective conic comparator or bound above was run in this increment. Pilot results remain unchanged (180/240 tight bounds, 230/240 recovery; actual lower-upper certificate depends on both). Update research priority: certified budgeted representation construction 7.5–8/10 prospective, not standalone novelty of dual/DP relaxation. Next differentiating question: exploit hierarchy AND coupling to obtain stronger certificates or lower-cost near-best representations beyond known convexifications, or establish practically useful conditional regimes. If the standard perspective/rank-one baselines suffice, park the specialized solver; preserve the broader adaptive approximation agenda.
