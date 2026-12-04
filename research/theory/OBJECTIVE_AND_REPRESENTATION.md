# Objective geometry, representation and learning dynamics

Derived notes from preceding reviews; classical ingredients, independent review and novelty audit pending. Not a manuscript.

## Direct rank-one covariance objective
Using empirical inner product <u,v>_n=u^Tv/n, c=y-mean(y)1, T=||c||_n^2, consider J_rho(f)=||f-y||_n^2/2 + rho <f-y,c>_n^2/2. Penalty scaling may differ by a factor of two from [motivating paper](https://arxiv.org/abs/2611.27009). At centered constant initialization grad_n J_rho=(1+rho T) grad_n J_0. Scale-invariant first-order tree oracle chooses same first partition, yet diagonal-curvature steps can be larger. Faster progress may be step amplification rather than improved structure.

For a fixed linear space V containing constants, ordinary least squares prediction P_V y has error N=||P_V y-y||_n^2. Let p=P_V c, A=||p||_n^2=T-N, e0=P_V y-y. Any centered adjustment d in V gives squared error N+||d||_n^2 and moment -N+<d,p>_n. Minimize over d: d=rho N p/(1+rho A), also valid for p=0. Hence

    V_rho(V)=N(1+rho T)/(2[1+rho(T-N)]).

Derivative in N is (1+rho T)^2/[2(1+rho(T-N))^2]>0, so ordering and ties of fully optimized admissible subspaces are unchanged for all rho>=0. Applies to fixed tree partitions and fully corrective tree structure collections at fixed budget with unrestricted coefficients, intercept, no separate coefficient penalty or other restrictions. It does NOT imply identical stagewise structures or validation performance. Cheap post-hoc rescaling is an essential baseline. Fixed-space result builds on existing paper; extension elementary, not novelty by itself.

General question: when do optimized values R_rho*(V)=phi_rho(R_0*(V)) with strictly increasing phi hold across a family? Distinguish representation-preserving, representation-changing, and trajectory-changing modifications. Seek converse, approximate invariance and limits under regularization, constraints and other losses.

## Surrogate and population estimands
Surrogate J= sum_i (1+rho c_i^2)(f_i-y_i)^2/2 is weighted squared error, generally can alter model ordering. For positive outcome-dependent w(Y) and suitable moments, minimizer E[wY|X]/E[w|X], differs from conditional mean by Cov(w(Y),Y|X)/E[w|X]. This is a changed estimand, not necessarily acceleration. For H=I+rho cc^T/n, the diagonal D_major=I+rho diag(c_i^2) majorizes H by Cauchy–Schwarz; keeping Direct gradient with this curvature is not Surrogate training.

## Learner-relative geometry
A normalized rank-one positive update to identity worsens Euclidean condition number to 1+rho (n>=2). But for fixed SPD smoother S in f_{t+1}=f_t-eta S grad J, the relevant spectrum is S^(1/2) H S^(1/2). Example S=diag(.01,1): curvature aligned to slow direction improves effective condition until balance; aligned to fast direction worsens it. This is fixed-smoother theory, not an adaptive tree theorem.

For exact quadratic F(f)-F*=||e||_H^2/2, exact subspace correction removes P_V^H e; with shrinkage eta in (0,2), relative contraction is 1-eta(2-eta) Theta^2 where Theta^2=||P_V^H e||_H^2/||e||_H^2. Product gives bound exp(-sum eta(2-eta)Theta^2). Use correct optimum within attainable span. Superlinear objective convergence with unit steps requires Theta^2->1, not guaranteed by shallow trees. This is standard projection geometry; new work must improve attainable alignment at bounded cost.

## Curvature can reverse structural decisions
Let d1,d2 orthonormal balanced contrasts on four observations, H=I+8 d1 d1^T, g=2d1+d2, diag H=3I. Diagonal gain estimates 2/3 and 1/6; true gains 2/9 and 1/2. Diagonal picks d1, exact picks d2; approximate full Newton step along d1 increases Q. Exact refit after choosing the wrong structure cannot recover discarded directions. Need meaningful non-outcome-aligned coupling tests, not only special Direct invariance.

## Auxiliary proposals and broader statistical theory
Use F+rho P only to propose a candidate, then accept using actual primary F improvement. Exact primary oracle cannot be beaten over the same candidate family in one-step gain; approximate search, limited budgets and multistep effects are possible mechanisms. Compare equal compute and line search; continuation and auxiliary-gradient research are precedent.

Other branches: information limits of behavioral constraints via conditional expectation operator Tf=E[f(X)|Y], singular values and finite sample instability; certified functional simplicity via lower bounds on fidelity–complexity frontier (not failure of greedy search); reduced shared spaces across related objectives; adaptive convexification for sparse learning (parallel idea, not current focus). Study prior art in inverse problems, calibration, Rashomon sets and optimal trees.

## Earlier implementation audit (not reproduced this turn)
Prior inspection of [soft-constrained boosting code](https://raw.githubusercontent.com/nicacevedo/soft-vertical-equity-constrained-mass-appraisal/main/soft_constrained_models/boosting_models.py) indicated an older diagnostic mixing mean MSE with sum-scaled covariance penalty: supplied derivatives in difference mode corresponded to sum e_i^2+rho n C^2/2, while printed diagnostic used mean e_i^2+rho n C^2/2. Check exact code version and scaling before interpreting historical traces; not proof fitted objective was wrong. Small gradient clipping and initialization differences were also noted. [Quick tests](https://github.com/nicacevedo/soft-vertical-equity-constrained-mass-appraisal) and [earlier repo](https://github.com/nicacevedo/fairness-for-regressivity-taxation) do not establish accelerated convergence; historical traces not recovered. No private draft/data reproduced here.

## Discriminating experiments
Compare ordinary learning rates, Direct diagonal vs majorizer vs exact refit vs exact split, matched objective line search, Surrogate, fully corrective and post-hoc rescaling; control initialization, objective normalization, effective update magnitude, leaf regularization, sample split, and time. Report true objective/gap, unpenalized training and validation risk, diagnostics, model complexity, split agreement and predicted/actual gain. Compare optimization on same objective; changed targets are statistical comparisons. Explore fixed smoother vs adaptive discontinuous oracle, spectral filters, infinitesimal dynamics, signal/noise. Do not infer generalization from faster convergence.
