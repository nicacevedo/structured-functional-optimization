# Factorized verification and fixed-frame leverage transfer — 2026-12-12

Continuation at 826d2c506d6408d0026b3f3eb218fb49787c8377. Exploratory, independently unreviewed. No G1 pass, production verification or external deployment advantage.

## Exact factorized computation

For integer numerator K=diag(d)+W W^T and verified denominator h, compute z^T K z=sum d_i z_i^2+||W^T z||^2 and diag K=d+row squared norms. For diagonal A,C, tr(A K C K)=sum A_ii C_ii(d_i^2+2d_i||W_i||^2)+tr[(W^T A W)(W^T C W)]. Divide by appropriate powers of h and retain the existing exact debiasing and confidence inversion. This preserves the original verified operator, including conservative fallback. Arithmetic O(s d^2), storage O(s d+d^2+s); bit complexity and verification preparation separate. Classical algebra.

60 exact paired tests, all four statistics equal; 50 verified proposals, 10 deliberately rejected. Dense reference timed out at 53 cases, resumed remaining 7 using deterministic RNG and checkpoint keys. Successful median isolated speedup at s=1024,d=8 is 53.28x, d=32 16.32x; at s=128,d=64 factor slower (0.88x). Operator entries 1,048,576 vs 9,216 at s1024,d8; not measured peak memory or end-to-end speed.

## Fixed-frame leverage transfer

Complete independent frozen frame phi has known global ||phi||^2<=L. Let G=E phi phi^T. For fixed population minimum eigenvector u, sample minimum eigenvalue <= empirical u-Rayleigh mean in [0,L]. Exact integer Gershgorin lower empirical eigenvalue and conservative scalar KL inversion validate ell<=lambda_min(G). Return trivial bound if ell<=0. k=L/ell upper bounds leverage. No observed-only global norm or rank assumption.

For q=Delta_V>0, normalized population optimal correction h=v*/sqrt(q) has E h^2=1 and E mu h=sqrt(q), |h|^2<=true k0=L/lambda_min(G). With pooled M=n+m covariates and t=log(1/eta)/M, fixed-direction scalar Bernstein gives P_M h^2<=1+sqrt(2(k0-1)t)+(k0-1)t/3 and sqrt(q)<=P_M mu h+sqrt(2 k0 E r^2 t)+(sqrt(k0)+1)t/3. Empirical Cauchy-Schwarz P_M mu h<=sqrt(J_M P_M h^2) where J_M is the pooled empirical-design optimum using true cell means. Substitute confidence upper k>=k0, R>=E r^2, U_J>=J_M:

sqrt(q)<=sqrt(U_J [1+sqrt(2(k-1)t)+(k-1)t/3])+sqrt(2 k R t)+(sqrt(k)+1)t/3.

q=0 trivial. To bound J_M, choose a<=pooled empirical weights, a=0 for N<2; apply verified projection with q_ref=a, use existing conditional exponential quadratic estimator, charge 1-sum a. This is an empirical target, NOT lower population weights. Upper failure epsilon split epsilon/2 conditional, epsilon/8 each geometry, risk, norm, moment. True fixed population directions and parameters used before substituting random confidence upper bounds; union bound permits reuse of pooled data. Quantization correction via previous projection norm contraction. Added 10 passing input/fallback checks after simulations; no inferential formula changed.

## Evidence

720 new audits on same six frozen binary stump models as previous action experiment, 6 budgets x20/model, joint .95 U_existing and L_candidate with .025 each. Median U previous pooled vs leverage: n4096,m0 .07530/.05437; 4096,16384 .04822/.03582; 8192,0 .04942/.02750; 8192,32768 .02998/.01869; 16384,0 .03323/.01466; 16384,65536 .01928/.01024. Strict U<=.025 and L>=.05: new 120/120 at 8192+32768 and 16384+0, previous 0/120. At 4096+0 relative L>U 69/120 vs0. At 8192+0 strict 8/120 vs0. All joint observations covered. 4320 records include coarse SAA b256,1024, not a strong enough baseline.

Stronger paired SAA: Mak, Morton & Wood (1999) https://doi.org/10.1016/S0167-6377(98)00054-6; Maurer & Pontil (2009) https://arxiv.org/abs/0907.3740. Independent blocks empirical unrestricted optimum T_b and same-block fixed candidate gain G_b, E[T_b-G_b]>=Delta-G. Candidate outside V can yield negative contrast. Conditional-debiased variant uses repeated-cell projection, distinct-pair diagonal and singleton r^2, clips T at zero; expected upper empirical-design optimum, T<=empirical mean r^2. Both contrast ranges [-max(2rg-g^2),max((r-g)^2)] use frozen support bounds, not observed extremes. KL and empirical Bernstein; 8 block sizes 8 through1024, raw/debiased, both tails =32 fixed methods, honest grid allocates .05/32. Conservative quantization allowance. Float64 prototype, not exact numerical certificate. 360 additional audits, same draws all methods, 12600 records. At 4096 labels no unlabeled, best fixed SAA median contrast .04102, no separation; leverage -.00424,35/60. At 8192,0 best fixed raw EB b32 -.000755,34/60, honest grid none, leverage and pooled all60. At 16384,0 fixed debiased EB b64 -.02461 all60, honest grid -.000476 32/60; leverage -.05704 all60, pooled -.03843 all60. This is positive evidence for stronger SAA; relative-only comparison is not a strict stopping/expansion certificate. No universal SAA defeat.

1800 adverse geometry audits (4 binary population designs correlation 0,.8,.999,1; 3 residual mean scenarios, 3 budgets,50 repeats), 3600 records. At largest budget (16384,65536), uniform interaction null leverage .00890 vs pooled .01829; corr .8 .01658/.01700; rare and singular 1/.01061 and1/.00942. Rare/singular all900 fail validation. Positive gap .20 uniform largest leverage .25545 vs pooled .23001. All scored covered, zero false <=.05. No universal dominance.

30 actual public half holdouts (five bundled datasets, three seeds,8 or32 stumps). Frozen exact signed split-signature frame, global L=dimension. Only2/30 validations pass (fair 8-stump, k157.91,180.93), both worse than pooled (.38051/.06830 and .40881/.06602). No leverage U<.05. No known population truth, no coverage claim. Initial loader import error fixed before any recorded results. No larger external data accessed.

Total 2880 new scored audit draws, 20520 method records, all observed covered; 30 unscored public audits x3 methods; 60 exact factor pairs, 10 input checks. Models reused from prior synthetic action experiments, no independent model-population confirmation. Full local archive factorized_leverage_benchmark.zip SHA256 a5624908c3c22971897e5b68861f4c0f89136c3b541fe9130315aaaede02aaf1 includes executed scripts, raw data, compact summaries and manifest. Bulk Git upload blocked, so this compact research record is committed separately; do not claim full artifact upload until verified.

## Decisions

Shape-selected factor arithmetic, sparse span verification and actual full runtime/peak memory next. Fixed-frame leverage specialized only, support-free pooled fallback with joint confidence; training-frozen preconditioning with proven global norm, risk-localized transfer. Mandatory stronger paired SAA EB baseline, fixed/grid distinction. Real deployment and large representative natural-defect holdouts, independent proof and implementation audit, predeclared costs/thresholds remain blockers. No G1 pass.
