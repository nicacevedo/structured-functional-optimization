# Stable representation reassessment and exploratory pilots — 2026-12-03

## Prior art reviewed (targeted discovery/abstract and selected passages, not a full theorem/code audit)
- [Golub & Pereyra (1973), variable projection](https://doi.org/10.1137/0710036): eliminate linear nuisance variables.
- [Mixed finite element theory / Fortin operators](https://jschoeberl.github.io/iFEM/mixed/abstractfem.html); Boffi, Brezzi & Fortin (2013), Mixed Finite Element Methods and Applications; [construction of trace-preserving Fortin operators (2026 preprint)](https://arxiv.org/abs/2609.04926). Constraint preservation, right inverse and inf-sup stability are classical, close novelty threats.
- [Reduced basis stability for Stokes (2007)](https://doi.org/10.1016/j.cma.2006.09.019); [stabilized reduced basis (2020)](https://doi.org/10.1016/j.camwa.2020.03.019); [conservative model reduction](https://arxiv.org/abs/1711.11550); [quasi-optimal least squares and ML](https://doi.org/10.1093/imanum/draf051). Supremizer enrichment, preservation of physical constraints, near-best approximation. Must distinguish nonlinear representation cost and statistical noise from fixed-space numerical analysis.
- [Augmented/deflated Krylov](https://arxiv.org/abs/1206.1506); [adaptive h-refinement](https://arxiv.org/abs/1404.0442). Coarse spaces, correction and adaptation.
- [Cartis & Thompson exact tree projection](https://arxiv.org/abs/1304.4570) O(Nk) for their hierarchy; [near-linear approximate tree sparsity](https://doi.org/10.1137/1.9781611974782.145); [restricted strong convexity implies weak submodularity](https://arxiv.org/abs/1612.00804); [structured group selection](https://doi.org/10.1007/s10107-020-01529-7). Strong baseline for ordinary approximation and structural complexity.
- [Combinatorial algorithms for optimal design](https://proceedings.mlr.press/v99/madan19a.html); [E-optimal sensor selection](https://www.sciencedirect.com/science/article/pii/S026322412101188X); [Local Search Framework for Experimental Design](https://doi.org/10.1137/20M1386542); [fixed dimension min eigenvalue](https://www.sciencedirect.com/science/article/pii/S0167637724001226); [c-optimal design](https://doi.org/10.1007/s11222-023-10280-w). Selecting stable coarse representations is a spectral design problem, not generically new.
- [Fair Regression](https://proceedings.mlr.press/v97/agarwal19d.html); [Omnipredictors for Constrained Optimization](https://proceedings.mlr.press/v202/hu23b); [Multicalibrated Regression for Downstream Fairness](https://doi.org/10.1145/3600211.3604683); [Adversarial Estimation of Riesz Representers](https://doi.org/10.1080/01621459.2025.2588833). Closest statistical counterparts for reusable behavior corrections. [Low-rank binary nonlinear PTAS](https://www.sciencedirect.com/science/article/pii/S0167637721001012) and previous perspective/knapsack audit remain relevant. Verify versions/assumptions before formal citation.

## Experiments
All run locally with NumPy 2.3.5, single OpenBLAS thread set by first import script; float64. No runtime or memory measurement, no real dataset, no statistical claims. Fixed complete binary hierarchy of 31 orthonormal coordinates; all feasible supports at selected budgets enumerated independently for reference; DP for additive weights. No actual adaptive feature splits. Scripts in experiments/coarse_pilot.py, target_baseline.py, hard_pilot.py, adaptive_repair.py. Re-run from repository root with python experiments/<script>.py. Seeds and exact metrics in code. Aggregates only, not raw arrays. Strong numerical evidence here is feasibility/sanity, not interval-certified rounding.

### A. Stronger baseline on previous 240 hierarchy problems
Same RNG seed 19, b and a design, 221 supports of size 7, 30 per strength/alignment. Full x*=-b+a(a^T b)/(1+a^T a), exact separable DP on x*² then exact coupled refit. Re-evaluate old gain relative to previous optimum, also objective excess ratios and (E-LB)/E where LB is best Euclidean tail. At most 5% gap by this normalization implies E/LB<=1/.95, not exactly 1.05.
|strength|aligned|median gain/opt|worst gain/opt|exact recovered within 1e-8|relative gap <=.05|
|---:|---|---:|---:|---:|---:|
|.1|no|1|1|30|30|
|.1|yes|1|1|30|30|
|1|no|1|.773721|28|25|
|1|yes|1|.979304|25|0|
|10|no|1|.586469|19|19|
|10|yes|1|.734788|18|17|
|100|no|1|.670117|17|16|
|100|yes|1|.825624|22|18|
Total 189/240 recovered, 155/240 relative gap <=.05. All medians gain and objective error ratio 1. Prior dual pilot recovered 230/240, so retains improvement in difficult instances; no fair time-to-gap comparison yet. Prior separable b² baseline was too weak, especially approximate target alignment. Do not repeat earlier large median gain advantage as evidence against this stronger comparator.

### B. Soft aggregate, coarse space vs same-budget plain target refit
360 cases, seed 122, q=1,2, 3 coupling localization regimes (raw Gaussian q columns, localized adds large first 3 coefficients and .03 diffuse noise, mixed .3 noise, diffuse random), QR orthonormalized, rho=1 or 1000, random y,d, full x*=y-A[rho/(1+rho)(A^T y-d)]. Coarse space C selected by additive trace DP at budget 3. Base k=7; choose best diagonal support of total budget 10 containing C (mandatory-node weight bonus). Compute exact moment-preserving repair and exact soft refit. Compare plain target projection/refit at total 10 and exhaustive optima at 7 and 10; 5,221,1860 supports for 3,7,10 respectively. Actual outputs (median except worst column):
|q|regime|rho|beta²|coarse refit/opt7|coarse refit/opt10|plain/opt10|worst coarse/opt10|strict coarse wins vs plain|
|---:|---|---:|---:|---:|---:|---:|---:|---:|
|1|localized|1|.9743|.7284|1|1|1.078|0|
|1|localized|1000|.9866|.7325|1|1|1.1215|1|
|1|mixed|1|.4774|.7267|1|1|1.2105|0|
|1|mixed|1000|.4940|.7360|1|1|1.1977|2|
|1|diffuse|1|.1526|.7576|1.0033|1|1.1651|2|
|1|diffuse|1000|.1215|.7307|1.0078|1|1.3652|2|
|2|localized|1|.9747|.7360|1|1|1.1488|4|
|2|localized|1000|.9526|.7107|1|1|1.1330|1|
|2|mixed|1|.2245|.7345|1|1|1.1346|0|
|2|mixed|1000|.2830|.7198|1|1|1.3149|2|
|2|diffuse|1|.0444|.7678|1.0077|1|1.3080|0|
|2|diffuse|1000|.0395|.7463|1.0373|1.029|2.4783|6|
Coarse refit beats/equal opt7 in 357/360, but extra 3 nodes charged, so not a fair same-budget superiority claim. Coarse strictly beats same-budget plain in only 20/360. All repair bound checks pass (additive 1e-8), maximum absolute dense chosen-support objective discrepancy 3.55e-15, max moment residual 1.48e-14. For rank 2 diffuse strong coupling the worst same-budget ratio is 2.4783. Thus uniform coarse enrichment is not useful as a generic soft-penalty solver. The theorem's factor can be very loose for diffuse A. Prefer direct x* projection/refit, then inspect certificate.

### C. Hard constraints; fixed coarse support
300 problems, seed 123, q=1,2, exact localized A supported on nodes 3 and (q=2) 4 (zero-based binary heap), near-localized .03 Gaussian noise, diffuse random, all QR orthonormalized. y random, d=.05 random, x*=y+A(d-A^T y). Exact equality A^T w=d. 221 supports size 7, 3434 size 11; coarse budget 4. Exact restricted formula with pseudoinverse rcond=1e-12 and feasibility residual <=1e-9. Exact arithmetic not certified by this tolerance. All 300 coarse choices numerically feasible.
|q|regime|plain feasible /50|median coarse/opt7|median coarse/opt11|median plain/opt11 among feasible|median beta²|strict coarse wins|worst coarse/opt11|
|---:|---|---:|---:|---:|---:|---:|---:|---:|
|1|exact|23|.6319|1|1|1|27|1.1008|
|1|near|50|.7009|1.0232|1|.9794|7|1.7231|
|1|diffuse|50|.6889|1.0268|1|.2229|9|1.4110|
|2|exact|10|.6202|1|1|1|40|1|
|2|near|50|.6498|1.0473|1|.9707|15|1.3819|
|2|diffuse|50|.6836|1.0632|1.0034|.1078|5|1.6176|
Plain feasible in 233/300 overall; 33/100 exactly localized. These intentionally constructed constraints can require particular supports with low target energy. Strong constraint-aware selection baseline could solve exact localized cases simply by mandatory support inclusion; positive finding is feasibility mechanism, not superiority over best existing methods.

### D. Adaptive same-budget repair (same 300 cases, not independent validation)
Start with plain size-11 target DP and constrained refit; exact Euclidean tail LB. If best<=1.01 LB (additive tolerance 1e-10), stop. Else try coarse trace-DP budgets 1..4, best target support of total size 11 containing coarse support, exact refit, retain best feasible. At most four repair candidates (each also needs a coarse DP and target DP); "calls" below counts candidate supports, not DP calls. Can never worsen incumbent. No certificate guarantee if threshold not met.
|q|regime|opt recovered /50|1% LB certificate /50|worst error/opt|median candidates|strict improvements vs plain|feasible|
|---:|---|---:|---:|---:|---:|---:|---:|
|1|exact|50|25|1|4.5|27|50|
|1|near|44|28|1.0697|1|10|50|
|1|diffuse|38|16|1.1481|5|10|50|
|2|exact|50|11|1|5|40|50|
|2|near|44|13|1.0564|5|16|50|
|2|diffuse|28|4|1.3627|5|5|50|
Totals: feasible 300/300, opt recovered 254/300 within 1e-8 relative; certificate 97/300 at E<=1.01 LB+1e-10; improved 108/300. Exactly localized 100/100 recovered; diffuse rank 2 worst 1.3627. Adaptive policy is a post-hoc exploratory refinement on same instances, not held-out experiment. Certificate often fails even when optimal; stronger existing bounds may be necessary. Fixed coarse vs adaptive comparisons charge same total budget; no runtime advantage established.

## Interpretation / decision
Critical insight: low-dimensional objective coupling is not low functional complexity. Stable moment repair with a charged model budget gives a penalty-independent near-best guarantee in terms of the smallest captured coupling eigenvalue, including hard constraints and nonsmooth penalties. This is a classical Fortin/inf-sup-style transfer, not new generic theory. Strong simple target baseline substantially weakens earlier optimism. Uniform coarse augmentation is not justified for soft objectives; retain only as a candidate in an adaptive policy. Hard localized moment constraints are a promising tractable class, but synthetic favorable cases are intentionally simple and known mandatory-node methods may be equivalent. Explore cost of finding admissible, stable correction spaces under real learned hierarchies, multi-moment design and statistical estimation. Strongest next comparator is direct constraint-aware DP/optimization, not greedy or unconstrained refit alone. P2 near-best representation remains 8/10 prospective, stable constraint-preserving adaptive approximation 7.5–8/10 conditional, demonstrated original contribution insufficient. No need for owner guidance yet; next stage needs a discriminating application and stronger comparator, not more unvalidated generic derivations. No changes to settings, license or private data.
