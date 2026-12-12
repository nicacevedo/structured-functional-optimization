# Split curvature and residual-moment weighting

2026-12-12, continuation of VALIDATED_SUBMEASURE_GEOMETRY.md. Derived, independently unreviewed. Exploratory synthetic pilot, not publication-level novelty or practical superiority.

## Deterministic upper bound

For frozen V and |r|<=M, choose measurable curvature weight alpha in [0,1] and moment weight b in [0,1], b=1 at alpha=1 and b^2<=kappa^2 alpha (thus b=0 at alpha=0). Define G_alpha=E[alpha phi phi'], c_b=E[b r phi]. For any v,
2rv-v^2 = (2b rv-alpha v^2)+(2(1-b)rv-(1-alpha)v^2).
Completing the square in the second term gives
Delta_P <= c_b'G_alpha^+c_b + E[lambda r^2],
lambda=(1-b)^2/(1-alpha), defined as 0 where alpha=b=1.
The inequality also holds with m=E[r|X] in place of r in the second term, by conditioning. The null space of G_alpha annihilates c_b since b^2<=kappa^2 alpha. When the weighted row span S is selected, coordinates on S give the same supremum as original coefficients; b is zero outside it. This is an upper bound on the original unrestricted comparator, not the gap of a changed loss.

If alpha<=b<=1, lambda<=1-alpha<=1. In particular b=sqrt(alpha) gives kappa=1 and lambda=(1-sqrt(alpha))/(1+sqrt(alpha)), a pointwise smaller lost-energy weight, with the same worst-case label covariance bound as same-weight b=alpha. The quadratic moment c_b changes and can increase; no uniform ordering of complete certificates. For b=min(1,kappa sqrt(alpha)), kappa>=1, retain more of the original moment at possible variance cost. This is not a claim of globally optimal weighting. Hard removal alpha=0 cannot restore cancellation by such reweighting.

## Finite-sample implementation

Use independent pilot and validation samples, same matrix sandwich D_L<=D<=D_U as VALIDATED_SUBMEASURE_GEOMETRY.md. In retained whitened coordinates z, define Z_i=b_i r_i D_L^{-1/2} z_i, q=||E Z||^2 >= c_b'G_alpha^+c_b. With C=D_L^{-1/2}D_U D_L^{-1/2}, beta=||C||, Cov(Z)<=M^2 kappa^2 C. The diagonal-debiased U-statistic T=(||sum Z_i||^2-sum||Z_i||^2)/(n(n-1)) has
Var(T)<=4 M^2 kappa^2 beta q/n + 2 M^4 kappa^4 tr(C^2)/(n(n-1)).
Use prior Cantelli inversion with these coefficients; add upper bound on E[lambda r^2] using bounded-mean concentration, cap at M^2. With alpha<=b<=1, lambda r^2/M^2 is bounded in [0,1]. Known exact zero loss needs no event. Return M^2 if sandwich lower matrix nonpositive. An independently selected b after validating a finite list of curvature frames does not require new geometry confidence for each b, provided its pointwise deterministic conditions hold. Allocate geometry error across frames; select a single pair using independent covariates and/or pilot labels (not final audit labels); conditional final audit error budget spent once. A training-derived or pilot-label proxy needs no guarantee for coverage, only for usefulness. Count pilot labels against total budget. Float64 implementation not an outward-rounded guarantee; exact row membership and valid global ratio bound required. With known allowable support the script uses the global bound kappa=2 for sqrt2 when fractional alpha occurs, 1 when alpha is binary. It does not infer a bound from observed audit rows.

## Exploratory pilot (executed)

Script split_weight_geometry_pilot.py; 8 configurations x30 independent audit replicates per configuration, 96 method/configuration records, 240 dataset runs, all synthetic, same four LightGBM dictionaries as preceding pilot (one training seed). New random seeds. Total label budget n=16384, pilot covariates m0=4096, validation covariates m=262144. residual_all spends 2048 of labels on selection, 14336 on inference. design_same and design_all use all labels for inference, choose from five curvature frames (clip2, clip4, f8, f16, full); latter adds three moment weight options. Selection score estimates final Cantelli upper width from pilot quadratic estimate and lost-energy estimate, or uses fixed .01 and validation mass for design-only. Geometry confidence .015 split across five frames for selectors, .025 residual inference, .01 loss. Fixed methods use .015 for geometry. Cellwise and oracle as earlier. No new real-world populations. 1000 random deterministic inequality checks: no violation. All observed coverage 1; 30 reps insufficient for calibration.

Medians:
| Population | cellwise | full | design_same | design_all | residual_all |
|---|---:|---:|---:|---:|---:|
| triple4 misspecified null | .0301 | .0112 | .0113 | .0113 | .0129 |
| triple4 positive | .1550 | .1522 | .1544 | .1544 | .1577 |
| triple8 misspecified null | .0373 | .0588 | 1 | 1 | .0948 |
| triple8 positive | 1 | 1 | 1 | 1 | 1 |
| uniform depth2 | .0710 | .0282 | .0286 | .0289 | .0306 |
| uniform depth3 | .1303 | .0411 | .0403 | .0397 | .0427 |
| correlated depth2 | .0451 | 1 | .0253 | .0253 | .0277 |
| correlated depth3 | .0594 | 1 | .0304 | .0304 | .0282 |

For triple8 misspecified null clip4 same/sqrt/sqrt2 medians .2298/.1456/.1955, about 37% reduction from same to sqrt. Design-only useful U<=.25 in 1/30 (both lists); residual-aware in 30/30, selects clip4:sqrt 13, full:same 17. However standalone cellwise median .0373 and full .0588 are tighter than residual selector median .0948; this is an adaptive robustness result vs design-only, not superiority over best baseline. Residual selection generally costs some width on favorable populations, and does not solve triple8 positive. sqrt weights nearly identical to same weights on four fitted-model fixed freq16 configurations. sqrt2 often worsens width via variance inflation. All comparisons exploratory, no independent model-training seed replication or strong semisupervised/stochastic optimization benchmark. The full-geometry oracle uses extra information. Prior geometry gate findings remain unchanged.

## Decision

Retain split weights as a candidate within the broader validated geometry family; not a standalone major algorithmic breakthrough. Preserve adverse circuits as regression tests. The residual-informed selection fixes one important design-only failure but at cost in favorable cases; study selectors using training data at no additional audit cost, with distribution shift/overfit diagnostics, and a predeclared independent fallback. No theoretical selection optimality. Focus next on sharpening statistical bounds and reducing unlabeled validation budget, and on held-out real-model dictionaries plus confirmatory simulations. Audit closest work: Cai & Guo (2020) https://doi.org/10.1111/rssb.12357 (semisupervised variance explained); Mourtada (2022) https://arxiv.org/abs/1912.10754 (covariance lower tails and leverage); Lam & Zhou https://arxiv.org/abs/1604.02573 (population optimality-gap empirical likelihood). Square completion, weighted least squares and conditional sample splitting are classical; no claim literature lacks this particular split-weight integration. No G1 pass.
