# Research reassessment: learnable geometry — 2026-12-04

## Targeted literature and novelty threats
Selected primary-source passages, abstracts and bibliographic records; not complete theorem/code audit.
- [Automatic Debiased ML via Riesz Regression](https://arxiv.org/abs/2104.14737); [RieszNet and ForestRiesz (ICML 2022)](https://proceedings.mlr.press/v162/chernozhukov22a.html): actual forest/neural Riesz estimation, shared representations and finite-sample bounds in Riesz regression. Generic learning of geometric representers is known.
- [Chamon & Ribeiro, Probably Approximately Correct Constrained Learning (2020)](https://proceedings.neurips.cc/paper_files/paper/2020/hash/c291b01517f3e6797c774c306591cc32-Abstract.html); [Constrained Learning with Non-Convex Losses](https://arxiv.org/abs/2103.05134); [Elenter et al., Near-Optimal Solutions (2024)](https://arxiv.org/abs/2403.11844); [Universally Learnable Concept Classes (2026 preprint)](https://arxiv.org/abs/2608.08414). Direct Lagrangian ERM reductions, optimality/feasibility bounds, generalization and complexity. Must compare exact assumptions before claims.
- [Hu et al., Omnipredictors for Constrained Optimization (2023)](https://proceedings.mlr.press/v202/hu23b.html); [Multicalibrated Regression for Downstream Fairness](https://doi.org/10.1145/3600211.3604683): reusable models for families of objectives/constraints; strong threat to generic shared representation idea.
- [Fitzsimons et al., A General Framework for Fair Regression (2019)](https://www.mdpi.com/1099-4300/21/8/741), section on decision trees: constrained correction of existing tree leaf predictions for equal mean requirement. Direct closest comparator; paper expressly assumes trained tree rather than studying tree construction.
- [Lee & Chen, Outcome-Calibrated Regression (May 2026 preprint v1)](https://arxiv.org/html/2605.29255v1), inspected introduction and population OLS derivation: prediction-outcome regression slope R² and outcome bias in their setting. Scalar rescaling is known; do not equate zero covariance with full conditional calibration except under additional assumptions. [Fair regression postprocessing (2025)](https://proceedings.mlr.press/v267/fukuchi25a.html), [localized demographic parity (2026)](https://arxiv.org/abs/2603.25224), [A General Framework for Fair and Robust Regression (ICML 2026)](https://proceedings.mlr.press/v306/cui26d.html): different constraints, important baseline methods; no automatic equivalence.
- [Izenman, Reduced-rank Regression (1975)](https://doi.org/10.1016/0047-259X(75)90042-1), [De'ath, Multivariate Regression Trees (2002)](https://onlinelibrary.wiley.com/doi/10.1890/0012-9658%282002%29083%5B1105%3AMRTANT%5D2.0.CO%3B2/full), [Regression Trees and Ensemble for Multivariate Outcomes](https://pubmed.ncbi.nlm.nih.gov/41416113/): multivariate prediction, covariance-aware splits and shared spaces are established. Also compare canonical correlation, principal angles, E/c-optimal design, Fortin/supremizers, weak identification / optimal instruments (Chamberlain 1987, Newey 1990), minimax two-point methods, and [Minimax Estimation of Conditional Moment Models (2020)](https://proceedings.neurips.cc/paper/2020/hash/8fcd9e5482a62a5fa130468f4cf641ef-Abstract.html).
- [Newey & Robins, Cross-Fitting and Fast Remainder Rates](https://ifs.org.uk/sites/default/files/output_url_files/cwp411717.pdf) (discovery only, not PDF analysis): conditional covariance/average linear functionals, orthogonal estimation. Need honest upper bound on predictable moment Gram, not only a debiased point estimate. For final citation verify metadata and exact theorem versions.
These sources narrow novelty to a genuinely useful representation-cost and work-to-certificate result across task families under limited information, if one exists.

## Pilot A: population obstruction
Script experiments/population_geometry.py. NumPy 2.3.5, float64, seed 20261204. Eight uniform cells, centered normalized m (S=1); Y=m(X)+Gaussian noise variance N=.25,1,4. psi=Y, d=E Y². Target estimated by sample average Y². Ambient target is Y itself, which satisfies empirical constraint; regressing it yields ordinary cell means. Direct constrained empirical LS in same full cell model rescales cell means by sample Y² / sample squared cell means. Independent calibration uses first half for cell means and second half for moment/target averages; no data advantage. Same total sample for each, sample sizes 256,1024,4096,16384, 300 replicates each, 3600 instances; exact population evaluation on 8 cells (no test Monte Carlo). Empty cell check passes. Near-zero sample calibration response not regularized; no universal bounded-error claim. Median relative absolute moment error (fraction):

|N|n|ambient then fit|direct constrained|split calibration|
|---:|---:|---:|---:|---:|
|.25|256|.199121|.020038|.029507|
|.25|1024|.200120|.009868|.012603|
|.25|4096|.199129|.004481|.007462|
|.25|16384|.200249|.002840|.003994|
|1|256|.497672|.035527|.042723|
|1|1024|.500134|.019041|.025829|
|1|4096|.500215|.008872|.012120|
|1|16384|.500244|.004326|.006335|
|4|256|.801835|.107509|.123171|
|4|1024|.799381|.047454|.054036|
|4|4096|.799950|.020093|.028448|
|4|16384|.800104|.009904|.013488|

At n=16384 median squared distance to constrained optimum for ambient/direct/split respectively: N=.25: .062753/.000179/.000334; N=1: 1.001213/.001735/.003242; N=4: 16.005556/.045458/.088946. Direct constrained regression is strongest here; no new method advantage. Excess Bayes MSE for infeasible models is not a constrained optimum gap; script reports it separately. 600 randomized multivariate checks verify multiplier discrepancy and quadratic excess identity (200 matrices x 3 penalty strengths), no failures. Tests on common base m; actual Y-target difference separately derived. Synthetic, no measured runtime or interval proof. Population obstruction is analytic and persists as n grows, not merely numerical.

## Pilot B: shared partition for a family of moment requirements
Script experiments/shared_geometry.py. 16 uniform discrete ordered X cells; normalized piecewise m with boundaries at 3,7,11. Moment directions r1 sign change at 8 and r2 sign changes at 4,12, orthogonal and centered. r2 amplitude w=1 or .1. Independent unit Gaussian errors on Y and both observed psi coordinates. All 1365 five-leaf contiguous interval partitions enumerated (not a scalable tree-construction algorithm). Train on n=512 or 4096, estimate cell conditional means; independently audit response matrix using another n observations (total 2n); known uniform cell probabilities for all methods. 100 replicates each, 400 total. Signal-only, raw joint normalized trace plus signal, whitened joint estimated learnable Gram trace plus signal, estimated E-optimal capture, oracle E-opt (uses true geometry, tie lowest true signal tail; not implementable). Equal five leaves; no fitted constrained risk or work measured. Report population beta², fraction of normalized signal energy lost by partition projection, and raw audit singular value. Population quantities are evaluation only, except oracle. Whitening floor 1e-10; no regularization tuning. Known uniform distribution simplifies; no distribution shift, no unknown cell probabilities. Median beta² and signal tail and count beta²>=.8 (out of 100):
|w|n|method|beta²|signal tail|count|
|---:|---:|---|---:|---:|---:|
|1|512|signal|.6125|0|16|
|1|512|raw joint|.8|0|84|
|1|512|whitened joint|.8|0|88|
|1|512|estimated Eopt|1|.43585|100|
|1|4096|signal|.625|0|17|
|1|4096|raw joint|.8125|0|91|
|1|4096|whitened joint|.8125|0|89|
|1|4096|estimated Eopt|1|.43919|100|
|.1|512|signal|.63333|0|16|
|.1|512|raw joint|.6125|0|0|
|.1|512|whitened joint|.6125|0|24|
|.1|512|estimated Eopt|.63333|.43969|30|
|.1|4096|signal|.625|0|17|
|.1|4096|raw joint|.6125|0|0|
|.1|4096|whitened joint|.8|0|57|
|.1|4096|estimated Eopt|1|.4325|96|

Oracle Eopt beta²=1, signal tail .23913 in all settings; all 100 pass .8. E-opt-only wastes signal relative to joint approach and ties can be resolved by optimizing signal, which current estimated comparator does not do. For weak w=.1, median absolute audit smallest-singular-value error (signal/raw/whitened/Eopt/oracle) at n=512: .03209/.02966/.03585/.03283/.02904; at n=4096: .01190/.01281/.01166/.01148/.01123. True raw smallest singular values typically .08-.10. The independent estimates can overestimate the weakest direction, so do not treat point estimates as safe certificates. At n=512 weak signal, normalized selection often fails, even oracle with perfect population capture needs statistical precision. Results show tradeoff, not proof of algorithmic superiority: oracle and methods optimized different design criteria; no evaluation of actual downstream fitted risks or amortized compute. Standard multivariate tree and spectral design closely overlap.

## Critical finding, limits and decision
[Theory](../theory/LEARNABLE_MOMENT_GEOMETRY.md) separates intrinsic information, representation, estimation: G_C<=G<=J, exact relative correction cost and two-point sample lower bound in weak-signal case. Ambient optimize-then-project not population-consistent in general. Previous empirical optimization statements remain valid; earlier full-optimum proposal/refit is legitimate if final constrained refit done, not standalone target learning guarantee. Learnable geometry must be evaluated through available inference features; train/audit raw moment cross-response matrix, do not require label-derived inputs. Direct tilted-outcome regressions already solve fixed-multiplier subproblems; single target may need only one direction, so generic learn-all-representers approach deprioritized. Shared reusable representations for repeated objectives with charged model and statistical costs remain conditional (7.5/10 prospective; not a novelty score). Near-best adaptive representation still broad long-term 8/10, no demonstrated original paper-level breakthrough. Critical next test: direct independently optimized tilted regression and constrained fitting per target vs shared learned representation at matched total leaves, parameter count, data and training/inference work across a task family. Measure true held-out risk and violations, stability, audit uncertainty, task distribution and amortization. If standard multitarget trees/omnipredictors/design suffice, park. No critical user assistance required; stop this increment on scope correction and statistical obstruction. No private data or settings changed.
