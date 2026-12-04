# Task families and certifiability reassessment — 2026-12-04

## Literature
Targeted search and abstracts/selected passages, not full-text theorem/code audit.
- [Maurer, Pontil & Romera-Paredes, Benefit of Multitask Representation Learning (2016)](https://jmlr.csail.mit.edu/papers/v17/15-242.html); [Tripuraneni et al., Task Diversity (2020)](https://arxiv.org/abs/2006.11650); [Understanding and Improving Information Transfer in Multi-Task Learning (2020)](https://arxiv.org/abs/2005.00944). Existing guarantees and negative transfer; no generic sharing novelty.
- [Hu et al., Omnipredictors for Constrained Optimization (2023)](https://proceedings.mlr.press/v202/hu23b); [Joly, Wehenkel & Geurts, Gradient Tree Boosting with Random Output Projections](https://arxiv.org/abs/1905.07558). Direct comparators to reusable constrained learning and partially shared tree structures.
- [Optimal Experimental Design: Formulations and Computations (2024)](https://www.cambridge.org/core/journals/acta-numerica/article/optimal-experimental-design-formulations-and-computations/38BBD0DC1A0386FDF306B6C0167DF7D9); [DeVore et al., Constrained Kolmogorov Widths (2026 preprint)](https://arxiv.org/abs/2606.28587). Latter studies constraints on approximants including smoothness, not automatically same problem as moment-preserving spaces.
- [Paninski, Testing for Uniformity Given Very Sparsely-Sampled Discrete Data (2008)](https://sites.stat.columbia.edu/liam/research/abstracts/sparse-unif-test-abs.html~); [Gupta & Price (2022)](https://proceedings.mlr.press/v178/gupta22a.html). Collision testing, mixture lower bounds.
- [Asymptotic Normality of Quadratic Estimators](https://pmc.ncbi.nlm.nih.gov/articles/PMC5232897/), specifically projection-kernel estimation of integral squared regression with known feature law; [Higher Order Estimating Equations](https://arxiv.org/abs/1512.02174); [Distribution-free Inference for Regression (NeurIPS 2021)](https://papers.nips.cc/paper/2021/hash/3d4893419e57449fb290647149f738d4-Abstract.html); [Algorithm-agnostic Variable Importance](https://pmc.ncbi.nlm.nih.gov/articles/PMC10652709/); [Shah & Peters (2020)](https://atiro.turing.ac.uk/esploro/outputs/journalArticle/The-hardness-of-conditional-independence-testing/9915867609548). Strong prior art for certifiability limitations and quadratic-functional estimation. No novelty claim for U-statistics, birthday lower bounds, or general inference impossibilities.

## Experiments
NumPy 2.3.5, float64. No production tree benchmark, no timing, no independent proof review. Scripts in experiments/. No raw data, synthetic only.

### A. Task-family gains
Run python experiments/family_gain.py. 400 random spaces, 25 ambient dimensions, 7 existing orthonormal directions, q=3 moments, 31 random targets each; seed 20261204. 12400 task gains. Maximum absolute difference against independently evaluated restricted values before/after adding contrast 1.9539925233402755e-14; mean-gain discrepancy 3.9968028886505635e-15. Both below 1e-9. Algebra check only, no claim of runtime.

### B. Shared representations vs direct per-task fitting
Run python experiments/task_family.py. 16 known uniform feature cells, 1365 five-leaf interval partitions enumerated. Signal m has breaks at 3,7,11; moments r1,r2 breaks at 8 and 4,12, orthogonal; weak amplitude 1 or .1. Gaussian unit observation noise in Y and each psi; training n=512 or 4096; 50 replicates per regime (200 total), RNG seed 91277. Training cell averages using known uniform distribution, not empirical cell weights. Eight task targets for shared task-mean partition selection; 16 rotated directions for evaluation, target ellipse defined exogenously by design. Compare signal, standard raw and whitened joint capture, exact estimated average task-risk minimizing partition, exact estimated constrained minimum per task, pooled union of per-task thresholds with joint refit. Estimated full-rank threshold 1e-10 (not rigorous certification). All individual/shared candidates exactly five leaves, except pooled union (variable budget). Same training data for all, no separate calibration. All fitted predictions use training estimates, population quantities only evaluate and form oracle benchmarks. The pooled model refits on union, does not merely reuse direct coefficients. A stronger cheaper union from a few representative tasks or partial sharing is untested. Task-mean selection uses eight targets, not the closed-form all-task criterion; both designs have the same first/second moments for this uniform ellipse.

Metrics per replicate then median: mean half squared distance to full true feasible predictor (not constrained risk gap for infeasible predictions), mean normalized moment residual (divide each moment by its exogenously specified amplitude), mean population feasible approximation excess with ORACLE coefficient refit on selected support (not achieved by empirical fit), number of distinct cut thresholds (structural storage only; no actual inference cost measurement), number of distinct task partitions. Table columns in that order:
|amp|n|method|distance|violation|oracle excess|cuts|partitions|
|---:|---:|---|---:|---:|---:|---:|---:|
|1|512|signal|.08948|.05860|.08049|4|1|
|1|512|raw joint|.06660|.05475|.05695|4|1|
|1|512|white joint|.06606|.05431|.05661|4|1|
|1|512|task mean|.06219|.05500|.05627|4|1|
|1|512|direct|.04349|.05646|.03735|6|5|
|1|512|pooled direct|.01075|.05512|0|6|1|
|1|4096|signal|.08340|.02176|.08313|4|1|
|1|4096|raw joint|.05650|.02195|.05540|4|1|
|1|4096|white joint|.05627|.02195|.05453|4|1|
|1|4096|task mean|.05526|.02149|.05453|4|1|
|1|4096|direct|.03465|.02012|.03403|6|4|
|1|4096|pooled direct|.00125|.02002|0|6|1|
|.1|512|signal|.19270|.27312|.08313|4|1|
|.1|512|raw joint|.17428|.28294|.05695|4|1|
|.1|512|white joint|.14824|.28009|.07371|4|1|
|.1|512|task mean|.13684|.25743|.07371|4|1|
|.1|512|direct|.11920|.29758|.07608|7.5|6|
|.1|512|pooled direct|.10185|.29924|.01939|7.5|1|
|.1|4096|signal|.09903|.12883|.07785|4|1|
|.1|4096|raw joint|.08086|.12671|.05695|4|1|
|.1|4096|white joint|.07670|.12011|.05695|4|1|
|.1|4096|task mean|.07260|.12011|.05627|4|1|
|.1|4096|direct|.05653|.12052|.04415|6|4|
|.1|4096|pooled direct|.03582|.11837|.02077|6|1|

Oracle best shared 5-leaf mean feasible excess .05453; mean of oracle individual 5-leaf optima .03329 in both amplitude regimes. Shared exact task-mean improves over raw/white joint modestly; direct lower squared distance in all medians but may have worse feasibility. Pooled union strong: median 6 distinct cuts (7 leaves) in three regimes, 7.5 cuts at weak n=512. Not same leaf budget; this illustrates how quickly independent structures can be deduplicated in one dimension. At n=4096 strong regime, pooled oracle excess effectively zero because union can capture all six true breakpoints. Do not compare infeasible distance as feasible risk; no superiority at matched total parameters or wall clock. Direct fits use 16 individual tasks; pooled union requires these fits; a shared affine head can store 5*(q+1)=15 coefficients, pooled 7*(q+1)=21 at median 7 leaves, vs 80 if individual 5 coefficients per task stored independently; actual compressed direct representation may reuse identical structures and coefficients. No storage benchmark. This deliberately simple discrete model is not an end-to-end GBT result. Strong evidence against attributing value to sharing alone.

### C. Collision experiment
Run python experiments/collision_audit.py. Seed 42017, 300 repetitions per M,n pair. Paired-index construction from theory; Z=S*(psi-1), null independent uniform signs, alternative common sign for each observed I. U-statistic for hidden energy H=M/(n(n-1)) sum_{i!=j:I_i=I_j} Z_i Z_j. True H=0 null, H=1 alternative. Exact variances 2M/[n(n-1)] null, 2(M-1)/[n(n-1)] alternative, since first projection constant and degenerate kernel; no Gaussian approximation. Threshold .5 test is illustrative, not optimal. Table: observed fraction no collision, analytic fraction, RMSE null/alternative, theoretical null SD, false pos/false neg.
|M|n|no collision|theory|RMSE0|RMSE1|SD0|FP|FN|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|4096|256|0|0|.374|.348|.354|.117|.037|
|4096|1024|0|0|.089|.085|.088|0|0|
|4096|4096|0|0|.021|.022|.022|0|0|
|262144|256|.887|.883|2.664|2.661|2.834|.057|.887|
|262144|1024|.157|.135|.675|.727|.707|.337|.157|
|262144|4096|0|0|.180|.168|.177|.007|.003|
|4194304|256|.997|.992|7.419|7.429|11.336|0|.997|
|4194304|1024|.880|.883|2.887|2.713|2.830|.057|.880|
|4194304|4096|.143|.135|.711|.699|.707|.383|.143|

Extreme sparse RMSE unstable with 300 reps because rare collisions yield large estimator values. Test is not an honest confidence procedure. The analytic bound in theory does not depend on simulation. Lower bound and matching support-size scaling of standard U-statistic upper bound are classical techniques. Crucial scope correction: even a known stable representation may be impossible to certify as near-complete without assumptions; relative capture and absolute constraint response are different statistical targets.

## Decision
No major original breakthrough. Critical result: certification has its own statistical cost and cannot generally be inferred from model fit/low rank/simple geometry. Shared-task gain exact and cheap after state, but shared selection weak against direct and pooled baselines; no actual matched-time or matched-storage evidence. Downgrade generic shared representations to 6/10 prospective standalone. Retain task-family gain as supporting algebra. Prioritize explicit comparator-relative certificates and honest stopping rules, under verifiable finite-class or structural assumptions; do not claim full-population optimality from estimated capture. Study existing constrained ERM and omniprediction guarantees before investing further. Broad adaptive representation discovery remains longer-term (7.5–8/10 conditional); choose a real domain/objective with measurable bottleneck before more toy experiments. No critical user assistance necessary, but a differentiated application and strongest comparator remain blockers to publication-level novelty.
