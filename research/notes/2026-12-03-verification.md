# Synthetic verification — 2026-12-03

Rerun performed before this commit, using the included script (same seed and synthetic design as previous session plus independent dense gain evaluations). NumPy 2.3.5, float64, OPENBLAS_NUM_THREADS=1, RNG default_rng(72). Command: OPENBLAS_NUM_THREADS=1 python experiments/verify_structured.py. 300 problems, n=48, six initial leaves of eight, q cycling 1..6, lognormal positive D, random Gaussian U with scale 10^uniform(-1,1), normal g. Split first leaf at three; score seven contiguous candidate splits in each of five unchanged leaves.

Observed output:
```
NumPy 2.3.5; 300 partitions; 10500 candidate gains
maximum scaled state error: 1.21945e-14; gain error: 1.64151e-13
group violations: 0; stale violations: 0 (1500 groups each)
```

State error is ||t'-t_dense||/max(1,||t'||); gain error is absolute difference divided by max(1,abs(dense gain)). Group and stale checks use additive 1e-9 tolerance; no violation among 1500 groups for each bound, each group seven scores. Assertions require maximum scaled errors below 1e-8. No timing collected, no profiling, no independent human proof review. No validation of exact floating-point safe screening, no end-to-end tree or boosting implementation. Results are synthetic sanity checks only. Earlier session's fixed-space and split checks were also reported but their original scripts/traces were not independently recovered here; do not silently claim those were rerun.

Next test: optimized exhaustive scoring on actual feature thresholds and a dynamic branch-and-bound prototype, including near ties, degenerate coupling, rank zero, ill conditioning, repeated state updates, child creation and all maintenance costs. Gate G0 remains open pending prior-art audit; G1 not passed.
