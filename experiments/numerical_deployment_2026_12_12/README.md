# Numerical reliability and deployment-oriented benchmark

See the [research note](../../research/notes/2026-12-12-numerical-deployment.md). Exact-arithmetic reference with floating proposal only; exploratory synthetic and public-holdout evidence, not production certification.

Run in a fresh directory with Python, NumPy, SciPy, pandas, SymPy, mpmath, sklearn, LightGBM, statsmodels. Environment and SHA256 hashes in manifest.json. Single BLAS/OMP thread. Public datasets supplied by installed sklearn/statsmodels; no downloads needed for completed runs. The UCI download attempt was blocked and is not part of benchmark.

```sh
python numerical_stress.py
python repair_stress.py
python end_to_end_stress.py
python deployment_benchmark.py synthetic 0 3
python deployment_benchmark.py synthetic 3 15
python deployment_benchmark.py synthetic 15 18
python deployment_benchmark.py synthetic 18 27
python deployment_benchmark.py synthetic 27 36
python deployment_benchmark.py public 0 9
python deployment_benchmark.py public 9 18
python deployment_benchmark.py public 18 36
python deployment_benchmark.py public 36 45
python structured_misspecification.py
python deep_leaf_stress.py 0 3
python deep_leaf_stress.py 3 4
python action_audit.py
python action_audit.py extra
python public_action_audit.py
python summarize.py
```

Historical checkpoint names differ: synth_3_18 contains only completed 3:15 cases, and public_0_18 contains breast cancer only after corrected diabetes replacement. Do not combine reruns in same directory. First dense depth5 attempt timed out; deep_leaf_stress runs the block-only follow-up. Timings vary; small final code hardening and confidence parameter generalization do not change intended mathematical result, exact float last digits may vary. Original stored CSVs are the executed evidence; fresh runs should check scientific quantities/counts rather than timing byte hashes. Raw records in conversation archive, compact summaries and source in Git. Claims registry distinguishes theorem, exact numeric check and exploratory experiment.
