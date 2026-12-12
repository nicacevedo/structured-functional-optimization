# Feasible-anchor paired action benchmark

See research note. Raw generated records and exact dependency copies in downloadable archive. No public dataset copies included. In archive, set `PYTHONPATH=dependencies` and `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`. In repo, use Python path entries `../shared_finite_audit_2026_12_12`, `../frozen_frame_2026_12_12`, `../numerical_deployment_2026_12_12`, and `../factorized_leverage_2026_12_12` relative to experiment directory (check dependency locations in prior READMEs). Run in a fresh working directory:

```sh
python benchmark.py
python sensitivity.py
python real_and_exact.py synthetic_exact
python real_and_exact.py run_public
python real_and_exact.py finite
python cap_and_variance.py run_finite
python cap_and_variance.py run_public
python verify.py
python summarize.py
```

The final two cap experiments were checkpointed by population/dataset; all expected counts verified. Run separately to avoid a combined execution timeout. Exact reference includes final guards and variance-sensitive SRS branch; earlier replays used the same KL branch before these guards were added. Public data provided by scikit-learn and statsmodels. Research note records assumptions and negative results. Scripts use frozen training, quantized anchor coefficients, and a particular feasible expansion, not a globally optimal new tree. Output files include individually valid one-sided certificates and separately allocated jointly valid intervals; no arbitrary min across all columns. No prospective deployment validation or runtime superiority.
