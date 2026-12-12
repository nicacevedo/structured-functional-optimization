# Paper 01 — third validation increment (2026-12-12)

Baseline c50687a480b68da13f7c2304091884debffb90d3; prior publication head c38dd1b76012367b6e6278c935d77806868b5005. Public-safe audit of existing research; manuscript v0.3 and detailed unpublished additions remain private under the existing release policy. No independent review, G1/G2 pass, or submission.

## Claim map and decisions

- C01–33: structured optimization and constrained representations motivate the problem, but do not establish population refit adequacy.
- C34–43: moment learning and task families motivate the separation of model representation from information.
- C44–62: bounded oracle certificates, computational caches and transport are background; not interchangeable with unrestricted population refits.
- C63–87: primary manuscript source: population projection, rare cycles, interpolation amplification, Hellinger separation and certificate inversion. Retain all information contracts, exact-null/tolerant distinction, singular-support extension and separation versus composite minimax distinction.
- C88–121: pooled geometry, weighted moments and support-free validation motivate alternative constructive certificates; no general practical dominance.
- C122–148: numerical verification, frozen-frame and finite-pool methods are conditional applications with distinct geometry access, sampling and numerical assumptions.
- C149–167: paired action comparison and finite-pool stratification are separate decision problems; existing direct-sum lower bounds show that rank can matter even with fixed amplification.
- C168–178: restricted moment-degree and shared-cell results remain restricted-family research, not general minimax theorems.
- C179–186: known-law rank and partition results are useful contrasts; detailed known-partition instance rates are separate scope.

## Fresh execution of public evidence

The public core script (blob 71c56cb858de76b7ced7ebc64b2e89de3e791c5e) was reconstructed exactly and rerun: 15 independently solved incidence matrices, 120 exact weighted defect checks, all passed. The public modulus script (blob 25ecc3ed7295476fdf5b626f279b2950372914b5) was rerun: 200 law pairs in both directions, 400 exact projection checks including 12 singular supports, all passed. Finite checks are not proofs.

The original LightGBM geometry pilot (main, experiments/frozen_tree_geometry_pilot.py, blob 1f203f9a7c6699d2e1cdbfde9c7ef2305cf2dcb8) was reconstructed exactly and all 24 configurations rerun. Reported ranges reproduced: rank 7–82, cells 9–1004, sampled basis amplification diagnostic 5–158.58, actual fitted correction / residual bound at most .369. These are six synthetic fits, not independent deployment populations; the random basis search is only a numerical lower diagnostic of A, never an upper bound. Replay CSV SHA256 fe0ace40343a31b173805a8e354e144c8dd963d65ba8ba2b93e1b5d92c295f9e; bytes differ from stored Git CSV, so no byte-identical output claim. No historical output overwritten.

From repository root, use a fresh output directory:
```sh
python publication/paper-01/verify_core.py
python publication/paper-01/verify_modulus.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python experiments/frozen_tree_geometry_pilot.py > /path/to/fresh/frozen_tree_replay.csv
```
Current environment: Python 3.13.5, SymPy 1.14.0, NumPy 2.3.5, SciPy 1.17.0, LightGBM 4.6.0. Not a clean independent environment. The full available private v0.2 manuscript suite was also replayed; both output CSVs were byte-identical to its archive, including the negative moment-witness result. Fresh private checks investigate empirical refit bias and independent-block inference; circuit and learned-model pilots have mixed results. No engineering superiority claim.

## Novelty and scope correction

Maran and Szepesvari, Beyond Least Squares: Uniform Approximation and the Hidden Cost of Misspecification (NeurIPS 2025), Definition 1 and Theorems 1–3, is direct geometry precedent. Their distribution-specific Lebesgue constant is the induced infinity-norm projection; the public A is its supremum over positive weights, by the existing basis interpolation identity. Uniform prediction error, population nonsingularity and leverage-dependent conditions in their prediction results differ from the scalar unknown-law gap certificate. Do not claim a novel amplification measure. https://papers.nips.cc/paper_files/paper/2025/hash/f5ecc67e8b2f4941137bcbde901ac6be-Abstract-Conference.html

Lam and Qian, Bounding Optimality Gap in Stochastic Optimization via Bagging, https://arxiv.org/abs/1810.02905, is direct antecedent for averaging optimistic empirical optimal values. Chan, Diakonikolas, Valiant and Valiant, https://arxiv.org/abs/1308.3946, Theorem 1 and Proposition 9, is direct antecedent for distributional testing comparisons. Known-Gram quadratic statistics and stochastic optimal-value certification remain prior-art foundations. The candidate novelty is the structural/statistical connection, not the general certificate architecture.

## Remaining gates

The historical audit reconciled 399438 heterogeneous stored records, not a pooled coverage experiment. This increment inspected the baseline, claim audit, frontier notes, public population geometry, known-geometry aggregate inventory and geometry-validation instructions; only the public checks above and available private paper suite were freshly executed. Missing historical raw archives, one previously logged non-control oracle failure, negative controls, and incomplete link/license/clean-checkout checks remain explicit limitations. No complete historical rerun. Prior public source and evidence unchanged.

Highest-priority next validation: independent proof review of the localized modulus and circuit construction, verify the new private bias theorem with adversarial singular/misspecified designs, clarify novelty against projection stability and stochastic optimal-value literature, then reproduce selected paper experiments in a clean environment. General overlapping-space minimax, adaptive algorithms, nonquadratic losses and external deployment are not prerequisites for a narrow first paper. Private detailed additions are not published by this audit.
