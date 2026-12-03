# Research development workflow

1. Open a focused research issue: question, importance, closest references, current claim status, falsifier, required evidence and budget.
2. Conduct a targeted literature audit; update source notes and claim registry. Identify exact difference from closest work before expanding scope.
3. Produce a minimal derivation and counterexample or reference implementation. Use branches named research/<issue>-<topic>. Prefer small, reviewable commits.
4. Preregister a pilot or confirmatory protocol; reproduce baselines; run controlled tests; record negative outcomes and configs.
5. Write a concise evidence memo linking theorem, code, experiments, source notes and limitations. Open a pull request; reviewer checks both math and experiments independently. Merge only reviewed work; preserve history.
6. Record proceed/pivot/park/stop at each decision gate. Update roadmap only with explicit rationale. No later project automatically starts because an earlier one was completed.

Suggested future code layout (not yet implemented): src/sfo/{objectives,oracles,solvers,policies}; tests/{unit,reference,properties}; experiments/{configs,scripts}; results/manifests; papers; docs/literature-notes. Use Python and NumPy/SciPy for references initially, then profile before C++/Rust or production library changes. Select dependencies and license with owner; don't build infrastructure prematurely.
