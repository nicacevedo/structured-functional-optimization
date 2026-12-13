# Lean verification plan — Paper 01 v0.6.1

Status: proposed, **not machine-checked**. Lean and Lake were not installed in the available execution environment. No formal proof claim. Do not change the manuscript's mathematical scope merely to make the formalization easier.

## Objective

Use Lean 4 + mathlib to independently check selected universally quantified arguments, rather than repeating simulations or symbolic examples. Formal verification concerns the precise formal statement and its proof, not originality, scientific significance, experimental validity, or equivalence to the intended prose theorem.

## Stage 1 — highest marginal value

Use finite alphabets (Fin s or finite index types), real-valued masses, explicit positivity and sum-one assumptions. Keep zero denominators as a separate branch or use extended nonnegative reals. Lean's real division by zero is zero, so blindly translating the divergence would misstate the testing problem.

1. Theorem 9: the low-hypothesis probability floor; aggregate inverse-probability bound on depleted atoms; the high-hypothesis separating direction; its moment and sup-norm bounds; acceptance implication by weighted Cauchy–Schwarz. Check every numerical constant against the frozen proof.
2. Lemma 6: verify the Hermite-majorant factorization and its sign on the claimed domain; separately prove the finite-reference minimum-atom constraint and equality case.
3. Proposition 5: exact reverse-divergence reduction by constrained weighted least squares; separate rank loss/zero-mass case.
4. Theorem 7: exact Poisson quadratic variance from factorial moments and signed/deletion mixture algebra. Check strict alternatives, positivity and small-support cases.

Work from the separately supplied complete v0.6.1 manuscript. Use the proof audit in the imported artifacts only after reading the original proof. A scalar identity is not a formal proof of the surrounding theorem.

## Stage 2 — probability and minimax statements

Define tests as measurable decision functions or randomized Markov kernels with the two error guarantees on explicit hypothesis sets. Define minimal sample complexity over natural-number fixed budgets; quantify p, s, a, b and errors in the same order as the manuscript. Treat Poissonized samples and fixed iid budgets separately. Formalize the binomial/Chernoff and variance bounds, product likelihood mixtures, total variation coupling and Poisson truncation. Prove constants uniform over the prescribed profiles and thresholds; do not assume a positive minimum mass independent of p. Establish matching upper and lower bounds only after all dependent lemmas are checked.

## Stage 3 — optional

Circuit realizability and exponential recurrence; interpolation basis averaging and singular support extensions; empirical optimism and leave-one-out identities. Local Hellinger expansion and general certificate calculus are more expensive and should follow only if the first two stages provide meaningful value or reveal a defect. Do not prioritize formalizing historical exploratory claims or the entire experiment implementation.

## Acceptance and reproducibility

- Pin Lean toolchain and mathlib commit with lake-manifest.json. Record commands, actual versions, build results, exact theorem names and assumptions.
- Require successful clean lake build. Reject sorry, admit, sorryAx and newly introduced unproved axioms. For each claimed verified theorem retain output of #print axioms and inspect imported assumptions (ordinary Lean foundational axioms may appear). Do not use unchecked external computation as a proof oracle.
- Maintain theorem-to-paper mapping and distinguish fully checked, conditional lemma, draft, and failed. An independent reader checks that the formal statement has the intended mathematical meaning, including strict alternatives and boundary cases.
- Keep proof files and build logs separate from the manuscript, on a scoped branch. Report failures and stop at the first important mismatch for repair. No requirement to formalize the whole paper before specialist review.

References: https://leanprover-community.github.io/mathlib4_docs/Mathlib/Probability/ProbabilityMassFunction/Basic.html ; https://leanprover-community.github.io/mathlib4_docs/Mathlib/Probability/Moments/SubGaussian.html ; https://lean-lang.org/doc/reference/latest/ . Inspect the pinned mathlib API rather than assuming theorem names or complete coverage of the required probability lemmas.
