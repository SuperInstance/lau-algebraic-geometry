# Changelog

## 0.2.2

Documentation corrections (code behaviour unchanged), each pinned in
`tests/textbook_invariants.rs`:

- `Term::quotient(&other)` computes `other / self`; the README said `self / other`.
- `add_resource_constraint` / `ConstraintType::ResourceBound` are equations
  `sum = limit`, not `sum <= limit`.
- `Ideal::radical_contains` tests powers `f^m`, not only `f`.
- `bezout_count` never checks for a common component.
- `AgentSolution::consistent` means a real solution was found, not the
  Nullstellensatz test.
- README rewritten as a textbook chapter with doctested examples; crate
  docs are the README; `#![warn(missing_docs)]`.

## 0.2.0

Breaking.

- The solver finds all real roots of zero-dimensional systems (it scanned
  `[-10, 10]` and kept one value per variable). New `try_solve_elimination`,
  `try_groebner_basis`.
- `Ideal::intersection` eliminates its helper variable first.
- `vanishing_ideal` vanishes on the given points only (it gave the whole grid).
  Its result is checked; when rounding has spoiled it, you get a NaN generator.
- The solver no longer drops solutions because of rounding noise around zero.
- Dimension comes from a Groebner basis; singularity from the Jacobian rank;
  containment is radical membership.
- `AgentSolution` has `complete`; `consistent` means a solution was found;
  allocation minimums are inequalities; resource totals are solved.
- Intersections come from elimination; `verified` needs the full Bezout count.
- Cancellation is relative, so small coefficients are kept.
- Size limits replace the 500-round cap; bad input no longer panics.
