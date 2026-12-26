# Changelog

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
