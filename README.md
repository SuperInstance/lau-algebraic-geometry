# lau-algebraic-geometry

Textbook computational algebraic geometry in `f64`: multivariate
polynomials, the three standard monomial orders, ideals, reduced
Gröbner bases by Buchberger's algorithm, elimination, real solving of
zero-dimensional systems by back-substitution, affine/projective
varieties, and Bézout's bound — for small, well-scaled systems, where
answers are numerical evidence, not proof.

```toml
[dependencies]
lau-algebraic-geometry = "0.2.2"
```

## Why it exists

Given a few polynomial equations in a few unknowns, what is the solution
set — empty, finitely many points (which?), or a positive-dimensional
variety — and is a given polynomial a consequence of the equations? This
crate answers those questions with the algorithms of Cox–Little–O'Shea,
in pure Rust, with hard size limits so a bad input ends with "not
computed" instead of running forever.

What it deliberately is **not**:

- **Not exact.** Coefficients are `f64`. A Gröbner basis computed in
  floating point can be wrong for ill-conditioned input; nothing here is
  a certificate. For exact arithmetic over ℚ or finite fields use a
  computer-algebra system (Singular, Macaulay2, SageMath, SymPy's
  `groebner`).
- **Not a complex solver.** Solutions are real points only. Dimension is
  computed over ℂ, so "dimension 0, no real points" (e.g. `x² + 1`) is a
  normal answer.
- **Not fast.** Plain Buchberger with only the coprime-leading-monomial
  criterion; no F4/F5, no sugar strategy, no modular methods.
- **Not a linear solver.** For linear systems use `nalgebra` directly or
  [lau-matrix-analysis](https://github.com/SuperInstance/lau-matrix-analysis).

Earlier documentation contained errors corrected in 0.2.2 (each pinned by
a test in `tests/textbook_invariants.rs`): `Term::quotient` was said to
compute `self / other` (it computes `other / self`); resource constraints
were documented as `Σ cᵢxᵢ ≤ limit` (they are equations `= limit`);
`radical_contains` was said to test only `f ∈ I` (it tests powers
`fᵐ`); `bezout_count` was said to check for common components (it never
does); and the README said consistency is the Nullstellensatz test
"1 ∉ basis" (the `consistent` flag means "a real solution was found").
Hype ("the single most powerful tool", "mathematical backbone") is
removed.

## Theory

**Conventions.** A ring `PolynomialRing::new(n, order)` has variables
x₀ … x₍ₙ₋₁₎, displayed `x, y, z, w, …`. A monomial is an exponent
vector `Vec<u32>` of length `n`; a `Term` is `(coeff: f64, exponents)`;
a `Polynomial` is an unordered `Vec<Term>` plus `num_vars` and `order`.
After `simplify` (called by every arithmetic op) like terms are merged
and a sum is dropped when `|sum| ≤ 1e-10 × Σ|parts|` (relative
cancellation; tiny but genuine coefficients such as `1e-13·x` survive;
NaN is never dropped). The zero polynomial has no terms.

**Monomial orders** (`MonomialOrder::compare(a, b)`):

| Order | Rule |
|---|---|
| `Lex` | first differing exponent, x₀ > x₁ > … |
| `GrLex` | total degree, ties by `Lex` |
| `GrRevLex` | total degree, ties: the monomial with the *smaller* exponent in the *last* differing variable is larger |

Shorter vectors compare as if zero-padded. In two variables all three
orders agree on degree-2 monomials (`x² > xy > y²`); in three they
differ: `xz > y²` under `GrLex`, `xz < y²` under `GrRevLex` (both
pinned).

**Division and normal form.** `reduce_by_set(f, G)` is the multivariate
division algorithm: repeatedly take the leading term of the running
polynomial; if some `LT(gᵢ)` divides it (first such `i` in list order),
subtract the multiple, else move it to the remainder. The leading
monomial is removed exactly after each step, so rounding cannot loop it.
When `G` is a Gröbner basis the remainder (normal form) is unique and
`f ∈ ⟨G⟩ ⇔ remainder = 0` — over exact arithmetic; here, up to the
cancellation rule above.

**S-polynomial and Buchberger.** With `L = lcm(LM f, LM g)`,
`S(f, g) = (L / LT f)·f − (L / LT g)·g`. *Buchberger's criterion:* `G`
is a Gröbner basis iff every `S(gᵢ, gⱼ)` reduces to 0 by `G`.
`try_groebner_basis` makes the inputs monic, processes pairs in FIFO
order, skips pairs with coprime leading monomials (Buchberger's first
criterion — such S-polynomials always reduce to 0), adds non-zero
remainders, then reduces: monic, drop elements whose leading monomial is
divisible by another's, tail-reduce. The output is the *reduced*
Gröbner basis, unique for a given ideal and order in exact arithmetic.

**Elimination theorem.** If `G` is a lex Gröbner basis of `I ⊂
k[x₀,…,x₍ₙ₋₁₎]`, then `G ∩ k[xₗ,…,x₍ₙ₋₁₎]` is a Gröbner basis of the
`l`-th elimination ideal `Iₗ = I ∩ k[xₗ,…,x₍ₙ₋₁₎]`. `elimination_ideal`
returns exactly that filter. A point of `V(Iₗ)` is a *necessary*
condition for extending to a solution (Extension Theorem: sufficient
only when the relevant leading coefficients do not vanish there) — so
`can_extend` is necessary, not sufficient.

**Finiteness and solving.** `V(I)` over ℂ is finite iff for every
variable `xᵥ` some leading monomial of `G` is a pure power `xᵥᵏ`.
`try_solve_elimination` checks that, then back-substitutes from the last
variable: substitute known values into the basis elements that involve
only `xᵥ` and later variables, find all real roots of the resulting
univariate polynomials (bisection between critical points, recursively;
double roots caught at critical points), and keep roots that satisfy
every such element to relative tolerance `1e-6`. Finally every original
generator must vanish to the same tolerance.

**Dimension** (`AffineVariety::dimension`): from a `GrRevLex` basis,
the largest set of variables containing no leading monomial's support —
the dimension of `V(I)` over ℂ (Cox–Little–O'Shea §9.3). `None` means
the variety is empty (basis contains a constant) or the computation did
not run (`n > 20` or a size limit). The empty equation list gives `n`.

**Nullstellensatz.** Over ℂ, `V(I) = ∅ ⇔ 1 ∈ I`. Real emptiness is
weaker and not decided here: `x² + 1` has reduced basis `{x² + 1}`, not
`{1}`, yet no real points. `AgentSolution::consistent` reports real
points found, which is the question an application usually means.

**Radical containment** (`AffineVariety::is_contained_in`): Rabinowitsch
trick — `f ∈ √I ⇔ 1 ∈ I + ⟨1 − t f⟩`; computed with one extra variable
and a `GrRevLex` basis. By the strong Nullstellensatz this decides
`V(I) ⊆ V(f)` over ℂ.

**Ideal intersection** (`Ideal::intersection`): `I ∩ J = (t·I + (1−t)·J)
∩ k[x]`, eliminating a new first variable `t` under `Lex`.

**Varieties.** `V(I) ∪ V(J) = V(I·J)` (`union` multiplies equations
pairwise) and `V(I) ∩ V(J) = V(I + J)` (`intersection` concatenates).
Jacobian criterion: for `I` radical and equidimensional of dimension
`d`, `p ∈ V` is singular iff `rank J(p) < n − d`; `is_singular_point`
computes exactly that rank test (via `nalgebra` rank with tolerance
`tol`) and is meaningful only under that hypothesis.

**Bézout.** Two plane curves of degrees `d₁, d₂` with no common
component meet in exactly `d₁·d₂` points of the **complex projective**
plane, counted with multiplicity. `bezout_count` returns `d₁·d₂`
(saturating) without checking for a common component. `verify_bezout`
searches only real affine points in a box, so `verified == true` means
"the bound is met by `d₁·d₂` transverse real points"; `false` is the
normal outcome when some intersections are complex, at infinity, or
tangent. `intersection_multiplicity` returns 1 for transverse (gradient
cross product `> 1e-6 × |∇f||∇g|`, by central differences with step
`1e-6`) and 0 otherwise — higher multiplicities are not computed.

**Size limits** (constants in `groebner.rs`): ≤ 64 variables, ≤ 128 basis
elements, ≤ 2000 terms per polynomial, total degree ≤ 200, ≤ 20 000
division steps; solver: univariate degree ≤ 64, ≤ 1024 solutions;
dimension: ≤ 20 variables; `vanishing_ideal`: ≤ 16 points in ≤ 8
variables.

What is proved vs tested: the algorithms are the textbook ones whose
correctness is proved in exact arithmetic (references). This
implementation is *tested*: unit tests per module, `tests/regressions.rs`
(60 random two-root systems with integer roots in `[-20, 20]` all
recovered; 40 random 9-point vanishing ideals checked for vanishing),
and `tests/textbook_invariants.rs` (the worked numbers below, and the
monomial-order table exhaustively over the 9 ordered pairs of degree-2
monomials in two variables).

## Worked examples

All numbers below are asserted in `tests/textbook_invariants.rs` and in
the doctests of this README.

**Gröbner basis by hand.** `I = ⟨x² − 1, xy − 1⟩`, lex with `x > y`.
`S = y·(x² − 1) − x·(xy − 1) = x − y`. Reducing by `x − y`: `xy − 1 →
y² − 1`. Reduced basis `{x − y, y² − 1}`, so `V(I) = {(1,1), (−1,−1)}`
and the normal form of `x²` is `1`.

```rust
use lau_algebraic_geometry::*;
use lau_algebraic_geometry::groebner::{is_groebner_basis, normal_form};
use lau_algebraic_geometry::elimination::try_solve_elimination;

let r = PolynomialRing::new(2, MonomialOrder::Lex);
let f = r.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])]); // x^2 - 1
let g = r.from_raw(vec![(1.0, vec![1, 1]), (-1.0, vec![0, 0])]); // xy - 1
let gb = try_groebner_basis(&[f.clone(), g.clone()], MonomialOrder::Lex).unwrap();
assert_eq!(gb.len(), 2);
assert!(is_groebner_basis(&gb));
let x2 = r.from_raw(vec![(1.0, vec![2, 0])]);
assert!(normal_form(&x2, &gb).sub(&r.constant(1.0)).is_zero());

let mut sols = try_solve_elimination(&[f, g], 2).unwrap();
sols.sort_by(|a, b| a[0].total_cmp(&b[0]));
assert_eq!(sols.len(), 2);
assert!((sols[0][0] + 1.0).abs() < 1e-9 && (sols[1][1] - 1.0).abs() < 1e-9);
```

**Ideal membership.** `xy ∈ ⟨x, y⟩`, `x + 1 ∉ ⟨x, y⟩`; `x ∉ ⟨x³⟩` but
`x ∈ √⟨x³⟩`.

```rust
use lau_algebraic_geometry::*;
let r = PolynomialRing::new(2, MonomialOrder::Lex);
let (x, y) = (r.variable(0), r.variable(1));
let i = Ideal::new(vec![x.clone(), y.clone()], r.clone());
assert!(i.contains(&x.mul(&y)));
assert!(!i.contains(&x.add(&r.constant(1.0))));

let cube = Ideal::new(vec![x.mul(&x).mul(&x)], r.clone());
assert!(!cube.contains(&x));
assert!(!cube.radical_contains(&x, 2)); // tries x, x^2 only
assert!(cube.radical_contains(&x, 3));
```

**Varieties and dimension.** `V(x² − 1)` is the two lines `x = ±1`;
`V(x) ∪ V(y) = V(xy)` has dimension 1; `V(x, y)` is a point.

```rust
use lau_algebraic_geometry::*;
let r = PolynomialRing::new(2, MonomialOrder::Lex);
let (x, y) = (r.variable(0), r.variable(1));
let lines = AffineVariety::new(vec![x.mul(&x).sub(&r.constant(1.0))], r.clone());
assert!(lines.contains_point(&[1.0, 99.0], 1e-10));
assert!(!lines.contains_point(&[0.0, 0.0], 1e-10));

let axes = AffineVariety::new(vec![x.clone()], r.clone())
    .union(&AffineVariety::new(vec![y.clone()], r.clone()));
assert!(axes.contains_point(&[0.0, 5.0], 1e-10));
assert_eq!(axes.dimension(), Some(1));
assert!(axes.is_singular_point(&[0.0, 0.0], 1e-9)); // the crossing
assert!(!axes.is_singular_point(&[0.0, 3.0], 1e-9));
assert_eq!(AffineVariety::new(vec![x, y], r).dimension(), Some(0));
```

**Bézout.** Unit circle and `y = x`: bound `2·1 = 2`, met by
`(±1/√2, ±1/√2)`. Circles of radius 1 and 2: bound 4, no real points,
`verified == false`.

```rust
use lau_algebraic_geometry::*;
use lau_algebraic_geometry::bezout::verify_bezout;
let r = PolynomialRing::new(2, MonomialOrder::Lex);
let circle = r.from_raw(vec![(1.0, vec![2, 0]), (1.0, vec![0, 2]), (-1.0, vec![0, 0])]);
let diag = r.from_raw(vec![(1.0, vec![1, 0]), (-1.0, vec![0, 1])]);
let res = verify_bezout(&circle, &diag, 2.0, 0);
assert_eq!(res.theoretical_count, 2);
assert!(res.verified);
assert!((res.found_intersections[0].0.abs() - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-9);

let big = r.from_raw(vec![(1.0, vec![2, 0]), (1.0, vec![0, 2]), (-4.0, vec![0, 0])]);
let none = verify_bezout(&circle, &big, 5.0, 0);
assert_eq!(none.theoretical_count, 4);
assert!(none.found_intersections.is_empty() && !none.verified);
```

**Constraint systems.** `x + y = 10, x − y = 2` has the single solution
`(6, 4)`; `x² + 1 = 0` is solved completely and has no real solution.

```rust
use lau_algebraic_geometry::agent_constraints::*;
let mut sys = AgentConstraintSystem::new(2, vec!["x".into(), "y".into()]);
let r = sys.ring.clone();
sys.add_resource_constraint(&[1.0, 1.0], 10.0, "x + y = 10");
sys.add_equality("x - y = 2",
    r.from_raw(vec![(1.0, vec![1, 0]), (-1.0, vec![0, 1]), (-2.0, vec![0, 0])]));
let s = solve_agent_constraints(&sys);
assert!(s.consistent && s.complete);
assert_eq!(s.num_solutions, 1);
assert!((s.solutions[0][0] - 6.0).abs() < 1e-9 && (s.solutions[0][1] - 4.0).abs() < 1e-9);

let mut sq = AgentConstraintSystem::new(1, vec!["x".into()]);
let p = sq.ring.from_raw(vec![(1.0, vec![2]), (1.0, vec![0])]);
sq.add_equality("x^2 + 1 = 0", p);
let s = solve_agent_constraints(&sq);
assert!(s.complete && !s.consistent); // complex zeros only
```

**Proving ground.** `cargo run --release --example proving_ground`
prints `iterations=20 count_checksum=210`; identical on Jetson AGX Thor
(aarch64) and ProArt WSL2 (x86_64), 2026-12-26, with single-run wall
times of 0.011–0.019 ms (timer-resolution scale; a smoke measurement,
not a benchmark). See `docs/THOR-PROVING-GROUND.md`.

## API guide

Everything is re-exported or reachable under its module. Costs are for
`t` terms, `k` generators; Buchberger's worst case is doubly exponential
in the number of variables, which is why the size limits exist.

### `polynomial` — `Term`, `Polynomial`, `PolynomialRing`

| Signature | Behaviour / failure mode |
|---|---|
| `PolynomialRing::new(num_vars: usize, order: MonomialOrder) -> Self` | never fails |
| `ring.zero() / ring.constant(c: f64) / ring.variable(idx: usize) -> Polynomial` | `variable(idx ≥ n)` → constant **NaN** |
| `ring.from_raw(terms: Vec<(f64, Vec<u32>)>) -> Polynomial` | merges like terms; exponent lengths **not** checked here |
| `Polynomial::{zero, constant, from_term, variable}` | same as the ring helpers |
| `add / sub / mul(&self, &Polynomial) -> Polynomial` | O(t₁+t₂) / O(t₁t₂) plus a sort; no ring check |
| `scalar_mul(c: f64)`, `homogenize()` (new variable appended last) | infallible |
| `evaluate(&self, point: &[f64]) -> f64` | a missing coordinate reads as **NaN** |
| `vanishes_at(point, tol) -> bool` | `|f(p)| < tol`, absolute |
| `leading_term() -> Option<&Term>`, `leading_monomial() -> Option<Vec<u32>>`, `leading_coefficient() -> Option<f64>` | `None` for zero |
| `divide_by_term(&Term) -> Option<Polynomial>` | `None` unless the term divides every term |
| `total_degree() -> u32` (0 for zero), `is_zero`, `is_homogeneous`, `num_terms`, `simplify` | infallible |
| `Term::quotient(&self, other: &Term) -> Term` | `other / self`; zero `self.coeff` → inf/NaN |

### `groebner`

| Signature | Behaviour / failure mode |
|---|---|
| `try_groebner_basis(&[Polynomial], MonomialOrder) -> Result<Vec<Polynomial>, String>` | reduced basis; `Ok(vec![])` for empty input. `Err("input is not finite, not of one size, or too large")` for NaN/∞ coefficients, mixed `num_vars`, exponent length ≠ `num_vars`, > 64 variables, > 2000 terms or degree > 200; `Err("too many generators")` > 128; `Err("Groebner basis passed the size limits")` / `Err("reduction passed the size limits")` mid-run |
| `groebner_basis(..) -> Vec<Polynomial>` | same, with any error as an **empty** vector (unambiguous: non-zero input never has an empty basis) |
| `s_polynomial(&f, &g) -> Polynomial` | zero if either is zero |
| `reduce_by_set(&f, &[g]) -> (Vec<Polynomial>, Polynomial)` | quotients, remainder; past 20 000 steps / limits the remainder is constant **NaN** |
| `normal_form(&f, &gb) -> Polynomial` | remainder of the above |
| `is_groebner_basis(&[Polynomial]) -> bool` | O(k²) reductions |

### `ideal::Ideal`

`new(generators, ring)` drops zero generators; `zero(ring)`; `is_zero`;
`num_generators`; `sum` (concatenate), `product` (pairwise products);
`contains(&f) -> bool` (**false** also when the basis could not be
computed — false is "no or unknown"); `contains_ideal`, `equals`
(mutual containment); `radical_contains(&f, max_power: u32) -> bool`
(tries `m = 1..=min(max_power, 64)`); `intersection(&other) -> Ideal`
(single **NaN** generator if the rings differ, `n ≥ 64`, or the basis
fails). `sum`/`product` check ring sizes only by `debug_assert`.

### `elimination`

| Signature | Behaviour / failure mode |
|---|---|
| `elimination_ideal(&[Polynomial], l: usize) -> Vec<Polynomial>` | lex basis ∩ k[xₗ,…]; empty for empty input or `l ≥ n`; single **NaN** constant on basis failure |
| `can_extend(&[Polynomial], l, partial: &[f64]) -> bool` | necessary condition only; `false` if `partial.len() ≠ n − l` |
| `try_solve_elimination(&[Polynomial], num_vars) -> Result<Vec<Vec<f64>>, String>` | all real solutions; `Ok(vec![])` when 1 ∈ I. `Err("need equations in num_vars variables")`, any `try_groebner_basis` error, `Err("not finitely many solutions")`, `Err("lost precision during back-substitution")`, `Err("degree above 64")`, `Err("too many solutions")` (> 1024) |
| `solve_elimination(..) -> Vec<Vec<f64>>` | any error as empty — **ambiguous** with "no real solutions"; prefer `try_` |

### `variety`

`AffineVariety::new(equations, ring)`, `empty(ring)` (equation `1`),
`contains_point(&[f64], tol)`, `dimension() -> Option<usize>`,
`jacobian_at(&[f64]) -> Vec<Vec<f64>>`, `is_singular_point(&[f64], tol)
-> bool` (false off the variety, for wrong point length, unknown
dimension, or non-finite Jacobian), `union`, `intersection`,
`is_contained_in(&other) -> bool` (false also when not computed),
`num_equations`. `ProjectiveVariety::new`, `from_affine(&[Polynomial],
&PolynomialRing)` (homogenises each equation — the projective closure
only if the input is a Gröbner basis for a graded order),
`contains_projective_point` (rejects the zero vector and wrong length),
`dimension() -> Option<usize>` (`None` if not homogeneous, empty, or not
computed), `is_well_defined`, `degree() -> u32` (product of equation
degrees: the true degree only for a complete intersection).
`vanishing_ideal(&[Vec<f64>], &PolynomialRing) -> Ideal` returns a
**NaN** generator when it fails its own check (vanishing at every point
and exactly one standard monomial per distinct point); with small
integer points this is rare up to 4 points, about half the time at 9,
and nearly always at 16.

### `bezout`

`bezout_count(&f, &g) -> u32`; `find_intersections(&f, &g,
search_range: f64, _resolution: usize) -> Vec<(f64, f64)>` (real points
with `|x|, |y| ≤ search_range`; empty for a common component or solver
failure; `resolution` is ignored); `intersection_multiplicity(&f, &g,
(f64, f64)) -> u32` (1 or 0); `verify_bezout(..) -> BezoutResult
{ theoretical_count, found_intersections, total_multiplicity, verified }`.

### `agent_constraints`

`AgentConstraintSystem::new(num_vars, labels)` (lex ring);
`add_equality(&str, Polynomial)`; `add_resource_constraint(&[f64],
limit, &str)` — the **equation** `Σ cᵢxᵢ = limit` (NaN if more
coefficients than variables); `satisfies(&[f64], tol)` — equalities,
resource and behavioural constraints need `|f| < tol`, inequalities
need `f > −tol`; `equality_polynomials()` (only `Equality` kind).
`solve_agent_constraints(&system) -> AgentSolution { solutions,
consistent, num_solutions, groebner_basis, complete }`: inequalities
filter, everything else is an equation; `complete == false` means the
list is not the whole solution set (positive-dimensional or failed), so
an empty list then says nothing. Builders: `resource_allocation(n,
total, &mins)` (one equation, `xᵢ ≥ minᵢ` inequalities — with `n ≥ 2`
never `complete`), `production_constraints(n, &powers, input, output)`
(`Σxᵢ = input`, `Σxᵢ^pᵢ = output`; non-integer or negative powers make
it NaN).

No function in the library panics on the inputs described above; panics
are confined to tests.

## Honest limitations

- `f64` throughout; results are not certified. Cancellation threshold
  `1e-10` relative, solver tolerance `1e-6` relative.
- Real solutions only; clustered roots (closer than ~`1e-6` relative)
  can merge or be missed.
- Plain Buchberger, FIFO pair selection, first criterion only.
  Exponential blow-up is stopped by the size limits listed in Theory.
- No polynomial factorisation, primary decomposition, Hilbert series,
  syzygies, or resultants.
- `intersection_multiplicity` distinguishes only transverse (1) from
  not (0).
- `solve_elimination`, `groebner_basis`, `Ideal::contains`,
  `is_contained_in` collapse "failed" into an ordinary-looking answer;
  the `try_` functions say why.
- `std` only; `serde` derives on the data types.

## Not this? Look next

- **Need exact (rational/finite-field) Gröbner bases or a certificate?**
  Use a computer-algebra system (Singular, Macaulay2, SageMath) — this
  crate is floating point and refuses nothing on conditioning grounds.
- **Need max-plus / min-plus polynomials, tropical curves, Newton
  polytopes?** Use
  [lau-tropical-geometry](https://github.com/SuperInstance/lau-tropical-geometry)
  — it works over the tropical semiring; this crate works over ℝ.
- **Need linear systems, decompositions, or condition numbers?** Use
  [lau-matrix-analysis](https://github.com/SuperInstance/lau-matrix-analysis)
  or `nalgebra`; a Gröbner basis of linear equations is Gaussian
  elimination done slowly.
- **Need manifolds, tangent bundles, differential forms?** Use
  [lau-differential-topology](https://github.com/SuperInstance/lau-differential-topology);
  for homology of a space, use
  [lau-algebraic-topology](https://github.com/SuperInstance/lau-algebraic-topology).
- **Need polynomial *fitting* or interpolation from data?** Use
  [lau-approximation-theory](https://github.com/SuperInstance/lau-approximation-theory);
  this crate takes the polynomials as given.

## Goes with

- Recipe — feasibility of a polynomial model: build equations with
  `PolynomialRing::from_raw` (`Vec<(f64, Vec<u32>)>` in) →
  `try_groebner_basis` (`Result<Vec<Polynomial>, String>`) →
  `AffineVariety::dimension` (`Option<usize>`: 0 = finitely many) →
  `try_solve_elimination` (`Result<Vec<Vec<f64>>, String>`, real points)
  → feed points (`Vec<f64>`) to a downstream optimiser or simulator.
- Recipe — invariant check: a conservation law `g(x) = 0` and model
  equations `I`: `AffineVariety::is_contained_in` tells whether every
  complex solution of `I` satisfies `g` (radical membership).
- Arriving from
  [lau-tropical-geometry](https://github.com/SuperInstance/lau-tropical-geometry)
  because tropical intersection counts suggested how many solutions to
  expect? Compare against `bezout_count` and `try_solve_elimination`
  here.
- [lau-matrix-analysis](https://github.com/SuperInstance/lau-matrix-analysis):
  ranks and conditioning of `jacobian_at` output (`Vec<Vec<f64>>`).
- Map: synergy `INTERCONNECTIONS.md` (SuperInstance estate catalog).

## Help improve / expand

Each item is sized for one sitting.

- **Buchberger's second (chain) criterion.** Touch `try_groebner_basis`
  in `src/groebner.rs`. Pin: every basis in `tests/` is unchanged
  (`sub(..).is_zero()` per element). Done: `cargo test` green and fewer
  S-polynomials reduced (add a counter in a test-only path).
- **Typed errors.** Replace `Result<_, String>` with an `enum
  GroebnerError` implementing `std::error::Error`, additively via new
  `try_*_typed` functions. Done: one test per variant listed in the API
  guide.
- **Intersection multiplicity > 1.** Implement the local-ring dimension
  for a point by a standard basis or by the resultant at the point in
  `src/bezout.rs`. Pin: `y − x²` and `y` meet at the origin with
  multiplicity 2.
- **Falsify a worked number.** Any input on which a Theory claim (e.g.
  finiteness test, dimension) gives the wrong answer for a well-scaled
  integer system is a bug — add it to `tests/textbook_invariants.rs`.

## References

- Cox, D., Little, J., O'Shea, D. (2015). *Ideals, Varieties, and
  Algorithms*, 4th ed. Springer UTM. (Division algorithm ch. 2;
  Buchberger ch. 2 §7–10; Elimination and Extension theorems ch. 3;
  Nullstellensatz ch. 4; dimension ch. 9; Bézout ch. 8 §7.)
- Buchberger, B. (1965). *Ein Algorithmus zum Auffinden der
  Basiselemente des Restklassenringes nach einem nulldimensionalen
  Polynomideal*. PhD thesis, Universität Innsbruck.
- Rabinowitsch, J. L. (1930). Zum Hilbertschen Nullstellensatz.
  *Mathematische Annalen* 102, 520.
- Fulton, W. (1969). *Algebraic Curves*. Benjamin. (Intersection
  multiplicity, Bézout's theorem.)

MIT. Dependencies: `nalgebra`, `serde`.
