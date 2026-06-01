# lau-algebraic-geometry

> **Computational algebraic geometry in pure Rust** — polynomial rings, ideals, Gröbner bases, elimination theory, Bézout's theorem, and agent constraint solving.

Part of the [PLATO/LAU](https://github.com/SuperInstance) ecosystem.

---

## What This Does

`lau-algebraic-geometry` implements the core algorithms of computational algebraic geometry:

- **Multivariate polynomials** — arithmetic, evaluation, division, homogenization over ℚ (f64)
- **Monomial orderings** — lex, grlex, grevlex with full comparison
- **Polynomial ideals** — creation, membership testing, sum, product, intersection, equality
- **Gröbner bases** — Buchberger's algorithm with S-polynomials, reduction, and minimization
- **Affine and projective varieties** — point membership, dimension, Jacobians, singular points, union, intersection
- **Elimination theory** — elimination ideals, extension theorem, back-substitution solver
- **Bézout's theorem** — intersection counting and approximate intersection finding with Newton refinement
- **Agent constraint solving** — model behavioral constraints as polynomial systems and solve them

This is the mathematical backbone that lets the PLATO platform reason about conservation laws, agent interactions, and constraint satisfaction algebraically.

---

## The Key Idea

> **Geometry is computation.** Algebraic varieties encode the solution sets of polynomial systems; Gröbner bases give us an algorithmic handle on them.

Instead of treating agent constraints as ad-hoc linear systems, `lau-algebraic-geometry` models them as polynomial ideals and uses elimination theory to solve them exactly (or approximately when the system is non-trivial). This means:

1. **Conservation laws** become polynomial equations (e.g., x₁ + x₂ + x₃ = E)
2. **Agent interactions** become ideal intersections (joint constraints = shared zero sets)
3. **Solvability** is checked via Gröbner basis computation (consistent iff 1 ∉ ideal)
4. **Degrees of freedom** are read off from elimination ideals and dimension heuristics

---

## Install

```bash
cargo add lau-algebraic-geometry
```

Or in `Cargo.toml`:

```toml
[dependencies]
lau-algebraic-geometry = "0.1"
```

Requires **Rust 2021 edition**. Dependencies: `serde`, `nalgebra`.

---

## Quick Start

### Create Polynomials

```rust
use lau_algebraic_geometry::*;
use lau_algebraic_geometry::monomial_order::MonomialOrder;

let ring = PolynomialRing::new(2, MonomialOrder::Lex);

// x² - 1
let p = ring.from_raw(vec![
    (1.0, vec![2, 0]),   // x²
    (-1.0, vec![0, 0]),  // -1
]);

// Evaluate at x=1, y=anything
assert!(p.vanishes_at(&[1.0, 0.0], 1e-10));  // 1² - 1 = 0
assert!(!p.vanishes_at(&[2.0, 0.0], 1e-10)); // 2² - 1 ≠ 0
```

### Polynomial Arithmetic

```rust
let x = ring.variable(0);
let y = ring.variable(1);

// (x + 1)(x - 1) = x² - 1
let p1 = x.add(&ring.constant(1.0));
let p2 = x.sub(&ring.constant(1.0));
let prod = p1.mul(&p2);

assert!((prod.evaluate(&[2.0, 0.0]) - 3.0).abs() < 1e-10);
```

### Ideals and Membership

```rust
// Ideal I = <x, y>
let ideal = Ideal::new(vec![x, y], ring.clone());

// x*y ∈ I? Yes.
let xy = ring.from_raw(vec![(1.0, vec![1, 1])]);
assert!(ideal.contains(&xy));

// x + 1 ∈ I? No.
assert!(!ideal.contains(&ring.from_raw(vec![
    (1.0, vec![1, 0]),
    (1.0, vec![0, 0]),
])));
```

### Gröbner Bases

```rust
// I = <x² - 1, xy - 1>
let f = ring.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])]);
let g = ring.from_raw(vec![(1.0, vec![1, 1]), (-1.0, vec![0, 0])]);

let gb = groebner_basis(&[f, g], MonomialOrder::Lex);
assert!(groebner::is_groebner_basis(&gb));
```

### Varieties

```rust
// V(x² - 1) — the points x=±1
let v = AffineVariety::new(vec![
    ring.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])])
], ring.clone());

assert!(v.contains_point(&[1.0, 99.0], 1e-10));
assert!(v.contains_point(&[-1.0, 0.0], 1e-10));
assert!(!v.contains_point(&[0.0, 0.0], 1e-10));

// Union: V(x) ∪ V(y) = V(xy)
let v1 = AffineVariety::new(vec![ring.variable(0)], ring.clone());
let v2 = AffineVariety::new(vec![ring.variable(1)], ring.clone());
let union = v1.union(&v2);
assert!(union.contains_point(&[0.0, 5.0], 1e-10));
assert!(!union.contains_point(&[1.0, 1.0], 1e-10));
```

### Solving Agent Constraints

```rust
use lau_algebraic_geometry::agent_constraints::*;

let mut system = AgentConstraintSystem::new(2, vec!["x".into(), "y".into()]);

// x + y = 10
let f1 = system.ring.from_raw(vec![(1.0, vec![1, 0]), (1.0, vec![0, 1])]);
system.add_equality("x + y = 10", f1.sub(&system.ring.constant(10.0)));

// x - y = 2
let f2 = system.ring.from_raw(vec![(1.0, vec![1, 0]), (-1.0, vec![0, 1])]);
system.add_equality("x - y = 2", f2.sub(&system.ring.constant(2.0)));

let result = solve_agent_constraints(&system);
assert!(result.consistent);
// Solutions: x = 6, y = 4
```

---

## API Reference

### `polynomial` Module

#### `Term`
A monomial: coefficient × product of variables with exponents.

| Method | Description |
|---|---|
| `new(coeff, exponents)` | Create a term |
| `total_degree()` | Sum of exponents |
| `multiply(&other)` | Multiply two terms (add exponents, multiply coefficients) |
| `divides(&other)` | True if all exponents ≤ other's |
| `quotient(&other)` | Compute self / other (assumes divisibility) |

#### `Polynomial`
Multivariate polynomial stored as a `Vec<Term>` with monomial ordering.

| Method | Description |
|---|---|
| `zero(n, order)` | Zero polynomial in n variables |
| `constant(c, n, order)` | Constant polynomial |
| `variable(idx, n, order)` | Single variable xᵢ |
| `from_term(term, n, order)` | Polynomial from one term |
| `add(&other)` / `sub(&other)` / `mul(&other)` | Arithmetic |
| `scalar_mul(c)` | Multiply by scalar |
| `evaluate(point)` | Evaluate at a point |
| `vanishes_at(point, tol)` | Check if point is approximate root |
| `leading_term()` | Leading term under monomial order |
| `leading_monomial()` | Exponent vector of leading term |
| `leading_coefficient()` | Coefficient of leading term |
| `total_degree()` | Maximum total degree across terms |
| `is_zero()` | Empty or all coefficients zero |
| `simplify()` | Collect like terms, remove near-zero |
| `is_homogeneous()` | All terms have same total degree |
| `homogenize()` | Add homogenizing variable to make homogeneous |
| `divide_by_term(&divisor)` | Exact division by a single term |

#### `PolynomialRing`
Factory for polynomials in a common ring.

| Method | Description |
|---|---|
| `new(n, order)` | Ring with n variables and monomial order |
| `zero()` / `constant(c)` / `variable(i)` | Construct polynomials |
| `from_raw(vec![(coeff, exp), ...])` | Build from raw term data |

### `monomial_order` Module

#### `MonomialOrder`
Enum: `Lex`, `GrLex`, `GrRevLex`.

| Method | Description |
|---|---|
| `compare(&a, &b)` | Compare two exponent vectors; returns `Ordering` |

**Lex:** Compare variables left-to-right. x > y > z.
**GrLex:** Total degree first, then lex tiebreak.
**GrRevLex:** Total degree first, then prefer *smaller* exponent in the *last* variable.

### `ideal` Module

#### `Ideal`
A polynomial ideal ⟨f₁, ..., fₖ⟩.

| Method | Description |
|---|---|
| `new(generators, ring)` | Create from generators (zeros filtered) |
| `zero(ring)` | The zero ideal {0} |
| `contains(&f)` | Ideal membership via Gröbner basis reduction |
| `sum(&other)` | I + J = ⟨gens(I) ∪ gens(J)⟩ |
| `product(&other)` | I · J = ⟨fᵢgⱼ⟩ |
| `intersection(&other)` | I ∩ J via auxiliary variable elimination |
| `contains_ideal(&other)` | I ⊇ J (every generator of J in I) |
| `equals(&other)` | I = J (mutual containment) |
| `radical_contains(&f, max_power)` | Simplified radical membership: check fᵐ ∈ I |

### `groebner` Module

| Function | Description |
|---|---|
| `s_polynomial(&f, &g)` | S-polynomial of two polynomials |
| `groebner_basis(&gens, order)` | Buchberger's algorithm → reduced Gröbner basis |
| `is_groebner_basis(&basis)` | Verify all S-polynomials reduce to 0 |
| `reduce_by_set(&f, &g)` | Multivariate division → (quotients, remainder) |
| `normal_form(&f, &gb)` | Normal form of f w.r.t. Gröbner basis |

**Algorithm:** Buchberger's algorithm with S-polynomial criterion, monic normalization, redundancy removal, and tail reduction. Capped at 500 iterations.

### `variety` Module

#### `AffineVariety`
Zero set V(f₁, ..., fₖ) in affine space 𝔸ⁿ.

| Method | Description |
|---|---|
| `new(equations, ring)` | Create from defining polynomials |
| `contains_point(&point, tol)` | All equations vanish at point |
| `dimension()` | Heuristic dimension (n - #equations, clamped) |
| `jacobian_at(&point)` | Numerical Jacobian matrix |
| `is_singular_point(&point, tol)` | Check if Jacobian vanishes at a point on V |
| `union(&other)` | V(I) ∪ V(J) = V(I·J) |
| `intersection(&other)` | V(I) ∩ V(J) = V(I+J) |

#### `ProjectiveVariety`
Zero set in projective space ℙⁿ from homogeneous equations.

| Method | Description |
|---|---|
| `from_affine(&eqs, &ring)` | Homogenize affine equations |
| `is_well_defined()` | All equations are homogeneous |
| `degree()` | Product of defining equation degrees |
| `dimension()` | Heuristic projective dimension |

#### `vanishing_ideal`
`vanishing_ideal(&points, &ring) → Ideal` — constructs the ideal of polynomials vanishing at all given points: for each variable xᵢ, generates Π(xᵢ - pⱼᵢ).

### `elimination` Module

| Function | Description |
|---|---|
| `elimination_ideal(&gens, l)` | l-th elimination ideal I ∩ k[xₗ₊₁, ..., xₙ] via lex Gröbner basis |
| `can_extend(&gens, l, &partial)` | Extension theorem: can partial solution extend to full? |
| `solve_elimination(&gens, n)` | Solve by elimination + back-substitution + bisection root finding |

### `bezout` Module

| Function | Description |
|---|---|
| `bezout_count(&f, &g)` | Bézout bound: deg(f) × deg(g) |
| `find_intersections(&f, &g, range, resolution)` | Approximate intersection points via grid search + Newton refinement |
| `intersection_multiplicity(&f, &g, point)` | Simplified multiplicity at a point |
| `verify_bezout(&f, &g, range, resolution)` | Count intersections and compare to Bézout bound |

### `agent_constraints` Module

#### `AgentConstraintSystem`
Model agent behavior as polynomial constraints.

| Method | Description |
|---|---|
| `new(n, labels)` | Create system with n variables |
| `add_equality(desc, poly)` | Add f = 0 constraint |
| `add_resource_constraint(&coeffs, limit, desc)` | Add Σ cᵢxᵢ = limit |
| `satisfies(&point, tol)` | Check if a point satisfies all constraints |

#### `ConstraintSolution`
| Field | Description |
|---|---|
| `solutions` | Approximate solution points |
| `groebner_basis` | Gröbner basis of the constraint ideal |
| `consistent` | Whether the system has solutions |
| `num_solutions_found` | Count of approximate solutions |

#### `solve_agent_constraints(&system) → ConstraintSolution`
Solves the system via Gröbner basis + elimination.

#### Pre-built systems
- `resource_allocation(n, total, per_agent)` — distributive resource constraints
- `production_constraints(n, powers, input, output)` — production function constraints

---

## How It Works

### Buchberger's Algorithm

```
Input: generators {f₁, ..., fₖ}
Output: reduced Gröbner basis G

1. G ← {f₁, ..., fₖ}
2. Repeat:
   a. For each pair (fᵢ, fⱼ) in G:
      - Compute S(fᵢ, fⱼ)
      - Reduce S w.r.t. G
      - If remainder r ≠ 0, add r to G
   b. If no new elements added, stop
3. Reduce G: make monic, remove redundant, tail-reduce
```

### S-Polynomial

```
S(f, g) = (LCM(LM(f), LM(g)) / LT(f)) · f − (LCM(LM(f), LM(g)) / LT(g)) · g
```

This cancels the leading terms, exposing potential new relations.

### Elimination Theory

Given ideal I ⊂ k[x₁, ..., xₙ] with lex-order Gröbner basis G:

```
I ∩ k[xₗ₊₁, ..., xₙ] = { g ∈ G : g involves only xₗ₊₁, ..., xₙ }
```

This is the **Elimination Theorem** — the single most powerful tool for solving polynomial systems. It reduces multivariate solving to a sequence of univariate problems.

### Bézout's Theorem

Two plane curves of degrees d₁ and d₂ with no common component intersect in exactly d₁ · d₂ points (counted with multiplicity over ℂ).

```
intersection_count(C₁, C₂) = deg(C₁) × deg(C₂)
```

---

## The Math

### Polynomial Rings

Let k be a field (here: ℝ with f64 arithmetic). The polynomial ring k[x₁, ..., xₙ] consists of finite sums:

$$f = \sum_i c_i \cdot x_1^{a_{i1}} \cdots x_n^{a_{in}}$$

where $c_i \in k$ and $a_{ij} \in \mathbb{N}$.

### Ideals

An **ideal** I = ⟨f₁, ..., fₖ⟩ is the set of all k-linear combinations of generators:

$$I = \{ h_1 f_1 + \cdots + h_k f_k \mid h_i \in k[x_1, \ldots, x_n] \}$$

**Ideal membership** is decidable via Gröbner bases: f ∈ I iff the normal form of f w.r.t. a Gröbner basis of I is 0.

### Varieties

The **affine variety** V(I) is the zero set:

$$V(I) = \{ p \in k^n \mid f(p) = 0 \text{ for all } f \in I \}$$

Operations:
- V(I) ∪ V(J) = V(I · J)
- V(I) ∩ V(J) = V(I + J)
- V(I) ⊆ V(J) iff √J ⊆ √I

### Hilbert's Nullstellensatz (weak form)

Over an algebraically closed field: V(I) = ∅ iff 1 ∈ I.

This crate checks consistency by testing whether the Gröbner basis contains 1.

### Monomial Orders

A **monomial order** is a total order on monomials compatible with multiplication:

| Order | Definition |
|---|---|
| **Lex** | Compare leftmost differing variable |
| **GrLex** | Compare total degree, then lex |
| **GrRevLex** | Compare total degree, then prefer smaller last variable |

Lex order enables elimination. GrRevLex often produces smaller Gröbner bases.

### Jacobian and Singular Points

The **Jacobian matrix** of a variety V(f₁, ..., fₘ) at point p:

$$J_{ij}(p) = \frac{\partial f_i}{\partial x_j}\bigg|_p$$

A point p ∈ V is **singular** if rank(J(p)) drops below the expected value (simplified here as all partials zero).

### Intersection Multiplicity

At a simple intersection point p of curves f and g, the multiplicity is determined by the local ring:

$$m_p(f, g) = \dim_k \mathcal{O}_p / \langle f, g \rangle$$

This crate uses a numerical approximation based on Hessian eigenvalue analysis.

---

## Testing

**67 tests** across 8 modules:

| Module | Tests | Coverage |
|---|---|---|
| `polynomial` | 16 | Arithmetic, evaluation, display, homogenization |
| `monomial_order` | 5 | All 3 orderings, multi-variable comparisons |
| `ideal` | 6 | Membership, sum, product, intersection |
| `groebner` | 10 | S-polynomials, Buchberger, reduction, verification |
| `variety` | 9 | Point membership, dimension, Jacobian, singular points, union/intersection |
| `elimination` | 5 | Elimination ideals, extension theorem, system solving |
| `bezout` | 8 | Intersection counting, Newton refinement, multiplicity |
| `agent_constraints` | 8 | Constraint systems, consistency, resource allocation |

Run: `cargo test`

---

## Caveats

- **Floating-point field:** Uses f64, not exact rationals. Small numerical errors may accumulate in complex computations. Tolerance is configurable (typically 1e-10 to 1e-6).
- **Buchberger termination:** Capped at 500 iterations. Complex systems may not fully resolve.
- **Dimension is heuristic:** True dimension computation requires more sophisticated methods (e.g., leading ideal analysis).
- **Root finding is numerical:** Uses bisection with 200 grid steps and 50 refinement iterations. Only finds real roots in the search range.

---

## License

MIT
