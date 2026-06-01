# lau-algebraic-geometry

> Computational algebraic geometry: varieties, ideals, Groebner bases, elimination theory, and polynomial system solving

## What This Does

Computational algebraic geometry: varieties, ideals, Groebner bases, elimination theory, and polynomial system solving. Part of the PLATO/LAU ecosystem — a mathematically rigorous framework for building educational agents that learn, teach, and evolve.

## The Key Idea

This crate implements the core abstractions needed for its domain, with a focus on correctness, composability, and conservation guarantees. Every public type is serializable (serde), every algorithm is tested, and every invariant is verified.

## Install

```bash
cargo add lau-algebraic-geometry
```

## Quick Start

See the API Reference below for complete usage. Key entry points:

```rust
use lau_algebraic_geometry::*;
// See types and methods below for complete usage
```

## API Reference

```rust
pub fn elimination_ideal(generators: &[Polynomial], l: usize) -> Vec<Polynomial> 
pub fn can_extend(
pub fn solve_elimination(generators: &[Polynomial], num_vars: usize) -> Vec<Vec<f64>> 
pub struct Term 
    pub fn new(coeff: f64, exponents: Vec<u32>) -> Self 
    pub fn total_degree(&self) -> u32 
    pub fn multiply(&self, other: &Term) -> Term 
    pub fn divides(&self, other: &Term) -> bool 
    pub fn quotient(&self, other: &Term) -> Term 
pub struct Polynomial 
    pub fn zero(num_vars: usize, order: MonomialOrder) -> Self 
    pub fn constant(c: f64, num_vars: usize, order: MonomialOrder) -> Self 
    pub fn from_term(term: Term, num_vars: usize, order: MonomialOrder) -> Self 
    pub fn variable(var_index: usize, num_vars: usize, order: MonomialOrder) -> Self 
    pub fn is_zero(&self) -> bool 
    pub fn leading_term(&self) -> Option<&Term> 
    pub fn leading_monomial(&self) -> Option<Vec<u32>> 
    pub fn leading_coefficient(&self) -> Option<f64> 
    pub fn total_degree(&self) -> u32 
    pub fn simplify(&mut self) 
    pub fn add(&self, other: &Polynomial) -> Polynomial 
    pub fn sub(&self, other: &Polynomial) -> Polynomial 
    pub fn mul(&self, other: &Polynomial) -> Polynomial 
    pub fn scalar_mul(&self, c: f64) -> Polynomial 
    pub fn evaluate(&self, point: &[f64]) -> f64 
    pub fn vanishes_at(&self, point: &[f64], tol: f64) -> bool 
    pub fn divide_by_term(&self, divisor: &Term) -> Option<Polynomial> 
    pub fn is_homogeneous(&self) -> bool 
    pub fn homogenize(&self) -> Polynomial 
    pub fn num_terms(&self) -> usize 
pub struct PolynomialRing 
    pub fn new(num_vars: usize, order: MonomialOrder) -> Self 
    pub fn zero(&self) -> Polynomial 
    pub fn constant(&self, c: f64) -> Polynomial 
    pub fn variable(&self, idx: usize) -> Polynomial 
    pub fn from_raw(&self, terms: Vec<(f64, Vec<u32>)>) -> Polynomial 
pub struct AgentConstraint 
pub enum ConstraintType 
pub struct AgentConstraintSystem 
    pub fn new(num_vars: usize, variable_labels: Vec<String>) -> Self 
    pub fn add_equality(&mut self, description: &str, polynomial: Polynomial) 
    pub fn add_resource_constraint(&mut self, coeffs: &[f64], limit: f64, description: &str) 
    pub fn equality_polynomials(&self) -> Vec<Polynomial> 
    pub fn satisfies(&self, point: &[f64], tol: f64) -> bool 
pub struct AgentSolution 
pub fn solve_agent_constraints(system: &AgentConstraintSystem) -> AgentSolution 
pub fn resource_allocation(num_agents: usize, total: f64, min_allocations: &[f64]) -> AgentConstraintSystem 
pub fn production_constraints(
pub struct AffineVariety 
    pub fn new(equations: Vec<Polynomial>, ring: PolynomialRing) -> Self 
    pub fn empty(ring: PolynomialRing) -> Self 
    pub fn contains_point(&self, point: &[f64], tol: f64) -> bool 
    pub fn dimension(&self) -> Option<usize> 
    pub fn jacobian_at(&self, point: &[f64]) -> Vec<Vec<f64>> 
    pub fn is_singular_point(&self, point: &[f64], tol: f64) -> bool 
    pub fn union(&self, other: &AffineVariety) -> AffineVariety 
    pub fn intersection(&self, other: &AffineVariety) -> AffineVariety 
    pub fn is_contained_in(&self, other: &AffineVariety) -> bool 
    pub fn num_equations(&self) -> usize 
pub struct ProjectiveVariety 
```

## How It Works

Read the source in `src/` for full implementation details. All algorithms are documented with inline comments explaining the mathematical foundations.

## The Math

This crate implements formal mathematical constructs. See the source documentation for theorem statements and proofs of correctness.

## Testing

**67 tests** covering construction, serialization, correctness properties, edge cases, and composability with other lau-* crates.

## License

MIT
