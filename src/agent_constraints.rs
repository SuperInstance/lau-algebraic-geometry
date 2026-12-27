//! Application: agent constraint solving — polynomial systems from agent behavioral constraints.
//!
//! Models agent behavior as polynomial constraint systems and solves them using
//! Groebner bases and elimination theory.

use crate::elimination::try_solve_elimination;
use crate::groebner::groebner_basis;
use crate::monomial_order::MonomialOrder;
use crate::polynomial::{Polynomial, PolynomialRing};
use serde::{Deserialize, Serialize};

/// An agent behavioral constraint expressed as a polynomial equation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AgentConstraint {
    /// Human-readable description of the constraint.
    pub description: String,
    /// The polynomial representing the constraint.
    pub polynomial: Polynomial,
    /// Constraint type.
    pub constraint_type: ConstraintType,
}

/// Types of agent constraints.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ConstraintType {
    /// Equality constraint: f(x) = 0.
    Equality,
    /// Inequality constraint: `f(x) >= -tol` in [`AgentConstraintSystem::satisfies`];
    /// excluded from the equations and used only to filter solutions.
    Inequality,
    /// Resource constraint: the *equation* `sum_i c_i x_i - limit = 0`
    /// (not an upper bound).
    ResourceBound,
    /// Behavioral constraint: treated exactly like `Equality` (`f(x) = 0`).
    Behavioral,
}

/// A system of agent constraints.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AgentConstraintSystem {
    /// The constraints, in insertion order.
    pub constraints: Vec<AgentConstraint>,
    /// The ring (lex order) every constraint polynomial lives in.
    pub ring: PolynomialRing,
    /// Variable names (semantic labels).
    pub variable_labels: Vec<String>,
}

impl AgentConstraintSystem {
    /// Create a new constraint system.
    pub fn new(num_vars: usize, variable_labels: Vec<String>) -> Self {
        Self {
            constraints: Vec::new(),
            ring: PolynomialRing::new(num_vars, MonomialOrder::Lex),
            variable_labels,
        }
    }

    /// Add an equality constraint.
    pub fn add_equality(&mut self, description: &str, polynomial: Polynomial) {
        self.constraints.push(AgentConstraint {
            description: description.to_string(),
            polynomial,
            constraint_type: ConstraintType::Equality,
        });
    }

    /// Add the resource *equation* `sum_i coeffs[i] * x_i = limit`. More
    /// coefficients than variables makes the constraint NaN (never satisfied).
    pub fn add_resource_constraint(&mut self, coeffs: &[f64], limit: f64, description: &str) {
        // A coefficient for a variable that does not exist makes the constraint NaN.
        let bad = coeffs.len() > self.ring.num_vars;
        let terms: Vec<(f64, Vec<u32>)> = coeffs
            .iter()
            .enumerate()
            .take(self.ring.num_vars)
            .filter(|(_, &c)| c != 0.0)
            .map(|(i, &c)| {
                let mut exp = vec![0u32; self.ring.num_vars];
                exp[i] = 1;
                (c, exp)
            })
            .collect();
        let poly = self.ring.from_raw(terms);
        let limit = if bad { f64::NAN } else { limit };
        let constraint_poly = poly.sub(&self.ring.constant(limit));
        self.constraints.push(AgentConstraint {
            description: description.to_string(),
            polynomial: constraint_poly,
            constraint_type: ConstraintType::ResourceBound,
        });
    }

    /// Get all equality constraints as polynomials.
    pub fn equality_polynomials(&self) -> Vec<Polynomial> {
        self.constraints
            .iter()
            .filter(|c| c.constraint_type == ConstraintType::Equality)
            .map(|c| c.polynomial.clone())
            .collect()
    }

    /// Check if a point satisfies all constraints.
    pub fn satisfies(&self, point: &[f64], tol: f64) -> bool {
        self.constraints.iter().all(|c| {
            let val = c.polynomial.evaluate(point);
            match c.constraint_type {
                ConstraintType::Equality | ConstraintType::ResourceBound => val.abs() < tol,
                ConstraintType::Inequality => val > -tol,
                ConstraintType::Behavioral => val.abs() < tol,
            }
        })
    }
}

/// Result of solving an agent constraint system.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AgentSolution {
    /// Solutions found (variable values).
    pub solutions: Vec<Vec<f64>>,
    /// Whether the system is consistent.
    pub consistent: bool,
    /// Number of solutions found.
    pub num_solutions: usize,
    /// The Groebner basis used.
    pub groebner_basis: Vec<Polynomial>,
    /// True when `solutions` is the whole set of real solutions.
    pub complete: bool,
}

/// Real solutions of the system. Every constraint but the inequalities is an
/// equation; inequalities filter the solutions of the equations.
///
/// `consistent` is true only when a solution was found (or there is nothing to
/// satisfy). `complete` is false when the equations do not fix finitely many
/// points, or could not be solved: then an empty list shows nothing.
pub fn solve_agent_constraints(system: &AgentConstraintSystem) -> AgentSolution {
    if system.constraints.is_empty() {
        return AgentSolution {
            solutions: vec![],
            consistent: true,
            num_solutions: 0,
            groebner_basis: vec![],
            complete: false,
        };
    }
    let polys: Vec<Polynomial> = system
        .constraints
        .iter()
        .filter(|c| c.constraint_type != ConstraintType::Inequality)
        .map(|c| c.polynomial.clone())
        .collect();
    let gb = groebner_basis(&polys, MonomialOrder::Lex);
    let solved = try_solve_elimination(&polys, system.ring.num_vars);
    let complete = solved.is_ok();
    let mut solutions = solved.unwrap_or_default();
    solutions.retain(|p| system.satisfies(p, 1e-6));

    AgentSolution {
        num_solutions: solutions.len(),
        consistent: !solutions.is_empty(),
        solutions,
        groebner_basis: gb,
        complete,
    }
}

/// Model a simple multi-agent resource allocation as polynomial constraints.
/// Each agent has a variable x_i representing their allocation.
/// Constraints: the equation `sum x_i = total`, and the inequality
/// `x_i - min_allocations[i] >= 0` for each listed minimum (extra minimums
/// beyond `num_agents` are ignored). With 2+ agents the equations do not fix
/// finitely many points, so the solver reports `complete == false`.
pub fn resource_allocation(
    num_agents: usize,
    total: f64,
    min_allocations: &[f64],
) -> AgentConstraintSystem {
    let mut system = AgentConstraintSystem::new(
        num_agents,
        (0..num_agents).map(|i| format!("agent_{}", i)).collect(),
    );

    // Constraint: sum of allocations = total
    let coeffs: Vec<f64> = vec![1.0; num_agents];
    system.add_resource_constraint(&coeffs, total, "total resource allocation");

    for (i, &min_alloc) in min_allocations.iter().enumerate() {
        if i < num_agents {
            let x_i = system.ring.variable(i);
            let constraint = x_i.sub(&system.ring.constant(min_alloc));
            // A minimum is x_i - min >= 0, not an equation.
            system.constraints.push(AgentConstraint {
                description: format!("agent_{} minimum allocation", i),
                polynomial: constraint,
                constraint_type: ConstraintType::Inequality,
            });
        }
    }

    system
}

/// Model `sum x_i = total_input` and `sum x_i^powers[i] = total_output`.
/// Powers must be whole and non-negative (and at most `num_agents` of them);
/// otherwise the output equation is NaN.
pub fn production_constraints(
    num_agents: usize,
    powers: &[f64],
    total_input: f64,
    total_output: f64,
) -> AgentConstraintSystem {
    let mut system = AgentConstraintSystem::new(
        num_agents,
        (0..num_agents).map(|i| format!("input_{}", i)).collect(),
    );

    // Total input constraint
    let coeffs: Vec<f64> = vec![1.0; num_agents];
    system.add_resource_constraint(&coeffs, total_input, "total input");

    let terms: Vec<(f64, Vec<u32>)> = powers
        .iter()
        .enumerate()
        .take(num_agents)
        .map(|(i, &p)| {
            let mut exp = vec![0u32; num_agents];
            exp[i] = p as u32;
            (1.0, exp)
        })
        .collect();
    let prod_poly = system.ring.from_raw(terms);
    // Powers must be whole and not negative; anything else makes it NaN.
    let whole = powers.len() <= num_agents && powers.iter().all(|&p| p >= 0.0 && p.fract() == 0.0);
    let total_output = if whole { total_output } else { f64::NAN };
    let constraint = prod_poly.sub(&system.ring.constant(total_output));
    system.add_equality("total output constraint", constraint);

    system
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_agent_system_creation() {
        let system = AgentConstraintSystem::new(3, vec!["x".into(), "y".into(), "z".into()]);
        assert_eq!(system.constraints.len(), 0);
        assert_eq!(system.ring.num_vars, 3);
    }

    #[test]
    fn test_agent_equality_constraint() {
        let mut system = AgentConstraintSystem::new(2, vec!["x".into(), "y".into()]);
        // x + y = 10
        let poly = system
            .ring
            .from_raw(vec![(1.0, vec![1, 0]), (1.0, vec![0, 1])]);
        system.add_equality("x + y = 10", poly.sub(&system.ring.constant(10.0)));
        assert_eq!(system.constraints.len(), 1);
    }

    #[test]
    fn test_solve_simple_system() {
        let mut system = AgentConstraintSystem::new(2, vec!["x".into(), "y".into()]);
        // x + y = 0
        let f1 = system
            .ring
            .from_raw(vec![(1.0, vec![1, 0]), (1.0, vec![0, 1])]);
        system.add_equality("x + y = 0", f1);
        // x - y = 0
        let f2 = system
            .ring
            .from_raw(vec![(1.0, vec![1, 0]), (-1.0, vec![0, 1])]);
        system.add_equality("x - y = 0", f2);

        let result = solve_agent_constraints(&system);
        assert!(result.consistent);
        assert!(!result.groebner_basis.is_empty());
    }

    #[test]
    fn test_inconsistent_system() {
        let mut system = AgentConstraintSystem::new(2, vec!["x".into(), "y".into()]);
        // x = 0
        system.add_equality("x = 0", system.ring.variable(0));
        // x = 1
        let x_minus_1 = system.ring.variable(0).sub(&system.ring.constant(1.0));
        system.add_equality("x = 1", x_minus_1);

        let result = solve_agent_constraints(&system);
        assert!(!result.consistent);
    }

    #[test]
    fn test_resource_allocation() {
        let system = resource_allocation(3, 10.0, &[2.0, 3.0, 5.0]);
        assert!(system.constraints.len() >= 2);
    }

    #[test]
    fn test_satisfies_point() {
        let mut system = AgentConstraintSystem::new(2, vec!["x".into(), "y".into()]);
        // x + y = 10
        let poly = system
            .ring
            .from_raw(vec![(1.0, vec![1, 0]), (1.0, vec![0, 1])])
            .sub(&system.ring.constant(10.0));
        system.add_equality("sum = 10", poly);

        assert!(system.satisfies(&[5.0, 5.0], 1e-6));
        assert!(!system.satisfies(&[3.0, 3.0], 1e-6));
    }

    #[test]
    fn test_production_constraints() {
        let system = production_constraints(2, &[2.0, 2.0], 10.0, 50.0);
        assert!(system.constraints.len() >= 2);
    }

    #[test]
    fn test_groebner_basis_computed() {
        let mut system = AgentConstraintSystem::new(2, vec!["x".into(), "y".into()]);
        let f1 = system
            .ring
            .from_raw(vec![(1.0, vec![1, 0]), (1.0, vec![0, 1])]);
        system.add_equality("x + y", f1);

        let result = solve_agent_constraints(&system);
        assert!(!result.groebner_basis.is_empty());
    }
}
