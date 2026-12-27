//! Bezout's theorem: for plane curves of degrees d1 and d2 with no common component,
//! the number of intersection points (counted with multiplicity) is d1 * d2.

use crate::elimination::solve_elimination;
use crate::polynomial::Polynomial;

/// Bezout's bound `deg f * deg g` (saturating). It does not check for a
/// common component: for `f == g` it still returns `deg f ^ 2`. The bound is
/// an exact count only in the complex projective plane, with multiplicity.
pub fn bezout_count(f: &Polynomial, g: &Polynomial) -> u32 {
    f.total_degree().saturating_mul(g.total_degree())
}

/// Real common zeros of two polynomials in two variables, inside
/// `|x|, |y| <= search_range`, by elimination. Empty also when the curves
/// share a component or the solver fails. `resolution` is no longer used.
pub fn find_intersections(
    f: &Polynomial,
    g: &Polynomial,
    search_range: f64,
    _resolution: usize,
) -> Vec<(f64, f64)> {
    solve_elimination(&[f.clone(), g.clone()], 2)
        .into_iter()
        .filter(|p| p[0].abs() <= search_range && p[1].abs() <= search_range)
        .map(|p| (p[0], p[1]))
        .collect()
}

/// 1 for a transverse intersection. 0 when the point is not a common zero,
/// or the curves are tangent or singular there: higher multiplicities are not
/// computed.
pub fn intersection_multiplicity(f: &Polynomial, g: &Polynomial, point: (f64, f64)) -> u32 {
    let eps = 1e-6;
    let (x, y) = point;
    let gradient = |p: &Polynomial| {
        (
            (p.evaluate(&[x + eps, y]) - p.evaluate(&[x - eps, y])) / (2.0 * eps),
            (p.evaluate(&[x, y + eps]) - p.evaluate(&[x, y - eps])) / (2.0 * eps),
        )
    };
    let (fx, fy) = gradient(f);
    let (gx, gy) = gradient(g);
    let scale = fx.hypot(fy) * gx.hypot(gy);
    let common = f.evaluate(&[x, y]).abs() < 1e-6 && g.evaluate(&[x, y]).abs() < 1e-6;
    u32::from(common && (fx * gy - fy * gx).abs() > 1e-6 * scale)
}

/// Compare the real intersections found with Bezout's bound `deg f * deg g`.
/// `verified` is true only when that many transverse points were found.
/// Complex points and points at infinity are not searched.
pub fn verify_bezout(
    f: &Polynomial,
    g: &Polynomial,
    search_range: f64,
    resolution: usize,
) -> BezoutResult {
    let theoretical = bezout_count(f, g);
    let intersections = find_intersections(f, g, search_range, resolution);
    let total_multiplicity: u32 = intersections
        .iter()
        .map(|&pt| intersection_multiplicity(f, g, pt))
        .sum();

    BezoutResult {
        theoretical_count: theoretical,
        verified: theoretical > 0
            && intersections.len() == theoretical as usize
            && total_multiplicity == theoretical,
        found_intersections: intersections,
        total_multiplicity,
    }
}

/// Result of Bezout's theorem verification.
#[derive(Debug, Clone)]
pub struct BezoutResult {
    /// `bezout_count(f, g)`.
    pub theoretical_count: u32,
    /// Real intersection points found in the search box.
    pub found_intersections: Vec<(f64, f64)>,
    /// Sum of [`intersection_multiplicity`] over the points found (1 per
    /// transverse point, 0 otherwise).
    pub total_multiplicity: u32,
    /// True only when the bound is met by that many transverse real points.
    pub verified: bool,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::monomial_order::MonomialOrder;
    use crate::polynomial::PolynomialRing;

    fn ring2() -> PolynomialRing {
        PolynomialRing::new(2, MonomialOrder::Lex)
    }

    #[test]
    fn test_bezout_count_lines() {
        let ring = ring2();
        let l1 = ring.from_raw(vec![(1.0, vec![1, 0]), (1.0, vec![0, 0])]); // x + 1
        let l2 = ring.from_raw(vec![(1.0, vec![0, 1]), (-1.0, vec![0, 0])]); // y - 1
        assert_eq!(bezout_count(&l1, &l2), 1); // Two lines intersect at 1 point
    }

    #[test]
    fn test_bezout_count_line_circle() {
        let ring = ring2();
        // x^2 + y^2 - 1 (circle, deg 2) and x (line, deg 1)
        let circle = ring.from_raw(vec![
            (1.0, vec![2, 0]),
            (1.0, vec![0, 2]),
            (-1.0, vec![0, 0]),
        ]);
        let line = ring.from_raw(vec![(1.0, vec![1, 0])]);
        assert_eq!(bezout_count(&circle, &line), 2);
    }

    #[test]
    fn test_bezout_two_circles() {
        let ring = ring2();
        let c1 = ring.from_raw(vec![
            (1.0, vec![2, 0]),
            (1.0, vec![0, 2]),
            (-1.0, vec![0, 0]),
        ]);
        let c2 = ring.from_raw(vec![
            (1.0, vec![2, 0]),
            (1.0, vec![0, 2]),
            (-2.0, vec![1, 0]),
        ]); // (x-1)^2 + y^2 - 1 = x^2 - 2x + 1 + y^2 - 1
        assert_eq!(bezout_count(&c1, &c2), 4);
    }

    #[test]
    fn test_find_intersections_lines() {
        let ring = ring2();
        // y = x and y = -x intersect at origin
        let l1 = ring.from_raw(vec![(1.0, vec![0, 1]), (-1.0, vec![1, 0])]); // y - x
        let l2 = ring.from_raw(vec![(1.0, vec![0, 1]), (1.0, vec![1, 0])]); // y + x
        let pts = find_intersections(&l1, &l2, 5.0, 50);
        assert!(!pts.is_empty());
        let has_origin = pts.iter().any(|&(x, y)| x.abs() < 0.1 && y.abs() < 0.1);
        assert!(has_origin);
    }

    #[test]
    fn test_find_intersections_line_circle() {
        let ring = ring2();
        let circle = ring.from_raw(vec![
            (1.0, vec![2, 0]),
            (1.0, vec![0, 2]),
            (-1.0, vec![0, 0]),
        ]);
        let line = ring.from_raw(vec![(1.0, vec![1, 0])]); // x = 0
        let pts = find_intersections(&circle, &line, 5.0, 100);
        // Circle x^2+y^2=1 intersected with x=0 gives y=±1
        assert!(!pts.is_empty());
    }

    #[test]
    fn test_verify_bezout() {
        let ring = ring2();
        let l1 = ring.from_raw(vec![(1.0, vec![1, 0]), (-1.0, vec![0, 0])]); // x - 1
        let l2 = ring.from_raw(vec![(1.0, vec![0, 1]), (-1.0, vec![0, 0])]); // y - 1
        let result = verify_bezout(&l1, &l2, 5.0, 50);
        assert_eq!(result.theoretical_count, 1);
    }

    #[test]
    fn test_bezout_conic_line() {
        let ring = ring2();
        // Parabola y = x^2 and line y = 0
        let parabola = ring.from_raw(vec![(1.0, vec![0, 1]), (-1.0, vec![2, 0])]);
        let line = ring.from_raw(vec![(1.0, vec![0, 1])]);
        assert_eq!(bezout_count(&parabola, &line), 2);
    }

    #[test]
    fn test_bezout_cubic_line() {
        let ring = ring2();
        // y = x^3 and y = 0
        let cubic = ring.from_raw(vec![(1.0, vec![0, 1]), (-1.0, vec![3, 0])]);
        let line = ring.from_raw(vec![(1.0, vec![0, 1])]);
        assert_eq!(bezout_count(&cubic, &line), 3);
    }
}
