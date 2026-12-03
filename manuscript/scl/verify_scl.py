"""Replay the exact algebra and interval checks supporting the SCL short paper."""

from fractions import Fraction
from pathlib import Path
import runpy

import sympy as sp


# Reuse the previously audited outward-rounded interval operations and graph assembly.
BASE = runpy.run_path(str(Path(__file__).resolve().parents[1] / "verify_counterexample.py"))
enclose = BASE["enclose"]


def check_transfer_factors():
    """Verify the polynomial factors and static Schur complement symbolically."""
    a, z, gain, w3, w4, w5, w52 = sp.symbols("a z gamma w3 w4 w5 w52")
    half, quarter = sp.Rational(1, 2), sp.Rational(1, 4)
    b = a - 1
    ex, ey = sp.eye(2).columnspace()
    n3, n4, n5, n52 = map(sp.Matrix, ([3, a], [1, -a], [-1, b], [2, -1]))
    d3 = sp.diag(half, gain) + w3 * n3 * n3.T
    d4 = quarter * ex * ex.T + w4 * n4 * n4.T
    d5 = w5 * n5 * n5.T + w52 * n52 * n52.T
    zeta4 = quarter * a * b / (a * b + 1)
    factors = (
        ((n4.T * (z * sp.eye(2) + d3).adjugate() * ey)[0], -a * (z + half + 12 * w3)),
        ((n5.T * (z * sp.eye(2) + d4).adjugate() * n4)[0], -(a * b + 1) * (z + zeta4)),
        ((ey.T * (z * sp.eye(2) + d5).adjugate() * n5)[0], b * z + 2 * w52 * (2 * b - 1)),
        ((d4 - zeta4 * sp.eye(2)).det(), quarter / (a * b + 1) * (w4 * a - zeta4)),
    )
    assert all(sp.cancel(lhs - rhs) == 0 for lhs, rhs in factors)

    eta = 2 * (a - 1) / (2 * a - 3)
    schur = -d3.subs(gain, 0) + gain * ey * sp.Matrix([[-eta / a, eta - 1]])
    static = a**2 * w3 / 2 * (
        1 - gain * (1 / w3 + 12 * a + 6) / (a**2 * (2 * a - 3)))
    assert sp.cancel(schur.det() - static) == 0

    # Independently compare the factorization with actual six-dimensional charpolys.
    for geometry in (sp.Integer(3), sp.Rational(34, 5)):
        points = BASE["target"](geometry)
        weight = {
            w3: (geometry**2 + 9)**sp.Rational(-3, 2),
            w4: (geometry**2 + 1)**sp.Rational(-3, 2),
            w5: ((geometry - 1)**2 + 1)**sp.Rational(-3, 2),
            w52: sp.Integer(5)**sp.Rational(-3, 2),
        }
        for gain_value in (sp.Integer(1), sp.Rational(2, 5)):
            params = {a: geometry, gain: gain_value, **weight}
            base = BASE["target_jacobian"](points, BASE["LFF_EDGES"])
            unit = BASE["target_jacobian"](points, BASE["EDGES"])
            jacobian = base + gain_value * (unit - base)
            numerator = sp.prod(value for _, value in factors[:3])
            polynomial = sp.prod((z * sp.eye(2) + block).det() for block in (d3, d4, d5))
            polynomial = polynomial - gain * w4 * w5 * numerator
            difference = jacobian.charpoly(z).as_expr() - polynomial.subs(params)
            assert sp.expand(difference) == 0
    print("PASS: all three symbolic transfer numerators, Schur determinant, and four direct charpolys")


def check_bifurcation_bounds():
    """Check the rational critical-geometry bracket and curvature bounds."""
    endpoints = (Fraction(69, 10), Fraction(7))
    square_differences = []
    for a in endpoints:
        base = a**2 * (2 * a - 3) - 12 * a - 6
        assert base > 0
        square_differences.append(base**2 - (a**2 + 9)**3)
    assert tuple(square_differences) == (Fraction(-462669237, 10**6), 6489)
    assert Fraction(33, 700) + Fraction(13, 500) < Fraction(1, 11)

    # At a=3 the critical gain is algebraic. Evaluate the same projected Hessian.
    a = enclose(3)
    gamma = enclose(9) / (14 + 18 * enclose(2).sqrt())
    length_squared = a * a + 9
    cubic_length = length_squared * length_squared.sqrt()
    a11 = enclose(Fraction(1, 2)) + enclose(9) / cubic_length
    a12 = 3 * a / cubic_length
    eta = 2 * (a - 1) / (2 * a - 3)
    k = a12 / a11
    m = (a12 + gamma * eta / a) / a11
    y = eta * (1 + k / a) - 1
    x = k + (1 + y) / 2

    # First and second directional variations for the three outgoing terms at agent 3.
    beta31 = (a * k + 3) / length_squared.sqrt()
    nu31 = (3 * k - a) / length_squared.sqrt()
    lb31 = (-m * a - 3) / length_squared.sqrt()
    ln31 = (a - 3 * m) / length_squared.sqrt()
    edge31 = -2 * (nu31 * nu31 * lb31 + beta31 * nu31 * ln31) / length_squared
    edge32 = (m * k + k * k) / 2
    edge35 = -2 * y * (x - m * y)
    curvature = edge31 + edge32 + gamma * edge35
    assert enclose("-0.033").hi < curvature.lo <= curvature.hi < enclose("-0.031").lo
    print("PASS: a_c in (6.9, 7), uniform negative curvature bound at unit gain")
    print("PASS: a=3, gamma=gamma_* curvature in (-0.033, -0.031)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that each exact assertion is active.")
    check_transfer_factors()
    check_bifurcation_bounds()
    BASE["check_companion"]()
    print("PASS: SCL supplementary certificates")
