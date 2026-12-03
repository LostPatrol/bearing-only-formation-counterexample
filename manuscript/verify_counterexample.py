"""Verify the target Jacobians, the edge-weight threshold, and the second attractor."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, permutations
from math import isqrt

import sympy as sp


# Each arc (i, j) acts on the sensing agent i. Only (3, 5) closes the cycle.
LFF_EDGES = ((2, 1), (3, 1), (3, 2), (4, 1), (4, 3), (5, 4), (5, 2))
EXTRA_EDGE = (3, 5)
EDGES = LFF_EDGES + (EXTRA_EDGE,)
# Interval endpoints are integers in units of 10**-24, rounded outwards.
SCALE = 10**24


@dataclass(frozen=True)
class Interval:
    """A closed real interval represented by two scaled integers."""

    lo: int
    hi: int

    @classmethod
    def point(cls, value):
        """Enclose an exact input integer, decimal string, or fraction."""
        scaled = Fraction(value) * SCALE
        return cls(scaled.numerator // scaled.denominator,
                   -(-scaled.numerator // scaled.denominator))

    def __neg__(self):
        """Negate and reverse the endpoints."""
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        """Add endpoints exactly on the fixed-point grid."""
        rhs = enclose(other)
        return Interval(self.lo + rhs.lo, self.hi + rhs.hi)

    __radd__ = __add__

    def __sub__(self, other):
        """Subtract an interval by adding its negative."""
        return self + (-enclose(other))

    def __rsub__(self, other):
        """Subtract this interval from a scalar."""
        return enclose(other) + (-self)

    def __mul__(self, other):
        """Round the smallest and largest endpoint products outwards."""
        rhs = enclose(other)
        products = (self.lo * rhs.lo, self.lo * rhs.hi,
                    self.hi * rhs.lo, self.hi * rhs.hi)
        return Interval(min(products) // SCALE, -(-max(products) // SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        """Multiply by the outward enclosure of a nonzero reciprocal."""
        rhs = enclose(other)
        assert rhs.lo > 0 or rhs.hi < 0, "interval division across zero"
        reciprocal = Interval(SCALE**2 // rhs.hi, -(-SCALE**2 // rhs.lo))
        return self * reciprocal

    def sqrt(self):
        """Enclose the square root with the integer square root operation."""
        assert self.lo >= 0
        lo = isqrt(self.lo * SCALE)
        hi = isqrt(self.hi * SCALE)
        return Interval(lo, hi + (hi**2 < self.hi * SCALE))

    def absolute_upper(self):
        """Return an exact rational upper bound on the magnitude."""
        return Fraction(max(abs(self.lo), abs(self.hi)), SCALE)


def enclose(value):
    """Convert scalar inputs to intervals without a floating-point operation."""
    return value if isinstance(value, Interval) else Interval.point(value)


def radical_interval(expr):
    """Enclose an expanded SymPy expression made of rationals and square roots."""
    if expr.is_Rational:
        return enclose(Fraction(int(expr.p), int(expr.q)))
    if expr.is_Add:
        return sum(radical_interval(arg) for arg in expr.args)
    if expr.is_Mul:
        product = enclose(1)
        for arg in expr.args:
            product *= radical_interval(arg)
        return product
    assert expr.is_Pow and expr.exp == sp.S.Half
    return radical_interval(expr.base).sqrt()


def target(a):
    """Give the common graph's target positions for the geometry parameter a."""
    return {1: (a - 2, -2), 2: (-2, -1), 3: (-2, 1),
            4: (a - 2, 2), 5: (-1, 1)}


def target_jacobian(points, edges):
    """Build the exact six-dimensional Jacobian with both anchors held fixed."""
    jacobian = sp.zeros(6)
    for i, j in edges:
        if i == 2:
            continue
        dx, dy = sp.Matrix(points[j]) - sp.Matrix(points[i])
        # In the plane the projector is the outer product of the rotated unit bearing.
        normal = sp.Matrix([-dy, dx])
        block = normal * normal.T / (dx**2 + dy**2)**sp.Rational(3, 2)
        row = slice(2 * (i - 3), 2 * (i - 2))
        jacobian[row, row] -= block
        if j >= 3:
            col = slice(2 * (j - 3), 2 * (j - 2))
            jacobian[row, col] += block
    return jacobian.applyfunc(sp.expand)


def check_geometry(points):
    """Check distinct positions and pairwise nonparallel outgoing target bearings."""
    assert len(set(points.values())) == 5
    for i in (3, 4, 5):
        old = [j for tail, j in LFF_EDGES if tail == i]
        assert len(old) == 2 and all(j < i for j in old)
        displacements = [sp.Matrix(points[j]) - sp.Matrix(points[i])
                         for tail, j in EDGES if tail == i]
        for left, right in combinations(displacements, 2):
            assert sp.det(sp.Matrix.hstack(left, right)) != 0


def routh_column(coefficients, entries):
    """Enclose the requested first-column entries of a Routh array."""
    width = (len(coefficients) + 1) // 2
    even, odd = coefficients[::2], coefficients[1::2]
    odd += [enclose(0)] * (width - len(odd))
    column = [even[0], odd[0]]
    for _ in range(2, entries):
        row = [even[j + 1] - (even[0] / odd[0]) * odd[j + 1]
               for j in range(width - 1)] + [enclose(0)]
        even, odd = odd, row
        column.append(row[0])
    return column


def check_original_and_margin():
    """Recompute the radical determinant and verify stability below the threshold."""
    points = target(3)
    check_geometry(points)
    base = target_jacobian(points, LFF_EDGES)
    augmented = target_jacobian(points, EDGES)
    assert (augmented - base).rank() == 1
    for i in range(0, 6, 2):
        block = base[i:i + 2, i:i + 2]
        assert block.is_symmetric() and block[0, 0] < 0 and sp.expand(block.det()) > 0
        assert base[i:i + 2, i + 2:] == sp.zeros(2, 4 - i)
    at_zero = [sp.expand(x) for x in base.charpoly().all_coeffs()]
    at_one = [sp.expand(x) for x in augmented.charpoly().all_coeffs()]
    determinant = -27 * sp.sqrt(10) / 100000 - 3 * sp.sqrt(5) / 40000
    assert at_zero[-1] == 27 * sp.sqrt(5) / 200000
    assert at_one[-1] == determinant and radical_interval(determinant).hi < 0
    threshold = 9 / (14 + 18 * sp.sqrt(2))
    assert sp.simplify(at_zero[-1] + threshold * (at_one[-1] - at_zero[-1])) == 0
    threshold_box = enclose(9) / (14 + 18 * enclose(2).sqrt())
    assert enclose("0.228").hi < threshold_box.lo <= threshold_box.hi < enclose("0.229").lo

    # The constant term is treated exactly; enclose the preceding six Routh rows.
    intercept = list(map(radical_interval, at_zero))
    slope = [radical_interval(sp.expand(y - x)) for x, y in zip(at_zero, at_one)]
    lower = [1, 2, Fraction(7, 5), Fraction(12, 25), Fraction(2, 25), Fraction(7, 1000)]
    for i in range(25):
        gain = Interval(enclose(Fraction(i, 100)).lo, enclose(Fraction(i + 1, 100)).hi)
        coeffs = [x + gain * y for x, y in zip(intercept, slope)]
        column = routh_column(coeffs, 6)
        assert all(Fraction(entry.lo, SCALE) >= bound for entry, bound in zip(column, lower))
    coeffs = [x + threshold_box * y for x, y in zip(intercept, slope)]
    assert all(entry.lo > 0 for entry in routh_column(coeffs[:-1], 6))
    print(f"a=3: det J(1) = {determinant}; det J(0) = {at_zero[-1]}")
    print("a=3: gain threshold 9/(14 + 18*sqrt(2)) in (0.228, 0.229)")
    print("Routh lower bounds on [0,1/4]:", ", ".join(map(str, lower)))
    print("Routh test for p(z)/z at the exact threshold: all entries positive")


def companion_positions(a, u, v):
    """Parameterize positions where the feedback of agents 4 and 5 vanishes."""
    w = v - u / a
    eta = (2 * (a - 1)) / (2 * a - 3)
    shift = eta * w
    return {1: (a - 2, enclose(-2)), 2: (enclose(-2), enclose(-1)),
            3: (u - 2, v + 1), 4: (a - 2, w + 2), 5: (shift / 2 - 1, shift + 1)}


def edge_value_and_derivative(points, desired, i, j):
    """Enclose one edge's velocity term and its derivative in the relative vector."""
    d = [y - x for x, y in zip(points[i], points[j])]
    b = desired[i, j]
    length_squared = sum(x * x for x in d)
    alpha = sum(x * y for x, y in zip(d, b)) / length_squared
    value = [alpha * x - y for x, y in zip(d, b)]
    derivative = [[alpha * int(m == n) + d[m] * (b[n] - 2 * alpha * d[n]) / length_squared
                   for n in range(2)] for m in range(2)]
    return value, derivative


def det_interval(matrix):
    """Enclose a small determinant by its signed permutation expansion."""
    size = len(matrix)
    result = enclose(0)
    for order in permutations(range(size)):
        term = enclose(1)
        for i, j in enumerate(order):
            term *= matrix[i][j]
        inversions = sum(i > j for i, j in combinations(order, 2))
        result += -term if inversions % 2 else term
    return result


def check_companion():
    """Certify an unstable target and a distinct, attracting collision-free realization."""
    geometry = Fraction(34, 5)
    points = target(geometry)
    symbolic_points = target(sp.Rational(34, 5))
    check_geometry(symbolic_points)
    target_det = sp.expand(target_jacobian(symbolic_points, EDGES).charpoly().all_coeffs()[-1])
    assert radical_interval(target_det).hi < 0
    a = enclose(geometry)
    length_squared = a * a + 9
    assert (a * a * (2 * a - 3) - length_squared * length_squared.sqrt() - 12 * a - 6).hi < 0
    desired = {}
    for i, j in EDGES:
        d = [enclose(y - x) for x, y in zip(points[i], points[j])]
        length = sum(x * x for x in d).sqrt()
        desired[i, j] = [x / length for x in d]

    # The rational box isolates the non-target zero of the two-dimensional residual.
    center = [enclose("-0.004773999542"), enclose("0.048049857181")]
    radius = enclose("0.00000001")
    box = [Interval(x.lo - radius.hi, x.hi + radius.hi) for x in center]
    center_positions = companion_positions(a, *center)
    box_positions = companion_positions(a, *box)
    eta = (2 * (a - 1)) / (2 * a - 3)
    slopes = {1: [[-1, 0], [0, -1]], 2: [[-1, 0], [0, -1]],
              5: [[-1 - eta / (2 * a), eta / 2], [-eta / a, eta - 1]]}
    # Use a rational preconditioner for the residual at the center of the box.
    preconditioner = [[enclose(Fraction(x, 1000)) for x in row]
                      for row in ((-26086, 60589), (233111, -585504))]
    residual = [enclose(0), enclose(0)]
    derivative = [[enclose(0) for _ in range(2)] for _ in range(2)]
    for j, slope in slopes.items():
        at_center, _ = edge_value_and_derivative(center_positions, desired, 3, j)
        _, in_box = edge_value_and_derivative(box_positions, desired, 3, j)
        for m in range(2):
            residual[m] += at_center[m]
            for n in range(2):
                derivative[m][n] += sum(in_box[m][k] * slope[k][n] for k in range(2))
    for i, row in enumerate(preconditioner):
        step = sum(r * f for r, f in zip(row, residual))
        assert step.absolute_upper() < Fraction(1, 10**10)
        contraction = [int(i == j) - sum(row[k] * derivative[k][j] for k in range(2))
                       for j in range(2)]
        assert sum(entry.absolute_upper() for entry in contraction) < Fraction(1, 10)

    # Enclose the six-dimensional Jacobian everywhere in the isolating box.
    jacobian = [[enclose(0) for _ in range(6)] for _ in range(6)]
    for i, j in EDGES:
        if i == 2:
            continue
        _, block = edge_value_and_derivative(box_positions, desired, i, j)
        for m in range(2):
            for n in range(2):
                jacobian[2 * (i - 3) + m][2 * (i - 3) + n] -= block[m][n]
                if j >= 3:
                    jacobian[2 * (i - 3) + m][2 * (j - 3) + n] += block[m][n]
    for left, right in combinations(box_positions.values(), 2):
        gaps = [x - y for x, y in zip(left, right)]
        assert sum(gap * gap for gap in gaps).lo > enclose("0.25").hi
    endpoints = ("-1.20", "-0.80", "-0.54", "-0.40", "-0.23", "-0.10", "0")
    for index, value in enumerate(endpoints):
        shifted = [[(enclose(value) if i == j else enclose(0)) - jacobian[i][j]
                    for j in range(6)] for i in range(6)]
        bound = det_interval(shifted)
        assert (bound if index % 2 == 0 else -bound).lo > 0
    print("a=34/5: direct target determinant and Schur complement both certify a negative sign")
    print("Non-target zero: ||B F(c)||_infty < 1e-10, ||I - B DF(X)||_infty < 1/10")
    print("Squared pairwise distances on X exceed 1/4")
    print("Characteristic signs + - + - + - + at", ", ".join(endpoints))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all certificate checks are active.")
    check_original_and_margin()
    check_companion()
    print("PASS (symbolic and rational interval arithmetic)")
