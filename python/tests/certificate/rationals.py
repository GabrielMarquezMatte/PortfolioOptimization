"""Linear algebra and square roots over the rationals: every operation is exact, and no code of the solver is used."""

import math
from collections.abc import Iterable
from fractions import Fraction

Vector = list[Fraction]
Matrix = list[Vector]

EPSILON = Fraction(1, 2**52)
ZERO = Fraction(0)
ONE = Fraction(1)
ROOT_BITS = 201


def exact(values: Iterable[float]) -> Vector:
    """The doubles as they are, without rounding."""
    doubles = [float(value) for value in values]
    if not all(math.isfinite(value) for value in doubles):
        raise ValueError(f"not finite: {doubles}")
    return [Fraction(value) for value in doubles]


def dot(a: Vector, b: Vector) -> Fraction:
    return sum((x * y for x, y in zip(a, b, strict=True)), ZERO)


def times(matrix: Matrix, x: Vector) -> Vector:
    return [dot(row, x) for row in matrix]


def solve(matrix: Matrix, rhs: Vector) -> Vector:
    """Gaussian elimination without pivoting: every pivot of a positive definite matrix is positive."""
    n = len(rhs)
    rows = [[*row, value] for row, value in zip(matrix, rhs, strict=True)]
    for k in range(n):
        for i in range(k + 1, n):
            factor = rows[i][k] / rows[k][k]
            rows[i] = [a - factor * b for a, b in zip(rows[i], rows[k], strict=True)]
    x = [ZERO] * n
    for i in reversed(range(n)):
        x[i] = (rows[i][n] - dot(rows[i][i + 1 : n], x[i + 1 :])) / rows[i][i]
    return x


def scaled_root(x: Fraction) -> tuple[int, int]:
    """(r, e) with r = floor(2^e sqrt(x)) and r of at least ROOT_BITS bits, for x > 0."""
    exponent = max(0, ROOT_BITS - (x.numerator.bit_length() - x.denominator.bit_length() - 1) // 2)
    return math.isqrt((x.numerator << (2 * exponent)) // x.denominator), exponent


def sqrt_below(x: Fraction) -> Fraction:
    if x == 0:
        return ZERO
    root, exponent = scaled_root(x)
    return Fraction(root, 1 << exponent)


def sqrt_above(x: Fraction) -> Fraction:
    if x == 0:
        return ZERO
    root, exponent = scaled_root(x)
    return Fraction(root + 1, 1 << exponent)
