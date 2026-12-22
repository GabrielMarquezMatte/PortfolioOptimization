"""The violation of a point, and the smallest violation any point can have, both exact."""

from collections.abc import Iterator
from dataclasses import dataclass
from fractions import Fraction

from exact_problem import RATIOS, Problem, Rows, covariance_of, rows_of
from rationals import ONE, ZERO, Matrix, Vector, dot, times

import portopt as po

# The solver's feasibility tolerance (docs/guide/validation.md).
TOLERANCE = Fraction(1, 10**12)


def largest(x: Vector) -> Fraction:
    return max(abs(value) for value in x)


def linear_violations(rows: Rows, x: Vector) -> Iterator[Fraction]:
    """Each row's violation (negative when it holds) in the scale max(1, |rhs|, |x|max)."""
    size = max(ONE, largest(x))
    yield abs(sum(x, ZERO) - 1) / size
    if rows.target is not None:
        normal, target = rows.target
        yield abs(dot(normal, x) - target) / max(size, abs(target))
    if rows.leverage is not None:
        yield (sum((abs(value) for value in x[: rows.risky]), ZERO) - rows.leverage) / max(size, rows.leverage)
    for value, lower, upper in zip(x, rows.lower, rows.upper, strict=True):
        if lower is not None:
            yield (lower - value) / max(size, abs(lower))
        if upper is not None:
            yield (value - upper) / max(size, abs(upper))


def variance_scale(cov: Matrix, x: Vector) -> Fraction:
    """|x|'|Sigma||x|, the scale of the rounding of x'Sigma x: far above it when the terms cancel."""
    magnitudes = [abs(value) for value in x]
    return dot(magnitudes, times([[abs(value) for value in row] for row in cov], magnitudes))


def volatility_excess(cov: Matrix, x: Vector, volatility: Fraction) -> Fraction:
    """(vol(x) - s) / s to first order, in the scale of the rounding of x'Sigma x."""
    return (dot(x, times(cov, x)) - volatility**2) / (2 * max(volatility**2, variance_scale(cov, x)))


def volatility_violation(problem: Problem, x: Vector) -> Fraction:
    cap, target = problem.settings.get("max_volatility"), problem.settings.get("target_volatility")
    if problem.objective == po.Objective.MAX_RETURN and cap is not None:
        return volatility_excess(covariance_of(problem), x, Fraction(cap))
    if problem.objective == po.Objective.RISK_PARITY and target is not None:
        return abs(volatility_excess(covariance_of(problem), x, Fraction(target)))
    return ZERO


def violation(problem: Problem, weights: Vector) -> Fraction:
    """The largest violation of any constraint by the weights, cash included; 0 when all of them hold."""
    rows = rows_of(problem)
    if problem.objective in RATIOS and any(weights[rows.risky :]):
        # These objectives fix the cash at exactly 0.
        return ONE
    linear = max(linear_violations(rows, weights[: len(rows.lower)]))
    return max(ZERO, linear, volatility_violation(problem, weights[: rows.risky]))


@dataclass
class Tableau:
    """rows[k] states basic[k] + sum_j rows[k][j] free[j] = rows[k][-1]; cost is the row of the minimized value."""

    rows: Matrix
    cost: Vector
    basic: list[int]
    free: list[int]

    def pivot(self, row: int, column: int) -> None:
        pivot = self.rows[row][column]
        scaled = [value / pivot for value in self.rows[row]]
        scaled[column] = 1 / pivot
        self.rows = [self.eliminated(other, scaled, column) for other in self.rows]
        self.rows[row] = scaled
        self.cost = self.eliminated(self.cost, scaled, column)
        self.basic[row], self.free[column] = self.free[column], self.basic[row]

    @staticmethod
    def eliminated(other: Vector, scaled: Vector, column: int) -> Vector:
        factor = other[column]
        if factor == 0:
            return other
        result = [a - factor * b for a, b in zip(other, scaled, strict=True)]
        result[column] = -factor * scaled[column]
        return result

    def minimize(self) -> Fraction:
        """The simplex method by Bland's rule, which does not cycle, from a feasible tableau."""
        while True:
            entering = [j for j in range(len(self.free)) if self.cost[j] < 0]
            if not entering:
                return -self.cost[-1]
            column = min(entering, key=lambda j: self.free[j])
            limits = [
                (row[-1] / row[column], self.basic[k], k) for k, row in enumerate(self.rows) if row[column] > 0
            ]
            self.pivot(min(limits)[2], column)


def inequalities(rows: Rows) -> Iterator[tuple[Vector, Vector, Fraction]]:
    """Every row as a'p + b'q <= rhs over x = p - q with p, q >= 0; an equality is two rows."""
    count = len(rows.lower)
    equalities = [([ONE] * count, ONE)]
    if rows.target is not None:
        equalities.append(rows.target)
    for normal, rhs in equalities:
        negated = [-value for value in normal]
        yield normal, negated, rhs
        yield negated, normal, -rhs
    for i, (lower, upper) in enumerate(zip(rows.lower, rows.upper, strict=True)):
        unit = [Fraction(j == i) for j in range(count)]
        negated = [-value for value in unit]
        if upper is not None:
            yield unit, negated, upper
        if lower is not None:
            yield negated, unit, -lower
    if rows.leverage is not None:
        # At the smallest sum, p_i or q_i is 0 and p_i + q_i is |x_i|.
        gross = [Fraction(j < rows.risky) for j in range(count)]
        yield gross, gross, rows.leverage


def smallest_violation(rows: Rows, extra: tuple[Vector, Fraction] | None = None) -> Fraction:
    """The smallest t >= 0 at which some x holds every row to t max(1, |rhs|); extra = (a, b) adds a'x <= b."""
    stated = list(inequalities(rows))
    if extra is not None:
        normal, rhs = extra
        stated.append((normal, [-value for value in normal], rhs))
    table = [[*plus, *minus, -max(ONE, abs(rhs)), rhs] for plus, minus, rhs in stated]
    slack = len(table[0]) - 2
    row = min(range(len(table)), key=lambda k: table[k][-1] / -table[k][slack])
    if table[row][-1] >= 0:
        return ZERO
    tableau = Tableau(
        rows=table,
        cost=[ZERO] * slack + [ONE, ZERO],
        basic=[slack + 1 + k for k in range(len(table))],
        free=list(range(slack + 1)),
    )
    # t enters at the row it relaxes most, which makes every right-hand side nonnegative.
    tableau.pivot(row, slack)
    return tableau.minimize()
