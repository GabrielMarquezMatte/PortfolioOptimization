import math
from fractions import Fraction

import pytest
from exact_problem import Market, Problem, quadratic_of, rows_of
from rationals import exact, solve, sqrt_above, sqrt_below

import portopt as po


def test_exact_keeps_every_bit() -> None:
    assert exact([0.1]) == [Fraction(3602879701896397, 36028797018963968)]
    with pytest.raises(ValueError, match="not finite"):
        exact([float("nan")])


def test_solve_is_exact() -> None:
    matrix = [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(3)]]
    assert solve(matrix, [Fraction(1), Fraction(0)]) == [Fraction(3, 5), Fraction(-1, 5)]


@pytest.mark.parametrize("x", [Fraction(0), Fraction(2), Fraction(1, 10**40), Fraction(10**40, 3)])
def test_square_roots_enclose(x: Fraction) -> None:
    low, high = sqrt_below(x), sqrt_above(x)
    assert low**2 <= x <= high**2
    assert high - low <= high / 2**199


def test_quadratic_of_utility_with_cash() -> None:
    market = Market(mu=[0.5], cov=[[0.25]], risk_free=0.125)
    problem = Problem(po.Objective.UTILITY, market, {"risk_aversion": 2.0})
    assert quadratic_of(problem) == ([[Fraction(1, 2)]], [Fraction(-3, 8)])


def test_quadratic_of_tracking_error_with_cash() -> None:
    market = Market(cov=[[1.0]], risk_free=0.25, returns=[[0.75], [0.0]], benchmark=[0.5, 0.25])
    # R - rf = (1/2, -1/4) and b - rf = (1/4, 0): G = 2 (1/4 + 1/16), g = -2 (1/8).
    assert quadratic_of(Problem(po.Objective.TRACKING_ERROR, market, {})) == ([[Fraction(5, 8)]], [Fraction(-1, 4)])


def test_rows_with_cash_and_a_target() -> None:
    market = Market(mu=[0.5], cov=[[1.0]], risk_free=0.125)
    rows = rows_of(Problem(po.Objective.MIN_VARIANCE, market, {"bounds": ([0.0, -math.inf], 1.0), "target_return": 0.25}))
    assert (rows.lower, rows.upper, rows.risky) == ([Fraction(0), None], [Fraction(1)] * 2, 1)
    assert rows.target == ([Fraction(1, 2), Fraction(1, 8)], Fraction(1, 4))


def test_rows_of_the_ratio_objectives_leave_the_cash_out() -> None:
    market = Market(mu=[0.5, 0.25], cov=[[1.0, 0.0], [0.0, 1.0]], risk_free=0.125)
    rows = rows_of(Problem(po.Objective.MAX_SHARPE, market, {"bounds": (0.0, math.inf)}))
    assert (rows.lower, rows.upper, rows.risky) == ([Fraction(0)] * 2, [None, None], 2)
