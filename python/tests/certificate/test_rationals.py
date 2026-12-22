import math
from fractions import Fraction

import pytest
from exact_problem import Market, Problem, Rows, quadratic_of, rows_of
from feasibility import smallest_violation, violation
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


def rows(n: int, upper: Fraction | None, leverage: Fraction | None = None) -> Rows:
    return Rows(lower=[Fraction(0)] * n, upper=[upper] * n, target=None, leverage=leverage, risky=n)


def test_smallest_violation_by_hand() -> None:
    assert smallest_violation(rows(3, Fraction(1, 2))) == 0
    # sum x >= 1 - t with x <= 1/4 + t gives 3/4 + 3t >= 1 - t.
    assert smallest_violation(rows(3, Fraction(1, 4))) == Fraction(1, 16)
    # sum |x| <= 1/2 + t against sum x >= 1 - t.
    assert smallest_violation(rows(2, None, Fraction(1, 2))) == Fraction(1, 4)
    # x_0 <= -1 + t against x_0 >= -t.
    extra = ([Fraction(1), Fraction(0)], Fraction(-1))
    assert smallest_violation(rows(2, None), extra) == Fraction(1, 2)


def test_smallest_violation_leaves_the_cash_out_of_the_leverage() -> None:
    cash_last = Rows(lower=[None, None], upper=[None, None], target=None, leverage=Fraction(1, 4), risky=1)
    assert smallest_violation(cash_last) == 0


def test_smallest_violation_of_a_target() -> None:
    # x_0 = -t and x_1 = 1 + 2t give the largest x_0 + 3 x_1, 3 + 5t, against 5 - 5t.
    target = ([Fraction(1), Fraction(3)], Fraction(5))
    problem = Rows(lower=[Fraction(0)] * 2, upper=[None] * 2, target=target, leverage=None, risky=2)
    assert smallest_violation(problem) == Fraction(1, 5)


def test_violation_is_exact() -> None:
    market = Market(mu=None, cov=[[1.0, 0.0], [0.0, 1.0]])
    problem = Problem(po.Objective.MIN_VARIANCE, market, {"bounds": (0.0, 0.5)})
    assert violation(problem, exact([0.5, 0.5])) == 0
    assert violation(problem, exact([0.75, 0.25])) == Fraction(1, 4)


def test_violation_of_the_volatility() -> None:
    market = Market(mu=[0.5, 0.25], cov=[[1.0, 0.0], [0.0, 1.0]])
    capped = Problem(po.Objective.MAX_RETURN, market, {"max_volatility": 0.5})
    # w'w = 1 against s^2 = 1/4: (1 - 1/4) / (2 max(1/4, 1)).
    assert violation(capped, exact([1.0, 0.0])) == Fraction(3, 8)
    # Below the cap is allowed, below the target is not: (1/2 - 1) / (2 max(1, 1/2)).
    assert violation(Problem(po.Objective.MAX_RETURN, market, {"max_volatility": 1.0}), exact([0.5, 0.5])) == 0
    held = Problem(po.Objective.RISK_PARITY, market, {"target_volatility": 1.0})
    assert violation(held, exact([0.5, 0.5])) == Fraction(1, 4)


def test_the_ratio_objectives_hold_no_cash() -> None:
    market = Market(mu=[0.5, 0.25], cov=[[1.0, 0.0], [0.0, 1.0]], risk_free=0.0)
    problem = Problem(po.Objective.MAX_SHARPE, market, {})
    assert violation(problem, exact([0.5, 0.5, 0.0])) == 0
    assert violation(problem, exact([0.5, 0.5, 1e-20])) == 1
