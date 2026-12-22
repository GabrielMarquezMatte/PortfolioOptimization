import math
from collections.abc import Callable
from dataclasses import replace
from fractions import Fraction
from random import Random
from typing import Any

import numpy as np
import pytest
from certify import Feasibility, certify, feasibility_of
from exact_problem import RATIOS, Market, Problem, covariance_of, excess_of, quadratic_of
from feasibility import TOLERANCE
from gap import kkt_residual, minimum_variance, numerator_of, optimality_gap
from numpy.typing import NDArray
from rationals import EPSILON, dot, exact, sqrt_below, times

import portopt as po

IDENTITY = Market(mu=None, cov=[[1.0, 0.0], [0.0, 1.0]])
COV = [[0.04, 0.006, 0.002], [0.006, 0.09, 0.012], [0.002, 0.012, 0.16]]
RETURNS = [[0.01, -0.02, 0.03], [0.02, 0.01, -0.01], [-0.01, 0.03, 0.02], [0.0, 0.02, 0.01], [0.03, -0.01, 0.0]]
THREE = Market(mu=[0.05, 0.08, 0.11], cov=COV, returns=RETURNS, benchmark=[0.01, 0.005, 0.015, 0.01, 0.005])
CONVEX = [objective for objective in po.Objective if objective != po.Objective.RISK_PARITY]
# 64 eps cond(Sigma) with cond(Sigma) below 10.
LIMIT = 640 * EPSILON


@pytest.mark.parametrize("step", [0.0, 2.0**-10])
def test_gap_is_the_excess_variance(step: float) -> None:
    problem = Problem(po.Objective.MIN_VARIANCE, IDENTITY, {})
    # The exact multiplier 2 / A is 1, and w'w at (1/2 + h, 1/2 - h) is 1/2 + 2 h^2.
    weights = np.array([0.5 + step, 0.5 - step])
    result = replace(problem.solve(), weights=weights, budget_multiplier=1.0)
    assert optimality_gap(problem, result).value == 2 * Fraction(step) ** 2


def test_gap_stays_a_bound_with_wrong_multipliers() -> None:
    problem = Problem(po.Objective.MIN_VARIANCE, IDENTITY, {"bounds": (0.0, 1.0)})
    wrong = replace(problem.solve(), budget_multiplier=0.9)
    assert optimality_gap(problem, wrong).value > 0


def test_gap_stays_a_bound_with_a_wrong_cash_multiplier() -> None:
    market = replace(THREE, risk_free=0.02)
    problem = Problem(po.Objective.UTILITY, market, {})
    result = problem.solve()
    wrong = replace(result, bound_multipliers=np.array([0.0, 0.0, 0.0, 0.25]))
    assert optimality_gap(problem, wrong).value == optimality_gap(problem, result).value


def test_minimum_variance_encloses() -> None:
    smallest = minimum_variance(Problem(po.Objective.MAX_RETURN, IDENTITY, {}))
    assert smallest is not None
    assert all(abs(bound - Fraction(1, 2)) <= 4 * EPSILON for bound in (smallest.low, smallest.high))


def test_minimum_variance_of_an_infeasible_problem_is_none() -> None:
    assert minimum_variance(Problem(po.Objective.MAX_RETURN, IDENTITY, {"bounds": (0.0, 0.25)})) is None


@pytest.mark.parametrize("risk_free", [None, 0.02])
@pytest.mark.parametrize("objective", CONVEX)
def test_gap_is_small_for_each_objective(objective: po.Objective, risk_free: float | None) -> None:
    settings: dict[str, Any] = {"bounds": (0.0, 0.6)}
    if objective == po.Objective.MAX_RETURN:
        settings["max_volatility"] = 0.25
    problem = Problem(objective, replace(THREE, risk_free=risk_free), settings)
    result = problem.solve()
    assert result.status == po.SolveStatus.OPTIMAL
    assert optimality_gap(problem, result).within(LIMIT)
    # A step towards equal risky weights, which are feasible, stays feasible and cannot reach the optimum.
    equal = np.array([1.0, 1.0, 1.0, 0.0][: len(result.weights)]) / 3.0
    moved = replace(result, weights=0.99 * result.weights + 0.01 * equal)
    assert not optimality_gap(problem, moved).within(LIMIT)


@pytest.mark.parametrize("objective", CONVEX)
def test_gap_is_small_with_an_active_leverage(objective: po.Objective) -> None:
    market = replace(THREE, mu=[-0.05, 0.08, 0.11])
    settings: dict[str, Any] = {"leverage": 1.05}
    if objective == po.Objective.MAX_RETURN:
        settings["max_volatility"] = 0.3
    problem = Problem(objective, market, settings)
    result = problem.solve()
    assert result.status == po.SolveStatus.OPTIMAL
    assert optimality_gap(problem, result).within(LIMIT)


def value_of(problem: Problem, weights: NDArray[np.float64]) -> Fraction:
    """The minimized f, exact but for the root in the ratios."""
    risky = exact(weights)[: len(COV)]
    if problem.objective == po.Objective.MAX_RETURN:
        return -dot(excess_of(problem), risky)
    if problem.objective in RATIOS:
        variance = dot(risky, times(covariance_of(problem), risky))
        return -dot(numerator_of(problem), risky) / sqrt_below(variance)
    hessian, linear = quadratic_of(problem)
    return dot(risky, times(hessian, risky)) / 2 + dot(linear, risky)


@pytest.mark.parametrize("objective", CONVEX)
def test_gap_covers_the_distance_to_a_better_point_for_any_multipliers(objective: po.Objective) -> None:
    random = Random(int(objective))
    settings: dict[str, Any] = {"bounds": (-0.2, 0.8), "leverage": 1.1}
    if objective == po.Objective.MAX_RETURN:
        settings["max_volatility"] = 0.25
    for risk_free in (None, 0.02):
        problem = Problem(objective, replace(THREE, mu=[-0.05, 0.08, 0.11], risk_free=risk_free), settings)
        best = problem.solve()
        weights = 0.9 * best.weights + 0.1 * np.array([1.0, 1.0, 1.0, 0.0][: len(best.weights)]) / 3.0
        distance = value_of(problem, weights) - value_of(problem, best.weights)
        assert distance > 0
        for _ in range(20):
            changed = replace(
                best,
                weights=weights,
                budget_multiplier=random.uniform(-0.3, 0.3),
                volatility_multiplier=random.uniform(-1.0, 0.0),
                leverage_multiplier=random.uniform(-0.3, 0.3),
                bound_multipliers=np.array([random.choice((0.0, random.uniform(-0.3, 0.3))) for _ in weights]),
            )
            assert optimality_gap(problem, changed).value >= distance - TOLERANCE


def test_gap_of_a_ratio_with_a_negative_reward() -> None:
    problem = Problem(po.Objective.MAX_SHARPE, THREE, {"bounds": (-2.0, 2.0)})
    # The reward of these weights is -0.05, so the distance is more than the best ratio.
    losing = replace(problem.solve(), weights=np.array([2.0, 0.25, -1.25]))
    gap = optimality_gap(problem, losing)
    assert gap.value > Fraction(1, 4)
    assert not gap.within(LIMIT)


def risk_parity() -> Problem:
    settings = {"risk_budget": [0.5, 0.3, 0.2], "target_volatility": 0.17}
    return Problem(po.Objective.RISK_PARITY, THREE, settings)


def test_kkt_residual_of_risk_parity() -> None:
    problem = risk_parity()
    result = problem.solve()
    assert result.status == po.SolveStatus.OPTIMAL
    assert kkt_residual(problem, result).within(LIMIT)
    moved = replace(result, weights=result.weights + np.array([1e-3, -1e-3, 0.0]))
    assert not kkt_residual(problem, moved).within(LIMIT)


def test_kkt_residual_refuses_a_multiplier_off_its_bound() -> None:
    problem = risk_parity()
    wrong = replace(problem.solve(), bound_multipliers=np.array([0.1, 0.0, 0.0]))
    with pytest.raises(ValueError, match="bound multiplier 0"):
        kkt_residual(problem, wrong)


BOXED = Problem(po.Objective.MIN_VARIANCE, Market(cov=COV), {"bounds": (0.0, 0.6)})


def test_a_true_result_is_certified() -> None:
    assert certify(BOXED, BOXED.solve(), LIMIT) == []
    assert certify(risk_parity(), risk_parity().solve(), LIMIT) == []


@pytest.mark.parametrize(
    ("kind", "change"),
    [
        ("violation", lambda r: replace(r, weights=r.weights + np.array([1e-9, 0.0, 0.0]))),
        ("gap", lambda r: replace(r, weights=r.weights + np.array([-1e-3, 1e-3, 0.0]))),
        ("gap", lambda r: replace(r, budget_multiplier=-r.budget_multiplier)),
        ("status", lambda r: replace(r, status=po.SolveStatus.INFEASIBLE)),
        ("status", lambda r: replace(r, status=po.SolveStatus.UNBOUNDED)),
        ("status", lambda r: replace(r, status=po.SolveStatus.NOT_CONVERGED)),
    ],
)
def test_a_tampered_result_is_refused(kind: str, change: Callable[[po.Result], po.Result]) -> None:
    failures = certify(BOXED, change(BOXED.solve()), LIMIT)
    assert [failure for failure in failures if failure.startswith(kind)]


def test_nan_weights_are_a_failure() -> None:
    result = replace(BOXED.solve(), weights=np.full(3, np.nan))
    assert certify(BOXED, result, LIMIT) == ["violation: the weights are not finite"]


@pytest.mark.parametrize("objective", po.Objective)
def test_zero_weights_are_a_failure(objective: po.Objective) -> None:
    settings: dict[str, Any] = {"bounds": (0.0, 1.0)}
    if objective == po.Objective.MAX_RETURN:
        settings["max_volatility"] = 0.3
    problem = Problem(objective, THREE, settings)
    result = problem.solve()
    assert certify(problem, replace(result, weights=np.zeros(len(result.weights))), LIMIT)


def test_an_infeasible_auxiliary_solve_does_not_excuse_another(monkeypatch: pytest.MonkeyPatch) -> None:
    problem = Problem(po.Objective.MAX_RETURN, THREE, {"bounds": (0.0, 1.0), "max_volatility": 0.25})
    refused = replace(problem.solve(), status=po.SolveStatus.INFEASIBLE)
    monkeypatch.setattr(Problem, "solve", lambda _: refused)
    assert [failure for failure in certify(problem, refused, LIMIT) if failure.startswith("status")]


def test_a_tampered_risk_parity_is_refused() -> None:
    problem = risk_parity()
    result = problem.solve()
    off_bound = replace(result, bound_multipliers=np.array([0.1, 0.0, 0.0]))
    assert [failure for failure in certify(problem, off_bound, LIMIT) if failure.startswith("kkt")]
    off_point = replace(result, budget_multiplier=result.budget_multiplier + 1e-3)
    assert [failure for failure in certify(problem, off_point, LIMIT) if failure.startswith("kkt")]
    # RISK_PARITY documents runs that stop without a point.
    assert certify(problem, replace(result, status=po.SolveStatus.NOT_CONVERGED), LIMIT) == []


def test_an_unbounded_ratio_needs_a_pair_of_free_sides() -> None:
    unbounded = po.SolveStatus.UNBOUNDED
    free = Problem(po.Objective.MAX_SHARPE, THREE, {})
    assert certify(free, replace(free.solve(), status=unbounded), LIMIT) == []
    for settings in ({"leverage": 2.0}, {"bounds": (0.0, math.inf)}, {"bounds": (-math.inf, 1.0)},
                     {"bounds": ([-math.inf, 0.0, 0.0], [math.inf, 1.0, 1.0])}):
        held = Problem(po.Objective.MAX_SHARPE, THREE, settings)
        assert certify(held, replace(held.solve(), status=unbounded), LIMIT)


def test_a_vertical_frontier_needs_a_cap_at_the_minimum() -> None:
    problem = Problem(po.Objective.MAX_RETURN, THREE, {"max_volatility": 0.25})
    result = replace(problem.solve(), volatility_multiplier=-math.inf)
    assert [failure for failure in certify(problem, result, LIMIT) if failure.startswith("status")]


@pytest.mark.parametrize(
    ("upper", "expected"),
    [(0.5, Feasibility.FEASIBLE), (0.5 - 1e-14, Feasibility.BORDERLINE), (0.4, Feasibility.INFEASIBLE)],
)
def test_feasibility_zones(upper: float, expected: Feasibility) -> None:
    assert feasibility_of(Problem(po.Objective.MIN_VARIANCE, IDENTITY, {"bounds": (0.0, upper)})) == expected


@pytest.mark.parametrize(
    ("volatility", "expected"),
    [(0.8, Feasibility.FEASIBLE), (0.5**0.5 * (1 - 1e-13), Feasibility.BORDERLINE), (0.7, Feasibility.INFEASIBLE)],
)
def test_feasibility_zones_of_the_volatility(volatility: float, expected: Feasibility) -> None:
    market = replace(IDENTITY, mu=[0.1, 0.2])
    assert feasibility_of(Problem(po.Objective.MAX_RETURN, market, {"max_volatility": volatility})) == expected
    assert feasibility_of(Problem(po.Objective.RISK_PARITY, market, {"target_volatility": volatility})) == expected


def test_a_cap_within_the_rounding_of_the_variance_is_borderline() -> None:
    # The smallest volatility is 0.00048000761801338; w'Sigma w loses nine digits to cancellation there.
    market = Market(mu=[0.05, 0.1], cov=[[0.04330001, 0.058455], [0.058455, 0.07891426]])
    zones = {
        0.00048000761: Feasibility.INFEASIBLE,
        0.0004800076180613818: Feasibility.BORDERLINE,
        0.00048001: Feasibility.FEASIBLE,
    }
    for cap, expected in zones.items():
        assert feasibility_of(Problem(po.Objective.MAX_RETURN, market, {"max_volatility": cap})) == expected


def test_feasibility_zones_of_the_ratios() -> None:
    long_only = {"bounds": (0.0, 1.0)}
    for mean, expected in ((0.1, Feasibility.FEASIBLE), (0.0, Feasibility.BORDERLINE), (-0.1, Feasibility.INFEASIBLE)):
        market = replace(IDENTITY, mu=[mean, mean])
        assert feasibility_of(Problem(po.Objective.MAX_SHARPE, market, long_only)) == expected
    cash_held = Problem(po.Objective.MAX_SHARPE, replace(THREE, risk_free=0.02), {"bounds": (0.1, 1.0)})
    assert feasibility_of(cash_held) == Feasibility.INFEASIBLE


def test_infeasible_is_accepted_only_when_true() -> None:
    capped = Problem(po.Objective.MIN_VARIANCE, IDENTITY, {"bounds": (0.0, 0.4)})
    losing = Problem(po.Objective.MAX_SHARPE, replace(THREE, risk_free=0.2), {"bounds": (0.0, 1.0)})
    for problem in (capped, losing):
        result = problem.solve()
        assert result.status == po.SolveStatus.INFEASIBLE
        assert certify(problem, result, LIMIT) == []
