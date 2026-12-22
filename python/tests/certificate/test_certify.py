from dataclasses import replace
from fractions import Fraction
from random import Random
from typing import Any

import numpy as np
import pytest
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
    assert optimality_gap(problem, wrong) == optimality_gap(problem, result)


def test_minimum_variance_encloses() -> None:
    bounds = minimum_variance(Problem(po.Objective.MAX_RETURN, IDENTITY, {}))
    assert bounds is not None
    assert all(abs(bound - Fraction(1, 2)) <= 4 * EPSILON for bound in bounds)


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
