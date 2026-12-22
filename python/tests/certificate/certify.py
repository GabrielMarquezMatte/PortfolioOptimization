"""Certifies a result: the list of what is wrong with it, empty when nothing is (docs/guide/validation.md)."""

import enum
import math
from collections.abc import Callable
from fractions import Fraction

from exact_problem import RATIOS, Problem, all_bounds, rows_of
from feasibility import TOLERANCE, smallest_violation, violation
from gap import kkt_residual, minimum_variance, numerator_of, optimality_gap
from rationals import EPSILON, ZERO, Vector, exact

import portopt as po


class Feasibility(enum.Enum):
    """In the order of how much of the problem is missing: the worst part decides."""

    FEASIBLE = 0
    BORDERLINE = 1
    INFEASIBLE = 2


# What the rounding of the data alone can put on a row: the smallest violation of a problem stated as feasible.
DATA_ROUNDING = 4 * EPSILON
# A relative violation of 2e-12 on the volatility, in the variance: twice the solver's tolerance.
VARIANCE_BAND = 4 * TOLERANCE


def zone(smallest: Fraction) -> Feasibility:
    if smallest <= DATA_ROUNDING:
        return Feasibility.FEASIBLE
    if smallest > TOLERANCE:
        return Feasibility.INFEASIBLE
    return Feasibility.BORDERLINE


def volatility_of(problem: Problem) -> Fraction | None:
    """The cap of MAX_RETURN or the target of RISK_PARITY."""
    limit = problem.settings.get("max_volatility", problem.settings.get("target_volatility"))
    if limit is None:
        return None
    return Fraction(limit)


def volatility_zone(problem: Problem, limit: Fraction) -> Feasibility:
    """The limit against the smallest volatility, borderline within the rounding of w'Sigma w (validation.md).

    A target above the largest one is NOT_CONVERGED, not INFEASIBLE.
    """
    smallest = minimum_variance(problem)
    if smallest is None:
        return Feasibility.BORDERLINE
    noise = 2 * DATA_ROUNDING * smallest.rounding_scale
    if smallest.low > limit**2 + max(VARIANCE_BAND * limit**2, noise):
        return Feasibility.INFEASIBLE
    if smallest.high + noise <= limit**2 * (1 + 4 * DATA_ROUNDING):
        return Feasibility.FEASIBLE
    return Feasibility.BORDERLINE


def reward_zone(problem: Problem) -> Feasibility:
    """Whether some feasible portfolio of the ratio objectives has v'x > 0."""
    if problem.market.risk_free is not None:
        lower, upper = all_bounds(problem)
        if (lower[-1] or ZERO) > 0 or (upper[-1] or ZERO) < 0:
            return Feasibility.INFEASIBLE
    rows, v = rows_of(problem), numerator_of(problem)
    against: Vector = [-value for value in v]
    if smallest_violation(rows, (against, ZERO)) > TOLERANCE:
        return Feasibility.INFEASIBLE
    clearly = -Fraction(1, 10**9) * max(abs(value) for value in v)
    if clearly < 0 and smallest_violation(rows, (against, clearly)) <= DATA_ROUNDING:
        return Feasibility.FEASIBLE
    return Feasibility.BORDERLINE


def feasibility_of(problem: Problem) -> Feasibility:
    parts = [zone(smallest_violation(rows_of(problem)))]
    limit = volatility_of(problem)
    if problem.objective in RATIOS:
        parts.append(reward_zone(problem))
    if limit is not None:
        parts.append(volatility_zone(problem, limit))
    return max(parts, key=lambda part: part.value)


def vertical_failures(problem: Problem) -> list[str]:
    """lambda_vol = -inf states that the volatility limit is the smallest volatility."""
    limit, smallest = volatility_of(problem), minimum_variance(problem)
    if limit is not None and smallest is not None:
        noise = max(VARIANCE_BAND * limit**2, 2 * DATA_ROUNDING * smallest.rounding_scale)
        if smallest.low >= limit**2 - noise:
            return []
    return ["status: lambda_vol is -inf and the limit is not the smallest volatility"]


def distance_failures(problem: Problem, result: po.Result, relative: Fraction) -> list[str]:
    kind, measure = "gap", optimality_gap
    if problem.objective == po.Objective.RISK_PARITY:
        kind, measure = "kkt", kkt_residual
    try:
        gap = measure(problem, result)
    except ValueError as error:
        return [f"{kind}: {error}"]
    if gap.within(relative):
        return []
    return [f"{kind}: {float(gap.value):.3g} at a scale of {float(gap.scale):.3g}, limit {float(relative):.3g}"]


def optimal_failures(problem: Problem, result: po.Result, relative: Fraction) -> list[str]:
    if not all(math.isfinite(weight) for weight in result.weights):
        return ["violation: the weights are not finite"]
    failures = []
    worst = violation(problem, exact(result.weights))
    if worst > TOLERANCE:
        failures.append(f"violation: {float(worst):.3g}")
    if result.volatility_multiplier == -math.inf:
        return failures + vertical_failures(problem)
    return failures + distance_failures(problem, result, relative)


def infeasible_failures(problem: Problem, result: po.Result, relative: Fraction) -> list[str]:
    if feasibility_of(problem) == Feasibility.FEASIBLE:
        return ["status: INFEASIBLE, and the constraints hold up to the rounding of the data"]
    linear = zone(smallest_violation(rows_of(problem)))
    if linear == Feasibility.FEASIBLE and volatility_of(problem) is not None and minimum_variance(problem) is None:
        return ["status: INFEASIBLE, and MIN_VARIANCE finds no point either, where the linear constraints hold"]
    return []


def unbounded_failures(problem: Problem, result: po.Result, relative: Fraction) -> list[str]:
    """Only what excludes UNBOUNDED for certain: near the boundary the solver decides it by a noise threshold."""
    rows = rows_of(problem)
    free = [i for i, upper in enumerate(rows.upper) if upper is None]
    pairs = [(i, j) for i in free for j, lower in enumerate(rows.lower) if lower is None and i != j]
    if problem.objective in RATIOS and rows.leverage is None and pairs:
        return []
    return ["status: UNBOUNDED, and the weights are bounded or the objective is not a ratio"]


def not_converged_failures(problem: Problem, result: po.Result, relative: Fraction) -> list[str]:
    if problem.objective == po.Objective.RISK_PARITY:
        return []
    return ["status: NOT_CONVERGED"]


FAILURES: dict[po.SolveStatus, Callable[[Problem, po.Result, Fraction], list[str]]] = {
    po.SolveStatus.OPTIMAL: optimal_failures,
    po.SolveStatus.INFEASIBLE: infeasible_failures,
    po.SolveStatus.UNBOUNDED: unbounded_failures,
    po.SolveStatus.NOT_CONVERGED: not_converged_failures,
}


def certify(problem: Problem, result: po.Result, relative: Fraction) -> list[str]:
    """What is wrong with the result; relative is the accepted distance to the optimum over the scale of f."""
    return FAILURES[result.status](problem, result, relative)
