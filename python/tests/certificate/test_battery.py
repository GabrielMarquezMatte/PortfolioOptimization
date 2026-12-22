"""Random and degenerate problems of every objective, each result certified in exact arithmetic.

The draws use only + - * / on doubles, so they are the same problems on every platform.
"""

import math
from collections import Counter
from collections.abc import Iterator
from dataclasses import replace
from fractions import Fraction
from random import Random
from typing import Any

import pytest
from certify import Feasibility, certify, feasibility_of
from exact_problem import RATIOS, Market, Problem
from gap import minimum_variance
from rationals import EPSILON, sqrt_above

import portopt as po

OPTIMAL = po.SolveStatus.OPTIMAL
CONDITIONS = (1e2, 1e5, 1e8)
WITHOUT_LEVERAGE = (po.Objective.RISK_PARITY,)
WITH_TARGET = (po.Objective.MIN_VARIANCE, po.Objective.TRACKING_ERROR, po.Objective.RISK_PARITY)
BOUNDS = (None, (0.0, 1.0), (-0.3, 0.6), (0.0, math.inf), (-math.inf, 0.7))

# MinVariance.TargetReturnAtTheLargestAttainable (tests/unit/problems/min_variance_test.cpp), once INFEASIBLE.
LARGEST_TARGET = Market(
    mu=[
        0.1338745880192623, -0.092463009515773423, 0.09538240615686816, -0.010237515481265905,
        0.13387509740870435, 0.13889560735303444, 0.024383871528689163, 0.12144568928812466,
    ],
    cov=[
        [
            0.068304314954539092, -0.0083312779102571507, -0.0021625493490939236, -0.0022370484942518896,
            -0.044207324519999223, 0.020080979100564653, -0.0061652606531945164, 0.006342088736113939,
        ],
        [
            -0.0083312779102571507, 0.013384098457535448, 0.014900733366591536, -0.0096509372607783417,
            0.0065282611309635486, -0.0085126147941023689, -0.0086500007671099291, 0.0020409389274801707,
        ],
        [
            -0.0021625493490939236, 0.014900733366591536, 0.057729546284346137, -0.018241095074620409,
            0.020424541245805238, 0.03830597102222022, -0.020414464344774803, -0.0097943855050318385,
        ],
        [
            -0.0022370484942518896, -0.0096509372607783417, -0.018241095074620409, 0.026335529695318938,
            0.0095124629883779153, -0.0078047571124178275, 0.029239597989153415, -0.0073372615957962781,
        ],
        [
            -0.044207324519999223, 0.0065282611309635486, 0.020424541245805238, 0.0095124629883779153,
            0.065912591044277685, -0.0045332984878143356, 0.022902681024665139, -0.0094537305955773639,
        ],
        [
            0.020080979100564653, -0.0085126147941023689, 0.03830597102222022, -0.0078047571124178275,
            -0.0045332984878143356, 0.17511697880471597, -0.063040406212934566, -0.026012298670492321,
        ],
        [
            -0.0061652606531945164, -0.0086500007671099291, -0.020414464344774803, 0.029239597989153415,
            0.022902681024665139, -0.063040406212934566, 0.12062312245280171, -0.012387930889907512,
        ],
        [
            0.006342088736113939, 0.0020409389274801707, -0.0097943855050318385, -0.0073372615957962781,
            -0.0094537305955773639, -0.026012298670492321, -0.012387930889907512, 0.018745380207707916,
        ],
    ],
)


def limit(cond: float) -> Fraction:
    """The accepted distance to the optimum over the scale of f (docs/guide/validation.md)."""
    return 64 * EPSILON * Fraction(cond)


def reflect(matrix: list[list[float]], v: list[float]) -> list[list[float]]:
    """The rows of matrix, reflected by I - 2 v v' / v'v, as the columns of the result."""
    square = 0.0
    for value in v:
        square += value * value
    reflected = []
    for row in matrix:
        product = 0.0
        for value, other in zip(row, v, strict=True):
            product += value * other
        reflected.append([value - 2.0 * product / square * other for value, other in zip(row, v, strict=True)])
    return [list(column) for column in zip(*reflected, strict=True)]


def covariance(random: Random, n: int, cond: float) -> list[list[float]]:
    """The spectrum 0.04 / (1 + (cond - 1) i / (n - 1)), turned by n Householder reflections."""
    matrix = [[0.0] * n for _ in range(n)]
    for i in range(n):
        matrix[i][i] = 0.04 / (1.0 + (cond - 1.0) * i / max(1, n - 1))
    for _ in range(n):
        v = [random.uniform(-1.0, 1.0) for _ in range(n)]
        matrix = reflect(reflect(matrix, v), v)
    return [[0.5 * (matrix[i][j] + matrix[j][i]) for j in range(n)] for i in range(n)]


def draw_market(random: Random, n: int, cond: float) -> Market:
    """Means in [-0.05, 0.15], and n + 5 periods of returns with a benchmark for TRACKING_ERROR."""
    returns = [[random.uniform(-0.1, 0.1) for _ in range(n)] for _ in range(n + 5)]
    return Market(
        cov=covariance(random, n, cond),
        mu=[random.uniform(-0.05, 0.15) for _ in range(n)],
        returns=returns,
        benchmark=[row[0] * 0.5 + random.uniform(-0.01, 0.01) for row in returns],
    )


def problem_of(objective: po.Objective, market: Market, settings: dict[str, Any]) -> Problem:
    """The settings, less what the objective does not take, and with the cap MAX_RETURN needs."""
    kept = dict(settings)
    cap = kept.pop("max_volatility", 0.15)
    if objective == po.Objective.MAX_RETURN:
        kept["max_volatility"] = cap
    if objective not in WITH_TARGET:
        kept.pop("target_return", None)
    if objective == po.Objective.RISK_PARITY:
        market = replace(market, risk_free=None)
    return Problem(objective, market, kept)


def checked(problem: Problem, cond: float) -> po.Result:
    result = problem.solve()
    failures = certify(problem, result, limit(cond))
    assert not failures, f"{failures}\n{problem}\n{result}"
    return result


def draw_settings(random: Random, market: Market) -> dict[str, Any]:
    settings: dict[str, Any] = {"max_volatility": math.sqrt(market.cov[0][0]) * random.uniform(0.3, 1.5)}
    bounds = random.choice(BOUNDS)
    if bounds is not None:
        settings["bounds"] = bounds
    if random.random() < 0.4:
        settings["leverage"] = random.uniform(0.9, 2.5)
    if random.random() < 0.5:
        settings["target_return"] = random.uniform(-0.02, 0.12)
    return settings


def without_leverage(settings: dict[str, Any]) -> dict[str, Any]:
    return {name: value for name, value in settings.items() if name != "leverage"}


@pytest.mark.parametrize("cond", CONDITIONS)
def test_random_problems(cond: float) -> None:
    random = Random(int(cond))
    statuses: Counter[tuple[po.Objective, po.SolveStatus]] = Counter()
    leveraged, borderline = 0, 0
    for _ in range(200):
        market = draw_market(random, random.randint(2, 8), cond)
        if random.random() < 0.5:
            market = replace(market, risk_free=0.02)
        settings = draw_settings(random, market)
        for objective in po.Objective:
            taken = settings
            if objective in WITHOUT_LEVERAGE:
                taken = without_leverage(settings)
            result = checked(problem_of(objective, market, taken), cond)
            statuses[objective, result.status] += 1
            leveraged += result.leverage_multiplier < 0
            if result.status == po.SolveStatus.INFEASIBLE:
                borderline += feasibility_of(problem_of(objective, market, taken)) == Feasibility.BORDERLINE
    # The battery reaches what it is meant to reach.
    assert all(statuses[objective, OPTIMAL] >= 100 for objective in po.Objective), statuses
    assert sum(count for (_, status), count in statuses.items() if status == po.SolveStatus.INFEASIBLE) >= 10
    assert leveraged >= 20
    # INFEASIBLE in the middle zone, where it is accepted without proof.
    assert borderline == 0


def largest_return(mu: list[float], lower: list[float], upper: list[float]) -> float:
    """The largest return of a budget of one, in doubles: the assets filled from the best down."""
    total, left = sum(bound * mean for bound, mean in zip(lower, mu, strict=True)), 1.0 - sum(lower)
    for i in sorted(range(len(mu)), key=lambda i: -mu[i]):
        weight = min(upper[i] - lower[i], left)
        total += weight * mu[i]
        left -= weight
    return total


def test_vertex_targets() -> None:
    """MIN_VARIANCE at the largest attainable return; in every other one two means are nearly equal."""
    random, failed = Random(3), []
    for k in range(400):
        n, cond = random.randint(3, 8), random.choice((1e1, 1e2, 1e4))
        market = draw_market(random, n, cond)
        mu = list(market.mu or [])
        if k % 2 == 1:
            i, j = random.sample(range(n), 2)
            mu[i] = mu[j] * (1.0 + random.choice((1e-5, 1e-6, 1e-7, 1e-8, 1e-9)))
        upper = random.choice((0.35, 0.4, 0.6, 1.0))
        settings = {"bounds": (0.0, upper), "target_return": largest_return(mu, [0.0] * n, [upper] * n)}
        problem = Problem(po.Objective.MIN_VARIANCE, replace(market, mu=mu), settings)
        result = problem.solve()
        failures = certify(problem, result, limit(cond))
        if failures or result.status != OPTIMAL:
            failed.append((failures, result.status, problem))
    assert not failed, f"{len(failed)} of 400, the first: {failed[0]}"


def clustered_means(random: Random, mu: list[float]) -> list[float]:
    """Up to three of the means moved to within a relative 1e-5 to 1e-14 of another one, or onto it."""
    mu = list(mu)
    for _ in range(random.randint(1, 3)):
        i, j = random.sample(range(len(mu)), 2)
        mu[i] = mu[j] * (1.0 + random.choice((-1, 1)) * random.choice((0.0, 1e-5, 1e-7, 1e-9, 1e-10, 1e-12, 1e-14)))
    return mu


def clustered_vertices(objective: po.Objective, excess: float) -> Iterator[tuple[Problem, float]]:
    """The largest attainable return plus excess as the target, with clustered means and different bounds."""
    random = Random(5)
    for _ in range(400):
        n, cond = random.randint(3, 8), random.choice((1e1, 1e2, 1e4, 1e6))
        market = draw_market(random, n, cond)
        mu = clustered_means(random, list(market.mu or []))
        lower = [random.choice((0.0, 0.05, -0.1)) for _ in range(n)]
        upper = [random.choice((0.4, 0.45, 0.6, 1.0)) for _ in range(n)]
        settings = {"bounds": (lower, upper), "target_return": largest_return(mu, lower, upper) + excess}
        yield Problem(objective, replace(market, mu=mu), settings), cond


@pytest.mark.parametrize("objective", [po.Objective.MIN_VARIANCE, po.Objective.TRACKING_ERROR])
def test_vertex_targets_with_clustered_means(objective: po.Objective) -> None:
    """Every OPTIMAL is certified. A few are INFEASIBLE, a known limitation (docs/guide/validation.md)."""
    refused, optimal = [], 0
    for problem, cond in clustered_vertices(objective, 0.0):
        result = problem.solve()
        if result.status != OPTIMAL:
            continue
        optimal += 1
        refused += certify(problem, result, limit(cond))
    assert not refused, f"{len(refused)} of {optimal}, the first: {refused[0]}"
    assert optimal >= 380


@pytest.mark.parametrize("objective", [po.Objective.MIN_VARIANCE, po.Objective.TRACKING_ERROR])
def test_targets_above_the_largest_return_with_clustered_means(objective: po.Objective) -> None:
    for problem, _ in clustered_vertices(objective, 1e-9):
        assert problem.solve().status == po.SolveStatus.INFEASIBLE, problem


def collinear_returns(random: Random, market: Market, n: int) -> list[list[float]]:
    """The returns of the first two assets differ by 1e-8 to 1e-4 of their size."""
    difference = random.choice((1e-8, 1e-7, 1e-6, 1e-5, 1e-4))
    return [[row[0], row[0] + difference * row[1], *row[2:n]] for row in market.returns or []]


@pytest.mark.parametrize("miss", [None, 1e-9, 1e-7])
def test_tracking_error_with_collinear_returns(miss: float | None) -> None:
    """A target between the means is reached, and one off the mean that every asset has is INFEASIBLE.

    The start of the solver is far away, where its tolerance is larger than the miss.
    """
    random = Random(17)
    for _ in range(100):
        n = random.randint(2, 6)
        market = draw_market(random, n, 1e2)
        market, mu = replace(market, returns=collinear_returns(random, market, n)), market.mu or []
        target, expected = min(mu) + random.random() * (max(mu) - min(mu)), OPTIMAL
        if miss is not None:
            market, target, expected = replace(market, mu=[mu[0]] * n), mu[0] + miss, po.SolveStatus.INFEASIBLE
        problem = Problem(po.Objective.TRACKING_ERROR, market, {"bounds": (0.0, 1.0), "target_return": target})
        # cond(Sigma) of the returns is up to 1e16: only the constraints and the status are held here.
        assert checked(problem, 1e16).status == expected


def test_largest_attainable_target() -> None:
    settings = {"bounds": (0.0, 0.4), "target_return": 0.13588319950854799}
    problem = Problem(po.Objective.MIN_VARIANCE, LARGEST_TARGET, settings)
    result = checked(problem, 1e4)
    assert result.status == OPTIMAL
    # The status it had before the fix. The target is above the exact maximum, by less than a rounding.
    refused = certify(problem, replace(result, status=po.SolveStatus.INFEASIBLE), limit(1e4))
    assert [failure for failure in refused if failure.startswith("status")]


def draws(seed: int) -> Iterator[tuple[Random, Market, float]]:
    random = Random(seed)
    for k in range(30):
        cond = CONDITIONS[k % 3]
        yield random, draw_market(random, random.randint(2, 8), cond), cond


@pytest.mark.parametrize("objective", po.Objective)
def test_single_asset(objective: po.Objective) -> None:
    random = Random(11)
    for _ in range(30):
        market = draw_market(random, 1, 1.0)
        result = checked(problem_of(objective, market, {"max_volatility": 0.3}), 1.0)
        # A ratio with a negative mean has no portfolio of positive reward.
        assert result.status == OPTIMAL or objective in RATIOS


@pytest.mark.parametrize("objective", po.Objective)
def test_mixed_infinite_bounds(objective: po.Objective) -> None:
    for k, (_, market, cond) in enumerate(draws(12)):
        n = len(market.cov)
        lower = [(-math.inf, 0.0, -0.2)[(i + k) % 3] for i in range(n)]
        upper = [(0.7, math.inf)[(i + k // 3) % 2] for i in range(n)]
        checked(problem_of(objective, market, {"bounds": (lower, upper)}), cond)


@pytest.mark.parametrize("objective", [o for o in po.Objective if o != po.Objective.RISK_PARITY])
def test_all_cash_optimum(objective: po.Objective) -> None:
    for _, market, cond in draws(13):
        losing = replace(market, mu=[-0.05] * len(market.cov), risk_free=0.02)
        result = checked(problem_of(objective, losing, {"bounds": (0.0, 1.0)}), cond)
        assert result.status == OPTIMAL or objective in RATIOS


@pytest.mark.parametrize("objective", po.Objective)
def test_fixed_weight(objective: po.Objective) -> None:
    for _, market, cond in draws(14):
        free = len(market.cov) - 1
        settings = {"bounds": ([0.1] + [0.0] * free, [0.1] + [1.0] * free)}
        checked(problem_of(objective, market, settings), cond)


@pytest.mark.parametrize("objective", [o for o in po.Objective if o not in WITHOUT_LEVERAGE])
def test_leverage_of_one_without_cash(objective: po.Objective) -> None:
    for _, market, cond in draws(15):
        checked(problem_of(objective, market, {"leverage": 1.0}), cond)


@pytest.mark.parametrize("target", [None, 0.05])
@pytest.mark.parametrize("objective", po.Objective)
def test_equal_means(objective: po.Objective, target: float | None) -> None:
    if target is not None and objective not in WITH_TARGET:
        pytest.skip("the objective takes no target return")
    for _, market, cond in draws(16):
        level = replace(market, mu=[0.05] * len(market.cov))
        checked(problem_of(objective, level, {"bounds": (0.0, 0.8), "target_return": target}), cond)


@pytest.mark.parametrize(
    ("factor", "expected"),
    [
        (1 - 1e-6, po.SolveStatus.INFEASIBLE),
        (1 - 1e-11, po.SolveStatus.INFEASIBLE),
        (1 - 1e-13, OPTIMAL),
        (1.0, OPTIMAL),
        (1 + 1e-13, OPTIMAL),
        (1 + 1e-9, OPTIMAL),
    ],
)
def test_cap_around_the_minimum_volatility(factor: float, expected: po.SolveStatus) -> None:
    for _, market, cond in draws(17):
        long_only = Problem(po.Objective.MIN_VARIANCE, market, {"bounds": (0.0, 1.0)})
        smallest = minimum_variance(long_only)
        assert smallest is not None
        settings = {"bounds": (0.0, 1.0), "max_volatility": float(sqrt_above(smallest.high)) * factor}
        status = checked(problem_of(po.Objective.MAX_RETURN, market, settings), cond).status
        # At 1e8 the rounding of w'Sigma w is wider than these factors, and either status holds.
        assert status == expected or cond == 1e8
