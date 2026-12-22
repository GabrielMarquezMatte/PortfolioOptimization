"""A problem as the user states it, and the same problem in rationals (docs/guide/math.md)."""

import math
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

import numpy as np
from rationals import ONE, ZERO, Matrix, Vector, dot, exact

import portopt as po

RATIOS = (po.Objective.MAX_SHARPE, po.Objective.MAX_DIVERSIFICATION)


@dataclass(frozen=True)
class Market:
    cov: list[list[float]]
    mu: list[float] | None = None
    risk_free: float | None = None
    returns: list[list[float]] | None = None
    benchmark: list[float] | None = None


@dataclass(frozen=True)
class Problem:
    objective: po.Objective
    market: Market
    settings: dict[str, Any]

    def solve(self) -> po.Result:
        market = self.market
        data = po.Data(market.mu, market.cov, risk_free=market.risk_free, returns=market.returns,
                       benchmark=market.benchmark)
        return po.solve(po.Spec(self.objective, **self.settings), data)


@dataclass(frozen=True)
class Rows:
    """The linear rows over x: 1'x = 1, the bounds (None is no bound), the target m'x = r and the leverage.

    The first `risky` entries are the risky assets; the cash, when it is there, is the last one.
    """

    lower: list[Fraction | None]
    upper: list[Fraction | None]
    target: tuple[Vector, Fraction] | None
    leverage: Fraction | None
    risky: int


def risk_free_of(problem: Problem) -> Fraction:
    return Fraction(problem.market.risk_free or 0.0)


def covariance_of(problem: Problem) -> Matrix:
    return [exact(row) for row in problem.market.cov]


def means_of(problem: Problem) -> Vector:
    if problem.market.mu is None:
        raise ValueError("the problem has no expected returns")
    return exact(problem.market.mu)


def excess_of(problem: Problem) -> Vector:
    risk_free = risk_free_of(problem)
    return [mean - risk_free for mean in means_of(problem)]


def finite(value: float | None) -> Fraction | None:
    """An absent or infinite limit is None."""
    if value is None or math.isinf(value):
        return None
    return Fraction(value)


def side(values: float | Sequence[float], count: int) -> list[Fraction | None]:
    """One side of the bounds, broadcast to every weight."""
    doubles = np.broadcast_to(np.asarray(values, dtype=np.float64), (count,)).tolist()
    return [finite(value) for value in doubles]


def all_bounds(problem: Problem) -> tuple[list[Fraction | None], list[Fraction | None]]:
    """The bounds of every weight, the cash included."""
    count = len(problem.market.cov) + (problem.market.risk_free is not None)
    lower, upper = problem.settings.get("bounds") or (-math.inf, math.inf)
    return side(lower, count), side(upper, count)


def target_of(problem: Problem) -> tuple[Vector, Fraction] | None:
    target = problem.settings.get("target_return")
    if target is None:
        return None
    means = means_of(problem)
    if problem.market.risk_free is not None:
        means.append(risk_free_of(problem))
    return means, Fraction(target)


def rows_of(problem: Problem) -> Rows:
    risky = len(problem.market.cov)
    lower, upper = all_bounds(problem)
    leverage = finite(problem.settings.get("leverage"))
    if problem.objective in RATIOS:
        return Rows(lower[:risky], upper[:risky], None, leverage, risky)
    return Rows(lower, upper, target_of(problem), leverage, risky)


def curvature_and_reward(problem: Problem) -> tuple[Fraction, Fraction]:
    """(a, b) of G = a Sigma, g = -b mu~: the table of docs/guide/math.md."""
    aversion = Fraction(problem.settings.get("risk_aversion", 5.0))
    importance = Fraction(problem.settings.get("importance", 0.5))
    table = {
        po.Objective.MIN_VARIANCE: (Fraction(2), ZERO),
        po.Objective.UTILITY: (aversion, ONE),
        po.Objective.IMPORTANCE: (2 * (1 - importance), importance),
        po.Objective.KELLY: (1 / (1 + risk_free_of(problem)), ONE),
    }
    return table[problem.objective]


def tracking_quadratic(problem: Problem) -> tuple[Matrix, Vector]:
    """G = 2 R~'R~ and g = -2 R~'(b - rf 1), with R~ = R - rf 1 1'."""
    if problem.market.returns is None or problem.market.benchmark is None:
        raise ValueError("the problem has no returns or no benchmark")
    risk_free = risk_free_of(problem)
    benchmark = [value - risk_free for value in exact(problem.market.benchmark)]
    rows = [[value - risk_free for value in exact(row)] for row in problem.market.returns]
    columns = [list(column) for column in zip(*rows, strict=True)]
    return [[2 * dot(a, b) for b in columns] for a in columns], [-2 * dot(a, benchmark) for a in columns]


def quadratic_of(problem: Problem) -> tuple[Matrix, Vector]:
    """(G, g) of f = 0.5 w'Gw + g'w over the risky weights."""
    if problem.objective == po.Objective.TRACKING_ERROR:
        return tracking_quadratic(problem)
    curvature, reward = curvature_and_reward(problem)
    hessian = [[curvature * value for value in row] for row in covariance_of(problem)]
    if reward == 0:
        return hessian, [ZERO] * len(hessian)
    return hessian, [-reward * value for value in excess_of(problem)]
