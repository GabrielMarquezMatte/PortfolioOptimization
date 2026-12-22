"""How far a result can be from the optimum: a dual bound that holds for any multipliers (docs/guide/validation.md)."""

import math
from collections.abc import Iterator
from dataclasses import dataclass, replace
from fractions import Fraction

from exact_problem import RATIOS, Problem, Rows, covariance_of, excess_of, quadratic_of, rows_of
from feasibility import TOLERANCE, largest, variance_scale
from rationals import ONE, ZERO, Matrix, Vector, dot, exact, solve, sqrt_above, sqrt_below, times

import portopt as po


@dataclass(frozen=True)
class Gap:
    """value bounds the distance; scale is the largest term of f or of the multipliers there.

    size is the largest f can be at weights of that size, for the violation the tolerance allows.
    """

    value: Fraction
    scale: Fraction
    size: Fraction

    def within(self, relative: Fraction) -> bool:
        return self.value <= relative * self.scale + TOLERANCE * self.size


@dataclass(frozen=True)
class Dual:
    """Multipliers of the budget, the target return and the leverage (>= 0), and those of the bounds."""

    budget: Fraction
    target: Fraction
    leverage: Fraction
    bounds: Vector


def finite_or_zero(value: float) -> Fraction:
    """A multiplier that is not finite counts as 0: the bound holds for any multipliers."""
    if not math.isfinite(value):
        return ZERO
    return Fraction(value)


def clipped(value: Fraction, lower: Fraction | None, upper: Fraction | None, slope: Fraction) -> Fraction:
    """value, moved so that value x + slope |x| is bounded below over [lower, upper]."""
    if upper is None:
        value = max(value, -slope)
    if lower is None:
        value = min(value, slope)
    return value


def dual_of(problem: Problem, result: po.Result) -> Dual:
    """The result's multipliers. With cash the gradient of the cash weight is 0, which gives the budget's."""
    rows = rows_of(problem)
    bounds = [finite_or_zero(value) for value in result.bound_multipliers.tolist()]
    target = finite_or_zero(result.target_return_multiplier)
    leverage = max(ZERO, -finite_or_zero(result.leverage_multiplier))
    budget = finite_or_zero(result.budget_multiplier)
    if problem.market.risk_free is not None and problem.objective in RATIOS:
        budget = -bounds[-1]
    if problem.market.risk_free is not None and problem.objective not in RATIOS:
        cash = clipped(bounds[-1], rows.lower[-1], rows.upper[-1], ZERO)
        budget = -target * Fraction(problem.market.risk_free) - cash
    return Dual(budget, target, leverage, bounds)


def dual_scale(problem: Problem, result: po.Result) -> Fraction:
    """The largest term the multipliers put in the bound, whose rounding it carries even where f is 0."""
    rows, dual = rows_of(problem), dual_of(problem, result)
    terms = [dual.budget, *(a * b for a, b in zip(dual.bounds, exact(result.weights), strict=True))]
    if rows.target is not None:
        terms.append(dual.target * rows.target[1])
    if rows.leverage is not None:
        terms.append(dual.leverage * rows.leverage)
    return largest(terms)


def interval_minimum(slope: Fraction, kink: Fraction, lower: Fraction | None, upper: Fraction | None) -> Fraction:
    """min of slope x + kink |x| over [lower, upper], attained at an end or at 0."""
    points = [end for end in (lower, upper) if end is not None]
    if (lower is None or lower < 0) and (upper is None or upper > 0):
        points.append(ZERO)
    return min(slope * x + kink * abs(x) for x in points)


def balanced(reduced: Fraction, weight: Fraction, kink: Fraction) -> Fraction:
    """The slope at which weight minimizes slope x + kink |x|, the nearest to reduced when weight is 0."""
    if weight == 0:
        return max(-kink, min(kink, reduced))
    if weight > 0:
        return -kink
    return kink


def linear_bounds(rows: Rows, cost: Vector, dual: Dual, weights: Vector) -> Iterator[tuple[Fraction, Vector]]:
    """Pairs (V, rho) with cost'x >= V + rho'x at every x that holds the rows, for any dual.

    The first pair keeps the reduced cost in the bounds and the second leaves it to rho where no bound is active;
    each is the better one on some problems.
    """
    reduced = [value - dual.budget for value in cost]
    constant = dual.budget
    if rows.target is not None:
        normal, target = rows.target
        reduced = [value - dual.target * mean for value, mean in zip(reduced, normal, strict=True)]
        constant += dual.target * target
    kinks = [ZERO] * len(cost)
    if rows.leverage is not None:
        kinks[: rows.risky] = [dual.leverage] * rows.risky
        constant -= dual.leverage * rows.leverage
    boxes = list(zip(kinks, rows.lower, rows.upper, strict=True))
    kept = [clipped(value, low, high, kink) for value, (kink, low, high) in zip(reduced, boxes, strict=True)]
    free = [i for i in range(rows.risky) if dual.bounds[i] == 0]
    moved = list(kept)
    for i in free:
        moved[i] = balanced(reduced[i], weights[i], kinks[i])
    for slopes in (kept, moved):
        minima = [interval_minimum(slope, *box) for slope, box in zip(slopes, boxes, strict=True)]
        yield constant + sum(minima, ZERO), [a - b for a, b in zip(reduced, slopes, strict=True)][: rows.risky]


def inverse_form(matrix: Matrix, x: Vector) -> Fraction:
    """x' matrix^-1 x."""
    if not any(x):
        return ZERO
    return dot(x, solve(matrix, x))


def quadratic_gap(problem: Problem, result: po.Result) -> Gap:
    """f(x) >= f(w) + c'(x - w) + (x - w)'G (x - w) / 2, with c the gradient at w and c'x >= V + rho'x."""
    rows, weights = rows_of(problem), exact(result.weights)
    hessian, linear = quadratic_of(problem)
    risky = weights[: rows.risky]
    curved = times(hessian, risky)
    gradient = [a + b for a, b in zip(curved, linear, strict=True)]
    cost = gradient + [ZERO] * (len(weights) - rows.risky)
    value = min(
        dot(gradient, risky) - bound - dot(rho, risky) + inverse_form(hessian, rho) / 2
        for bound, rho in linear_bounds(rows, cost, dual_of(problem, result), weights)
    )
    top = largest(weights)
    diagonal = max(row[i] for i, row in enumerate(hessian))
    scale = max(dot(risky, curved) / 2, abs(dot(linear, risky)))
    return Gap(value, scale, top**2 * diagonal + top * largest(linear))


def max_return_gap(problem: Problem, result: po.Result) -> Gap:
    """The Lagrangian of vol(x)^2 <= s^2 with multiplier k, linear from below in x: x'Sx >= 2 w'Sx - w'Sw."""
    rows, weights, cov = rows_of(problem), exact(result.weights), covariance_of(problem)
    excess, risky = excess_of(problem), weights[: rows.risky]
    cap = Fraction(problem.settings["max_volatility"])
    k = max(ZERO, -finite_or_zero(result.volatility_multiplier)) / (2 * cap)
    product = times(cov, risky)
    gradient = [2 * k * a - b for a, b in zip(product, excess, strict=True)]
    cost = gradient + [ZERO] * (len(weights) - rows.risky)
    value = min(
        k * (dot(risky, product) + cap**2) - dot(excess, risky) - bound + cap * sqrt_above(inverse_form(cov, rho))
        for bound, rho in linear_bounds(rows, cost, dual_of(problem, result), weights)
    )
    scale = max(largest([a * b for a, b in zip(excess, risky, strict=True)]), k * cap**2)
    return Gap(value, scale, largest(weights) * largest(excess))


def numerator_of(problem: Problem) -> Vector:
    """v of the ratio v'w / vol(w); the relative error 2^-200 of the volatilities is neglected."""
    if problem.objective == po.Objective.MAX_SHARPE:
        return excess_of(problem)
    return [sqrt_below(row[i]) for i, row in enumerate(covariance_of(problem))]


def ratio_gap(problem: Problem, result: po.Result) -> Gap:
    """ratio(w) - ratio(x) >= c'x / vol(x), by the Cauchy-Schwarz inequality on w'Sx, when v'w > 0."""
    rows, cov, v = rows_of(problem), covariance_of(problem), numerator_of(problem)
    weights = exact(result.weights)[: rows.risky]
    product, reward = times(cov, weights), dot(v, weights)
    variance = positive_variance(weights, product)
    volatility = sqrt_below(variance)
    scale = abs(reward) / volatility
    if reward <= 0:
        # No ratio exceeds sqrt(v'S^-1 v).
        return Gap(sqrt_above(inverse_form(cov, v)) + scale, scale, scale)
    cost = [reward / variance * a - b for a, b in zip(product, v, strict=True)]
    dual = dual_of(problem, result)
    scaled = Dual(dual.budget * volatility, ZERO, dual.leverage * volatility, dual.bounds)
    # 1 / vol(x) <= sqrt(1'S^-1 1) where 1'x = 1.
    steepest = sqrt_above(inverse_form(cov, [ONE] * rows.risky))
    value = min(
        max(ZERO, -bound) * steepest + sqrt_above(inverse_form(cov, rho))
        for bound, rho in linear_bounds(rows, cost, scaled, weights)
    )
    return Gap(value, scale, scale)


def optimality_gap(problem: Problem, result: po.Result) -> Gap:
    """A bound on f(w) - f(x) over every feasible x; every objective but RISK_PARITY is convex enough for one."""
    measure = quadratic_gap
    if problem.objective in RATIOS:
        measure = ratio_gap
    if problem.objective == po.Objective.MAX_RETURN:
        measure = max_return_gap
    gap = measure(problem, result)
    return replace(gap, scale=max(gap.scale, dual_scale(problem, result)))


@dataclass(frozen=True)
class SmallestVariance:
    """low <= the smallest variance <= high, and the scale of the rounding of w'Sigma w there."""

    low: Fraction
    high: Fraction
    rounding_scale: Fraction


def minimum_variance(problem: Problem) -> SmallestVariance | None:
    """The smallest variance over the problem's linear rows, or None when it is not solved."""
    names = ("bounds", "leverage", "target_return")
    settings = {name: value for name, value in problem.settings.items() if name in names}
    relaxed = Problem(po.Objective.MIN_VARIANCE, problem.market, settings)
    result = relaxed.solve()
    if result.status != po.SolveStatus.OPTIMAL:
        return None
    cov, risky = covariance_of(problem), exact(result.weights)[: len(problem.market.cov)]
    variance = dot(risky, times(cov, risky))
    low = variance - quadratic_gap(relaxed, result).value
    return SmallestVariance(low=low, high=variance, rounding_scale=variance_scale(cov, risky))


def positive_variance(weights: Vector, product: Vector) -> Fraction:
    """w'Sw for the product S w; ValueError where a ratio or a risk contribution is not defined."""
    variance = dot(weights, product)
    if variance <= 0:
        raise ValueError("the variance at the weights is not positive")
    return variance


def check_complementarity(rows: Rows, weights: Vector, multipliers: Vector) -> None:
    """A multiplier > 0 belongs to an active lower bound, one < 0 to an active upper bound."""
    for i, (weight, multiplier) in enumerate(zip(weights, multipliers, strict=True)):
        bound = rows.lower[i]
        if multiplier < 0:
            bound = rows.upper[i]
        if multiplier != 0 and (bound is None or abs(weight - bound) > TOLERANCE):
            raise ValueError(f"bound multiplier {i} is not 0 and the weight is not at that bound")


def risk_parity_gradient(cov: Matrix, weights: Vector, budget: Vector) -> Vector:
    """2 J'(c - b), with J = (diag(p) + diag(w) S - 2 c p') / v, p = S w and v = w'p."""
    p = times(cov, weights)
    variance = positive_variance(weights, p)
    contributions = [w * value / variance for w, value in zip(weights, p, strict=True)]
    error = [c - b for c, b in zip(contributions, budget, strict=True)]
    through = times(cov, [w * e for w, e in zip(weights, error, strict=True)])
    common = 2 * dot(contributions, error)
    return [2 * (a * e + t - common * a) / variance for a, e, t in zip(p, error, through, strict=True)]


def kkt_residual(problem: Problem, result: po.Result) -> Gap:
    """The largest entry of the stationarity of RISK_PARITY, which has no bound on the distance: it is not convex."""
    rows, cov, weights = rows_of(problem), covariance_of(problem), exact(result.weights)
    dual = dual_of(problem, result)
    check_complementarity(rows, weights, dual.bounds)
    count = rows.risky
    budget = exact(problem.settings.get("risk_budget", [1.0 / count] * count))
    residual = risk_parity_gradient(cov, weights, budget)
    product = times(cov, weights)
    variance = dot(weights, product)
    along = finite_or_zero(result.volatility_multiplier) / sqrt_below(variance)
    residual = [
        value - dual.budget - along * a - beta for value, a, beta in zip(residual, product, dual.bounds, strict=True)
    ]
    if rows.target is not None:
        residual = [value - dual.target * mean for value, mean in zip(residual, rows.target[0], strict=True)]
    magnitudes = times([[abs(value) for value in row] for row in cov], [abs(weight) for weight in weights])
    scale = 2 * max(magnitudes) / variance
    return Gap(largest(residual), scale, scale)
