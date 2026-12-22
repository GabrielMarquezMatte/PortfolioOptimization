#include "problems/tracking_error.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <vector>

#include "core/portable_math.hpp"
#include "kkt.hpp"
#include "linalg/cholesky.hpp"
#include "qp/goldfarb_idnani.hpp"
#include "random_covariance.hpp"
#include "solve/solve.hpp"
#include "user_kkt.hpp"

namespace
{

using po::Data;
using po::Failure;
using po::FailureKind;
using po::Objective;
using po::Result;
using po::SolveStatus;
using po::Spec;
using po::testing::dot;

constexpr double kRiskFree = 0.001;
constexpr const char* kRankMessage =
    "returns minus the risk-free rate do not have full column rank numerically";

struct Series
{
    std::vector<double> returns;
    std::vector<double> benchmark;
    std::size_t periods;
};

Spec tracking_error()
{
    Spec spec;
    spec.objective = Objective::TrackingError;
    return spec;
}

Spec long_only(Spec spec)
{
    spec.lower = 0.0;
    return spec;
}

std::vector<double> random_returns(std::size_t periods, std::size_t n, std::uint64_t seed)
{
    return po::testing::random_vector(periods * n, seed, -0.05, 0.05);
}

std::vector<double> weights_summing_to_one(std::size_t n, std::uint64_t seed)
{
    std::vector<double> weights = po::testing::random_vector(n, seed, -0.2, 1.0);
    double total = 0.0;
    for (double weight : weights)
    {
        total += weight;
    }
    for (double& weight : weights)
    {
        weight /= total;
    }
    return weights;
}

// R w for the risky weights, row by row, written independently of the builder.
std::vector<double> product(const std::vector<double>& returns, std::size_t periods,
                             std::span<const double> weights)
{
    std::size_t n = weights.size();
    std::vector<double> values(periods);
    for (std::size_t t = 0; t < periods; ++t)
    {
        values[t] = dot(std::span<const double>(returns).subspan(t * n, n), weights);
    }
    return values;
}

Data data_with(const Series& series, std::size_t n, bool cash)
{
    Data data = Data::create(n, {}, {}).value();
    EXPECT_TRUE(data.set_returns(series.returns, series.benchmark, series.periods).has_value());
    if (cash)
    {
        data.set_risk_free(kRiskFree);
    }
    return data;
}

// grad f = 2 R~'(R~ w + rf 1 - b), with R~ = R - rf 1 1' and rf = 0 without cash, as its two terms 2 R~'R~ w
// and -2 R~'(b - rf 1).
po::testing::ObjectiveGradient objective_gradient(const Data& data, std::span<const double> weights)
{
    std::size_t n = data.asset_count();
    double rate = data.risk_free().value_or(0.0);
    std::vector<double> curvature(n, 0.0);
    std::vector<double> linear(n, 0.0);
    for (std::size_t t = 0; t < data.observation_count(); ++t)
    {
        double fitted = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            fitted += (data.returns()[t * n + i] - rate) * weights[i];
        }
        for (std::size_t i = 0; i < n; ++i)
        {
            double excess = data.returns()[t * n + i] - rate;
            curvature[i] += 2.0 * excess * fitted;
            linear[i] -= 2.0 * excess * (data.benchmark()[t] - rate);
        }
    }
    return po::testing::sum_of({curvature, linear});
}

double tracking_error_value(const Data& data, std::span<const double> weights)
{
    std::size_t n = data.asset_count();
    double rate = data.risk_free().value_or(0.0);
    double total = 0.0;
    for (std::size_t t = 0; t < data.observation_count(); ++t)
    {
        double residual = rate - data.benchmark()[t];
        for (std::size_t i = 0; i < n; ++i)
        {
            residual += (data.returns()[t * n + i] - rate) * weights[i];
        }
        total += residual * residual;
    }
    return total;
}

Result solve_checked(const Spec& spec, const Data& data, double tolerance = 1e-10)
{
    po::problems::Translation translation = po::problems::tracking_error_problem(spec, data).value();
    po::testing::expect_kkt(translation.problem, po::qp::solve(translation.problem), tolerance);
    Result result = po::solve(spec, data).value();
    po::testing::expect_user_kkt(spec, data, result, objective_gradient(data, result.weights), tolerance);
    return result;
}

void expect_rank_failure(const Spec& spec, const Data& data)
{
    std::expected<po::problems::Translation, Failure> translation =
        po::problems::tracking_error_problem(spec, data);
    ASSERT_FALSE(translation.has_value());
    EXPECT_EQ(translation.error().kind, FailureKind::InvalidArgument);
    EXPECT_EQ(translation.error().message, kRankMessage);
    std::expected<Result, Failure> result = po::solve(spec, data);
    ASSERT_FALSE(result.has_value());
    EXPECT_EQ(result.error().kind, FailureKind::InvalidArgument);
    EXPECT_EQ(result.error().message, kRankMessage);
}

std::vector<double> solve_with_normal_matrix(const std::vector<double>& returns, std::size_t periods,
                                             std::size_t n, std::vector<double> rhs)
{
    std::vector<double> normal(n * n, 0.0);
    for (std::size_t t = 0; t < periods; ++t)
    {
        for (std::size_t i = 0; i < n; ++i)
        {
            for (std::size_t j = 0; j < n; ++j)
            {
                normal[i * n + j] += returns[t * n + i] * returns[t * n + j];
            }
        }
    }
    std::vector<double> factor = po::linalg::cholesky(normal, n).value();
    po::linalg::solve_lower(factor, n, rhs);
    po::linalg::solve_lower_transposed(factor, n, rhs);
    return rhs;
}

std::vector<double> transposed_product(const std::vector<double>& returns, std::size_t periods, std::size_t n,
                                       const std::vector<double>& values)
{
    std::vector<double> result(n, 0.0);
    for (std::size_t t = 0; t < periods; ++t)
    {
        for (std::size_t i = 0; i < n; ++i)
        {
            result[i] += returns[t * n + i] * values[t];
        }
    }
    return result;
}

TEST(TrackingError, RecoversExactReplication)
{
    constexpr std::size_t periods = 60;
    constexpr std::size_t n = 5;
    std::vector<double> returns = random_returns(periods, n, 1);
    std::vector<double> expected = weights_summing_to_one(n, 2);
    Series series{returns, product(returns, periods, expected), periods};
    Data data = data_with(series, n, false);
    Result result = solve_checked(tracking_error(), data);
    ASSERT_EQ(result.weights.size(), n);
    for (std::size_t i = 0; i < n; ++i)
    {
        EXPECT_NEAR(result.weights[i], expected[i], 1e-10);
    }
    EXPECT_NEAR(tracking_error_value(data, result.weights), 0.0, 1e-24);
}

TEST(TrackingError, MatchesConstrainedLeastSquares)
{
    constexpr std::size_t periods = 60;
    constexpr std::size_t n = 6;
    std::vector<double> returns = random_returns(periods, n, 3);
    std::vector<double> benchmark = po::testing::random_vector(periods, 4, -0.05, 0.05);
    Data data = data_with(Series{returns, benchmark, periods}, n, false);
    std::vector<double> ones(n, 1.0);
    std::vector<double> inverse_ones = solve_with_normal_matrix(returns, periods, n, ones);
    std::vector<double> inverse_moment =
        solve_with_normal_matrix(returns, periods, n, transposed_product(returns, periods, n, benchmark));
    double budget_share = (1.0 - dot(ones, inverse_moment)) / dot(ones, inverse_ones);
    Result result = solve_checked(tracking_error(), data);
    for (std::size_t i = 0; i < n; ++i)
    {
        EXPECT_NEAR(result.weights[i], inverse_moment[i] + budget_share * inverse_ones[i], 1e-10);
    }
}

TEST(TrackingError, CashReplication)
{
    constexpr std::size_t periods = 60;
    constexpr std::size_t n = 5;
    std::vector<double> returns = random_returns(periods, n, 5);
    std::vector<double> expected = po::testing::random_vector(n, 6, -0.3, 0.6);
    std::vector<double> excess_returns = returns;
    for (double& value : excess_returns)
    {
        value -= kRiskFree;
    }
    std::vector<double> benchmark = product(excess_returns, periods, expected);
    for (double& value : benchmark)
    {
        value += kRiskFree;
    }
    Data data = data_with(Series{returns, benchmark, periods}, n, true);
    Result result = solve_checked(tracking_error(), data);
    ASSERT_EQ(result.weights.size(), n + 1);
    double cash = 1.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        EXPECT_NEAR(result.weights[i], expected[i], 1e-10);
        cash -= expected[i];
    }
    EXPECT_NEAR(result.weights[n], cash, 1e-10);
    EXPECT_NEAR(tracking_error_value(data, result.weights), 0.0, 1e-24);
}

TEST(TrackingError, CashWithZeroRateIsNotSingular)
{
    constexpr std::size_t periods = 40;
    constexpr std::size_t n = 4;
    Series series{random_returns(periods, n, 7), po::testing::random_vector(periods, 8, -0.05, 0.05),
                  periods};
    Data data = data_with(series, n, true);
    data.set_risk_free(0.0);
    Result result = solve_checked(tracking_error(), data);
    EXPECT_EQ(result.status, SolveStatus::Optimal);
    ASSERT_EQ(result.weights.size(), n + 1);
}

TEST(TrackingError, TargetReturnAndLongOnlyKkt)
{
    constexpr std::size_t periods = 50;
    constexpr std::size_t n = 8;
    for (std::uint64_t seed = 1; seed <= 10; ++seed)
    {
        SCOPED_TRACE(seed);
        Series series{random_returns(periods, n, seed),
                      po::testing::random_vector(periods, seed + 100, -0.05, 0.05), periods};
        std::vector<double> mu = po::testing::random_vector(n, seed + 200, 0.03, 0.15);
        Data data = Data::create(n, mu, {}).value();
        ASSERT_TRUE(data.set_returns(series.returns, series.benchmark, periods).has_value());
        Spec spec = long_only(tracking_error());
        spec.target_return = 0.09;
        Result result = solve_checked(spec, data);
        EXPECT_FALSE(std::isnan(result.target_return_multiplier));
        for (double weight : result.weights)
        {
            EXPECT_GE(weight, -1e-14);
        }
    }
}

TEST(TrackingError, CashTargetReturnAndLongOnlyKkt)
{
    constexpr std::size_t periods = 50;
    constexpr std::size_t n = 8;
    for (std::uint64_t seed = 1; seed <= 10; ++seed)
    {
        SCOPED_TRACE(seed);
        Series series{random_returns(periods, n, seed + 300),
                      po::testing::random_vector(periods, seed + 400, -0.05, 0.05), periods};
        std::vector<double> mu = po::testing::random_vector(n, seed + 500, 0.03, 0.15);
        Data data = Data::create(n, mu, {}).value();
        ASSERT_TRUE(data.set_returns(series.returns, series.benchmark, periods).has_value());
        data.set_risk_free(kRiskFree);
        Spec spec = long_only(tracking_error());
        spec.target_return = 0.06;
        Result result = solve_checked(spec, data);
        EXPECT_GE(result.weights[n], -1e-14);
    }
}

TEST(TrackingError, RankDeficientIsInvalid)
{
    constexpr std::size_t n = 5;
    Series fewer{random_returns(3, n, 9), po::testing::random_vector(3, 10, -0.05, 0.05), 3};
    expect_rank_failure(tracking_error(), data_with(fewer, n, false));

    constexpr std::size_t periods = 30;
    constexpr std::size_t assets = 4;
    std::vector<double> duplicated = random_returns(periods, assets, 11);
    for (std::size_t t = 0; t < periods; ++t)
    {
        duplicated[t * assets + 3] = duplicated[t * assets + 1];
    }
    std::vector<double> benchmark = po::testing::random_vector(periods, 12, -0.05, 0.05);
    expect_rank_failure(tracking_error(), data_with(Series{duplicated, benchmark, periods}, assets, false));

    std::vector<double> constant = random_returns(periods, assets, 13);
    for (std::size_t t = 0; t < periods; ++t)
    {
        constant[t * assets + 2] = kRiskFree;
    }
    expect_rank_failure(tracking_error(), data_with(Series{constant, benchmark, periods}, assets, true));
    Data unrelated_to_cash = data_with(Series{constant, benchmark, periods}, assets, false);
    EXPECT_TRUE(po::solve(tracking_error(), unrelated_to_cash).has_value());
}

// Returns R = U diag(sigma) V' with sigma from 0.01 down to 0.01 / condition: U from the first n columns of a
// random orthogonal factor of size periods.
std::vector<double> conditioned_returns(std::size_t periods, std::size_t n, double condition)
{
    std::vector<double> left = po::testing::orthogonal_factor(periods, 41);
    std::vector<double> right = po::testing::orthogonal_factor(n, 42);
    std::vector<double> returns(periods * n, 0.0);
    for (std::size_t k = 0; k < n; ++k)
    {
        double fraction = static_cast<double>(k) / static_cast<double>(n - 1);
        double singular = 0.01 * po::portable::exp(-fraction * po::portable::log(condition));
        for (std::size_t t = 0; t < periods; ++t)
        {
            for (std::size_t i = 0; i < n; ++i)
            {
                returns[t * n + i] += left[t * periods + k] * singular * right[i * n + k];
            }
        }
    }
    return returns;
}

// min |R w - b|^2 subject to 1'w = 1, by an independent route: w_n = 1 - sum_{i<n} w_i turns it into the
// unconstrained least squares of A = R_i - R_n (i < n) against b - R_n, solved by modified Gram-Schmidt
// with one reorthogonalization. Returns the optimal value.
double budget_least_squares(const std::vector<double>& returns, std::size_t periods, std::size_t n,
                            const std::vector<double>& benchmark)
{
    std::size_t m = n - 1;
    std::vector<std::vector<double>> columns(m, std::vector<double>(periods));
    std::vector<double> residual(periods);
    for (std::size_t t = 0; t < periods; ++t)
    {
        residual[t] = benchmark[t] - returns[t * n + m];
        for (std::size_t i = 0; i < m; ++i)
        {
            columns[i][t] = returns[t * n + i] - returns[t * n + m];
        }
    }
    for (std::size_t k = 0; k < m; ++k)
    {
        for (int pass = 0; pass < 2; ++pass)
        {
            for (std::size_t j = 0; j < k; ++j)
            {
                double projection = dot(columns[j], columns[k]);
                for (std::size_t t = 0; t < periods; ++t)
                {
                    columns[k][t] -= projection * columns[j][t];
                }
            }
        }
        double norm = std::sqrt(dot(columns[k], columns[k]));
        for (double& entry : columns[k])
        {
            entry /= norm;
        }
        double projection = dot(columns[k], residual);
        for (std::size_t t = 0; t < periods; ++t)
        {
            residual[t] -= projection * columns[k][t];
        }
    }
    return dot(residual, residual);
}

// cond(R) = 1e8: R'R has condition 1e16 and no Cholesky of it resolves the smallest direction, but R has full
// column rank to working precision, and the objective matches the least squares of R itself.
TEST(TrackingError, IllConditionedReturnsAccepted)
{
    constexpr std::size_t periods = 120;
    constexpr std::size_t n = 10;
    std::vector<double> returns = conditioned_returns(periods, n, 1e8);
    std::vector<double> benchmark = product(returns, periods, weights_summing_to_one(n, 43));
    std::vector<double> noise = po::testing::random_vector(periods, 44, -1e-3, 1e-3);
    for (std::size_t t = 0; t < periods; ++t)
    {
        benchmark[t] += noise[t];
    }
    Data data = data_with(Series{returns, benchmark, periods}, n, false);
    std::expected<Result, Failure> result = po::solve(tracking_error(), data);
    ASSERT_TRUE(result.has_value());
    ASSERT_EQ(result->status, SolveStatus::Optimal);
    double expected = budget_least_squares(returns, periods, n, benchmark);
    EXPECT_NEAR(tracking_error_value(data, result->weights), expected, 1e-10 * expected);
}

// Every portfolio returns 0.07, and the target is 1e-7 above. The returns of the two assets differ by 4e-8, so the
// start is about 1e5 away, where that difference is within the tolerance.
TEST(TrackingError, TargetMissedByAllPortfoliosOfCollinearReturnsIsInfeasible)
{
    Data data = Data::create(2, std::vector<double>{0.07, 0.07}, {}).value();
    std::vector<double> returns = {0.04, 0.04000004, 0.1, 0.09999996, 0.01, 0.00999996, -0.05, -0.04999999};
    std::vector<double> benchmark = {0.03, -0.08, 0.01, 0.01};
    ASSERT_TRUE(data.set_returns(returns, benchmark, 4).has_value());
    Spec spec = long_only(tracking_error());
    spec.target_return = 0.0700001;
    EXPECT_EQ(po::solve(spec, data).value().status, SolveStatus::Infeasible);
    spec.target_return = 0.07;
    EXPECT_EQ(po::solve(spec, data).value().status, SolveStatus::Optimal);
}

TEST(TrackingError, WithoutCovariance)
{
    constexpr std::size_t periods = 30;
    constexpr std::size_t n = 3;
    Data data = Data::create(n, {}, {}).value();
    ASSERT_FALSE(data.has_covariance());
    std::vector<double> returns = random_returns(periods, n, 14);
    std::vector<double> benchmark = po::testing::random_vector(periods, 15, -0.05, 0.05);
    ASSERT_TRUE(data.set_returns(returns, benchmark, periods).has_value());
    std::expected<Result, Failure> result = po::solve(tracking_error(), data);
    ASSERT_TRUE(result.has_value());
    EXPECT_EQ(result->status, SolveStatus::Optimal);
}

} // namespace
