#include "qp/goldfarb_idnani.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <new>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

#include "fuzz/known_shape_fixture.hpp"
#include "fuzz/random_problems.hpp"
#include "fuzz/sign_pattern_reference.hpp"
#include "kkt.hpp"
#include "linalg/cholesky.hpp"
#include "random_covariance.hpp"
#include "user_kkt.hpp"

// GCC cannot see that the replaced operator new below is the one that hands out the pointers freed here.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic ignored "-Wmismatched-new-delete"
#endif

// A failure of the global operator new on demand, for the tests of exception safety: with the countdown at -1
// (its value outside those tests) every allocation goes to malloc, and with it at k >= 0 the allocation after
// the next k throws std::bad_alloc, once.
std::atomic<long> allocations_until_failure{-1};

void* operator new(std::size_t size)
{
    long remaining = allocations_until_failure.load(std::memory_order_relaxed);
    if (remaining >= 0 && allocations_until_failure.fetch_sub(1, std::memory_order_relaxed) == 0)
    {
        allocations_until_failure.store(-1, std::memory_order_relaxed);
        throw std::bad_alloc();
    }
    void* pointer = std::malloc(size == 0 ? 1 : size);
    if (pointer == nullptr)
    {
        throw std::bad_alloc();
    }
    return pointer;
}

void* operator new[](std::size_t size)
{
    return operator new(size);
}

// The nothrow forms take no part in the countdown. They are here because the library's own would pair another
// allocator with the operator delete below, which AddressSanitizer rejects.
void* operator new(std::size_t size, const std::nothrow_t&) noexcept
{
    return std::malloc(size == 0 ? 1 : size);
}

void* operator new[](std::size_t size, const std::nothrow_t& tag) noexcept
{
    return operator new(size, tag);
}

void operator delete(void* pointer) noexcept
{
    std::free(pointer);
}

void operator delete(void* pointer, std::size_t) noexcept
{
    std::free(pointer);
}

void operator delete[](void* pointer) noexcept
{
    std::free(pointer);
}

void operator delete[](void* pointer, std::size_t) noexcept
{
    std::free(pointer);
}

namespace
{

using po::qp::Problem;
using po::qp::Solution;
using po::qp::Status;

Problem unconstrained_problem(std::size_t n, std::uint64_t seed, double linear_scale)
{
    Problem problem;
    problem.n = n;
    problem.hessian = po::testing::random_covariance(n, seed);
    problem.linear = po::testing::random_vector(n, seed + 1000, -linear_scale, linear_scale);
    return problem;
}

void scale_hessian(Problem& problem, double factor)
{
    for (double& entry : problem.hessian)
    {
        entry *= factor;
    }
}

void scale_objective(Problem& problem, double factor)
{
    scale_hessian(problem, factor);
    for (double& entry : problem.linear)
    {
        entry *= factor;
    }
}

std::vector<double> solve_hessian(const Problem& problem, std::vector<double> rhs)
{
    std::vector<double> factor = po::linalg::cholesky(problem.hessian, problem.n).value();
    po::linalg::solve_lower(factor, problem.n, rhs);
    po::linalg::solve_lower_transposed(factor, problem.n, rhs);
    return rhs;
}

std::vector<double> unconstrained_minimizer(const Problem& problem)
{
    std::vector<double> negated_linear(problem.n);
    for (std::size_t i = 0; i < problem.n; ++i)
    {
        negated_linear[i] = -problem.linear[i];
    }
    return solve_hessian(problem, negated_linear);
}

std::vector<double> unit_row(std::size_t n, std::size_t index, double value)
{
    std::vector<double> row(n, 0.0);
    row[index] = value;
    return row;
}

void add_equality(Problem& problem, const std::vector<double>& row, double rhs)
{
    problem.equality_rows.insert(problem.equality_rows.end(), row.begin(), row.end());
    problem.equality_rhs.push_back(rhs);
}

void add_inequality(Problem& problem, const std::vector<double>& row, double rhs)
{
    problem.inequality_rows.insert(problem.inequality_rows.end(), row.begin(), row.end());
    problem.inequality_rhs.push_back(rhs);
}

void add_bounds(Problem& problem, const std::vector<double>& lower, const std::vector<double>& upper)
{
    for (std::size_t i = 0; i < problem.n; ++i)
    {
        add_inequality(problem, unit_row(problem.n, i, 1.0), lower[i]);
        add_inequality(problem, unit_row(problem.n, i, -1.0), -upper[i]);
    }
}

void expect_all_nan(const std::vector<double>& values, std::size_t size)
{
    ASSERT_EQ(values.size(), size);
    for (double value : values)
    {
        EXPECT_TRUE(std::isnan(value));
    }
}

TEST(GoldfarbIdnani, Unconstrained)
{
    constexpr std::size_t n = 6;
    Problem problem = unconstrained_problem(n, 3, 1.0);
    std::vector<double> expected = unconstrained_minimizer(problem);
    Solution solution = po::qp::solve(problem);
    ASSERT_EQ(solution.status, Status::Optimal);
    ASSERT_EQ(solution.x.size(), n);
    double scale = po::testing::largest_magnitude(expected);
    for (std::size_t i = 0; i < n; ++i)
    {
        EXPECT_NEAR(solution.x[i], expected[i], 1e-12 * scale);
    }
    po::testing::expect_kkt(problem, solution);
}

TEST(GoldfarbIdnani, EqualityOnly)
{
    constexpr std::size_t n = 4;
    Problem problem = unconstrained_problem(n, 5, 1.0);
    problem.linear.assign(n, 0.0);
    add_equality(problem, std::vector<double>(n, 1.0), 1.0);
    std::vector<double> direction = solve_hessian(problem, std::vector<double>(n, 1.0));
    double total = 0.0;
    for (double value : direction)
    {
        total += value;
    }
    Solution solution = po::qp::solve(problem);
    ASSERT_EQ(solution.status, Status::Optimal);
    ASSERT_EQ(solution.x.size(), n);
    double scale = po::testing::largest_magnitude(direction) / total;
    for (std::size_t i = 0; i < n; ++i)
    {
        EXPECT_NEAR(solution.x[i], direction[i] / total, 1e-12 * scale);
    }
    ASSERT_EQ(solution.equality_multipliers.size(), 1u);
    EXPECT_GT(solution.equality_multipliers[0], 0.0);
    EXPECT_NEAR(solution.equality_multipliers[0], 1.0 / total, 1e-12 / total);
    po::testing::expect_kkt(problem, solution);
}

// Seed 2: the first whose unconstrained minimizer is negative exactly where the bounds bind.
TEST(GoldfarbIdnani, ActiveBounds)
{
    constexpr std::size_t n = 5;
    Problem problem = unconstrained_problem(n, 2, 1.0);
    const std::vector<double> optimum = {0.3, 0.0, 0.4, 0.0, 0.3};
    const std::vector<double> bound_multipliers = {0.0, 0.05, 0.0, 0.05, 0.0};
    for (std::size_t i = 0; i < n; ++i)
    {
        problem.linear[i] = bound_multipliers[i] - po::testing::row_dot(problem.hessian, i, optimum);
        add_inequality(problem, unit_row(n, i, 1.0), 0.0);
    }
    std::vector<double> unconstrained = unconstrained_minimizer(problem);
    for (std::size_t i = 0; i < n; ++i)
    {
        ASSERT_EQ(unconstrained[i] < 0.0, bound_multipliers[i] > 0.0) << "fixture precondition at " << i;
    }
    Solution solution = po::qp::solve(problem);
    po::testing::expect_kkt(problem, solution);
    ASSERT_EQ(solution.x.size(), n);
    ASSERT_EQ(solution.inequality_multipliers.size(), n);
    for (std::size_t i = 0; i < n; ++i)
    {
        EXPECT_NEAR(solution.x[i], optimum[i], 1e-12);
        EXPECT_NEAR(solution.inequality_multipliers[i], bound_multipliers[i], 1e-12);
    }
    EXPECT_GT(solution.inequality_multipliers[1], 0.0);
    EXPECT_GT(solution.inequality_multipliers[3], 0.0);
}

TEST(GoldfarbIdnani, ReportsActiveInequalities)
{
    constexpr std::size_t n = 5;
    Problem problem = unconstrained_problem(n, 3, 1.0);
    const std::vector<double> optimum = {0.3, 0.0, 0.4, 0.0, 0.3};
    const std::vector<double> bound_multipliers = {0.0, 0.05, 0.0, 0.05, 0.0};
    for (std::size_t i = 0; i < n; ++i)
    {
        problem.linear[i] = bound_multipliers[i] - po::testing::row_dot(problem.hessian, i, optimum);
        add_inequality(problem, unit_row(n, i, -1.0), -1.0);
        add_inequality(problem, unit_row(n, i, 1.0), 0.0);
    }
    Solution solution = po::qp::solve(problem);
    ASSERT_EQ(solution.status, Status::Optimal);
    EXPECT_EQ(solution.active_inequalities, (std::vector<std::size_t>{3, 7}));

    add_equality(problem, std::vector<double>(n, 1.0), 6.0);
    Solution infeasible = po::qp::solve(problem);
    ASSERT_EQ(infeasible.status, Status::Infeasible);
    EXPECT_TRUE(infeasible.active_inequalities.empty());
}

TEST(GoldfarbIdnani, InfeasibleBounds)
{
    constexpr std::size_t n = 3;
    Problem problem = unconstrained_problem(n, 7, 1.0);
    add_equality(problem, std::vector<double>(n, 1.0), 1.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        add_inequality(problem, unit_row(n, i, -1.0), -0.3);
    }
    Solution solution = po::qp::solve(problem);
    EXPECT_EQ(solution.status, Status::Infeasible);
    expect_all_nan(solution.x, n);
}

TEST(GoldfarbIdnani, RedundantConsistentEquality)
{
    constexpr std::size_t n = 4;
    Problem problem = unconstrained_problem(n, 13, 1.0);
    add_equality(problem, std::vector<double>(n, 1.0), 1.0);
    add_equality(problem, std::vector<double>(n, 2.0), 2.0);
    Solution solution = po::qp::solve(problem);
    EXPECT_EQ(solution.status, Status::Optimal);
    po::testing::expect_kkt(problem, solution);
}

TEST(GoldfarbIdnani, InconsistentEqualities)
{
    constexpr std::size_t n = 4;
    Problem problem = unconstrained_problem(n, 17, 1.0);
    add_equality(problem, std::vector<double>(n, 1.0), 1.0);
    add_equality(problem, std::vector<double>(n, 1.0), 2.0);
    Solution solution = po::qp::solve(problem);
    EXPECT_EQ(solution.status, Status::Infeasible);
    expect_all_nan(solution.x, n);
}

TEST(GoldfarbIdnani, EqualBoundsFixVariable)
{
    constexpr std::size_t n = 3;
    Problem problem = unconstrained_problem(n, 19, 1.0);
    add_inequality(problem, unit_row(n, 0, 1.0), 0.2);
    add_inequality(problem, unit_row(n, 0, -1.0), -0.2);
    Solution solution = po::qp::solve(problem);
    po::testing::expect_kkt(problem, solution);
    ASSERT_EQ(solution.x.size(), n);
    EXPECT_NEAR(solution.x[0], 0.2, 1e-14);
}

TEST(GoldfarbIdnani, RejectsIndefiniteHessian)
{
    Problem problem;
    problem.n = 2;
    problem.hessian = {1.0, 2.0, 2.0, 1.0};
    problem.linear = {0.0, 0.0};
    EXPECT_THROW(po::qp::solve(problem), std::invalid_argument);
}

TEST(GoldfarbIdnani, RejectsInconsistentSizes)
{
    Problem problem = unconstrained_problem(3, 23, 1.0);
    problem.equality_rows = {1.0, 1.0};
    problem.equality_rhs = {1.0};
    EXPECT_THROW(po::qp::solve(problem), std::invalid_argument);
    problem = unconstrained_problem(3, 23, 1.0);
    problem.linear.pop_back();
    EXPECT_THROW(po::qp::solve(problem), std::invalid_argument);
}

Problem random_budget_problem(std::uint64_t seed)
{
    std::size_t n = 2 + static_cast<std::size_t>(seed % 29);
    Problem problem = unconstrained_problem(n, seed, 1.0);
    add_equality(problem, std::vector<double>(n, 1.0), 1.0);
    double equal_weight = 1.0 / static_cast<double>(n);
    std::vector<double> lower = po::testing::random_vector(n, seed + 2000, -0.5, equal_weight);
    std::vector<double> upper = po::testing::random_vector(n, seed + 3000, equal_weight, 1.0);
    add_bounds(problem, lower, upper);
    return problem;
}

TEST(GoldfarbIdnani, RandomProblemsSatisfyKkt)
{
    std::size_t active_bounds = 0;
    for (std::uint64_t seed = 1; seed <= 50; ++seed)
    {
        SCOPED_TRACE(seed);
        Problem problem = random_budget_problem(seed);
        Solution solution = po::qp::solve(problem);
        po::testing::expect_kkt(problem, solution);
        for (double multiplier : solution.inequality_multipliers)
        {
            active_bounds += multiplier > 0.0 ? 1 : 0;
        }
    }
    EXPECT_GT(active_bounds, 50u);
}

TEST(GoldfarbIdnani, RedundantConsistentEqualityAtSmallScale)
{
    for (std::uint64_t seed = 1; seed <= 50; ++seed)
    {
        SCOPED_TRACE(seed);
        Problem problem = random_budget_problem(seed);
        add_equality(problem, std::vector<double>(problem.n, 2.0), 2.0);
        scale_objective(problem, 1e-4);
        Solution solution = po::qp::solve(problem);
        EXPECT_EQ(solution.status, Status::Optimal);
        po::testing::expect_kkt(problem, solution);
    }
}

TEST(GoldfarbIdnani, UsesProvidedFactor)
{
    for (std::uint64_t seed = 1; seed <= 10; ++seed)
    {
        SCOPED_TRACE(seed);
        Problem problem = random_budget_problem(seed);
        Solution internal = po::qp::solve(problem);
        problem.hessian_factor = po::linalg::cholesky(problem.hessian, problem.n).value();
        Solution provided = po::qp::solve(problem);
        po::testing::expect_kkt(problem, provided);
        EXPECT_EQ(provided.x, internal.x);
        EXPECT_EQ(provided.equality_multipliers, internal.equality_multipliers);
        EXPECT_EQ(provided.inequality_multipliers, internal.inequality_multipliers);
    }
}

TEST(GoldfarbIdnani, ProvidedFactorIsNotRefactored)
{
    Problem problem;
    problem.n = 2;
    problem.hessian = {1.0, 1.0, 1.0, 1.0};
    problem.linear = {0.0, 0.0};
    EXPECT_THROW(po::qp::solve(problem), std::invalid_argument);
    problem.hessian_factor = {1.0, 0.0, 1.0, 1e-3};
    EXPECT_EQ(po::qp::solve(problem).status, Status::Optimal);
    problem.hessian_factor.pop_back();
    EXPECT_THROW(po::qp::solve(problem), std::invalid_argument);
}

TEST(GoldfarbIdnani, FactorStandsInForAnEmptyHessian)
{
    for (std::uint64_t seed = 1; seed <= 10; ++seed)
    {
        SCOPED_TRACE(seed);
        Problem problem = random_budget_problem(seed);
        problem.hessian_factor = po::linalg::cholesky(problem.hessian, problem.n).value();
        Solution full = po::qp::solve(problem);
        problem.hessian.clear();
        Solution factor_only = po::qp::solve(problem);
        po::testing::expect_kkt(problem, factor_only);
        EXPECT_EQ(factor_only.x, full.x);
        EXPECT_EQ(factor_only.equality_multipliers, full.equality_multipliers);
        EXPECT_EQ(factor_only.inequality_multipliers, full.inequality_multipliers);
    }
}

TEST(GoldfarbIdnani, RejectsAnEmptyHessianWithoutFactor)
{
    Problem problem = random_budget_problem(3);
    std::vector<double> factor = po::linalg::cholesky(problem.hessian, problem.n).value();
    problem.hessian.clear();
    EXPECT_THROW(po::qp::solve(problem), std::invalid_argument);
    problem.hessian_factor = factor;
    problem.hessian.assign(problem.n, 1.0);
    EXPECT_THROW(po::qp::solve(problem), std::invalid_argument);
}

// G = Sigma over n - 1 assets and a nearly riskless one of variance 1e-10, and g = -t mu~ with nearly equal means
// at a daily scale, under the budget and long-only bounds: Q(t) of MAX_RETURN far along its path.
Problem riskless_asset_problem(std::size_t n, std::uint64_t seed, double t)
{
    std::size_t risky = n - 1;
    std::vector<double> covariance = po::testing::random_covariance(risky, seed);
    std::vector<double> noise = po::testing::random_vector(risky, seed + 4000, -1.0, 1.0);
    Problem problem;
    problem.n = n;
    problem.hessian.assign(n * n, 0.0);
    problem.linear.assign(n, -t * 3e-5);
    for (std::size_t i = 0; i < risky; ++i)
    {
        std::copy_n(covariance.begin() + static_cast<std::ptrdiff_t>(i * risky), risky,
                    problem.hessian.begin() + static_cast<std::ptrdiff_t>(i * n));
        problem.linear[i] = -t * (8e-5 + 1e-10 * noise[i]);
    }
    problem.hessian[n * n - 1] = 1e-10;
    add_equality(problem, std::vector<double>(n, 1.0), 1.0);
    add_bounds(problem, std::vector<double>(n, 0.0), std::vector<double>(n, 1.0));
    return problem;
}

// The solver starts from t Sigma^-1 mu~, near 3e17 in the riskless weight, and the rounding of that start leaves
// the active rows off by O(1) until the refinement at the optimum moves x onto them. Every row must hold at that
// final x to the solver's own tolerance, 1e-12 max(1, |c_k|, ||C_k|| |x|max).
TEST(GoldfarbIdnani, FinalFeasibilityAtLargeScale)
{
    constexpr std::size_t n = 30;
    Problem problem = riskless_asset_problem(n, 4, 1e12);
    Solution solution = po::qp::solve(problem);
    ASSERT_EQ(solution.status, Status::Optimal);
    double x_scale = po::testing::largest_magnitude(solution.x);
    for (std::size_t k = 0; k < problem.inequality_rhs.size(); ++k)
    {
        SCOPED_TRACE(k);
        std::span<const double> row = std::span<const double>(problem.inequality_rows).subspan(k * n, n);
        double row_norm = std::sqrt(po::testing::row_dot(problem.inequality_rows, k, row));
        double rhs = problem.inequality_rhs[k];
        double slack = po::testing::row_dot(problem.inequality_rows, k, solution.x) - rhs;
        EXPECT_GE(slack, -1e-12 * std::fmax(1.0, std::fmax(std::fabs(rhs), row_norm * x_scale)));
    }
    po::testing::expect_kkt(problem, solution);
}

TEST(GoldfarbIdnani, RandomProblemsAtExtremeScales)
{
    for (double factor : {1e-4, 1e8})
    {
        for (std::uint64_t seed = 1; seed <= 50; ++seed)
        {
            SCOPED_TRACE(testing::Message() << "factor " << factor << " seed " << seed);
            Problem problem = random_budget_problem(seed);
            scale_objective(problem, factor);
            po::testing::expect_kkt(problem, po::qp::solve(problem));
        }
    }
}

double gross_exposure(std::span<const double> x)
{
    double total = 0.0;
    for (double value : x)
    {
        total += std::fabs(value);
    }
    return total;
}

// 1'x = 1 over 2 to 8 variables with G and g random.
Problem random_simplex_problem(std::uint64_t seed)
{
    std::size_t n = 2 + static_cast<std::size_t>(seed % 7);
    Problem problem = unconstrained_problem(n, seed, 1.0);
    add_equality(problem, std::vector<double>(n, 1.0), 1.0);
    return problem;
}

TEST(GoldfarbIdnani, GrossExposureMatchesSignPatterns)
{
    std::size_t active = 0;
    for (std::uint64_t seed = 1; seed <= 100; ++seed)
    {
        SCOPED_TRACE(seed);
        Problem problem = random_simplex_problem(seed);
        double leverage = po::testing::random_vector(1, seed + 5000, 1.0, 3.0)[0];
        std::optional<double> reference = po::testing::sign_pattern_optimum(problem, leverage);
        ASSERT_TRUE(reference.has_value());
        problem.gross_exposure = po::qp::GrossExposure{std::vector<double>(problem.n, 0.0), -leverage};
        Solution solution = po::qp::solve(problem);
        po::testing::expect_kkt(problem, solution);
        EXPECT_NEAR(po::testing::qp_objective(problem, solution.x), *reference,
                    1e-10 * po::testing::qp_objective_scale(problem, solution.x));
        EXPECT_LE(gross_exposure(solution.x), leverage * (1.0 + 1e-12));
        active += solution.gross_exposure_multipliers.empty() ? 0 : 1;
    }
    EXPECT_GT(active, 50u);
}

TEST(GoldfarbIdnani, GrossExposureInactive)
{
    for (std::uint64_t seed = 1; seed <= 20; ++seed)
    {
        SCOPED_TRACE(seed);
        Problem problem = random_budget_problem(seed);
        Solution without = po::qp::solve(problem);
        problem.gross_exposure = po::qp::GrossExposure{std::vector<double>(problem.n, 0.0), -1e6};
        Solution with = po::qp::solve(problem);
        po::testing::expect_kkt(problem, with);
        EXPECT_EQ(with.x, without.x);
        EXPECT_EQ(with.equality_multipliers, without.equality_multipliers);
        EXPECT_EQ(with.inequality_multipliers, without.inequality_multipliers);
        EXPECT_EQ(with.active_inequalities, without.active_inequalities);
        EXPECT_EQ(with.iterations, without.iterations);
        EXPECT_TRUE(with.gross_exposure_signs.empty());
        EXPECT_TRUE(with.gross_exposure_multipliers.empty());
    }
}

// Under 1'x = 1 the homogeneous form L 1'x - ||x||_1 >= 0 is ||x||_1 <= L: the family with an offset and a zero
// right-hand side gives the optimum of the family with offset 0 and right-hand side -L.
TEST(GoldfarbIdnani, GrossExposureWithOffset)
{
    for (std::uint64_t seed = 1; seed <= 20; ++seed)
    {
        SCOPED_TRACE(seed);
        Problem problem = random_simplex_problem(seed);
        double leverage = po::testing::random_vector(1, seed + 5000, 1.0, 3.0)[0];
        problem.gross_exposure = po::qp::GrossExposure{std::vector<double>(problem.n, 0.0), -leverage};
        Solution plain = po::qp::solve(problem);
        problem.gross_exposure = po::qp::GrossExposure{std::vector<double>(problem.n, leverage), 0.0};
        Solution homogeneous = po::qp::solve(problem);
        po::testing::expect_kkt(problem, homogeneous);
        ASSERT_EQ(plain.status, Status::Optimal);
        double scale = po::testing::largest_magnitude(plain.x);
        for (std::size_t i = 0; i < problem.n; ++i)
        {
            EXPECT_NEAR(homogeneous.x[i], plain.x[i], 1e-12 * scale);
        }
    }
}

// The MAX_RETURN path holds the face 1'x <= L of the family as the equality -1'x = -L (Q(t) at t = 1e10 of a shape
// with cash and nearly equal means, shifted along that face). The steps from the start far away leave a residual on
// the equality well above the tolerance of the final x, and the family, evaluated at sign(x) = 1, regenerated the
// equality's own row: dependent and violated, the problem was declared infeasible. A generated row equal to an
// active explicit row is never generated.
TEST(GoldfarbIdnani, FamilyRowHeldAsEquality)
{
    po::testing::ProblemShape shape{5,    1e6,  1.0, po::testing::ProblemShape::Means::NearlyEqual,
                                    po::testing::ProblemShape::Box::None, true, 5609355878685293435ULL,
                                    1.1024736465921829};
    po::Data data = po::testing::generate(shape).data;
    std::size_t n = shape.n;
    constexpr double t = 1e10;
    Problem problem;
    problem.n = n;
    problem.hessian.assign(data.covariance().begin(), data.covariance().end());
    problem.hessian_factor.assign(data.covariance_factor().begin(), data.covariance_factor().end());
    std::vector<double> excess = po::testing::excess_mu(data);
    auto [low, high] = std::ranges::minmax(excess);
    for (double value : excess)
    {
        problem.linear.push_back(-t * (value - 0.5 * (low + high)));
    }
    problem.equality_rows.assign(n, -1.0);
    problem.equality_rhs.push_back(-*shape.leverage);
    problem.gross_exposure = po::qp::GrossExposure{std::vector<double>(n, 0.0), -*shape.leverage};
    po::testing::expect_kkt(problem, po::qp::solve(problem), 1e-9);
}

// A point of the MAX_RETURN path of the known shape under its Linux covariance (n = 24, cond(Sigma) = 1e8, nearly
// equal means, cash, the leverage only): Q(t) at the t of the climb where 22 generated rows end active, after
// generated rows have entered and left many times. It takes more iterations than a family counted as n rows allows.
TEST(GoldfarbIdnani, GrossExposureFamilyWithManyExchanges)
{
    po::testing::GeneratedProblem fixture = po::testing::fixture_problem(po::testing::known_shape_linux());
    const po::Data& data = fixture.data;
    std::size_t n = data.asset_count();
    constexpr double t = 0x1.0bf0eddf334c2p+43;
    Problem problem;
    problem.n = n;
    problem.hessian.assign(data.covariance().begin(), data.covariance().end());
    problem.hessian_factor.assign(data.covariance_factor().begin(), data.covariance_factor().end());
    for (double value : po::testing::excess_mu(data))
    {
        problem.linear.push_back(-t * value);
    }
    problem.gross_exposure = po::qp::GrossExposure{std::vector<double>(n, 0.0), -*fixture.spec.leverage};
    Solution solution = po::qp::solve(problem);
    ASSERT_EQ(solution.status, Status::Optimal);
    EXPECT_EQ(solution.gross_exposure_multipliers.size(), 22U);
    po::testing::expect_kkt(problem, solution, 1e-9);
}

// The QP of UTILITY at risk aversion 1e-5: G = 1e-5 Sigma, g = -mu, under the budget. The start G^-1 (-g) is near
// 1e4 times the final x, and the rounding of the steps from it leaves the active rows off by more than the
// tolerance of the final x.
Problem small_risk_aversion_problem(std::size_t n, std::uint64_t seed)
{
    Problem problem;
    problem.n = n;
    problem.hessian = po::testing::random_covariance(n, seed);
    scale_hessian(problem, 1e-5);
    problem.linear = po::testing::random_vector(n, seed + 500, -0.15, -0.03);
    add_equality(problem, std::vector<double>(n, 1.0), 1.0);
    return problem;
}

// Long-only with x_0 fixed at 0.2 by its two bounds: once x_0 >= 0.2 is active, x_0 <= 0.2 is its negation and is
// violated by the residual of x_0 >= 0.2 alone. A dual step on it dropped a row on a rate of rounding size, or found
// no row to drop: the problem was declared infeasible.
TEST(GoldfarbIdnani, FixedVariableFarFromTheStart)
{
    constexpr std::size_t n = 6;
    for (std::uint64_t seed = 1; seed <= 40; ++seed)
    {
        SCOPED_TRACE(seed);
        Problem problem = small_risk_aversion_problem(n, seed);
        std::vector<double> lower(n, 0.0);
        std::vector<double> upper(n, 1.0);
        lower[0] = 0.2;
        upper[0] = 0.2;
        add_bounds(problem, lower, upper);
        Solution solution = po::qp::solve(problem);
        ASSERT_EQ(solution.status, Status::Optimal);
        EXPECT_NEAR(solution.x[0], 0.2, 1e-12);
        po::testing::expect_kkt(problem, solution);
    }
}

// The leverage 1 under the budget without bounds: the feasible set is the simplex, and the row of the family at
// s = 1, -1'x >= -1, is the negation of the budget, violated by its residual alone once x >= 0.
TEST(GoldfarbIdnani, GrossExposureRowNegatesTheBudget)
{
    for (std::uint64_t seed = 1; seed <= 40; ++seed)
    {
        SCOPED_TRACE(seed);
        std::size_t n = 2 + static_cast<std::size_t>(seed % 7);
        Problem problem = small_risk_aversion_problem(n, seed);
        problem.gross_exposure = po::qp::GrossExposure{std::vector<double>(n, 0.0), -1.0};
        Solution solution = po::qp::solve(problem);
        ASSERT_EQ(solution.status, Status::Optimal);
        EXPECT_LE(gross_exposure(solution.x), 1.0 + 1e-12);
        po::testing::expect_kkt(problem, solution);
    }
}

bool same_bits(const std::vector<double>& a, const std::vector<double>& b)
{
    auto bits = [](double value) { return std::bit_cast<std::uint64_t>(value); };
    return std::ranges::equal(a, b, {}, bits, bits);
}

// The larger of the violations of the rows at x over their tolerances: at most 1 at a point that holds them all.
double worst_violation(const Problem& problem, const std::vector<double>& x)
{
    double x_scale = 0.0;
    for (double value : x)
    {
        x_scale = std::max(x_scale, std::fabs(value));
    }
    double worst = 0.0;
    auto measure = [&](const std::vector<double>& rows, const std::vector<double>& rhs, double upper_sign)
    {
        for (std::size_t i = 0; i < rhs.size(); ++i)
        {
            std::span<const double> row = std::span<const double>(rows).subspan(i * problem.n, problem.n);
            double slack = po::testing::dot(row, x) - rhs[i];
            double norm = std::sqrt(po::testing::dot(row, row));
            double violation = std::max(-slack, upper_sign * slack);
            worst = std::max(worst, violation / po::qp::feasibility_tolerance(rhs[i], norm, x_scale));
        }
    };
    measure(problem.equality_rows, problem.equality_rhs, 1.0);
    measure(problem.inequality_rows, problem.inequality_rhs, 0.0);
    return worst;
}

// Two equalities that disagree by 8.6 tolerances at the vertex. The second is within the tolerance of the far start,
// and no row is passed over at the end of the second run: only a check of every equality there refuses the point.
TEST(GoldfarbIdnani, SecondRunChecksAnEqualityAcceptedFarFromTheVertex)
{
    Problem problem;
    problem.n = 3;
    problem.hessian = {0.64573774033007225,  -0.40814247979323209, 0.018044074806067442,
                       -0.40814247979323209, 1.2576533328969419,   0.9353627131118879,
                       0.018044074806067442, 0.9353627131118879,   1.0272127805098688};
    problem.linear = {887363.33163620171, 426599.68198721576, 758702.4302187626};
    add_equality(problem, {0.0, 0.0, 1.0}, 0.19871251787723743);
    add_equality(problem, {0.0, 0.0, 1.0000000000005831}, 0.19871251788592256);
    add_inequality(problem, {-0.49833527437679648, -0.44600734925707508, -0.16703113392824043}, -0.68052742096755103);
    add_inequality(problem, {-0.88234289323128678, 0.52019914495555319, -0.64683452841121936}, -0.64148365487661685);
    add_inequality(problem, {0.47006307569963401, 0.19743788656685934, 0.2529703760465889}, 0.55295058705908884);
    add_inequality(problem, {-0.32552251281689137, 0.5651559910135584, -0.3383868511263598}, -0.07605735665312377);
    add_inequality(problem, {0.47006307572099643, 0.19743788656077627, 0.25297037602949196}, 0.55295058706150302);
    Solution solution = po::qp::solve(problem);
    EXPECT_TRUE(solution.status == Status::Infeasible || worst_violation(problem, solution.x) <= 1.0);
}

// The least-squares point of the active and the passed-over rows leaves an active one 7.7 tolerances short.
TEST(GoldfarbIdnani, SecondRunChecksTheActiveRows)
{
    Problem problem;
    problem.n = 3;
    problem.hessian = {0.27177869142569866,   -0.087626382041073023, 0.15332050160450023,
                       -0.087626382041073023, 0.97062293489739471,   0.13975886166817059,
                       0.15332050160450023,   0.13975886166817059,   1.1355157400085891};
    problem.linear = {662626.53643555834, -348063.29317637742, 652041.77940420771};
    add_equality(problem, {-0.39983464884864683, -0.62277528244632974, -0.86178474545377293}, -0.12925140897981174);
    add_equality(problem, {-0.39983464774711802, -0.62277528004068405, -0.8617847411188142}, -0.12925140845861216);
    add_inequality(problem, {0.0, 0.0, 1.0}, 0.071491254058632048);
    add_inequality(problem, {0.0, 0.0, 1.0000000949386167}, 0.071491260861385755);
    add_inequality(problem, {0.24873003240394218, 0.38741744025762681, 0.15818321748592845}, 0.053387190594776);
    add_inequality(problem, {-0.39983464792425188, -0.6227752804275295, -0.86178474181590714}, -1.0279851209780722);
    add_inequality(problem, {-0.39983464774711802, -0.62277528004068405, -0.8617847411188142}, -0.12925140845861216);
    Solution solution = po::qp::solve(problem);
    EXPECT_TRUE(solution.status == Status::Infeasible || worst_violation(problem, solution.x) <= 1.0);
}

void expect_same_solution(const Solution& cached, const Solution& fresh)
{
    EXPECT_EQ(cached.status, fresh.status);
    EXPECT_EQ(cached.iterations, fresh.iterations);
    EXPECT_TRUE(same_bits(cached.x, fresh.x));
    EXPECT_TRUE(same_bits(cached.equality_multipliers, fresh.equality_multipliers));
    EXPECT_TRUE(same_bits(cached.inequality_multipliers, fresh.inequality_multipliers));
    EXPECT_EQ(cached.active_inequalities, fresh.active_inequalities);
    EXPECT_TRUE(same_bits(cached.gross_exposure_signs, fresh.gross_exposure_signs));
    EXPECT_TRUE(same_bits(cached.gross_exposure_multipliers, fresh.gross_exposure_multipliers));
}

// x >= 0 and 1'x = 1 over G = Sigma with its factor, the shape of a MAX_RETURN path.
Problem path_problem(std::size_t n, double condition)
{
    Problem problem;
    problem.n = n;
    problem.hessian = po::testing::random_covariance(n, n + 3, condition);
    problem.hessian_factor = po::linalg::cholesky(problem.hessian, n).value();
    problem.linear.assign(n, 0.0);
    problem.equality_rows.assign(n, 1.0);
    problem.equality_rhs = {1.0};
    problem.inequality_rows.assign(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        problem.inequality_rows[i * n + i] = 1.0;
    }
    problem.inequality_rhs.assign(n, 0.0);
    return problem;
}

// The points of a path share one factor: the linear term moves with t and a row is held as an equality and
// released again. A second problem with another factor (2 L) between them must not reuse the first one's
// basis.
TEST(GoldfarbIdnani, BasisCacheIsBitIdenticalToAFreshBasis)
{
    for (std::size_t n : {1, 2, 3, 7, 16, 17, 64, 100})
    {
        for (double condition : {1e2, 1e8})
        {
            SCOPED_TRACE(testing::Message() << "n = " << n << ", condition = " << condition);
            Problem problem = path_problem(n, condition);
            Problem other = problem;
            for (double& entry : other.hessian_factor)
            {
                entry *= 2.0;
            }
            std::vector<double> excess = po::testing::random_vector(n, n + 5, 0.02, 0.12);
            po::qp::BasisCache cache;
            for (int point = 0; point < 6; ++point)
            {
                double t = 0.05 * point;
                for (std::size_t i = 0; i < n; ++i)
                {
                    problem.linear[i] = -t * excess[i];
                }
                problem.equality_rows.resize(n * (1 + point % 2), 1.0);
                problem.equality_rhs.resize(1 + point % 2, 1.0);
                expect_same_solution(po::qp::solve(problem, cache), po::qp::solve(problem));
                EXPECT_TRUE(same_bits(cache.factor, problem.hessian_factor));
                expect_same_solution(po::qp::solve(problem, cache), po::qp::solve(problem));
                expect_same_solution(po::qp::solve(other, cache), po::qp::solve(other));
                EXPECT_TRUE(same_bits(cache.factor, other.hessian_factor));
            }
        }
    }
}

// A solve that throws while it builds the basis of a new factor must leave the cache as it was, not with the
// new key over the old basis: the next solve with that factor would start from the wrong J0.
TEST(GoldfarbIdnani, BasisCacheKeepsItsPairWhenAnAllocationFails)
{
    std::size_t n = 12;
    Problem problem = path_problem(n, 1e2);
    Problem other = problem;
    for (double& entry : other.hessian_factor)
    {
        entry *= 2.0;
    }
    po::qp::BasisCache before;
    po::qp::solve(problem, before);
    po::qp::BasisCache after_other;
    po::qp::solve(other, after_other);
    int failures = 0;
    bool succeeded = false;
    for (long countdown = 0; countdown < 200; ++countdown)
    {
        SCOPED_TRACE(testing::Message() << "countdown = " << countdown);
        po::qp::BasisCache cache = before;
        allocations_until_failure.store(countdown);
        bool threw = false;
        try
        {
            po::qp::solve(other, cache);
        }
        catch (const std::bad_alloc&)
        {
            threw = true;
        }
        allocations_until_failure.store(-1);
        if (!threw)
        {
            EXPECT_TRUE(same_bits(cache.factor, after_other.factor));
            EXPECT_TRUE(same_bits(cache.basis, after_other.basis));
            succeeded = true;
            break;
        }
        ++failures;
        bool old_pair = same_bits(cache.factor, before.factor) && same_bits(cache.basis, before.basis);
        bool new_pair = same_bits(cache.factor, after_other.factor) && same_bits(cache.basis, after_other.basis);
        EXPECT_TRUE(old_pair || new_pair);
        expect_same_solution(po::qp::solve(other, cache), po::qp::solve(other));
    }
    EXPECT_GT(failures, 0);
    EXPECT_TRUE(succeeded);
}

} // namespace
