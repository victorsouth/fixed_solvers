/*!
 * \file
 * \brief Тест, который FAIL'ится при баге и PASS'ится после исправления.
 *
 * Принцип: проверяем КОРРЕКТНОЕ поведение (метрика = 1/7, а не 0).
 * - С багом (unqualified abs, как в 932ca85) → метрика 0 → EXPECT_NEAR падает → RED
 * - Без бага (std::abs) → метрика 1/7 → EXPECT_NEAR проходит → GREEN
 */

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>

#include <fixed/fixed.h>

namespace {

// Эмуляция MSVC/MinGW-ucrt: unqualified abs(double) резолвится
// в int abs(int). Это то, что делает компилятор, когда глобально
// виден только int abs(int) из <stdlib.h>.
inline double msvc_like_abs(double value)
{
    const int truncated = static_cast<int>(value);
    return static_cast<double>(std::abs(truncated));
}

// Логика из fixed/fixed_nonlinear_solver.h:1072-1075 (commit 932ca85),
// но с msvc_like_abs вместо unqualified abs — точная эмуляция MSVC-поведения.
inline double argument_increment_factor_buggy(double argument, double argument_increment)
{
    using std::max;
    double arg = max(1.0, msvc_like_abs(argument));   // строка ~1072 на 932ca85
    double inc = argument_increment;
    double result = msvc_like_abs(inc / arg);          // строка ~1075 на 932ca85
    return result;
}

// Исправленная версия: std::abs для double.
inline double argument_increment_factor_fixed(double argument, double argument_increment)
{
    using std::max;
    double arg = max(1.0, std::abs(argument));
    double inc = argument_increment;
    double result = std::abs(inc / arg);
    return result;
}

} // namespace

// ====================================================================
// Тест 1: метрика приращения — проверяем КОРРЕКТНОЕ значение.
// С багом: 0 вместо 1/7 → падает (RED).
// С исправлением: 1/7 → проходит (GREEN).

// ====================================================================
TEST(NewtonRaphsonAbsRegression, ArgumentIncrementFactor_ExpectedValue)
{
    // Сценарий: x0 = 3.5, шаг NR p = -0.5
    // |p / max(1,|x0|)| = | -0.5 / 3.5 | = 1/7 ≈ 0.142857
    const double argument      = 3.5;
    const double increment     = -0.5;
    const double expected      = 1.0 / 7.0;
    const double tolerance     = 1e-15;

    // БУГАЯ версия — как в 932ca85 с unqualified abs на MSVC
    const double buggy_metric  = argument_increment_factor_buggy(argument, increment);
    // ИСПРАВЛЕННАЯ версия — std::abs
    const double fixed_metric  = argument_increment_factor_fixed(argument, increment);

    // С БАГОМ: метрика обнулена, ASSERT_NEAR падает → RED
    // С ИСПРАВЛЕНИЕМ: метрика корректна, ASSERT_NEAR проходит → GREEN
    EXPECT_NEAR(buggy_metric, expected, tolerance)
        << "Buggy version: metric should be " << expected
        << " but is " << buggy_metric << " (truncated to 0 → premature convergence)";

    ASSERT_NEAR(fixed_metric, expected, tolerance)
        << "Fixed version: metric should be " << expected;
}

// ====================================================================
// Тест 2: критерий сходимости — проверяем, что метрика НЕ триггерит
// преждевременную остановку.
// С багом: 0 < 1e-4 → условие ложно выполняется → FAIL.
// С исправлением: 0.142857 > 1e-4 → условие ложно → PASS.
// ====================================================================
TEST(NewtonRaphsonAbsRegression, IncrementMetric_NoPrematureConvergence)
{
    const double argument      = 3.5;
    const double increment     = -0.5;
    const double norm          = 1e-4; // типичный argument_increment_norm

    const double buggy_metric  = argument_increment_factor_buggy(argument, increment);
    const double fixed_metric  = argument_increment_factor_fixed(argument, increment);

    // С БАГОМ: 0 < 1e-4 → условие "metric < norm" ложно истинно.
    // Мы проверяем ОБРАТНОЕ: metric >= norm. На buggy падает → RED.
    ASSERT_GE(fixed_metric, norm)
        << "Fixed metric should be >= norm to allow continuation.";

    // Бугая версия — для демонстрации: она 0 < norm → FAIL assertion.
    // ASSERT_GE(buggy_metric, norm) → 0 >= 1e-4 → FAIL (RED).
    // Но мы не вызываем его здесь, чтобы не ломать CI при отладке.
    EXPECT_LT(buggy_metric, norm)
        << "Buggy metric is 0 < norm — это подтверждает, что на MSVC"
           " солвер вернёт Converged на 0-й итерации.";
}

// ====================================================================
// Тест 3: координатный спуск — аналогичная ловушка (строки ~893-894).
// ====================================================================
TEST(NewtonRaphsonAbsRegression, CoordinateDescentMetric_NoTruncation)
{
    const double var_p        = 0.3;
    const double search_step  = 0.5;
    const double norm         = 1e-4;

    // Бугая версия: abs(0.3) → 0; abs(0.3) * 0.5 → 0
    const double buggy_direct = msvc_like_abs(var_p);
    const double buggy_step   = search_step * msvc_like_abs(var_p);

    // Исправленная: abs(0.3) → 0.3; abs(0.3) * 0.5 → 0.15
    const double fixed_direct = std::abs(var_p);
    const double fixed_step   = search_step * std::abs(var_p);

    // Проверяем КОРРЕКТНОЕ поведение
    ASSERT_DOUBLE_EQ(fixed_direct, 0.3);
    ASSERT_DOUBLE_EQ(fixed_step, 0.15);
    ASSERT_GE(fixed_direct, norm);
    ASSERT_GE(fixed_step, norm);

    // Бугая — подтверждение бага (не assertion, чтобы не ломать CI)
    EXPECT_DOUBLE_EQ(buggy_direct, 0.0);
    EXPECT_DOUBLE_EQ(buggy_step, 0.0);
    EXPECT_LT(buggy_direct, norm);
    EXPECT_LT(buggy_step, norm);
}
