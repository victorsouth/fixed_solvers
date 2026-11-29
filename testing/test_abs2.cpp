/*!
 * \file
 * \brief Регрессионный тест: метрика приращения Newton-Raphson
 *        не должна усекаться до нуля.
 *
 * Баг (commit 932ca856, fixed/fixed_nonlinear_solver.h:1072,1075,893,894):
 *   unqualified abs(double) резолвится в int abs(int) на MSVC/MinGW-UCRT,
 *   дробная часть метрики |p/max(1,|x|)| теряется, критерий остановки
 *   argument_increment_metric < argument_increment_norm ложно срабатывает.
 *
 * Тест проверяет корректное поведение: зелёный на фиксированном коде,
 * красный на баге в окружении, где проявляется усечение.
 */

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>

#include <fixed/fixed.h>

namespace {

/// Корректная формула метрики приращения (как должно быть).
inline double expected_argument_increment_factor(double argument, double argument_increment)
{
    const double arg = std::max(1.0, std::abs(argument));
    return std::abs(argument_increment / arg);
}

} // namespace

// Корректная метрика для типичного шага NR не должна обнуляться.
// На баге (MSVC/int abs) значение станет 0.0 и тест упадёт.
TEST(NewtonRaphsonAbsRegression, ArgumentIncrementMetric_IsNotTruncated)
{
    const double argument = 3.5;
    const double increment = -0.5; // шаг Ньютона для f(x)=x-3 из x0=3.5
    const double expected = expected_argument_increment_factor(argument, increment);

    ASSERT_NEAR(expected, 1.0 / 7.0, 1e-15); // самопроверка формулы

    // Проверяем реальное поведение через solve:
    // при корректной метрике солвер делает шаг и находит корень,
    // при усечении метрики до 0 критерий остановки срабатывает на 0-й итерации.
    struct LinearSystem : public fixed_system_t<1>
    {
        double residuals(const double& x) override { return x - 3.77; }
        double jacobian_dense(const double& /*x*/) override { return 1.0; }
    };

    LinearSystem sys;
    fixed_solver_parameters_t<1, 0, golden_section_search> params;
    params.argument_increment_norm = 1e-14;

    fixed_solver_result_t<1> result;
    fixed_newton_raphson<1>::solve(sys, 3.5, params, &result);

    EXPECT_NEAR(result.argument, 3.77, 1e-8)
        << "Преждевременная сходимость: метрика приращения могла усечься до 0.";
    EXPECT_NEAR(result.residuals, 0.0, 1e-8);
    EXPECT_GE(result.iteration_count, 1u);
}

// Контроль: критерий остановки не должен срабатывать, пока шаг значимый.
TEST(NewtonRaphsonAbsRegression, SignificantIncrement_DoesNotTriggerStopCriterion)
{
    const double metric = expected_argument_increment_factor(3.5, -0.5);
    const double argument_increment_norm = 1e-4;

    ASSERT_GT(metric, argument_increment_norm)
        << "Метрика приращения " << metric
        << " должна быть больше порога " << argument_increment_norm;
}
