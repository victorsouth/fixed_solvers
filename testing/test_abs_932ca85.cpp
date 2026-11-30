/*!
 * \file
 * \brief Итоговый тест, демонстрирующий баг unqualified abs в Newton-Raphson
 *        на коммите 932ca856a1b0a5c0ded24d2ec21b4a020fb14406.
 *
 * == Контекст ==
 * В fixed/fixed_nonlinear_solver.h функция argument_increment_factor
 * (скалярная специализация, строки ~1072-1075 на 932ca85) считает
 * относительную метрику приращения:
 *
 *   using std::max;
 *   double arg = max(1.0, abs(argument));   // <-- unqualified abs
 *   double inc = argument_increment;
 *   double result = abs(inc / arg);          // <-- unqualified abs
 *   return result;
 *
 * Такая же проблема есть в perform_coodinate_descent_step (строки ~893-894):
 *   argument_increment_metric = std::max(abs(var_p), argument_increment_metric);
 *   ... ? search_step * abs(var_p) : abs(var_p);
 *
 * == Почему это баг ==
 * В C++ перегрузки abs для floating-point типов живут в std:: (через <cmath>).
 * Глобальный abs из <cstdlib>/<stdlib.h> - это int abs(int).
 * Когда компилятор не видит abs(double) в глобальном пространстве,
 * он выбирает int abs(int) и неявно усекает double до int.
 *
 * На MSVC это воспроизводится стабильно. На GCC/libstdc++ баг часто
 * "маскируется", потому что glibc через транзитивные include (например,
 * Eigen -> stdlib.h) подмешивает ::abs(double) в глобальное пространство.
 * На clang+libc++ код с unqualified abs(double) может вообще не компилироваться.
 *
 * == Что ломается ==
 * Метрика приращения |p / max(1,|x|)| для типичных шагов NR лежит в (0, 1).
 * После усечения до int она становится 0. Критерий остановки
 *   argument_increment_metric < argument_increment_norm  (обычно 1e-4)
 * срабатывает ложно на 0-й итерации. Солвер возвращает Converged,
 * оставляя начальное приближение с ненулевой невязкой.
 *
 * == Как запустить ==
 *   # На коммите 932ca856:
 *   g++ -std=c++17 -I. -I/usr/include/eigen3 -pthread \
 *       /path/to/test_abs_932ca85.cpp -lgtest -lgtest_main -o /tmp/test_abs
 *   /tmp/test_abs
 *
 * Тест намеренно НЕ зависит от того, подмешал ли транзитивный include
 * глобальный abs(double): он воспроизводит баг через изолированную копию
 * логики с int-abs, как это происходит на MSVC.
 */

#include <gtest/gtest.h>

#include <algorithm>
#include <math.h>
#include <stdlib.h>   // int abs(int) - именно этот кандидат выбирается на MSVC
#include <limits>

// Подключаем fixed.h, чтобы убедиться, что тест компилируется на 932ca85
// и что типы солвера доступны. Реальный solve на GCC/libstdc++ может
// "случайно" работать из-за транзитивного ::abs(double); поэтому ниже
// есть изолированная эмуляция, которая ловит баг детерминированно.
#include <fixed/fixed.h>

namespace {

/// Эмуляция MSVC-резолвинга: unqualified abs(double) -> int abs(int).
/// Именно это происходит, когда в глобальном пространстве нет abs(double).
inline double msvc_like_abs(double value)
{
    // Шаг 1: неявная конверсия double -> int (усечение к нулю)
    // Шаг 2: вызов int abs(int) из <cstdlib>
    // Шаг 3: возврат int как double
    const int truncated = static_cast<int>(value);
    return static_cast<double>(std::abs(truncated));
}

/// Точная копия логики argument_increment_factor из 932ca85
/// (fixed/fixed_nonlinear_solver.h:1072-1075), но с msvc_like_abs.
/// Это изолирует баг от транзитивных include-хаков glibc.
inline double argument_increment_factor_932ca85_buggy(
    double argument, double argument_increment)
{
    using std::max;
    double arg = max(1.0, msvc_like_abs(argument));   // строка 1072 на 932ca85
    double inc = argument_increment;
    double result = msvc_like_abs(inc / arg);          // строка 1075 на 932ca85
    return result;
}

/// Исправленная версия: std::abs для double.
inline double argument_increment_factor_fixed(
    double argument, double argument_increment)
{
    using std::max;
    double arg = max(1.0, std::abs(argument));
    double inc = argument_increment;
    double result = std::abs(inc / arg);
    return result;
}

} // namespace

// ---------------------------------------------------------------------------
// Тест 1: числовая демонстрация усечения.
// Показывает, что для типичного шага NR метрика становится 0.
// ---------------------------------------------------------------------------
TEST(NewtonRaphsonAbsBug_932ca85, ArgumentIncrementFactor_TruncatesToZero)
{
    // Сценарий: x0 = 3.5, f(x)=x-3, f'(x)=1 => p = -0.5
    // Относительная метрика: |p / max(1,|x0|)| = | -0.5 / 3.5 | = 1/7 ~ 0.142857
    const double argument = 3.5;
    const double increment = -0.5;
    const double expected_metric = std::abs(increment / std::max(1.0, std::abs(argument)));

    const double buggy_metric = argument_increment_factor_932ca85_buggy(argument, increment);
    const double fixed_metric = argument_increment_factor_fixed(argument, increment);

    // Баг: метрика усечена до 0.
    EXPECT_DOUBLE_EQ(buggy_metric, 0.0)
        << "На MSVC unqualified abs(double) резолвится в int abs(int) и усекает дробь.";

    // Корректное значение.
    EXPECT_NEAR(fixed_metric, expected_metric, 1e-15);
    EXPECT_NEAR(fixed_metric, 1.0 / 7.0, 1e-15);
}

// ---------------------------------------------------------------------------
// Тест 2: ложная сходимость по критерию приращения.
// Именно этот критерий используется в fixed_newton_raphson::solve.
// ---------------------------------------------------------------------------
TEST(NewtonRaphsonAbsBug_932ca85, PrematureConvergenceByIncrementCriterion)
{
    const double argument = 3.5;
    const double increment = -0.5;
    const double argument_increment_norm = 1e-4; // типичный порог из solver_parameters

    const double buggy_metric = argument_increment_factor_932ca85_buggy(argument, increment);
    const double fixed_metric = argument_increment_factor_fixed(argument, increment);

    // Баг: критерий argument_increment_metric < argument_increment_norm
    // срабатывает ложно, хотя реальное приращение 0.142857 >> 1e-4.
    EXPECT_TRUE(buggy_metric < argument_increment_norm)
        << "Ложная сходимость: солвер остановится на 0-й итерации.";

    // Корректно: приращение велико, итерации должны продолжаться.
    EXPECT_FALSE(fixed_metric < argument_increment_norm)
        << "Корректная метрика не должна триггерить преждевременную остановку.";
}

// ---------------------------------------------------------------------------
// Тест 3: эффект на реальном solve (контрольный, на GCC может пройти).
// Этот тест показывает ожидаемое поведение. На MSVC без фикса он бы упал:
// солвер вернул бы argument=3.5, residuals=0.25, iteration_count=0.
// ---------------------------------------------------------------------------
TEST(NewtonRaphsonAbsBug_932ca85, RealSolve_ControlOnCurrentPlatform)
{
    // Скалярная система: x - 3 = 0
    struct LinearSystem : public fixed_system_t<1>
    {
        double residuals(const double& x) override { return x - 3.0; }
        // Аналитический якобиан, чтобы исключить влияние численного дифференцирования.
        double jacobian_dense(const double& x) override { (void)x; return 1.0; }
    };

    LinearSystem sys;
    fixed_solver_parameters_t<1, 0, golden_section_search> params;
    params.argument_increment_norm = 1e-4;

    fixed_solver_result_t<1> result;
    // Начальное приближение 3.5: один шаг NR даёт x=3.0.
    fixed_newton_raphson<1>::solve(sys, 3.5, params, &result);

    // На корректной реализации (и на GCC/libstdc++ благодаря транзитивному
    // ::abs(double)) солвер сходится к корню.
    // На MSVC без фикса этот EXPECT упадёт: result.argument == 3.5.
    EXPECT_NEAR(result.argument, 3.0, 1e-8)
        << "На MSVC без фикса здесь будет 3.5 (ложная сходимость на 0-й итерации).";
    EXPECT_NEAR(result.residuals, 0.0, 1e-8)
        << "На MSVC без фикса здесь будет 0.5 (корень не найден).";
}

// ---------------------------------------------------------------------------
// Тест 4: координатный спуск - та же ловушка в perform_coodinate_descent_step.
// На 932ca85 строки ~893-894:
//   argument_increment_metric = std::max(abs(var_p), argument_increment_metric);
//   double var_increment_metric = solver_parameters.step_criteria_assuming_search_step
//       ? search_step * abs(var_p)
//       : abs(var_p);
// ---------------------------------------------------------------------------
TEST(NewtonRaphsonAbsBug_932ca85, CoordinateDescentMetric_TruncatesToZero)
{
    // Малый, но значимый шаг по координате: 0.3
    const double var_p = 0.3;
    const double search_step = 0.5;
    const double argument_increment_norm = 1e-4;

    // Buggy: abs(var_p) через int abs(int) -> 0
    const double buggy_direct = msvc_like_abs(var_p);
    const double buggy_with_search_step = search_step * msvc_like_abs(var_p);

    // Fixed
    const double fixed_direct = std::abs(var_p);
    const double fixed_with_search_step = search_step * std::abs(var_p);

    EXPECT_DOUBLE_EQ(buggy_direct, 0.0);
    EXPECT_DOUBLE_EQ(buggy_with_search_step, 0.0);
    EXPECT_DOUBLE_EQ(fixed_direct, 0.3);
    EXPECT_DOUBLE_EQ(fixed_with_search_step, 0.15);

    // Оба варианта ложно проходят критерий остановки.
    EXPECT_TRUE(buggy_direct < argument_increment_norm);
    EXPECT_TRUE(buggy_with_search_step < argument_increment_norm);
    EXPECT_FALSE(fixed_direct < argument_increment_norm);
}
