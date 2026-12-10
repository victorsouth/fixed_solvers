#include <fixed/fixed.h>
#include "gtest/gtest.h"

/// Система x1^2=1, x2^2=4 для проверки метрики приращения Ньютона
struct sample_system_t : fixed_system_t<2> {
    /**
     * @brief Вычисляет невязки для системы уравнений
     * @param x значения переменных
     * @return вектор невязок
     */
    virtual function_type residuals(const var_type& x) override {
        var_type r;
        r[0] = x[0] * x[0] - 1.0;
        r[1] = x[1] * x[1] - 4.0;
        return r;
    }
};

/// Проверяем, что метрика приращения фактически используется методом - на выходе нетривиальное значение последней зафиксированной метрики, и метрика не превышает заданный в исходных данных порог
TEST(NewtonArgumentIncrement, ReturnsPositiveMetricForSmallValues) {
    // Arrange: старт близко к корню (1, 2), порог 1e-6, критерий по невязке отключён
    sample_system_t system;
    fixed_system_t<2>::var_type initial_arg{0.5, 1.5};
    fixed_solver_parameters_t<2> params;
    params.iteration_count = 10;
    params.argument_increment_norm = 1e-6;
    params.residuals_norm = std::numeric_limits<double>::quiet_NaN();
    fixed_solver_result_t<2> result;

    // Act: полный solve Ньютона
    fixed_newton_raphson<2>::solve(system, initial_arg, params, &result);

    // Assert: метрика нетривиальна и не выше порога из исходных данных
    EXPECT_GT(result.argument_increment_metric, 0.0);
    EXPECT_LE(result.argument_increment_metric, params.argument_increment_norm);
}

/// Проверяем, что метрика приращения фактически используется методом - на выходе нетривиальное значение последней зафиксированной метрики, и метрика не превышает заданный в исходных данных порог
TEST(NewtonArgumentIncrement, ReturnsPositiveMetricForSmallStep) {
    // Arrange: старт дальше от корня (1, 2), порог 1e-4, критерий по невязке отключён
    sample_system_t system;
    fixed_system_t<2>::var_type initial_arg{0.1, 0.2};
    fixed_solver_parameters_t<2> params;
    params.iteration_count = 10;
    params.argument_increment_norm = 1e-4;
    params.residuals_norm = std::numeric_limits<double>::quiet_NaN();
    fixed_solver_result_t<2> result;

    // Act: полный solve Ньютона
    fixed_newton_raphson<2>::solve(system, initial_arg, params, &result);

    // Assert: метрика нетривиальна и не выше порога из исходных данных
    EXPECT_GT(result.argument_increment_metric, 0.0);
    EXPECT_LE(result.argument_increment_metric, params.argument_increment_norm);
}

/// Проверяем, что метрика приращения фактически используется методом - на выходе нетривиальное значение последней зафиксированной метрики, и метрика не превышает заданный в исходных данных порог
TEST(NewtonArgumentIncrement, ReturnsPositiveMetricForScalarCase) {
    // Arrange: скалярная система x^2=4, старт 0.1, порог 1e-6, критерий по невязке отключён
    struct scalar_system_t : fixed_system_t<1> {
        function_type residuals(const var_type& x) {
            return x * x - 4.0;
        }
    };
    scalar_system_t system;
    double initial_arg = 0.1;
    fixed_solver_parameters_t<1> params;
    params.iteration_count = 10;
    params.argument_increment_norm = 1e-6;
    params.residuals_norm = std::numeric_limits<double>::quiet_NaN();
    fixed_solver_result_t<1> result;

    // Act: полный solve Ньютона
    fixed_newton_raphson<1>::solve(system, initial_arg, params, &result);

    // Assert: метрика нетривиальна и не выше порога из исходных данных
    EXPECT_GT(result.argument_increment_metric, 0.0);
    EXPECT_LE(result.argument_increment_metric, params.argument_increment_norm);
}
