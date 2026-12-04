#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

/// @brief Генераторы сеток и полный многомерный перебор для тестов pde_solvers
namespace pde_solvers_testing {
;

/// @brief Закон заполнения оси диапазона
enum class passage_law_t { Linear, Exponent };

/// @brief Генерирует values_count узлов на [x_from, x_to] по закону law
inline std::vector<double> generate_values(double x_from, double x_to,
    std::size_t values_count, passage_law_t law)
{
    constexpr double eps = 1e-8;

    if (std::abs(x_to - x_from) < eps) {
        return { x_from };
    }

    if (law == passage_law_t::Linear) {
        values_count = std::max<std::size_t>(values_count, 2);
        std::vector<double> values(values_count);

        double dx = (x_to - x_from) / (values_count - 1);
        std::generate(values.begin(), values.end(), [n = 0, x_from, dx]() mutable {
            return x_from + dx * n++;
        });
        return values;
    }
    else {
        if (std::abs(x_from) < eps) {
            throw std::runtime_error("Cannot generate progression for x_0 = 0");
        }

        values_count = std::max<std::size_t>(values_count, 2);
        std::vector<double> values(values_count);

        // Прогрессия: x_{n} = x_0 * q^n, q = (x_to / x_from)^{1/(n-1)}
        std::size_t step_count = values_count - 1;
        double q = std::pow(x_to / x_from, 1.0 / step_count);

        double x_i = x_from;
        values[0] = x_i;
        std::generate(values.begin() + 1, values.end(), [&x_i, q] {
            return x_i *= q;
        });
        return values;
    }
}

inline bool reject_nothing(const std::vector<double>&, bool) {
    return false;
}

/// @brief Рекурсивный обход плана перебора
template <typename Callback, typename VectorSelector>
void multidim_enumeration_recursion(
    const std::vector<std::vector<double>>& plan,
    std::size_t depth, std::vector<double>& combination,
    Callback visit, VectorSelector reject)
{
    for (std::size_t index = 0; index < plan[depth].size(); ++index) {
        if (depth == 0) {
            combination = std::vector<double>(
                combination.size(), std::numeric_limits<double>::quiet_NaN());
        }
        combination[depth] = plan[depth][index];

        bool is_max_depth = depth == combination.size() - 1;
        if (reject(combination, is_max_depth)) {
            continue;
        }

        if (!is_max_depth) {
            multidim_enumeration_recursion(plan, depth + 1, combination, visit, reject);
        }
        else {
            visit(combination);
        }
    }
}

/// @brief Полный перебор комбинаций плана; depth=0 — внешний цикл
template <typename Callback, typename VectorSelector = decltype(reject_nothing)>
void multidim_enumeration(const std::vector<std::vector<double>>& enumeration_plan,
    Callback visit, VectorSelector reject = reject_nothing)
{
    std::vector<double> combination;

    std::transform(enumeration_plan.begin(), enumeration_plan.end(),
        std::back_inserter(combination),
        [](const std::vector<double>& values) { return values.front(); });

    multidim_enumeration_recursion(enumeration_plan, 0, combination, visit, reject);
}

/// @brief Строит план перебора: по каждой оси — generate_values(from, to, count, law)
inline std::pair<std::vector<std::vector<double>>, double> generate_enumeration_plan(
    const std::vector<double>& from, const std::vector<double>& to,
    const std::vector<passage_law_t>& laws, const std::vector<std::size_t>& values_count_per_dim)
{
    double combination_count = 0.0;
    std::vector<std::vector<double>> result;
    for (std::size_t index = 0; index < from.size(); ++index) {
        auto values = generate_values(
            from[index], to[index], values_count_per_dim[index], laws[index]);
        if (index == 0) {
            combination_count = static_cast<double>(values.size());
        }
        else {
            combination_count *= values.size();
        }
        result.emplace_back(std::move(values));
    }
    auto plan_result = std::make_pair(std::move(result), combination_count);
    return plan_result;
}

/// @brief План перебора с одинаковым числом узлов по всем осям
inline std::pair<std::vector<std::vector<double>>, double> generate_enumeration_plan(
    const std::vector<double>& from, const std::vector<double>& to,
    const std::vector<passage_law_t>& laws, std::size_t values_count_per_dim)
{
    std::vector<std::size_t> count_per_dim_vector(from.size(), values_count_per_dim);
    auto result = generate_enumeration_plan(from, to, laws, count_per_dim_vector);
    return result;
}

}
