#pragma once

namespace pde_solvers {
;

/// Формулы λ(Re, Ke) в переходной и турбулентной зоне
/// (а также их производные); используются в
/// универсальном конструкторе λ по Данлопу
/// @see documents/feat-pipe-viscosity/dunlop-1-hermite-lambda-approximations.md приложение Б
/// @see documents/feat-pipe-viscosity/dunlop-3-unversal-smoother.md
namespace turbulent_formula {

/// @brief Формула Альтшуля λ = 0.11 (Ke + 68/Re)^0.25
/// @see documents/feat-pipe-viscosity/dunlop-1-hermite-lambda-approximations.md приложение Б.2 (2a)
struct altshul {
    /// @brief Коэффициент гидравлического сопротивления λ(Re, Ke)
    static double value(double reynolds_number, double relative_roughness)
    {
        return 0.11 * pow(relative_roughness + 68.0 / reynolds_number, 0.25);
    }
    /// @brief Производная dλ/dRe = -1.87/Re^2 (Ke + 68/Re)^{-0.75}
    /// @see documents/feat-pipe-viscosity/dunlop-1-hermite-lambda-approximations.md приложение Б.2
    static double derivative(double reynolds_number, double relative_roughness)
    {
        double arg = relative_roughness + 68.0 / reynolds_number;
        double result = -1.87 / (reynolds_number * reynolds_number) * pow(arg, -0.75);
        return result;
    }
};

/// @brief Формула Исаева λ = [-1.8 log10(6.8/Re + (Ke/3.7)^1.1)]^{-2}
/// @note производная — аналитическое дифференцирование
struct isaev {
    /// @brief Коэффициент гидравлического сопротивления λ(Re, Ke)
    static double value(double reynolds_number, double relative_roughness)
    {
        double u = 6.8 / reynolds_number + pow(relative_roughness / 3.7, 1.1);
        double result = 1.0 / fixed_solvers::sqr(-1.8 * log10(u));
        return result;
    }
    /// @brief Производная dλ/dRe
    static double derivative(double reynolds_number, double relative_roughness)
    {
        double u = 6.8 / reynolds_number + pow(relative_roughness / 3.7, 1.1);
        double L = -1.8 * log10(u);
        // λ = L^{-2}; dL/dRe = 1.8 * 6.8 / (u ln(10) Re^2)
        double dL_dRe = 1.8 * 6.8 / (u * log(10.0) * reynolds_number * reynolds_number);
        double result = -2.0 / (L * L * L) * dL_dRe;
        return result;
    }
};

/// @brief Приближение Свами–Джайна к Коулбруку–Уайту (Dunlop / EPANET)
/// @see documents/feat-pipe-viscosity/dunlop-1-hermite-lambda-approximations.md приложение Б.1 (2)
struct swamee_jain {
    /// @brief Коэффициент гидравлического сопротивления λ(Re, Ke)
    static double value(double reynolds_number, double relative_roughness)
    {
        double u = relative_roughness / 3.7 + 5.74 * pow(reynolds_number, -0.9);
        double result = 0.25 / fixed_solvers::sqr(log10(u));
        return result;
    }
    /// @brief Производная dλ/dRe
    /// @see documents/feat-pipe-viscosity/dunlop-1-hermite-lambda-approximations.md приложение Б.1
    static double derivative(double reynolds_number, double relative_roughness)
    {
        double u = relative_roughness / 3.7 + 5.74 * pow(reynolds_number, -0.9);
        double log10_u = log10(u);
        double du_dRe = -5.74 * 0.9 * pow(reynolds_number, -1.9);
        double result = -0.5 * pow(log10_u, -3.0) / (u * log(10.0)) * du_dRe;
        return result;
    }
};

/// @brief Формула Шифринсона λ = 0.11 Ke^0.25
struct shifrinson {
    /// @brief Коэффициент гидравлического сопротивления λ(Ke)
    static double value(double /*reynolds_number*/, double relative_roughness)
    {
        return 0.11 * pow(relative_roughness, 0.25);
    }
    /// @brief Производная dλ/dRe (не зависит от Re)
    static double derivative(double /*reynolds_number*/, double /*relative_roughness*/)
    {
        return 0.0;
    }
};

}

/// @brief λ: Стокс / Данлоп на [re_laminar, re_turbulent) / Turbulent
/// @tparam Turbulent турбулентная ветвь с value(Re, Ke) и derivative(Re, Ke)
/// @see documents/feat-pipe-viscosity/dunlop-1-hermite-lambda-approximations.md
/// @see documents/feat-pipe-viscosity/dunlop-3-unversal-smoother.md
template <typename Turbulent>
struct dunlop_combiner_t {
    /// @brief Нижняя отсечка Re: ниже — λ как при Re = 1 (Стокс)
    static constexpr double re_stokes_small_boundary = 1.0;
    /// @brief Верх ламинара / левый конец интервала Данлопа
    static constexpr double re_laminar = 2000.0;
    /// @brief Правый конец Данлопа / низ турбулентной ветви
    static constexpr double re_turbulent = 4000.0;
    /// @brief Стокс: λ = 64/Re
    static constexpr double stokes(double reynolds_number)
    {
        return 64.0 / reynolds_number;
    }
    /// @brief Эрмитова интерполяция Данлопа на [re_laminar, re_turbulent)
    /// @param lambda_at_re_turbulent λ турбулентной ветви при re_turbulent
    /// @param dlambda_dRe_at_re_turbulent dλ/dRe турбулентной ветви при re_turbulent
    static constexpr double transition(
        double reynolds_number,
        double lambda_at_re_turbulent,
        double dlambda_dRe_at_re_turbulent)
    {
        double FA = lambda_at_re_turbulent;
        double FB = 2.0 * FA + 2.0 * re_laminar * dlambda_dRe_at_re_turbulent;
        double R = reynolds_number / re_laminar;
        double X1 = 7.0 * FA - FB;
        double X2 = 0.128 - 17.0 * FA + 2.5 * FB;
        double X3 = -0.128 + 13.0 * FA - 2.0 * FB;
        double X4 = 0.032 - 3.0 * FA + 0.5 * FB;
        double result = X1 + R * (X2 + R * (X3 + R * X4));
        return result;
    }
    /// @brief λ(Re, Ke) по зонам Re
    static double evaluate(
        double reynolds_number,
        double relative_roughness)
    {
        double Re = reynolds_number < 0.0 ? -reynolds_number : reynolds_number;
        if (Re < re_laminar)
        {
            Re = std::max(Re, re_stokes_small_boundary);
            return stokes(Re);
        }
        else if (Re < re_turbulent)
        {
            double lambda = Turbulent::value(re_turbulent, relative_roughness);
            double dlambda_dre = Turbulent::derivative(re_turbulent, relative_roughness);
            return transition(Re, lambda, dlambda_dre);
        }
        else {
            return Turbulent::value(Re, relative_roughness);
        }
    }
};

/// @brief Алиас dunlop_combiner_t<Turbulent>::evaluate
template <typename Turbulent>
inline double dunlop_combiner(
    double reynolds_number,
    double relative_roughness)
{
    return dunlop_combiner_t<Turbulent>::evaluate(
        reynolds_number, relative_roughness);
}

/// @brief Формула расчета коэффициента гидравлического сопротивления
enum class hydraulic_resistance_formula_t
{
    /// @brief Формула Исаева (интерполяция Данлопа на [2000, 4000])
    isaev,
    /// @brief Формула Альтшуля (интерполяция Данлопа / EPANET 2 на [2000, 4000])
    altshul,
    /// @brief Альтшуль с экспоненциальным сглаживанием на [2320, 4000)
    altshul_exp_smooth,
    /// @brief Формула Шифринсона (интерполяция Данлопа на [2000, 4000])
    shifrinson
};

inline double hydraulic_resistance_altshul_exp_smooth(double reynolds_number, double relative_roughness);

/// @brief Возвращает указатель на функцию гидравлического сопротивления по выбранной формуле
inline double(*get_hydraulic_resistance_function(hydraulic_resistance_formula_t formula))(double, double)
{
    switch (formula)
    {
    case hydraulic_resistance_formula_t::isaev:
        return &dunlop_combiner<turbulent_formula::isaev>;
    case hydraulic_resistance_formula_t::altshul:
        return &dunlop_combiner<turbulent_formula::altshul>;
    case hydraulic_resistance_formula_t::altshul_exp_smooth:
        return &hydraulic_resistance_altshul_exp_smooth;
    case hydraulic_resistance_formula_t::shifrinson:
        return &dunlop_combiner<turbulent_formula::shifrinson>;
    default:
        throw std::runtime_error("Unknown hydraulic_resistance_formula_t");
    }
}

/// @brief Альтшуль с экспоненциальным сглаживанием на [2320, 4000)
inline double hydraulic_resistance_altshul_exp_smooth(double reynolds_number, double relative_roughness)
{
    double Re = fabs(reynolds_number);
    double ke = relative_roughness;

    double lam;
    if (Re < 1.0) {
        lam = 64.0;
    }
    else if (Re < 2320.0) {
        lam = 64.0 / Re;
    }
    else if (Re < 4000.0) {
        double gm = 1.0 - exp(-0.002 * (Re - 2320.0));
        lam = 64.0 / Re * (1.0 - gm) + 0.3164 / pow(Re, 0.25) * gm;
    }
    else if (Re < 560.0 / ke) {
        lam = 0.11 * pow(68.0 / Re + ke, 0.25);
    }
    else {
        lam = 0.11 * pow(ke, 0.25);
    }

    return lam;
}

}
