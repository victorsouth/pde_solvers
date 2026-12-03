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
/// @note турбулентная ветвь как в hydraulic_resistance_isaev; производная — аналитическое дифференцирование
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

}

/// @brief Комбинированная λ: Стокс / Данлоп[re_laminar, re_turbulent) / Turbulent::value
/// @note границы Re — static constexpr; FA/FB и λ зависят от runtime-Ke
/// @see documents/feat-pipe-viscosity/dunlop-1-hermite-lambda-approximations.md (1), (3), (13)
/// @see documents/feat-pipe-viscosity/dunlop-3-unversal-smoother.md
template <typename Turbulent>
struct dunlop_combiner_t {
    static constexpr double re_stokes_small_boundary = 1.0;   // ниже — λ как при Re = 1 (Стокс)
    static constexpr double re_laminar = 2000.0;     // верх ламинарной ветви / левый конец Данлопа
    static constexpr double re_turbulent = 4000.0;   // правый конец Данлопа / низ турбулентной ветви

    /// @brief Формула Стокса λ = 64/Re
    static constexpr double stokes(double reynolds_number)
    {
        return 64.0 / reynolds_number;
    }

    /// @brief сглаживание Данлопа-Эрмита по (13), полином по (3)
    /// @param lambda_at_re_turbulent λ_A(Re_2, Ke)
    /// @param dlambda_dRe_at_re_turbulent (dλ_A/dRe)|_{Re_2}
    /// @see documents/feat-pipe-viscosity/dunlop-1-hermite-lambda-approximations.md (3), (13)
    static constexpr double transition(
        double reynolds_number,
        double lambda_at_re_turbulent,
        double dlambda_dRe_at_re_turbulent)
    {
        // (13): FA = λ_A(Re_2), FB = 2·FA + 2·Re_1·(dλ_A/dRe)|_{Re_2}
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
            // Параметры функции на правой границе диапазона сглаживания
            double lambda = Turbulent::value(re_turbulent, relative_roughness);
            double dlambda_dre = Turbulent::derivative(re_turbulent, relative_roughness);
            return transition(Re, lambda, dlambda_dre);
        }
        else {
            return Turbulent::value(Re, relative_roughness);
        }
    }
};

/// @brief Краткий алиас: делегирует в dunlop_combiner_t<Turbulent>::evaluate
template <typename Turbulent>
inline double dunlop_combiner(
    double reynolds_number,
    double relative_roughness)
{
    return dunlop_combiner_t<Turbulent>::evaluate(
        reynolds_number, relative_roughness);
}

/// @brief Интерполяция Данлопа (EPANET 2, стр. 189) на [2000, 4000]: C^1-стыковка Стокса с турбулентной ветвью
/// @param Re Число Рейнольдса в [2000, 4000]
/// @param lambda_4000 Значение турбулентной ветви при Re = 4000
/// @param dlambda_dRe_4000 Производная d(lambda)/d(Re) турбулентной ветви при Re = 4000
/// @deprecated используйте dunlop_combiner_t::transition / dunlop_combiner
inline double dunlop_transition_interpolation_deprecated(double Re, double lambda_4000, double dlambda_dRe_4000)
{
    constexpr double Re_laminar = 2000.0;
    constexpr double Re_turbulent = 4000.0;
    double R = Re / Re_laminar;
    double FA = lambda_4000;
    double FB = 2.0 * FA + Re_turbulent * dlambda_dRe_4000;
    double X1 = 7.0 * FA - FB;
    double X2 = 0.128 - 17.0 * FA + 2.5 * FB;
    double X3 = -0.128 + 13.0 * FA - 2.0 * FB;
    double X4 = R * (0.032 - 3.0 * FA + 0.5 * FB);
    return (X1 + R * (X2 + R * (X3 + X4)));
}

/// @brief Гидравлическое сопротивление по Альтшулю с кубической интерполяцией Данлопа (EPANET 2) на [2000, 4000]
/// @deprecated используйте hydraulic_resistance_altshul / dunlop_combiner<turbulent_formula::altshul>
inline double hydraulic_resistance_altshul_deprecated(double reynolds_number, double relative_roughness)
{
    double Re = fabs(reynolds_number);
    if (Re < 1.0) {
        return 64.0; // Стокс при Re = 1
    }
    if (Re < 2000.0) {
        return 64.0 / Re; // Ламинарный режим (Стокс)
    }
    if (Re < 4000.0) {
        // Переходная зона [2000, 4000]: кубическая интерполяция Данлопа (EPANET 2)
        // Стыковка Стокса с формулой Альтшуля lambda(Re) = 0.11 * (k_e + 68/Re)^0.25 на границе Re = 4000
        constexpr double Re_turb = 4000.0;
        double arg = relative_roughness + 68.0 / Re_turb;
        double lambda_4000 = 0.11 * pow(arg, 0.25);
        double dlambda_dRe_4000 = -lambda_4000 * 17.0 / (Re_turb * Re_turb * arg);
        return dunlop_transition_interpolation_deprecated(Re, lambda_4000, dlambda_dRe_4000);
    }
    return 0.11 * pow(relative_roughness + 68.0 / Re, 0.25); // Турбулентный режим (Альтшуль)
}

/// @brief Гидравлическое сопротивление по Шифринсону
/// \param reynolds_number
/// \param relative_roughness
/// \return
inline double hydraulic_resistance_shifrinson(double reynolds_number, double relative_roughness)
{
    return 0.11 * pow(relative_roughness, 0.25);
}

/// @brief Гидравлическое сопротивление по Альтшулю с кубической интерполяцией Данлопа на [2000, 4000]
/// @see dunlop_combiner_t, turbulent_formula::altshul
/// @see documents/feat-pipe-viscosity/dunlop-1-hermite-lambda-approximations.md (1)
inline double hydraulic_resistance_altshul(double reynolds_number, double relative_roughness)
{
    return dunlop_combiner<turbulent_formula::altshul>(reynolds_number, relative_roughness);
}

/// @brief Гидравлическое сопротивление по Альтшулю со сглаженным переходом по РД-75.180.00-КТН-258-10
inline double hydraulic_resistance_altshul_smooth(double reynolds_number, double relative_roughness)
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


/// @brief Расчет гидравлического сопротивления в широком диапазоне чисел Рейнольдса
/// Квадратичное трение по формуле Исаева [Морозова, Коршак, ф-ла (1)]
/// @param reynolds_number 
/// @param relative_roughness 
/// @return 
inline double hydraulic_resistance_isaev(double reynolds_number, double relative_roughness) {
    const double Re = fabs(reynolds_number);
    const double& Ke = relative_roughness;

    double lam;

    if (Re < 1) {
        lam = 64; // Стокс при Re = 1
    }
    else if (Re < 2320)
    {
        lam = 64 / Re; // Стокс 
    }
    else if (Re < 4000)
    {
        // Стокс + Блазиус, сглаженный переход
        double gm = 1 - exp(-0.002 * (Re - 2320));
        lam = 64 / Re * (1 - gm) + 0.3164 / pow(Re, 0.25) * gm;
    }
    else 
    {
        // Исаев по [Морозова, Коршак], ф-ла (1)
        // Граница - (Re < 560 / Ke). Была убрана, т.к. асимптота Исаева не равна Шифринсону
        lam = 1.0 / fixed_solvers::sqr(-1.8 * log10(6.8 / Re + pow(Ke / 3.7, 1.1)));
    }

    return lam;
}

/// @brief Формула расчета коэффициента гидравлического сопротивления
enum class hydraulic_resistance_formula_t
{
    /// @brief Формула Исаева
    isaev,
    /// @brief Формула Альтшуля (интерполяция Данлопа / EPANET 2 на [2000, 4000])
    altshul,
    /// @brief Формула Альтшуля со сглаженным переходом по РД-75.180.00-КТН-258-10
    altshul_smooth,
    /// @brief Формула Шифринсона
    shifrinson
};

/// @brief Возвращает указатель на функцию гидравлического сопротивления по выбранной формуле
inline double(*get_hydraulic_resistance_function(hydraulic_resistance_formula_t formula))(double, double)
{
    switch (formula)
    {
    case hydraulic_resistance_formula_t::isaev:
        return &hydraulic_resistance_isaev;
    case hydraulic_resistance_formula_t::altshul:
        return &hydraulic_resistance_altshul;
    case hydraulic_resistance_formula_t::altshul_smooth:
        return &hydraulic_resistance_altshul_smooth;
    case hydraulic_resistance_formula_t::shifrinson:
        return &hydraulic_resistance_shifrinson;
    default:
        throw std::runtime_error("Unknown hydraulic_resistance_formula_t");
    }
}

}
