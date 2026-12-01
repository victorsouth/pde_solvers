#pragma once


/// @brief расчет разницы давления между началом и концом трубы в QP задаче
/// @param pipe 
/// @param conditions 
/// @return разница давления между началом и концом
inline double deltaP_for_solve_qP(
    const pde_solvers::iso_nonbaro_pipe_properties_t& pipe,
    const pde_solvers::iso_nonbarotropic_pipe_PQ_task_boundaries_t& conditions)
{

    iso_nonbaro_pipe_layer_t layer(pipe.profile.get_point_count());
    for (double& density : layer.density_std.value) {
        density = conditions.density;
    }
    layer.std_volumetric_flow = conditions.volumetric_flow;
    std::vector<double>& p_profile = layer.pressure;
    int euler_direction = +1; // Задаем направление для Эйлера

    iso_nonbaro_impulse_equation_t pipeModel(pipe, layer, conditions.volumetric_flow, euler_direction);

    solve_euler<1>(pipeModel, euler_direction, conditions.pressure_in, &p_profile);
    double pressure_drop = layer.pressure.front() - layer.pressure.back();

    return pressure_drop;
}

/// @brief расчет расхода в PP задаче
/// @param pipe 
/// @param conditions 
/// @param initial_Q_for_Newton начальное значение расхода при решении методом Ньютона
/// @return расход в PP задаче
inline double Q_for_solve_PP(
    const pde_solvers::iso_nonbaro_pipe_properties_t& pipe,
    const pde_solvers::iso_nonbaro_pipe_PP_task_boundaries_t& conditions,
    double initial_Q_for_Newton = 0.2)
{
    iso_nonbaro_pipe_layer_t layer(pipe.profile.get_point_count());
    for (double& density : layer.density_std.value) {
        density = conditions.density;
    }

    rigorous_impulse_solver_PP<iso_nonbaro_impulse_equation_t>
        solver(pipe, layer, conditions.pressure_in, conditions.pressure_out);
    return solver.solve(initial_Q_for_Newton);
}

/// @brief Проверяет способность системы производить нулевой перепад давления при нулевом расходе
TEST(IsoNonbaroPipeQPPde, ProducesZeroPressureDrop_WhenFlowRateIsZero) {

    //Arrange
    auto pipe = create_test_pipe_for_PQ();
    auto conditions = pde_solvers::iso_nonbarotropic_pipe_PQ_task_boundaries_t::default_values();
    conditions.volumetric_flow = 0; // нулевой расход

    // Act 
    double pressure_drop = deltaP_for_solve_qP(pipe, conditions);

    //// Assert
    ASSERT_NEAR(pressure_drop, 0, 1e-6);


}

/// @brief Проверяет способность системы увеличивать потери давления с ростом расхода
TEST(IsoNonbaroPipeQPPde, IncreasesPressureLoss_WithIncreasingFlowRate) {
    //Arrange
    auto pipe = create_test_pipe_for_PQ();
    pde_solvers::iso_nonbarotropic_pipe_PQ_task_t task(pipe);

    std::vector<double> flows = { 0.1, 0.3, 0.5, 0.7 }; // м³/с


    auto initial_conditions = pde_solvers::iso_nonbarotropic_pipe_PQ_task_boundaries_t::default_values();
    initial_conditions.pressure_in = 5e6;
    initial_conditions.density = 850.0;

    //Act
    std::vector<double> pressure_drops;
    for (double flow : flows) {
        initial_conditions.volumetric_flow = flow;
        double pressure_drop = deltaP_for_solve_qP(pipe, initial_conditions);
        pressure_drops.push_back(pressure_drop);
    }

    //Assert
    // Потери давления должны увеличиваться с ростом расхода
    for (size_t i = 1; i < pressure_drops.size(); ++i) {
        EXPECT_GT(pressure_drops[i], pressure_drops[i - 1]);
    }

}

/// @brief Проверяет способность системы производить нулевой расход при нулевом перепаде давления
TEST(IsoNonbaroPipePPPde, ProducesZeroFlowRate_WhenPressureDropIsZero) {
    // Arrange
    auto pipe = create_test_pipe_for_PP();
    auto conditions = pde_solvers::iso_nonbaro_pipe_PP_task_boundaries_t::default_values();
    conditions.pressure_in = 5e6;
    conditions.pressure_out = 5e6;
    conditions.density = 850.0;

    // Act
    double Q = Q_for_solve_PP(pipe, conditions);

    // Assert
    EXPECT_NEAR(Q, 0, 1e-6);

}


/// @brief Проверяет способность системы уменьшать расход с увеличением плотности при фиксированном перепаде давления
TEST(IsoNonbaroPipePPPde, DecreasesFlowRate_WithIncreasingDensity_AtFixedPressureDrop) {
    // Arrange
    auto pipe = create_test_pipe_for_PP();
    auto base_conditions = pde_solvers::iso_nonbaro_pipe_PP_task_boundaries_t::default_values();
    base_conditions.pressure_in = 5e6;
    base_conditions.pressure_out = 4e6;

    std::vector<double> densities = { 700.0, 850.0, 1000.0 };
    std::vector<double> calculated_flows;

    // Act
    for (double density : densities) {
        base_conditions.density = density;
        double Q = Q_for_solve_PP(pipe, base_conditions);
        calculated_flows.push_back(Q);
    }

    // Assert
    // Расход должен уменьшаться с увеличением плотности
    for (size_t i = 1; i < calculated_flows.size(); ++i) {
        EXPECT_LT(calculated_flows[i], calculated_flows[i - 1]);
    }
}

/// @brief Проверяет монотонное увеличение потерь давления с ростом кинематической вязкости при фиксированном расходе
TEST(IsoNonbaroPipeQPPde, IncreasesPressureLoss_WithIncreasingViscosity) {
    // Arrange: подготавливаем трубу, граничные условия и диапазон кинематических вязкостей
    auto pipe = create_test_pipe_for_PQ();
    auto conditions = pde_solvers::iso_nonbarotropic_pipe_PQ_task_boundaries_t::default_values();
    conditions.volumetric_flow = 0.3;
    conditions.pressure_in = 5e6;
    conditions.density = 850.0;

    std::vector<double> viscosities = { 1e-7, 4e-7, 8e-7, 2e-6 };
    std::vector<double> pressure_drops;

    // Act: рассчитываем потери давления для каждого значения вязкости
    for (double nu : viscosities) {
        pipe.kinematic_viscosity = nu;
        double pressure_drop = deltaP_for_solve_qP(pipe, conditions);
        pressure_drops.push_back(pressure_drop);
    }

    // Assert: потери давления должны строго увеличиваться с ростом вязкости
    for (size_t i = 1; i < pressure_drops.size(); ++i) {
        EXPECT_GT(pressure_drops[i], pressure_drops[i - 1]);
    }
}

/// @brief Проверяет монотонное уменьшение расхода с ростом кинематической вязкости при фиксированном перепаде давления
TEST(IsoNonbaroPipePPPde, DecreasesFlowRate_WithIncreasingViscosity_AtFixedPressureDrop) {
    // Arrange: подготавливаем трубу, фиксированный перепад давления и диапазон кинематических вязкостей
    auto pipe = create_test_pipe_for_PP();
    auto conditions = pde_solvers::iso_nonbaro_pipe_PP_task_boundaries_t::default_values();
    conditions.pressure_in = 5e6;
    conditions.pressure_out = 4e6;
    conditions.density = 850.0;

    std::vector<double> viscosities = { 1e-7, 4e-7, 8e-7, 2e-6 };
    std::vector<double> calculated_flows;

    // Act: рассчитываем расход методом Ньютона для каждого значения вязкости
    for (double nu : viscosities) {
        pipe.kinematic_viscosity = nu;
        double Q = Q_for_solve_PP(pipe, conditions);
        calculated_flows.push_back(Q);
    }

    // Assert: расход должен строго убывать с ростом вязкости
    for (size_t i = 1; i < calculated_flows.size(); ++i) {
        EXPECT_LT(calculated_flows[i], calculated_flows[i - 1]);
    }
}

/// @brief Проверяет малую чувствительность перепада давления к вариациям вязкости (+-30%) в турбулентном режиме
TEST(IsoNonbaroPipeQPPde, HasLowSensitivityToViscosityVariation_WhenTurbulent) {
    // Arrange: номинальная рабочая вязкость конденсата и вариации на +-30%
    auto pipe = create_test_pipe_for_PQ();
    auto conditions = pde_solvers::iso_nonbarotropic_pipe_PQ_task_boundaries_t::default_values();
    conditions.volumetric_flow = 0.3;
    conditions.pressure_in = 5e6;
    conditions.density = 750.0;

    double nu_nominal = 8e-7;
    double nu_low = nu_nominal * 0.7;
    double nu_high = nu_nominal * 1.3;

    // Act: рассчитываем перепад давления для номинала и отклонений
    pipe.kinematic_viscosity = nu_nominal;
    double dp_nominal = deltaP_for_solve_qP(pipe, conditions);

    pipe.kinematic_viscosity = nu_low;
    double dp_low = deltaP_for_solve_qP(pipe, conditions);

    pipe.kinematic_viscosity = nu_high;
    double dp_high = deltaP_for_solve_qP(pipe, conditions);

    // Assert: относительное изменение перепада давления не превышает 5%, абсолютная разница менее 0.1 атм
    double rel_diff_low = std::abs(dp_low - dp_nominal) / dp_nominal;
    double rel_diff_high = std::abs(dp_high - dp_nominal) / dp_nominal;

    EXPECT_LT(rel_diff_low, 0.05);
    EXPECT_LT(rel_diff_high, 0.05);
    EXPECT_LT(std::abs(dp_high - dp_low), 1e4);
}

/// @brief Проверяет непрерывность lambda(Re) и строгую монотонность перепада давления по Альтшулю на 10000 точках Re
TEST(HydraulicResistanceAltshul, RemainsContinuousAndMonotonic_Across10000ReynoldsValues) {
    // Arrange: сетка из 10000 логарифмически распределённых значений Re от 1 до 1e7 и набор шероховатостей
    std::size_t points_count = 10000;
    double log_Re_min = 0.0;
    double log_Re_max = 7.0;
    std::vector<double> roughness_values{ 1e-5, 0.0001 / 0.7, 1e-3, 1e-2 };

    // Act: вычисляем максимальный относительный скачок lambda и число нарушений монотонности перепада давления.
    // По формуле Дарси-Вейсбаха dP = lambda * (L / D) * (rho * v^2 / 2).
    // С учётом v = Re * nu / D получаем dP = const * lambda * Re^2, где const = L * rho * nu^2 / (2 * D^3) > 0.
    // Поэтому величина dp_proxy = lambda * Re^2 прямо пропорциональна истинному перепаду давления,
    // и её строгая монотонность по Re эквивалентна строгой монотонности dP(Q).
    double max_rel_jump = 0.0;
    std::size_t monotonicity_violations = 0;

    for (double ke : roughness_values) {
        double prev_lam = hydraulic_resistance_altshul(1.0, ke);
        double prev_dp_proxy = prev_lam * 1.0 * 1.0;

        for (std::size_t i = 1; i < points_count; ++i) {
            double frac = static_cast<double>(i) / static_cast<double>(points_count - 1);
            double Re = std::pow(10.0, log_Re_min + (log_Re_max - log_Re_min) * frac);
            double lambda = hydraulic_resistance_altshul(Re, ke);
            double dp_proxy = lambda * Re * Re;

            double rel_jump = std::abs(lambda - prev_lam) / prev_lam;
            if (rel_jump > max_rel_jump) {
                max_rel_jump = rel_jump;
            }
            if (dp_proxy <= prev_dp_proxy) {
                ++monotonicity_violations;
            }

            prev_lam = lambda;
            prev_dp_proxy = dp_proxy;
        }
    }

    // Assert: скачков lambda и нарушений монотонности перепада давления нет
    EXPECT_EQ(monotonicity_violations, 0u);
    EXPECT_LT(max_rel_jump, 0.01);
}

/// @brief Проверяет непрерывность стыка lambda(Re) на границах переходной зоны Re = 2000 и Re = 4000
TEST(HydraulicResistanceAltshul, IsContinuousAtTransitionBoundaries) {
    // Arrange: набор относительных шероховатостей и малое отступление eps от границ переходной зоны
    std::vector<double> roughness_values{ 1e-5, 0.0001 / 0.7, 1e-3, 1e-2 };
    double eps = 1e-6;

    // Act: вычисляем максимальный разрыв между левым и правым пределами при Re = 2000 и Re = 4000
    double max_boundary_gap = 0.0;
    for (double ke : roughness_values) {
        double gap_2000 = std::abs(
            hydraulic_resistance_altshul(2000.0 + eps, ke) - hydraulic_resistance_altshul(2000.0 - eps, ke));
        double gap_4000 = std::abs(
            hydraulic_resistance_altshul(4000.0 + eps, ke) - hydraulic_resistance_altshul(4000.0 - eps, ke));
        max_boundary_gap = std::max(max_boundary_gap, std::max(gap_2000, gap_4000));
    }

    // Assert: разрывы на обеих границах переходной зоны отсутствуют
    EXPECT_LT(max_boundary_gap, 1e-8);
}

/// @brief Проверяет кусочную монотонность перепада давления по altshul_smooth (РД-75.180.00-КТН-258-10) на 10000 точках Re.
/// Фиксирует, что методика РД монотонна до Re = 4000, но в отличие от интерполяции Данлопа имеет разрывы
/// на стыке Re = 4000 (переход от Блазиуса к Альтшулю) и на стыке Re = 560/ke (переход от Альтшуля к Шифринсону).
TEST(HydraulicResistanceAltshulSmooth, RemainsPiecewiseMonotonic_Across10000ReynoldsValues) {
    // Arrange: сетка из 10000 логарифмически распределённых значений Re от 1 до 1e7 и набор шероховатостей
    std::size_t points_count = 10000;
    double log_Re_min = 0.0;
    double log_Re_max = 7.0;
    std::vector<double> roughness_values{ 1e-5, 0.0001 / 0.7, 1e-3, 1e-2 };

    // Act: вычисляем максимальный относительный скачок lambda и число нарушений монотонности dp_proxy = lambda * Re^2
    // (dp_proxy прямо пропорциональна истинному перепаду давления dP = (L * rho * nu^2 / (2 * D^3)) * lambda * Re^2)
    double max_rel_jump = 0.0;
    std::size_t monotonicity_violations = 0;
    std::size_t transition_monotonicity_violations = 0;

    for (double ke : roughness_values) {
        double prev_lam = hydraulic_resistance_altshul_smooth(1.0, ke);
        double prev_dp_proxy = prev_lam * 1.0 * 1.0;

        for (std::size_t i = 1; i < points_count; ++i) {
            double frac = static_cast<double>(i) / static_cast<double>(points_count - 1);
            double Re = std::pow(10.0, log_Re_min + (log_Re_max - log_Re_min) * frac);
            double lambda = hydraulic_resistance_altshul_smooth(Re, ke);
            double dp_proxy = lambda * Re * Re;

            double rel_jump = std::abs(lambda - prev_lam) / prev_lam;
            if (rel_jump > max_rel_jump) {
                max_rel_jump = rel_jump;
            }
            if (dp_proxy <= prev_dp_proxy) {
                ++monotonicity_violations;
                if (Re < 4000.0) {
                    ++transition_monotonicity_violations;
                }
            }

            prev_lam = lambda;
            prev_dp_proxy = dp_proxy;
        }
    }

    // Assert:
    // - на [1, 4000) перепад давления строго монотонен;
    // - на стыке Re = 560/ke (для 3 из 4 шероховатостей, где 560/ke < 1e7) скачок вниз (~2.9%) нарушает монотонность;
    // - на стыке Re = 4000 при ke = 1e-2 возникает скачок lambda порядка ~14.4%.
    EXPECT_EQ(transition_monotonicity_violations, 0u);
    EXPECT_EQ(monotonicity_violations, 3u);
    EXPECT_GT(max_rel_jump, 0.1);
}

/// @brief Проверяет монотонность перепада давления и скачок на Re = 4000 по формуле Исаева на 10000 точках Re.
/// В отличие от altshul_smooth у Исаева нет отсечки на Шифринсона (560/ke), поэтому dp_proxy строго монотонна,
/// однако на стыке Re = 4000 (переход от Блазиуса к Исаеву) сохраняется скачок вверх по lambda.
TEST(HydraulicResistanceIsaev, RemainsMonotonicWithJumpAt4000_Across10000ReynoldsValues) {
    // Arrange: сетка из 10000 логарифмически распределённых значений Re от 1 до 1e7 и набор шероховатостей
    std::size_t points_count = 10000;
    double log_Re_min = 0.0;
    double log_Re_max = 7.0;
    std::vector<double> roughness_values{ 1e-5, 0.0001 / 0.7, 1e-3, 1e-2 };

    // Act: вычисляем максимальный относительный скачок lambda и число нарушений монотонности dp_proxy = lambda * Re^2
    // (dp_proxy прямо пропорциональна истинному перепаду давления dP = (L * rho * nu^2 / (2 * D^3)) * lambda * Re^2)
    double max_rel_jump = 0.0;
    std::size_t monotonicity_violations = 0;

    for (double ke : roughness_values) {
        double prev_lam = hydraulic_resistance_isaev(1.0, ke);
        double prev_dp_proxy = prev_lam * 1.0 * 1.0;

        for (std::size_t i = 1; i < points_count; ++i) {
            double frac = static_cast<double>(i) / static_cast<double>(points_count - 1);
            double Re = std::pow(10.0, log_Re_min + (log_Re_max - log_Re_min) * frac);
            double lambda = hydraulic_resistance_isaev(Re, ke);
            double dp_proxy = lambda * Re * Re;

            double rel_jump = std::abs(lambda - prev_lam) / prev_lam;
            if (rel_jump > max_rel_jump) {
                max_rel_jump = rel_jump;
            }
            if (dp_proxy <= prev_dp_proxy) {
                ++monotonicity_violations;
            }

            prev_lam = lambda;
            prev_dp_proxy = dp_proxy;
        }
    }

    // Assert: перепад давления строго монотонен на всём диапазоне, на стыке Re = 4000 при ke = 1e-2 есть скачок lambda вверх
    EXPECT_EQ(monotonicity_violations, 0u);
    EXPECT_GT(max_rel_jump, 0.1);
}

