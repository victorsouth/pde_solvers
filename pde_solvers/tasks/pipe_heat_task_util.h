#pragma once

namespace pde_solvers {
;

/// @brief Параметры трубы, поддерживаемые в json-формате (в graph solvers)
/// Есть идея скалярные параметры читать через рефлесию
struct pipe_json_data {
    /// @brief диаметр
    double diameter;
    /// @brief Координата начала трубы
    double x_start;
    /// @brief Координата конца трубы
    double x_end;
    /// @brief Высотная отметка начала трубы
    double z_start;
    /// @brief Высотная отметка конца трубы
    double z_end;
    /// @brief Тривиальный транспортный расчёт (вход = выход по всему профилю)
    bool trivial_transport_calculation;
    /// @brief Эквивалентная шероховатость, м (NaN = использовать значение по умолчанию)
    double equivalent_roughness{ std::numeric_limits<double>::quiet_NaN() };
    /// @brief Параметры
    static pipe_json_data default_values() {
        pipe_json_data result;
        result.diameter = 1;
        result.x_start = 0.0;
        result.x_end = 1000.0;
        result.z_start = 0.0;
        result.z_end = 0.0;
        result.trivial_transport_calculation = false;
        result.equivalent_roughness = std::numeric_limits<double>::quiet_NaN();
        return result;
    }
};

/// @brief Параметры адаптации трубы из JSON (аналог pipe_json_data)
struct pipe_json_adaptation_data {
    /// @brief Множитель к λ после формулы трения
    double friction_multiplicator{ std::numeric_limits<double>::quiet_NaN() };
    /// @brief Гидравлическая эффективность E
    double hydraulic_effectiveness{ std::numeric_limits<double>::quiet_NaN() };
    /// @brief Множитель эффективного диаметра
    double diameter_multiplicator{ std::numeric_limits<double>::quiet_NaN() };
    /// @brief Множитель теплоёмкости
    double heat_capacity_multiplicator{ std::numeric_limits<double>::quiet_NaN() };
    /// @brief Значения по умолчанию (все поля не заданы)
    static pipe_json_adaptation_data default_values() {
        pipe_json_adaptation_data result;
        return result;
    }
};

/// @brief Строит двухточечный линейный профиль трубы по JSON-параметрам
inline pipe_profile_t create_linear_pipe_profile_from_json(const pipe_json_data& json_data)
{
    pipe_profile_t result = pipe_profile_t::create(
        1, json_data.x_start, json_data.x_end,
        json_data.z_start, json_data.z_end, default_pipe_profile_capacity);
    return result;
}

inline adaptation_parameters::adaptation_parameters(const pipe_json_adaptation_data& json)
{
    friction = adaptation_multiplicator_or_default(json.friction_multiplicator);
    diameter = adaptation_multiplicator_or_default(json.diameter_multiplicator);
    heat_capacity = adaptation_multiplicator_or_default(json.heat_capacity_multiplicator);
}

/// @brief Нефть по умолчанию для тепловых задач
inline oil_parameters_t get_noniso_default_oil()
{
    std::array<viscosity_data_point, 2> viscosity_data{
    viscosity_data_point{60 + KELVIN_OFFSET, 0.0000006},
    viscosity_data_point{10 + KELVIN_OFFSET, 0.00006}
    };

    oil_parameters_t oil;
    oil.viscosity = oil_viscosity_parameters_t(viscosity_data);

    oil.density.nominal_density = 940;
    oil.heat.HeatCapacity = 2000;
    oil.heat.internalHeatTransferCoefficient = 257;

    oil.heat.pour_point_temperature = KELVIN_OFFSET + 12;
    return oil;
}

/// @brief Нефть, используемая в рисерче
inline oil_parameters_t get_noniso_research_oil()
{
    oil_parameters_t oil;
    oil.heat.HeatCapacity = 2000;
    oil.heat.internalHeatTransferCoefficient = 257;
    oil.heat.pour_point_temperature = KELVIN_OFFSET + 12;
    oil.density.nominal_density = 860;

    // Посчитано по Филонову для температур 0, 20, 50
    std::array<double, 3> visc{ 35.2166964842424e-6, 15.1959389818927e-6, 4.30720885400170e-6 };
    oil.viscosity = oil_viscosity_parameters_t(visc);

    return oil;
}


/// @brief Трубопровод по умолчанию для тепловых задач
inline pipe_noniso_properties_t  get_noniso_default_pipe(double length = 12000, double dx = 1000)
{
    pipe_noniso_properties_t  pipe;

    //pipe.profile = PipeProfile::create(120, 0, 120000, 150, 30, 10e6);
    pipe.profile = pipe_profile_t::create(static_cast<size_t>(0.5 + length / dx), 0, length, 150, 30, 10e6);
    pipe.wall.equivalent_roughness = 0.0001;

    // это диаметр внутренний
    pipe.wall.diameter = 0.7;
    // это толщина одной стенки, к внешнему надо прибавлять удвоенную толщину
    pipe.wall.wallThickness = 0.01;

    // здесь бы структурировать
    // Теплопроводность материалов трубопровода, Вт*м-1*К-1
    // сталь, первый слой изоляции, второй слой изоляции, защитный слой
    pipe.heat.thermalConductivity = { 40, 0.2, 0.035, 0.3 };

    // Толщина стенки, слоев изоляции и защитного слоя, м
    // первый слой изоляции, второй слой изоляции, защитный слой
    pipe.heat.layerThickness = { 0.020, 0.003, 0.050, 0.005 };

    return pipe;
}



/// @brief Зонированный трубопровод для тепловых задач с равной длиной участков с разным грунтом
inline zoned_pipe_properties get_zoned_pipe(
    const simple_pipe_properties& spipe,
    const std::vector<thermophysical_properties_t>& soil_layers,
    HeatModelVer model_version = HeatModelVer::V2)
{
    zoned_pipe_properties pipe;
    pipe.model_version = model_version;

    //pipe.profile = PipeProfile::create(120, 0, 120000, 150, 30, 10e6);
    pipe.profile = pipe_profile_t::create(
        static_cast<size_t>(0.5 + spipe.length / spipe.dx),
        0, spipe.length,
        0, spipe.elevation, 10e6);
    pipe.wall.equivalent_roughness = 0.0001;

    // это диаметр внутренний
    pipe.wall.diameter = spipe.diameter;
    // это толщина одной стенки, к внешнему надо прибавлять удвоенную толщину
    pipe.wall.wallThickness = 0.01;

    size_t index = 0;
    size_t n = pipe.profile.get_point_count();

    double sensor_step = 20e3; // датчики каждые 20 км
    int sensor_count = std::max(2, static_cast<int>(spipe.length / sensor_step + 0.5) + 1);
    sensor_count -= 2; // датчики на границах будут в любом случае
    std::vector<double> sensor_coordinates(sensor_count);
    for (size_t sensor_idx = 0; sensor_idx < sensor_coordinates.size(); ++sensor_idx) {
        sensor_coordinates[sensor_idx] = sensor_step * (sensor_idx + 1);
    }
    pipe.init_pressure_sensors(sensor_coordinates);

    for (const auto& soil : soil_layers) {
        primary_heat_zone_parameters_t zone;
        zone.coordinate_begin = index;
        index += n / soil_layers.size();

        // Толщина стенки, слоев изоляции и защитного слоя, м
        // первый слой изоляции, второй слой изоляции, защитный слой
        zone.isolation_thickness = { 0.020, 0.003, 0.050, 0.005 };
        // Теплопроводность материалов трубопровода, Вт*м-1*К-1
        // сталь, первый слой изоляции, второй слой изоляции, защитный слой
        zone.isolation_conductivity = { 40, 0.2, 0.035, 0.3 };

        zone.soil = soil;

        pipe.heat_zones.emplace_back(zone);
    }

    //pipe.eqheat_zones = pipe.get_equivalent_zones();

    pipe.init_zone_coeffs();


    return pipe;
}

/// @brief Зонированный трубопровод для тепловых задач с равной длиной участков с разным грунтом
inline zoned_pipe_properties get_zoned_pipe(
    const std::vector<thermophysical_properties_t>& soil_layers,
    HeatModelVer model_version = HeatModelVer::V2,
    double length = 12000, double dx = 1000, double diameter = 0.7)
{
    simple_pipe_properties spipe;
    spipe.elevation = 0;
    spipe.diameter = diameter;
    spipe.length = length;
    spipe.dx = dx;

    return get_zoned_pipe(spipe, soil_layers, model_version);
}

}