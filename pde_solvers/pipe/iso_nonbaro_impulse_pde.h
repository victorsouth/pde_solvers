#pragma once

namespace pde_solvers {
;

/// @brief Специфические параметры адаптации для изотермической небаротропной модели
struct adaptation_hydraulic_effectiveness {
    /// @brief Гидравлическая эффективность E
    double hydraulic_effectiveness{ 1.0 };
public:
    /// @brief Конструктор по умолчанию
    adaptation_hydraulic_effectiveness() = default;
    /// @brief Конструктор из JSON-DTO адаптации трубы
    explicit adaptation_hydraulic_effectiveness(const pipe_json_adaptation_data& json) {
        if (std::isfinite(json.friction_multiplicator)
            || std::isfinite(json.diameter_multiplicator)
            || std::isfinite(json.heat_capacity_multiplicator)) 
        {
            // Заданы неподдерживаемые параметры адаптации
            throw std::runtime_error(
                "pipe adaptation field is not supported for iso_nonbaro pipe");
        }
        
        // Если не задан параметр адаптации, то используем значение по умолчанию
        if (!std::isfinite(json.hydraulic_effectiveness)) {
            hydraulic_effectiveness = 1.0;
            return;
        }
        
        // Если параметр задан, то должен удовлетворять ограничениям
        if (json.hydraulic_effectiveness <= 1e-12) {
            throw std::runtime_error(
                "hydraulic_effectiveness must be finite and positive for iso_nonbaro pipe");
        }

        hydraulic_effectiveness = json.hydraulic_effectiveness;
    }
public:
    /// @brief Записывает поправку на трение в модель стенки трубы
    void apply(pipe_wall_model_t& wall) const {
        wall.resistance_function_adaptation =
            1.0 / (hydraulic_effectiveness * hydraulic_effectiveness);
    }
};

/// @brief Профиль эндогенных параметров для небаротропной трубы (переменная только плотность по длине)
struct iso_nonbaro_pipe_endogenious_layer_t {
    /// @brief Профиль плотности с достоверностью
    confident_layer_t density_std;
    /// @brief Профиль вспомогательных расчетов для метода конечных объемов (и для вязкости, и для плотности)
    quickest_ultimate_fv_solver_traits<1>::specific_layer specific;
    /// @brief Инициализация профилей
    /// @param point_count Количество точек
    iso_nonbaro_pipe_endogenious_layer_t(size_t point_count)
        : density_std(point_count, 850.0)
        , specific(point_count)
    {
    }

    /// @brief Подготовка обертки над слоем плотности для расчета методом конечных объемов 
    static quickest_ultimate_fv_wrapper<1> get_density_wrapper(iso_nonbaro_pipe_endogenious_layer_t& layer)
    {
        return quickest_ultimate_fv_wrapper<1>(layer.density_std.value, layer.specific);
    }

    /// @brief Подготовка обертки над слоем достоверности плотности для расчета методом конечных объемов 
    static quickest_ultimate_fv_wrapper<1> get_density_confidence_wrapper(iso_nonbaro_pipe_endogenious_layer_t& layer)
    {
        return quickest_ultimate_fv_wrapper<1>(layer.density_std.confidence, layer.specific);
    }
};

/// @brief Свойства конденсатопровода
/// Расширяет базовые свойства трубы добавлением кинематической вязкости
struct iso_nonbaro_pipe_properties_t : public pipe_properties<adaptation_hydraulic_effectiveness> {
    /// @brief Тип параметров адаптации, применяемых к трубе в ходе расчёта
    using adaptation_parameters_type = adaptation_hydraulic_effectiveness;
    /// @brief Кинематическая вязкость, м²/с
    double kinematic_viscosity{8e-7};
    /// @brief Тривиальный транспортный расчёт (вход = выход по всему профилю)
    bool trivial_transport_calculation{ false };
    /// @brief Конструктор по умолчанию
    iso_nonbaro_pipe_properties_t() = default;
    /// @brief Конструктор из JSON данных
    explicit iso_nonbaro_pipe_properties_t(const pde_solvers::pipe_json_data& json_data)
    {
        *this = iso_nonbaro_pipe_properties_t::default_values();
        profile = create_linear_pipe_profile_from_json(json_data);
        wall.diameter = json_data.diameter;
        if (std::isfinite(json_data.equivalent_roughness)) {
            wall.equivalent_roughness = json_data.equivalent_roughness;
        }
        trivial_transport_calculation = json_data.trivial_transport_calculation;
    }
    /// @brief Конструктор из JSON данных и адаптации
    iso_nonbaro_pipe_properties_t(
        const pde_solvers::pipe_json_data& json_data,
        const pipe_json_adaptation_data& json_adaptation)
        : iso_nonbaro_pipe_properties_t(json_data)
    {
        adaptation = adaptation_hydraulic_effectiveness(json_adaptation);
        adaptation.apply(wall);
    }
    /// @brief Объект со значениями по умолчанию
    static iso_nonbaro_pipe_properties_t default_values() {
        iso_nonbaro_pipe_properties_t result;
        double length = 5000;
        double dx = 200;
        result.profile.coordinates =
            pde_solvers::pipe_profile_uniform::generate_uniform_grid(0.0, length, dx);
        result.wall.diameter = 1;
        return result;
    }
};

/// @brief Базовый слой для гидравлического расчета
/// @tparam BaseEndogenousLayer Слой эндогенных параметров, характерных для решаемой задачи
template <typename BaseEndogenousLayer>
struct hydraulic_pipe_layer : BaseEndogenousLayer {
    /// @brief Номинальный объемный расход
    double std_volumetric_flow{ std::numeric_limits<double>::quiet_NaN() };
    /// @brief Профиль давления
    std::vector<double> pressure;

    /// @brief Инициализация профилей
    /// @param point_count Количество точек
    hydraulic_pipe_layer(size_t point_count)
        : BaseEndogenousLayer(point_count)
        , pressure(point_count)
    {
    }
};

/// @brief Расчетный слой для квазистационарного расчета при переменной плотности
using iso_nonbaro_pipe_layer_t = hydraulic_pipe_layer<iso_nonbaro_pipe_endogenious_layer_t>;

/// @brief Уравнение сохранения импульса для конденсатопровода с учетом движения партий
/// Используется для задач PQ (задан расход, найти профиль давления) и PP (заданы давления, найти расход методом Ньютона)
/// Учитывает гидравлические потери на трение и влияние гравитации
class iso_nonbaro_impulse_equation_t : public ode_t<1> {
public:
    using pipe_properties_type = iso_nonbaro_pipe_properties_t;
    using layer_type = iso_nonbaro_pipe_layer_t;
protected:
    /// @brief Профиль эндогенных параметров (плотность и др.) вдоль трубы
    const iso_nonbaro_pipe_endogenious_layer_t& endogenious_layer;
    /// @brief Свойства конденсатопровода
    const iso_nonbaro_pipe_properties_t& pipe;
    /// @brief Объемный расход, м³/с (изменяется при итерациях Ньютона в задаче PP)
    double flow;
    /// @brief Направление расчета по Эйлеру (+1 - от входа к выходу, -1 - от выхода ко входу)
    const int solver_direction;
public:
    /// @brief Устанавливает объемный расход (для задачи PP при итерациях Ньютона)
    void set_flow(double new_flow) { flow = new_flow; }
    /// @brief Возвращает направление расчета по Эйлеру
    int get_solver_direction() const { return solver_direction; }

    /// @brief Констуктор уравнения трубы
    /// @param pipe Ссылка на сущность трубы
    /// @param endogenious_layer Профиль эндогенных параметров (плотность и др.)
    /// @param flow Объемный расход
    /// @param solver_direction Направление расчета по Эйлеру, должно обязательно совпадать с параметром солвера Эйлера
    iso_nonbaro_impulse_equation_t(const iso_nonbaro_pipe_properties_t& pipe,
        const iso_nonbaro_pipe_endogenious_layer_t& endogenious_layer,
        double flow,
        int solver_direction)
        : pipe(pipe)
        , endogenious_layer(endogenious_layer)
        , flow(flow)
        , solver_direction(solver_direction)
    {
    }

    /// @brief Возвращает известную уравнению сетку
    virtual const std::vector<double>& get_grid() const override {
        return pipe.profile.coordinates;
    }

    /// @brief Возвращает значение правой части ДУ
    /// @param grid_index Обсчитываемый индекс расчетной сетки
    /// @param point_vector Начальные условия
    /// @return Значение правой части ДУ в точке point_vector
    virtual double ode_right_party(
        size_t grid_index, const double& point_vector) const override
    {

        /// Обработка индекса в случае расчетов на границах трубы
        /// Чтобы не выйти за массив высот, будем считать dz/dx в соседней точке
        size_t rheo_index = grid_index;

        const std::vector<double>& density_values = endogenious_layer.density_std.value;
        if (pipe.profile.get_point_count() == density_values.size())
        {
            // Случай расчета партий в точках (например для метода характеристик)
            if (solver_direction == +1)
                rheo_index += 1;
            else
                rheo_index -= 1;
        }
        else
        {
            // Случай расчета партий в ячейках (например для quickest ultimate) 
            rheo_index = solver_direction == +1
                ? grid_index
                : grid_index - 1;
        }
        double rho = density_values[rheo_index];
        double S_0 = pipe.wall.getArea();
        double v = flow / (S_0);
        double Re = v * pipe.wall.diameter / pipe.kinematic_viscosity;
        double lambda = pipe.resistance_function(Re);
        double tau_w = lambda / 8 * rho * v * std::abs(v);
        double height_derivative = pipe.profile.get_height_derivative(grid_index, solver_direction);
        double result = -4 * tau_w / pipe.wall.diameter - rho * M_G * height_derivative;
        return result;
    }
};

enum class improver_efficiency_formula_t
{
    polynomial = 1,
    /// @brief Белоусов 1986 формула (7.9) 
    virk = 2,
    /// @brief Егоров 2013 формула (2) Белоусов 1986 формула (7.13) 
    virk_modified = 3,
    /// @brief Кулик 2025 опытная формула
    potential = 4
};

/// @brief Параметры противотурбулентной присадки
struct improver_properties_t
{
    /// @brief коэффициенты модели присадки, меняют смысл в зависимости от efficiency_formula
    std::vector<double> coeffs;
    /// @brief формула расчета эффективности присадки
    improver_efficiency_formula_t efficiency_formula;

    /// @brief Значения по умолчанию для параметров присадки
    static improver_properties_t default_values()
    {
        improver_properties_t result;
        result.efficiency_formula = improver_efficiency_formula_t::polynomial;
        result.coeffs = { 0.0 };
        return result;
    }
    
    /// @brief расчет эффективности присадки с учетом заданного типа efficiency_formula
    double drag_reduction_effectiveness(double concentration) const
    {
        switch (efficiency_formula)
        {
        case improver_efficiency_formula_t::polynomial:
        {
            if (coeffs.empty())
            {
                throw std::runtime_error("dimension of coeffs[] must be not empty");
            }
            double dr = 0;
            for (std::size_t i = 0; i < coeffs.size(); i++)
            {
                dr += coeffs[i] * std::pow(concentration, i);
            }

            return dr;
        }
        // Белоусов 1986 формула (7.9) 
        case improver_efficiency_formula_t::virk:
        {
            if (coeffs.size() != 2)
            {
                throw std::runtime_error("dimension of coeffs[] must be 2");
            }
            double dr_max = coeffs[0];
            double alpha = coeffs[1];

            double dr = dr_max * (alpha * concentration) / (1 + alpha * concentration);

            return dr;
        }
        //Егоров 2013 формула (2) Белоусов 1986 формула (7.13)     
        case improver_efficiency_formula_t::virk_modified:
        {
            if (coeffs.size() != 2)
            {
                throw std::runtime_error("dimension of coeffs[] must be 2");
            }
            double A = coeffs[0];
            double B = coeffs[1];

            double dr = concentration / (A + B * concentration);

            return dr;
        }
        //Кулик 2025 опытная формула
        case improver_efficiency_formula_t::potential:
        {
            if (coeffs.size() != 2)
            {
                throw std::runtime_error("dimension of coeffs[] must be 2");
            }
            double a = coeffs[0];
            double b = coeffs[1];

            double dr = a * std::pow(concentration, b);

            return dr;
        }
        default:
            throw std::runtime_error("Not implemented");
        }
    }
};

/// @brief Свойства конденсатопровода
/// Расширяет базовые свойства трубы добавлением кинематической вязкости и свойствами присадки
struct iso_nonbaro_improver_pipe_properties_t : public pipe_properties<adaptation_hydraulic_effectiveness> {
    /// @brief Тип параметров адаптации, применяемых к трубе в ходе расчёта
    using adaptation_parameters_type = adaptation_hydraulic_effectiveness;
    /// @brief Кинематическая вязкость, м²/с
    double kinematic_viscosity{std::numeric_limits<double>::quiet_NaN()};
    /// @brief Параметры присадки
    improver_properties_t improver;
    /// @brief Тривиальный транспортный расчёт (вход = выход по всему профилю)
    bool trivial_transport_calculation{ false };

    /// @brief Конструктор по умолчанию
    iso_nonbaro_improver_pipe_properties_t() = default;

    /// @brief Объект со значениями по умолчанию
    static iso_nonbaro_improver_pipe_properties_t default_values() {
        iso_nonbaro_improver_pipe_properties_t result;
        double length = 5000;
        double dx = 200;
        result.profile.coordinates =
            pde_solvers::pipe_profile_uniform::generate_uniform_grid(0.0, length, dx);
        result.wall.diameter = 1;
        result.kinematic_viscosity = 8e-7;
        result.improver.efficiency_formula = improver_efficiency_formula_t::polynomial;
        result.improver.coeffs = { 0.0 };
        return result;
    }

    /// @brief Конструктор из JSON данных
    /// @param json_data Данные о трубе в формате JSON
    explicit iso_nonbaro_improver_pipe_properties_t(const pde_solvers::pipe_json_data& json_data)
    {
        *this = iso_nonbaro_improver_pipe_properties_t::default_values();
        profile = create_linear_pipe_profile_from_json(json_data);
        wall.diameter = json_data.diameter;
        if (std::isfinite(json_data.equivalent_roughness)) {
            wall.equivalent_roughness = json_data.equivalent_roughness;
        }
        trivial_transport_calculation = json_data.trivial_transport_calculation;
    }
    /// @brief Конструктор из JSON данных и адаптации
    iso_nonbaro_improver_pipe_properties_t(
        const pde_solvers::pipe_json_data& json_data,
        const pipe_json_adaptation_data& json_adaptation)
        : iso_nonbaro_improver_pipe_properties_t(json_data)
    {
        adaptation = adaptation_hydraulic_effectiveness(json_adaptation);
        adaptation.apply(wall);
    }
};

/// @brief Профиль эндогенных параметров для конденсатопровода с присадкой (плотность, концентрация присадки)
struct iso_nonbaro_improver_pipe_endogenious_layer_t {
    /// @brief Профиль плотности с достоверностью
    confident_layer_t density_std;
    /// @brief Профиль концентрации присадки с достоверностью
    confident_layer_t improver_concentration;
    /// @brief Профиль вспомогательных расчетов для метода конечных объемов (и для вязкости, и для плотности)
    quickest_ultimate_fv_solver_traits<1>::specific_layer specific;
    /// @brief Инициализация профилей
    /// @param point_count Количество точек
    iso_nonbaro_improver_pipe_endogenious_layer_t(size_t point_count)
        : density_std(point_count, 850.0)
        , improver_concentration(point_count, 0.0)
        , specific(point_count)
    {
    }

    /// @brief Подготовка обертки над слоем плотности для расчета методом конечных объемов 
    static quickest_ultimate_fv_wrapper<1> get_density_wrapper(iso_nonbaro_improver_pipe_endogenious_layer_t& layer)
    {
        return quickest_ultimate_fv_wrapper<1>(layer.density_std.value, layer.specific);
    }

    /// @brief Подготовка обертки над слоем концентрации присадки для расчета методом конечных объемов 
    static quickest_ultimate_fv_wrapper<1> get_improver_concentration_wrapper(iso_nonbaro_improver_pipe_endogenious_layer_t& layer)
    {
        return quickest_ultimate_fv_wrapper<1>(layer.improver_concentration.value, layer.specific);
    }

    /// @brief Подготовка обертки над слоем достоверности плотности для расчета методом конечных объемов 
    static quickest_ultimate_fv_wrapper<1> get_density_confidence_wrapper(iso_nonbaro_improver_pipe_endogenious_layer_t& layer)
    {
        return quickest_ultimate_fv_wrapper<1>(layer.density_std.confidence, layer.specific);
    }

    /// @brief Подготовка обертки над слоем достоверности концентрации присадки для расчета методом конечных объемов 
    static quickest_ultimate_fv_wrapper<1> get_improver_concentration_confidence_wrapper(iso_nonbaro_improver_pipe_endogenious_layer_t& layer)
    {
        return quickest_ultimate_fv_wrapper<1>(layer.improver_concentration.confidence, layer.specific);
    }
};

/// @brief Расчетный слой для конденсатопровода с присадкой
using iso_nonbaro_improver_pipe_layer_t = hydraulic_pipe_layer<iso_nonbaro_improver_pipe_endogenious_layer_t>;

/// @brief Уравнение сохранения импульса для конденсатопровода с учетом движения партий
/// Используется для задач PQ (задан расход, найти профиль давления) и PP (заданы давления, найти расход методом Ньютона)
/// Учитывает гидравлические потери на трение и влияние гравитации
class iso_nonbaro_improver_impulse_equation_t : public ode_t<1>
{
public:
    using pipe_properties_type = iso_nonbaro_improver_pipe_properties_t;
    using layer_type = iso_nonbaro_improver_pipe_layer_t;
protected:
    /// @brief Профиль эндогенных параметров (плотность, концентрация присадки) вдоль трубы
    const iso_nonbaro_improver_pipe_endogenious_layer_t& endogenious_layer;
    /// @brief Свойства конденсатопровода
    const iso_nonbaro_improver_pipe_properties_t& pipe;
    /// @brief Объемный расход, м³/с (изменяется при итерациях Ньютона в задаче PP)
    double flow;
    /// @brief Направление расчета по Эйлеру (+1 - от входа к выходу, -1 - от выхода ко входу)
    const int solver_direction;
public:
    /// @brief Устанавливает объемный расход (для задачи PP при итерациях Ньютона)
    void set_flow(double new_flow) { flow = new_flow; }
    /// @brief Возвращает направление расчета по Эйлеру
    int get_solver_direction() const { return solver_direction; }

    /// @brief Констуктор уравнения трубы
    /// @param pipe Ссылка на сущность трубы
    /// @param endogenious_layer Профиль эндогенных параметров (плотность, концентрация присадки)
    /// @param flow Объемный расход
    /// @param solver_direction Направление расчета по Эйлеру, должно обязательно совпадать с параметром солвера Эйлера
    iso_nonbaro_improver_impulse_equation_t(const iso_nonbaro_improver_pipe_properties_t & pipe,
        const iso_nonbaro_improver_pipe_endogenious_layer_t& endogenious_layer,
        double flow,
        int solver_direction)
        : pipe(pipe)
        , endogenious_layer(endogenious_layer)
        , flow(flow)
        , solver_direction(solver_direction)
    {
    }

    /// @brief Возвращает известную уравнению сетку
    virtual const std::vector<double>& get_grid() const override {
        return pipe.profile.coordinates;
    }

    /// @brief Возвращает значение правой части ДУ
    /// @param grid_index Обсчитываемый индекс расчетной сетки
    /// @param point_vector Начальные условия
    /// @return Значение правой части ДУ в точке point_vector
    virtual double ode_right_party(
        size_t grid_index, const double& point_vector) const override
    {

        /// Обработка индекса в случае расчетов на границах трубы
        /// Чтобы не выйти за массив высот, будем считать dz/dx в соседней точке
        size_t rheo_index = grid_index;

        const std::vector<double>& density_values = endogenious_layer.density_std.value;
        if (pipe.profile.get_point_count() == density_values.size())
        {
            // Случай расчета партий в точках (например для метода характеристик)
            if (solver_direction == +1)
                rheo_index += 1;
            else
                rheo_index -= 1;
        }
        else
        {
            // Случай расчета партий в ячейках (например для quickest ultimate) 
            rheo_index = solver_direction == +1
                ? grid_index
                : grid_index - 1;
        }
        double rho = density_values[rheo_index];
        double S_0 = pipe.wall.getArea();
        double v = flow / (S_0);
        double Re = v * pipe.wall.diameter / pipe.kinematic_viscosity;
        double improver_concentration = endogenious_layer.improver_concentration.value[rheo_index];
        double DR = pipe.improver.drag_reduction_effectiveness(improver_concentration);
        double lambda = pipe.resistance_function(Re) * (1 - DR);
        double tau_w = lambda / 8 * rho * v * std::abs(v);
        double height_derivative = pipe.profile.get_height_derivative(grid_index, solver_direction);
        double result = -4 * tau_w / pipe.wall.diameter - rho * M_G * height_derivative;
        return result;
    }
};

}

