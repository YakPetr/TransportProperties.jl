# ==============================================================================
# Сборка моделей из данных БД.
# Каждая функция `load_*` читает параметры вещества, переводит их в нужные единицы
# и возвращает готовую модель. Если данных нет, бросается `MissingDataError`.
# ==============================================================================

const VISCOSITY_COLUMNS = ["η(-50)", "η(-25)", "η(0)", "η(20)", "η(50)", "η(100)", "η(150)", "η(200)"]    # мПа·с
const VISCOSITY_CELSIUS = [-50.0, -25.0, 0.0, 20.0, 50.0, 100.0, 150.0, 200.0]    # температуры столбцов, °C

# ------------------------------------------------------------------------------
# Вязкость жидкостей
# ------------------------------------------------------------------------------

"Табличная вязкость вещества: температуры [К] и вязкости [Па·с] только для заполненных ячеек."
function read_viscosity_table(substance)
    values = read_values(VDI_TABLE, VISCOSITY_COLUMNS, substance)

    T = Float64[]
    η = Float64[]
    for (celsius, value) in zip(VISCOSITY_CELSIUS, values)
        if value isa Real && value > 0
            push!(T, celsius + CELSIUS_TO_KELVIN)
            push!(η, value * 1e-3)    # мПа·с → Па·с
        end
    end
    return T, η
end

"Модель Андраде, подобранная по табличной вязкости (нужно не менее 3 точек)."
function load_andrade(substance)
    T, η = read_viscosity_table(substance)
    if length(T) < 3
        throw(MissingDataError("Для вещества «$substance» недостаточно табличных данных для модели Андраде (нужно ≥ 3 точек)."))
    end
    return fit_andrade(T, η)
end

"Модель DIPPR, подобранная по табличной вязкости (нужно не менее 5 точек)."
function load_dippr(substance)
    T, η = read_viscosity_table(substance)
    if length(T) < 5
        throw(MissingDataError("Для вещества «$substance» недостаточно табличных данных для модели DIPPR (нужно ≥ 5 точек)."))
    end
    return fit_dippr(T, η)
end

"Коэффициенты PPDS для вязкости жидкости (вязкость задаётся сразу в Па·с)."
function load_ppds_liquid_viscosity(substance)
    columns = ["Aη(Liq)", "Bη(Liq)", "Cη(Liq)", "Dη(Liq)", "Eη(Liq)"]
    A, B, C, D, E = read_numbers(VDI_TABLE, columns, substance)
    return PPDSLiquidViscosity(A, B, C, D, E)
end

"Модель Аррениуса: для каждого компонента выбирается лучшая модель вязкости жидкости."
function load_arrhenius(substances)
    models = LiquidViscosity[load_best_liquid_viscosity(s) for s in substances]
    return Arrhenius(models)
end

# ------------------------------------------------------------------------------
# Вязкость газов
# ------------------------------------------------------------------------------

"Параметры Леннарда-Джонса для модели Чепмена — Энскога (σ₀, ε, μ, M)."
function read_molecular_parameters(substance)
    σ, ε, M = read_numbers(BASIC_PROPERTIES, ["σ₀", "ε", "M"], substance)
    μ = read_dipole(substance)
    return σ, ε, μ, M
end

function load_chapman_enskog_viscosity(substance)
    σ, ε, μ, M = read_molecular_parameters(substance)
    return ChapmanEnskogViscosity(σ, ε, μ, M)
end

"Коэффициенты PPDS для вязкости газа (в БД хранятся с масштабными множителями)."
function load_ppds_gas_viscosity(substance)
    columns = ["Aη(Vap)", "Bη(Vap)", "Cη(Vap)", "Dη(Vap)", "Eη(Vap)"]
    A, B, C, D, E = read_numbers(VDI_TABLE, columns, substance)
    return PPDSGasViscosity(A * 1e-5, B * 1e-7, C * 1e-10, D * 1e-12, E * 1e-15)
end

function load_lucas(substance)
    Tc, Pc, M, ρc = read_numbers(BASIC_PROPERTIES, ["Tc", "Pc", "M", "ρc"], substance)
    μ = read_dipole(substance)
    return Lucas(Tc, Pc, M, μ, ρc)
end

load_lucas_high_pressure(substance) = LucasHighPressure(load_lucas(substance))

"Модель Уилки: для каждого компонента выбирается лучшая модель вязкости газа при давлении `P`."
function load_wilke(substances, P)
    models = GasViscosity[load_best_gas_viscosity(s, P) for s in substances]
    M = [read_numbers(BASIC_PROPERTIES, ["M"], s)[1] for s in substances]
    return Wilke(models, M)
end

# ------------------------------------------------------------------------------
# Теплопроводность жидкостей
# ------------------------------------------------------------------------------

function load_sato_riedel(substance)
    Tc, M = read_numbers(BASIC_PROPERTIES, ["Tc", "M"], substance)
    Tb = read_boiling_point(substance)
    return SatoRiedel(Tc, Tb, M)
end

function load_missenard(substance)
    Pc = read_numbers(BASIC_PROPERTIES, ["Pc"], substance)[1]
    return Missenard(load_sato_riedel(substance), Pc)
end

"Коэффициенты PPDS для теплопроводности жидкости (с масштабными множителями БД)."
function load_ppds_liquid_conductivity(substance)
    columns = ["Aλ(Liq)", "Bλ(Liq)", "Cλ(Liq)", "Dλ(Liq)", "Eλ(Liq)"]
    A, B, C, D, E = read_numbers(VDI_TABLE, columns, substance)
    return PPDSLiquidConductivity(A, B * 1e-2, C * 1e-4, D * 1e-7, E * 1e-10)
end

"Модель Ли: для каждого компонента выбирается лучшая модель теплопроводности жидкости при давлении `P`."
function load_li(substances, P)
    models = LiquidConductivity[load_best_liquid_conductivity(s, P) for s in substances]
    return Li(String.(substances), models)
end

# ------------------------------------------------------------------------------
# Теплопроводность газов
# ------------------------------------------------------------------------------

function load_chapman_enskog_conductivity(substance)
    σ, ε, μ, M = read_molecular_parameters(substance)
    return ChapmanEnskogConductivity(σ, ε, μ, M)
end

"Коэффициенты PPDS для теплопроводности газа (с масштабными множителями БД)."
function load_ppds_gas_conductivity(substance)
    columns = ["Aλ(Vap)", "Bλ(Vap)", "Cλ(Vap)", "Dλ(Vap)", "Eλ(Vap)"]
    A, B, C, D, E = read_numbers(VDI_TABLE, columns, substance)
    return PPDSGasConductivity(A * 1e-3, B * 1e-3, C * 1e-6, D * 1e-9, E * 1e-12)
end

function load_stiel_thodos(substance)
    Tc, Pc, ρc, M = read_numbers(BASIC_PROPERTIES, ["Tc", "Pc", "ρc", "M"], substance)
    low_pressure = load_best_gas_conductivity(substance, ATMOSPHERE)
    return StielThodos(String(substance), Tc, Pc, ρc, M, low_pressure)
end

"Модель Васильевой: для каждого компонента выбираются лучшие модели теплопроводности и вязкости газа."
function load_wassiljewa(substances, P)
    conductivity_models = GasConductivity[load_best_gas_conductivity(s, P) for s in substances]
    viscosity_models = GasViscosity[load_best_gas_viscosity(s, P) for s in substances]
    M = [read_numbers(BASIC_PROPERTIES, ["M"], s)[1] for s in substances]
    return Wassiljewa(conductivity_models, viscosity_models, M)
end

# ------------------------------------------------------------------------------
# Диффузия
# ------------------------------------------------------------------------------

"Модель Чепмена — Энскога для пары газов (для самодиффузии передаётся одно вещество дважды)."
function load_chapman_enskog_diffusion(pair)
    parameters = [read_molecular_parameters(s) for s in pair]
    σ = [p[1] for p in parameters]
    ε = [p[2] for p in parameters]
    μ = [p[3] for p in parameters]
    M = [p[4] for p in parameters]
    return ChapmanEnskogDiffusion(σ, ε, μ, M)
end

"Модель Фуллера для пары газов: диффузионные объёмы считаются по химическим формулам."
function load_fuller(pair)
    M = Float64[]
    volumes = Float64[]
    for substance in pair
        push!(M, read_numbers(BASIC_PROPERTIES, ["M"], substance)[1])

        if lowercase(substance) == "air"
            push!(volumes, diffusion_volume("Air"))    # у воздуха в БД нет формулы
        else
            formula = read_values("Substances", ["Formula"], substance)[1]
            push!(volumes, diffusion_volume(formula))
        end
    end
    return Fuller(M, volumes)
end

"Модель Тына — Калуса для пары `[растворённое вещество, растворитель]`."
function load_tyn_calus(pair)
    Tc = zeros(2)
    Tb = zeros(2)
    tension = zeros(2, 5)

    for (i, substance) in enumerate(pair)
        Tc[i] = read_numbers(BASIC_PROPERTIES, ["Tc"], substance)[1]
        Tb[i] = read_boiling_point(substance)
        tension[i, :] = read_numbers(VDI_TABLE, ["Aσ", "Bσ", "Cσ", "Dσ", "Eσ"], substance)
    end

    solvent_viscosity = load_best_liquid_viscosity(pair[2])
    return TynCalus(String.(pair), Tc, Tb, tension, solvent_viscosity)
end

"Модель Виньеса: две модели Тына — Калуса для обоих пределов бесконечного разбавления."
function load_vignes(pair)
    return Vignes(String.(pair), load_tyn_calus([pair[1], pair[2]]), load_tyn_calus([pair[2], pair[1]]))
end

# ------------------------------------------------------------------------------
# Выбор лучшей из доступных моделей (по порядку приоритета)
# ------------------------------------------------------------------------------

"""
Пробует загрузчики `loaders` по очереди и возвращает первую успешно собранную модель.
Переход к следующему загрузчику происходит только при отсутствии данных в БД.
"""
function first_available(loaders, argument, description)
    for load in loaders
        try
            return load(argument)
        catch err
            if !(err isa MissingDataError)
                rethrow()
            end
        end
    end
    throw(MissingDataError("В БД нет данных ни для одной модели: $description."))
end

"Лучшая модель вязкости жидкости: PPDS → DIPPR → Андраде."
function load_best_liquid_viscosity(substance)
    loaders = (load_ppds_liquid_viscosity, load_dippr, load_andrade)
    return first_available(loaders, substance, "вязкость жидкости «$substance»")
end

"Лучшая модель вязкости газа: при `P ≤ 1 атм` PPDS → Чепмен — Энског → Лукас, иначе Лукас для высокого давления."
function load_best_gas_viscosity(substance, P)
    if P <= ATMOSPHERE
        loaders = (load_ppds_gas_viscosity, load_chapman_enskog_viscosity, load_lucas)
        return first_available(loaders, substance, "вязкость газа «$substance»")
    end
    return load_lucas_high_pressure(substance)
end

"Лучшая модель теплопроводности жидкости: при `P ≤ 1 атм` PPDS → Сато — Ридель, иначе Миссенард."
function load_best_liquid_conductivity(substance, P)
    if P <= ATMOSPHERE
        loaders = (load_ppds_liquid_conductivity, load_sato_riedel)
        return first_available(loaders, substance, "теплопроводность жидкости «$substance»")
    end
    return load_missenard(substance)
end

"Лучшая модель теплопроводности газа: при `P ≤ 1 атм` PPDS → Чепмен — Энског, иначе Стил — Тодос."
function load_best_gas_conductivity(substance, P)
    if P <= ATMOSPHERE
        loaders = (load_ppds_gas_conductivity, load_chapman_enskog_conductivity)
        return first_available(loaders, substance, "теплопроводность газа «$substance»")
    end
    return load_stiel_thodos(substance)
end

"Лучшая модель диффузии газа для пары `pair`: Чепмен — Энског → Фуллер."
function load_best_gas_diffusion(pair)
    loaders = (load_chapman_enskog_diffusion, load_fuller)
    return first_available(loaders, pair, "диффузия газов $(join(pair, " — "))")
end
