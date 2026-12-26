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
        number = cell_number(value)
        if number !== nothing && number > 0    # пустые ячейки пропускаются
            push!(T, celsius + CELSIUS_TO_KELVIN)
            push!(η, number * 1e-3)    # мПа·с → Па·с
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

"Модель Аррениуса: вязкость каждого компонента выбирается по его состоянию при `T` и `P`."
function load_arrhenius(substances, T, P)
    models = PureViscosity[load_liquid_component_viscosity(s, T, P) for s in substances]
    return Arrhenius(models)
end

# ------------------------------------------------------------------------------
# Вязкость газов
# ------------------------------------------------------------------------------

"""
Параметры модели Чепмена — Энскога: `(σ, ε, μ, M)`.
В БД σ₀ и ε — параметры потенциала Леннард-Джонса, подобранные по вязкости: они уже
включают влияние диполя, поэтому дипольный момент здесь не передаётся (`μ = 0`).
Учёт диполя поверх них завышает поправку: для пара воды ошибка достигает 27 %.
"""
function read_molecular_parameters(substance)
    σ, ε, M = read_numbers(BASIC_PROPERTIES, ["σ₀", "ε", "M"], substance)
    return σ, ε, 0.0, M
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

"Модель Уилки: вязкость каждого компонента выбирается по модели газа при `T` и `P`."
function load_wilke(substances, T, P)
    models = GasViscosity[load_best_gas_viscosity(s, T, P) for s in substances]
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

"Модель Ли: теплопроводность каждого компонента выбирается по его состоянию при `T` и `P`."
function load_li(substances, T, P)
    models = PureConductivity[load_liquid_component_conductivity(s, T, P) for s in substances]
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

"Модель Стила — Тодоса; теплопроводность разреженного газа выбирается при температуре `T`."
function load_stiel_thodos(substance, T)
    Tc, Pc, ρc, M = read_numbers(BASIC_PROPERTIES, ["Tc", "Pc", "ρc", "M"], substance)
    low_pressure = load_best_gas_conductivity(substance, T, ATMOSPHERE)
    return StielThodos(String(substance), Tc, Pc, ρc, M, low_pressure)
end

"Модель Васильевой: теплопроводность и вязкость каждого компонента выбираются по модели газа при `T` и `P`."
function load_wassiljewa(substances, T, P)
    conductivity_models = GasConductivity[load_best_gas_conductivity(s, T, P) for s in substances]
    viscosity_models = GasViscosity[load_best_gas_viscosity(s, T, P) for s in substances]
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
            if !(formula isa AbstractString)
                throw(MissingDataError("Для вещества «$substance» в БД не указана химическая формула."))
            end
            push!(volumes, diffusion_volume(formula))
        end
    end
    return Fuller(M, volumes)
end

"Модель Тына — Калуса для пары `[растворённое вещество, растворитель]` при `T` и `P`."
function load_tyn_calus(pair, T, P)
    Tc = zeros(2)
    Tb = zeros(2)
    tension = zeros(2, 5)

    for (i, substance) in enumerate(pair)
        Tc[i] = critical_temperature(substance)
        Tb[i] = read_boiling_point(substance)
        tension[i, :] = read_numbers(VDI_TABLE, ["Aσ", "Bσ", "Cσ", "Dσ", "Eσ"], substance)
    end

    solvent_viscosity = load_liquid_component_viscosity(pair[2], T, P)
    return TynCalus(String.(pair), Tc, Tb, tension, solvent_viscosity)
end

"Модель Виньеса: две модели Тына — Калуса для обоих пределов бесконечного разбавления."
function load_vignes(pair, T, P)
    solute_1 = load_tyn_calus([pair[1], pair[2]], T, P)
    solute_2 = load_tyn_calus([pair[2], pair[1]], T, P)
    return Vignes(String.(pair), solute_1, solute_2)
end

"Многокомпонентная диффузия в газе: лучшая бинарная модель для каждой пары компонентов."
function load_maxwell_stefan_gas(substances, T, P)
    n = length(substances)
    pair_models = Dict{Tuple{Int,Int},DiffusionModel}()
    for i in 1:(n - 1)
        for j in (i + 1):n
            pair_models[(i, j)] = load_best_gas_diffusion([substances[i], substances[j]], T, P)
        end
    end
    return MaxwellStefanGas(String.(substances), pair_models)
end

"Многокомпонентная диффузия в жидкости: модель Тына — Калуса для каждой упорядоченной пары (i в j)."
function load_maxwell_stefan_liquid(substances, T, P)
    n = length(substances)
    infinite_dilution = Dict{Tuple{Int,Int},TynCalus}()
    for i in 1:n
        for j in 1:n
            if i != j
                infinite_dilution[(i, j)] = load_tyn_calus([substances[i], substances[j]], T, P)
            end
        end
    end
    return MaxwellStefanLiquid(String.(substances), infinite_dilution)
end

# ------------------------------------------------------------------------------
# Выбор лучшей из доступных моделей (по порядку приоритета)
# ------------------------------------------------------------------------------

"""
Пробует загрузчики `loaders` по очереди и возвращает первую модель, которую можно вычислить
при `T` [К] и `P` [Па]. К следующему загрузчику переходим, если в БД нет данных
(`MissingDataError`) или модель неприменима при этих условиях (`DomainError`).
`compute` — функция расчёта свойства, например `compute_viscosity`.
"""
function first_working(loaders, argument, compute, T, P, description)
    for load in loaders
        try
            model = load(argument)
            compute(model, T, P)    # проверка применимости модели при заданных условиях
            return model
        catch err
            if !(err isa MissingDataError || err isa DomainError)
                rethrow()
            end
        end
    end
    throw(MissingDataError("Нет модели, применимой при T = $T К и P = $P Па: $description."))
end

const MIN_LIQUID_REDUCED_TEMPERATURE = 0.25    # жидкость существует примерно при T > 0.25·Tc

"""
Проверяет, что `substance` может быть жидкостью при температуре `T` [К]:
от 0.25·Tc (ниже — твёрдое состояние) до критической температуры Tc.
"""
function check_liquid_range(substance, T)
    Tc = critical_temperature(substance)
    if T >= Tc
        throw(MissingDataError("«$substance» при T = $T К выше критической температуры ($Tc К): жидкой фазы нет."))
    end
    if T < MIN_LIQUID_REDUCED_TEMPERATURE * Tc
        throw(MissingDataError("«$substance» при T = $T К ниже области существования жидкости (T < 0.25·Tc = $(round(0.25 * Tc, digits = 1)) К). Проверьте, что температура задана в кельвинах."))
    end
    return nothing
end

"Лучшая модель вязкости жидкости: PPDS → DIPPR → Андраде."
function load_best_liquid_viscosity(substance, T, P)
    check_liquid_range(substance, T)
    loaders = (load_ppds_liquid_viscosity, load_dippr, load_andrade)
    return first_working(loaders, substance, compute_viscosity, T, P, "вязкость жидкости «$substance»")
end

"Лучшая модель вязкости газа: при `P ≤ 1 атм` PPDS → Чепмен — Энског → Лукас, иначе Лукас для высокого давления."
function load_best_gas_viscosity(substance, T, P)
    if P <= ATMOSPHERE
        loaders = (load_ppds_gas_viscosity, load_chapman_enskog_viscosity, load_lucas)
        return first_working(loaders, substance, compute_viscosity, T, P, "вязкость газа «$substance»")
    end
    return load_lucas_high_pressure(substance)
end

"Лучшая модель теплопроводности жидкости: при `P ≤ 1 атм` PPDS → Сато — Ридель, иначе Миссенард."
function load_best_liquid_conductivity(substance, T, P)
    check_liquid_range(substance, T)
    if P <= ATMOSPHERE
        loaders = (load_ppds_liquid_conductivity, load_sato_riedel)
        return first_working(loaders, substance, compute_conductivity, T, P, "теплопроводность жидкости «$substance»")
    end
    return load_missenard(substance)
end

"Лучшая модель теплопроводности газа: при `P ≤ 1 атм` PPDS → Чепмен — Энског, иначе Стил — Тодос."
function load_best_gas_conductivity(substance, T, P)
    if P <= ATMOSPHERE
        loaders = (load_ppds_gas_conductivity, load_chapman_enskog_conductivity)
        return first_working(loaders, substance, compute_conductivity, T, P, "теплопроводность газа «$substance»")
    end
    return load_stiel_thodos(substance, T)
end

"Лучшая модель диффузии газа для пары `pair`: Чепмен — Энског → Фуллер."
function load_best_gas_diffusion(pair, T, P)
    loaders = (load_chapman_enskog_diffusion, load_fuller)
    return first_working(loaders, pair, compute_diffusion, T, P, "диффузия газов $(join(pair, " — "))")
end

# ------------------------------------------------------------------------------
# Компоненты жидкой смеси: модель выбирается по состоянию самого компонента
# ------------------------------------------------------------------------------

"""
Вязкость компонента жидкой смеси. Ниже его критической температуры — модель жидкости;
выше — жидкого состояния у чистого компонента нет, поэтому берётся модель сверхкритического
флюида (газа) при тех же `T` и `P`.
"""
function load_liquid_component_viscosity(substance, T, P)
    if T >= critical_temperature(substance)
        warn_once("Компонент «$substance» находится выше критической температуры: в жидкой смеси его вязкость рассчитывается как у сверхкритического флюида (модели газа при тех же T и P).")
        return load_best_gas_viscosity(substance, T, P)
    end
    return load_best_liquid_viscosity(substance, T, P)
end

"Теплопроводность компонента жидкой смеси; выше критической температуры — как у сверхкритического флюида."
function load_liquid_component_conductivity(substance, T, P)
    if T >= critical_temperature(substance)
        warn_once("Компонент «$substance» находится выше критической температуры: в жидкой смеси его теплопроводность рассчитывается как у сверхкритического флюида (модели газа при тех же T и P).")
        return load_best_gas_conductivity(substance, T, P)
    end
    return load_best_liquid_conductivity(substance, T, P)
end
