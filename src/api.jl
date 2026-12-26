# ==============================================================================
# Публичный интерфейс пакета
# ==============================================================================

"""
    viscosity(substances, T, P, x = nothing; eos = PR, model = nothing)

Динамическая вязкость чистого вещества или смеси [Па·с] при температуре `T` [К],
давлении `P` [Па] и мольных долях `x` (для смеси обязательны).
`substances` — название вещества или вектор названий. По умолчанию модель выбирается
автоматически по фазе, составу и давлению; уравнение состояния — Пенга — Робинсона (`eos = PR`).
Компонент жидкой смеси выше своей критической температуры считается сверхкритическим флюидом.
"""
function viscosity(substances::Vector{String}, T::Real, P::Real, x = nothing; eos = PR, model = nothing)
    check_inputs(substances, T, P, x)
    T = float(T)
    P = float(P)
    x = prepare_composition(substances, x)
    require_composition(substances, x)
    eos_model, phase = prepare_state(substances, T, P, x, eos)

    if model === nothing
        model = choose_viscosity_model(substances, phase, T, P)
    else
        model = build_model(model, substances, T, P)
    end
    if !(model isa ViscosityModel)
        throw(ArgumentError("`model` не является моделью вязкости."))
    end

    return compute_viscosity(model, T, P, x)
end

function viscosity(substance::String, T::Real, P::Real, x = nothing; eos = PR, model = nothing)
    return viscosity([substance], T, P, x; eos = eos, model = model)
end

"""
    thermal_conductivity(substances, T, P, x = nothing; eos = PR, model = nothing)

Коэффициент теплопроводности чистого вещества или смеси [Вт/(м·К)] при температуре `T` [К],
давлении `P` [Па] и мольных долях `x` (для смеси обязательны).
Компонент жидкой смеси выше своей критической температуры считается сверхкритическим флюидом.
"""
function thermal_conductivity(substances::Vector{String}, T::Real, P::Real, x = nothing; eos = PR, model = nothing)
    check_inputs(substances, T, P, x)
    T = float(T)
    P = float(P)
    x = prepare_composition(substances, x)
    require_composition(substances, x)
    eos_model, phase = prepare_state(substances, T, P, x, eos)

    if model === nothing
        model = choose_conductivity_model(substances, phase, T, P)
    else
        model = build_model(model, substances, T, P)
    end
    if !(model isa ConductivityModel)
        throw(ArgumentError("`model` не является моделью теплопроводности."))
    end

    return compute_conductivity(model, T, P, x)
end

function thermal_conductivity(substance::String, T::Real, P::Real, x = nothing; eos = PR, model = nothing)
    return thermal_conductivity([substance], T, P, x; eos = eos, model = model)
end

"""
    diffusion_coefficient(substances, T, P, x = nothing; eos = PR, model = nothing)

Коэффициент диффузии при температуре `T` [К], давлении `P` [Па] и мольных долях `x`.

* Один газ — самодиффузия, два вещества — взаимная диффузия: возвращается число [м²/с].
  Если для пары состав `x` не задан, считается бесконечное разбавление первого вещества во втором.
* Три и более вещества (состав `x` обязателен) — именованный кортеж `(matrix, effective)`:
  симметричная матрица парных коэффициентов Максвелла — Стефана `N × N` (диагональ — `NaN`)
  и вектор эффективных коэффициентов компонентов в смеси длины `N`, оба в [м²/с].
"""
function diffusion_coefficient(substances::Vector{String}, T::Real, P::Real, x = nothing; eos = PR, model = nothing)
    check_inputs(substances, T, P, x)
    T = float(T)
    P = float(P)
    x = prepare_composition(substances, x)
    if length(substances) >= 3
        require_composition(substances, x)
    end
    eos_model, phase = prepare_state(substances, T, P, x, eos)

    if model === nothing
        model = choose_diffusion_model(substances, phase, x, T, P)
    else
        model = build_model(model, substances, T, P)
    end
    if !(model isa DiffusionModel)
        throw(ArgumentError("`model` не является моделью диффузии."))
    end
    if model isa MultiComponentDiffusion
        require_composition(substances, x)
    end

    composition = x === nothing ? dilute_composition(length(substances)) : x
    return compute_diffusion(model, T, P, composition, eos_model)
end

function diffusion_coefficient(substance::String, T::Real, P::Real, x = nothing; eos = PR, model = nothing)
    return diffusion_coefficient([substance], T, P, x; eos = eos, model = model)
end

"""
    transport_properties(substances, T, P, x = nothing; eos = PR)

Вязкость `η` [Па·с], теплопроводность `λ` [Вт/(м·К)] и коэффициент диффузии `D` [м²/с]
в виде именованного кортежа `(η, λ, D)`. Для смеси из трёх и более компонентов `D` — кортеж
`(matrix, effective)`, для чистой жидкости диффузия не определена и `D` равно `nothing`.
"""
function transport_properties(substances::Vector{String}, T::Real, P::Real, x = nothing; eos = PR)
    η = viscosity(substances, T, P, x; eos = eos)
    λ = thermal_conductivity(substances, T, P, x; eos = eos)

    composition = prepare_composition(substances, x)
    phase = prepare_state(substances, float(T), float(P), composition, eos)[2]
    diffusion_defined = !(phase == :liquid && length(substances) == 1)

    D = diffusion_defined ? diffusion_coefficient(substances, T, P, x; eos = eos) : nothing
    return (η = η, λ = λ, D = D)
end

function transport_properties(substance::String, T::Real, P::Real, x = nothing; eos = PR)
    return transport_properties([substance], T, P, x; eos = eos)
end
