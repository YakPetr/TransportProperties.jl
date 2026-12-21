# ==============================================================================
# Публичный интерфейс пакета
# ==============================================================================

"""
    viscosity(substances, T, P, x = nothing; eos = PR, model = nothing)

Динамическая вязкость чистого вещества или смеси [Па·с] при температуре `T` [К],
давлении `P` [Па] и мольных долях `x` (для смеси обязательны).
`substances` — название вещества или вектор названий. По умолчанию модель выбирается
автоматически по фазе, составу и давлению; уравнение состояния — Пенга — Робинсона (`eos = PR`).
"""
function viscosity(substances::Vector{String}, T::Real, P::Real, x = nothing; eos = PR, model = nothing)
    check_inputs(substances, T, P, x)
    x = prepare_composition(substances, x)
    require_composition(substances, x)
    eos_model, phase = prepare_state(substances, T, P, x, eos)

    if model === nothing
        model = choose_viscosity_model(substances, phase, P)
    else
        model = build_model(model, substances, P)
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
"""
function thermal_conductivity(substances::Vector{String}, T::Real, P::Real, x = nothing; eos = PR, model = nothing)
    check_inputs(substances, T, P, x)
    x = prepare_composition(substances, x)
    require_composition(substances, x)
    eos_model, phase = prepare_state(substances, T, P, x, eos)

    if model === nothing
        model = choose_conductivity_model(substances, phase, P)
    else
        model = build_model(model, substances, P)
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

Коэффициент диффузии [м²/с] при температуре `T` [К], давлении `P` [Па] и мольных долях `x`:
самодиффузия чистого газа или взаимная диффузия в бинарной системе. Если для пары веществ
состав `x` не задан, считается бесконечное разбавление первого вещества во втором.
"""
function diffusion_coefficient(substances::Vector{String}, T::Real, P::Real, x = nothing; eos = PR, model = nothing)
    check_inputs(substances, T, P, x)
    x = prepare_composition(substances, x)
    eos_model, phase = prepare_state(substances, T, P, x, eos)

    if model === nothing
        model = choose_diffusion_model(substances, phase, x)
    else
        model = build_model(model, substances, P)
    end
    if !(model isa DiffusionModel)
        throw(ArgumentError("`model` не является моделью диффузии."))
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
в виде именованного кортежа `(η, λ, D)`. Если диффузия для системы не определена
(чистая жидкость или более двух компонентов), поле `D` равно `nothing`.
"""
function transport_properties(substances::Vector{String}, T::Real, P::Real, x = nothing; eos = PR)
    η = viscosity(substances, T, P, x; eos = eos)
    λ = thermal_conductivity(substances, T, P, x; eos = eos)

    n = length(substances)
    phase = prepare_state(substances, T, P, prepare_composition(substances, x), eos)[2]
    diffusion_defined = (phase == :gas && n <= 2) || (phase == :liquid && n == 2)

    D = diffusion_defined ? diffusion_coefficient(substances, T, P, x; eos = eos) : nothing
    return (η = η, λ = λ, D = D)
end

function transport_properties(substance::String, T::Real, P::Real, x = nothing; eos = PR)
    return transport_properties([substance], T, P, x; eos = eos)
end
