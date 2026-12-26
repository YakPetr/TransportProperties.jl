# ==============================================================================
# Вязкость жидкостей
# ==============================================================================

# Для чистых веществ расчёт зависит только от T и P; смеси переопределяют метод с составом x.
# Этот общий метод позволяет вызывать любую модель одинаково.
compute_viscosity(model::ViscosityModel, T, P, x) = compute_viscosity(model, T, P)

# --- Андраде: η = exp(A + B/T + C·ln T) ---

"Вязкость жидкости [Па·с] по уравнению Андраде при температуре `T` [К]."
function compute_viscosity(model::Andrade, T, P)
    return exp(model.A + model.B / T + model.C * log(T))
end

"""
Подбирает коэффициенты Андраде по точкам `T` [К] и `η` [Па·с].
Уравнение линейно по A, B, C в координатах ln η, поэтому задача решается точно методом
наименьших квадратов без начальных приближений.
"""
function fit_andrade(T, η)
    X = hcat(ones(length(T)), 1.0 ./ T, log.(T))    # столбцы: 1, 1/T, ln T
    A, B, C = X \ log.(η)
    return Andrade(A, B, C)
end

# --- DIPPR: η = exp(C₁ + C₂/T + C₃·ln T + C₄·T^C₅) ---

"Вязкость жидкости [Па·с] по уравнению DIPPR при температуре `T` [К]."
function compute_viscosity(model::DIPPR, T, P)
    return exp(model.C1 + model.C2 / T + model.C3 * log(T) + model.C4 * T^model.C5)
end

"Логарифм вязкости по уравнению DIPPR; нужен для подбора коэффициентов методом `curve_fit`."
function dippr_log_viscosity(T, p)
    return p[1] .+ p[2] ./ T .+ p[3] .* log.(T) .+ p[4] .* T .^ p[5]
end

"""
Подбирает коэффициенты DIPPR по точкам `T` [К] и `η` [Па·с].
Температура нормируется на среднюю, чтобы степень `T^C₅` не вызывала переполнения.
"""
function fit_dippr(T, η)
    T0 = sum(T) / length(T)    # средняя температура, К
    T_norm = T ./ T0    # безразмерная температура около 1
    ln_η = log.(η)

    p0 = [sum(ln_η) / length(ln_η), 1.0, 1.0, 1.0, 1.0]    # начальное приближение
    q = curve_fit(dippr_log_viscosity, T_norm, ln_η, p0).param

    # Пересчёт коэффициентов с нормированной температуры на обычную
    C1 = q[1] - q[3] * log(T0)
    C2 = q[2] * T0
    C3 = q[3]
    C4 = q[4] / T0^q[5]
    C5 = q[5]
    return DIPPR(C1, C2, C3, C4, C5)
end

# --- PPDS: η = E·exp(A·X^(1/3) + B·X^(4/3)),  X = (C − T)/(T − D) ---

"Вязкость жидкости [Па·с] по уравнению PPDS при температуре `T` [К] (область применения: D < T < C)."
function compute_viscosity(model::PPDSLiquidViscosity, T, P)
    if !(model.D < T < model.C)
        lower = max(model.D, 0.0)    # нижняя граница не может быть отрицательной температурой
        throw(DomainError(T, "Уравнение PPDS применимо при $(round(lower, digits = 1)) < T < $(round(model.C, digits = 1)) К; при T = $T К его использовать нельзя."))
    end

    X = (model.C - T) / (T - model.D)
    return model.E * exp(model.A * X^(1 / 3) + model.B * X^(4 / 3))
end

# --- Аррениус: ln η = Σ xᵢ·ln ηᵢ ---

"Вязкость жидкой смеси [Па·с] при температуре `T` [К] и мольных долях `x`."
function compute_viscosity(model::Arrhenius, T, P, x)
    ln_η = 0.0
    for i in eachindex(x)
        ln_η += x[i] * log(compute_viscosity(model.models[i], T, P))
    end
    return exp(ln_η)
end
