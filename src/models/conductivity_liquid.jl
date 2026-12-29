# ==============================================================================
# Теплопроводность жидкостей
# ==============================================================================

compute_conductivity(model::ConductivityModel, T, P, x) = compute_conductivity(model, T, P)

# --- Сато — Ридель: λ = 1.111/√M · (3 + 20(1−Tr)^(2/3)) / (3 + 20(1−Tbr)^(2/3)) ---

"Теплопроводность жидкости на линии насыщения [Вт/(м·К)] при температуре `T` [К] (T < Tc)."
function compute_conductivity(model::SatoRiedel, T, P)
    if T >= model.Tc
        throw(DomainError(T, "Уравнение Сато — Риделя применимо только ниже критической температуры ($(model.Tc) К)."))
    end

    Tr = T / model.Tc    # приведённая температура
    Tbr = model.Tb / model.Tc    # приведённая температура кипения
    return 1.111 / sqrt(model.M) * (3 + 20 * (1 - Tr)^(2 / 3)) / (3 + 20 * (1 - Tbr)^(2 / 3))
end

# --- Миссенард: λ = λ_s · (1 + Q·Pr^0.7) ---

const Q_T = [0.5, 0.6, 0.7, 0.8]    # приведённая температура Tr
const Q_P = [1.0, 5.0, 10.0, 50.0, 100.0, 200.0]    # приведённое давление Pr
const Q_TABLE = [    # параметр Q: строки — Tr, столбцы — Pr
    0.012 0.0165 0.017 0.019 0.020 0.020;
    0.015 0.020 0.022 0.024 0.025 0.025;
    0.018 0.025 0.027 0.031 0.032 0.032;
    0.036 0.038 0.038 0.038 0.038 0.038;
]
const Q_SPLINE = Spline2D(Q_T, Q_P, Q_TABLE)    # за границей таблицы берётся ближайшее граничное значение

"Теплопроводность жидкости под давлением [Вт/(м·К)] при температуре `T` [К] и давлении `P` [Па]."
function compute_conductivity(model::Missenard, T, P)
    λ_saturated = compute_conductivity(model.saturated, T, P)
    Tr = T / model.saturated.Tc
    Pr = P / BAR / model.Pc

    Q = Q_SPLINE(Tr, Pr)
    return λ_saturated * (1.0 + Q * Pr^0.7)
end

# --- PPDS: λ = A + B·T + C·T² + D·T³ + E·T⁴ ---

"Теплопроводность жидкости [Вт/(м·К)] по полиному PPDS при температуре `T` [К]."
function compute_conductivity(model::PPDSLiquidConductivity, T, P)
    λ = model.A + model.B * T + model.C * T^2 + model.D * T^3 + model.E * T^4
    if λ <= 0
        throw(DomainError(T, "Полином PPDS даёт неположительную теплопроводность при T = $T К: температура вне области применимости."))
    end
    return λ
end

# --- Ли: λ = Σᵢ Σⱼ 2·φᵢ·φⱼ / (1/λᵢ + 1/λⱼ) ---

"Теплопроводность жидкой смеси [Вт/(м·К)] при `T` [К], `P` [Па] и мольных долях `x`."
function compute_conductivity(model::Li, T, P, x)
    λ = [compute_conductivity(m, T, P) for m in model.models]
    v = [pure_liquid_volume(s, T, max(P, ATMOSPHERE)) for s in model.substances]    # мольные объёмы, м³/моль
    φ = x .* v ./ sum(x .* v)    # объёмные доли

    total = 0.0
    for i in eachindex(x)
        for j in eachindex(x)
            total += 2 * φ[i] * φ[j] / (1 / λ[i] + 1 / λ[j])
        end
    end
    return total
end
