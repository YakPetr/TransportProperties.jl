# ==============================================================================
# Вязкость газов
# ==============================================================================

# --- Чепмен — Энског: η = 5/16 · √(m·kB·T/π) · f / (σ²·Ω(2,2)*) ---

"Вязкость газа [Па·с] по теории Чепмена — Энскога при температуре `T` [К]."
function compute_viscosity(model::ChapmanEnskogViscosity, T, P)
    σ = model.σ * ANGSTROM    # диаметр столкновения, м
    m = model.M * 1e-3 / AVOGADRO    # масса молекулы, кг
    Tr = T / model.ε    # приведённая температура
    δ = reduced_dipole(model.μ, model.ε, model.σ)    # приведённый дипольный момент

    f = 1 + 3 / 196 * (8 * e_star(Tr, δ) - 7)^2    # поправка третьего приближения
    return 5 / 16 * sqrt(m * BOLTZMANN * T / π) * f / (σ^2 * omega_22(Tr, δ))
end

# --- PPDS: η = A + B·T + C·T² + D·T³ + E·T⁴ ---

"Вязкость газа [Па·с] по полиному PPDS при температуре `T` [К]."
function compute_viscosity(model::PPDSGasViscosity, T, P)
    η = model.A + model.B * T + model.C * T^2 + model.D * T^3 + model.E * T^4
    if η <= 0
        throw(DomainError(T, "Полином PPDS даёт неположительную вязкость при T = $T К: температура вне области применимости."))
    end
    return η
end

# --- Лукас (низкое давление) ---

"""
Общие величины метода Лукаса для разреженного газа при температуре `T` [К]:
`ξ` — обратная приведённая вязкость, `Fp` — поправка на полярность,
`Z1` — безразмерная вязкость разреженного газа (η = 10⁻⁷·Z1/ξ).
"""
function lucas_dilute_terms(model::Lucas, T)
    Tr = T / model.Tc    # приведённая температура
    zc = critical_compressibility(model.Pc, model.M, model.ρc, model.Tc)
    μr = 52.46 * model.μ^2 * model.Pc / model.Tc^2    # приведённый дипольный момент
    ξ = 0.176 * model.Tc^(1 / 6) * model.M^(-1 / 2) * model.Pc^(-2 / 3)

    polar = 30.55 * max(0.292 - zc, 0.0)^1.72    # при zc > 0.292 поправка не применяется
    if μr <= 0.022
        Fp = 1.0
    elseif μr <= 0.075
        Fp = 1.0 + polar
    else
        Fp = 1.0 + polar * abs(0.96 + 0.1 * (Tr - 0.7))
    end

    Z1 = Fp * (0.807 * Tr^0.618 - 0.357 * exp(-0.449 * Tr) + 0.34 * exp(-4.058 * Tr) + 0.018)
    return (ξ=ξ, Fp=Fp, Z1=Z1)
end

"Вязкость разреженного газа [Па·с] по методу Лукаса при температуре `T` [К]."
function compute_viscosity(model::Lucas, T, P)
    terms = lucas_dilute_terms(model, T)
    return 1e-7 * terms.Z1 / terms.ξ
end

# --- Лукас (повышенное давление) ---

"""
Вязкость газа [Па·с] с учётом давления `P` [Па] при температуре `T` [К].
Для `Tr ≥ 1` и `Tr < 1` используются разные выражения для поправки давления `Y = Z2/Z1`.
"""
function compute_viscosity(model::LucasHighPressure, T, P)
    base = model.base
    terms = lucas_dilute_terms(base, T)
    Tr = T / base.Tc    # приведённая температура
    Pr = P / BAR / base.Pc    # приведённое давление

    if Tr >= 1.0
        a = 0.001245 / Tr * exp(5.1726 * Tr^(-0.3286))
        b = a * (1.6553 * Tr - 1.2723)
        c = 0.4489 / Tr * exp(3.0578 * Tr^(-37.7332))
        d = 1.7368 / Tr * exp(2.231 * Tr^(-7.6351))
        e = 1.3088
        f = 0.9425 * exp(-0.1853 * Tr^0.4489)
        Y = 1.0 + a * Pr^e / (b * Pr^f + 1.0 / (1.0 + c * Pr^d))
    else
        α = 3.262 + 14.98 * Pr^5.508
        β = 1.39 + 5.746 * Pr
        Z2 = 0.6 + 0.76 * Pr^α + (6.99 * Pr^β - 0.6) * (1.0 - Tr)
        Y = Z2 / terms.Z1
    end

    Fp = (1.0 + (terms.Fp - 1.0) * Y^(-3)) / terms.Fp    # поляризационная поправка при давлении P
    return 1e-7 * terms.Z1 * Y * Fp / terms.ξ
end

# --- Уилки: смесь газов ---

"Вязкость газовой смеси [Па·с] при температуре `T` [К], давлении `P` [Па] и мольных долях `y`."
function compute_viscosity(model::Wilke, T, P, y)
    η = [compute_viscosity(m, T, P) for m in model.models]
    return gas_mixture_property(η, η, model.M, y)
end
