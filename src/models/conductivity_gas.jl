# ==============================================================================
# Теплопроводность газов
# ==============================================================================

# --- Чепмен — Энског (одноатомный газ): λ = 75/64 · kB · √(kB·T/(π·m)) · f / (σ²·Ω(2,2)*) ---

"""
Теплопроводность газа [Вт/(м·К)] по теории Чепмена — Энскога при температуре `T` [К].
Уравнение выведено для одноатомных газов; для многоатомных молекул значение занижено.
"""
function compute_conductivity(model::ChapmanEnskogConductivity, T, P)
    σ = model.σ * ANGSTROM    # диаметр столкновения, м
    m = model.M * 1e-3 / AVOGADRO    # масса молекулы, кг
    Tr = T / model.ε    # приведённая температура
    δ = reduced_dipole(model.μ, model.ε, model.σ)    # приведённый дипольный момент

    f = 1 + 1 / 42 * (8 * e_star(Tr, δ) - 7)^2    # поправка третьего приближения
    return 75 / 64 * BOLTZMANN * sqrt(BOLTZMANN * T / (π * m)) * f / (σ^2 * omega_22(Tr, δ))
end

# --- PPDS: λ = A + B·T + C·T² + D·T³ + E·T⁴ ---

"Теплопроводность газа [Вт/(м·К)] по полиному PPDS при температуре `T` [К]."
function compute_conductivity(model::PPDSGasConductivity, T, P)
    λ = model.A + model.B * T + model.C * T^2 + model.D * T^3 + model.E * T^4
    if λ <= 0
        throw(DomainError(T, "Полином PPDS даёт неположительную теплопроводность при T = $T К: температура вне области применимости."))
    end
    return λ
end

# --- Стил — Тодос: λ = λ_id + Δλ(ρr) ---

"Теплопроводность газа под давлением [Вт/(м·К)] при температуре `T` [К] и давлении `P` [Па]."
function compute_conductivity(model::StielThodos, T, P)
    v = pure_gas_volume(model.substance, T, P)    # мольный объём газа, м³/моль
    ρ = model.M * 1e-3 / v    # плотность, кг/м³
    ρr = ρ / model.ρc    # приведённая плотность

    zc = critical_compressibility(model.Pc, model.M, model.ρc, model.Tc)
    Γ = 210.0 * model.Tc^(1 / 6) * model.M^(1 / 2) * model.Pc^(-2 / 3)    # обратная приведённая теплопроводность
    λ_id = compute_conductivity(model.low_pressure, T, P)    # теплопроводность разреженного газа

    if ρr < 0.5
        Δλ = 0.0122 * (exp(0.535 * ρr) - 1.0) / (Γ * zc^5)
    elseif ρr < 2.0
        Δλ = 0.0114 * (exp(0.67 * ρr) - 1.069) / (Γ * zc^5)
    elseif ρr < 2.8
        Δλ = 0.0026 * (exp(1.155 * ρr) + 2.016) / (Γ * zc^5)
    else
        throw(DomainError(ρr, "Приведённая плотность ρ/ρc = $(round(ρr, digits = 2)) выходит за предел применимости метода Стила — Тодоса (< 2.8)."))
    end

    return λ_id + Δλ
end

# --- Васильева: λ = Σᵢ yᵢ·λᵢ / Σⱼ yⱼ·Fᵢⱼ ---

"Теплопроводность газовой смеси [Вт/(м·К)] при `T` [К], `P` [Па] и мольных долях `y`."
function compute_conductivity(model::Wassiljewa, T, P, y)
    λ = [compute_conductivity(m, T, P) for m in model.conductivity_models]
    η = [compute_viscosity(m, T, P) for m in model.viscosity_models]
    return gas_mixture_property(λ, η, model.M, y)
end
