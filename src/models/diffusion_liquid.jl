# ==============================================================================
# Диффузия в жидкостях
# ==============================================================================

"""
Поверхностное натяжение [Н/м] при температуре `T` [К]:
`σ = A·(1 − Tr)^(B + C·Tr + D·Tr² + E·Tr³)`, `coefficients = [A, B, C, D, E]`.
"""
function surface_tension(T, Tc, coefficients)
    if T >= Tc
        throw(DomainError(T, "Поверхностное натяжение определено только ниже критической температуры ($Tc К)."))
    end

    Tr = T / Tc
    A, B, C, D, E = coefficients
    return A * (1.0 - Tr)^(B + C * Tr + D * Tr^2 + E * Tr^3)
end

# --- Тын — Калус: бесконечное разбавление вещества 1 в растворителе 2 ---

"Коэффициент диффузии [м²/с] при бесконечном разбавлении по методу Тына — Калуса при `T` [К]."
function compute_diffusion(model::TynCalus, T, P)
    solute, solvent = model.substances

    v1_boiling = pure_liquid_volume(solute, model.Tb[1]) * 1e6    # мольный объём при Tb, см³/моль
    v2_boiling = pure_liquid_volume(solvent, model.Tb[2]) * 1e6

    # Парахор P = V·σ^(1/4) почти не зависит от температуры. Его считают там, где жидкость
    # существует при 1 атм: при T выше нормальной температуры кипения берётся Tb.
    # Так метод применим и к растворённым газам, у которых T выше критической температуры.
    T1 = min(T, model.Tb[1])
    T2 = min(T, model.Tb[2])
    parachor1 = pure_liquid_volume(solute, T1) * surface_tension(T1, model.Tc[1], model.tension[1, :])^(1 / 4)
    parachor2 = pure_liquid_volume(solvent, T2) * surface_tension(T2, model.Tc[2], model.tension[2, :])^(1 / 4)

    η2 = compute_viscosity(model.solvent_viscosity, T, P) * 1e3    # вязкость растворителя, мПа·с

    D_cm2_s = 8.93e-8 * v2_boiling^(-1 / 3) * v1_boiling^(1 / 6) * (parachor2 / parachor1)^0.6 * T / η2
    return D_cm2_s * 1e-4    # см²/с → м²/с
end

# --- Виньес: D₁₂ = (D₁₂∞)^x₂ · (D₂₁∞)^x₁ · Γ ---

"Коэффициент взаимной диффузии бинарной жидкой смеси [м²/с] при `T` [К], `P` [Па] и составе `x`."
function compute_diffusion(model::Vignes, T, P, x, eos)
    D12 = compute_diffusion(model.solute_1, T, P)    # 1 в 2 при бесконечном разбавлении
    D21 = compute_diffusion(model.solute_2, T, P)    # 2 в 1 при бесконечном разбавлении
    Γ = thermodynamic_factor(eos, T, P, x)    # термодинамический фактор неидеальности
    return D12^x[2] * D21^x[1] * Γ
end
