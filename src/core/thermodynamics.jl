# ==============================================================================
# Термодинамика через Clapeyron.jl: уравнение состояния, фаза, объёмы
# ==============================================================================

"""
Создаёт модель уравнения состояния для списка веществ `substances`.
`eos` — конструктор модели из Clapeyron.jl (например, `PR`, `SRK`) или уже готовый объект модели.
"""
function build_eos(eos, substances)
    if eos isa EoSModel
        eos_model = eos    # пользователь передал готовую модель
    elseif eos == IAPWS95
        eos_model = IAPWS95()    # модель воды создаётся без списка веществ
    else
        eos_model = eos(substances)    # PR, SRK и другие конструкторы
    end

    if length(eos_model.components) != length(substances)
        throw(ArgumentError(
            "Уравнение состояния описывает $(length(eos_model.components)) компонент(ов), а передано веществ: $(length(substances))."
        ))
    end

    return eos_model
end

"""
Состав по умолчанию: последний компонент — растворитель,
остальные бесконечно разбавлены (для одного вещества — `[1.0]`).
"""
function dilute_composition(n)
    x = zeros(n)
    x[n] = 1.0
    return x
end

"""
Определяет фазу при температуре `T` [К], давлении `P` [Па] и составе `x`:
возвращает `:liquid` или `:gas` (сверхкритическое состояние считается газом).
"""
function detect_phase(eos_model, T, P, x)
    phase = identify_phase(eos_model, P, T, x)

    if phase == :liquid
        return :liquid
    elseif phase == :vapour || phase == :supercritical
        return :gas
    else
        throw(ArgumentError("Не удалось определить фазу при T = $T К и P = $P Па (получено `:$phase`)."))
    end
end

"""
Создаёт модель уравнения состояния и определяет фазу.
Возвращает пару `(eos_model, phase)`.
"""
function prepare_state(substances, T, P, x, eos)
    eos_model = build_eos(eos, substances)
    composition = x === nothing ? dilute_composition(length(substances)) : x
    phase = detect_phase(eos_model, T, P, composition)
    return eos_model, phase
end

"Мольный объём чистой жидкости `substance` [м³/моль] при `T` [К] и `P` [Па] (уравнение Пенга — Робинсона)."
function pure_liquid_volume(substance, T, P = ATMOSPHERE)
    return volume(PR([substance]), P, T, [1.0]; phase = :liquid)
end

"Мольный объём чистого газа `substance` [м³/моль] при `T` [К] и `P` [Па] (уравнение Пенга — Робинсона)."
function pure_gas_volume(substance, T, P)
    return volume(PR([substance]), P, T, [1.0]; phase = :vapour)
end

"""
Термодинамический фактор `Γ = 1 + x₁ ∂ln(γ₁)/∂x₁` бинарной смеси при `T` [К], `P` [Па]
и составе `x`; производная берётся численно (центральная разность).
"""
function thermodynamic_factor(eos_model, T, P, x)
    h = 1e-6    # шаг по x₁
    x1_plus = clamp(x[1] + h, 1e-9, 1.0 - 1e-9)
    x1_minus = clamp(x[1] - h, 1e-9, 1.0 - 1e-9)

    γ_plus = activity_coefficient(eos_model, P, T, [x1_plus, 1.0 - x1_plus])[1]
    γ_minus = activity_coefficient(eos_model, P, T, [x1_minus, 1.0 - x1_minus])[1]

    dlnγ_dx1 = (log(γ_plus) - log(γ_minus)) / (x1_plus - x1_minus)
    return 1.0 + x[1] * dlnγ_dx1
end
