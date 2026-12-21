# ==============================================================================
# Выбор расчётной модели: автоматический (по фазе, составу, давлению)
# и ручной (по типу модели, который передал пользователь)
# ==============================================================================

# --- Автоматический выбор ---

"Модель вязкости по фазе `phase` (`:liquid` или `:gas`), списку веществ и давлению `P` [Па]."
function choose_viscosity_model(substances, phase, P)
    if length(substances) == 1
        if phase == :liquid
            return load_best_liquid_viscosity(substances[1])
        end
        return load_best_gas_viscosity(substances[1], P)
    end

    if phase == :liquid
        return load_arrhenius(substances)
    end
    return load_wilke(substances, P)
end

"Модель теплопроводности по фазе `phase` (`:liquid` или `:gas`), списку веществ и давлению `P` [Па]."
function choose_conductivity_model(substances, phase, P)
    if length(substances) == 1
        if phase == :liquid
            return load_best_liquid_conductivity(substances[1], P)
        end
        return load_best_gas_conductivity(substances[1], P)
    end

    if phase == :liquid
        return load_li(substances, P)
    end
    return load_wassiljewa(substances, P)
end

"Пара веществ для расчёта диффузии в газе: для одного газа — он же дважды (самодиффузия)."
function gas_pair(substances)
    if length(substances) == 1
        return [substances[1], substances[1]]
    elseif length(substances) == 2
        return substances
    end
    throw(ArgumentError("Диффузия рассчитывается для одного газа (самодиффузия) или для пары веществ."))
end

"""
Модель диффузии в жидкости для пары `[1, 2]` и состава `x`:
Тын — Калус при бесконечном разбавлении (`x` не задан или доля одного из компонентов ≤ `tolerance`),
иначе Виньес.
"""
function choose_liquid_diffusion_model(substances, x; tolerance = 1e-4)
    if length(substances) != 2
        throw(ArgumentError("Диффузия в жидкости рассчитывается только для пары веществ (бинарной системы)."))
    end

    if x === nothing || x[1] <= tolerance
        return load_tyn_calus([substances[1], substances[2]])    # 1 растворено в 2
    elseif x[2] <= tolerance
        return load_tyn_calus([substances[2], substances[1]])    # 2 растворено в 1
    end
    return load_vignes(substances)
end

"Модель диффузии по фазе `phase`, списку веществ и составу `x`."
function choose_diffusion_model(substances, phase, x)
    if phase == :gas
        return load_best_gas_diffusion(gas_pair(substances))
    end
    return choose_liquid_diffusion_model(substances, x)
end

# --- Ручной выбор: пользователь передал тип модели (например, `Andrade`) ---

const SINGLE_SUBSTANCE_LOADERS = Dict(    # модели одного вещества
    Andrade => load_andrade,
    DIPPR => load_dippr,
    PPDSLiquidViscosity => load_ppds_liquid_viscosity,
    ChapmanEnskogViscosity => load_chapman_enskog_viscosity,
    PPDSGasViscosity => load_ppds_gas_viscosity,
    Lucas => load_lucas,
    LucasHighPressure => load_lucas_high_pressure,
    SatoRiedel => load_sato_riedel,
    Missenard => load_missenard,
    PPDSLiquidConductivity => load_ppds_liquid_conductivity,
    ChapmanEnskogConductivity => load_chapman_enskog_conductivity,
    PPDSGasConductivity => load_ppds_gas_conductivity,
    StielThodos => load_stiel_thodos,
)

const PAIR_LOADERS = Dict(    # модели диффузии для пары веществ
    ChapmanEnskogDiffusion => load_chapman_enskog_diffusion,
    Fuller => load_fuller,
    TynCalus => load_tyn_calus,
    Vignes => load_vignes,
)

"Пара веществ для модели диффузии `model`: самодиффузия допустима только для моделей газа."
function diffusion_pair(substances, model)
    if length(substances) == 2
        return substances
    elseif length(substances) == 1 && (model == ChapmanEnskogDiffusion || model == Fuller)
        return [substances[1], substances[1]]
    end
    throw(ArgumentError("Модель $model требует пару веществ."))
end

"""
Собирает модель, заданную пользователем (`model = ...`), из данных БД.
Если передан уже готовый объект модели, он возвращается без изменений.
"""
function build_model(model, substances, P)
    if model isa TransportModel
        return model
    end

    if haskey(SINGLE_SUBSTANCE_LOADERS, model)
        if length(substances) != 1
            throw(ArgumentError("Модель $model рассчитывается для одного вещества, передано: $(length(substances))."))
        end
        return SINGLE_SUBSTANCE_LOADERS[model](substances[1])
    elseif model == Arrhenius
        return load_arrhenius(substances)
    elseif model == Wilke
        return load_wilke(substances, P)
    elseif model == Li
        return load_li(substances, P)
    elseif model == Wassiljewa
        return load_wassiljewa(substances, P)
    elseif haskey(PAIR_LOADERS, model)
        return PAIR_LOADERS[model](diffusion_pair(substances, model))
    end

    throw(ArgumentError("Неизвестная или неподдерживаемая модель: $model"))
end
