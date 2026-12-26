# ==============================================================================
# Выбор расчётной модели: автоматический (по фазе, составу, давлению)
# и ручной (по типу модели, который передал пользователь)
# ==============================================================================

# --- Автоматический выбор ---

"Модель вязкости по фазе `phase` (`:liquid` или `:gas`), списку веществ, температуре `T` [К] и давлению `P` [Па]."
function choose_viscosity_model(substances, phase, T, P)
    if length(substances) == 1
        if phase == :liquid
            return load_best_liquid_viscosity(substances[1], T, P)
        end
        return load_best_gas_viscosity(substances[1], T, P)
    end

    if phase == :liquid
        return load_arrhenius(substances, T, P)
    end
    return load_wilke(substances, T, P)
end

"Модель теплопроводности по фазе `phase`, списку веществ, температуре `T` [К] и давлению `P` [Па]."
function choose_conductivity_model(substances, phase, T, P)
    if length(substances) == 1
        if phase == :liquid
            return load_best_liquid_conductivity(substances[1], T, P)
        end
        return load_best_gas_conductivity(substances[1], T, P)
    end

    if phase == :liquid
        return load_li(substances, T, P)
    end
    return load_wassiljewa(substances, T, P)
end

"Пара веществ для расчёта диффузии в газе: для одного газа — он же дважды (самодиффузия)."
function gas_pair(substances)
    if length(substances) == 1
        return [substances[1], substances[1]]
    end
    return substances
end

"""
Модель диффузии в жидкой бинарной смеси для состава `x`: Тын — Калус при бесконечном
разбавлении (`x` не задан или доля одного из компонентов ≤ `tolerance`), иначе Виньес.
"""
function choose_liquid_diffusion_model(substances, x, T, P; tolerance = 1e-4)
    if length(substances) != 2
        throw(ArgumentError("Диффузия в жидкости рассчитывается для пары веществ или для смеси из трёх и более компонентов."))
    end

    if x === nothing || x[1] <= tolerance
        return load_tyn_calus([substances[1], substances[2]], T, P)    # 1 растворено в 2
    elseif x[2] <= tolerance
        return load_tyn_calus([substances[2], substances[1]], T, P)    # 2 растворено в 1
    end
    return load_vignes(substances, T, P)
end

"""
Модель диффузии по фазе `phase`, списку веществ и составу `x`.
Для трёх и более компонентов — многокомпонентные модели Максвелла — Стефана.
"""
function choose_diffusion_model(substances, phase, x, T, P)
    if length(substances) >= 3
        if phase == :gas
            return load_maxwell_stefan_gas(substances, T, P)
        end
        return load_maxwell_stefan_liquid(substances, T, P)
    end

    if phase == :gas
        return load_best_gas_diffusion(gas_pair(substances), T, P)
    end
    return choose_liquid_diffusion_model(substances, x, T, P)
end

# --- Ручной выбор: пользователь передал тип модели (например, `Andrade`) ---

const SINGLE_SUBSTANCE_LOADERS = Dict(    # модели одного вещества, которым достаточно названия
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
)

"Пара веществ для бинарной модели диффузии `model`: самодиффузия допустима только для моделей газа."
function diffusion_pair(substances, model)
    if length(substances) == 2
        return substances
    elseif length(substances) == 1 && (model == ChapmanEnskogDiffusion || model == Fuller)
        return [substances[1], substances[1]]
    end
    throw(ArgumentError("Модель $model требует пару веществ (для трёх и более используйте MaxwellStefanGas или MaxwellStefanLiquid)."))
end

"Проверяет, что для многокомпонентной модели `model` передано не менее двух веществ."
function check_multicomponent(substances, model)
    if length(substances) < 2
        throw(ArgumentError("Модель $model рассчитывается для смеси из двух и более веществ."))
    end
    return substances
end

"""
Собирает модель, заданную пользователем (`model = ...`), из данных БД при `T` [К] и `P` [Па].
Если передан уже готовый объект модели, он возвращается без изменений.
"""
function build_model(model, substances, T, P)
    if model isa TransportModel
        return model
    end

    if haskey(SINGLE_SUBSTANCE_LOADERS, model)
        if length(substances) != 1
            throw(ArgumentError("Модель $model рассчитывается для одного вещества, передано: $(length(substances))."))
        end
        return SINGLE_SUBSTANCE_LOADERS[model](substances[1])
    elseif model == StielThodos
        if length(substances) != 1
            throw(ArgumentError("Модель $model рассчитывается для одного вещества, передано: $(length(substances))."))
        end
        return load_stiel_thodos(substances[1], T)
    elseif model == Arrhenius
        return load_arrhenius(substances, T, P)
    elseif model == Wilke
        return load_wilke(substances, T, P)
    elseif model == Li
        return load_li(substances, T, P)
    elseif model == Wassiljewa
        return load_wassiljewa(substances, T, P)
    elseif model == ChapmanEnskogDiffusion
        return load_chapman_enskog_diffusion(diffusion_pair(substances, model))
    elseif model == Fuller
        return load_fuller(diffusion_pair(substances, model))
    elseif model == TynCalus
        return load_tyn_calus(diffusion_pair(substances, model), T, P)
    elseif model == Vignes
        return load_vignes(diffusion_pair(substances, model), T, P)
    elseif model == MaxwellStefanGas
        return load_maxwell_stefan_gas(check_multicomponent(substances, model), T, P)
    elseif model == MaxwellStefanLiquid
        return load_maxwell_stefan_liquid(check_multicomponent(substances, model), T, P)
    end

    throw(ArgumentError("Неизвестная или неподдерживаемая модель: $model"))
end
