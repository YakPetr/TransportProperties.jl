# ==============================================================================
# Проверка входных данных
# ==============================================================================

"""
Проверяет список веществ `substances` (названия должны быть в базе данных), температуру `T` [К],
давление `P` [Па] и мольные доли `x` (если они заданы). При ошибке выбрасывает понятное исключение.
"""
function check_inputs(substances, T, P, x = nothing)
    if isempty(substances)
        throw(ArgumentError("Список веществ `substances` не может быть пустым."))
    end
    if any(s -> isempty(strip(s)), substances)
        throw(ArgumentError("Название вещества не может быть пустой строкой."))
    end
    if !allunique(lowercase.(strip.(substances)))
        throw(ArgumentError("В списке веществ есть повторяющиеся названия."))
    end
    for substance in substances
        substance_id(substance)    # бросает ArgumentError, если вещества нет в базе данных
    end

    if !isfinite(T) || T <= 0
        throw(DomainError(T, "Температура `T` должна быть конечным числом больше 0 К."))
    end
    if !isfinite(P) || P <= 0
        throw(DomainError(P, "Давление `P` должно быть конечным числом больше 0 Па."))
    end

    if x !== nothing
        if length(x) != length(substances)
            throw(DimensionMismatch(
                "Длина вектора мольных долей `x` ($(length(x))) не совпадает с числом веществ ($(length(substances)))."
            ))
        end
        if any(xi -> !isfinite(xi) || xi < 0, x)
            throw(DomainError(x, "Все мольные доли в `x` должны быть неотрицательными конечными числами."))
        end
        if !isapprox(sum(x), 1.0; atol = 1e-3)
            throw(ArgumentError("Сумма мольных долей `x` должна быть равна 1.0 (получено: $(sum(x)))."))
        end
    end

    return nothing
end

"""
Возвращает мольные доли в виде `Vector{Float64}` с суммой ровно 1.
Для чистого вещества без `x` возвращает `[1.0]`, для смеси без `x` — `nothing`.
"""
function prepare_composition(substances, x)
    if x === nothing
        return length(substances) == 1 ? [1.0] : nothing
    end
    y = Float64.(x)
    return y ./ sum(y)
end

"Бросает ошибку, если для смеси не заданы мольные доли `x`."
function require_composition(substances, x)
    if x === nothing
        throw(ArgumentError("Для смеси нужно задать вектор мольных долей `x`."))
    end
    return nothing
end
