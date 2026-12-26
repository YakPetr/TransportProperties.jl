# ==============================================================================
# Диффузия в смесях из трёх и более компонентов
#
# Результат — именованный кортеж `(matrix, effective)`:
#   matrix    — симметричная матрица парных коэффициентов Максвелла — Стефана Dᵢⱼ [м²/с];
#               диагональ не определена и заполнена `NaN`;
#   effective — эффективные коэффициенты диффузии компонентов в смеси Dᵢ,mix [м²/с].
# ==============================================================================

"""
Эффективные коэффициенты диффузии по правилу Уилка — Фэрбенкса:
`Dᵢ,mix = (1 − xᵢ) / Σⱼ≠ᵢ (xⱼ / Dᵢⱼ)`.

Формула вычисляется через доли остальных компонентов `wⱼ = xⱼ / (1 − xᵢ)`, поэтому
она устойчива при `xᵢ → 1`. Если остальных компонентов нет совсем (`xᵢ = 1`),
они принимаются в равных долях. Для следового компонента (`xᵢ → 0`) получается среднее
гармоническое по составу остальных компонентов.
"""
function effective_diffusion(matrix, x)
    n = length(x)
    effective = zeros(n)

    for i in 1:n
        others = 0.0    # суммарная доля остальных компонентов
        for j in 1:n
            if j != i
                others += x[j]
            end
        end

        inverse_sum = 0.0    # Σ wⱼ / Dᵢⱼ
        for j in 1:n
            if j == i
                continue
            end
            weight = others > 1e-12 ? x[j] / others : 1.0 / (n - 1)
            inverse_sum += weight / matrix[i, j]
        end
        effective[i] = 1.0 / inverse_sum
    end

    return effective
end

# --- Газ: парные коэффициенты не зависят от состава ---

"Многокомпонентная диффузия в газе [м²/с] при `T` [К], `P` [Па] и мольных долях `x`."
function compute_diffusion(model::MaxwellStefanGas, T, P, x, eos)
    n = length(model.substances)
    matrix = fill(NaN, n, n)

    for i in 1:(n-1)
        for j in (i+1):n
            D = compute_diffusion(model.pair_models[(i, j)], T, P)
            matrix[i, j] = D
            matrix[j, i] = D
        end
    end

    return (matrix=matrix, effective=effective_diffusion(matrix, x))
end

# --- Жидкость: обобщённое уравнение Виньеса ---

"""
Многокомпонентная диффузия в жидкости [м²/с] при `T` [К], `P` [Па] и мольных долях `x`.

Парный коэффициент Максвелла — Стефана рассчитывается по предельным значениям
(компонент i бесконечно разбавлен в j и наоборот):
`Dᵢⱼ = (Dᵢⱼ∞)^((1 + xⱼ − xᵢ)/2) · (Dⱼᵢ∞)^((1 + xᵢ − xⱼ)/2)`.
Для бинарной смеси он совпадает с уравнением Виньеса без термодинамического фактора.
Предельные значения считаются по модели Тына — Калуса.
"""
function compute_diffusion(model::MaxwellStefanLiquid, T, P, x, eos)
    n = length(model.substances)

    D_infinite = fill(NaN, n, n)    # D_infinite[i, j]: i бесконечно разбавлен в j
    for i in 1:n
        for j in 1:n
            if i != j
                D_infinite[i, j] = compute_diffusion(model.infinite_dilution[(i, j)], T, P)
            end
        end
    end

    matrix = fill(NaN, n, n)
    for i in 1:(n-1)
        for j in (i+1):n
            exponent_ij = (1.0 + x[j] - x[i]) / 2
            exponent_ji = (1.0 + x[i] - x[j]) / 2
            D = D_infinite[i, j]^exponent_ij * D_infinite[j, i]^exponent_ji
            matrix[i, j] = D
            matrix[j, i] = D
        end
    end

    return (matrix=matrix, effective=effective_diffusion(matrix, x))
end
