# ==============================================================================
# Формулы, общие для нескольких моделей
# ==============================================================================

"Критический коэффициент сжимаемости по `Pc` [бар], `M` [г/моль], `ρc` [кг/м³] и `Tc` [К]."
function critical_compressibility(Pc, M, ρc, Tc)
    return (Pc * BAR) * (M * 1e-3) / (ρc * GAS_CONSTANT * Tc)
end

"Коэффициент взаимодействия компонентов `i` и `j` в смеси газов по вязкостям `η` и молярным массам `M`."
function wilke_factor(η_i, η_j, M_i, M_j)
    return (1 + sqrt(η_i / η_j) * (M_j / M_i)^(1 / 4))^2 / sqrt(8 * (1 + M_i / M_j))
end

"""
Свойство газовой смеси: `Σᵢ yᵢ·valueᵢ / Σⱼ yⱼ·Fᵢⱼ`, где `value` — свойство чистых газов
(вязкость или теплопроводность), `η` — вязкости чистых газов [Па·с], `M` — молярные массы [г/моль].
"""
function gas_mixture_property(value, η, M, y)
    n = length(y)
    total = 0.0
    for i in 1:n
        denominator = 0.0
        for j in 1:n
            denominator += y[j] * wilke_factor(η[i], η[j], M[i], M[j])
        end
        total += y[i] * value[i] / denominator
    end
    return total
end
