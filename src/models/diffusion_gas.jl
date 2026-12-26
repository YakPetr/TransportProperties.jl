# ==============================================================================
# Диффузия в газах
# ==============================================================================

# Для газовых моделей и модели Тына — Калуса достаточно T и P;
# модель Виньеса переопределяет метод и использует состав и уравнение состояния.
compute_diffusion(model::DiffusionModel, T, P, x, eos) = compute_diffusion(model, T, P)

# --- Чепмен — Энског: D₁₂ = 3/(8n) · √(kB·T/(2π·m₁₂)) · f / (σ₁₂²·Ω(1,1)*) ---

"Коэффициент диффузии газа [м²/с] по теории Чепмена — Энскога при `T` [К] и `P` [Па]."
function compute_diffusion(model::ChapmanEnskogDiffusion, T, P)
    n = P / (BOLTZMANN * T)    # число молекул в единице объёма, 1/м³
    m = model.M .* 1e-3 ./ AVOGADRO    # массы молекул, кг
    m12 = m[1] * m[2] / (m[1] + m[2])    # приведённая масса пары, кг

    σ12 = 0.5 * (model.σ[1] + model.σ[2]) * ANGSTROM    # диаметр столкновения пары, м
    ε12 = sqrt(model.ε[1] * model.ε[2])    # глубина потенциальной ямы пары, К
    Tr = T / ε12    # приведённая температура

    δ1 = reduced_dipole(model.μ[1], model.ε[1], model.σ[1])
    δ2 = reduced_dipole(model.μ[2], model.ε[2], model.σ[2])
    δ12 = sqrt(δ1 * δ2)    # приведённый дипольный момент пары

    f = 1 + (6 * c_star(Tr, δ12) - 5)^2 / (8 * (2 * a_star(Tr, δ12) + 5))    # поправка третьего приближения
    return 3 / (8 * n) * sqrt(BOLTZMANN * T / (2 * π * m12)) * f / (σ12^2 * omega_11(Tr, δ12))
end

# --- Фуллер ---

const SUBSCRIPT_DIGITS = Dict(    # подстрочные цифры формул → обычные цифры
    '₀' => '0', '₁' => '1', '₂' => '2', '₃' => '3', '₄' => '4',
    '₅' => '5', '₆' => '6', '₇' => '7', '₈' => '8', '₉' => '9',
)

const SIMPLE_MOLECULE_VOLUMES = Dict{String,Float64}(    # диффузионные объёмы простых молекул, см³/моль
    "He" => 2.67, "Ne" => 5.98, "Ar" => 16.2, "Kr" => 24.5, "Xe" => 32.7,
    "H2" => 6.12, "D2" => 6.84, "N2" => 18.5, "O2" => 16.3, "Air" => 19.7,
    "CO" => 18.0, "CO2" => 26.9, "N2O" => 35.9, "NH3" => 20.7, "H2O" => 13.1,
    "SF6" => 71.3, "Cl2" => 38.4, "Br2" => 69.0, "SO2" => 41.8,
)

const ATOM_VOLUMES = Dict{String,Float64}(    # атомные вклады в диффузионный объём, см³/моль
    "C" => 15.9, "H" => 2.31, "O" => 6.11, "N" => 4.54, "F" => 14.7,
    "Cl" => 21.0, "Br" => 21.9, "I" => 29.8, "S" => 22.9,
)

"""
Диффузионный объём молекулы [см³/моль] по химической формуле `formula`
(поддерживаются обычные цифры `"H2O"` и подстрочные `"H₂O"`).
Поправка на ароматические и гетероциклические кольца не учитывается.
"""
function diffusion_volume(formula)
    text = strip(String(formula))
    text = join([get(SUBSCRIPT_DIGITS, c, c) for c in text])

    if haskey(SIMPLE_MOLECULE_VOLUMES, text)
        return SIMPLE_MOLECULE_VOLUMES[text]
    end

    total = 0.0
    parsed = ""    # часть формулы, которую удалось разобрать
    for match in eachmatch(r"([A-Z][a-z]?)(\d*)", text)
        element = match.captures[1]
        count = isempty(match.captures[2]) ? 1 : parse(Int, match.captures[2])

        if !haskey(ATOM_VOLUMES, element)
            throw(MissingDataError("Элемент «$element» из формулы «$formula» отсутствует в таблице диффузионных объёмов."))
        end
        total += ATOM_VOLUMES[element] * count
        parsed *= match.match
    end

    if isempty(parsed) || parsed != text
        throw(MissingDataError("Не удалось разобрать химическую формулу «$formula»."))
    end
    return total
end

"Коэффициент диффузии газа [м²/с] по методу Фуллера при `T` [К] и `P` [Па]."
function compute_diffusion(model::Fuller, T, P)
    P_bar = P / BAR
    M1, M2 = model.M    # молярные массы, г/моль
    V1, V2 = model.volumes    # диффузионные объёмы, см³/моль

    D_cm2_s = 0.00143 * T^1.75 * sqrt(1 / M1 + 1 / M2) / (P_bar * sqrt(2.0) * (V1^(1 / 3) + V2^(1 / 3))^2)
    return D_cm2_s * 1e-4    # см²/с → м²/с
end
