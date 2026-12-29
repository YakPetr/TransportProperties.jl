using Test
using Clapeyron
using TransportProperties

const TP = TransportProperties    # доступ к внутренним функциям пакета
const P_ATM = 101325.0    # нормальное давление, Па

"Относительное отклонение `value` от `reference`."
relative_error(value, reference) = abs(value - reference) / abs(reference)

@testset "TransportProperties" begin

    # --------------------------------------------------------------------------
    @testset "Данные БД и перевод единиц" begin
        @test TP.read_boiling_point("Water") ≈ 373.15 atol = 0.01    # в БД хранится в °C
        @test TP.read_boiling_point("Methane") < 120.0
        @test TP.read_dipole("Methane") == 0.0    # в БД указан нулевой диполь
        @test TP.read_dipole("n-Heptane") == 0.0    # диполь не указан → принимается 0
        @test TP.read_dipole("Water") ≈ 1.857
        @test_throws ArgumentError TP.substance_id("NoSuchSubstance")
        @test_throws TP.MissingDataError TP.read_numbers(TP.BASIC_PROPERTIES, ["σ₀"], "Toluene")    # нет σ₀

        # Разбор ячеек: числа, текст с десятичной запятой, пустые значения
        @test TP.cell_number(2) === 2.0
        @test TP.cell_number("1,05") === 1.05
        @test TP.cell_number("") === nothing
        @test TP.cell_number(missing) === nothing

        T, η = TP.read_viscosity_table("Water")
        @test length(T) == length(η) >= 4    # пустые ячейки пропускаются
        @test all(T .>= 223.15 - 1e-6)    # столбцы таблицы начинаются с -50 °C
        @test relative_error(η[findfirst(t -> isapprox(t, 293.15), T)], 1.0e-3) < 0.02    # мПа·с → Па·с

        # В ячейке η(-50) у йодбензола стоит пустая строка: точка пропускается
        T_iodobenzene, _ = TP.read_viscosity_table("Iodobenzene")
        @test all(T_iodobenzene .> 223.15 + 1.0)

        # У бензилового спирта в η(100) записано «1,05»: десятичная запятая разбирается
        T_benzyl, η_benzyl = TP.read_viscosity_table("Benzylalcohol")
        @test η_benzyl[findfirst(t -> isapprox(t, 373.15), T_benzyl)] ≈ 1.05e-3
    end

    # --------------------------------------------------------------------------
    @testset "Таблицы интегралов столкновений" begin
        neufeld_22(T) = 1.16145 * T^-0.14874 + 0.52487 * exp(-0.77320 * T) + 2.16178 * exp(-2.43787 * T)
        neufeld_11(T) = 1.06036 * T^-0.15610 + 0.19300 * exp(-0.47635 * T) + 1.03587 * exp(-1.52996 * T) + 1.76474 * exp(-3.89411 * T)

        for Tr in (0.5, 1.0, 2.0, 5.0, 10.0, 50.0)
            @test relative_error(TP.omega_22(Tr, 0.0), neufeld_22(Tr)) < 0.01
            @test relative_error(TP.omega_11(Tr, 0.0), neufeld_11(Tr)) < 0.01
        end
        @test TP.omega_22(1.0, 0.0) ≈ 1.5929 atol = 1e-4
        @test TP.omega_22(1000.0, 0.0) == TP.omega_22(100.0, 0.0)    # за границей таблицы — граничное значение
    end

    # --------------------------------------------------------------------------
    @testset "Формулы Чепмена — Энскога (аргон)" begin
        # Параметры аргона: σ = 3.542 Å, ε/kB = 93.3 К, M = 39.948 г/моль
        @test relative_error(TP.compute_viscosity(ChapmanEnskogViscosity(3.542, 93.3, 0.0, 39.948), 300.0, P_ATM), 2.27e-5) < 0.03
        @test relative_error(TP.compute_conductivity(ChapmanEnskogConductivity(3.542, 93.3, 0.0, 39.948), 300.0, P_ATM), 0.0178) < 0.03
        argon_pair = ChapmanEnskogDiffusion([3.542, 3.542], [93.3, 93.3], [0.0, 0.0], [39.948, 39.948])
        @test relative_error(TP.compute_diffusion(argon_pair, 300.0, P_ATM), 1.8e-5) < 0.05

        # Параметры из БД: для метана есть σ₀ и ε, для толуола — нет
        @test relative_error(viscosity("Methane", 298.15, P_ATM; model=ChapmanEnskogViscosity), 1.11e-5) < 0.03
        @test_throws TP.MissingDataError viscosity("Toluene", 298.15, P_ATM; model=ChapmanEnskogViscosity)

        # σ₀ и ε из БД уже включают влияние диполя, поэтому диполь в модель не передаётся
        @test TP.load_chapman_enskog_viscosity("Water").μ == 0.0
        @test relative_error(viscosity("Water", 400.0, P_ATM; model=ChapmanEnskogViscosity), 1.33e-5) < 0.12
        # Метод Лукаса использует дипольный момент из БД: для пара воды он точен
        @test relative_error(viscosity("Water", 400.0, P_ATM; model=Lucas), 1.33e-5) < 0.10
    end

    # --------------------------------------------------------------------------
    @testset "Вязкость" begin
        @testset "Чистые жидкости" begin
            η_auto = viscosity("Water", 293.15, P_ATM)
            @test relative_error(η_auto, 1.002e-3) < 0.02
            for model in (PPDSLiquidViscosity, DIPPR, Andrade)
                @test relative_error(viscosity("Water", 293.15, P_ATM; model=model), 1.002e-3) < 0.05
            end
            @test relative_error(viscosity("Ethanol", 293.15, P_ATM), 1.2e-3) < 0.05
        end

        @testset "Подбор коэффициентов Андраде" begin
            T = collect(250.0:25.0:450.0)
            η = exp.(-5.0 .+ 1500.0 ./ T .+ 0.3 .* log.(T))
            fitted = TP.fit_andrade(T, η)
            @test fitted.A ≈ -5.0 atol = 1e-6
            @test fitted.B ≈ 1500.0 atol = 1e-6
            @test fitted.C ≈ 0.3 atol = 1e-8

            # Этиленгликоль: прежний подбор в пространстве η давал ошибку около 100 %
            model = TP.load_andrade("Ethyleneglycol")
            @test relative_error(TP.compute_viscosity(model, 293.15, P_ATM), 2.12e-2) < 0.05
        end

        @testset "Газы" begin
            @test relative_error(viscosity("Methane", 298.15, P_ATM), 1.11e-5) < 0.03
            @test relative_error(viscosity("Methane", 298.15, P_ATM; eos=SRK, model=Lucas), 1.11e-5) < 0.03

            # Давление повышает вязкость газа; при 1 атм метод для высокого давления
            # совпадает с методом для разреженного газа
            η_low = viscosity("Methane", 298.15, P_ATM; model=Lucas)
            η_one_atm = viscosity("Methane", 298.15, P_ATM; model=LucasHighPressure)
            η_50_bar = viscosity("Methane", 298.15, 5e6)
            @test relative_error(η_one_atm, η_low) < 0.02
            @test 1.0 < η_50_bar / η_low < 1.3
            @test viscosity("Methane", 150.0, 5e5) > 0    # ветка Tr < 1
        end

        @testset "Смеси" begin
            η_liquid = viscosity(["benzene", "n-hexane"], 298.15, P_ATM, [0.4, 0.6])
            @test 3.0e-4 < η_liquid < 5.0e-4    # между вязкостями гексана (3.0e-4) и бензола (6.0e-4)
            η_gas = viscosity(["methane", "ethane"], 300.0, P_ATM, [0.5, 0.5])
            @test relative_error(η_gas, 1.02e-5) < 0.05
            @test viscosity(["methane", "ethane"], 300.0, 3e6, [0.5, 0.5]) > η_gas
        end
    end

    # --------------------------------------------------------------------------
    @testset "Теплопроводность" begin
        @testset "Чистые жидкости" begin
            @test relative_error(thermal_conductivity("Water", 293.15, P_ATM), 0.598) < 0.02
            # Сато — Ридель: температура кипения берётся в кельвинах
            @test relative_error(thermal_conductivity("Benzene", 298.15, P_ATM; model=SatoRiedel), 0.141) < 0.05
            # Миссенард: давление увеличивает теплопроводность
            λ_low = thermal_conductivity("Benzene", 298.15, P_ATM; model=SatoRiedel)
            @test thermal_conductivity("Benzene", 298.15, 5e6) > λ_low
            @test_throws DomainError thermal_conductivity("Benzene", 600.0, P_ATM; model=SatoRiedel)
        end

        @testset "Газы" begin
            λ_low = thermal_conductivity("Methane", 298.15, P_ATM)
            @test relative_error(λ_low, 0.0343) < 0.03
            @test 1.0 < thermal_conductivity("Methane", 298.15, 5e6) / λ_low < 1.5
        end

        @testset "Смеси" begin
            λ_liquid = thermal_conductivity(["benzene", "n-hexane"], 298.15, P_ATM, [0.4, 0.6])
            @test 0.11 < λ_liquid < 0.15    # между значениями для гексана и бензола
            λ_gas = thermal_conductivity(["methane", "ethane"], 300.0, P_ATM, [0.5, 0.5])
            @test 0.021 < λ_gas < 0.034    # между значениями для этана и метана
        end
    end

    # --------------------------------------------------------------------------
    @testset "Диффузия" begin
        @testset "Диффузионные объёмы Фуллера" begin
            @test TP.diffusion_volume("CH₄") ≈ 15.9 + 4 * 2.31
            @test TP.diffusion_volume("CCl4") ≈ 15.9 + 4 * 21.0    # хлор: 21.0 (раньше было 2.1)
            @test TP.diffusion_volume("H₂O") == 13.1    # простая молекула из таблицы
            @test_throws TP.MissingDataError TP.diffusion_volume("SiH₄")
        end

        @testset "Газы" begin
            @test relative_error(diffusion_coefficient("Methane", 298.15, P_ATM), 2.2e-5) < 0.05    # самодиффузия
            @test relative_error(diffusion_coefficient(["Water", "Air"], 298.15, P_ATM; model=Fuller), 2.6e-5) < 0.06
            @test relative_error(diffusion_coefficient(["methane", "ethane"], 298.15, P_ATM), 1.5e-5) < 0.10
            # Диффузия обратно пропорциональна давлению
            @test diffusion_coefficient("Methane", 298.15, 2 * P_ATM) ≈ diffusion_coefficient("Methane", 298.15, P_ATM) / 2
        end

        @testset "Жидкости" begin
            D_ethanol = diffusion_coefficient(["ethanol", "water"], 298.15, P_ATM)
            @test relative_error(D_ethanol, 1.24e-9) < 0.10

            # Виньес: результат лежит между пределами бесконечного разбавления
            pair = ["benzene", "n-hexane"]
            D_12 = diffusion_coefficient(pair, 298.15, P_ATM, [0.0, 1.0])
            D_21 = diffusion_coefficient(pair, 298.15, P_ATM, [1.0, 0.0])
            D_mix = diffusion_coefficient(pair, 298.15, P_ATM, [0.4, 0.6])
            @test 0.7 * min(D_12, D_21) < D_mix < 1.1 * max(D_12, D_21)
            @test D_12 ≈ diffusion_coefficient(pair, 298.15, P_ATM)    # x не задан — бесконечное разбавление
        end
    end

    # --------------------------------------------------------------------------
    @testset "transport_properties" begin
        water = transport_properties("Water", 293.15, P_ATM)
        @test water.η ≈ viscosity("Water", 293.15, P_ATM)
        @test water.λ ≈ thermal_conductivity("Water", 293.15, P_ATM)
        @test water.D === nothing    # для чистой жидкости диффузия не определена

        methane = transport_properties("Methane", 298.15, P_ATM)
        @test methane.η > 0 && methane.λ > 0 && methane.D > 0

        mixture = transport_properties(["methane", "ethane"], 300.0, P_ATM, [0.5, 0.5])
        @test mixture.η > 0 && mixture.λ > 0 && mixture.D > 0
    end

    # --------------------------------------------------------------------------
    @testset "Смеси с компонентами выше критической температуры" begin
        substances = ["methane", "ethane", "water"]
        x = [0.5, 0.1, 0.4]
        P = 20004325    # целые T и P допустимы

        # Метан при 298 К выше Tc: его вязкость берётся как у сверхкритического флюида
        @test TP.load_liquid_component_viscosity("Methane", 298.0, 2.0e7) isa LucasHighPressure
        @test TP.load_liquid_component_viscosity("Methane", 298.0, P_ATM) isa PPDSGasViscosity
        @test TP.load_liquid_component_viscosity("Water", 298.0, 2.0e7) isa PPDSLiquidViscosity
        @test TP.load_liquid_component_conductivity("Methane", 298.0, 2.0e7) isa StielThodos
        @test TP.load_liquid_component_conductivity("Water", 298.0, 2.0e7) isa Missenard

        # Вязкость: исходный случай, на котором раньше возникал DomainError
        η = viscosity(substances, 298, P, x)
        @test 1e-5 < η < 1e-3
        models = TP.load_arrhenius(substances, 298.0, 2.0004325e7).models
        η_pure = [TP.compute_viscosity(m, 298.0, 2.0004325e7) for m in models]
        @test η ≈ exp(sum(x .* log.(η_pure)))    # правило Аррениуса по компонентам

        # Теплопроводность и диффузия той же смеси
        λ = thermal_conductivity(substances, 298, P, x)
        @test 0.02 < λ < 0.5
        D = diffusion_coefficient(substances, 298, P, x)
        @test all(D.matrix[i, j] > 0 for i in 1:3 for j in 1:3 if i != j) && all(D.effective .> 0)

        # То же при давлении 1 атм
        @test viscosity(substances, 298.0, P_ATM, x) > 0
        @test thermal_conductivity(substances, 298.0, P_ATM, x) > 0

        # Растворённый газ в воде: предельная диффузия метана в воде ≈ 1.8e-9 м²/с
        @test 1.0e-9 < diffusion_coefficient(["methane", "water"], 298.15, 5e6) < 3.0e-9
        @test_throws TP.MissingDataError diffusion_coefficient(["carbondioxide", "water"], 298.15, 5e6)    # нет Tb
    end

    # --------------------------------------------------------------------------
    @testset "Область применимости уравнений" begin
        # PPDS-вязкость жидкости имеет верхнюю границу C < Tc: выше неё берётся следующая модель
        substance = "1,1,1-Trichloroethane"
        @test TP.load_ppds_liquid_viscosity(substance).C < 450.0 < TP.critical_temperature(substance)
        @test TP.load_best_liquid_viscosity(substance, 300.0, P_ATM) isa PPDSLiquidViscosity
        @test TP.load_best_liquid_viscosity(substance, 450.0, P_ATM) isa Union{DIPPR,Andrade}
        @test_throws TP.MissingDataError TP.load_best_liquid_viscosity(substance, 550.0, P_ATM)    # выше Tc

        # Жидкость существует примерно при T > 0.25·Tc: температура в °C вместо К даёт понятную ошибку,
        # а не бессмысленное число от экстраполяции
        @test_throws TP.MissingDataError viscosity("Water", 20.0, P_ATM)
        @test_throws TP.MissingDataError thermal_conductivity("Water", 20.0, P_ATM)

        # Полиномы PPDS вне области применимости дают неположительные значения → ошибка
        @test_throws DomainError TP.compute_viscosity(TP.load_ppds_gas_viscosity("Hydrogenfluoride"), 150.0, P_ATM)
        @test_throws DomainError TP.compute_conductivity(TP.load_ppds_gas_conductivity("1,2,3-Trimethylbenzene"), 120.0, P_ATM)
        @test_throws DomainError TP.compute_conductivity(TP.load_ppds_liquid_conductivity("Cyanogen"), 450.0, P_ATM)

        # Целые T и P дают тот же результат, что и вещественные
        @test viscosity("Water", 293, 101325) ≈ viscosity("Water", 293.0, 101325.0)
    end

    # --------------------------------------------------------------------------
    @testset "Многокомпонентная диффузия" begin
        @testset "Газ" begin
            substances = ["methane", "ethane", "propane"]
            x = [0.5, 0.3, 0.2]
            D = diffusion_coefficient(substances, 300.0, P_ATM, x)

            @test keys(D) == (:matrix, :effective)
            @test size(D.matrix) == (3, 3) && length(D.effective) == 3
            @test all(isnan, [D.matrix[i, i] for i in 1:3])    # диагональ не определена
            @test all(D.matrix[i, j] > 0 && D.matrix[i, j] == D.matrix[j, i] for i in 1:3 for j in 1:3 if i != j)

            # Парные коэффициенты совпадают с бинарными расчётами
            @test D.matrix[1, 2] ≈ diffusion_coefficient(["methane", "ethane"], 300.0, P_ATM)
            @test D.matrix[2, 3] ≈ diffusion_coefficient(["ethane", "propane"], 300.0, P_ATM)

            # Правило Уилка — Фэрбенкса
            @test D.effective[1] ≈ (1 - x[1]) / (x[2] / D.matrix[1, 2] + x[3] / D.matrix[1, 3])
            @test D.effective[3] ≈ (1 - x[3]) / (x[1] / D.matrix[3, 1] + x[2] / D.matrix[3, 2])

            # Давление в газе: все коэффициенты обратно пропорциональны P
            D_double = diffusion_coefficient(substances, 300.0, 2 * P_ATM, x)
            @test D_double.matrix[1, 2] ≈ D.matrix[1, 2] / 2
            @test D_double.effective ≈ D.effective ./ 2

            # Явный выбор модели и ошибки
            @test diffusion_coefficient(substances, 300.0, P_ATM, x; model=MaxwellStefanGas).effective ≈ D.effective
            @test_throws ArgumentError diffusion_coefficient(substances, 300.0, P_ATM; model=MaxwellStefanGas)
            @test_throws ArgumentError diffusion_coefficient(substances, 300.0, P_ATM, x; model=Fuller)
        end

        @testset "Жидкость" begin
            substances = ["benzene", "n-hexane", "ethanol"]
            x = [0.3, 0.3, 0.4]
            D = diffusion_coefficient(substances, 298.15, P_ATM, x)
            @test all(D.matrix[i, j] > 0 && D.matrix[i, j] == D.matrix[j, i] for i in 1:3 for j in 1:3 if i != j)
            @test all(1e-10 < d < 1e-8 for d in D.effective)

            # Без третьего компонента парный коэффициент равен бинарному уравнению Виньеса без термодинамического фактора
            pair = ["benzene", "n-hexane"]
            D_12 = diffusion_coefficient(pair, 298.15, P_ATM, [0.0, 1.0])    # 1 в 2
            D_21 = diffusion_coefficient(pair, 298.15, P_ATM, [1.0, 0.0])    # 2 в 1
            D_binary = diffusion_coefficient(substances, 298.15, P_ATM, [0.4, 0.6, 0.0])
            @test D_binary.matrix[1, 2] ≈ D_12^0.6 * D_21^0.4

            # Правило Уилка — Фэрбенкса
            @test D.effective[2] ≈ (1 - x[2]) / (x[1] / D.matrix[2, 1] + x[3] / D.matrix[2, 3])
        end

        @testset "Граничные составы" begin
            substances = ["methane", "ethane", "propane"]

            # Почти чистый компонент 1: остальные диффундируют в нём, как в чистом растворителе
            pure = diffusion_coefficient(substances, 300.0, P_ATM, [1.0, 0.0, 0.0])
            @test pure.effective[2] ≈ pure.matrix[2, 1]
            @test pure.effective[3] ≈ pure.matrix[3, 1]
            @test pure.effective[1] ≈ 2 / (1 / pure.matrix[1, 2] + 1 / pure.matrix[1, 3])    # остальные в равных долях
            @test all(isfinite, pure.effective)

            # Следовой компонент: среднее гармоническое по составу остальных
            trace = diffusion_coefficient(substances, 300.0, P_ATM, [1e-12, 0.5, 0.5 - 1e-12])
            @test trace.effective[1] ≈ 1 / (0.5 / trace.matrix[1, 2] + 0.5 / trace.matrix[1, 3]) rtol = 1e-6

            # Функция эффективных коэффициентов напрямую
            matrix = [NaN 2.0 4.0; 2.0 NaN 8.0; 4.0 8.0 NaN]
            @test TP.effective_diffusion(matrix, [0.5, 0.3, 0.2]) ≈ [0.5 / (0.3 / 2 + 0.2 / 4), 0.7 / (0.5 / 2 + 0.2 / 8), 0.8 / (0.5 / 4 + 0.3 / 8)]
        end

        @testset "transport_properties" begin
            result = transport_properties(["methane", "ethane", "propane"], 300.0, P_ATM, [0.5, 0.3, 0.2])
            @test result.η > 0 && result.λ > 0
            @test size(result.D.matrix) == (3, 3) && length(result.D.effective) == 3
        end
    end

    # --------------------------------------------------------------------------
    @testset "Проверка входных данных" begin
        @test_throws ArgumentError viscosity(String[], 300.0, P_ATM)
        @test_throws ArgumentError viscosity("", 300.0, P_ATM)
        @test_throws ArgumentError viscosity(["Water", "water"], 300.0, P_ATM, [0.5, 0.5])    # повтор
        @test_throws DomainError viscosity("Water", -10.0, P_ATM)
        @test_throws DomainError viscosity("Water", 300.0, 0.0)
        @test_throws DomainError viscosity("Water", NaN, P_ATM)
        @test_throws DimensionMismatch viscosity(["benzene", "n-hexane"], 300.0, P_ATM, [1.0])
        @test_throws ArgumentError viscosity(["benzene", "n-hexane"], 300.0, P_ATM, [0.4, 0.4])
        @test_throws DomainError viscosity(["benzene", "n-hexane"], 300.0, P_ATM, [1.5, -0.5])
        @test_throws ArgumentError viscosity(["benzene", "n-hexane"], 300.0, P_ATM)    # для смеси нужен состав
        @test_throws ArgumentError thermal_conductivity(["benzene", "n-hexane"], 300.0, P_ATM)
        @test_throws ArgumentError diffusion_coefficient(["methane", "ethane", "propane"], 300.0, P_ATM)    # нужен состав
        @test_throws ArgumentError diffusion_coefficient("Water", 293.15, P_ATM)    # чистая жидкость
        @test_throws ArgumentError viscosity("NoSuchSubstance", 300.0, P_ATM; eos=PR(["methane"]))
        @test_throws ArgumentError viscosity("Water", 300.0, P_ATM; model=Fuller)    # модель другого свойства
        @test_throws ArgumentError viscosity(["benzene", "n-hexane"], 300.0, P_ATM, [0.5, 0.5]; model=Andrade)
        @test_throws ArgumentError viscosity(["benzene", "n-hexane"], 300.0, P_ATM, [0.5, 0.5]; eos=PR(["benzene"]))
        @test_throws DomainError viscosity("Water", 700.0, P_ATM; model=PPDSLiquidViscosity)    # выше области PPDS
    end

    # --------------------------------------------------------------------------
    @testset "Выбор уравнения состояния и готовых моделей" begin
        @test viscosity("Methane", 298.15, P_ATM; eos=PR) > 0
        @test viscosity("Methane", 298.15, P_ATM; eos=SRK) > 0
        @test viscosity("Methane", 298.15, P_ATM; eos=PR(["methane"])) > 0    # готовый объект EoS

        model = TP.load_andrade("Water")    # готовый объект модели
        @test viscosity("Water", 293.15, P_ATM; model=model) ≈ TP.compute_viscosity(model, 293.15, P_ATM)
    end

end
