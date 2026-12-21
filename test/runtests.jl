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
        @test TP.read_dipole("Methane") == 0.0    # в БД нет диполя → 0
        @test_throws ArgumentError TP.substance_id("NoSuchSubstance")
        @test_throws TP.MissingDataError TP.read_numbers(TP.BASIC_PROPERTIES, ["σ₀"], "Methane")

        T, η = TP.read_viscosity_table("Water")
        @test length(T) == length(η) >= 4    # пустые ячейки пропускаются
        @test all(T .>= 223.15 - 1e-6)    # столбцы таблицы начинаются с -50 °C
        @test relative_error(η[findfirst(t -> isapprox(t, 293.15), T)], 1.0e-3) < 0.02    # мПа·с → Па·с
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

        # Через базу данных эти модели недоступны: в ней нет σ₀ и ε
        @test_throws TP.MissingDataError viscosity("Methane", 298.15, P_ATM; model=ChapmanEnskogViscosity)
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
            @test relative_error(TP.compute_viscosity(model, 293.15, P_ATM), 6.98e-3) < 0.10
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
        @test_throws ArgumentError diffusion_coefficient(["methane", "ethane", "propane"], 300.0, P_ATM, [0.2, 0.3, 0.5])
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
