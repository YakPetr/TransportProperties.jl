# ==============================================================================
# Типы расчётных моделей транспортных свойств
#
# Единицы измерения полей указаны в комментариях рядом с каждым полем.
# Все параметры чистых веществ хранятся в тех единицах, в которых их требует
# соответствующее уравнение (например, Pc — в барах, M — в г/моль).
# ==============================================================================

abstract type TransportModel end
abstract type ViscosityModel <: TransportModel end
abstract type ConductivityModel <: TransportModel end
abstract type DiffusionModel <: TransportModel end

# Модели чистых веществ (их используют смеси и автовыбор моделей)
abstract type PureViscosity <: ViscosityModel end
abstract type LiquidViscosity <: PureViscosity end
abstract type GasViscosity <: PureViscosity end
abstract type PureConductivity <: ConductivityModel end
abstract type LiquidConductivity <: PureConductivity end
abstract type GasConductivity <: PureConductivity end
abstract type MultiComponentDiffusion <: DiffusionModel end    # диффузия в смесях из 3 и более компонентов

# ------------------------------------------------------------------------------
# Динамическая вязкость
# ------------------------------------------------------------------------------

struct Andrade <: LiquidViscosity
    A::Float64    # эмпирические коэффициенты
    B::Float64   
    C::Float64    
end

struct DIPPR <: LiquidViscosity
    C1::Float64    # эмпирические коэффициенты
    C2::Float64
    C3::Float64
    C4::Float64
    C5::Float64
end

struct PPDSLiquidViscosity <: LiquidViscosity
    A::Float64    # эмпирические коэффициенты
    B::Float64
    C::Float64   
    D::Float64   
    E::Float64   
end

struct Arrhenius <: ViscosityModel
    models::Vector{PureViscosity}    # вязкость компонентов (жидкость или сверхкритический флюид)
end

struct ChapmanEnskogViscosity <: GasViscosity
    σ::Float64    # диаметр столкновения, Å
    ε::Float64    # глубина потенциальной ямы ε/kB, К
    μ::Float64    # дипольный момент, Д
    M::Float64    # молярная масса, г/моль
end

struct PPDSGasViscosity <: GasViscosity
    A::Float64    # эмпирические коэффициенты
    B::Float64
    C::Float64
    D::Float64
    E::Float64
end

struct Lucas <: GasViscosity
    Tc::Float64    # критическая температура, К
    Pc::Float64    # критическое давление, бар
    M::Float64    # молярная масса, г/моль
    μ::Float64    # дипольный момент, Д
    ρc::Float64    # критическая плотность, кг/м³
end

struct LucasHighPressure <: GasViscosity
    base::Lucas    # параметры вещества и расчёт разреженного газа
end

struct Wilke <: ViscosityModel
    models::Vector{GasViscosity}    # модели вязкости чистых газов
    M::Vector{Float64}    # молярные массы компонентов, г/моль
end

# ------------------------------------------------------------------------------
# Теплопроводность
# ------------------------------------------------------------------------------

struct SatoRiedel <: LiquidConductivity
    Tc::Float64    # критическая температура, К
    Tb::Float64    # нормальная температура кипения, К
    M::Float64    # молярная масса, г/моль
end

struct Missenard <: LiquidConductivity
    saturated::SatoRiedel    # теплопроводность на линии насыщения
    Pc::Float64    # критическое давление, бар
end

struct PPDSLiquidConductivity <: LiquidConductivity
    A::Float64    # эмпирические коэффициенты
    B::Float64
    C::Float64
    D::Float64
    E::Float64
end

struct Li <: ConductivityModel
    substances::Vector{String}    # названия компонентов смеси
    models::Vector{PureConductivity}    # теплопроводность компонентов (жидкость или сверхкритический флюид)
end

struct ChapmanEnskogConductivity <: GasConductivity
    σ::Float64    # диаметр столкновения, Å
    ε::Float64    # глубина потенциальной ямы ε/kB, К
    μ::Float64    # дипольный момент, Д
    M::Float64    # молярная масса, г/моль
end

struct PPDSGasConductivity <: GasConductivity
    A::Float64    # эмпирические коэффициенты
    B::Float64
    C::Float64
    D::Float64
    E::Float64
end

struct StielThodos <: GasConductivity
    substance::String    # название вещества
    Tc::Float64    # критическая температура, К
    Pc::Float64    # критическое давление, бар
    ρc::Float64    # критическая плотность, кг/м³
    M::Float64    # молярная масса, г/моль
    low_pressure::GasConductivity    # модель разреженного газа
end

struct Wassiljewa <: ConductivityModel
    conductivity_models::Vector{GasConductivity}    # теплопроводность чистых газов
    viscosity_models::Vector{GasViscosity}    # вязкость чистых газов
    M::Vector{Float64}    # молярные массы компонентов, г/моль
end

# ------------------------------------------------------------------------------
# Коэффициент диффузии
# ------------------------------------------------------------------------------

struct ChapmanEnskogDiffusion <: DiffusionModel
    σ::Vector{Float64}    # диаметры столкновения двух компонентов, Å
    ε::Vector{Float64}    # глубины потенциальной ямы ε/kB, К
    μ::Vector{Float64}    # дипольные моменты, Д
    M::Vector{Float64}    # молярные массы, г/моль
end

struct Fuller <: DiffusionModel
    M::Vector{Float64}    # молярные массы двух компонентов, г/моль
    volumes::Vector{Float64}    # диффузионные объёмы, см³/моль
end

struct TynCalus <: DiffusionModel
    substances::Vector{String}    # [растворённое вещество, растворитель]
    Tc::Vector{Float64}    # критические температуры, К
    Tb::Vector{Float64}    # нормальные температуры кипения, К
    tension::Matrix{Float64}    # коэффициенты поверхностного натяжения A…E (строка на компонент)
    solvent_viscosity::PureViscosity    # вязкость растворителя
end

struct Vignes <: DiffusionModel
    substances::Vector{String}    # названия двух компонентов
    solute_1::TynCalus    # предельная диффузия компонента 1 в компоненте 2
    solute_2::TynCalus    # предельная диффузия компонента 2 в компоненте 1
end

struct MaxwellStefanGas <: MultiComponentDiffusion
    substances::Vector{String}    # названия компонентов
    pair_models::Dict{Tuple{Int,Int},DiffusionModel}    # бинарные модели для пар (i, j), i < j
end

struct MaxwellStefanLiquid <: MultiComponentDiffusion
    substances::Vector{String}    # названия компонентов
    infinite_dilution::Dict{Tuple{Int,Int},TynCalus}    # (i, j): компонент i бесконечно разбавлен в j
end
