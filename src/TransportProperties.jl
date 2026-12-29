module TransportProperties

using Clapeyron    # уравнения состояния, фазовое состояние, объёмы
using SQLite    # база данных SQLite
using DBInterface    # выполнение SQL-запросов
using LsqFit    # нелинейный метод наименьших квадратов
using Dierckx    # сплайн-интерполяция таблиц

# 1. Константы, типы моделей, проверка входных данных
include("core/constants.jl")
include("core/types.jl")
include("core/validation.jl")
include("core/common_formulas.jl")
include("core/collision_integrals.jl")
include("core/thermodynamics.jl")

# 2. База данных и сборка моделей из неё
include("database/connection.jl")
include("database/model_loaders.jl")

# 3. Расчётные модели
include("models/viscosity_liquid.jl")
include("models/viscosity_gas.jl")
include("models/conductivity_liquid.jl")
include("models/conductivity_gas.jl")
include("models/diffusion_gas.jl")
include("models/diffusion_liquid.jl")
include("models/diffusion_multicomponent.jl")

# 4. Выбор моделей и пользовательский интерфейс
include("model_selection.jl")
include("api.jl")

# Основные функции пакета
export viscosity, thermal_conductivity, diffusion_coefficient, transport_properties

# Уравнения состояния из Clapeyron (их можно передавать в аргумент `eos = ...`)
export PR, PR78, SRK, RK, vdW, VTPR, PSRK, PCSAFT, sPCSAFT, CPA, IAPWS95, GERG2008

# Модели (их можно передавать в аргумент `model = ...`)
export Andrade, DIPPR, PPDSLiquidViscosity, Arrhenius,
    ChapmanEnskogViscosity, PPDSGasViscosity, Lucas, LucasHighPressure, Wilke,
    SatoRiedel, Missenard, PPDSLiquidConductivity, Li,
    ChapmanEnskogConductivity, PPDSGasConductivity, StielThodos, Wassiljewa,
    ChapmanEnskogDiffusion, Fuller, TynCalus, Vignes, MaxwellStefanGas, MaxwellStefanLiquid

end    # module
