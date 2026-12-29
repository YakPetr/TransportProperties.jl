# TransportProperties

Пакет на языке Julia для расчёта транспортных свойств - динамической вязкости, теплопроводности и коэффициента диффузии - чистых веществ и смесей (в том числе из трех и более компонентов) в жидкой и газовой фазах.

Пакет сам определяет фазу через [Clapeyron.jl](https://clapeyronthermo.github.io/Clapeyron.jl/dev/), выбирает подходящую модель и берет параметры веществ из встроенной базы данных SQLite (275 веществ). Все величины - в системе СИ.

## Установка

### Способ 1. Через GitHub (по URL репозитория)

```julia
julia> ]        # переход в режим Pkg
(@v1.x) pkg> add https://github.com/YakPetr/TransportProperties.jl
(@v1.x) pkg>    # Backspace - возврат в julia>

julia> using TransportProperties
```

### Способ 2. Через локальную копию репозитория

Скачайте репозиторий и запустите Julia из его каталога:

```bash
git clone https://github.com/YakPetr/TransportProperties.jl.git
cd TransportProperties.jl
julia
```

Активируйте окружение проекта и установите зависимости:

```julia
julia> ]                                  # переход в режим Pkg
(@v1.x) pkg> activate .                   # включить окружение проекта из текущего каталога
(TransportProperties) pkg> instantiate    # скачать и собрать зависимости (один раз)
(TransportProperties) pkg>                # Backspace - возврат в julia>

julia> using TransportProperties
```

## Быстрый старт

```julia
using TransportProperties

viscosity("Water", 293.15, 101325.0)                  # 0.0010069 Па·с 
thermal_conductivity("Methane", 298.15, 101325.0)     # 0.033926 Вт/(м·К) 
diffusion_coefficient("Methane", 298.15, 101325.0)    # 2.2313e-5 м²/с

# Все три свойства сразу (именованный кортеж)
transport_properties("Methane", 298.15, 101325.0)     # (η = 1.1193e-5, λ = 0.033926, D = 2.2313e-5)
```

Температура - в кельвинах (К), давление - в паскалях (Па), названия веществ - как в базе (английские, регистр не важен).

## Входные данные и единицы измерения

| Функция | Что возвращает | Единицы |
| :--- | :--- | :--- |
| `viscosity(substances, T, P, x; eos, model)` | Динамическая вязкость (η) | Па·с |
| `thermal_conductivity(substances, T, P, x; eos, model)` | Теплопроводность (λ) | Вт/(м·К) |
| `diffusion_coefficient(substances, T, P, x; eos, model)` | Коэффициент диффузии (D); для трёх и более веществ - (matrix, effective) | м²/с | 
| `transport_properties(substances, T, P, x; eos)` | Именованный кортеж (η, λ, D) | СИ |

| Аргумент | Значение |
| :--- | :--- |
| `substances` | Название вещества (`"Water"`) или вектор названий (`["benzene", "n-hexane"]`) |
| `T` | Температура (К) |
| `P` | Абсолютное давление (Па) |
| `x` | Мольные доли компонентов, сумма равна `1`; для смеси обязательны (кроме диффузии пары веществ); для чистого вещества не нужны |
| `eos` | Уравнение состояния из Clapeyron.jl (по умолчанию `PR`; можно `SRK`, `PCSAFT` и др.) или готовый объект модели |
| `model` | Расчётная модель (по умолчанию `nothing` - автовыбор; ручной выбор модели) |

## Примеры для всех сценариев

### Чистая жидкость

```julia
transport_properties("Water", 293.15, 101325.0)
# (η = 0.0010069, λ = 0.59796, D = nothing)     # диффузия чистой жидкости не определена
```

### Чистый газ (при атмосферном давлении)

```julia
transport_properties("Methane", 298.15, 101325.0)
# (η = 1.1193e-5, λ = 0.033926, D = 2.2313e-5)    # D - самодиффузия
```

### Чистый газ (при высоком давлении)

```julia
viscosity("Methane", 298.15, 5e6)               # 1.2025e-5 Па·с
thermal_conductivity("Methane", 298.15, 5e6)    # 0.039042 Вт/(м·К)
viscosity("Methane", 298.15, 5e6; eos = SRK)    # другое уравнение состояния
```

### Жидкая смесь

```julia
transport_properties(["benzene", "n-hexane"], 298.15, 101325.0, [0.4, 0.6])
# (η = 0.00039406, λ = 0.12654, D = 2.6428e-9)    # Arrhenius, Li, Vignes
```

### Газовая смесь

```julia
transport_properties(["methane", "ethane"], 300.0, 101325.0, [0.5, 0.5])
# (η = 1.0146e-5, λ = 0.026853, D = 1.5498e-5)    # Wilke, Wassiljewa, ChapmanEnskogDiffusion/Fuller
```

### Диффузия (предельное разбавление и произвольный состав)

```julia
# x не задан: первое вещество бесконечно разбавлено во втором (этанол в воде)
diffusion_coefficient(["ethanol", "water"], 298.15, 101325.0)                   # 1.3216e-9 м²/с

# Растворённый газ в воде
diffusion_coefficient(["methane", "water"], 298.15, 5e6)                        # 1.8422e-9 м²/с

# Бинарная жидкая смесь произвольного состава
diffusion_coefficient(["benzene", "n-hexane"], 298.15, 101325.0, [0.4, 0.6])    # 2.6428e-9 м²/с

# Водяной пар в воздухе
diffusion_coefficient(["Water", "Air"], 298.15, 101325.0; model = Fuller)       # 2.5036e-5 м²/с
```

### Диффузия (смесь из трёх и более компонентов)

```julia
# Газовая смесь
D = diffusion_coefficient(["methane", "ethane", "propane"], 300.0, 101325.0, [0.5, 0.3, 0.2])

D.matrix       # 3×3, м²/с - парные коэффициенты Максвелла - Стефана Dᵢⱼ
# NaN       1.55e-5   1.294e-5
# 1.55e-5   NaN       8.792e-6
# 1.294e-5  8.792e-6  NaN

D.effective    # [1.436e-5, 1.272e-5, 1.099e-5] - эффективные коэффициенты Dᵢ,mix, м²/с
```

```julia
# Жидкая смесь
D = diffusion_coefficient(["benzene", "n-hexane", "ethanol"], 298.15, 101325.0, [0.3, 0.3, 0.4])
D.effective    # [1.915e-9, 2.313e-9, 1.745e-9]
```

`transport_properties` для такой смеси возвращает в поле `D` тот же кортеж `(matrix, effective)`.

## Ручной выбор модели

В `model` передаётся тип модели (параметры возьмутся из базы данных) или готовый объект (параметры вы задаёте сами).

```julia
viscosity("Water", 293.15, 101325.0; model = Andrade)                      # 0.0010068 Па·с
viscosity("Water", 293.15, 101325.0; model = DIPPR)                        # 0.0010112 Па·с
viscosity("Water", 400.0, 101325.0; model = Lucas)                         # 1.3989e-5 Па·с
thermal_conductivity("Benzene", 298.15, 101325.0; model = SatoRiedel)      # 0.14217 Вт/(м·К)
viscosity("Methane", 298.15, 101325.0; model = ChapmanEnskogViscosity)     # 1.1146e-5 Па·с

# Многокомпонентные модели можно задать явно (состав x обязателен)
diffusion_coefficient(["methane", "ethane", "propane"], 300.0, 101325.0, [0.5, 0.3, 0.2]; model = MaxwellStefanGas)
```

Готовый объект нужен, когда в базе нет нужных параметров (например, σ₀ и ε). Так, модель Чепмена - Энскога для аргона - параметры `(σ [Å], ε/kB [К], μ [Д], M [г/моль]`:

```julia
viscosity("Argon", 300.0, 101325.0; model = ChapmanEnskogViscosity(3.542, 93.3, 0.0, 39.948))    # 2.2914e-5 Па·с
```