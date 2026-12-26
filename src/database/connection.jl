# ==============================================================================
# Подключение к базе данных SQLite и чтение значений
# ==============================================================================

const DATABASE_PATH = joinpath(@__DIR__, "data_base.db")    # путь к файлу БД
const BASIC_PROPERTIES = "Basic Properties"    # таблица критических и молекулярных свойств
const VDI_TABLE = "VDI Heat Atlas"    # таблица табличных данных и коэффициентов PPDS

database = nothing    # соединение с БД (открывается при загрузке пакета)

"Открывает соединение с базой данных при загрузке пакета."
function __init__()
    global database = SQLite.DB(DATABASE_PATH)
end

"""
Ошибка «в БД нет нужных данных». Автовыбор моделей перехватывает только её
и переходит к следующей модели; все остальные ошибки показываются пользователю.
"""
struct MissingDataError <: Exception
    message::String
end

Base.showerror(io::IO, e::MissingDataError) = print(io, "MissingDataError: ", e.message)

const warned_messages = Set{String}()

"Печатает предупреждение один раз за сеанс."
function warn_once(message)
    if !(message in warned_messages)
        push!(warned_messages, message)
        @warn message
    end
    return nothing
end

"Возвращает идентификатор вещества `substance` в БД (регистр букв не важен)."
function substance_id(substance)
    sql = "SELECT ID FROM Substances WHERE Name = ? COLLATE NOCASE LIMIT 1"
    for row in DBInterface.execute(database, sql, (substance,))
        return row.ID
    end
    throw(ArgumentError("Вещества «$substance» нет в базе данных."))
end

"""
Читает значения столбцов `columns` из таблицы `table` для вещества `substance`.
Пустые ячейки возвращаются как `missing`.
"""
function read_values(table, columns, substance)
    id = substance_id(substance)
    column_list = join(["\"$c\"" for c in columns], ", ")
    sql = "SELECT $column_list FROM \"$table\" WHERE ID = ?"

    for row in DBInterface.execute(database, sql, (id,))
        return [row[i] for i in eachindex(columns)]    # значения копируются сразу
    end
    throw(MissingDataError("Для вещества «$substance» нет записи в таблице «$table»."))
end

"""
Значение ячейки БД как число. Числа возвращаются как есть, текст с числом разбирается
(в том числе с десятичной запятой: «1,05»). Пустые ячейки (`NULL`, пустая строка)
и нечисловой текст дают `nothing`.
"""
function cell_number(value)
    if value isa Real
        return Float64(value)
    elseif value isa AbstractString
        return tryparse(Float64, replace(strip(value), ',' => '.'))
    end
    return nothing
end

"""
Читает числовые значения столбцов `columns` как `Vector{Float64}`.
Если хотя бы одна ячейка пуста, бросает `MissingDataError`.
"""
function read_numbers(table, columns, substance)
    values = read_values(table, columns, substance)
    numbers = Float64[]
    for (name, value) in zip(columns, values)
        number = cell_number(value)
        if number === nothing
            throw(MissingDataError("Для вещества «$substance» в таблице «$table» не заполнено поле «$name»."))
        end
        push!(numbers, number)
    end
    return numbers
end

"Дипольный момент [Д]; если в БД он не указан, принимается 0 (неполярная молекула) с предупреждением."
function read_dipole(substance)
    value = cell_number(read_values(BASIC_PROPERTIES, ["μ"], substance)[1])
    if value !== nothing
        return value
    end

    warn_once("В БД нет дипольного момента для «$substance»: принято μ = 0 Д (поправка на полярность не учитывается; для полярных веществ результат будет занижен).")
    return 0.0
end

"Нормальная температура кипения [К] (в БД хранится в °C)."
function read_boiling_point(substance)
    Tb_celsius = read_numbers(BASIC_PROPERTIES, ["Tb"], substance)[1]
    return Tb_celsius + CELSIUS_TO_KELVIN
end

"Критическая температура вещества, К."
function critical_temperature(substance)
    return read_numbers(BASIC_PROPERTIES, ["Tc"], substance)[1]
end
