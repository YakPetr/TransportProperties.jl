using TransportProperties
using Documenter

DocMeta.setdocmeta!(TransportProperties, :DocTestSetup, :(using TransportProperties); recursive=true)

makedocs(;
    modules=[TransportProperties],
    authors="Petr Yakovlev <yape23tr@mail.ru> and contributors",
    sitename="TransportProperties.jl",
    checkdocs=:none,
    format=Documenter.HTML(;
        canonical="https://YakPetr.github.io/TransportProperties.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Главная" => "index.md",
        "Модели" => "models.md",
    ],
)

deploydocs(;
    repo="github.com/YakPetr/TransportProperties.jl",
    devbranch="main",
)
