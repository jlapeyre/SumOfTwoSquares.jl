using SumOfTwoSquares
using Documenter

DocMeta.setdocmeta!(SumOfTwoSquares, :DocTestSetup, :(using SumOfTwoSquares); recursive=true)

makedocs(;
    modules=[SumOfTwoSquares],
    authors="John Lapeyre",
    sitename="SumOfTwoSquares.jl",
    format=Documenter.HTML(;
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
)
