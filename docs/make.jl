#push!(LOAD_PATH,"../src/")

using Documenter, PrettyTables, Latexify
using Jexpresso

pages = [
        "Home" => "index.md",
        "Getting started" => "getting_started.md",
         "Performance" => "features/performance.md",
         "Best practices" => "features/best-practices.md",
         "User inputs" => "tutorials/user_inputs.md",
         "Tutorials" => Any["tutorials/running-jexpresso.md", 
                            "tutorials/newcase.md",
                            "tutorials/laguerre.md",
                            "tutorials/run_status.md",
                            ],
        ]

makedocs(
    sitename = "Jexpresso.jl",
    authors = "Simone Marras, Yassine Tissaoui, Hang Wang",
    format = Documenter.HTML(
      size_threshold=nothing
    ),
    modules = [Jexpresso],
    pages = pages,
    doctest = false,
    warnonly = [:cross_references,:missing_docs],
    checkdocs = :exports,
    )
      
    deploydocs(
        repo = "github.com/Jexpresso/Jexpresso.git",
    )