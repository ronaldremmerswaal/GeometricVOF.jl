using Documenter
using GeometricVOF
using Optim   # loads the extension that implements `prost`

makedocs(;
    modules=[GeometricVOF],
    sitename="GeometricVOF.jl",
    authors="Ronald Remmerswaal and contributors",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://ronaldremmerswaal.github.io/GeometricVOF.jl",
        edit_link="main",
        size_threshold_ignore=["api.md"],
    ),
    pages=[
        "Home" => "index.md",
        "Tutorial" => "tutorial.md",
        "Interface reconstruction" => "reconstruction.md",
        "Performance" => "performance.md",
        "API reference" => "api.md",
    ],
    checkdocs=:exports,
    doctest=true,
    warnonly=false,
)

deploydocs(;
    repo="github.com/ronaldremmerswaal/GeometricVOF.jl.git",
    devbranch="main",
    push_preview=false,
)
