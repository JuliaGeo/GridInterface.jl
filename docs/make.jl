using GridInterface
using Documenter
using GLMakie

# Show figures only as PNG, which Documenter writes to files. As HTML they would be
# embedded in the page, above its size threshold.
GLMakie.Makie.backend_showable(::Type{GLMakie.Screen}, ::MIME"text/html") = false

DocMeta.setdocmeta!(GridInterface, :DocTestSetup, :(using GridInterface); recursive=true)

makedocs(;
    modules=[GridInterface, GridInterface.Indices, GridInterface.Geometry, GridInterface.Trees,
        GridInterface.Location, GridInterface.Neighbors, GridInterface.Vertices, GridInterface.Subsets,
        GridInterface.Structured],
    authors="GridInterface contributors, Rafael Schouten, Anshul Singhvi, Gael Forget, Milan Klower, Simone Silvestri",
    sitename="GridInterface.jl",
    format=Documenter.HTML(;
        canonical="https://JuliaGeo.github.io/GridInterface.jl",
        edit_link="main",
        assets=String[],
        size_threshold=400 * 2^10,
    ),
    pages=[
        "Home" => "index.md",
        "Defining a grid" => "defining.md",
        "Trees and restriction" => "trees.md",
        "API" => [
            "api.md",
            "Indices" => "api/identity.md",
            "Geometry" => "api/geometry.md",
            "Trees" => "api/trees.md",
            "Location" => "api/location.md",
            "Neighbors" => "api/neighbors.md",
            "Vertices" => "api/dual.md",
            "Subsets" => "api/subsets.md",
        ],
        "Structured grids" => "structured.md",
    ],
)

deploydocs(;
    repo="github.com/JuliaGeo/GridInterface.jl",
    devbranch="main",
)
