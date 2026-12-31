# GridInterface

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaGeo.github.io/GridInterface.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaGeo.github.io/GridInterface.jl/dev/)
[![Build Status](https://github.com/JuliaGeo/GridInterface.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGeo/GridInterface.jl/actions/workflows/CI.yml?query=branch%3Amain)

A common interface for grids on the plane and the sphere. A grid type implements it once.  Then, regridding, subsetting, point location, neighbours, spatial trees, et cetera work on that grid through downstream consumers of this package.

Some downstreams include [ConservativeRegridding.jl](https://github.com/JuliaGeo/ConservativeRegridding.jl) and [DiscreteGlobalGrids.jl](https://github.com/JuliaGeo/DiscreteGlobalGrids.jl)

By "grids" here, we are mostly referring to [discrete global grids](https://en.wikipedia.org/wiki/Discrete_global_grid) like H3, S2, ISEA, etc.  But the scope of this package is not limited to those.

```julia
using Pkg
Pkg.add(["GridInterface", "GeometryOps"])
```

GeometryOps supplies the default geometry methods. GridInterface loads without it, but then a grid has to define more itself.

Part of the strategy here is that any package which consumes GridInterface things should load GeometryOps too.  So it's cheap to depend on, and when you load any package which performs operations you get all the nice fallbacks.

## Use a grid

A grid's cells are numbered `1:ncells(grid)`, and every function names a cell by that index.

```julia
using GridInterface, GridInterface.Geometry, GridInterface.Location, GridInterface.Neighbors
import GeometryOps as GO

# 10° cells on the unit sphere
grid = Structured.RegularGrid(
    GO.Spherical(radius = 1.0), # exists on a manifold
    -180:10:180, -90:10:90      # long/lat by convention
)
ncells(grid)                    # 648

p = GO.UnitSphereFromGeographic()((5.0, 45.0))   # longitude, latitude
i = cellat(grid, p)             # 487
neighbors(grid, i)              # [451, 452, 488, 524, 523, 522, 486, 450]
cell_area(grid, i)              # 0.0215, in units of the radius squared
```

`using GridInterface` exports the few names a grid must define. The rest are in submodules (`Indices`, `Geometry`, `Trees`, `Location`, `Neighbors`, `Vertices`, `Subsets`, `Structured`), and every name is also reachable as `GridInterface.name`.

## Make your type a grid

Declare the type a grid and define four methods. No supertype is needed.

```julia
struct SquareGrid                # n × n unit squares
    manifold::GO.Planar
    n::Int
end

GridInterface.isgrid(::SquareGrid) = true
GridInterface.ncells(g::SquareGrid) = g.n^2
GridInterface.best_manifold(g::SquareGrid) = g.manifold    # required: return the manifold the grid stores
GridInterface.cellshape(::SquareGrid) = ConvexCells()      # or SimpleCells(), GeneralCells()
function GridInterface.cell_boundary(g::SquareGrid, i::Integer)   # counter-clockwise, first point not repeated
    y, x = Float64.(divrem(i - 1, g.n))
    return GridInterface.SmallVector{4}(((x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)))
end

squares = SquareGrid(GO.Planar(), 10)
cellat(squares, (2.5, 3.5))     # 33
neighbors(squares, 1)           # [2, 12, 11]
```

A `GeneralCells()` grid defines `cell_geometry(g, i)`, a polygon, instead of `cell_boundary`. Everything else has a default that you override to make it faster. See [Defining a grid](https://JuliaGeo.github.io/GridInterface.jl/dev/defining/).

## Rasters, curvilinear grids, cubed spheres

If the cells are quadrilaterals on a shared lattice of vertices, write one macro line and describe the lattice:

```julia
struct CurvilinearGrid
    manifold::GO.Planar
    points::Matrix{NTuple{2,Float64}}
end

Structured.@structured_quadrilateral CurvilinearGrid
GridInterface.best_manifold(g::CurvilinearGrid) = g.manifold
Structured.facesize(g::CurvilinearGrid, f) = size(g.points) .- 1           # cells on face f
Structured.facevertex(g::CurvilinearGrid, f, a, b) = g.points[a, b]        # the point at vertex (a, b)

sheared = CurvilinearGrid(GO.Planar(), [(x + 0.1y, y) for x in 0.0:10.0, y in 0.0:10.0])
cellat(sheared, (2.5, 3.5))     # 33
neighbors(sheared, 1)           # [2, 12, 11]
```

The macro defines `isgrid`, `ncells`, `cell_boundary`, `neighbors`, a quadtree and the rest. See [Structured grids](https://JuliaGeo.github.io/GridInterface.jl/dev/structured/).

## Check your grid

`GridInterfaceConformance` tests a grid against the interface:

```julia
using GridInterfaceConformance
test_grid(squares; name = "SquareGrid")
```

GridInterface requires Julia 1.11. Its zero-allocation guarantees hold from 1.12.

## AI disclosure

This package was created using assistance from generative AI and LLMs.