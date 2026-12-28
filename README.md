# GridInterface

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaGeo.github.io/GridInterface.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaGeo.github.io/GridInterface.jl/dev/)
[![Build Status](https://github.com/JuliaGeo/GridInterface.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGeo/GridInterface.jl/actions/workflows/CI.yml?query=branch%3Amain)

A common interface for grids on the plane and the sphere. A grid type implements it once; regridding, neighbours, spatial trees, subsets, chunking and plotting then work on that grid.

With GeometryOps loaded, a grid stores its manifold and defines four methods, with cells numbered `1:ncells(grid)`:

```julia
struct MyGrid{M<:GridInterface.Manifold} <: GridInterface.AbstractGrid
    manifold::M   # Planar(), Spherical(), ...; restrict M if the grid only makes sense on one
    # your fields
end

GridInterface.ncells(g::MyGrid)            # number of cells
GridInterface.best_manifold(g::MyGrid) = g.manifold
GridInterface.cellshape(g::MyGrid)         # ConvexCells(), SimpleCells() or GeneralCells()
GridInterface.cell_boundary(g::MyGrid, i::Integer)  # ring of cell i (cell_geometry for GeneralCells)
```

Every grid instance holds its manifold, and `best_manifold` returns that field. Lengths and `cellsize` are in the unit of the manifold's radius, and areas in the square of that unit; a spherical grid usually takes `Spherical()` as GeometryOpsCore constructs it, and another manifold to work in other units.

Without GeometryOps it also defines `cell_extent(g, i)` and `treeify(g, n)`. Everything else has a default that you override only to make it faster. `using GridInterface` exports only these names; each optional family (`Indices`, `Geometry`, `Trees`, `Location`, `Neighbors`, `Vertices`, `Subsets`, `Structured`) is a submodule that exports its own, and every name is also reachable as `GridInterface.name`. See [Defining a grid](https://JuliaGeo.github.io/GridInterface.jl/dev/defining/) in the documentation; `lib/GridInterfaceConformance` checks a grid against the interface.

GridInterface requires Julia 1.11 (zero-allocation guarantees hold from 1.12). It builds on the unregistered `SpatialTreeInterface` and `UnitSphericalGeometryCore` from GeometryOps.jl's `main` branch, through `[sources]`.
