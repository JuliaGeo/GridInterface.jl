# GridInterface

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaGeo.github.io/GridInterface.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaGeo.github.io/GridInterface.jl/dev/)
[![Build Status](https://github.com/JuliaGeo/GridInterface.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGeo/GridInterface.jl/actions/workflows/CI.yml?query=branch%3Amain)

A common interface for grids on the plane and the sphere. A grid type implements it once; regridding, neighbours, spatial trees, subsets, chunking and plotting then work on that grid.

With GeometryOps loaded, a grid defines four methods, with cells numbered `1:ncells(grid)`:

```julia
struct MyGrid <: GridInterface.AbstractGrid
    # your fields
end

GridInterface.ncells(g::MyGrid)            # number of cells
GridInterface.best_manifold(g::MyGrid)     # Planar() or Spherical(radius = r)
GridInterface.cellshape(g::MyGrid)         # ConvexCells(), SimpleCells() or GeneralCells()
GridInterface.cell_boundary(g::MyGrid, i)  # ring of cell i (cell_geometry for GeneralCells)
```

Without GeometryOps it also defines `cell_extent(g, i)` and `treeify(g, n)`. Everything else has a default that you override only to make it faster. `using GridInterface` exports only these names; each optional family (`Indices`, `Geometry`, `Trees`, `Location`, `Neighbors`, `Vertices`, `Subsets`, `Structured`) is a submodule that exports its own, and every name is also reachable as `GridInterface.name`. See [Defining a grid](https://JuliaGeo.github.io/GridInterface.jl/dev/defining/) in the documentation; `lib/GridInterfaceConformance` checks a grid against the interface.

GridInterface requires Julia 1.11 (zero-allocation guarantees hold from 1.12). It builds on the unregistered `SpatialTreeInterface` and `UnitSphericalGeometryCore` from GeometryOps.jl's `main` branch, through `[sources]`.
