```@meta
CurrentModule = GridInterface
```

# GridInterface

GridInterface is a common interface for grids on the plane and on the sphere.
A grid type implements it once; regridding, neighbours, spatial trees,
subsets, chunking and plotting then work on that grid.

## What you have to define

Cells are numbered by an index `1:ncells(grid)`. With GeometryOps loaded, a
grid defines:

| method | what it returns |
|---|---|
| `MyGrid <: AbstractGrid` (or `isgrid(::MyGrid) = true`) | membership |
| [`ncells`](@ref)`(grid)` | the number of cells |
| [`best_manifold`](@ref)`(grid)` | the manifold the grid stores in a field: `Planar()`, `Spherical()`, ... |
| [`cellshape`](@ref)`(grid)` | `ConvexCells()`, `SimpleCells()` or `GeneralCells()` |
| [`cell_boundary`](@ref)`(grid, i)`, or [`cell_geometry`](@ref)`(grid, i)` for `GeneralCells` | the geometry of cell `i` |

Every grid instance holds its manifold, and `best_manifold` returns that
field. Lengths and `cellsize` are in the unit of the manifold's radius, and
areas in the square of that unit. A spherical grid usually takes `Spherical()`
as GeometryOpsCore constructs it; pass another manifold to work in other units.

Without GeometryOps, a grid also defines [`cell_extent`](@ref)`(grid, i)` and
[`treeify`](@ref)`(grid, n)`.
`using GridInterface` exports only these names; each optional family is a
submodule (`GridInterface.Neighbors`, ...) that exports its own, and every name
is also reachable as `GridInterface.name`.

Everything else has a working default, and you override it only to make
something faster or to declare something the defaults cannot work out. The
page [Defining a grid](defining.md) explains each of these methods, works
through an example, lists the optional families with what each default costs,
and shows how to check a grid with the conformance suite. If your grid is a
logically rectangular lattice, [Structured grids](structured.md) needs even
less.

## Where to go next

| page | for |
|---|---|
| [Defining a grid](defining.md) | implementing the interface |
| [Trees and restriction](trees.md) | how spatial trees and `subtree` work |
| [Structured grids](structured.md) | rasters, curvilinear grids, cubed spheres |
| [API](api.md) | the reference for every function, by family |

## Julia versions

GridInterface requires Julia 1.11. Its zero-allocation guarantees (the
allocation-free sweeps, trees and point location the conformance suite
checks) hold on Julia 1.12 and later; on 1.11 the same code allocates a few
bytes, and the conformance suite records those laws as known-broken.
