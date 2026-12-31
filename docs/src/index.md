```@meta
CurrentModule = GridInterface
```

# GridInterface

GridInterface is a common interface for grids on the plane and on the sphere.
A grid type implements it once; regridding, neighbours, spatial trees,
subsets, chunking and plotting then work on that grid.

## Use a grid

Cells are numbered by an index `1:ncells(grid)`, and every function names a
cell by it. Load GeometryOps as well: it supplies the default geometry.

```julia
using GridInterface, GridInterface.Geometry, GridInterface.Location, GridInterface.Neighbors
import GeometryOps as GO

# 10° cells on the unit sphere
grid = Structured.RegularGrid(GO.Spherical(radius = 1.0), -180:10:180, -90:10:90)
ncells(grid)                    # 648

p = GO.UnitSphereFromGeographic()((5.0, 45.0))   # longitude, latitude
i = cellat(grid, p)             # 487
neighbors(grid, i)              # [451, 452, 488, 524, 523, 522, 486, 450]
cell_area(grid, i)              # 0.0215, in units of the radius squared
```

The functions are grouped in submodules by family; the [API](api.md) page lists
them.

## What you have to define

With GeometryOps loaded, a grid defines:

| method | what it returns |
|---|---|
| [`isgrid`](@ref)`(::MyGrid) = true` | membership: `MyGrid` is a grid |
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

Everything else has a default, which you override to make something faster or
to declare something the defaults cannot work out. [Defining a grid](defining.md)
works through an example. If your grid is a logically rectangular lattice,
[Structured grids](structured.md) needs less: one macro line and the lattice's
vertices.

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
