```@meta
CurrentModule = GridInterface
```

# API

The functions of GridInterface are grouped by topic, and each topic is a submodule with
its own page:

| what you want to do | module | page |
|---|---|---|
| use the names that cells already have, such as H3 cell numbers | `GridInterface.Indices` | [Indices](api/identity.md) |
| get the polygon, area, centroid or extent of a cell | `GridInterface.Geometry` | [Geometry](api/geometry.md) |
| search many cells quickly | `GridInterface.Trees` | [Trees](api/trees.md) |
| find the cell at a point, or the cells in a region | `GridInterface.Location` | [Location](api/location.md) |
| find the cells next to a cell, or around a region | `GridInterface.Neighbors` | [Neighbors](api/neighbors.md) |
| work with the corners that cells share | `GridInterface.Vertices` | [Vertices](api/dual.md) |
| work on part of a grid, or block by block | `GridInterface.Subsets` | [Subsets](api/subsets.md) |
| use or define a grid of rows and columns | `GridInterface.Structured` | [Structured grids](structured.md) |

`using GridInterface` brings in the modules and the few functions that most grids
define. For the others, load the module too, or write the name in full:

```@example api
using GridInterface
using GridInterface.Neighbors                           # neighbors, ring, halo, ...

grid = Structured.RegularGrid(0:4, 0:3)                 # 4 by 3 cells on the plane
neighbors(grid, 1)
```

```@example api
GridInterface.chunks(grid) isa AbstractVector           # the same as Subsets.chunks
```

```@index
Modules = [GridInterface, GridInterface.Indices, GridInterface.Geometry, GridInterface.Trees,
    GridInterface.Location, GridInterface.Neighbors, GridInterface.Vertices, GridInterface.Subsets]
```

```@docs
GridInterface
```

## The grid

These functions tell you whether an object is a grid, how many cells it has and which
surface it lies on. Use `gridify` if you have something that contains a grid, such as an
array with coordinates.

```@docs
isgrid
gridify
ncells
best_manifold
```

### Grids from DimensionalData

An array from [DimensionalData.jl](https://github.com/rafaqz/DimensionalData.jl) knows the
coordinates of its rows and columns. [`gridify`](@ref) turns these into a grid with one
cell for each element. Load DimensionalData, and pass an array with one `X` and one `Y`
dimension:

```@example dimdata
using GridInterface, DimensionalData
import GeometryOps as GO

temperature = rand(Y(89.5:-1:-89.5), X(-179.5:179.5))   # one value per degree
grid = gridify(temperature)
```

Cell `i` belongs to element `i` of the array, whichever dimension comes first and
whether the coordinates increase or decrease. This looks up the value at a point:

```@example dimdata
zurich = GO.UnitSphereFromGeographic()((8.5, 47.4))
i = GridInterface.cellat(grid, zurich)
temperature[i] == temperature[X(Near(8.5)), Y(Near(47.4))]
```

**Sphere or plane.** `X` is read as longitude and `Y` as latitude, in degrees on a sphere.
GridInterface does not check whether that makes sense for your data. If your coordinates are
in metres, for example, say that they lie on the plane:

```@example dimdata
plane = gridify(rand(X(0:100:900), Y(0:100:400)); manifold = GO.Planar())
```

**Where the cells begin and end.** The coordinates in an array are often the centres of the
cells, so the edges have to be worked out:

- If the coordinates are evenly spaced, each cell is one step wide and has its coordinate
  in the middle. If your lookup has `Intervals` sampling, the coordinate can also be at the
  start or the end of the cell.
- If they are not evenly spaced, give the edges yourself. Use `Intervals` sampling with an
  `Explicit` span, which holds the two edges of each cell. Each cell has to begin where the
  last one ended.
- On a sphere, cells stop at the poles. A cell centred on a pole is half as high as the
  others.

**What is not supported.** You get an error that explains the problem if the array has other
dimensions than `X` and `Y`, if the coordinates are missing, unordered or not numbers, or if
GridInterface cannot work out the edges. On a sphere, latitudes have to lie within ±90° and
longitudes may not span more than 360°. The lookups of Rasters.jl (`Projected` and `Mapped`)
only work with `manifold = Planar()`, because GridInterface does not read their coordinate
reference system.

## Plotting

The grids in GridInterface plot with `poly`, `lines` or `plot` once you load a Makie backend,
and with `plot` once you load Plots. For a grid type of your own, write the macro line once:

```julia
GridInterface.@enable_makie Makie MyGrid
GridInterface.@enable_plots RecipesBase MyGrid
```

```@docs
@enable_makie
@enable_plots
```

## Wrapper forwarding

GridInterface has no hidden caches. To keep something that is slow to compute, you put
the grid in a *wrapper*, and use that in place of the grid:

| wrapper | what it adds |
|---|---|
| [`GridAndTree`](@ref) | the spatial tree, for many searches |
| [`GridAndGeometry`](@ref) | the polygon of every cell |
| [`GridAndFaceMatrices`](@ref GridInterface.Structured.GridAndFaceMatrices) | every corner of a structured grid, which takes less memory than the polygons |
| [`GridAndVertices`](@ref) | the table of vertices |
| [`ChunkedGrid`](@ref) | another division into chunks, made by [`mockchunks`](@ref) |

The cells keep their indices. `parent(wrapper)` returns the original grid.

You can write a wrapper of your own. Make it a subtype of `AbstractWrappedGrid` and define
`Base.parent`. All functions then pass through to the original grid, and you only define the
ones that you want to change. `WRAPPED_VERBS` lists the functions that pass through.

```@docs
AbstractWrappedGrid
WRAPPED_VERBS
wrapped_verbs
forward_wrapped!
```

## Types from other packages

GridInterface makes a few types available under its own name, so that your package does not
have to depend on the packages that define them:

- `GridInterface.UnitSphericalPoint` is a point on the sphere, and
  `GridInterface.SphericalCap` a circle on it. Both are from UnitSphericalGeometryCore.
- `GridInterface.SmallVector`, from SmallCollections, is a vector with a fixed maximum length.
  It needs no memory allocation, so it suits short answers such as the corners of a cell.
- `GridInterface.Extents` is the Extents package, which defines boxes, and `GridInterface.STI`
  is SpatialTreeInterface.

## Internals

`NoGeometryBackend` is the error you get when a function needs GeometryOps and it is not
loaded. The others are helpers inside GridInterface. Some functions return one of the vector
types, which compute their elements when you read them. Call `collect` on one to get an
ordinary `Vector`.

```@docs
NoGeometryBackend
iscurved
check_point
check_extent
check_ring
MappedVec
FuncVec
Unsentinel
RangeCat
Complement
```
