```@meta
CurrentModule = GridInterface
```

# API

`using GridInterface` exports only what a grid implementer writes for the
minimum (`isgrid`, `ncells`, `best_manifold`, `cellshape` and its values,
`cell_boundary`, `cell_geometry`, `cell_extent`, `treeify`), `gridify`, and
the family submodules. Each family module exports its own names
(`using GridInterface.Neighbors`), and every public name is also reachable as
`GridInterface.name`, so `import GridInterface: name` and
`GridInterface.name(g::MyGrid, ...) = ...` work without naming the family.

| module | page |
|---|---|
| `GridInterface.Indices` | [Indices](api/identity.md) |
| `GridInterface.Geometry` | [Geometry](api/geometry.md) |
| `GridInterface.Trees` | [Trees](api/trees.md) |
| `GridInterface.Location` | [Location](api/location.md) |
| `GridInterface.Neighbors` | [Neighbors](api/neighbors.md) |
| `GridInterface.Vertices` | [Vertices](api/dual.md) |
| `GridInterface.Subsets` | [Subsets](api/subsets.md) |
| `GridInterface.Structured` | [Structured grids](structured.md) |

```@index
Modules = [GridInterface, GridInterface.Indices, GridInterface.Geometry, GridInterface.Trees,
    GridInterface.Location, GridInterface.Neighbors, GridInterface.Vertices, GridInterface.Subsets]
```

```@docs
GridInterface
```

## The grid

What every family builds on, in the top-level module.

```@docs
isgrid
gridify
ncells
best_manifold
```

### Grids from DimensionalData

With DimensionalData loaded, [`gridify`](@ref) takes a two-dimensional
`AbstractDimArray`, or a tuple of its dimensions. One dimension is an `X` and
the other a `Y`.

```julia
using GridInterface, DimensionalData
import GeometryOpsCore as GOC

A = rand(Y(89.5:-1:-89.5), X(-179.5:179.5))
grid = gridify(A)                             # longitude and latitude in degrees
plane = gridify(A; manifold = GOC.Planar())   # plane coordinates
```

- **Index.** Cell index `i` is the cell of `A[i]`, so `vec(A)` holds one value
  per cell in cell order. This holds for `X × Y` and `Y × X` arrays and for
  ascending and descending lookups.
- **Manifold.** The default is `GOC.Spherical()`, with X as longitude and Y as
  latitude in degrees, and sides along great circles. `gridify` does not infer
  the manifold from the lookups. Latitudes outside ±90 and longitudes that span
  more than 360° throw.
- **Edges of intervals.** `Intervals` with an `Explicit` span give their bounds,
  which must abut. Evenly spaced `Intervals` give cells one step wide, placed by
  their locus.
- **Edges of points.** Evenly spaced `Points` give cells one step wide, centred
  on the points.
- **Poles.** On the sphere, latitude edges stop at ±90. A point at a pole has a
  cell of half the height.

Every other case throws an `ArgumentError` that says what is unsupported: a
dimension that is not `X` or `Y`, a lookup that is irregular, unordered,
categorical, transformed or missing, and on the sphere a lookup type from
another package, which may carry a CRS (Rasters' `Projected` and `Mapped`).

`SmallVector` (SmallCollections), `UnitSphericalPoint` and `SphericalCap` (UnitSphericalGeometryCore) are available as `GridInterface.SmallVector` and so on, so that providers need no separate dependency: small answers (neighbour rings, vertex fans, corners) are `SmallVector`s, and spherical points and extents are these two types.

## Wrapper forwarding

A wrapper is a grid plus something the caller holds for it. Cell indices are unchanged, so every verb forwards to the parent and the wrapper overrides the one or two it changes. GridInterface holds no global state: the wrappers ([`GridAndTree`](@ref), [`ChunkedGrid`](@ref), [`GridAndVertices`](@ref), [`GridAndGeometry`](@ref), [`GridAndFaceMatrices`](@ref GridInterface.Structured.GridAndFaceMatrices), each with its family) are its only caches.

Each API family declares its own forwards at the end of the file that defines its verbs, with `forward_wrapped!`. `WRAPPED_VERBS` collects them all, and `wrapped_verbs(family)` gives one family's.

```@docs
AbstractWrappedGrid
WRAPPED_VERBS
wrapped_verbs
forward_wrapped!
```

## Internals

The GeometryOps extension fills in these hooks; the lazy vectors are what verbs return where they would otherwise materialise O(ncells) cell indices.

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
