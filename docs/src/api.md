```@meta
CurrentModule = GridInterface
```

# API

`using GridInterface` exports only what a grid implementer writes for the
minimum (`AbstractGrid`, `isgrid`, `ncells`, `best_manifold`, `cellshape` and
its values, `cell_boundary`, `cell_geometry`, `cell_extent`, `treeify`) and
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
AbstractGrid
isgrid
ncells
best_manifold
```

`SmallVector` (SmallCollections), `UnitSphericalPoint` and `SphericalCap` (UnitSphericalGeometryCore) are available as `GridInterface.SmallVector` and so on, so that providers need no separate dependency: small answers (neighbour rings, vertex fans, corners) are `SmallVector`s, and spherical points and extents are these two types.

## Wrapper forwarding

A wrapper is a grid plus something the caller holds for it. Cell indices are unchanged, so every verb forwards to the parent and the wrapper overrides the one or two it changes. GridInterface holds no global state: the wrappers ([`GridAndTree`](@ref), [`ChunkedGrid`](@ref), [`GridAndVertices`](@ref), each with its family) are its only caches.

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
