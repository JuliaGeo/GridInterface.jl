"""
    GridInterface

One contract a grid implements once to be regridded, stencilled, analysed and
plotted by every consumer.

**The minimum** (the "Defining a grid" docs page has the full list), and all
that `using GridInterface` exports besides the submodule names:

- [`isgrid`](@ref)`(::T) = true`;
- [`ncells`](@ref) and [`best_manifold`](@ref);
- the cell geometry: a truthful [`cellshape`](@ref Geometry.cellshape)
  (`ConvexCells()` or `SimpleCells()`) with
  [`cell_boundary`](@ref Geometry.cell_boundary) for single-ring cells, or
  [`cell_geometry`](@ref Geometry.cell_geometry) for general cells
  (`cellshape` defaults to `GeneralCells()`).

With GeometryOps loaded everything else has a default. Without it, also define
[`cell_extent`](@ref Geometry.cell_extent) and [`treeify`](@ref Trees.treeify).
On the plane, a grid with `cell_extent` and no cell geometry still gets trees and
[`query_candidates`](@ref Location.query_candidates), but nothing that reads a
polygon; on the sphere it also defines `treeify`. Vertex and dual operations have
additional shape and topology requirements documented in their API families.

Everything else is an optional API family, one submodule each, which exports
its own names:

- [`Indices`](@ref): cell ids and the local, parent and complete index spaces;
- [`Geometry`](@ref): cell shape and edge traits, boundaries, areas, extents, containment;
- [`Trees`](@ref): `treeify`, `subtree`, the restriction and `GridAndTree`;
- [`Location`](@ref): point location (`cellat`) and region queries (`query`);
- [`Neighbors`](@ref): adjacency, discs, rings, halos and borders;
- [`Vertices`](@ref): vertex identity, the dual grid and `GridAndVertices`;
- [`Subsets`](@ref): subsets, chunks and `ChunkedGrid`;
- [`Structured`](@ref): lattice and structured grids, quadtrees and tiles.

Every public name of a family is also reachable as `GridInterface.name` and
importable with `import GridInterface: name`, so a provider extends any verb
as `GridInterface.cell_area(g::MyGrid, i) = ...` without naming its family.

On a spherical (or ellipsoidal) manifold points must be `UnitSphericalPoint`s
and extents `SphericalCap`s (from `UnitSphericalGeometryCore`, available as
`GridInterface.UnitSphericalPoint` and `GridInterface.SphericalCap`); the core
refuses other types up front.

The contract is duck-typed. There is no grid supertype: a type joins by
defining methods and `isgrid(::T) = true`, and keeps whatever supertype it has
elsewhere. [`gridify`](@ref) returns the grid for an object that carries one,
such as a field. GridInterface's own transparent wrappers share
[`AbstractWrappedGrid`](@ref) and forward every verb to their parent.

Cell indices (`1:ncells(grid)`) are the currency of every verb. Fallbacks that need
real geometry live in `GridInterfaceGeometryOpsExt` and activate when
GeometryOps is loaded; the core reaches them only through the hooks in
`fallbacks.jl`.
"""
module GridInterface

# --- The tree and unit-sphere imports ------------------------------------------
# SpatialTreeInterface owns the tree verbs (`split_weight`, `subtree_indices`
# included; GridInterface adds methods for its own trees and wrappers) and
# UnitSphericalGeometryCore the spherical point and cap types. Both are the
# sub-packages GeometryOps itself is built on, so nothing under src/ touches
# GeometryOps.
import SpatialTreeInterface as STI
import SpatialTreeInterface: split_weight, subtree_indices
import UnitSphericalGeometryCore: UnitSphericalPoint, SphericalCap, UnitSphereFromGeographic, GeographicFromUnitSphere
# -------------------------------------------------------------------------------

import GeometryOpsCore as GOC
import GeometryOpsCore: Manifold, Planar, Spherical, best_manifold
import Extents
import GeoInterface as GI
# The spatial predicate types of `query` (`Intersects`, `Within`, ...): DE9IM.jl's,
# re-exported by the `Location` family.
import DE9IM
# Small answers (neighbour rings, vertex fans, the corners of a cell with a
# bounded vertex count) are `SmallVector{N,T}`: capacity N, a runtime length,
# no heap storage. Available here so providers need no separate dependency.
using SmallCollections: SmallVector, push

# --- The base every family builds on -------------------------------------------
include("grid.jl")         # isgrid, gridify, ncells, best_manifold
include("fallbacks.jl")    # the hooks the GeometryOps extension fills in
include("lazy.jl")         # lazy vectors, ascending index helpers
include("forwarding.jl")   # AbstractWrappedGrid; each family registers its own forwards

# --- The API families, in dependency order -------------------------------------
# Each family module imports what it needs from the base and from the families
# before it, and exports its own names. `using` them here makes every exported
# name reachable as `GridInterface.name`.
include("families/Indices.jl")
using .Indices
include("families/Geometry.jl")
using .Geometry
include("families/Trees.jl")
using .Trees
include("families/Location.jl")
using .Location
include("families/Neighbors.jl")
using .Neighbors
include("families/Vertices.jl")
using .Vertices
include("families/Subsets.jl")
using .Subsets

# Unexported names kept reachable as `GridInterface.name`: two wrapped verbs, so
# that every `WRAPPED_VERBS` entry resolves here, and internals that
# ConservativeRegridding and DiscreteGlobalGrids reach as `GridInterface.name`.
import .Vertices: vertex_table, vertex_numbering
import .Geometry: _near
# `Indices.parentindices` is GridInterface's own function, not a method of
# `Base.parentindices` (its generic method takes any grid, which would be piracy
# on Base). Base exports the same name, so `using .Indices` alone leaves it
# ambiguous here; this import makes `GridInterface.parentindices` the Indices one.
import .Indices: parentindices

"""
    WRAPPED_VERBS

The verbs an [`AbstractWrappedGrid`](@ref) forwards, as `(verb, argument
types after the grid)`; keyword arguments pass through. One entry per method
shape of the verb, so that each forward is at least as specific as the generic
method it shadows (a single varargs forward would be ambiguous with them).
Each API family registers its own entries with [`forward_wrapped!`](@ref);
this is all of them, grouped by family, built once every family module is
loaded. [`wrapped_verbs`](@ref)`(family)` gives one family's. Every verb
resolves as `getproperty(GridInterface, verb)`.
The conformance suite checks a wrapper against this list.
"""
const WRAPPED_VERBS = Tuple((f, Ts) for (_, f, Ts) in _WRAPPED_REGISTRY)

include("structured/Structured.jl")
include("plotting.jl")       # @enable_makie, @enable_plots
include("utils/Utils.jl")    # how the types print; private

# --- The implementer's minimum, and the families -------------------------------
export isgrid, ncells, best_manifold
export cellshape, SimpleCells, ConvexCells, GeneralCells, cell_boundary, cell_geometry, cell_extent
export treeify, gridify
export Indices, Geometry, Trees, Location, Neighbors, Vertices, Subsets, Structured
public is_strictly_ascending
public @enable_makie, @enable_plots

end
