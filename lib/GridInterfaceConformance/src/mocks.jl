"""
    GridInterfaceConformance.Mocks

The suite's own test subjects, and a provider's catalogue of what each family
catches: single-fault wrappers that each take a correct grid and break exactly
one law family.

| mock | family it fails | the one lie |
|---|---|---|
| `BrokenNeighbors(grid)` | neighbors | one cell forgets its last neighbour |
| `BrokenTree(grid)` | tree | a leaf index is emitted twice |
| `BrokenIntent(grid)` | tree | `ForSweeps` is ignored: one-cell leaves |
| `LeakyWrapper(grid)` | tree | a hand-written pass-through forgets to forward `maxneighbors` |
| `NarrowCapacity(grid)` | tree | its own tree's builder takes `n::Int`, so `subtree` cannot ask for it and throws |
| `BrokenAreas(grid)` | geometry | areas off by a factor |
| `BrokenExtent(grid)` | geometry | `cell_extent` does not cover the cell (the tree stays honest) |
| `BrokenLocation(grid)` | location | `cellat` answers the next index (wrap an analytic grid) |
| `FalseAnalytic(grid)` | location | declares `has_analytic_location` with no `cellat` method |
| `BrokenDual(grid)` | dual | vertex fans reversed (wrap a grid with analytic vertices) |
| `stateful_pair(small, large)` | performance | a verb's bytes grow after a call on the bigger grid |

A wrapper is an `AbstractWrappedGrid` (everything else forwards); `FalseAnalytic`,
`LeakyWrapper` and `NarrowCapacity` are thin explicit types.
"""
module Mocks

import GridInterface
using GridInterface: ncells, cell_id, localindex, cell_extent, cell_area, cellat, neighbors, treeify, subtree,
    cell_centroid, best_manifold, cellshape, cell_boundary, Vertex, Connectivity, VertexKey, AbstractWrappedGrid
import GeometryOpsCore as GOC
using GeometryOps.UnitSpherical: SphericalCap
import Extents

export BrokenNeighbors, BrokenTree, BrokenIntent, LeakyWrapper, NarrowCapacity, BrokenAreas, BrokenExtent,
    BrokenLocation, FalseAnalytic, BrokenDual, Stateful, stateful_pair

# ===========================================================================
# Single-fault wrappers over a correct grid. Each is an AbstractWrappedGrid
# (every other verb forwards) with one lie.
# ===========================================================================

"""
    BrokenNeighbors(grid, cell = 1)

`cell` forgets its last neighbour: the neighbour still lists it, so symmetry
fails (neighbors family).
"""
struct BrokenNeighbors{G} <: AbstractWrappedGrid
    grid::G
    cell::Int
end
BrokenNeighbors(grid) = BrokenNeighbors(grid, 1)
Base.parent(b::BrokenNeighbors) = b.grid
function GridInterface.neighbors(b::BrokenNeighbors, i::Integer; connectivity::Connectivity=Vertex())
    ns = collect(Int, neighbors(b.grid, i; connectivity))
    Int(i) == b.cell && !isempty(ns) && pop!(ns)
    return ns
end
# the selector forms (`LocalIndex()`, `GlobalIndex()`, `CellID{T}()`) tell the same lie
# (a wrapper forwards them to the parent)
GridInterface.neighbors(b::BrokenNeighbors, i::Integer, ::GridInterface.LocalIndex;
    connectivity::Connectivity=Vertex()) =
    neighbors(b, i; connectivity)
GridInterface.neighbors(b::BrokenNeighbors, i::Integer, ::GridInterface.GlobalIndex;
    connectivity::Connectivity=Vertex()) =
    neighbors(b, i; connectivity)
GridInterface.neighbors(b::BrokenNeighbors, i::Integer, ::GridInterface.CellID{T};
    connectivity::Connectivity=Vertex()) where {T} =
    [cell_id(b, j, T) for j in neighbors(b, i; connectivity)]

"""
    BrokenTree(grid)

`treeify` emits index 1 twice (tree family). Wrap a plain grid: the lie is
a subtree over `vcat(1:n, 1)`.
"""
struct BrokenTree{G} <: AbstractWrappedGrid
    grid::G
end
Base.parent(b::BrokenTree) = b.grid
GridInterface.treeify(b::BrokenTree, ::Integer) = subtree(b.grid, vcat(1:ncells(b.grid), 1))
GridInterface.treeify(b::BrokenTree, h::GridInterface.LeafHint) = treeify(b, GridInterface.leaf_capacity(b, h))

"""
    BrokenIntent(grid)

`ForSweeps` is ignored: its tree has one-cell leaves, not the tree of
`leaf_capacity(grid, ForSweeps())` (tree family). Wrap a grid whose tree
honours capacities (an R-tree grid, a structured grid).
"""
struct BrokenIntent{G} <: AbstractWrappedGrid
    grid::G
end
Base.parent(b::BrokenIntent) = b.grid
GridInterface.treeify(b::BrokenIntent, ::GridInterface.ForSweeps) = treeify(b.grid, 1)

"""
    BrokenAreas(grid, factor = 1.1)

Areas off by `factor` (geometry family).
"""
struct BrokenAreas{G} <: AbstractWrappedGrid
    grid::G
    factor::Float64
end
BrokenAreas(grid) = BrokenAreas(grid, 1.1)
Base.parent(b::BrokenAreas) = b.grid
GridInterface.cell_area(b::BrokenAreas, i::Integer) = b.factor * cell_area(b.grid, i)

"""
    BrokenExtent(grid)

`cell_extent` covers only the middle of the cell (a box shrunk to its inner
half, a cap to half its radius) while the tree stays the parent's honest one,
so only "cell_extent contains the cell" fails (geometry family).
"""
struct BrokenExtent{G} <: AbstractWrappedGrid
    grid::G
end
Base.parent(b::BrokenExtent) = b.grid
GridInterface.cell_extent(b::BrokenExtent, i::Integer) = _shrink(cell_extent(b.grid, i))
_shrink(e::SphericalCap) = SphericalCap(e.point, e.radius / 2)
function _shrink(e::Extents.Extent)
    x0, x1 = e.X; y0, y1 = e.Y
    return Extents.Extent(X=(x0 + (x1 - x0) / 4, x1 - (x1 - x0) / 4), Y=(y0 + (y1 - y0) / 4, y1 - (y1 - y0) / 4))
end
GridInterface.treeify(b::BrokenExtent, n::Integer) = treeify(b.grid, n)
GridInterface.treeify(b::BrokenExtent, h::GridInterface.LeafHint) = treeify(b.grid, h)

"""
    BrokenLocation(grid)

`cellat` answers the index after the right one (location family). Wrap a
grid with analytic location, so that `GridAndTree` forwards the lie rather
than answering from its tree.
"""
struct BrokenLocation{G} <: AbstractWrappedGrid
    grid::G
end
Base.parent(b::BrokenLocation) = b.grid
function GridInterface.cellat(b::BrokenLocation, p)
    j = cellat(b.grid, p)
    j === nothing && return nothing
    return j == ncells(b.grid) ? j - 1 : j + 1
end

"""
    BrokenDual(grid)

Vertex fans in reverse (clockwise) order, so the dual's rings wind the wrong
way (dual family). Wrap a grid with analytic vertices.
"""
struct BrokenDual{G} <: AbstractWrappedGrid
    grid::G
end
Base.parent(b::BrokenDual) = b.grid
GridInterface.vertex_cells(b::BrokenDual, key::VertexKey) =
    reverse!(collect(Int, GridInterface.vertex_cells(b.grid, key)))
GridInterface.vertex_cells(b::BrokenDual, v::Integer) = reverse!(collect(Int, GridInterface.vertex_cells(b.grid, v)))
# a wrapper forwards `dual` to its parent; the dual must be built over the lie
GridInterface.dual(b::BrokenDual) = invoke(GridInterface.dual, Tuple{Any}, b)

"""
    FalseAnalytic(grid)

The required four verbs of `grid` plus `has_analytic_location = true` and no
`cellat` method: the generic fallback answers in place of the declared
analytic location (location family). A thin type, not a wrapper.
"""
struct FalseAnalytic{G}
    grid::G
end
GridInterface.isgrid(::FalseAnalytic) = true
GridInterface.ncells(f::FalseAnalytic) = ncells(f.grid)
GOC.best_manifold(f::FalseAnalytic) = best_manifold(f.grid)
GridInterface.cellshape(f::FalseAnalytic) = cellshape(f.grid)
GridInterface.cell_boundary(f::FalseAnalytic, i::Integer) = cell_boundary(f.grid, i)
GridInterface.has_analytic_location(::FalseAnalytic) = true

"""
    NarrowCapacity(grid)

The required four verbs of `grid`, its `cell_extent`, and its
tree through `treeify(g, n::Int)`: `subtree` asks with an `Integer` that is
not an `Int`, the generic `treeify` is reached instead, and it throws an
`ArgumentError` rather than hand back an R-tree in place of the grid's tree
(tree family: every law that takes a subtree fails). A thin type, not a wrapper.
"""
struct NarrowCapacity{G}
    grid::G
end
GridInterface.isgrid(::NarrowCapacity) = true
GridInterface.ncells(f::NarrowCapacity) = ncells(f.grid)
GOC.best_manifold(f::NarrowCapacity) = best_manifold(f.grid)
GridInterface.cellshape(f::NarrowCapacity) = cellshape(f.grid)
GridInterface.cell_boundary(f::NarrowCapacity, i::Integer) = cell_boundary(f.grid, i)
GridInterface.cell_extent(f::NarrowCapacity, i::Integer) = cell_extent(f.grid, i)
GridInterface.treeify(f::NarrowCapacity, n::Int) = treeify(f.grid, n)

"""
    LeakyWrapper(grid)

A hand-written pass-through (not an `AbstractWrappedGrid`) that forwards every
verb but `maxneighbors`, which the generic answers with `nothing`: a verb the
parent provides is demoted to a fallback (tree family, wrappers group). Wrap a
grid that declares `maxneighbors`.
"""
struct LeakyWrapper{G}
    grid::G
end
Base.parent(w::LeakyWrapper) = w.grid
GridInterface.isgrid(::LeakyWrapper) = true
for (f, Ts) in GridInterface.WRAPPED_VERBS
    f === :maxneighbors && continue
    args = GridInterface._fwd_args(Ts)
    @eval GridInterface.$f(w::LeakyWrapper, $(GridInterface._fwd_sig(Ts)...); kw...) =
        GridInterface.$f(w.grid, $(args...); kw...)
end
GridInterface.convertid(::Type{T}, w::LeakyWrapper, c) where {T} = GridInterface.convertid(T, w.grid, c)
GridInterface.cell_boundary!(buf::AbstractVector, w::LeakyWrapper, i::Integer) =
    GridInterface.cell_boundary!(buf, w.grid, i)

"""
    Stateful(grid, scratch)
    stateful_pair(small, large) -> (Stateful(small, s), Stateful(large, s))

`cell_extent` allocates a buffer sized to the grid the shared scratch last
saw, so a call on the bigger grid costs far more than one on the smaller: the
laziness law fails (performance family), and so does the allocation-free
extent sweep.
"""
mutable struct Scratch
    seen::Int
end
struct Stateful{G} <: AbstractWrappedGrid
    grid::G
    scratch::Scratch
end
Stateful(grid) = Stateful(grid, Scratch(0))
stateful_pair(small, large) = (s = Scratch(0); (Stateful(small, s), Stateful(large, s)))
Base.parent(s::Stateful) = s.grid
function GridInterface.cell_extent(s::Stateful, i::Integer)
    s.scratch.seen = ncells(s.grid)
    buf = Vector{UInt8}(undef, 64 * s.scratch.seen)
    buf[1] = 0x01
    return cell_extent(s.grid, i)
end

end # module Mocks
