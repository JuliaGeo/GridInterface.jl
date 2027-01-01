# ===========================================================================
# Neighbours: every polygonal grid has them; a trait says whether they are
# analytic or derived. DGG's contract, lifted, plus the disc form.
# ===========================================================================

"""
    abstract type Connectivity

Which cells count as adjacent: [`Vertex`](@ref) or [`Edge`](@ref).
"""
abstract type Connectivity end
"Cells sharing at least a vertex (Moore). The default."
struct Vertex <: Connectivity end
"Cells sharing a whole edge (von Neumann)."
struct Edge <: Connectivity end

"""
    abstract type Winding

The order [`neighbors`](@ref) returns, answered by [`winding`](@ref).
"""
abstract type Winding end
"Neighbours come counter-clockwise around the cell, seen from outside the sphere / from above the plane."
struct CounterClockwise <: Winding end
"Neighbours come clockwise."
struct Clockwise <: Winding end
"Neighbours come in a deterministic, documented order that is not a rotation."
struct CustomOrder <: Winding end
"No order is promised."
struct Unordered <: Winding end

"""
    has_analytic_neighbors(grid) -> Bool

Cheapness trait: `true` when [`neighbors`](@ref) is answered from the grid's own
structure. A consumer sweeping many times over a grid where this is `false`
should precompute an adjacency once.
"""
has_analytic_neighbors(grid) = false

"""
    maxneighbors(grid, connectivity = Vertex()) -> Union{Int,Nothing}
    maxneighbors(grid, k, connectivity) -> Union{Int,Nothing}

Capacity hint for static stencil buffers: an upper bound on
`length(neighbors(grid, i; connectivity))`, or (three-argument form) on the
disc `length(neighbors(grid, i, k; connectivity))`, which is the sum of
[`maxring`](@ref) over `1:k`. `nothing` means unbounded/undeclared.
"""
maxneighbors(grid, ::Connectivity) = nothing
maxneighbors(grid) = maxneighbors(grid, Vertex())
function maxneighbors(grid, k::Integer, conn::Connectivity=Vertex())
    k >= 0 || throw(ArgumentError("disc radius must be non-negative"))
    total = 0
    for j in 1:k
        m = maxring(grid, j, conn)
        m === nothing && return nothing
        total += m
    end
    return total
end

"""
    maxring(grid, k, connectivity = Vertex()) -> Union{Int,Nothing}

Upper bound on `length(ring(grid, i, k; connectivity))`. Generic: `1` for
`k == 0`, `maxneighbors(grid, connectivity)` for `k == 1`, `nothing` beyond
(a provider with a ring law, e.g. `6k` on a hexagonal grid, declares it).
"""
function maxring(grid, k::Integer, conn::Connectivity=Vertex())
    k == 0 && return 1
    k == 1 && return maxneighbors(grid, conn)
    return nothing
end

"""
    winding(grid, connectivity = Vertex()) -> Winding

The order [`neighbors`](@ref) returns. A grid does not have to define it; the
default is whatever is true of the `neighbors` method the grid ends up with:

- `Unordered()` for a grid that defines its own `neighbors`, since nothing is
  known about its order. This is always safe: consumers only rely on an order
  that is declared. Declare `CounterClockwise()` (or another [`Winding`](@ref))
  to promise more.
- `CounterClockwise()` for a tessellating single-ring grid that leaves
  `neighbors` to the geometric fallback, which sorts by azimuth, starting at
  the edge from corner 1 to corner 2.
- `Unordered()` for any other grid on the fallback (general cells, or an
  overlapping grid of any cell shape), whose neighbours are the cells that touch
  or overlap the cell and have no ring order.

Define the two-argument method, `winding(grid, ::Connectivity)`; the
one-argument form calls it with `Vertex()`.

On conforming single-ring grids, `CounterClockwise` Edge winding promises
increasing boundary-edge indices, where edge `k` runs from
`cell_corners(grid, i)[k]` to the next corner (wrapping at the end). Edges
without a neighbour, including neighbours clipped out of a [`Subset`](@ref GridInterface.Subsets.Subset),
are omitted. When every edge has a neighbour, neighbour `k` lies across edge
`k`. The compact vector has no placeholders for missing edges.
"""
winding(grid, conn::Connectivity) = _default_winding(cellshape(grid), grid)
winding(grid) = winding(grid, Vertex())
# (on an overlapping grid the neighbours are the cells that touch or overlap: no ring order)
_default_winding(::SingleRing, grid) =
    _uses_neighbor_fallback(grid) && tessellation(grid) isa Tessellating ? CounterClockwise() : Unordered()
_default_winding(::CellShape, grid) = Unordered()

# Whether `neighbors` on this grid type resolves to the generic (geometric fallback) method.
_uses_neighbor_fallback(grid) = _uses_nbr_fb(typeof(grid))
function _uses_nbr_fb(G)
    m = which(neighbors, Tuple{G,Int})
    return Base.unwrap_unionall(m.sig).parameters[2] === Any
end

"""
    neighbors(grid, i; connectivity = Vertex()) -> AbstractVector{Int}
    neighbors(grid, i, k::Integer; connectivity = Vertex())        # the disc
    neighbors(grid, i, LocalIndex(); connectivity = Vertex())      # as local indices
    neighbors(grid, i, GlobalIndex(); connectivity = Vertex())     # as complete-grid indices
    neighbors(grid, i, CellID{T}(); connectivity = Vertex())       # as ids of type T

Indices of the cells sharing an edge (`Edge()`) or at least a vertex
(`Vertex()`) with cell `i`, excluding `i`. The disc form returns every cell
within `k` steps, rings `1:k` concatenated, nearest first. Analytic grids
override them; any other polygonal grid gets the geometric fallback
(extension): on tessellating `SingleRing` grids, cells sharing boundary points
(ordered CCW); on `GeneralCells` grids, and on every grid that declares
[`Overlapping`](@ref GridInterface.Geometry.Overlapping), cells **touching** cell `i` (sharing boundary
or overlapping in area), `Unordered`, and `Edge`/`Vertex` coincide.

On a [`Subset`](@ref GridInterface.Subsets.Subset) the plain and disc forms are **clipped** (local indices
of members only; distance measured in the parent); the selector forms are
**unclipped** (every parent slot: [`LocalIndex`](@ref) with
[`OUTSIDE`](@ref) for non-members, [`GlobalIndex`](@ref) as complete-grid
indices, [`CellID{T}`](@ref CellID) as ids of type `T`). `T` is one of
[`cellidtypes`](@ref GridInterface.Indices.cellidtypes); any other type throws an `ArgumentError` naming them.
A selector is an instance: a bare type (`LocalIndex`, an id type) is refused
with an `ArgumentError` naming the instance spelling.
"""
neighbors(grid, i::Integer; connectivity::Connectivity=Vertex()) =
    _neighbors(cellshape(grid), grid, Int(i), connectivity)
_neighbors(::Polygonal, grid, i, conn) = fallback_neighbors(best_manifold(grid), grid, i, conn)

neighbors(grid, i::Integer, k::Integer; connectivity::Connectivity=Vertex()) =
    _disc(grid, Int(i), Int(k), connectivity)

# Breadth-first over `neighbors`; discs are small, so membership is a linear scan.
function _disc(grid, i, k, conn)
    k >= 0 || throw(ArgumentError("disc radius must be non-negative"))
    out = Int[]
    k == 0 && return out
    lo = 0                     # out[lo+1:end] is the current frontier
    for j in neighbors(grid, i; connectivity=conn)
        j == i || j in out || push!(out, j)
    end
    for _ in 2:k
        hi = length(out)
        for c in lo+1:hi, j in neighbors(grid, out[c]; connectivity=conn)
            (j == i || j in out) || push!(out, j)
        end
        lo = hi
    end
    return out
end

# Selector forms (`LocalIndex()`, `GlobalIndex()`, `CellID{T}()`). Complete grids: every
# space is the grid's own (typed ids map lazily). Provider subsets (a DGG
# PartialGrid): through the parent, unclipped.
neighbors(grid, i::Integer, ::LocalIndex; connectivity::Connectivity=Vertex()) =
    _local_nbrs(gridrelation(grid), grid, Int(i), connectivity)
_local_nbrs(::GridRelation, grid, i, conn) = neighbors(grid, i; connectivity=conn)
function _local_nbrs(::ParentGrid, grid, i, conn)
    P = parent(grid)
    nb = neighbors(P, localindex(P, cell_id(grid, i))::Int; connectivity=conn)
    return MappedVec(j -> something(localindex(grid, cell_id(P, j)), OUTSIDE), nb)
end
neighbors(grid, i::Integer, ::GlobalIndex; connectivity::Connectivity=Vertex()) =
    _global_nbrs(gridrelation(grid), grid, Int(i), connectivity)
_global_nbrs(::GridRelation, grid, i, conn) = neighbors(grid, i; connectivity=conn)
function _global_nbrs(::ParentGrid, grid, i, conn)
    P = parent(grid)
    nb = neighbors(P, localindex(P, cell_id(grid, i))::Int; connectivity=conn)
    gridrelation(P) isa NoParent && return nb
    return MappedVec(j -> _resolve(P, j, GlobalIndex()), nb)
end
function neighbors(grid, i::Integer, ::CellID{T}; connectivity::Connectivity=Vertex()) where {T}
    _declares(grid, T) || _throw_scheme(grid, T)   # the ids are mapped lazily: refuse up front
    return _typed_nbrs(gridrelation(grid), grid, Int(i), T, connectivity)
end
# a bare type where a selector belongs
neighbors(grid, i::Integer, T::Type; connectivity::Connectivity=Vertex()) = _throw_bare_selector(T)
_typed_nbrs(::GridRelation, grid, i, T, conn) =
    MappedVec(j -> cell_id(grid, j, T), neighbors(grid, i; connectivity=conn))
function _typed_nbrs(::ParentGrid, grid, i, T, conn)
    P = parent(grid)
    nb = neighbors(P, localindex(P, cell_id(grid, i))::Int; connectivity=conn)
    return MappedVec(j -> cell_id(P, j, T), nb)
end

"""
    ring(grid, i, k; connectivity = Vertex()) -> AbstractVector{Int}

Indices of the cells at adjacency distance exactly `k` from `i` (`ring(grid, i, 0) == [i]`).
Generic method: the last ring of the disc, in discovery order (so ring 1 has the
order of `neighbors`). On a [`Subset`](@ref GridInterface.Subsets.Subset), distance is measured in the
parent and only member cells are returned, just as for the disc form of
[`neighbors`](@ref); paths may pass through non-members.
"""
function ring(grid, i::Integer, k::Integer; connectivity::Connectivity=Vertex())
    k >= 0 || throw(ArgumentError("ring distance must be non-negative"))
    k == 0 && return Int[Int(i)]
    k == 1 && return collect(Int, neighbors(grid, i; connectivity))
    inner = length(neighbors(grid, i, k - 1; connectivity))
    d = neighbors(grid, i, k; connectivity)
    return d[inner+1:end]
end

# ---------------------------------------------------------------------------
# Region verbs. The primitive is on the parent and a set of its indices, so
# the provider that owns the structure overrides it (DGG's O(border) subtree
# engines for rooted chunks); the Subset forms (subsets.jl) route through it.
# ---------------------------------------------------------------------------

@inline function _member(indices, p::Int)
    indices isa AbstractUnitRange && return p in indices
    k = searchsortedfirst(indices, p)
    return k <= length(indices) && @inbounds(indices[k]) == p
end

"""
    halo(parent, indices, k = 1; connectivity = Vertex()) -> Vector{Int}
    halo(s::Subset, k = 1; connectivity = Vertex())

Ascending **parent** indices of the cells outside the set `indices`
(ascending parent indices) within `k` steps of a member. The
three-argument form on the parent is the primitive a provider overrides; the
subset form calls it with `parentindices(s)`. A complete grid has no outside.
"""
function halo(P, indices::AbstractVector{<:Integer}, k::Integer=1; connectivity::Connectivity=Vertex())
    out = Int[]
    frontier = indices
    for _ in 1:k
        new = Int[]
        for p in frontier, q in neighbors(P, p; connectivity)
            _member(indices, q) || push!(new, q)
        end
        unique!(sort!(new))
        new = _merge(:setdiff, new, out)
        isempty(new) && break
        out = _merge(:union, out, new)
        frontier = new
    end
    return out
end
halo(grid, k::Integer=1; connectivity::Connectivity=Vertex()) = _halo(gridrelation(grid), grid, k, connectivity)
_halo(::ParentGrid, grid, k, conn) = halo(parent(grid), parentindices(grid), k; connectivity=conn)
_halo(::GridRelation, grid, k, conn) = Int[]

"""
    border(parent, indices; connectivity = Vertex()) -> Vector{Int}
    border(s::Subset; connectivity = Vertex())

Ascending **local** indices (slots `k` of `indices`) of members with a
neighbour outside the set.
"""
function border(P, indices::AbstractVector{<:Integer}; connectivity::Connectivity=Vertex())
    out = Int[]
    for (k, p) in enumerate(indices)
        any(q -> !_member(indices, q), neighbors(P, p; connectivity)) && push!(out, k)
    end
    return out
end
border(grid; connectivity::Connectivity=Vertex()) = _border(gridrelation(grid), grid, connectivity)
_border(::ParentGrid, grid, conn) = border(parent(grid), parentindices(grid); connectivity=conn)
_border(::GridRelation, grid, conn) = Int[]

"""
    interior(parent, indices; connectivity = Vertex()) -> AbstractVector{Int}
    interior(s::Subset; connectivity = Vertex())

Ascending local indices of members whose every neighbour is a member: the
complement of [`border`](@ref) in `1:length(indices)`, lazy (storage is the
border's). A complete grid's interior is `1:ncells(grid)` (a range).
"""
function interior(P, indices::AbstractVector{<:Integer}; connectivity::Connectivity=Vertex())
    return Complement(length(indices), border(P, indices; connectivity))
end
interior(grid; connectivity::Connectivity=Vertex()) = _interior(gridrelation(grid), grid, connectivity)
_interior(::ParentGrid, grid, conn) = interior(parent(grid), parentindices(grid); connectivity=conn)
_interior(::GridRelation, grid, conn) = Base.OneTo(ncells(grid))

# --- Wrapper forwards (forwarding.jl) ---------------------------------------
# `LocalIndex`, `GlobalIndex` and `CellID` are the `:indices` family's (identity.jl).
forward_wrapped!(@__MODULE__, :neighbors,
    (:has_analytic_neighbors, ()), (:maxneighbors, ()), (:maxneighbors, (Connectivity,)),
    (:maxneighbors, (Integer,)), (:maxneighbors, (Integer, Connectivity)),
    (:maxring, (Integer,)), (:maxring, (Integer, Connectivity)),
    (:winding, ()), (:winding, (Connectivity,)),
    (:neighbors, (Integer,)), (:neighbors, (Integer, Integer)),
    (:neighbors, (Integer, LocalIndex)), (:neighbors, (Integer, GlobalIndex)),
    (:neighbors, (Integer, CellID)),
    (:ring, (Integer, Integer)),
    (:halo, ()), (:halo, (Integer,)), (:halo, (AbstractVector{<:Integer},)),
    (:halo, (AbstractVector{<:Integer}, Integer)),
    (:border, ()), (:border, (AbstractVector{<:Integer},)),
    (:interior, ()), (:interior, (AbstractVector{<:Integer},)))
