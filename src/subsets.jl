# ===========================================================================
# Subsets and chunks: a subset is a grid that remembers its parent; a chunking
# is a declared partition into subsets.
# ===========================================================================

"""
    Subset(parent, cells; root = nothing)

The cells of `parent` at the strictly ascending indices `cells` (any
`AbstractVector{Int}`; a `UnitRange` stays a range, a lazy vector stays lazy).
A grid with its own dense order `1:length(cells)`; geometry, identity and traits
forward to the parent. `root` optionally names a node of the parent's own
structure (a block, a tile, a coarser cell) that covers every member: the
subset stores it for the parent's methods, which may read it to answer
[`subset_extent`](@ref) in O(1) or to start a tree at that node. GridInterface
itself never reads it.

Three index spaces: local (`1:ncells(s)`), parent ([`parentindices`](@ref)),
complete ([`globalindex`](@ref)).
"""
struct Subset{G,V<:AbstractVector{Int},R}
    parent::G
    cells::V
    root::R
    function Subset(parent::G, cells::V; root::R=nothing) where {G,V<:AbstractVector{Int},R}
        n = ncells(parent)
        if !isempty(cells)
            (1 <= first(cells) && last(cells) <= n) ||
                throw(ArgumentError("subset indices must lie in 1:$n"))
            is_strictly_ascending(cells) ||
                throw(ArgumentError("subset indices must be strictly ascending"))
        end
        return new{G,V,R}(parent, cells, root)
    end
end
isgrid(::Subset) = true
Base.broadcastable(s::Subset) = Ref(s)
function Base.show(io::IO, s::Subset)
    print(io, "Subset(", _cellcount(s), " of ")
    _show_inner(io, s.parent)
    print(io, ")")
end
function Base.show(io::IO, ::MIME"text/plain", s::Subset)
    _show_header(io, s, string(ncells(s), " of ", ncells(s.parent), " cells"))
    print(io, "\n  cells: ")
    _show_ends(io, s.cells)
    print(io, "\n  parent: ")
    _show_inner(io, s.parent)
end

"""
    subset(grid, cells)

The subset of `grid` at indices `cells` (strictly ascending indices or a
range). The representation is free: providers return their own subset types
(a raster tile, a DGG `PartialGrid`); the generic one is [`Subset`](@ref).
Typed ids are accepted and resolved through `localindex`.
"""
subset(grid, cells::AbstractVector{<:Integer}) = Subset(grid, _intvec(cells))
subset(grid, cells::AbstractVector) =
    Subset(grid, sort!([_pos(grid, c) for c in cells]))

Base.parent(s::Subset) = s.parent

parentindices(s::Subset) = s.cells   # the generic, for provider subsets, is in identity.jl

gridrelation(::Subset) = ParentGrid()
GOC.best_manifold(s::Subset) = best_manifold(s.parent)
for f in (:cellshape, :tessellation, :has_analytic_location,
          :has_analytic_neighbors, :cellidtypes, :edgekind, :has_expensive_cell_geometry)
    @eval $f(s::Subset) = $f(s.parent)
end
# one method per core hint as well, so these beat the core's `(Any, Balanced)` forms
for H in (:LeafHint, :Balanced, :ForSweeps, :ForQueries)
    @eval leaf_capacity(s::Subset, h::$H) = leaf_capacity(s.parent, h)
end
convertid(::Type{T}, s::Subset, c) where {T} = convertid(T, s.parent, c)

ncells(s::Subset) = length(s.cells)

Base.@propagate_inbounds function _ppos(s::Subset, i::Integer)
    @boundscheck (1 <= i <= length(s.cells)) || _throw_bounds(s, i)
    return @inbounds s.cells[i]
end

cell_id(s::Subset, i::Integer) = cell_id(s.parent, _ppos(s, i))

# parent index -> local index
@inline function _local_of_parent(s::Subset, p::Int)
    cs = s.cells
    if cs isa AbstractUnitRange
        return p in cs ? p - first(cs) + 1 : nothing
    end
    k = searchsortedfirst(cs, p)
    return (k <= length(cs) && @inbounds(cs[k]) == p) ? k : nothing
end
_ismember(s::Subset, p::Int) = _local_of_parent(s, p) !== nothing

function localindex(s::Subset, c)
    p = localindex(s.parent, c)
    p === nothing && return nothing
    return _local_of_parent(s, p)
end
function localindex(s::Subset, c::Integer)
    p = localindex(s.parent, c)
    p === nothing && return nothing
    return _local_of_parent(s, p)
end
globalindex(s::Subset, c) = localindex(s, c) === nothing ? nothing : globalindex(s.parent, c)

# A subset already stores its parent indices: no id round trip, no `Nothing`.
_toglobal(::ParentGrid, s::Subset, i) = _resolve(s.parent, _ppos(s, i), GlobalIndex())

for f in (:cell_boundary, :cell_geometry, :cell_centroid, :cell_area, :cell_extent, :cell_corners)
    @eval $f(s::Subset, i::Integer) = $f(s.parent, _ppos(s, i))
end
cell_boundary!(buf::AbstractVector, s::Subset, i::Integer) = cell_boundary!(buf, s.parent, _ppos(s, i))
cell_contains(s::Subset, i::Integer, p) = cell_contains(s.parent, _ppos(s, i), p)

# Tessellating parent: locate in the parent (its tree is shared and cached) and
# map. Overlapping parent: the lowest containing *member*, from the subset's tree.
function cellat(s::Subset, p)
    tessellation(s.parent) isa Overlapping &&
        return fallback_cellat(best_manifold(s), s, check_point(best_manifold(s), p))
    j = cellat(s.parent, p)
    j === nothing && return nothing
    return _local_of_parent(s, j)
end

"""
    grid_extent(s::Subset)

Cheap by contract: the subset's parent answers it, through
[`subset_extent`](@ref)`(parent(s), s)`.
"""
grid_extent(s::Subset) = subset_extent(s.parent, s)

"""
    subset_extent(parent, s::Subset)

An extent covering every cell of subset `s` of `parent`: the hook behind
[`grid_extent`](@ref GridInterface.Trees.grid_extent)`(s)`. Default: a subset
of a subset asks its own parent, so the complete grid at the root of the chain
answers; any other parent the union of the members' `cell_extent`s, O(n) with
no tree built. A parent that can cover a subset more cheaply (from `s.root`,
from the index range of its members) adds a method for its own type.
"""
subset_extent(parent, s::Subset) = _union_extent(s)
subset_extent(parent::Subset, s::Subset) = subset_extent(parent.parent, s)
function _union_extent(g)
    e = cell_extent(g, 1)
    for i in 2:ncells(g)
        e = Extents.union(e, cell_extent(g, i))
    end
    return e
end

# ---------------------------------------------------------------------------
# Trees over subsets: the generic entry points of the restriction (restrict.jl).
# ---------------------------------------------------------------------------

# A `Subset` of this very grid restricts to its parent indices directly; any
# other subset through `parentindices`.
function subtree(grid, s::Subset; leaf_capacity=Balanced())
    parent(s) === grid || return subtree(grid, parentindices(s); leaf_capacity)
    n = Trees.leaf_capacity(grid, leaf_capacity)
    t = own_tree(grid, n)
    t === nothing && return fallback_subtree(best_manifold(grid), grid, s.cells, n)
    return MaskedCursor{false}(t, s.cells)
end

# A subset leaves its extents and its tree to GridInterface exactly where its parent does.
_isfallback(f::Union{typeof(cell_extent),typeof(treeify)}, s::Subset, ::Type{T}) where {T} =
    _isfallback(f, s.parent, T)
subtree(g::GridAndGeometry, s::Subset; leaf_capacity=Balanced()) = g.fallback_tree ?
    invoke(subtree, Tuple{Any,Subset}, g, s; leaf_capacity) : subtree(parent(g), s; leaf_capacity)

# A subset's own tree is its parent's, restricted, emitting the subset's
# local indices; a parent with no tree of its own leaves the subset its R-tree.
function treeify(s::Subset, n::Integer)
    t = own_tree(s.parent, n)
    t === nothing && return _default_treeify(s, n)
    return MaskedCursor{true}(t, s.cells)
end

# ---------------------------------------------------------------------------
# Neighbours of a subset: clipped forms (local indices) and unclipped selector
# forms (`LocalIndex()`, `GlobalIndex()`, `CellID{T}()`); the region verbs on the parent
# and the subset's parent indices.
# ---------------------------------------------------------------------------

# parent's neighbours of member i, mapped to local indices (OUTSIDE for non-members)
_local_slots(s::Subset, v) = MappedVec(j -> something(_local_of_parent(s, j), OUTSIDE), v)

neighbors(s::Subset, i::Integer; connectivity::Connectivity=Vertex()) =
    Unsentinel(_local_slots(s, neighbors(s.parent, _ppos(s, i); connectivity)))
neighbors(s::Subset, i::Integer, k::Integer; connectivity::Connectivity=Vertex()) =
    Unsentinel(_local_slots(s, neighbors(s.parent, _ppos(s, i), k; connectivity)))
ring(s::Subset, i::Integer, k::Integer; connectivity::Connectivity=Vertex()) =
    k == 0 ? Int[Int(i)] : collect(Int, Unsentinel(_local_slots(s, ring(s.parent, _ppos(s, i), k; connectivity))))
neighbors(s::Subset, i::Integer, ::LocalIndex; connectivity::Connectivity=Vertex()) =
    _local_slots(s, neighbors(s.parent, _ppos(s, i); connectivity))
neighbors(s::Subset, i::Integer, sel::GlobalIndex; connectivity::Connectivity=Vertex()) =
    neighbors(s.parent, _ppos(s, i), sel; connectivity)
neighbors(s::Subset, i::Integer, sel::CellID; connectivity::Connectivity=Vertex()) =
    neighbors(s.parent, _ppos(s, i), sel; connectivity)
maxneighbors(s::Subset, c::Connectivity) = maxneighbors(s.parent, c)
maxring(s::Subset, k::Integer, c::Connectivity=Vertex()) = maxring(s.parent, k, c)
winding(s::Subset, c::Connectivity) = winding(s.parent, c)
halo(s::Subset, k::Integer=1; connectivity::Connectivity=Vertex()) = halo(s.parent, s.cells, k; connectivity)
border(s::Subset; connectivity::Connectivity=Vertex()) = border(s.parent, s.cells; connectivity)
interior(s::Subset; connectivity::Connectivity=Vertex()) = interior(s.parent, s.cells; connectivity)

# ---------------------------------------------------------------------------
# Subset algebra (same parent), in parent space.
# ---------------------------------------------------------------------------

@noinline _throw_parent() = throw(ArgumentError("subset algebra needs subsets of the same parent"))
_sameparent(a::Subset, b::Subset) = (a.parent === b.parent || a.parent == b.parent) || _throw_parent()

"""
    union(a::Subset, b::Subset) / intersect(a, b) / setdiff(a, b) -> Subset

Set algebra on subsets of the same parent, in parent space (a merge of the
sorted parent indices; the result is a new `Subset` of that parent).
"""
Base.union(a::Subset, b::Subset) = (_sameparent(a, b); Subset(a.parent, _merge(:union, a.cells, b.cells)))
Base.intersect(a::Subset, b::Subset) = (_sameparent(a, b); Subset(a.parent, _merge(:intersect, a.cells, b.cells)))
Base.setdiff(a::Subset, b::Subset) = (_sameparent(a, b); Subset(a.parent, _merge(:setdiff, a.cells, b.cells)))

"""
    grow(s::Subset, k = 1; connectivity = Vertex()) -> Subset

`s` plus every parent cell within `k` steps of a member: `union(s, halo(s, k))`.
"""
grow(s::Subset, k::Integer=1; connectivity=Vertex()) =
    Subset(s.parent, _merge(:union, s.cells, halo(s, k; connectivity)))

# ---------------------------------------------------------------------------
# Chunks: a partition into subsets, each with a cheap covering extent.
# ---------------------------------------------------------------------------

"""
    chunks(grid) -> Union{Nothing, AbstractVector of subsets}
    chunks(grid, l) -> AbstractVector of subsets

`chunks(grid)` is the grid's **storage partition** (the tiles or blocks its data
lives in), or `nothing` when it declares none (the default). Consumers coarsen
it by grouping, or ask a provider for another partition it names by a second
argument, `chunks(grid, spec)` (a structured grid's tile shape, say). Chunk
collections are lazy (no per-chunk storage). Every chunk answers
[`grid_extent`](@ref GridInterface.Trees.grid_extent) cheaply (stored or O(1)) with an extent
covering its cells, and [`chunkat`](@ref) maps a cell index to its chunk.

Chunked results are best assembled as local blocks plus an index map
(`parentindices(chunk)`), not as full-size global matrices.
"""
chunks(grid) = nothing

"""
    chunkat(grid, i) -> Int
    chunkat(chunks, i) -> Int

The index in `chunks(grid)` of the chunk holding the cell at index `i`. O(1)
for a provider's own chunk collection (a structured grid's tiles); generic: a
scan with a membership test per chunk.
"""
chunkat(grid, i::Integer) = _chunkat(chunks(grid), grid, Int(i))
_chunkat(::Nothing, grid, i) = throw(ArgumentError("$(typeof(grid)) declares no chunks"))
_chunkat(ch, grid, i) = chunkat(ch, i)
function chunkat(ch::AbstractVector, i::Integer)
    for (k, c) in pairs(ch)
        _ismember(c, Int(i)) && return k
    end
    throw(ArgumentError("cell index $i is in no chunk"))
end
_ismember(c, p::Int) = p in parentindices(c)

# ---------------------------------------------------------------------------
# A grid with a chunking other than its storage partition.
# ---------------------------------------------------------------------------

"""
    ChunkedGrid(grid, chunks)

`grid` with `chunks` answering `chunks` (and [`chunkat`](@ref) consistently);
everything else forwards. What [`mockchunks`](@ref) returns.
"""
struct ChunkedGrid{G,C} <: AbstractWrappedGrid
    grid::G
    chunks::C
end
Base.parent(g::ChunkedGrid) = g.grid
_show_held(io::IO, g::ChunkedGrid) = print(io, "\n  chunks: ", g.chunks === nothing ? "none" : length(g.chunks))
chunks(g::ChunkedGrid) = g.chunks
chunkat(g::ChunkedGrid, i::Integer) = _chunkat(g.chunks, g, Int(i))

"""
    mockchunks(grid, chunks) -> ChunkedGrid

A grid whose `chunks` is the given partition (a vector of subsets of `grid`,
or `nothing`) instead of its storage partition, for a consumer that wants to
work in different blocks than the data is stored in. A provider may accept its
own description of a partition in place of the vector. Mirrors DiskArrays' verb
of the same name; composes with subsets and
[`GridAndTree`](@ref GridInterface.Trees.GridAndTree) in any order.
"""
mockchunks(grid, c) = ChunkedGrid(grid, c)

# --- Wrapper forwards (forwarding.jl) ---------------------------------------
# A `:trees` verb (tree.jl) on a `Subset`, next to the generic method it shadows.
forward_wrapped!(@__MODULE__, :trees, (:subtree, (Subset,)))
forward_wrapped!(@__MODULE__, :subsets,
    (:chunks, ()), (:chunks, (Any,)), (:chunkat, (Integer,)))
