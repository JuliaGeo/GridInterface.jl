# ===========================================================================
# Tree family: you get a SpatialTreeInterface tree from a grid.
#
# Consumers ask the tree only traversal questions (children, extents, the
# cell indices its leaves emit). Cell count, polygons and manifold are asked of the
# grid. What flows into an engine is therefore a grid paired with a tree:
# `GridAndTree(grid, treeify(grid))`, defined at the end of this file.
# ===========================================================================

"""
    abstract type LeafHint

What a tree is for; [`treeify`](@ref) asks the grid for the leaf size that
suits it through [`leaf_capacity`](@ref)`(grid, hint)`:

| hint | leaf size (core default) | for |
|---|---|---|
| [`Balanced`](@ref)`()` | 4 | mixed use (the default) |
| [`ForSweeps`](@ref)`()` | 8 | dual-tree sweeps (a regridder): bucketed leaves |
| [`ForQueries`](@ref)`()` | 1 | point location and queries: the finest tree in O(1) |
"""
abstract type LeafHint end
"The default intent: a middle ground between sweeps and queries."
struct Balanced <: LeafHint end
"Dual-tree sweeps: leaves of several cells, so that a sweep visits fewer node pairs."
struct ForSweeps <: LeafHint end
"Point location and queries: the finest tree the provider has in O(1)."
struct ForQueries <: LeafHint end

"""
    treeify(grid; leaf_capacity = Balanced())
    treeify(grid, hint::LeafHint)
    treeify(grid, n::Integer)

A SpatialTreeInterface tree whose leaves emit `grid`'s cell indices, each exactly
once. The keyword names the intent (a [`LeafHint`](@ref)) or a leaf size; the
core turns an intent into a number with [`leaf_capacity`](@ref)`(grid, hint)`
and calls the integer form, which is the provider's seam: a provider defines
`treeify(g, n::Integer)` (its one tree builder) and `leaf_capacity(g, hint)`
for the intents it tunes; a provider with trees of different kinds may catch
an intent directly with `treeify(g, ::ForQueries)`. A
[`GridAndTree`](@ref) ignores both and returns its stored tree.

Generic integer form: an STR R-tree with node capacity `n` (extension),
O(n log n) to build: wrap it once in [`GridAndTree`](@ref) to reuse it. Its
leaves are the cells' [`cell_extent`](@ref GridInterface.Geometry.cell_extent)
boxes on the plane. On the sphere a leaf is the box of the cell's polygon,
which is tighter than the box of a cap. A grid with
[`CurvedEdges`](@ref GridInterface.Geometry.CurvedEdges) keeps the box of its
`cell_extent` there, since its cells are more than their polygons.

A provider's method must take `n::Integer`. One typed `n::Int` misses the
other integer types GridInterface passes ([`SubtreeCapacity`](@ref) from
[`subtree`](@ref), for one), so the generic form throws an `ArgumentError`
naming the fix when it is reached for a grid type that has such a method.
"""
treeify(grid; leaf_capacity=Balanced()) = treeify(grid, leaf_capacity)
treeify(grid, hint::LeafHint) = treeify(grid, leaf_capacity(grid, hint))
treeify(grid, n::Integer) = (_check_integer_seam(grid, n); _default_treeify(grid, n))

# The generic integer form was reached. If the grid type has a `treeify` method
# of its own for `Int`, that method is typed too narrowly to have caught `n`,
# and going on would silently swap the provider's tree for an R-tree.
function _check_integer_seam(grid, n)
    G = typeof(grid)
    _has_own_int_treeify(G) || return nothing
    throw(ArgumentError(string(
        "`treeify(::", nameof(G), ", n::Int)` is defined, but GridInterface called `treeify` with n::",
        typeof(n), ", which that method does not accept, so the grid's own tree would be ",
        "skipped. Declare the method as `treeify(grid::", nameof(G), ", n::Integer)` instead ",
        "(`subtree` passes a `SubtreeCapacity <: Integer`, and callers may pass any Integer).")))
end
function _has_own_int_treeify(G)
    m = which(treeify, Tuple{G,Int})
    return Base.unwrap_unionall(m.sig).parameters[2] !== Any
end

"""
    SubtreeCapacity(n) <: Integer

The leaf size [`subtree`](@ref) hands `treeify(grid, n)` when it asks for the
grid's own tree to restrict. A provider's `treeify(g, n::Integer)` reads it as
the integer `n` (it converts, promotes and compares as one); the generic
`treeify` answers `nothing` where it would otherwise build the R-tree over the
whole grid, since a subtree then builds its R-tree over just the cells instead.
So the two generic paths share one builder (`_default_treeify`), and the
exception costs no dispatch of its own.
"""
struct SubtreeCapacity <: Integer
    n::Int
end
(::Type{T})(c::SubtreeCapacity) where {T<:Integer} = T(c.n)
Base.promote_rule(::Type{SubtreeCapacity}, ::Type{T}) where {T<:Integer} = promote_type(Int, T)

# The one generic tree builder, shared by `treeify` and `subtree`: the R-tree
# over the whole grid. It costs O(ncells), and a `SubtreeCapacity` turns it
# into `nothing`.
_default_treeify(grid, n::Integer) = _whole_rtree(grid, n)
_whole_rtree(grid, n::Integer) = fallback_treeify(best_manifold(grid), grid, Int(n))
_whole_rtree(grid, ::SubtreeCapacity) = nothing

"""
    own_tree(grid, n::Integer) -> tree or nothing

The tree `subtree` restricts: `treeify(grid, n)`, unless that would be
GridInterface's R-tree over the whole grid (`nothing`; see
[`SubtreeCapacity`](@ref)).
"""
own_tree(grid, n::Integer) = treeify(grid, SubtreeCapacity(Int(n)))

"""
    leaf_capacity(grid, hint::LeafHint) -> Int
    leaf_capacity(grid, n::Integer) -> Int

How many cells a leaf of `treeify(grid, hint)` holds: the R-tree's node
capacity, a structured grid's quadtree leaf, a provider's own bucket. Core
defaults: `Balanced` 4, `ForSweeps` 8, `ForQueries` 1; a provider overrides
them per intent. Never read inside a node: only `treeify` consumes it.

An integer is the leaf size itself and comes back as an `Int`. So
`leaf_capacity(grid, x)` resolves a `leaf_capacity` keyword, whether `x` is an
intent or a number.
"""
leaf_capacity(grid, ::Balanced) = 4
leaf_capacity(grid, ::ForSweeps) = 8
leaf_capacity(grid, ::ForQueries) = 1
leaf_capacity(grid, n::Integer) = Int(n)

"""
    subtree(grid, cells; leaf_capacity = Balanced())
    subtree(grid, s::Subset; leaf_capacity = Balanced())

A tree over the cells at indices `cells` of `grid` whose leaves emit
**`grid`'s** indices (parent indices): the grid's own tree,
`treeify(grid; leaf_capacity)`, restricted to `cells` by a
[`MaskedCursor`](@ref), whatever package built that tree. The restriction
keeps `cells` lazy (a range stays a range), prunes children by
[`index_span`](@ref), filters leaves by membership and starts at the
deepest node that alone may hold members, so a chunk roots at its own node in
O(depth). `cells` must be strictly ascending (an unsorted vector is sorted
first); a [`Subset`](@ref GridInterface.Subsets.Subset) of this very grid restricts to its parent indices.

Dispatch on the collection lets a typed one build in O(1): a raster tile type
starts the provider's quadtree at the tile, a provider's chunk its tree at the
chunk's own node. The exception is a grid with no tree of its own, whose
`treeify` would be GridInterface's R-tree over the whole grid (see
[`SubtreeCapacity`](@ref)): its subtree is the R-tree over just `cells`.

The keyword is [`treeify`](@ref)'s: a [`LeafHint`](@ref), turned into a leaf
size by [`leaf_capacity`](@ref)`(grid, hint)`, or the leaf size itself.
"""
function subtree(grid, cells::AbstractVector{<:Integer}; leaf_capacity=Balanced())
    n = Trees.leaf_capacity(grid, leaf_capacity)
    t = own_tree(grid, n)
    t === nothing && return fallback_subtree(best_manifold(grid), grid, cells, n)
    return MaskedCursor{false}(t, _ascending(cells))
end

"""
    split_weight(node) -> Real

SpatialTreeInterface's weight of a node (its number of entries, or an
estimate that never grows going down the tree), by which a dual traversal
chooses the side to open. GridInterface adds methods for its own trees and
wrappers: a quadtree block's cell count, a
[`GridAndTree`](@ref)'s stored tree's weight, a [`MaskedCursor`](@ref)'s
span overlap with its members.
"""
split_weight

"""
    subtree_indices(node) -> AbstractVector{<:Integer}

SpatialTreeInterface's leaf indices under `node`, in traversal order, without
computing extents. GridInterface's trees answer in O(1) where the leaves
occupy a contiguous window (a quadtree block); a
[`MaskedCursor`](@ref) answers the members under the node.
"""
subtree_indices

"""
    grid_extent(grid)

An extent covering every cell of `grid` (an `Extents.Extent` box on the plane, a
`SphericalCap` on the sphere). Cheap by contract for chunks (stored or O(1)).
Generic: the root extent of `treeify(grid)`. Named `grid_extent` rather than
`extent` to avoid colliding with `Extents.extent`.
"""
grid_extent(grid) = STI.node_extent(treeify(grid))

# ---------------------------------------------------------------------------
# A grid paired with a tree: the unit engines consume.
# ---------------------------------------------------------------------------

"""
    GridAndTree(grid, tree)
    GridAndTree(grid; leaf_capacity = Balanced())   # = GridAndTree(grid, treeify(grid; leaf_capacity))

What flows into an engine (a conservative regridder, a chunked plan): a grid
paired with a tree. Engines ask the tree traversal questions and the grid
everything else (cells, polygons, areas, manifold), so the tree itself needs
no reference back to its grid. The pair forwards every grid verb to `grid`,
returns `tree` from `treeify` whatever the hint or capacity, and forwards
`split_weight` and `subtree_indices` to `tree`. Point location and queries on
the pair descend the stored tree.

Wrap once to reuse an expensive tree (an R-tree, a cap-cached cursor, a
provider's own tree) wherever a grid is accepted: this is the only tree cache
in GridInterface. With `tree = subtree(grid, cells)` the leaves emit `grid`'s
cell indices.

A tree does not survive chunking: `chunks` and `subtree` of the pair answer for
the inner grid. Cache per chunk instead, as `GridAndTree(chunk, treeify(chunk))`.
"""
struct GridAndTree{G,T} <: AbstractWrappedGrid
    grid::G
    tree::T
end
GridAndTree(grid; leaf_capacity=Balanced()) = GridAndTree(grid, treeify(grid; leaf_capacity))

Base.parent(g::GridAndTree) = g.grid
_show_held(io::IO, g::GridAndTree) = print(io, "\n  tree: ", nameof(typeof(g.tree)))
treeify(g::GridAndTree; kw...) = g.tree
treeify(g::GridAndTree, ::LeafHint) = g.tree
treeify(g::GridAndTree, ::Integer) = g.tree
split_weight(g::GridAndTree) = split_weight(g.tree)
subtree_indices(g::GridAndTree) = subtree_indices(g.tree)
grid_extent(g::GridAndTree) = STI.node_extent(g.tree)

# --- The tree of a grid paired with its polygons ------------------------------
# A grid that leaves its tree to GridInterface gets the R-tree over the pair.
# The leaf boxes then come from the stored polygons, and the grid's own
# `cell_geometry` is not called again. A grid with a tree of its own keeps it.
_has_fallback_tree(grid) = all(T -> _isfallback(treeify, grid, T), (Int, Balanced, ForSweeps, ForQueries))
treeify(g::GridAndGeometry, hint::LeafHint) =
    g.fallback_tree ? treeify(g, leaf_capacity(g, hint)) : treeify(parent(g), hint)
treeify(g::GridAndGeometry, n::Integer) = g.fallback_tree ? _whole_rtree(g, n) : treeify(parent(g), n)
subtree(g::GridAndGeometry, cells::AbstractVector{<:Integer}; leaf_capacity=Balanced()) = g.fallback_tree ?
    invoke(subtree, Tuple{Any,AbstractVector{<:Integer}}, g, cells; leaf_capacity) : subtree(parent(g), cells; leaf_capacity)
grid_extent(g::GridAndGeometry) = g.fallback_tree ? STI.node_extent(treeify(g)) : grid_extent(parent(g))

# --- Wrapper forwards (forwarding.jl) ---------------------------------------
forward_wrapped!(@__MODULE__, :trees,
    (:leaf_capacity, (LeafHint,)), (:leaf_capacity, (Balanced,)), (:leaf_capacity, (ForSweeps,)),
    (:leaf_capacity, (ForQueries,)), (:treeify, (LeafHint,)), (:treeify, (Integer,)),
    (:subtree, (AbstractVector{<:Integer},)), (:grid_extent, ()))
# `(:subtree, (Subset,))` needs `Subset`: registered in subsets.jl.
