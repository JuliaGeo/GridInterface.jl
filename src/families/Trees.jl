"""
    GridInterface.Trees

SpatialTreeInterface trees over a grid's cells: [`treeify`](@ref) and its
leaf-size intents ([`LeafHint`](@ref)), [`subtree`](@ref) over some of the
cells (the restriction, [`MaskedCursor`](@ref), pruned by
[`index_span`](@ref)), [`grid_extent`](@ref), and [`GridAndTree`](@ref),
the grid paired with a tree that engines consume.
"""
module Trees

import ..GridInterface: AbstractWrappedGrid, STI, split_weight, subtree_indices, _has_fallback_tree, _intvec, _isfallback, _show_held,
    is_strictly_ascending, best_manifold, fallback_subtree, fallback_treeify, forward_wrapped!

import ..Geometry: GridAndGeometry

include("../tree.jl")
include("../restrict.jl")

export LeafHint, Balanced, ForSweeps, ForQueries, treeify, leaf_capacity, subtree, grid_extent
export index_span, span_range, span_mayhold, span_inside, LatticeBlock, MaskedCursor
export GridAndTree

end
