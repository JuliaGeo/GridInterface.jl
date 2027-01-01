"""
    GridInterface.Subsets

Subsets and chunks: a [`Subset`](@ref) is a grid that remembers its parent
and answers every family through it (its covering extent through
[`subset_extent`](@ref)); [`chunks`](@ref) is a declared partition into
subsets, and [`ChunkedGrid`](@ref) ([`mockchunks`](@ref)) a grid with a
chunking other than its storage partition.
"""
module Subsets

import ..GridInterface: AbstractWrappedGrid, Extents, GOC, MappedVec, Unsentinel, _intvec, _isfallback, _merge,
    _cellcount, _show_ends, _show_header, _show_held, _show_inner,
    is_strictly_ascending, _throw_bounds, best_manifold, check_point, isgrid,
    fallback_cellat, fallback_subtree, forward_wrapped!, ncells
import ..Indices: CellID, GlobalIndex, LocalIndex, OUTSIDE, ParentGrid, _toglobal, cell_id, cellidtypes, convertid,
    globalindex, gridrelation, localindex, parentindices, _resolve
import ..Geometry: GridAndGeometry, Overlapping, _pos, cell_area, cell_boundary, cell_boundary!, cell_centroid, cell_contains,
    cell_corners, cell_extent, cell_geometry, has_expensive_cell_geometry, cellshape, edgekind, tessellation
import ..Trees
import ..Trees: Balanced, ForQueries, ForSweeps, LeafHint, MaskedCursor, _default_treeify,
    grid_extent, leaf_capacity, own_tree, subtree, treeify
import ..Location: cellat, has_analytic_location
import ..Neighbors: Connectivity, Vertex, border, halo, interior, maxneighbors, maxring, neighbors,
    has_analytic_neighbors, ring, winding

include("../subsets.jl")

export Subset, subset, subset_extent, grow, chunks, chunkat, ChunkedGrid, mockchunks

end
