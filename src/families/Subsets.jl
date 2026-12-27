"""
    GridInterface.Subsets

Subsets and chunks: a [`Subset`](@ref) is a grid that remembers its parent
and answers every family through it (its covering extent through
[`subset_extent`](@ref)); [`chunks`](@ref) is a declared partition into
subsets, and [`ChunkedGrid`](@ref) ([`mockchunks`](@ref)) a grid with a
chunking other than its storage partition.
"""
module Subsets

import ..GridInterface: AbstractGrid, AbstractWrappedGrid, Extents, GOC, MappedVec, Unsentinel, _intvec, _merge,
    _strictly_ascending, _throw_bounds, best_manifold, check_point, fallback_cellat, fallback_subtree,
    forward_wrapped!, ncells
import ..Indices: Global, Index, Local, OUTSIDE, ParentGrid, _toglobal, cell_id, cellidtypes, convertid,
    globalindex, gridrelation, localindex, parentindices, toindex
import ..Geometry: Overlapping, _pos, cell_area, cell_boundary, cell_boundary!, cell_centroid, cell_contains,
    cell_corners, cell_extent, cell_geometry, cell_geometry_is_expensive, cellshape, edgekind, tessellation
import ..Trees: Balanced, ForQueries, ForSweeps, LeafHint, MaskedCursor, _capacity, _default_treeify,
    grid_extent, leaf_capacity, own_tree, subtree, treeify
import ..Location: cellat, location_is_analytic
import ..Neighbors: Connectivity, Vertex, border, halo, interior, maxneighbors, maxring, neighbors,
    neighbors_are_analytic, ring, winding

include("../subsets.jl")

export Subset, subset, subset_extent, grow, chunks, chunkat, ChunkedGrid, mockchunks

end
