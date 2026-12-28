"""
    GridInterface.Neighbors

Adjacency: [`neighbors`](@ref) by edge or vertex ([`Connectivity`](@ref)), in
an order [`winding`](@ref) declares, discs and [`ring`](@ref)s, capacity hints
for stencil buffers, and the region verbs [`halo`](@ref), [`border`](@ref) and
[`interior`](@ref) of a set of cells.
"""
module Neighbors

import ..GridInterface: Complement, MappedVec, _merge, best_manifold, fallback_neighbors,
    forward_wrapped!, ncells
import ..Indices: CellID, GlobalIndex, GridRelation, LocalIndex, NoParent, OUTSIDE, ParentGrid, cell_id,
    _declares, _throw_bare_selector, _throw_scheme, gridrelation, localindex, parentindices, _resolve
import ..Geometry: CellShape, Polygonal, SingleRing, Tessellating, cellshape, tessellation

include("../neighbors.jl")

export Connectivity, Edge, Vertex, neighbors, ring, maxneighbors, maxring, winding, has_analytic_neighbors
export Winding, CounterClockwise, Clockwise, CustomOrder, Unordered
export halo, border, interior

end
