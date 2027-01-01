"""
    GridInterface.Vertices

Vertex identity and the dual grid: typed keys ([`VertexKey`](@ref)) and the
dense numbering `1:nvertices(grid)`, the incidence between cells and vertices,
[`dual`](@ref), and [`GridAndVertices`](@ref), a grid paired with its vertex
precomputation. Conforming single-ring grids only ([`conformity`](@ref)).
"""
module Vertices

import ..GridInterface: AbstractWrappedGrid, FuncVec, GOC, MappedVec, Planar, Spherical,
    _fwd_args, _fwd_sig, _show_header, _show_held, _show_inner, _throw_bounds, best_manifold, check_point, isgrid,
    fallback_ring_contains, fallback_vertex_table, forward_wrapped!, ncells
import ..Indices: OUTSIDE
import ..Geometry: CellShape, SimpleCells, SingleRing, Tessellating, Tessellation, _coords, _near,
    cell_boundary, cell_centroid, cell_contains, cell_corners, cellshape, isglobal, tessellation
import ..Location: cellat, has_analytic_location
import ..Neighbors: neighbors

include("../dual.jl")

export Conformity, Conforming, NonConforming, conformity
export VertexKey, has_analytic_vertices, has_analytic_vertex_numbering
export nvertices, cell_vertices, vertex_cells, vertex_point, vertex_isopen, vertex_key, vertex_index,
    cell_vertex_keys, vertexat
export DualGrid, dual, dual_ring_cells, GridAndVertices

end
