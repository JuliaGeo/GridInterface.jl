"""
    GridInterface.Geometry

The cells as shapes: the shape and edge traits ([`cellshape`](@ref),
[`edgekind`](@ref)), the geometry of one cell ([`cell_boundary`](@ref),
[`cell_geometry`](@ref), [`cell_extent`](@ref), areas, centroids, corners),
the tessellation law and the containment test [`cell_contains`](@ref).
"""
module Geometry

import ..GridInterface: AbstractWrappedGrid, GI, UnitSphericalPoint, best_manifold, check_point,
    fallback_area, fallback_centroid, fallback_contains, fallback_extent, forward_wrapped!, ncells
import ..Indices: AbstractCellID, localindex

include("../geometry.jl")

export CellShape, Polygonal, SingleRing, ConvexCells, SimpleCells, GeneralCells, cellshape
export EdgeKind, GeodesicEdges, CurvedEdges, edgekind
export cell_geometry, cell_boundary, cell_boundary!, cell_corners, cell_centroid, cell_area, cell_extent
export cellsize, has_expensive_cell_geometry, isglobal
export Tessellation, Tessellating, Overlapping, tessellation
export cell_contains

end
