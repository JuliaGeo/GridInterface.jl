"""
    GridInterface.Geometry

The cells as shapes: the shape and edge traits ([`cellshape`](@ref),
[`edgekind`](@ref)), the geometry of one cell ([`cell_boundary`](@ref),
[`cell_geometry`](@ref), [`cell_extent`](@ref), areas, centroids, corners),
the tessellation law and the containment test [`cell_contains`](@ref). Two
types store polygons: [`GridAndGeometry`](@ref) pairs any grid with the polygon
of every cell, and [`PolygonVectorGrid`](@ref) is a vector of polygons as a grid.
"""
module Geometry

import ..GridInterface: AbstractWrappedGrid, GI, Manifold, UnitSphericalPoint, _has_fallback_tree, _isfallback,
    _show_header, _show_line, _throw_bounds, best_manifold, check_point,
    isgrid, iscurved, fallback_area, fallback_centroid, fallback_contains, fallback_extent,
    forward_wrapped!, ncells
import ..Indices: AbstractCellID, localindex

include("../geometry.jl")
include("../stored_geometry.jl")
include("../polygon_grid.jl")

export CellShape, Polygonal, SingleRing, ConvexCells, SimpleCells, GeneralCells, cellshape
export EdgeKind, GeodesicEdges, CurvedEdges, edgekind
export cell_geometry, cell_boundary, cell_boundary!, cell_corners, cell_centroid, cell_area, cell_extent
export cellsize, has_expensive_cell_geometry, isglobal
export Tessellation, Tessellating, Overlapping, tessellation
export cell_contains
export GridAndGeometry, PolygonVectorGrid

end
