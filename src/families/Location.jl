"""
    GridInterface.Location

Point location and region queries: which cell holds a point ([`cellat`](@ref),
[`cellsat`](@ref), [`location_is_analytic`](@ref)) and which cells a region
selects ([`query`](@ref) with a [`QueryPredicate`](@ref),
[`query_candidates`](@ref)). Both descend a tree and end in
[`cell_contains`](@ref GridInterface.Geometry.cell_contains).
"""
module Location

import ..GridInterface: Extents, SphericalCap, best_manifold, check_point, fallback_cellat,
    fallback_cellsat, fallback_query, fallback_region_extent, forward_wrapped!, STI
import ..Trees: ForQueries, GridAndTree, treeify

include("../location.jl")

export location_is_analytic, cellat, cellsat
export query, query_candidates, query_region, QueryPredicate, Intersects, Within, Contains, CentroidIn

end
