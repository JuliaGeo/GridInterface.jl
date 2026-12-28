"""
    GridInterface.Location

Point location and region queries: which cell holds a point ([`cellat`](@ref),
[`cellsat`](@ref), [`has_analytic_location`](@ref)) and which cells a region
selects ([`query`](@ref) with a [`QueryPredicate`](@ref),
[`query_candidates`](@ref)). Both descend a tree and end in
[`cell_contains`](@ref GridInterface.Geometry.cell_contains).
"""
module Location

import ..GridInterface: Extents, SphericalCap, best_manifold, check_point, fallback_cellat,
    fallback_cellsat, fallback_query, fallback_region_extent, forward_wrapped!, STI
import ..Trees: ForQueries, GridAndTree, treeify
# The spatial predicates of `query` are DE9IM.jl's, shared with every other
# package that takes one; this family re-exports them. `CentroidIn` is its own.
import DE9IM
import DE9IM: DE9IMPredicate, Intersects, Disjoint, Contains, Within, Covers, CoveredBy, Touches,
    Crosses, Overlaps, Equals

include("../location.jl")

export has_analytic_location, cellat, cellsat
export query, query_candidates, query_region, QueryPredicate, CentroidIn
export DE9IMPredicate, Intersects, Disjoint, Contains, Within, Covers, CoveredBy, Touches, Crosses,
    Overlaps, Equals

end
