# ===========================================================================
# Point location and region queries: which cells hold a point, which cells a
# region selects. Moved here from geometry.jl (`location_is_analytic`,
# `cellat`, `cellsat`) and tree.jl (`query` and its predicates); the
# containment test they end in, `cell_contains`, stays with the geometry.
# ===========================================================================

"""
    location_is_analytic(grid) -> Bool

Whether [`cellat`](@ref) answers without a tree descent (a DGGS inverse
projection, a raster's index arithmetic). Default `false`. An analytic answer
must agree with [`cell_contains`](@ref GridInterface.Geometry.cell_contains): `cellat(g, p) == i ⇒ cell_contains(g, i, p)`
on points near edges too (a conformance law), so a grid whose true edges are
curved densifies its boundary.
"""
location_is_analytic(grid) = false

"""
    cellat(grid, p) -> Union{Int,Nothing}

Index of a cell containing point `p` (a `UnitSphericalPoint` on spherical
grids; anything else is refused), or `nothing`. Always available: an analytic
grid overrides it; any other grid gets the tree-backed fallback (descend
`treeify(grid; leaf_capacity = ForQueries())` by extent, then [`cell_contains`](@ref GridInterface.Geometry.cell_contains)), which returns
the **lowest** containing index: the tie rule on shared boundaries and on
overlapping grids. An analytic answer on a tessellating grid may break a
boundary tie differently; on an overlapping grid it may be any containing cell.
"""
cellat(grid, p) = (m = best_manifold(grid); fallback_cellat(m, grid, check_point(m, p)))

"""
    cellsat(grid, p) -> Vector{Int}

Ascending indices of **every** cell containing `p` (closed cells). On an
overlapping grid this is what a `sum`/`count` rasterisation or a zonal over
disputed areas needs; on a tessellating grid it is one cell, or the cells
sharing a boundary `p` lies on. Fallback (extension): tree descent plus
[`cell_contains`](@ref GridInterface.Geometry.cell_contains).
"""
cellsat(grid, p) = (m = best_manifold(grid); fallback_cellsat(m, grid, check_point(m, p)))

# ---------------------------------------------------------------------------
# Queries: candidates by extent, then an exact predicate.
# ---------------------------------------------------------------------------

"""
    abstract type QueryPredicate

What [`query`](@ref) tests each candidate cell against. The region `r` is a
GeoInterface polygon or multipolygon (with `UnitSphericalPoint` vertices on
the sphere), an `Extents.Extent`, or (sphere) a `SphericalCap`:

| predicate | a cell is selected when |
|---|---|
| [`Intersects`](@ref)`(r)` | the closed cell and `r` share at least a point |
| [`Within`](@ref)`(r)` | the cell lies inside `r` (boundaries may touch) |
| [`Contains`](@ref)`(r)` | the cell contains all of `r` |
| [`CentroidIn`](@ref)`(r)` | [`cell_centroid`](@ref GridInterface.Geometry.cell_centroid) lies in closed `r` |

**A lon/lat `Extents.Extent{(:X,:Y)}` on the sphere** is read as DGG reads it:
the box boundary sampled every 2° or finer along its parallels and meridians,
joined by great-circle arcs, as a polygon. Candidates come from the cap that
covers it ([`query_region`](@ref)); the predicate is then exact against that
polygon. On the plane an `Extent` is the rectangle.
"""
abstract type QueryPredicate end
"Select cells sharing at least a point with the region (closed sets)."
struct Intersects{G} <: QueryPredicate
    region::G
end
"Select cells lying inside the region (touching its boundary allowed)."
struct Within{G} <: QueryPredicate
    region::G
end
"Select cells that contain the whole region."
struct Contains{G} <: QueryPredicate
    region::G
end
"Select cells whose centroid lies in the closed region."
struct CentroidIn{G} <: QueryPredicate
    region::G
end

"""
    query(grid, pred::QueryPredicate) -> Vector{Int}
    query(grid, region)                    # = query(grid, Intersects(region))

Ascending indices of the cells satisfying `pred` (see
[`QueryPredicate`](@ref) for the predicates and the reading of a lon/lat extent
on the sphere). `query(grid, region)` with a bare region selects the cells
that intersect it.

Generic method (extension): the candidates are the cells whose
[`cell_extent`](@ref GridInterface.Geometry.cell_extent) intersects the
region's covering extent ([`query_region`](@ref)), found by descending
`treeify(grid; leaf_capacity = ForQueries())`; the exact predicate then runs on
each candidate. That tree is built on every call and nothing is cached, so a
caller who queries repeatedly wraps the grid once in a [`GridAndTree`](@ref),
whose `treeify` returns its stored tree. A provider with a dedicated query
engine overrides `query(grid, pred)`.
"""
query(grid, pred::QueryPredicate) = fallback_query(best_manifold(grid), grid, pred)
query(grid, region) = query(grid, Intersects(region))

"""
    query_candidates(grid, region) -> Vector{Int}

Ascending indices of the cells whose [`cell_extent`](@ref GridInterface.Geometry.cell_extent) intersects the
covering extent of `region` (no exact test: a superset of every predicate's
answer).
"""
function query_candidates(grid, region)
    m = best_manifold(grid)
    q = query_region(m, region)
    out = Int[]
    STI.depth_first_search(e -> Extents.intersects(e, q), treeify(grid; leaf_capacity=ForQueries())) do i
        push!(out, i)
        nothing
    end
    return sort!(out)
end

"""
    query_region(manifold, region)

The covering extent of `region` in the grid's own extent type. Identity for an
extent of the right type; the extension maps a lon/lat `Extents.Extent` to a
covering `SphericalCap` on the sphere and a polygon to its covering extent.
"""
query_region(m, region) = fallback_region_extent(m, region)
query_region(::Any, ext::Extents.Extent) = ext
query_region(::Any, ext::SphericalCap) = ext

# ---------------------------------------------------------------------------
# A grid paired with a tree (`GridAndTree`, tree.jl) locates and queries by
# descending its stored tree.
# ---------------------------------------------------------------------------

# The grid's own analytic answer if it has one; otherwise the tree-backed
# fallback on the pair itself, whose `treeify` is the stored tree.
cellat(g::GridAndTree, p) = location_is_analytic(g.grid) ? cellat(g.grid, p) :
    fallback_cellat(best_manifold(g), g, check_point(best_manifold(g), p))
cellsat(g::GridAndTree, p) = fallback_cellsat(best_manifold(g), g, check_point(best_manifold(g), p))
query(g::GridAndTree, pred::QueryPredicate) = fallback_query(best_manifold(g), g, pred)
query(g::GridAndTree, region) = query(g, Intersects(region))

# --- Wrapper forwards (forwarding.jl) ---------------------------------------
forward_wrapped!(@__MODULE__, :location,
    (:location_is_analytic, ()), (:cellat, (Any,)), (:cellsat, (Any,)),
    (:query, (QueryPredicate,)), (:query, (Any,)))
