# ===========================================================================
# Point location and region queries: which cells hold a point, which cells a
# region selects. Moved here from geometry.jl (`has_analytic_location`,
# `cellat`, `cellsat`) and tree.jl (`query` and its predicates); the
# containment test they end in, `cell_contains`, stays with the geometry.
# ===========================================================================

"""
    has_analytic_location(grid) -> Bool

Whether [`cellat`](@ref) answers without a tree descent (a DGGS inverse
projection, a raster's index arithmetic). Default `false`. An analytic answer
must agree with [`cell_contains`](@ref GridInterface.Geometry.cell_contains): `cellat(g, p) == i ⇒ cell_contains(g, i, p)`
on points near edges too (a conformance law), so a grid whose true edges are
curved densifies its boundary.
"""
has_analytic_location(grid) = false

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
    CentroidIn(region)

Select the cells whose [`cell_centroid`](@ref GridInterface.Geometry.cell_centroid)
lies in the closed `region`. GridInterface's own predicate: it is not a DE-9IM
relation, so DE9IM.jl has no such type. `parent(pred)` is the region, as it is
for the DE9IM.jl predicates.
"""
struct CentroidIn{G}
    region::G
end
Base.parent(p::CentroidIn) = p.region

"""
    QueryPredicate = Union{DE9IMPredicate, CentroidIn}

What [`query`](@ref) tests each candidate cell against: a DE9IM.jl predicate
(`Intersects`, `Within`, ...; DE9IM.jl's names are re-exported here) or
[`CentroidIn`](@ref). The predicate wraps the region `r`, read back with
`parent(pred)`: a GeoInterface polygon or multipolygon (with
`UnitSphericalPoint` vertices on the sphere), an `Extents.Extent`, or (sphere)
a `SphericalCap`. The cell is the first geometry of the relation and `r` the
second, as DE9IM.jl defines its predicates:

| predicate | a cell is selected when |
|---|---|
| `Intersects(r)` | the closed cell and `r` share at least a point |
| `Disjoint(r)` | the closed cell and `r` share no point |
| `Within(r)`, `CoveredBy(r)` | the cell lies inside `r` (boundaries may touch) |
| `Contains(r)`, `Covers(r)` | the cell contains all of `r` (boundaries may touch) |
| [`CentroidIn`](@ref)`(r)` | [`cell_centroid`](@ref GridInterface.Geometry.cell_centroid) lies in closed `r` |

A cell and a region are both areas, and for two areas `Within` and `CoveredBy`
select the same cells, as do `Contains` and `Covers`. The generic `query`
answers only these; for `Touches`, `Crosses`, `Overlaps` and `Equals` it throws
an `ArgumentError`, and a provider with its own query engine may answer them.
Keyword arguments given to a DE9IM.jl predicate (`Intersects(r; kw...)`) are
for such a provider; the generic `query` refuses them.

**A lon/lat `Extents.Extent{(:X,:Y)}` on the sphere** is read as DGG reads it:
the box boundary sampled every 2° or finer along its parallels and meridians,
joined by great-circle arcs. Candidates come from the cap that
covers it ([`query_region`](@ref)); the predicate is then exact against that
region. The box may be a band around the globe: `X = (-180, 180)`. Bounds ascend,
so a box across the antimeridian is `X = (170, 190)`, and descending bounds throw
an `ArgumentError`. On the plane an `Extent` is the rectangle.
"""
const QueryPredicate = Union{DE9IMPredicate,CentroidIn}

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

Ascending indices of the cells that may touch `region`, by comparing extents only.

Every cell that shares a point with `region` is among them, so they are a superset of the
answer of every predicate but `Disjoint`. Other cells may be too. A cell whose
[`cell_extent`](@ref GridInterface.Geometry.cell_extent) meets the covering extent of `region`, but which does
not touch `region` itself, may be left out: the nodes of the tree cover the cells under
them, not those cells' extents.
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
cellat(g::GridAndTree, p) = has_analytic_location(g.grid) ? cellat(g.grid, p) :
    fallback_cellat(best_manifold(g), g, check_point(best_manifold(g), p))
cellsat(g::GridAndTree, p) = fallback_cellsat(best_manifold(g), g, check_point(best_manifold(g), p))
query(g::GridAndTree, pred::QueryPredicate) = fallback_query(best_manifold(g), g, pred)
query(g::GridAndTree, region) = query(g, Intersects(region))

# --- Wrapper forwards (forwarding.jl) ---------------------------------------
forward_wrapped!(@__MODULE__, :location,
    (:has_analytic_location, ()), (:cellat, (Any,)), (:cellsat, (Any,)),
    (:query, (QueryPredicate,)), (:query, (Any,)))
