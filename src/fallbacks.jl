# ---------------------------------------------------------------------------
# Hooks the GeometryOps extension fills in.
#
# The extension never adds methods to a public verb: every public verb's generic
# method calls one of these hooks, and the extension adds methods to the hook
# that dispatch on the manifold. A provider method on the public verb is always
# strictly more specific than the core's generic one, so provider methods and
# extension methods can never be ambiguous with each other.
# ---------------------------------------------------------------------------

"""
    NoGeometryBackend

Thrown when the grid has no method of its own for `verb` and the generic one
cannot run, because it is implemented in the GeometryOps extension and
GeometryOps is not loaded. The message names the two fixes: load GeometryOps,
or define `verb` for the grid. A grid meant to work without GeometryOps defines
`cell_extent(grid, i)` and `treeify(grid, n::Integer)` on top of the minimum
contract; any other verb works standalone only where the grid defines it.
"""
struct NoGeometryBackend <: Exception
    verb::Symbol
end
function Base.showerror(io::IO, e::NoGeometryBackend)
    print(io, "NoGeometryBackend: this grid has no `", e.verb, "` method of its own, and ",
        "GridInterface's generic `", e.verb, "` needs GeometryOps, which is not loaded ",
        "(or has no method for this grid's manifold). ",
        "Fix it one of two ways:\n",
        "  1. `import GeometryOps`, which activates GridInterface's generic methods; or\n",
        "  2. define `", e.verb, "` for your grid type.\n")
    if e.verb in (:cell_extent, :treeify)
        print(io, "A grid meant to work without GeometryOps must define both ",
            "`cell_extent(grid, i)` and `treeify(grid, n::Integer)`.")
    else
        print(io, "A grid meant to work without GeometryOps must define ",
            "`cell_extent(grid, i)` and `treeify(grid, n::Integer)`, plus each further ",
            "verb it wants, such as `", e.verb, "`.")
    end
end

# Each hook takes the manifold first so the extension's methods are strictly
# more specific than these stubs. No hook caches: a fallback that needs a tree
# builds `treeify(grid; leaf_capacity = ForQueries())` per call (only a
# `GridAndTree` returns a stored tree), and the dual holds its vertex table.
fallback_centroid(::Any, grid, i) = throw(NoGeometryBackend(:cell_centroid))
fallback_area(::Any, grid, i) = throw(NoGeometryBackend(:cell_area))
fallback_extent(::Any, grid, i) = throw(NoGeometryBackend(:cell_extent))
fallback_treeify(::Any, grid, n) = throw(NoGeometryBackend(:treeify))
fallback_subtree(::Any, grid, cells, n) = throw(NoGeometryBackend(:subtree))
fallback_cellat(::Any, grid, p) = throw(NoGeometryBackend(:cellat))
fallback_cellsat(::Any, grid, p) = throw(NoGeometryBackend(:cellsat))
fallback_contains(::Any, grid, i, p) = throw(NoGeometryBackend(:cell_contains))
fallback_neighbors(::Any, grid, i, conn) = throw(NoGeometryBackend(:neighbors))
fallback_vertex_table(::Any, grid) = throw(NoGeometryBackend(:cell_vertices))
fallback_query(::Any, grid, pred) = throw(NoGeometryBackend(:query))
fallback_point_extent(::Any, p) = throw(NoGeometryBackend(:cellat))
fallback_region_extent(::Any, region) = throw(NoGeometryBackend(:query))
fallback_ring_contains(::Any, ring, p) = throw(NoGeometryBackend(:vertexat))

# ---------------------------------------------------------------------------
# Spherical type contract. On a spherical or ellipsoidal manifold every point a
# grid hands out or a consumer hands in is a `UnitSphericalPoint`, and every
# cell or node extent is a `SphericalCap`. A plain 3-tuple is silently read as
# (lon, lat, z) by GeometryOps and refused by ConservativeRegridding's
# clipper, so the core refuses it up front, here, at the fallback boundary.
# ---------------------------------------------------------------------------

# `UnitSphericalPoint` is the point type of every spherical grid: a unit
# 3-vector. Boundaries, corners, centroids and query points on a `Spherical`
# manifold must be these; convert lon/lat with `UnitSphereFromGeographic()`.
# `SphericalCap` is its extent type: a centre point and an angular radius.
# `cell_extent`, tree node extents and chunk extents on a `Spherical` manifold must
# be caps; `Extents.union` and `Extents.intersects` are defined on them. Both
# are imported from UnitSphericalGeometryCore in GridInterface.jl.

"Whether manifold `m` is curved (spherical or ellipsoidal): the unit-sphere types are required."
iscurved(::Spherical) = true
iscurved(::GOC.Geodesic) = true
iscurved(::Any) = false

@noinline _throw_point_type(m, p) = throw(ArgumentError(
    "GridInterface: on $(nameof(typeof(m))) manifolds points must be " *
    "`UnitSphericalPoint`s (UnitSphericalGeometryCore), got $(typeof(p)). " *
    "Convert lon/lat with `UnitSphereFromGeographic()((lon, lat))`."))
@noinline _throw_extent_type(m, e) = throw(ArgumentError(
    "GridInterface: on $(nameof(typeof(m))) manifolds extents must be " *
    "`SphericalCap`s (UnitSphericalGeometryCore), got $(typeof(e))."))

"""
    check_point(manifold, p) -> p

`p` unchanged when its type is allowed on `manifold`; an `ArgumentError`
naming the conversion otherwise. Free on the plane; a type check on the sphere.
"""
@inline check_point(m, p) = iscurved(m) ? _check_usp(m, p) : p
@inline _check_usp(m, p::UnitSphericalPoint) = p
_check_usp(m, p) = _throw_point_type(m, p)

"""
    check_extent(manifold, e) -> e

`e` unchanged when it is a `SphericalCap` on a curved manifold (or anything on
the plane); an `ArgumentError` otherwise.
"""
@inline check_extent(m, e) = iscurved(m) ? _check_cap(m, e) : e
@inline _check_cap(m, e::SphericalCap) = e
_check_cap(m, e) = _throw_extent_type(m, e)

"""
    check_ring(manifold, ring) -> ring

Point-type check for a whole ring: compile-time when the ring's element type
is concrete, one check of the first point otherwise.
"""
@inline function check_ring(m, ring)
    iscurved(m) || return ring
    eltype(ring) <: UnitSphericalPoint && return ring
    isempty(ring) || _check_usp(m, first(ring))
    return ring
end
