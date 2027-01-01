# ===========================================================================
# Cell geometry, the shape and edge traits, the tessellation law, containment.
# ===========================================================================

"""
    abstract type CellShape

What a grid promises about every one of its cells; a type tree so consumers
dispatch on "at least this strong".

    CellShape
    └─ Polygonal                 polygon with holes, or multipolygon
       ├─ GeneralCells           anything polygonal (the default)
       └─ SingleRing             one exterior ring, no holes, non-self-intersecting
          ├─ SimpleCells         ring may be concave
          └─ ConvexCells         ring is convex and inside an open hemisphere

A consumer refuses a shape weaker than its engine needs, up front: the
spherical conservative engine needs `ConvexCells` on the destination (clip)
side only; general clipping on the sphere is not available, so a planar view of
a spherical grid is the pattern for zonal statistics over country polygons.
"""
abstract type CellShape end
"Abstract: polygonal cells (with holes, or multipolygons, allowed)."
abstract type Polygonal <: CellShape end
"Abstract: every cell is one exterior ring with no holes; [`cell_boundary`](@ref) exists."
abstract type SingleRing <: Polygonal end
"Every cell is a convex single ring inside an open hemisphere."
struct ConvexCells <: SingleRing end
"Every cell is a simple (possibly concave) single ring."
struct SimpleCells <: SingleRing end
"Cells may have holes or several parts; only [`cell_geometry`](@ref) exists."
struct GeneralCells <: Polygonal end

"""
    cellshape(grid) -> CellShape

The shape every cell of `grid` has: `ConvexCells()`, `SimpleCells()` or
`GeneralCells()`. Declared per grid, not per cell. **Required for single-ring
grids**: the default is `GeneralCells()`, which refuses [`cell_boundary`](@ref).
"""
cellshape(grid) = GeneralCells()

"""
    abstract type EdgeKind

How the points of [`cell_boundary`](@ref) relate to the cell's true edges,
answered by [`edgekind`](@ref):

- [`GeodesicEdges`](@ref): consecutive boundary points are joined by geodesics
  (great circles on the sphere, straight lines on the plane) and the boundary
  *is* the cell. Boundary points are the corners (up to repeats).
- [`CurvedEdges`](@ref): the true edges are curves (HEALPix, ISEA, A5 chart
  edges); the boundary is a densified approximation and
  [`cell_corners`](@ref) are the true corners. A plotter trusts the points; a
  consumer that needs exact edges asks the provider.
"""
abstract type EdgeKind end
"Boundary points joined by geodesics are the exact cell."
struct GeodesicEdges <: EdgeKind end
"True edges are curves; the boundary is densified."
struct CurvedEdges <: EdgeKind end

"""
    edgekind(grid) -> EdgeKind

How boundary points relate to the true edges of the cells: `GeodesicEdges()`
(the default) or `CurvedEdges()`.
"""
edgekind(grid) = GeodesicEdges()

# ---------------------------------------------------------------------------
# Zero-copy ring views.
# ---------------------------------------------------------------------------

"""
    ClosedRing(points)

Lazy view of an unclosed ring with its first point repeated at the end.
"""
struct ClosedRing{T,V<:AbstractVector{T}} <: AbstractVector{T}
    points::V
end
Base.size(r::ClosedRing) = (length(r.points) + 1,)
Base.IndexStyle(::Type{<:ClosedRing}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(r::ClosedRing, i::Int) =
    i == length(r.points) + 1 ? r.points[1] : r.points[i]

struct OneVector{T} <: AbstractVector{T}
    x::T
end
Base.size(::OneVector) = (1,)
Base.IndexStyle(::Type{<:OneVector}) = IndexLinear()
Base.@propagate_inbounds function Base.getindex(v::OneVector, i::Int)
    @boundscheck i == 1 || throw(BoundsError(v, i))
    return v.x
end

"""
    ring_polygon(boundary) -> GI.Polygon

A GeoInterface polygon over the closed view of an unclosed ring.
"""
@inline function ring_polygon(b::AbstractVector)
    ring = _linearring(ClosedRing(b))
    return _polygon(OneVector(ring))
end
# GeoInterface's constructors read the first point's traits and test the ring's
# length on every call. For a grid's two point types the traits follow from the
# type, so the wrappers are built directly, after the same test of the length.
const _GridPoint = Union{NTuple{2,Float64},UnitSphericalPoint{Float64}}
_hasz(::Type{<:NTuple{2,Float64}}) = false
_hasz(::Type{<:UnitSphericalPoint}) = true
@inline function _linearring(r::ClosedRing{P}) where {P<:_GridPoint}
    length(r) >= 3 || _throw_short_ring(length(r) - 1)
    return GI.LinearRing{_hasz(P),false,typeof(r),Nothing,Nothing}(r, nothing, nothing)
end
@noinline _throw_short_ring(n) = throw(ArgumentError(
    "a ring of $n distinct point$(n == 1 ? "" : "s") is no polygon: a cell needs at least two"))
_linearring(r) = GI.LinearRing(r)
@inline _polygon(v::OneVector{<:GI.LinearRing{Z,M,<:ClosedRing{<:_GridPoint},Nothing,Nothing}}) where {Z,M} =
    GI.Polygon{Z,M,typeof(v),Nothing,Nothing}(v, nothing, nothing)
_polygon(v) = GI.Polygon(v)
ring_polygon(b) = ring_polygon(collect(b))

# coordinates of a point as a tuple of Float64 (2 on the plane, 3 on the sphere)
@inline _coords(p::UnitSphericalPoint) = (Float64(p[1]), Float64(p[2]), Float64(p[3]))
@inline _coords(p::NTuple{2,Real}) = (Float64(p[1]), Float64(p[2]))
@inline _coords(p::NTuple{3,Real}) = (Float64(p[1]), Float64(p[2]), Float64(p[3]))
@inline _coords(p) = GI.is3d(p) ? (Float64(GI.x(p)), Float64(GI.y(p)), Float64(GI.z(p))) :
    (Float64(GI.x(p)), Float64(GI.y(p)), 0.0)
# Whether two points coincide to 1e-12 relative, in every coordinate. Two points that differ
# almost always differ in the first, so that one is tested alone and the rest without a branch.
@inline _nearcoord(x, y) = abs(x - y) <= 1e-12 * (1 + abs(x))
@inline _near(a, b) = _nearcoords(_coords(a), _coords(b))
@inline _nearcoords(x::NTuple{2,Float64}, y::NTuple{2,Float64}) = _nearcoord(x[1], y[1]) && _nearcoord(x[2], y[2])
@inline _nearcoords(x::NTuple{3,Float64}, y::NTuple{3,Float64}) =
    _nearcoord(x[1], y[1]) && (_nearcoord(x[2], y[2]) & _nearcoord(x[3], y[3]))

"""
    CollapsedRing(ring)

Lazy view of an unclosed ring with repeated points collapsed: a point equal (to
1e-12 relative) to its predecessor is skipped, and so is a last point equal to
the first. The default [`cell_corners`](@ref). Length is counted once at
construction; iteration is one pass with no allocation.
"""
struct CollapsedRing{T,V<:AbstractVector{T}} <: AbstractVector{T}
    ring::V
    n::Int
end
function CollapsedRing(r::V) where {T,V<:AbstractVector{T}}
    m = length(r)
    m == 0 && return CollapsedRing{T,V}(r, 0)
    n = 1
    @inbounds for k in 2:m
        _near(r[k], r[k-1]) || (n += 1)
    end
    # a last run equal to the first point closes the ring onto itself
    k = m
    @inbounds while k > 1 && _near(r[k], r[k-1])
        k -= 1
    end
    @inbounds (k > 1 && n > 1 && _near(r[k], r[1])) && (n -= 1)
    return CollapsedRing{T,V}(r, n)
end
Base.size(c::CollapsedRing) = (c.n,)
Base.IndexStyle(::Type{<:CollapsedRing}) = IndexLinear()
function Base.iterate(c::CollapsedRing, st=(1, 0))
    k, emitted = st
    emitted >= c.n && return nothing
    r = c.ring
    @inbounds while k > 1 && k <= length(r) && _near(r[k], r[k-1])
        k += 1
    end
    return (@inbounds(r[k]), (k + 1, emitted + 1))
end
function Base.getindex(c::CollapsedRing, i::Int)
    @boundscheck 1 <= i <= c.n || throw(BoundsError(c, i))
    for (k, p) in enumerate(c)
        k == i && return p
    end
    error("unreachable")
end

# ---------------------------------------------------------------------------
# The geometry verbs. Index-first; typed ids are accepted and resolved
# through `localindex` (which the PRD expects to be analytic).
# Providers should type the index argument `::Integer` (or `::Int`).
# ---------------------------------------------------------------------------

@noinline _refuse_boundary(grid) = throw(ArgumentError(
    "cell_boundary exists only for SingleRing grids; $(typeof(grid)) declares $(cellshape(grid)). " *
    "A single-ring grid must declare `GridInterface.cellshape(::MyGrid) = SimpleCells()` (or ConvexCells())."))
@noinline _missing_boundary(grid) = throw(ArgumentError(
    "$(typeof(grid)) declares $(cellshape(grid)) but defines no `cell_boundary`"))
@noinline _missing_geometry(grid) = throw(ArgumentError(
    "$(typeof(grid)) declares GeneralCells (the default `cellshape`) and defines no `cell_geometry`. " *
    "A single-ring grid declares `cellshape(::MyGrid) = SimpleCells()` and defines `cell_boundary`."))

"""
    cell_boundary(grid, i) -> AbstractVector of points

The exterior ring of cell `i`: counter-clockwise, **unclosed**, points on the
manifold (`UnitSphericalPoint`s on the sphere). **Required for single-ring
grids**; a general grid defines [`cell_geometry`](@ref) instead.
Exists only for `SingleRing` grids (refused otherwise). Return a static ring
(`SVector`, a tuple-backed vector) to make sweeps allocation free, or define
[`cell_boundary!`](@ref).
"""
cell_boundary(grid, i::Integer) = _cell_boundary(cellshape(grid), grid, i)
_cell_boundary(::SingleRing, grid, i) = _missing_boundary(grid)
_cell_boundary(::CellShape, grid, i) = _refuse_boundary(grid)

"""
    cell_boundary!(buf::AbstractVector, grid, i) -> buf

Non-allocating ring access: `buf` resized to and filled with
[`cell_boundary`](@ref)`(grid, i)`. The generic method copies (so it allocates
whatever `cell_boundary` allocates); a provider whose rings are computed (a
densified chart boundary) overrides it to write into `buf` directly.
"""
function cell_boundary!(buf::AbstractVector, grid, i::Integer)
    b = cell_boundary(grid, i)
    resize!(buf, length(b))
    copyto!(buf, b)
    return buf
end

"""
    cell_corners(grid, i) -> AbstractVector of points

The distinct true corners of cell `i`, counter-clockwise, unclosed. Default:
[`cell_boundary`](@ref) with repeated points collapsed (a lon/lat pole cell
lists the pole once), lazily. A grid with [`CurvedEdges`](@ref) overrides it
to return the corners without the densification points. Vertex identity and
the dual are built on corners.
"""
cell_corners(grid, i::Integer) = CollapsedRing(cell_boundary(grid, i))

"""
    cell_geometry(grid, i)

Cell `i` as a GeoInterface polygonal geometry (polygon, possibly with holes, or
multipolygon) whose vertices lie on the manifold. **Required for general grids**
(instead of [`cell_boundary`](@ref)). Its rings may run either way. On the sphere a ring
encloses the smaller of the two regions it bounds; on `Spherical(; oriented = true)` the
exterior's region is the one on its left. Generic method for
`SingleRing` grids: the closed ring of [`cell_boundary`](@ref), no copy.
"""
@inline cell_geometry(grid, i::Integer) = _cell_geometry(cellshape(grid), grid, i)
@inline _cell_geometry(::SingleRing, grid, i) = ring_polygon(cell_boundary(grid, i))
_cell_geometry(::CellShape, grid, i) = _missing_geometry(grid)

"""
    has_expensive_cell_geometry(grid) -> Bool

Hint: whether [`cell_geometry`](@ref)/[`cell_boundary`](@ref) computes (a
densified chart boundary, a projection) rather than reads. A consumer that
visits a cell's polygon many times (per chunk pair) stores the polygons when
this is `true`: it wraps a structured grid in
[`GridAndFaceMatrices`](@ref GridInterface.Structured.GridAndFaceMatrices), which
stores its vertices, and any other grid in [`GridAndGeometry`](@ref). Default
`false`. (Extents have no grid-level counterpart: a tree
declares the cost of its node extents with `STI.node_extent_is_expensive`.)
"""
has_expensive_cell_geometry(grid) = false

"""
    cell_centroid(grid, i)

The representative point of cell `i`. A grid's own method returns a point of the
cell: the conformance suite tests it with [`cell_contains`](@ref), for which the
boundary counts as inside. Fallback (extension), from the geometry:

- On the plane, the area centroid if the cell contains it, otherwise a point in
  the interior of the cell. The centroid is strictly inside a convex cell. In
  any other cell it can lie on the boundary.
- On the sphere, the normalised mean of the cell's vertices. It is strictly
  inside a convex cell. It can lie **outside** a concave cell, a cell with a
  hole or a multipolygon, so a spherical grid of [`SimpleCells`](@ref) or
  [`GeneralCells`](@ref) defines its own method where a consumer needs a point
  of the cell.

The centroid of a dual cell is the primal vertex. On the outer boundary of a
regional grid that vertex is a point of the dual cell's ring.
"""
cell_centroid(grid, i::Integer) = fallback_centroid(best_manifold(grid), grid, i)

"""
    cell_area(grid, i)

Area of cell `i`, in the square of the manifold's radius unit. Fallback (extension): `GeometryOps.area` of the geometry.
"""
cell_area(grid, i::Integer) = fallback_area(best_manifold(grid), grid, i)

"""
    cell_extent(grid, i)

An extent that contains cell `i`: an `Extents.Extent` box on the plane, a
`SphericalCap` on the sphere (enforced). Trees prune with it. Fallback (extension): from the geometry.
"""
cell_extent(grid, i::Integer) = fallback_extent(best_manifold(grid), grid, i)

"""
    cellsize(grid) -> Float64

A representative cell size, in the manifold's length unit (radians × radius on
the sphere), for level of detail and tolerances. A method may return a mean or
a median: both are acceptable answers. The fallback returns the square root of
the mean cell area over up to 64 evenly spaced cells.
"""
function cellsize(grid)
    n = ncells(grid)
    n == 0 && return 0.0
    m = min(n, 64)
    s = 0.0
    for k in 1:m
        s += Float64(cell_area(grid, 1 + ((k - 1) * (n - 1)) ÷ max(m - 1, 1)))
    end
    return sqrt(s / m)
end

"""
    isglobal(grid) -> Bool

Whether the grid's cells cover the whole (spherical) manifold. A global
tessellating grid's areas sum to the manifold's area (a conformance law), and
the dual of a global conforming grid tiles the sphere. Default `false`.
"""
isglobal(grid) = false

# Typed-id forms: one `localindex`, then the index form.
for f in (:cell_boundary, :cell_geometry, :cell_centroid, :cell_area, :cell_extent, :cell_corners)
    @eval $f(grid, c::AbstractCellID) = $f(grid, _pos(grid, c))
end
@inline function _pos(grid, c)
    i = localindex(grid, c)
    i === nothing && throw(ArgumentError("cell $c is not a member of $(typeof(grid))"))
    return i
end

# ---------------------------------------------------------------------------
# The tessellation law.
# ---------------------------------------------------------------------------

"""
    abstract type Tessellation

Whether a point lies in the interior of at most one cell, answered by
[`tessellation`](@ref).
"""
abstract type Tessellation end
"Every point lies in the interior of at most one cell (the default, and the law)."
struct Tessellating <: Tessellation end
"Cells may overlap (a polygon bag; cells drawn from grids of different resolutions)."
struct Overlapping <: Tessellation end

"""
    tessellation(grid) -> Tessellation

Whether the cells of `grid` may overlap: `Tessellating()` (they do not, the
default) or `Overlapping()`. On an overlapping grid
[`cellat`](@ref GridInterface.Location.cellat) returns the lowest containing index unless the grid answers
analytically; [`cellsat`](@ref GridInterface.Location.cellsat) returns every containing index, and the
generic [`neighbors`](@ref GridInterface.Neighbors.neighbors) counts cells that overlap as neighbours.
"""
tessellation(grid) = Tessellating()

# ---------------------------------------------------------------------------
# Point containment. Point location (`cellat`, `cellsat`) and queries are the
# Location family, in location.jl.
# ---------------------------------------------------------------------------

"""
    cell_contains(grid, i, p) -> Bool

Closed interior test of point `p` against cell `i` (boundary counts as inside).
Fallback (extension): half-plane tests on `ConvexCells`, winding number
otherwise.
"""
cell_contains(grid, i::Integer, p) =
    (m = best_manifold(grid); fallback_contains(m, grid, i, check_point(m, p)))

# --- Wrapper forwards (forwarding.jl) ---------------------------------------
forward_wrapped!(@__MODULE__, :geometry,
    (:cellshape, ()), (:edgekind, ()), (:tessellation, ()), (:isglobal, ()),
    (:cellsize, ()), (:has_expensive_cell_geometry, ()),
    (:cell_boundary, (Integer,)), (:cell_geometry, (Integer,)), (:cell_corners, (Integer,)),
    (:cell_centroid, (Integer,)), (:cell_area, (Integer,)), (:cell_extent, (Integer,)),
    (:cell_contains, (Integer, Any)))
# the grid is not the first argument
cell_boundary!(buf::AbstractVector, g::AbstractWrappedGrid, i::Integer) = cell_boundary!(buf, parent(g), i)
