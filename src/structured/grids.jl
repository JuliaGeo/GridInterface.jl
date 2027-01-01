# ===========================================================================
# ConservativeRegridding's three curvilinear grids on the face hooks: a corner
# matrix, a pair of axis vectors, a polygon matrix. Each is one face whose
# cell indices are column-major, `i + (j - 1) * ni`.
# ===========================================================================

@inline _n1(g) = facesize(g, 1)[1]
@inline _colmajor_index(g, i, j) = i + (j - 1) * _n1(g)
@inline _colmajor_cell(g, k) = (n = _n1(g); (1, (k - 1) % n + 1, (k - 1) ÷ n + 1))

# The seams of one lattice face, declared at construction or detected there:
# an axis is periodic when its first and last vertex columns (rows) coincide,
# a row is collapsed (a pole) when all its vertices do. `facecross` wraps a
# periodic axis onto the opposite side and stops at a collapsed row, where
# `facefan` is every cell of the row (counter-clockwise: westward along the
# bottom row, eastward along the top).
function _seamcross(periodic, collapsed, ni, nj, i, j, s)
    if s == 1
        collapsed[1] && return nothing
        return periodic[2] ? (1, i, nj, 3) : nothing
    elseif s == 2
        return periodic[1] ? (1, 1, j, 4) : nothing
    elseif s == 3
        collapsed[2] && return nothing
        return periodic[2] ? (1, i, 1, 1) : nothing
    end
    return periodic[1] ? (1, ni, j, 2) : nothing
end
# a seam flag given by the caller, else detected
_seamflag(given, detect) = given === nothing ? detect() : NTuple{2,Bool}(given)
function _polefan(g, collapsed, b)
    ni, nj = facesize(g, 1)
    collapsed[1] && b == 1 && return Int[faceindex(g, 1, i, 1) for i in ni:-1:1]
    collapsed[2] && b == nj + 1 && return Int[faceindex(g, 1, i, nj) for i in 1:ni]
    return nothing
end
function _facefan(g, periodic, collapsed, f, a, b)
    if collapsed[1] || collapsed[2]
        fan = _polefan(g, collapsed, b)
        fan === nothing || return fan
    end
    return _fanwalk(g, f, a, b)
end
_vertexmaxneighbors(collapsed) = (collapsed[1] || collapsed[2]) ? nothing : 8

"""
    CellBasedGrid(points::AbstractMatrix; periodic = nothing, collapsed = nothing)
    CellBasedGrid(manifold, points; periodic = nothing, collapsed = nothing)

One lattice face from an `(n1+1) × (n2+1)` matrix of corner points: cell
`(i, j)` has the corners `points[i, j], points[i+1, j], points[i+1, j+1],
points[i, j+1]`, counter-clockwise: a matrix whose cells all run clockwise throws an
`ArgumentError`. A `UnitSphericalPoint` matrix is `Spherical()`, anything
else `Planar()`, unless the manifold is given.

`periodic` and `collapsed` (each an `NTuple{2,Bool}`, per lattice axis)
declare the seams: an axis is periodic when its last vertex column (row) is
its first again, and a row is collapsed to a point (a pole) when all its
vertices coincide. When `nothing` they are detected from the points with a
relative tolerance of `1e-12`, a default that reads a wrap column off by
more than that as an open border; a provider that knows its topology should
pass them.
"""
struct CellBasedGrid{M<:Manifold,P<:AbstractMatrix}
    manifold::M
    points::P
    periodic::NTuple{2,Bool}
    collapsed::NTuple{2,Bool}
end
Base.broadcastable(g::CellBasedGrid) = Ref(g)
CellBasedGrid(points::AbstractMatrix; kw...) =
    CellBasedGrid(eltype(points) <: UnitSphericalPoint ? Spherical() : Planar(), points; kw...)
function CellBasedGrid(manifold::Manifold, points::AbstractMatrix; periodic=nothing, collapsed=nothing)
    _check_orientation(manifold, points)
    return CellBasedGrid(manifold, points, _seamflag(periodic, () -> _periodic(points)),
        _seamflag(collapsed, () -> _collapsed(points)))
end
# One counter-clockwise cell settles it: the cells of a lattice run the same way, and a degenerate one says nothing.
function _check_orientation(manifold, points)
    clockwise = false
    for j in 1:size(points, 2)-1, i in 1:size(points, 1)-1
        turn = _quadturn(iscurved(manifold), points[i, j], points[i+1, j], points[i+1, j+1], points[i, j+1])
        turn > 1e-6 && return nothing
        clockwise |= turn < -1e-6
    end
    clockwise && throw(ArgumentError("CellBasedGrid: the corners `points[i, j]`, `points[i+1, j]`, `points[i+1, j+1]`, " *
        "`points[i, j+1]` of every cell run clockwise, and cells are counter-clockwise. Reverse one dimension of `points`, " *
        "and of the data on the cells."))
    return nothing
end
# The sine of the angle from the diagonal a-c to the diagonal b-d: positive for a counter-clockwise quadrilateral.
function _quadturn(curved, a, b, c, d)
    p, q, r, s = GridInterface.Geometry._coords.((a, b, c, d))
    u, v = r .- p, s .- q
    curved || return (u[1] * v[2] - u[2] * v[1]) / sqrt(sum(abs2, u) * sum(abs2, v))
    w = (u[2] * v[3] - u[3] * v[2], u[3] * v[1] - u[1] * v[3], u[1] * v[2] - u[2] * v[1])
    up = p .+ q .+ r .+ s
    return sum(w .* up) / sqrt(sum(abs2, u) * sum(abs2, v) * sum(abs2, up))
end
function _periodic(points)
    ni, nj = size(points)
    return (all(b -> GridInterface._near(points[1, b], points[ni, b]), 1:nj),
            all(a -> GridInterface._near(points[a, 1], points[a, nj]), 1:ni))
end
function _collapsed(points)
    ni, nj = size(points)
    return (all(a -> GridInterface._near(points[a, 1], points[1, 1]), 2:ni),
            all(a -> GridInterface._near(points[a, nj], points[1, nj]), 2:ni))
end
GOC.best_manifold(g::CellBasedGrid) = g.manifold
nfaces(::CellBasedGrid) = 1
@inline faceindex(g::CellBasedGrid, f, i, j) = _colmajor_index(g, i, j)
@inline facecell(g::CellBasedGrid, k) = _colmajor_cell(g, k)
facesize(g::CellBasedGrid, f) = (size(g.points, 1) - 1, size(g.points, 2) - 1)
Base.@propagate_inbounds facevertex(g::CellBasedGrid, f, a, b) = g.points[a, b]
@inline facecross(g::CellBasedGrid, f, i, j, s) =
    ((ni, nj) = facesize(g, 1); _seamcross(g.periodic, g.collapsed, ni, nj, i, j, s))
facefan(g::CellBasedGrid, f, a, b) = _facefan(g, g.periodic, g.collapsed, f, a, b)
GridInterface.maxneighbors(::CellBasedGrid, ::Edge) = 4
GridInterface.maxneighbors(g::CellBasedGrid, ::Vertex) = _vertexmaxneighbors(g.collapsed)

"""
    RegularGrid(x::AbstractVector, y::AbstractVector; periodic = nothing, collapsed = nothing)
    RegularGrid(manifold, x, y; periodic = nothing, collapsed = nothing)

One lattice face with separable axes: vertex `(a, b)` is `(x[a], y[b])` on
the plane (`Planar()`, the default) or the unit-sphere point of longitude
`x[a]` and latitude `y[b]` on `Spherical()`. Axes ascend: any other order throws an
`ArgumentError`. So does a longitude axis that spans more than 360°, or a column of
180° or more, since cells have geodesic edges. Point location is
the axis floor; block and cell extents are four reads on the plane (its
quadtree's node extents are cheap there) and come from the block's four corners
on a curved manifold, whatever its size. There every read of a vertex computes it, so [`has_expensive_cell_geometry`](@ref GridInterface.Geometry.has_expensive_cell_geometry)
is `true` there and [`GridAndFaceMatrices`](@ref) stores the vertices.

`periodic` and `collapsed` (each an `NTuple{2,Bool}`, per axis) declare the
seams: a periodic axis closes on itself (longitude spanning 360°), a
collapsed row is a pole. When `nothing` they are detected from the axes: on
a curved manifold `x` is periodic when it spans 360° to within `1e-9 × 360`,
and `y` collapses at an end reaching `±90`; a plane has neither. That
default reads a span off by more than the tolerance as an open border; a
provider that knows its topology should pass them.
"""
struct RegularGrid{M<:Manifold,DX,DY}
    manifold::M
    x::DX
    y::DY
    periodic::NTuple{2,Bool}
    collapsed::NTuple{2,Bool}
    # whether no two neighbouring values of an axis coincide, so that no planar cell has a degenerate side
    distinct::Bool
    RegularGrid(manifold::M, x::DX, y::DY, periodic::NTuple{2,Bool}, collapsed::NTuple{2,Bool}) where {M<:Manifold,DX,DY} =
        (_check_axis(:x, x); _check_axis(:y, y); iscurved(manifold) && _check_longitudes(x);
            new{M,DX,DY}(manifold, x, y, periodic, collapsed, _distinct(x) && _distinct(y)))
end
# Point location searches an axis as a sorted vector, and a descending one turns every cell clockwise. Repeated values may stay.
function _check_axis(name, x)
    length(x) >= 2 || throw(ArgumentError("RegularGrid: the $name axis holds $(length(x)) cell edges, and one cell needs two"))
    issorted(x) && !any(isnan, x) || throw(ArgumentError(
        "RegularGrid: the $name axis must ascend, and it does not. Reverse a descending axis, and the data along it."))
    return nothing
end
# A great circle joins two meridians the short way round, so no geodesic cell is 180° wide. Columns past a
# full circle lie over the first ones.
function _check_longitudes(x)
    all(k -> Float64(x[k+1]) - Float64(x[k]) < 180 * (1 - 1e-9), 1:length(x)-1) || throw(ArgumentError(
        "RegularGrid: a column spans 180 degrees of longitude or more, and no cell with geodesic edges does. " *
        "Split it into three columns or more around the globe."))
    span = Float64(last(x)) - Float64(first(x))
    span <= 360 * (1 + max(1e-9, 4 * Float64(eps(float(eltype(x)))))) || throw(ArgumentError(
        "RegularGrid: the x axis spans $span degrees of longitude, so its cells overlap. Drop the columns past 360 degrees."))
    return nothing
end
# The test `Corners` makes of a planar cell's sides, made once of the axis: both orders, as the ring runs both ways.
_distinct(x) = all(k -> !_nearaxis(x[k], x[k+1]) && !_nearaxis(x[k+1], x[k]), 1:length(x)-1)
_nearaxis(a, b) = GridInterface.Geometry._nearcoord(Float64(a), Float64(b))
Base.broadcastable(g::RegularGrid) = Ref(g)
RegularGrid(x, y; kw...) = RegularGrid(Planar(), x, y; kw...)
RegularGrid(manifold::Manifold, x, y; periodic=nothing, collapsed=nothing) =
    RegularGrid(manifold, x, y,
        _seamflag(periodic, () -> (_spansperiod(x, _axisperiod(manifold)[1]), _spansperiod(y, _axisperiod(manifold)[2]))),
        _seamflag(collapsed, () -> (iscurved(manifold) && first(y) <= -90, iscurved(manifold) && last(y) >= 90)))
# a lon axis spanning its period closes on itself
_spansperiod(x, period) = period !== nothing && abs((last(x) - first(x)) - period) <= 1e-9 * period
GOC.best_manifold(g::RegularGrid) = g.manifold
nfaces(::RegularGrid) = 1
@inline faceindex(g::RegularGrid, f, i, j) = _colmajor_index(g, i, j)
@inline facecell(g::RegularGrid, k) = _colmajor_cell(g, k)
facesize(g::RegularGrid, f) = (length(g.x) - 1, length(g.y) - 1)
Base.@propagate_inbounds facevertex(g::RegularGrid, f, a, b) = _vertex(g.manifold, g.x[a], g.y[b])
_vertex(::Planar, x, y) = (x, y)
_vertex(m, x, y) = iscurved(m) ? UnitSphereFromGeographic()((x, y)) : (x, y)
@inline facecross(g::RegularGrid, f, i, j, s) =
    ((ni, nj) = facesize(g, 1); _seamcross(g.periodic, g.collapsed, ni, nj, i, j, s))
facefan(g::RegularGrid, f, a, b) = _facefan(g, g.periodic, g.collapsed, f, a, b)
GridInterface.maxneighbors(::RegularGrid, ::Edge) = 4
GridInterface.maxneighbors(g::RegularGrid, ::Vertex) = _vertexmaxneighbors(g.collapsed)
has_faceaxes(::RegularGrid, f) = true
faceaxes(g::RegularGrid, f) = (g.x, g.y)
facecoords(g::RegularGrid, f, p) = iscurved(g.manifold) ? GeographicFromUnitSphere()(p) :
    (Float64(GI.x(p)), Float64(GI.y(p)))
# longitude is periodic whatever the grid's span
_axisperiod(m) = iscurved(m) ? (360.0, nothing) : (nothing, nothing)
faceperiod(g::RegularGrid, f) = _axisperiod(g.manifold)
# a spherical lon/lat grid that closes on itself and reaches both poles covers the sphere
GridInterface.isglobal(g::RegularGrid) = iscurved(g.manifold) &&
    (g.periodic[1] || last(g.x) - first(g.x) >= 360) && first(g.y) <= -90 && last(g.y) >= 90
# A block of a planar axis pair is four reads. This is the hook, so a wrapper sees that the grid answers it itself.
blockextent(g::RegularGrid{Planar}, f, ir::UnitRange{Int}, jr::UnitRange{Int}) =
    Extents.Extent(X=(g.x[first(ir)], g.x[last(ir)+1]), Y=(g.y[first(jr)], g.y[last(jr)+1]))
# On a curved manifold a block is a longitude/latitude rectangle: its cap comes from its four corners.
blockextent(g::RegularGrid, f, ir::UnitRange{Int}, jr::UnitRange{Int}) =
    iscurved(g.manifold) ? _lonlat_blockextent(g, g, f, ir, jr) : structured_blockextent(g, f, ir, jr)
# The cap of the lon/lat rectangle of `g`, whose corners are read through `facevertex(v, ...)`.
#
# Narrower than 180°: the mean of the corners lies on the rectangle's middle meridian. Along a parallel
# the distance from there grows with the longitude difference, so the farthest point is on a side meridian.
# Along a meridian (at most 180° of a great circle) the distance has no maximum under 90° between the ends, so
# a cap about that centre that holds the corners and is no wider than a hemisphere holds the rectangle.
#
# 180° or wider: the distance from a pole depends on latitude alone, so the cap is about the pole of the
# rectangle's hemisphere, and the whole sphere when the rectangle has both hemispheres.
#
# Either cap is convex, so it holds the geodesic edges between the vertices, and with them the cells.
function _lonlat_blockextent(g, v, f, ir, jr)
    length(ir) == 1 && length(jr) == 1 && return structured_blockextent(v, f, ir, jr)
    south, north = g.y[first(jr)], g.y[last(jr)+1]
    # a row past a pole is not at the longitude its axis names
    (south >= -90 && north <= 90) || return structured_blockextent(v, f, ir, jr)
    c = (facevertex(v, f, first(ir), first(jr)), facevertex(v, f, last(ir) + 1, first(jr)),
        facevertex(v, f, last(ir) + 1, last(jr) + 1), facevertex(v, f, first(ir), last(jr) + 1))
    T = eltype(c[1])
    # The vertices between the corners are not measured: leave room for their rounding, which
    # exceeds the cap's relative margin only for a block a few thousand `eps` across.
    slack = T(16 * max(eps(float(eltype(g.x))), eps(float(eltype(g.y)))))
    if Float64(g.x[last(ir)+1]) - Float64(g.x[first(ir)]) < 180
        cap = _spherical_cap(c[1], c[2], c[3], c[4], ())
        return SphericalCap(cap.point, max(cap.radius, cap.radius / T(1.0001) + slack))
    end
    (south >= 0 || north <= 0) || return _whole_sphere_cap(T)
    pole = UnitSphericalPoint(zero(T), zero(T), south >= 0 ? one(T) : -one(T))
    radius = T(1.0001) * max(spherical_distance(pole, c[1]), spherical_distance(pole, c[3])) + slack
    return radius > T(pi) / 2 ? _whole_sphere_cap(T) : SphericalCap(pole, radius)
end
# A point deep enough inside its lon/lat cell is in the geodesic cell too, and the polygon test agrees.
# The sides of a cell follow its meridians. Its south and north edges leave their parallels by at most
# (sec(w/2) - 1) / 2 <= w^2 / 8 radians for a width w <= 90°, which `bulge` is in degrees. A thousandth of the
# cell on top of that exceeds the rounding of the polygon test for cells of more than 1e-6 square degrees
# below 89° of latitude, for unit points and axes in Float64.
@inline function _isdeepinside(g::RegularGrid, f, i, j, xy, p::UnitSphericalPoint{Float64})
    (iscurved(g.manifold) && float(eltype(g.x)) === Float64 === float(eltype(g.y))) || return false
    abs(p[1]^2 + p[2]^2 + p[3]^2 - 1) <= 1e-14 || return false
    west, east = Float64(g.x[i]), Float64(g.x[i+1])
    south, north = Float64(g.y[j]), Float64(g.y[j+1])
    w, h = east - west, north - south
    (w <= 90 && w * h > 1e-6 && south >= -89 && north <= 89) || return false
    lon = first(g.x) + mod(xy[1] - first(g.x), 360)
    bulge = deg2rad(w^2 / 8)
    return west + 1e-3w <= lon <= east - 1e-3w && south + bulge + 1e-3h <= xy[2] <= north - bulge - 1e-3h
end
# A planar cell with distinct axis values has four sides: the ring needs no test of them.
@inline function _corners(g::RegularGrid{Planar}, f, i, j)
    c = _lattice_corners(g, f, i, j)
    return g.distinct ? Corners{eltype(c)}(c, (1, 2, 3, 4), 4) : Corners(c)
end
# On a curved manifold every vertex is computed from its longitude and latitude.
GridInterface.has_expensive_cell_geometry(g::RegularGrid) = iscurved(g.manifold)

"""
    ExplicitPolygonGrid(manifold, polygons::AbstractMatrix)

One face of stored polygons on `manifold`. The lattice gives it
cell indices, tiles and the quadtree; its cells are the polygons as given
(`GeneralCells`: [`cell_geometry`](@ref GridInterface.Geometry.cell_geometry), no
lattice ring, no `facevertex`), with geometric fallbacks for everything else.
"""
struct ExplicitPolygonGrid{M<:Manifold,P<:AbstractMatrix}
    manifold::M
    polygons::P
end
Base.broadcastable(g::ExplicitPolygonGrid) = Ref(g)
GOC.best_manifold(g::ExplicitPolygonGrid) = g.manifold
nfaces(::ExplicitPolygonGrid) = 1
@inline faceindex(g::ExplicitPolygonGrid, f, i, j) = _colmajor_index(g, i, j)
@inline facecell(g::ExplicitPolygonGrid, k) = _colmajor_cell(g, k)
facesize(g::ExplicitPolygonGrid, f) = size(g.polygons)

GridInterface.cell_geometry(g::ExplicitPolygonGrid, k::Integer) = ((_, i, j) = _facecell(g, k); g.polygons[i, j])
GridInterface.cell_extent(g::ExplicitPolygonGrid, k::Integer) =
    ((_, i, j) = _facecell(g, k); _blockextent(g.manifold, g, 1, i:i, j:j))
_cellextent(m, g::ExplicitPolygonGrid, f, i, j) = _blockextent(m, g, f, i:i, j:j)
blockextent(g::ExplicitPolygonGrid, f, ir::UnitRange{Int}, jr::UnitRange{Int}) =
    _blockextent(best_manifold(g), g, f, ir, jr)

# CR's extents for a block of stored polygons: the union of their boxes on
# the plane; on the sphere the cap about the mean of every polygon vertex.
function _blockextent(::Planar, g::ExplicitPolygonGrid, f, ir::UnitRange{Int}, jr::UnitRange{Int})
    xmin = ymin = Inf; xmax = ymax = -Inf
    for j in jr, i in ir, pt in GI.getpoint(GI.getexterior(g.polygons[i, j]))
        x, y = Float64(GI.x(pt)), Float64(GI.y(pt))
        xmin = min(xmin, x); xmax = max(xmax, x)
        ymin = min(ymin, y); ymax = max(ymax, y)
    end
    return Extents.Extent(X=(xmin, xmax), Y=(ymin, ymax))
end
function _blockextent(::Spherical, g::ExplicitPolygonGrid, f, ir::UnitRange{Int}, jr::UnitRange{Int})
    all_points = UnitSphericalPoint{Float64}[]
    for j in jr, i in ir
        for pt in GI.getpoint(GI.getexterior(g.polygons[i, j]))
            push!(all_points, pt)
        end
    end
    isempty(all_points) && return SphericalCap(UnitSphericalPoint(0.0, 0.0, 1.0), 0.0)
    center = _normalize3(sum(all_points) / length(all_points))
    isfinite(center[1]) || return _whole_sphere_cap(Float64)             # no mean direction
    radius = maximum(p -> spherical_distance(center, p), all_points) * 1.0001
    # a cap wider than a hemisphere is not convex: it may miss the edges between the vertices it holds
    return radius <= pi / 2 ? SphericalCap(center, radius) : _whole_sphere_cap(Float64)
end
