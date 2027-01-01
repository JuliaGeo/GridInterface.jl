# ===========================================================================
# A `RegularGrid` with a transform: the axes are coordinates of their own, and
# nothing that reads longitude, latitude or a distance off them holds. Seams,
# extents and point location come from the transformed vertices.
# ===========================================================================

# Whether the axes of a grid are not coordinates on its manifold.
_istransformed(g) = false
_istransformed(::RegularGrid) = true
_istransformed(::RegularGrid{<:Manifold,<:Any,<:Any,typeof(identity)}) = false

# The inverse an object knows, or `nothing`. CoordinateTransformations defines an `inv` that
# throws for a transformation without an inverse, and Proj's throws for a one-way operation.
_inverse(::typeof(identity)) = identity
function _inverse(transform)
    applicable(inv, transform) || return nothing
    return try
        inv(transform)
    catch
        nothing
    end
end

function _transformedgrid(manifold, x, y, transform, inverse, periodic, collapsed)
    open = RegularGrid(manifold, x, y, (false, false), (false, false), transform, inverse)
    _check_orientation(open)
    vertex(a, b) = facevertex(open, 1, a, b)
    g = RegularGrid(manifold, x, y, _seamflag(periodic, () -> _periodic(vertex, length(x), length(y))),
        _seamflag(collapsed, () -> _collapsed(vertex, length(x), length(y))), transform, inverse)
    inverse === nothing || _check_inverse(g)
    return g
end

# The image of the point a fraction (s, t) into cell (i, j).
function _insidecell(g::RegularGrid, i, j, s, t)
    xy = g.transform((g.x[i] + s * (g.x[i+1] - g.x[i]), g.y[j] + t * (g.y[j+1] - g.y[j])))
    xy isa UnitSphericalPoint && throw(ArgumentError("`transform` must return (longitude, latitude) in degrees, " *
        "and it returns a point on the unit sphere. Put `GeographicFromUnitSphere()` after it."))
    return _vertex(g.manifold, xy[1], xy[2])
end

# A cell runs counter-clockwise when a step along x turns left onto a step along y.
function _check_orientation(g)
    ni, nj = facesize(g, 1)
    i, j = cld(ni, 2), cld(nj, 2)
    (i < 1 || j < 1) && return
    p, q, r = _insidecell(g, i, j, 0.5, 0.5), _insidecell(g, i, j, 0.6, 0.5), _insidecell(g, i, j, 0.5, 0.6)
    turn = iscurved(g.manifold) ? _det3(p, q - p, r - p) : (q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1])
    turn > 0 && return
    throw(ArgumentError(turn < 0 ?
        "`transform` mirrors the grid, so its cells would run clockwise. Negate one axis, and undo that in `transform`." :
        "`transform` gives no cell with an area at the middle of the grid: its centre maps to $p"))
end
@inline _det3(a, b, c) = a[1] * (b[2] * c[3] - b[3] * c[2]) + a[2] * (b[3] * c[1] - b[1] * c[3]) + a[3] * (b[1] * c[2] - b[2] * c[1])

# The inverse leads from the middle and the corners of the grid back to the same cells. This finds an
# inverse on another branch, such as rotated longitudes in -180:180 for an axis in 0:360.
function _check_inverse(g)
    ni, nj = facesize(g, 1)
    (ni < 1 || nj < 1) && return
    for (i, j) in ((cld(ni, 2), cld(nj, 2)), (1, 1), (ni, 1), (ni, nj), (1, nj))
        xy = facecoords(g, 1, _insidecell(g, i, j, 0.5, 0.5))
        facelocalindex(g, 1, xy[1], xy[2]) == (i, j) && continue
        centre = ((g.x[i] + g.x[i+1]) / 2, (g.y[j] + g.y[j+1]) / 2)
        throw(ArgumentError("the inverse of `transform` leads from the centre of cell ($i, $j), at $centre on the axes, to $xy. " *
            "Give `inverse`, a function that returns coordinates in the range of the axes, or `inverse = nothing`."))
    end
end

# The axis coordinates of longitude/latitude or plane coordinates `xy`. The axes may continue past the
# 180° meridian, where the longitude of a point is a turn away from the one the axis leads to. Of the
# three longitudes, the one that leads closest to the axes counts.
@inline function _axiscoords(g::RegularGrid, xy)
    g.inverse === nothing && throw(ArgumentError("this RegularGrid has no `inverse`, so a point has no axis coordinates"))
    c = _pair(g.inverse(xy))
    iscurved(g.manifold) || return c
    off = _offaxes(g, c)
    off == 0 && return c
    for turn in (360, -360)
        d = _pair(g.inverse((xy[1] + turn, xy[2])))
        offd = _offaxes(g, d)
        offd < off && ((c, off) = (d, offd))
    end
    return c
end
@inline _pair(c) = (Float64(c[1]), Float64(c[2]))
# How far coordinates are off the axes, in lengths of the axes: 0 on them, `Inf` for NaN.
@inline function _offaxes(g, c)
    off = max(_overshoot(g.x, c[1], g.periodic[1]), _overshoot(g.y, c[2], g.periodic[2]))
    return isnan(off) ? Inf : off
end
@inline _overshoot(x, v, periodic) = periodic ? 0 * v : max(first(x) - v, v - last(x), 0.0) / (last(x) - first(x))

# ---------------------------------------------------------------------------
# Extents.
# ---------------------------------------------------------------------------

# On the plane the box of the border holds the block. On the sphere a cap that holds the border may be on
# the other side of it: a grid around the north pole that reaches the southern hemisphere has its border,
# and the mean of its corners, about the south pole. The cells are left of the border walked
# counter-clockwise, so the signed area that the walk encloses about the cap's centre tells the side.
# The gnomonic projection about the centre makes that exact: it draws the geodesic edges as straight lines.
function _transformed_blockextent(m, v, f, ir, jr)
    (!iscurved(m) || length(ir) == length(jr) == 1) && return structured_blockextent(v, f, ir, jr)
    a0, a1, b0, b1 = first(ir), last(ir) + 1, first(jr), last(jr) + 1
    first_ = facevertex(v, f, a0, b0)
    mean = first_ + facevertex(v, f, a1, b0) + facevertex(v, f, a1, b1) + facevertex(v, f, a0, b1)
    T = eltype(mean)
    _norm3(mean) > 4 * sqrt(eps(T)) || return _whole_sphere_cap(T)
    c = _normalize3(mean)
    p = first_ - c
    dp = abs2(p[1]) + abs2(p[2]) + abs2(p[3])
    farthest, area = dp, zero(T)
    w, h = a1 - a0, b1 - b0
    for n in 1:2(w+h)
        a, b = n <= w ? (a0 + n, b0) : n <= w + h ? (a1, b0 + n - w) :
            n <= 2w + h ? (a1 - (n - w - h), b1) : (a0, b1 - (n - 2w - h))
        q = facevertex(v, f, a, b) - c
        dq = abs2(q[1]) + abs2(q[2]) + abs2(q[3])      # squared chord: the cosine of the distance is 1 - dq / 2
        dq < T(1.999) || return _whole_sphere_cap(T)   # also for NaN
        area += _det3(c, p, q) / ((1 - dp / 2) * (1 - dq / 2))
        farthest = max(farthest, dq)
        p, dp = q, dq
    end
    area > 0 || return _whole_sphere_cap(T)
    radius = nextfloat(T(1.0001) * 2 * asin(sqrt(farthest) / 2))
    return radius > T(pi) / 2 ? _whole_sphere_cap(T) : SphericalCap(c, radius)
end

# ---------------------------------------------------------------------------
# Point location.
# ---------------------------------------------------------------------------

# The axes name a cell, and the polygon test decides. Every answer is a cell the test accepts, except
# within the rounding of a side on the plane.
function _transformed_cellat(m, g, f, xy, p)
    (isnan(xy[1]) || isnan(xy[2])) && return GridInterface.fallback_cellat(m, g, p)
    ij = facelocalindex(g, f, xy[1], xy[2])
    i, j = ij === nothing ? _nearest_facecell(g, f, xy) : ij
    # A point off the axes can be in a cell whose geodesic edge bulges over the border of the axes. It is
    # then within that cell's size of the border, and the cells there are about as large as the nearest one.
    ij === nothing && _isfar(cell_extent(g, faceindex(g, f, i, j)), p) && return nothing
    k = _containing_near(g, f, i, j, p)
    k == 0 || return k
    q = GridInterface.fallback_cellat(m, g, p)
    q === nothing || return q
    # In the interior the cells leave no gap: the point is on a side, and outside both cells by rounding.
    isinterior = ij !== nothing && all(s -> _across(g, f, i, j, s) != 0, 1:4)
    return isinterior ? faceindex(g, f, i, j) : nothing
end
function _nearest_facecell(g, f, xy)
    xs, ys = faceaxes(g, f)
    px, py = faceperiod(g, f)
    onto(x, v, period) = _axisfloor(x, period === nothing ? clamp(v, first(x), last(x)) : v, period)::Int
    return onto(xs, xy[1], px), onto(ys, xy[2], py)
end
# Whether `p` is more than four radii from the centre of the extent of a cell.
_isfar(e::SphericalCap, p) = spherical_distance(e.point, p) > 4 * e.radius
function _isfar(e::Extents.Extent, p)
    (x0, x1), (y0, y1) = e.X, e.Y
    return hypot(Float64(GI.x(p)) - (x0 + x1) / 2, Float64(GI.y(p)) - (y0 + y1) / 2) > 2 * hypot(x1 - x0, y1 - y0)
end
