# --- regions ---------------------------------------------------------------
# A lon/lat box on the sphere: its boundary sampled every ≤ 2° along parallels
# and meridians, joined by great-circle arcs (DGG's reading). The box may be wider than a
# hemisphere, where the winding of its boundary no longer tells inside from outside, so
# containment goes by longitude: between two meridians one sample step apart the box is what
# lies north of one arc and south of another.
struct _LonLatBox
    west::Float64
    width::Float64
    south::Float64
    north::Float64
    columns::Int
    rings::Vector{Ring3}      # the boundary: none for the whole sphere, two for a band around it
end
function _LonLatBox(ext)
    (x0, x1), (y0, y1) = _lonlat_bounds(ext)
    n = max(1, ceil(Int, (x1 - x0) / 2))
    box(rings) = _LonLatBox(x0, x1 - x0, y0, y1, n, rings)
    x1 - x0 < 360 && return box([_box_ring(x0, x1, y0, y1)])
    parallel(y) = [_v(_ll(x0 + k * (x1 - x0) / n, y)) for k in 0:n-1]
    rings = Ring3[]
    y0 > -90 && push!(rings, parallel(y0))
    y1 < 90 && push!(rings, reverse!(parallel(y1)))
    return box(rings)
end
# The bounds of a lon/lat box: at most once around, and no farther than the poles.
function _lonlat_bounds(ext)
    (x0, x1), (y0, y1) = Float64.(ext.X), Float64.(ext.Y)
    x0 <= x1 && y0 <= y1 || throw(ArgumentError(
        "query: the bounds of a longitude/latitude extent must ascend, got X = $(ext.X), Y = $(ext.Y). " *
        "A box across the antimeridian takes an eastern bound past 180, such as X = (170, 190)."))
    return (x0, min(x1, x0 + 360)), (clamp(y0, -90.0, 90.0), clamp(y1, -90.0, 90.0))
end
function _box_ring(x0, x1, y0, y1)
    nx = max(1, ceil(Int, (x1 - x0) / 2)); ny = max(1, ceil(Int, (y1 - y0) / 2))
    pts = NTuple{3,Float64}[]
    for k in 0:nx-1; push!(pts, _v(_ll(x0 + k * (x1 - x0) / nx, y0))); end
    for k in 0:ny-1; push!(pts, _v(_ll(x1, y0 + k * (y1 - y0) / ny))); end
    for k in 0:nx-1; push!(pts, _v(_ll(x1 - k * (x1 - x0) / nx, y1))); end
    for k in 0:ny-1; push!(pts, _v(_ll(x0, y1 - k * (y1 - y0) / ny))); end
    out = NTuple{3,Float64}[]
    for p in pts                                       # poles repeat: drop repeats
        (isempty(out) || _norm(_sub(p, out[end])) > 1e-14) && push!(out, p)
    end
    length(out) > 1 && _norm(_sub(out[1], out[end])) <= 1e-14 && pop!(out)
    return out
end
# As a polygon set the box is its boundary rings. What is inside is asked of the box itself.
Base.length(b::_LonLatBox) = length(b.rings)
Base.iterate(b::_LonLatBox, k::Int=1) = k > length(b.rings) ? nothing : ((b.rings[k],), k + 1)
function _in_polys(::Spherical, b::_LonLatBox, q; tol=1e-12)
    across = _hypot2(q)                                # the distance from the axis
    d = mod(rad2deg(atan(q[2], q[1])) - b.west, 360)
    if d > b.width                                     # outside, unless it is on a side to the tolerance
        east, west = d - b.width, 360 - d
        across * deg2rad(min(east, west)) <= tol || return false
        d = west < east ? 0.0 : b.width
    end
    step = b.width / b.columns
    k = step > 0 ? clamp(floor(Int, d / step), 0, b.columns - 1) : 0
    x0, x1 = b.west + k * step, b.west + (k + 1) * step
    return (b.south <= -90 || _north_of(x0, x1, b.south, q, across) >= -tol) &&
        (b.north >= 90 || _north_of(x0, x1, b.north, q, across) <= tol)
end
_parts(b::_LonLatBox) = (b,)
_hypot2(q) = sqrt(q[1]^2 + q[2]^2)
# How far q lies north of the arc between two meridians at latitude y.
function _north_of(x0, x1, y, q, across)
    n = _cross(_v(_ll(x0, y)), _v(_ll(x1, y)))
    len = _norm(n)
    return len > 1e-14 ? _dot(n, q) / len : atan(q[3], across) - deg2rad(y)
end
_box_ring(::Planar, ext) = [(ext.X[1], ext.Y[1]), (ext.X[2], ext.Y[1]), (ext.X[2], ext.Y[2]), (ext.X[1], ext.Y[2])]
_ll(x, y) = GO.UnitSphereFromGeographic()((Float64(x), Float64(y)))

_regionpolys(m, ext::Extents.Extent) = [[_box_ring(m, ext)]]
_regionpolys(::Spherical, ext::Extents.Extent) = _LonLatBox(ext)
_regionpolys(m, g) = _polys(m, g)

GridInterface.fallback_region_extent(::Planar, g) = points_box(_allpts(_polys(Planar(), g)))
GridInterface.fallback_region_extent(m::Spherical, g) = points_cap(_allpts(_polys(m, g)))

# The names of an extent may come in either order.
GridInterface.query_region(m::Spherical, ext::Extents.Extent{(:Y, :X)}) =
    GridInterface.query_region(m, Extents.Extent(X=ext.X, Y=ext.Y))
# A lon/lat box as a covering cap: centre at the mean of its densified boundary,
# radius the largest boundary distance plus half the sample spacing. That cap holds the box
# only while it is no wider than a hemisphere. A wider box takes the cap about the nearer pole.
function GridInterface.query_region(::Spherical, ext::Extents.Extent{(:X, :Y)})
    (x0, x1), (y0, y1) = _lonlat_bounds(ext)
    x1 - x0 < 180 || return _polar_cap(y0, y1)
    n = 32
    pts = UnitSphericalPoint{Float64}[]
    for t in range(0, 1; length=n + 1)
        x = x0 + t * (x1 - x0); y = y0 + t * (y1 - y0)
        push!(pts, _ll(x, y0), _ll(x1, y), _ll(x, y1), _ll(x0, y))
    end
    s = (0.0, 0.0, 0.0)
    for p in pts
        s = _add(s, _v(p))
    end
    ns = _norm(s)
    ns > 1e-9 || return _polar_cap(y0, y1)
    c = _usp(_scale(s, inv(ns)))
    r = maximum(p -> spherical_distance(c, p), pts)
    step = deg2rad(max(x1 - x0, y1 - y0)) / n
    r = r + step
    return r <= π / 2 ? SphericalCap(c, r) : _polar_cap(y0, y1)
end
# The cap about a pole that holds latitudes y0 to y1, with room for the arcs that bulge past a parallel.
function _polar_cap(y0, y1)
    fromnorth, fromsouth = deg2rad(90 - y0), deg2rad(90 + y1)
    r = min(fromnorth, fromsouth) + 1e-4
    r < π || return _full_cap()
    return SphericalCap(UnitSphericalPoint(0.0, 0.0, fromnorth <= fromsouth ? 1.0 : -1.0), r)
end

# --- queries ------------------------------------------------------------------
_candidates(m, grid, region) = _candidates_in(m, _query_tree(grid), GridInterface.query_region(m, region))
function _candidates_in(m, tree, q)
    out = Int[]
    STI.depth_first_search(e -> _ext_intersects(e, q), tree) do i
        push!(out, i)
        nothing
    end
    return sort!(out)
end
@inline _ext_intersects(e, q) = Extents.intersects(e, q)

# The predicates the candidates-then-exact-test machinery answers. A cell and a
# region are both areas, so `Within` and `CoveredBy` select the same cells, and
# so do `Contains` and `Covers`.
const _Inside = Union{GridInterface.Within,GridInterface.CoveredBy}
const _Holding = Union{GridInterface.Contains,GridInterface.Covers}
const _Answered = Union{GridInterface.Intersects,GridInterface.Disjoint,_Inside,_Holding,GridInterface.CentroidIn}

# The region a predicate wraps, after refusing what the generic query cannot answer.
function _checked_region(pred)
    name = nameof(typeof(pred))
    pred isa _Answered || throw(ArgumentError(
        "query: the generic query answers Intersects, Disjoint, Within, CoveredBy, Contains, " *
        "Covers and CentroidIn; it has no test for $name."))
    pred isa GridInterface.DE9IMPredicate && !isempty(GridInterface.DE9IM.keywords(pred)) &&
        throw(ArgumentError("query: the generic query takes no keyword arguments in a predicate; " *
            "got $name(region; $(join(keys(GridInterface.DE9IM.keywords(pred)), ", ")))."))
    r = parent(pred)
    r === nothing && throw(ArgumentError("query: $name needs a region; write `$name(region)`."))
    return r
end

function GridInterface.fallback_query(m::Manifold, grid, pred::GridInterface.QueryPredicate)
    r = _checked_region(pred)
    # the cells that do not intersect the region: the complement, still ascending
    pred isa GridInterface.Disjoint && return collect(GridInterface.Complement(ncells(grid),
        GridInterface.fallback_query(m, grid, GridInterface.Intersects(r))))
    r isa SphericalCap && m isa Spherical && return _query_cap(m, grid, pred, r)
    R = _regionpolys(m, r)
    cands = _candidates(m, grid, r)
    m isa Spherical && !(pred isa GridInterface.CentroidIn) &&
        return filter!(i -> _test_banded(m, grid, i, pred, R), cands)
    return filter!(i -> _test(m, grid, i, pred, R), cands)
end
# A cell whose extent cap stays clear of the region's boundary is wholly inside
# or wholly outside: its centroid decides. Only cells in the boundary band pay
# for the edge-by-edge test.
function _test_banded(m, grid, i, pred, R)
    e = cell_extent(grid, i)
    if e isa SphericalCap && e.radius < π / 2
        c = _v(e.point); rad = Float64(e.radius)
        clear = all(poly -> all(ring -> _ring_mindist(ring, c) > rad, poly), R)
        if clear
            inside = _in_polys(m, R, c)
            pred isa _Holding && return false       # a region clear of the cell's cap cannot lie in the cell
            return inside
        end
    end
    return _test(m, grid, i, pred, R)
end
_test(m, grid, i, ::GridInterface.CentroidIn, R) = _in_polys(m, R, _c(m, cell_centroid(grid, i)))
function _test(m, grid, i, ::GridInterface.Intersects, R)
    _in_polys(m, R, _c(m, cell_centroid(grid, i))) && return true
    return _intersects(m, _cellpolys(m, grid, i), R)
end
_test(m, grid, i, ::_Inside, R) = _within(m, _cellpolys(m, grid, i), R)
_test(m, grid, i, ::_Holding, R) = _within(m, R, _cellpolys(m, grid, i))

# A spherical cap region: distances, exact for geodesic edges (caps ≤ hemisphere are convex).
function _query_cap(m, grid, pred, cap)
    c = _v(cap.point); r = Float64(cap.radius)
    cands = _candidates_in(m, _query_tree(grid), cap)
    return filter!(cands) do i
        if pred isa GridInterface.CentroidIn
            return _angle(c, _v(cell_centroid(grid, i))) <= r
        end
        P = _cellpolys(m, grid, i)
        if pred isa _Inside
            return all(q -> _angle(c, q) <= r, _allpts(P))
        elseif pred isa GridInterface.Intersects
            _in_polys(m, P, c) && return true
            return any(poly -> any(ring -> _ring_mindist(ring, c) <= r, poly), P)
        else    # Contains, Covers: the cap lies in the cell
            _in_polys(m, P, c) || return false
            return all(poly -> all(ring -> _ring_mindist(ring, c) >= r, poly), P)
        end
    end
end
_angle(a, b) = atan(_norm(_cross(a, b)), _dot(a, b))
function _ring_mindist(ring, c)
    n = length(ring); d = Inf
    for k in 1:n
        d = min(d, _arc_dist(ring[k], ring[mod1(k + 1, n)], c))
    end
    return d
end
# distance from c to the great-circle arc a-b
function _arc_dist(a, b, c)
    n = _cross(a, b); nn = _norm(n)
    nn == 0 && return _angle(a, c)
    n = _scale(n, inv(nn))
    proj = _sub(c, _scale(n, _dot(c, n)))
    if _norm(proj) > 0
        x = _normalize(proj)
        _on_arc(a, b, x, 1e-12) && return _angle(c, x)
    end
    return min(_angle(a, c), _angle(b, c))
end
