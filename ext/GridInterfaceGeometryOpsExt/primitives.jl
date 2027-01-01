# --- small vector helpers (no LinearAlgebra dependency) ----------------------
@inline _v(p::UnitSphericalPoint) = (Float64(p[1]), Float64(p[2]), Float64(p[3]))
@inline _v(p::NTuple{3,Real}) = (Float64(p[1]), Float64(p[2]), Float64(p[3]))
@inline _v(p) = (Float64(GI.x(p)), Float64(GI.y(p)), Float64(GI.z(p)))
@inline _dot(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
@inline _cross(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
@inline _norm(a) = sqrt(_dot(a, a))
@inline _scale(a, s) = (a[1] * s, a[2] * s, a[3] * s)
@inline _sub(a, b) = (a[1] - b[1], a[2] - b[2], a[3] - b[3])
@inline _add(a, b) = (a[1] + b[1], a[2] + b[2], a[3] + b[3])
@inline _normalize(a) = _scale(a, inv(_norm(a)))
@inline _usp(a) = UnitSphericalPoint(a[1], a[2], a[3])
@inline _xy(p::NTuple{2,Real}) = (Float64(p[1]), Float64(p[2]))
@inline _xy(p) = (Float64(GI.x(p)), Float64(GI.y(p)))
# a point as a coordinate tuple on manifold m
@inline _c(::Planar, p) = _xy(p)
@inline _c(::Spherical, p) = _v(p)

# all points of a cell, unclosed ring when SingleRing; type-checked on the sphere
_cellpoints(grid, i) = check_ring(GOC.best_manifold(grid), _cellpoints(cellshape(grid), grid, i))
_cellpoints(::SingleRing, grid, i) = cell_boundary(grid, i)
_cellpoints(::GridInterface.CellShape, grid, i) = collect(GI.getpoint(cell_geometry(grid, i)))
# The points of a polygon or multipolygon as checked coordinate tuples, without a copy.
# GeoInterface's iterator may allow one pass only, so each pass asks for its own.
_eachpoint(m, geom) = (_c(m, check_point(m, p)) for p in GI.getpoint(geom))

const CAP_SLACK = 1.0001
_full_cap() = SphericalCap(UnitSphericalPoint(0.0, 0.0, 1.0), Float64(π))

# `again` is the second pass over the same points.
function points_cap(pts, again=pts)
    s = (0.0, 0.0, 0.0)
    for p in pts
        s = _add(s, _v(p))
    end
    ns = _norm(s)
    (ns > 0 && isfinite(ns)) || return _full_cap()
    c = _usp(_scale(s, inv(ns)))
    r = 0.0
    for p in again
        r = max(r, spherical_distance(c, _usp(_v(p))))
    end
    r = nextfloat(r * CAP_SLACK)
    (isfinite(r) && r <= π / 2) || return _full_cap()
    return SphericalCap(c, r)
end

function points_box(pts)
    xmin = ymin = Inf; xmax = ymax = -Inf
    for p in pts
        x, y = _xy(p)
        xmin = min(xmin, x); xmax = max(xmax, x)
        ymin = min(ymin, y); ymax = max(ymax, y)
    end
    return Extents.Extent(X=(xmin, xmax), Y=(ymin, ymax))
end
