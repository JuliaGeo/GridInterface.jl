# --- centroid, area, extent -------------------------------------------------
GridInterface.fallback_extent(::Planar, grid, i) = _planar_extent(cellshape(grid), grid, i)
_planar_extent(::SingleRing, grid, i) = points_box(_cellpoints(grid, i))
function _planar_extent(::GridInterface.CellShape, grid, i)
    # Bounds need one pass; retain checked materialization for curved grids.
    pts = GridInterface.iscurved(GOC.best_manifold(grid)) ? _cellpoints(grid, i) : GI.getpoint(cell_geometry(grid, i))
    return points_box(pts)
end
GridInterface.fallback_extent(m::Spherical, grid, i) = _spherical_extent(cellshape(grid), m, grid, i)
_spherical_extent(::SingleRing, m, grid, i) = points_cap(_cellpoints(grid, i))
_spherical_extent(::GridInterface.CellShape, m, grid, i) = _geometry_cap(m, cell_geometry(grid, i))
_geometry_cap(m, geom) = points_cap(_eachpoint(m, geom), _eachpoint(m, geom))

# The area centroid when it lies in the cell; otherwise (holes, multipolygons,
# strongly concave rings) a point on the surface: the midpoint of the widest
# interior span of a horizontal scanline through the largest part.
function GridInterface.fallback_centroid(m::Planar, grid, i)
    g = cell_geometry(grid, i)
    c = GO.centroid(g)
    p = (Float64(GI.x(c)), Float64(GI.y(c)))
    cellshape(grid) isa ConvexCells && return p
    GridInterface.fallback_contains(m, grid, i, p) && return p
    return _point_on_surface(g)
end

# As JTS `InteriorPointArea` does, the line runs halfway between the two vertex heights around
# the middle of the envelope, so it meets no vertex. The rings are read in place.
function _point_on_surface(g)
    GI.trait(g) isa GI.MultiPolygonTrait || return _interior_point(g)
    best = GI.getgeom(g, 1)
    area = abs(GO.area(Planar(), best))
    for k in 2:GI.ngeom(g)
        part = GI.getgeom(g, k)
        a = abs(GO.area(Planar(), part))
        a > area && ((best, area) = (part, a))
    end
    return _interior_point(best)
end
function _interior_point(poly)
    y = _scanline(poly)
    best = _xy(GI.getpoint(GI.getexterior(poly), 1))      # a flat polygon has no interior
    width = 0.0
    for r in GI.getring(poly)
        ring = _RingView(Planar(), r)
        for k in 1:length(ring)
            x = _crossing(ring, k, y)
            isnan(x) && continue
            upto, next = _crossings_about(poly, y, x)
            # an odd number of crossings up to x: the span that starts there is inside
            if isodd(upto) && next - x > width
                width = next - x
                best = ((x + next) / 2, y)
            end
        end
    end
    return best
end
function _scanline(poly)
    ring = _RingView(Planar(), GI.getexterior(poly))
    low, high = Inf, -Inf
    for k in 1:length(ring)
        y = ring[k][2]
        low = min(low, y); high = max(high, y)
    end
    middle = (low + high) / 2
    for r in GI.getring(poly)
        ring = _RingView(Planar(), r)
        for k in 1:length(ring)
            y = ring[k][2]
            y <= middle ? (low = max(low, y)) : (high = min(high, y))
        end
    end
    return (low + high) / 2
end
# where edge k of the ring crosses height y, or NaN
@inline function _crossing(ring, k, y)
    (x1, y1) = ring[k]; (x2, y2) = ring[k == length(ring) ? 1 : k + 1]
    return (y1 > y) != (y2 > y) ? x1 + (y - y1) * (x2 - x1) / (y2 - y1) : NaN
end
# how many edges cross height y at or left of x, and the first crossing right of it
function _crossings_about(poly, y, x)
    upto = 0; next = Inf
    for r in GI.getring(poly)
        ring = _RingView(Planar(), r)
        for k in 1:length(ring)
            c = _crossing(ring, k, y)
            c <= x ? (upto += 1) : c > x && (next = min(next, c))
        end
    end
    return upto, next
end
GridInterface.fallback_centroid(m::Spherical, grid, i) = _spherical_centroid(cellshape(grid), m, grid, i)
_spherical_centroid(::SingleRing, m, grid, i) = _mean_direction(_cellpoints(grid, i))
_spherical_centroid(::GridInterface.CellShape, m, grid, i) = _mean_direction(_eachpoint(m, cell_geometry(grid, i)))
function _mean_direction(pts)
    s = (0.0, 0.0, 0.0)
    for p in pts
        s = _add(s, _v(p))
    end
    return _usp(_normalize(s))
end

function GridInterface.fallback_area(m::Manifold, grid, i)
    g = cell_geometry(grid, i)
    GridInterface.iscurved(m) &&
        (GI.trait(g) isa GI.PolygonTrait ? check_point(m, GI.getpoint(GI.getexterior(g), 1)) : nothing)
    return GO.area(m, g)
end
