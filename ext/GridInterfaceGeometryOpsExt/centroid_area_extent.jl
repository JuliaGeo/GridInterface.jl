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
# strongly concave rings) a point on the surface.
function GridInterface.fallback_centroid(m::Planar, grid, i)
    g = cell_geometry(grid, i)
    c = GO.centroid(g)
    p = (Float64(GI.x(c)), Float64(GI.y(c)))
    cellshape(grid) isa ConvexCells && return p
    GridInterface.fallback_contains(m, grid, i, p) && return p
    return GO.point_on_surface(g)
end

GridInterface.fallback_centroid(m::Spherical, grid, i) = _spherical_centroid(cellshape(grid), m, grid, i)
_spherical_centroid(::SingleRing, m, grid, i) = _mean_direction(_cellpoints(grid, i))
_spherical_centroid(::GridInterface.CellShape, m, grid, i) = _mean_direction(_eachvertex(m, cell_geometry(grid, i)))
# The vertices of a polygon or multipolygon, without the point that closes each ring.
_eachvertex(m, geom) = (r[k] for p in (GI.trait(geom) isa GI.MultiPolygonTrait ? GI.getgeom(geom) : (geom,))
    for r in (_RingView(m, ring) for ring in GI.getring(p)) for k in 1:length(r))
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
