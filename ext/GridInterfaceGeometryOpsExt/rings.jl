# --- polygons as coordinate rings (the predicate kernel) ---------------------
# A polygon is a vector of unclosed rings of coordinate tuples (exterior first).
const Ring2 = Vector{NTuple{2,Float64}}
const Ring3 = Vector{NTuple{3,Float64}}
_ringtype(::Planar) = Ring2
_ringtype(::Spherical) = Ring3

function _unclosed(m, pts)
    r = _ringtype(m)(undef, 0)
    for p in pts
        GridInterface.iscurved(m) && check_point(m, p)
        push!(r, _c(m, p))
    end
    length(r) > 1 && r[1] == r[end] && pop!(r)
    return r
end
function _polys(m, g)
    t = GI.trait(g)
    t isa GI.MultiPolygonTrait && return [_poly(m, p) for p in GI.getgeom(g)]
    t isa GI.PolygonTrait && return [_poly(m, g)]
    _throw_not_polygonal(t)
end
@noinline _throw_not_polygonal(t) =
    throw(ArgumentError("expected a polygon or multipolygon, got $(typeof(t))"))
_poly(m, p) = [_stored_ring(m, r, k > 1) for (k, r) in enumerate(GI.getring(p))]
# A stored ring, copied, with the region it encloses on its left.
function _stored_ring(m, ring, ishole)
    r = _unclosed(m, GI.getpoint(ring))
    _windingcounts(m, ishole) || !_isclockwise_sphere(r) || reverse!(r)
    return r
end
# Whether a stored ring's region is the one on its left rather than the one it encloses. The
# planar test does not read the winding. `Spherical(; oriented=true)` declares it for exteriors.
_windingcounts(::Planar, ishole) = true
_windingcounts(m::Spherical, ishole) = m.oriented && !ishole
_cellpolys(m, grid, i) = cellshape(grid) isa SingleRing ?
    [[_unclosed(m, cell_boundary(grid, i))]] : _polys(m, cell_geometry(grid, i))

# closed containment in one ring, its region on the left
_in_ring(::Planar, r, q) = _in_ring_planar(r, q)
_in_ring(::Spherical, r, q) = _winding_sphere(r, q)
_on_ring(::Planar, r, q) = _on_ring_planar(r, q)
function _on_ring(::Spherical, r, q; tol=1e-12)
    n = length(r)
    for k in 1:n
        _on_arc(r[k], r[mod1(k + 1, n)], q, tol) && return true
    end
    return false
end
# closed containment in a polygon set; holes are open (their boundary is inside)
function _in_polys(m, polys, q)
    for poly in polys
        _in_ring(m, poly[1], q) || continue
        any(h -> _in_ring(m, h, q) && !_on_ring(m, h, q), @view poly[2:end]) && continue
        return true
    end
    return false
end
# The same test on a polygon or multipolygon as it is stored: its rings are read in place.
function _in_geometry(m, g, q)
    t = GI.trait(g)
    t isa GI.PolygonTrait && return _in_polygon(m, g, q)
    t isa GI.MultiPolygonTrait || _throw_not_polygonal(t)
    for p in GI.getgeom(g)
        _in_polygon(m, p, q) && return true
    end
    return false
end
_in_stored_ring(m, r, q, ishole) = _windingcounts(m, ishole) ? _in_ring(m, r, q) : _enclosed_sphere(r, q)
function _in_polygon(m, p, q)
    _in_stored_ring(m, _RingView(m, GI.getexterior(p)), q, false) || return false
    for h in GI.gethole(p)
        r = _RingView(m, h)
        _in_stored_ring(m, r, q, true) && !_on_ring(m, r, q) && return false
    end
    return true
end
# A stored ring as `_unclosed` returns it, without the copy: unclosed, its points checked
# coordinate tuples of the manifold.
struct _RingView{M,R}
    manifold::M
    ring::R
    n::Int
end
function _RingView(m, ring)
    n = GI.npoint(ring)
    r = _RingView(m, ring, n)
    return n > 1 && r[1] == r[n] ? _RingView(m, ring, n - 1) : r
end
Base.length(r::_RingView) = r.n
@inline function Base.getindex(r::_RingView, k::Int)
    p = GI.getpoint(r.ring, k)
    GridInterface.iscurved(r.manifold) && check_point(r.manifold, p)
    return _c(r.manifold, p)
end
_on_polys(m, polys, q) = any(poly -> any(r -> _on_ring(m, r, q), poly), polys)
_strictly_in_polys(m, polys, q) = _in_polys(m, polys, q) && !_on_polys(m, polys, q)
