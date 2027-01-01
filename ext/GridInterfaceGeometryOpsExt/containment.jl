# --- interior tests ---------------------------------------------------------
# planar ring, closed (boundary counts): crossing number + on-segment check. `tol` is a
# distance from the side, whatever the length of the side.
function _in_ring_planar(ring, q; tol=1e-12)
    x, y = q
    inside = false
    n = length(ring)
    n == 0 && return false
    last_ = _xy(ring[n]) == _xy(ring[1]) ? n - 1 : n
    for k in 1:last_
        x1, y1 = _xy(ring[k]); x2, y2 = _xy(ring[k == last_ ? 1 : k + 1])
        dx, dy = x2 - x1, y2 - y1
        cr = dx * (y - y1) - dy * (x - x1)
        if abs(cr) <= tol * (abs(dx) + abs(dy)) &&
           min(x1, x2) - tol <= x <= max(x1, x2) + tol && min(y1, y2) - tol <= y <= max(y1, y2) + tol
            return true
        end
        if (y1 > y) != (y2 > y)
            xi = x1 + (y - y1) * dx / dy
            xi > x && (inside = !inside)
        end
    end
    return inside
end

function _on_ring_planar(ring, q; tol=1e-12)
    x, y = q
    n = length(ring)
    for k in 1:n
        x1, y1 = _xy(ring[k]); x2, y2 = _xy(ring[mod1(k + 1, n)])
        dx, dy = x2 - x1, y2 - y1
        abs(dx * (y - y1) - dy * (x - x1)) <= tol * (abs(dx) + abs(dy)) &&
            min(x1, x2) - tol <= x <= max(x1, x2) + tol && min(y1, y2) - tol <= y <= max(y1, y2) + tol && return true
    end
    return false
end

# spherical: convex ring by half-spaces; otherwise the winding angle about p. It is +2π
# when p alone lies left of the ring, -2π when only p's antipode does, and 0 when both or
# neither do.
function _in_convex_sphere(ring, p; tol=1e-12)
    n = length(ring)
    for k in 1:n
        a = _v(ring[k]); b = _v(ring[mod1(k + 1, n)])
        nab = _cross(a, b)
        _dot(nab, p) < -tol * _norm(nab) && return false
    end
    return true
end
# Whether p lies left of the ring: the test for a ring known to be counter-clockwise, which
# is what `cell_boundary` promises.
function _winding_sphere(ring, p)
    on, opposite, total, _ = _winding_angle(ring, p)
    return on || total > (opposite ? 0 : π)
end
# Whether p lies in the region a stored ring encloses, whichever way the ring runs. A ring
# bounds two regions and encloses the smaller one, as GeometryOps reads it for areas and
# extents. A ring that halves the sphere encloses its left.
function _enclosed_sphere(ring, p)
    on, opposite, total, near = _winding_angle(ring, p)
    on && return true
    opposite && return (total > 0) != _isclockwise_sphere(ring)
    abs(total) > π || return false
    near > 0 && return true             # the ring lies in the hemisphere about p, and so does p's side of it
    area = _fan_area(ring, p)           # p's side: `area` when on the left, `-area` when on the right
    return total > 0 ? area <= 2π + HALF_TOL : area > -2π + HALF_TOL
end
const HALF_TOL = 1e-9
# Whether p is on the ring, whether its antipode is, the winding angle about p, and the least
# cosine from p to a vertex. Seen from p, an edge through the antipode turns by π either way.
# That edge is left out, and the sign of what remains tells the side p is on.
function _winding_angle(ring, p; tol=1e-12)
    n = length(ring)
    total = 0.0; near = 1.0; opposite = false
    for k in 1:n
        a = _v(ring[k]); b = _v(ring[mod1(k + 1, n)])
        ap = _dot(a, p)
        ap >= 1 - 1e-15 && return true, false, total, near
        near = min(near, ap)
        nab = _cross(a, b)
        if abs(_dot(nab, p)) <= tol * _norm(nab)
            _on_arc(a, b, p, tol) && return true, false, total, near
            _on_arc(a, b, _scale(p, -1.0), tol) && (opposite = true; continue)
        end
        total += atan(_dot(p, nab), _dot(a, b) - ap * _dot(b, p))
    end
    return false, opposite, total, near
end
# The signed areas of the triangles (c, a, b) over the ring's edges, summed: the area left of
# the ring, less 4π when the antipode of c lies there.
function _fan_area(ring, c)
    n = length(ring)
    area = 0.0
    for k in 1:n
        a = _v(ring[k]); b = _v(ring[mod1(k + 1, n)])
        area += 2 * atan(_dot(c, _cross(_sub(a, c), _sub(b, c))), 1 + _dot(a, b) + _dot(b, c) + _dot(c, a))
    end
    return area
end
# Whether the ring runs clockwise about the region it encloses.
function _isclockwise_sphere(ring)
    length(ring) >= 3 || return false
    s = (0.0, 0.0, 0.0)
    for k in 1:length(ring)
        s = _add(s, ring[k])
    end
    # a ring about a great circle has no mean: its first edge's pole serves
    c = _norm(s) > 1e-6 * length(ring) ? s : _cross(ring[1], ring[2])
    return mod(_fan_area(ring, _normalize(c)), 4π) > 2π + HALF_TOL
end
@inline function _on_arc(a, b, p, tol)
    nab = _cross(a, b)
    nn = _norm(nab)
    nn == 0 && return _norm(_sub(a, p)) <= tol
    return abs(_dot(nab, p)) <= tol * nn && _dot(_cross(a, p), nab) >= -tol * nn && _dot(_cross(p, b), nab) >= -tol * nn
end

GridInterface.fallback_ring_contains(::Planar, ring, p) = _in_ring_planar(ring, _xy(p))
GridInterface.fallback_ring_contains(::Spherical, ring, p) = _winding_sphere(ring, _v(p))

function GridInterface.fallback_contains(::Planar, grid, i, p)
    q = _xy(p)
    cellshape(grid) isa SingleRing && return _in_ring_planar(cell_boundary(grid, i), q)
    return _in_geometry(Planar(), cell_geometry(grid, i), q)
end
function GridInterface.fallback_contains(m::Spherical, grid, i, p)
    q = _v(p)
    sh = cellshape(grid)
    sh isa ConvexCells && return _in_convex_sphere(check_ring(m, cell_boundary(grid, i)), q)
    sh isa SingleRing && return _winding_sphere(check_ring(m, cell_boundary(grid, i)), q)
    return _in_geometry(m, cell_geometry(grid, i), q)
end
