# segment/arc intersection: :none, :touch (at an endpoint, collinear) or :cross (proper)
function _seg_relation(::Planar, a, b, c, d; tol=1e-12)
    o(p, q, r) = (q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1])
    s = tol * max(1.0, abs(a[1]), abs(a[2]), abs(b[1]), abs(b[2]))
    # `o` is a distance from p-q times the length of p-q, so a short segment has a smaller bound
    sab = s * min(1.0, abs(b[1] - a[1]) + abs(b[2] - a[2])); scd = s * min(1.0, abs(d[1] - c[1]) + abs(d[2] - c[2]))
    d1 = o(c, d, a); d2 = o(c, d, b); d3 = o(a, b, c); d4 = o(a, b, d)
    if ((d1 > scd && d2 < -scd) || (d1 < -scd && d2 > scd)) && ((d3 > sab && d4 < -sab) || (d3 < -sab && d4 > sab))
        return :cross
    end
    on(p, q, r, dd, bound) = abs(dd) <= bound && min(p[1], q[1]) - s <= r[1] <= max(p[1], q[1]) + s &&
        min(p[2], q[2]) - s <= r[2] <= max(p[2], q[2]) + s
    (on(c, d, a, d1, scd) || on(c, d, b, d2, scd) || on(a, b, c, d3, sab) || on(a, b, d, d4, sab)) && return :touch
    return :none
end
function _seg_relation(::Spherical, a, b, c, d; tol=1e-12)
    n1 = _cross(a, b); n2 = _cross(c, d)
    (_norm(n1) == 0 || _norm(n2) == 0) && return :none
    t = _cross(n1, n2)
    if _norm(t) <= tol * _norm(n1) * _norm(n2)
        # same great circle: overlapping arcs touch
        (_on_arc(a, b, c, tol) || _on_arc(a, b, d, tol) || _on_arc(c, d, a, tol) || _on_arc(c, d, b, tol)) && return :touch
        return :none
    end
    t = _normalize(t)
    for x in (t, _scale(t, -1.0))
        _on_arc(a, b, x, tol) && _on_arc(c, d, x, tol) || continue
        endpoint = min(_norm(_sub(x, a)), _norm(_sub(x, b)), _norm(_sub(x, c)), _norm(_sub(x, d))) <= 1e-12
        return endpoint ? :touch : :cross
    end
    return :none
end

# worst relation between the edges of two polygon sets (:cross dominates :touch)
function _edge_relation(m, A, B)
    rel = :none
    for pa in A, ra in pa, pb in B, rb in pb
        na, nb = length(ra), length(rb)
        for i in 1:na, j in 1:nb
            r = _seg_relation(m, ra[i], ra[mod1(i + 1, na)], rb[j], rb[mod1(j + 1, nb)])
            r === :cross && return :cross
            r === :touch && (rel = :touch)
        end
    end
    return rel
end
_allpts(P) = (q for poly in P for r in poly for q in r)

_intersects(m, A, B) = _edge_relation(m, A, B) !== :none ||
    any(q -> _in_polys(m, B, q), _allpts(A)) || any(q -> _in_polys(m, A, q), _allpts(B))
# A within B: no proper crossing, every point of A in B, no point of B strictly inside A. Where
# the boundaries touch, an edge may still leave the region between two touching points, and A
# may fill a hole or a notch of B, so there the stretches between the touching points and one
# interior point decide.
function _within(m, A, B)
    relation = _edge_relation(m, A, B)
    relation === :cross && return false
    all(q -> _in_polys(m, B, q), _allpts(A)) || return false
    any(q -> _strictly_in_polys(m, A, q), _allpts(B)) && return false
    relation === :none && return true
    all(q -> _in_polys(m, B, q), _stretches(m, A, B)) || return false
    any(q -> _strictly_in_polys(m, A, q), _stretches(m, B, A)) && return false
    return all(_parts(A)) do part
        q = _interior_point(m, part)
        q === nothing || _in_polys(m, B, q)
    end
end
# The polygons of a set, each as a set of its own.
_parts(polys) = ([poly] for poly in polys)

_on_edge(::Spherical, a, b, q) = _on_arc(a, b, q, 1e-12)
_on_edge(::Planar, a, b, q) = _on_ring_planar((a, b), q)
# The midpoints of the stretches into which the vertices of B cut the edges of A, less those
# of the stretches that run along an edge of B.
function _stretches(m, A, B)
    Ring = _ringtype(m)
    out = Ring()
    for poly in A, r in poly, k in eachindex(r)
        a, b = r[k], r[mod1(k + 1, length(r))]
        ends = push!(Ring(), a, b)
        for q in _allpts(B)
            _on_edge(m, a, b, q) && push!(ends, q)
        end
        sort!(ends; by=q -> _chord(m, a, q))
        for n in 1:length(ends)-1
            p, q = ends[n], ends[n+1]
            _chord(m, p, q) > 1e-12 || continue
            any(poly -> any(r -> _runs_along(m, r, p, q), poly), B) || push!(out, _mid(m, p, q))
        end
    end
    return out
end
_runs_along(m, r, p, q) = any(k -> (a = r[k]; b = r[mod1(k + 1, length(r))]; _on_edge(m, a, b, p) && _on_edge(m, a, b, q)), eachindex(r))
# A point strictly inside a polygon set: beside the middle of an edge, as near as it takes.
function _interior_point(m, polys)
    for poly in polys, r in poly, k in eachindex(r)
        a, b = r[k], r[mod1(k + 1, length(r))]
        for f in (0.25, 1e-2, 1e-4, 1e-6, -0.25, -1e-2, -1e-4, -1e-6)
            q = _beside(m, a, b, f)
            _strictly_in_polys(m, polys, q) && return q
        end
    end
    return nothing
end
# The point to the left of the middle of an edge, `f` edge lengths away.
_beside(::Planar, a, b, f) = ((a[1] + b[1]) / 2 - f * (b[2] - a[2]), (a[2] + b[2]) / 2 + f * (b[1] - a[1]))
_beside(::Spherical, a, b, f) = _normalize(_add(_mid(Spherical(), a, b), _scale(_cross(a, b), f)))
