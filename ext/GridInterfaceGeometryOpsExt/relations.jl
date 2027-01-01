# segment/arc intersection: :none, :touch (at an endpoint, collinear) or :cross (proper)
function _seg_relation(::Planar, a, b, c, d; tol=1e-12)
    o(p, q, r) = (q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1])
    s = tol * max(1.0, abs(a[1]), abs(a[2]), abs(b[1]), abs(b[2]))
    d1 = o(c, d, a); d2 = o(c, d, b); d3 = o(a, b, c); d4 = o(a, b, d)
    if ((d1 > s && d2 < -s) || (d1 < -s && d2 > s)) && ((d3 > s && d4 < -s) || (d3 < -s && d4 > s))
        return :cross
    end
    on(p, q, r, dd) = abs(dd) <= s && min(p[1], q[1]) - s <= r[1] <= max(p[1], q[1]) + s &&
        min(p[2], q[2]) - s <= r[2] <= max(p[2], q[2]) + s
    (on(c, d, a, d1) || on(c, d, b, d2) || on(a, b, c, d3) || on(a, b, d, d4)) && return :touch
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
# A within B: no proper crossing, every point of A in B, no point of B strictly inside A
_within(m, A, B) = _edge_relation(m, A, B) !== :cross &&
    all(q -> _in_polys(m, B, q), _allpts(A)) && !any(q -> _strictly_in_polys(m, A, q), _allpts(B))
