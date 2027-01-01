# --- geometric neighbours ---------------------------------------------------
_onseg(::Planar, a, b, q, tol) = begin
    a2, b2, q2 = _xy(a), _xy(b), _xy(q)
    dx, dy = b2[1] - a2[1], b2[2] - a2[2]
    L = abs(dx) + abs(dy)
    abs(dx * (q2[2] - a2[2]) - dy * (q2[1] - a2[1])) <= tol * max(L, 1e-300) &&
        min(a2[1], b2[1]) - tol <= q2[1] <= max(a2[1], b2[1]) + tol &&
        min(a2[2], b2[2]) - tol <= q2[2] <= max(a2[2], b2[2]) + tol
end
_onseg(::Spherical, a, b, q, tol) = begin
    a3, b3, q3 = _v(a), _v(b), _v(q)
    nab = _cross(a3, b3); nn = _norm(nab)
    nn == 0 && return _norm(_sub(a3, q3)) <= tol
    abs(_dot(nab, q3)) <= tol * nn && _dot(_cross(a3, q3), nab) >= -tol * nn && _dot(_cross(q3, b3), nab) >= -tol * nn
end
_same(::Planar, a, b, tol) = (x = _xy(a); y = _xy(b); abs(x[1] - y[1]) + abs(x[2] - y[2]) <= tol)
_same(::Spherical, a, b, tol) = _norm(_sub(_v(a), _v(b))) <= tol

function _on_boundary(m, ring, q, tol)
    n = length(ring)
    for k in 1:n
        _onseg(m, ring[k], ring[mod1(k + 1, n)], q, tol) && return true
    end
    return false
end

# number of distinct boundary points shared by two rings (2+ = an edge)
function _shared_points(m, ra, rb, tol)
    n = 0
    first_shared = nothing
    for q in ra
        _on_boundary(m, rb, q, tol) || continue
        if first_shared === nothing
            first_shared = q; n = 1
        elseif !_same(m, first_shared, q, tol)
            return 2
        end
    end
    for q in rb
        _on_boundary(m, ra, q, tol) || continue
        if first_shared === nothing
            first_shared = q; n = 1
        elseif !_same(m, first_shared, q, tol)
            return 2
        end
    end
    return n
end

_tol(::Planar, ext) = 1e-9 * max(ext.X[2] - ext.X[1], ext.Y[2] - ext.Y[1], 1e-300)
_tol(::Spherical, ext) = 1e-9
# The extent grown by the tolerance of the shared-point test, so that the tree finds every cell the test accepts.
_widened(e::Extents.Extent, tol) = Extents.Extent(X=(e.X[1] - tol, e.X[2] + tol), Y=(e.Y[1] - tol, e.Y[2] + tol))
_widened(e::SphericalCap, tol) = SphericalCap(e.point, e.radius + tol)

# azimuth of q about centre c, counter-clockwise seen from outside / from above
_azimuth(::Planar, c, q) = (a = _xy(c); b = _xy(q); atan(b[2] - a[2], b[1] - a[1]))
function _azimuth(::Spherical, c, q)
    n = _v(c)
    ref = abs(n[3]) < 0.9 ? (0.0, 0.0, 1.0) : (1.0, 0.0, 0.0)
    e1 = _normalize(_sub(ref, _scale(n, _dot(ref, n))))
    e2 = _cross(n, e1)
    v = _v(q)
    return atan(_dot(v, e2), _dot(v, e1))
end
_mid(::Planar, a, b) = ((_xy(a)[1] + _xy(b)[1]) / 2, (_xy(a)[2] + _xy(b)[2]) / 2)
_mid(::Spherical, a, b) = _normalize(_add(_v(a), _v(b)))

GridInterface.fallback_neighbors(m::Manifold, grid, i, conn::Connectivity) =
    _neighbors_in(m, grid, _query_tree(grid), i, conn, _neighborshape(tessellation(grid), grid))
# Cells that overlap may share no boundary point, so an overlapping grid of any shape takes
# the touching test.
_neighborshape(::GridInterface.Tessellation, grid) = cellshape(grid)
_neighborshape(::GridInterface.Overlapping, grid) = GeneralCells()

function _neighbors_in(m, grid, tree, i, conn, ::SingleRing)
    ra = check_ring(m, cell_boundary(grid, i))
    ext = cell_extent(grid, i)
    tol = _tol(m, m isa Planar ? ext : nothing)
    reach = _widened(ext, tol)
    out = Int[]
    STI.depth_first_search(e -> _ext_intersects(e, reach), tree) do j
        j == i && return nothing
        k = _shared_points(m, ra, cell_boundary(grid, j), tol)
        (k == 0 || (conn isa Edge && k < 2)) || push!(out, j)
        nothing
    end
    # Counter-clockwise along cell i's ring, starting across the edge (corner 1,
    # corner 2): each neighbour sits at the middle of the stretch of i's boundary
    # it shares, measured in corner units (edge k spans [k-1, k)), so Edge
    # neighbour k lies across edge k. On non-conforming or curved-edge grids the
    # shared stretch is measured along the full (densified) boundary.
    rb = cell_boundary(grid, i)
    par = _corner_params(m, rb, cell_corners(grid, i))
    n = length(cell_corners(grid, i))
    # Ties (several cells meeting cell i at one point, e.g. around a pole) by
    # azimuth about i's centroid, measured from the side opposite that point.
    c = cell_centroid(grid, i)
    key = map(out) do j
        t = _shared_mid(m, rb, par, n, cell_boundary(grid, j), tol)
        q = _ring_point(m, rb, par, n, t)
        (round(mod(t - 0.5, n); digits=9), mod2pi(_azimuth(m, c, cell_centroid(grid, j)) - _azimuth(m, c, q) + π))
    end
    return out[sortperm(key)]
end

# corner-unit parameter of each boundary point of ring rb (corner k at k-1)
function _corner_params(m, rb, cs)
    nb, n = length(rb), length(cs)
    idx = zeros(Int, n)
    b = 1
    for k in 1:n, _ in 1:nb
        if _same(m, rb[b], cs[k], 1e-12)
            idx[k] = b; break
        end
        b = mod1(b + 1, nb)
    end
    par = zeros(nb)
    any(==(0), idx) && return [(b - 1) * n / nb for b in 1:nb]     # corners not found: uniform
    for k in 1:n
        b0 = idx[k]; b1 = idx[mod1(k + 1, n)]
        span = mod(b1 - b0, nb); span == 0 && (span = nb)
        for s in 0:span-1
            par[mod1(b0 + s, nb)] = (k - 1) + s / span
        end
    end
    return par
end
# parameter (corner units) of point q on ring rb, or nothing
function _ring_param(m, rb, par, n, q, tol)
    nb = length(rb)
    for b in 1:nb
        a = rb[b]; c = rb[mod1(b + 1, nb)]
        _same(m, a, q, tol) && return par[b]
        if _onseg(m, a, c, q, tol)
            f = _chord(m, a, q) / max(_chord(m, a, c), 1e-300)
            pb = par[b]; pc = par[mod1(b + 1, nb)]
            pc < pb && (pc += n)
            return pb + f * (pc - pb)
        end
    end
    return nothing
end
# the boundary point at corner-unit parameter t (nearest boundary point)
function _ring_point(m, rb, par, n, t)
    best = 1; d = Inf
    for b in eachindex(rb)
        e = abs(mod(par[b] - t + n / 2, n) - n / 2)
        e < d && ((best, d) = (b, e))
    end
    return rb[best]
end
_chord(::Planar, a, b) = (x = _xy(a); y = _xy(b); hypot(x[1] - y[1], x[2] - y[2]))
_chord(::Spherical, a, b) = _norm(_sub(_v(a), _v(b)))
function _shared_mid(m, rb, par, n, rj, tol)
    ts = Float64[]
    for q in rj
        t = _ring_param(m, rb, par, n, q, tol)
        t === nothing || push!(ts, mod(t, n))
    end
    for (b, q) in enumerate(rb)
        _on_boundary(m, rj, q, tol) && push!(ts, mod(par[b], n))
    end
    isempty(ts) && return 0.5
    sort!(ts)
    # the shared stretch is short: if it wraps past corner 1, unwrap it
    gaps = [ts[mod1(k + 1, length(ts))] - ts[k] + (k == length(ts) ? n : 0) for k in eachindex(ts)]
    k = argmax(gaps)                          # the largest gap is outside the stretch
    lo = ts[mod1(k + 1, length(ts))]; hi = ts[k]
    hi < lo && (hi += n)
    return mod((lo + hi) / 2, n)
end
# general cells, and any overlapping grid: "touching" (shared boundary or overlapping area); unordered
function _neighbors_in(m, grid, tree, i, conn, ::GridInterface.CellShape)
    A = _cellpolys(m, grid, i)
    ext = cell_extent(grid, i)
    out = Int[]
    STI.depth_first_search(e -> _ext_intersects(e, ext), tree) do j
        j == i && return nothing
        _intersects(m, A, _cellpolys(m, grid, j)) && push!(out, j)
        nothing
    end
    return sort!(out)
end
