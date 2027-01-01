# ===========================================================================
# A vector of polygons as a grid: the plainest grid there is. Moved here from
# ConservativeRegridding, which built it for bare polygon collections.
# ===========================================================================

"""
    PolygonVectorGrid(manifold, polygons::AbstractVector; cellshape = nothing, tessellation = Tessellating())

A vector of polygons as a grid: cell `i` is `polygons[i]`. The manifold is
required and never guessed. On a spherical manifold the vertices are
`UnitSphericalPoint`s.

The constructor reads every polygon once to find the grid's
[`cellshape`](@ref). It is [`ConvexCells`](@ref) when each polygon is one ring
without holes that is convex and counter-clockwise, and on a curved manifold
lies within 89° of the mean of its vertices. Otherwise it is
[`GeneralCells`](@ref): one concave, clockwise or holed polygon, or one
multipolygon, makes the whole grid general. A turn that is straight to within
the rounding of the coordinates counts as straight, so points along an edge
keep a ring convex. The shape is a type parameter, so `cellshape` is inferred.

Pass `cellshape` to skip the read: `ConvexCells()` or `SimpleCells()` for
rings the caller knows to be single, counter-clockwise and of that shape,
`GeneralCells()` for anything. On a single-ring grid [`cell_boundary`](@ref) is
the polygon's exterior ring, unclosed. On a general grid every other verb
comes from the geometry.

Pass `tessellation = Overlapping()` when the polygons may overlap. Overlap is
not looked for: [`tessellation`](@ref) returns what was passed. On an
overlapping grid cells that overlap are neighbours.

Its tree is the generic R-tree over the polygons' boxes, built on each
[`treeify`](@ref GridInterface.Trees.treeify). Wrap the grid in
[`GridAndTree`](@ref GridInterface.Trees.GridAndTree) to build the tree once.
"""
struct PolygonVectorGrid{M<:Manifold,V<:AbstractVector,S<:CellShape,T<:Tessellation}
    manifold::M
    polygons::V
    PolygonVectorGrid{M,V,S,T}(manifold, polygons) where {M<:Manifold,V<:AbstractVector,S<:CellShape,T<:Tessellation} =
        new{M,V,S,T}(manifold, polygons)
end
PolygonVectorGrid(manifold::Manifold, polygons::AbstractVector; cellshape::Union{Nothing,CellShape}=nothing,
        tessellation::Tessellation=Tessellating()) =
    _polygonvector(manifold, polygons, cellshape === nothing ? _vectorshape(manifold, polygons) : cellshape, tessellation)
_polygonvector(manifold::M, polygons::V, ::S, ::T) where {M,V,S,T} = PolygonVectorGrid{M,V,S,T}(manifold, polygons)
isgrid(::PolygonVectorGrid) = true
Base.broadcastable(g::PolygonVectorGrid) = Ref(g)
ncells(g::PolygonVectorGrid) = length(g.polygons)
best_manifold(g::PolygonVectorGrid) = g.manifold
cellshape(::PolygonVectorGrid{M,V,S}) where {M,V,S} = S()
tessellation(::PolygonVectorGrid{M,V,S,T}) where {M,V,S,T} = T()
Base.@propagate_inbounds function cell_geometry(g::PolygonVectorGrid, i::Integer)
    @boundscheck checkbounds(Bool, g.polygons, i) || _throw_bounds(g, i)
    return @inbounds g.polygons[i]
end
has_expensive_cell_geometry(::PolygonVectorGrid) = false
Base.show(io::IO, g::PolygonVectorGrid) = _show_line(io, g)
function Base.show(io::IO, ::MIME"text/plain", g::PolygonVectorGrid)
    _show_header(io, g)
    print(io, "\n  cellshape: ", nameof(typeof(cellshape(g))), "()")
    print(io, "\n  tessellation: ", nameof(typeof(tessellation(g))), "()")
end

# --- the ring of a single-ring polygon ------------------------------------------

# The exterior ring of a stored polygon as `cell_boundary` returns it: unclosed, its points the manifold's.
struct PolygonRing{P,R} <: AbstractVector{P}
    ring::R
    n::Int
end
Base.size(r::PolygonRing) = (r.n,)
Base.IndexStyle(::Type{<:PolygonRing}) = IndexLinear()
Base.@propagate_inbounds function Base.getindex(r::PolygonRing{P}, k::Int) where {P}
    @boundscheck 1 <= k <= r.n || throw(BoundsError(r, k))
    return _ringpoint(P, GI.getpoint(r.ring, k))
end
@inline _ringpoint(::Type{NTuple{2,Float64}}, p::NTuple{2,Float64}) = p
@inline _ringpoint(::Type{NTuple{2,Float64}}, p) = (Float64(GI.x(p)), Float64(GI.y(p)))
@inline _ringpoint(::Type{UnitSphericalPoint{Float64}}, p::UnitSphericalPoint{Float64}) = p
@inline _ringpoint(::Type{UnitSphericalPoint{Float64}}, p) =
    UnitSphericalPoint(Float64(GI.x(p)), Float64(GI.y(p)), Float64(GI.z(p)))
@inline _ringpointtype(m) = iscurved(m) ? UnitSphericalPoint{Float64} : NTuple{2,Float64}
@inline function PolygonRing(m, poly)
    ring = GI.getexterior(poly)
    n = GI.npoint(ring)
    closed = n > 1 && _samepoint(GI.getpoint(ring, 1), GI.getpoint(ring, n))
    return PolygonRing{_ringpointtype(m),typeof(ring)}(ring, n - closed)
end
@inline _samepoint(p, q) = GI.x(p) == GI.x(q) && GI.y(p) == GI.y(q) && (!GI.is3d(p) || GI.z(p) == GI.z(q))
cell_boundary(g::PolygonVectorGrid{M,V,<:SingleRing}, i::Integer) where {M,V} = PolygonRing(g.manifold, cell_geometry(g, i))

# --- the shape of a vector of polygons ------------------------------------------

_vectorshape(m, polygons) = all(p -> isconvexpolygon(m, p), polygons) ? ConvexCells() : GeneralCells()

# Whether `polygon` is one ring without holes, convex and counter-clockwise, and on a curved
# manifold within 89° of the mean of its vertices. Repeated points are skipped. A turn that is
# straight to within the rounding of the coordinates counts as straight, and a turn back
# along an edge does not.
function isconvexpolygon(m, poly)
    (GI.geomtrait(poly) isa GI.PolygonTrait && GI.nring(poly) == 1) || return false
    r = PolygonRing(m, poly)
    length(r) >= 3 || return false
    return iscurved(m) ? _isconvexring(_GnomonicRing(r)) : _isconvexring(r)
end

# A ring on the sphere seen in the plane tangent at the mean of its vertices. Great circles map
# to straight lines there, so the ring is convex on the sphere exactly when its image is.
struct _GnomonicRing{R}
    ring::R
    centre::NTuple{3,Float64}
    east::NTuple{3,Float64}
    north::NTuple{3,Float64}
end
function _GnomonicRing(r::PolygonRing)
    s = (0.0, 0.0, 0.0)
    for p in r
        s = s .+ (p[1], p[2], p[3])
    end
    len = sqrt(sum(abs2, s))
    c = len > 0 ? s ./ len : (0.0, 0.0, 0.0)         # no mean direction: every vertex then fails the hemisphere test
    # an axis far from the centre, made orthogonal to it
    a = abs(c[1]) <= abs(c[2]) && abs(c[1]) <= abs(c[3]) ? (1.0, 0.0, 0.0) : abs(c[2]) <= abs(c[3]) ? (0.0, 1.0, 0.0) : (0.0, 0.0, 1.0)
    e = _cross3(a, c)
    elen = sqrt(sum(abs2, e))
    e = elen > 0 ? e ./ elen : e
    return _GnomonicRing(r, c, e, _cross3(c, e))
end
@inline _cross3(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
@inline _dot3(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
# cos(89°): past it the image runs off and rounding grows with it
const _HEMISPHERE_MARGIN = 0.0174524064372835
Base.length(g::_GnomonicRing) = length(g.ring)
# the image of vertex k, or `nothing` outside the hemisphere
@inline function _planepoint(g::_GnomonicRing, k)
    p = @inbounds g.ring[k]
    v = (p[1], p[2], p[3])
    w = _dot3(v, g.centre)
    w > _HEMISPHERE_MARGIN || return nothing
    return (_dot3(v, g.east) / w, _dot3(v, g.north) / w)
end
@inline _planepoint(r::PolygonRing, k) = @inbounds r[k]
# How far a rounding of the stored coordinates moves the point: by its size on the plane, and
# on the sphere by the stretch of the image, which is one at the centre.
@inline _magnitude(::PolygonRing, p) = max(abs(p[1]), abs(p[2]))
@inline _magnitude(::_GnomonicRing, p) = sqrt(1 + p[1]^2 + p[2]^2)

# The quarter turn an edge's direction lies in, counted counter-clockwise from east.
@inline _quadrant(dx, dy) = dx > 0 && dy >= 0 ? 0 : dx <= 0 && dy > 0 ? 1 : dx < 0 && dy <= 0 ? 2 : 3

# A planar ring is convex and counter-clockwise when no turn is to the right, some turn is to
# the left, and the edge directions go once round. `turn` is the cross product of two
# consecutive edges. Its rounding, and that of coordinates as large as `scale`, is within `band`.
function _isconvexring(ring)
    n = length(ring)
    scale = 0.0
    for k in 1:n
        p = _planepoint(ring, k)
        p === nothing && return false
        (isfinite(p[1]) && isfinite(p[2])) || return false
        scale = max(scale, _magnitude(ring, p))
    end
    first_edge = previous = (0.0, 0.0)
    nedges = 0; quarters = 0; left = false
    a = _planepoint(ring, 1)::NTuple{2,Float64}
    for k in 1:n+1
        closing = k == n + 1
        if closing
            nedges == 0 && return false
            d = first_edge
        else
            b = _planepoint(ring, k == n ? 1 : k + 1)::NTuple{2,Float64}
            d = (b[1] - a[1], b[2] - a[2])
            a = b
            (d[1] == 0 && d[2] == 0) && continue        # a repeated point
            nedges += 1
            if nedges == 1
                first_edge = previous = d
                continue
            end
        end
        turn = previous[1] * d[2] - previous[2] * d[1]
        band = 8 * eps(Float64) * (abs(previous[1] * d[2]) + abs(previous[2] * d[1]) +
            scale * (abs(previous[1]) + abs(previous[2]) + abs(d[1]) + abs(d[2])))
        turn < -band && return false                                             # a turn to the right
        if turn > band
            left = true
        else
            previous[1] * d[1] + previous[2] * d[2] > 0 || return false         # a turn back along the edge
        end
        step = mod(_quadrant(d[1], d[2]) - _quadrant(previous[1], previous[2]), 4)
        quarters += step == 3 ? -1 : step
        previous = d
    end
    return left && nedges >= 3 && quarters == 4
end
