# Tiny hand-written grids used by the unit tests and the conformance runs.
using GridInterface
using GridInterface.Indices, GridInterface.Geometry, GridInterface.Trees, GridInterface.Location,
    GridInterface.Neighbors, GridInterface.Vertices, GridInterface.Subsets
using GridInterface: SmallVector, AbstractWrappedGrid, split_weight, subtree_indices
using GridInterface: parentindices   # Base exports a parentindices too: name ours explicitly
import GeometryOps as GO
import GeometryOpsCore as GOC
using GeometryOps.UnitSpherical: UnitSphericalPoint, SphericalCap
import Extents
import GeoInterface as GI

"A fixed-size ring with no heap storage."
struct SRing{N,P} <: AbstractVector{P}
    pts::NTuple{N,P}
end
Base.size(::SRing{N}) where {N} = (N,)
Base.IndexStyle(::Type{<:SRing}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(r::SRing, i::Int) = r.pts[i]

# ---------------------------------------------------------------------------
# 1. The minimal planar grid: nx × ny unit squares, column-major. Only the
#    required set: ncells, best_manifold, cellshape, cell_boundary.
# ---------------------------------------------------------------------------
struct TinyPlanar
    nx::Int
    ny::Int
end
GridInterface.isgrid(::TinyPlanar) = true
GridInterface.ncells(g::TinyPlanar) = g.nx * g.ny
GOC.best_manifold(::TinyPlanar) = GOC.Planar()
GridInterface.cellshape(::TinyPlanar) = GridInterface.ConvexCells()
function GridInterface.cell_boundary(g::TinyPlanar, i::Integer)
    1 <= i <= GridInterface.ncells(g) || throw(BoundsError(g, i))
    x = Float64((i - 1) % g.nx); y = Float64((i - 1) ÷ g.nx)
    return SRing(((x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)))
end

# ---------------------------------------------------------------------------
# 2. A polygon bag: GeneralCells, overlapping (two overlapping squares, a
#    square with a hole, a two-part multipolygon).
# ---------------------------------------------------------------------------
struct PolygonBag
    geoms::Vector{Any}
end
GridInterface.isgrid(::PolygonBag) = true
function PolygonBag()
    sq(x0, y0, s) = [(x0, y0), (x0 + s, y0), (x0 + s, y0 + s), (x0, y0 + s), (x0, y0)]
    holey = GI.Polygon([GI.LinearRing(sq(10.0, 0.0, 4.0)), GI.LinearRing(reverse(sq(11.0, 1.0, 2.0)))])
    multi = GI.MultiPolygon([GI.Polygon([GI.LinearRing(sq(20.0, 0.0, 1.0))]), GI.Polygon([GI.LinearRing(sq(22.0, 0.0, 1.0))])])
    PolygonBag(Any[GI.Polygon([GI.LinearRing(sq(0.0, 0.0, 2.0))]), GI.Polygon([GI.LinearRing(sq(1.0, 1.0, 2.0))]), holey, multi])
end
GridInterface.ncells(b::PolygonBag) = length(b.geoms)
GOC.best_manifold(::PolygonBag) = GOC.Planar()
GridInterface.tessellation(::PolygonBag) = GridInterface.Overlapping()
GridInterface.cell_geometry(b::PolygonBag, i::Integer) = b.geoms[i]

# ---------------------------------------------------------------------------
# 3. A tiny spherical grid: gnomonic cube sphere, n × n cells per face, as a
#    six-face member of the structured family (the five face hooks only).
#    Edges are great-circle arcs, so the cells are convex. Cell indices are
#    face-major, column-major within a face.
# ---------------------------------------------------------------------------
using GridInterface.Structured
struct TinyCubeSphere
    n::Int
end
@structured_quadrilateral TinyCubeSphere
const _FACES = (((1, 0, 0), (0, 1, 0), (0, 0, 1)), ((-1, 0, 0), (0, 0, 1), (0, 1, 0)),
                ((0, 1, 0), (0, 0, 1), (1, 0, 0)), ((0, -1, 0), (1, 0, 0), (0, 0, 1)),
                ((0, 0, 1), (1, 0, 0), (0, 1, 0)), ((0, 0, -1), (0, 1, 0), (1, 0, 0)))
GOC.best_manifold(::TinyCubeSphere) = GOC.Spherical(; radius=1.0)
GridInterface.isglobal(::TinyCubeSphere) = true
@inline function _cubept(f, u, v)
    N, U, V = _FACES[f]
    x = N[1] + u * U[1] + v * V[1]; y = N[2] + u * U[2] + v * V[2]; z = N[3] + u * U[3] + v * V[3]
    r = sqrt(x^2 + y^2 + z^2)
    return UnitSphericalPoint(x / r, y / r, z / r)
end
Structured.nfaces(::TinyCubeSphere) = 6
Structured.facesize(g::TinyCubeSphere, f) = (g.n, g.n)
Structured.facevertex(g::TinyCubeSphere, f, a, b) = _cubept(f, -1 + 2(a - 1) / g.n, -1 + 2(b - 1) / g.n)
Structured.faceindex(g::TinyCubeSphere, f, i, j) = (f - 1) * g.n^2 + (j - 1) * g.n + i
function Structured.facecell(g::TinyCubeSphere, k)
    n = g.n
    f = (k - 1) ÷ n^2 + 1
    r = (k - 1) % n^2
    return (f, r % n + 1, r ÷ n + 1)
end
# The face and side across each face's side and whether it runs the other way,
# found by matching the two end vertices of the sides in `_cubept`'s chart
# (side s runs from corner s to corner s+1 of the face's (u, v) square).
_samept(a, b) = all(abs.(a .- b) .< 1e-9)
const _CUBE_SEAMS = let
    corner(f, c) = _cubept(f, ((-1, 1, 1, -1))[c], ((-1, -1, 1, 1))[c])
    ends(f, s) = (corner(f, s), corner(f, mod1(s + 1, 4)))
    ntuple(f -> ntuple(s -> begin
            p, q = ends(f, s)
            for f2 in 1:6, s2 in 1:4
                (f2 == f && s2 == s) && continue
                p2, q2 = ends(f2, s2)
                _samept(p, q2) && _samept(q, p2) && return (f2, s2, true)
                _samept(p, p2) && _samept(q, q2) && return (f2, s2, false)
            end
            error("cube edge ($f, $s) has no partner")
        end, 4), 6)
end
# index p along a side, counted from the side's start, and back
_cube_sidepos(n, i, j, s) = s == 1 ? i : s == 2 ? j : s == 3 ? n + 1 - i : n + 1 - j
_cube_sidecell(n, s, p) = s == 1 ? (p, 1) : s == 2 ? (n, p) : s == 3 ? (n + 1 - p, n) : (1, n + 1 - p)
function Structured.facecross(g::TinyCubeSphere, f, i, j, s)
    f2, s2, rev = _CUBE_SEAMS[f][s]
    p = _cube_sidepos(g.n, i, j, s)
    rev && (p = g.n + 1 - p)
    i2, j2 = _cube_sidecell(g.n, s2, p)
    return (f2, i2, j2, s2)
end

# ---------------------------------------------------------------------------
# 4. Typed ids: TinyPlanar's lattice naming its cells `PlanarCell(column, row)`
#    (0-based) instead of by index. Ordered as the indices are.
# ---------------------------------------------------------------------------
struct PlanarCell <: GridInterface.AbstractCellID
    ix::Int32
    iy::Int32
end
Base.isless(a::PlanarCell, b::PlanarCell) = isless((a.iy, a.ix), (b.iy, b.ix))
struct IdPlanar
    nx::Int
    ny::Int
end
GridInterface.isgrid(::IdPlanar) = true
GridInterface.ncells(g::IdPlanar) = g.nx * g.ny
GOC.best_manifold(::IdPlanar) = GOC.Planar()
GridInterface.cellshape(::IdPlanar) = GridInterface.ConvexCells()
GridInterface.cell_boundary(g::IdPlanar, i::Integer) = GridInterface.cell_boundary(TinyPlanar(g.nx, g.ny), i)
function GridInterface.cell_id(g::IdPlanar, i::Integer)
    1 <= i <= GridInterface.ncells(g) || throw(BoundsError(g, i))
    return PlanarCell((i - 1) % g.nx, (i - 1) ÷ g.nx)
end
GridInterface.localindex(g::IdPlanar, c::PlanarCell) =
    (0 <= c.ix < g.nx && 0 <= c.iy < g.ny) ? Int(c.iy) * g.nx + Int(c.ix) + 1 : nothing
GridInterface.cell_area(g::IdPlanar, i::Integer) = (1 <= i <= GridInterface.ncells(g) || throw(BoundsError(g, i)); 1.0)

# ---------------------------------------------------------------------------
# 5. The four-method spherical grid: lon/lat cells with great-circle edges.
#    Pole cells repeat the pole point (their corners collapse to three).
# ---------------------------------------------------------------------------
struct MinLonLat
    nlon::Int
    nlat::Int
end
GridInterface.isgrid(::MinLonLat) = true
GridInterface.ncells(g::MinLonLat) = g.nlon * g.nlat
GOC.best_manifold(::MinLonLat) = GOC.Spherical(; radius=1.0)
GridInterface.cellshape(::MinLonLat) = GridInterface.SimpleCells()
function GridInterface.cell_boundary(g::MinLonLat, i::Integer)
    1 <= i <= GridInterface.ncells(g) || throw(BoundsError(g, i))
    a = (i - 1) % g.nlon; b = (i - 1) ÷ g.nlon
    x0 = -180 + 360a / g.nlon; x1 = -180 + 360(a + 1) / g.nlon
    y0 = -90 + 180b / g.nlat; y1 = -90 + 180(b + 1) / g.nlat
    f = GO.UnitSphereFromGeographic()
    return SRing((f((x0, y0)), f((x1, y0)), f((x1, y1)), f((x0, y1))))
end

# The same grid handing out lon/lat tuples on a spherical manifold: refused.
struct TupleLonLat end
GridInterface.isgrid(::TupleLonLat) = true
GridInterface.ncells(::TupleLonLat) = 4
GOC.best_manifold(::TupleLonLat) = GOC.Spherical(; radius=1.0)
GridInterface.cellshape(::TupleLonLat) = GridInterface.SimpleCells()
GridInterface.cell_boundary(::TupleLonLat, i::Integer) =
    SRing(((10.0i, 0.0), (10.0i + 10, 0.0), (10.0i + 10, 10.0), (10.0i, 10.0)))

# ---------------------------------------------------------------------------
# 6. Explicit connectivity, no keys: a 2 × 2 planar quad mesh (4 cells, 9
#    vertices) answering the dense vertex verbs from arrays. Its numbering is
#    analytic, so nothing is built for it and its keys are derived.
# ---------------------------------------------------------------------------
struct ExplicitQuads end
GridInterface.isgrid(::ExplicitQuads) = true
const _EQ_CELLS = ([1, 2, 5, 4], [2, 3, 6, 5], [4, 5, 8, 7], [5, 6, 9, 8])
# fans CCW; open fans from the boundary edge where the fan starts
const _EQ_FANS = ([1], [2, 1], [2], [1, 3], [4, 3, 1, 2], [4, 2], [3], [3, 4], [4])
GridInterface.ncells(::ExplicitQuads) = 4
GOC.best_manifold(::ExplicitQuads) = GOC.Planar()
GridInterface.cellshape(::ExplicitQuads) = GridInterface.ConvexCells()
GridInterface.cell_boundary(g::ExplicitQuads, i::Integer) =
    SRing(ntuple(j -> GridInterface.vertex_point(g, _EQ_CELLS[i][j]), 4))
GridInterface.has_analytic_vertex_numbering(::ExplicitQuads) = true
GridInterface.nvertices(::ExplicitQuads) = 9
GridInterface.cell_vertices(::ExplicitQuads, i::Integer) = _EQ_CELLS[i]
GridInterface.vertex_cells(::ExplicitQuads, v::Integer) = _EQ_FANS[v]
GridInterface.vertex_point(::ExplicitQuads, v::Integer) = (Float64((v - 1) % 3), Float64((v - 1) ÷ 3))
GridInterface.vertex_isopen(::ExplicitQuads, v::Integer) = v != 5

# The same declaration without the methods: every dense verb is a provider error.
struct ForgetfulQuads end
GridInterface.isgrid(::ForgetfulQuads) = true
GridInterface.ncells(::ForgetfulQuads) = 4
GOC.best_manifold(::ForgetfulQuads) = GOC.Planar()
GridInterface.cellshape(::ForgetfulQuads) = GridInterface.ConvexCells()
GridInterface.cell_boundary(::ForgetfulQuads, i::Integer) = GridInterface.cell_boundary(ExplicitQuads(), i)
GridInterface.has_analytic_vertex_numbering(::ForgetfulQuads) = true

# ---------------------------------------------------------------------------
# 7. Analytic keys, no numbering: TinyPlanar's lattice naming its vertices by
#    their lowest cell. The dense numbering is derived (VertexNumbering).
# ---------------------------------------------------------------------------
struct KeyedPlanar
    nx::Int
    ny::Int
end
GridInterface.isgrid(::KeyedPlanar) = true
GridInterface.ncells(g::KeyedPlanar) = g.nx * g.ny
GOC.best_manifold(::KeyedPlanar) = GOC.Planar()
GridInterface.cellshape(::KeyedPlanar) = GridInterface.ConvexCells()
GridInterface.cell_boundary(g::KeyedPlanar, i::Integer) = GridInterface.cell_boundary(TinyPlanar(g.nx, g.ny), i)
GridInterface.has_analytic_vertices(::KeyedPlanar) = true
const _KP_COFF = ((0, 0), (1, 0), (1, 1), (0, 1))     # corner k of cell (cx, cy) is lattice point (cx, cy) + _KP_COFF[k]
_kp_lattice(g::KeyedPlanar, i, k) = ((i - 1) % g.nx + _KP_COFF[k][1], (i - 1) ÷ g.nx + _KP_COFF[k][2])
function GridInterface.vertex_key(g::KeyedPlanar, i::Integer, k::Integer)
    vx, vy = _kp_lattice(g, Int(i), Int(k))
    ox, oy = max(vx - 1, 0), max(vy - 1, 0)             # the lowest cell at the lattice point
    return GridInterface.VertexKey(ox + g.nx * oy + 1, findfirst(==((vx - ox, vy - oy)), _KP_COFF))
end
function GridInterface.vertex_cells(g::KeyedPlanar, key::GridInterface.VertexKey)
    vx, vy = _kp_lattice(g, key.cell, key.corner)
    quads = ((vx, vy), (vx - 1, vy), (vx - 1, vy - 1), (vx, vy - 1))      # CCW: NE, NW, SW, SE
    inside(q) = 0 <= q[1] < g.nx && 0 <= q[2] < g.ny
    # an open fan starts just after the gap
    start = something(findfirst(j -> inside(quads[j]) && !inside(quads[mod1(j - 1, 4)]), 1:4), 1)
    return [q[1] + g.nx * q[2] + 1 for q in (quads[mod1(start + j, 4)] for j in 0:3) if inside(q)]
end

# An index vector that is ascending by construction and says so.
struct Promised <: AbstractVector{Int}
    n::Int
end
Base.size(p::Promised) = (p.n,)
Base.getindex(p::Promised, k::Int) = 2k
GridInterface.is_strictly_ascending(::Promised) = true
