# Structured grids whose types belong to another package. Each has a supertype
# of its own. It implements the face hooks and joins with `@structured_quadrilateral` (or
# `@lattice`), as any grid type does. Each foreign type has a twin with no
# supertype and the same hook bodies, so the two can be compared verb by verb.
# Needs grids.jl (the cube's chart).

"The supertype the other package gives its grids."
abstract type ElsewhereGrid end

# ---------------------------------------------------------------------------
# 1. One face with separable axes, on the plane or the sphere. The spherical
#    grid covers the globe: its east and west borders are one seam, and its
#    first and last rows collapse onto the poles.
# ---------------------------------------------------------------------------
struct PlainAxes{M,X,Y}
    manifold::M
    x::X
    y::Y
end
@structured_quadrilateral PlainAxes except = (maxneighbors,)
struct ForeignAxes{M,X,Y} <: ElsewhereGrid
    manifold::M
    x::X
    y::Y
end
@structured_quadrilateral ForeignAxes except = (maxneighbors,)

for T in (:PlainAxes, :ForeignAxes)
    @eval begin
        GOC.best_manifold(g::$T) = g.manifold
        Structured.facesize(g::$T, f) = (length(g.x) - 1, length(g.y) - 1)
        Structured.has_faceaxes(::$T, f) = true
        Structured.faceaxes(g::$T, f) = (g.x, g.y)
        # the plane
        Structured.facevertex(g::$T{GOC.Planar}, f, a, b) = (g.x[a], g.y[b])
        Structured.facecoords(::$T{GOC.Planar}, f, p) = (Float64(p[1]), Float64(p[2]))
        # the sphere
        Structured.facevertex(g::$T, f, a, b) = GO.UnitSphereFromGeographic()((g.x[a], g.y[b]))
        Structured.facecoords(::$T, f, p) = GO.GeographicFromUnitSphere()(p)
        Structured.faceperiod(::$T{<:GOC.Spherical}, f) = (360.0, nothing)
        GridInterface.isglobal(::$T{<:GOC.Spherical}) = true
        function Structured.facecross(g::$T{<:GOC.Spherical}, f, i, j, side)
            ni = length(g.x) - 1
            return side == 2 ? (1, 1, j, 4) : side == 4 ? (1, ni, j, 2) : nothing
        end
        # every cell of a polar row meets at the pole; any other vertex has the default fan
        function Structured.facefan(g::$T{<:GOC.Spherical}, f, a, b)
            ni, nj = Structured.facesize(g, f)
            b == 1 && return Int[i for i in ni:-1:1]
            b == nj + 1 && return Int[(nj - 1) * ni + i for i in 1:ni]
            return Structured.structured_facefan(g, f, a, b)
        end
        # `maxneighbors` is the type's own: a pole fan has no bound
        GridInterface.maxneighbors(::$T, ::GridInterface.Edge) = 4
        GridInterface.maxneighbors(::$T{GOC.Planar}, ::GridInterface.Vertex) = 8
        GridInterface.maxneighbors(::$T{<:GOC.Spherical}, ::GridInterface.Vertex) = nothing
    end
end
planar_axes(T, nx=20, ny=10) = T(GOC.Planar(), collect(0.0:1.0:nx), collect(0.0:1.0:ny))
lonlat_axes(T, nlon=36, nlat=18) = T(GOC.Spherical(; radius=1.0), collect(range(-180.0, 180.0; length=nlon + 1)),
    collect(range(-90.0, 90.0; length=nlat + 1)))

# ---------------------------------------------------------------------------
# 2. Six faces: `TinyCubeSphere` (grids.jl) on a foreign type, hook for hook.
# ---------------------------------------------------------------------------
struct ForeignCubeSphere <: ElsewhereGrid
    n::Int
end
@structured_quadrilateral ForeignCubeSphere
GOC.best_manifold(::ForeignCubeSphere) = GOC.Spherical(; radius=1.0)
GridInterface.isglobal(::ForeignCubeSphere) = true
Structured.nfaces(::ForeignCubeSphere) = 6
Structured.facesize(g::ForeignCubeSphere, f) = (g.n, g.n)
Structured.facevertex(g::ForeignCubeSphere, f, a, b) = _cubept(f, -1 + 2(a - 1) / g.n, -1 + 2(b - 1) / g.n)
Structured.faceindex(g::ForeignCubeSphere, f, i, j) = (f - 1) * g.n^2 + (j - 1) * g.n + i
function Structured.facecell(g::ForeignCubeSphere, k)
    n = g.n
    f = (k - 1) ÷ n^2 + 1
    r = (k - 1) % n^2
    return (f, r % n + 1, r ÷ n + 1)
end
function Structured.facecross(g::ForeignCubeSphere, f, i, j, s)
    f2, s2, rev = _CUBE_SEAMS[f][s]
    p = _cube_sidepos(g.n, i, j, s)
    rev && (p = g.n + 1 - p)
    i2, j2 = _cube_sidecell(g.n, s2, p)
    return (f2, i2, j2, s2)
end

# ---------------------------------------------------------------------------
# 3. A lattice of stored polygons: the lattice level only.
# ---------------------------------------------------------------------------
struct PlainStored{P}
    polygons::P
end
@lattice PlainStored
struct ForeignStored{P} <: ElsewhereGrid
    polygons::P
end
@lattice ForeignStored

for T in (:PlainStored, :ForeignStored)
    @eval begin
        GOC.best_manifold(::$T) = GOC.Planar()
        Structured.facesize(g::$T, f) = size(g.polygons)
        GridInterface.cell_geometry(g::$T, k::Integer) = g.polygons[k]
    end
end
function stored_squares(T, nx=4, ny=3)
    sq(i, j) = GI.Polygon([[(i - 1.0, j - 1.0), (i + 0.0, j - 1.0), (i + 0.0, j + 0.0), (i - 1.0, j + 0.0), (i - 1.0, j - 1.0)]])
    return T([sq(i, j) for i in 1:nx, j in 1:ny])
end

# ---------------------------------------------------------------------------
# 4. A foreign structured grid with its own methods for four verbs. `except`
#    lists them, and the named function gives its `neighbors` the family's
#    answer to start from.
# ---------------------------------------------------------------------------
struct ForeignOverrides{G} <: ElsewhereGrid
    grid::G
end
@structured_quadrilateral ForeignOverrides except = (ncells, cellshape, neighbors, winding)
GOC.best_manifold(g::ForeignOverrides) = GOC.best_manifold(g.grid)
Structured.facesize(g::ForeignOverrides, f) = Structured.facesize(g.grid, f)
Structured.facevertex(g::ForeignOverrides, f, a, b) = Structured.facevertex(g.grid, f, a, b)
GridInterface.ncells(g::ForeignOverrides) = prod(Structured.facesize(g.grid, 1))
GridInterface.cellshape(::ForeignOverrides) = GridInterface.SimpleCells()
GridInterface.neighbors(g::ForeignOverrides, k::Integer; connectivity::GridInterface.Connectivity=GridInterface.Vertex()) =
    reverse(Structured.structured_neighbors(g, k, connectivity))
GridInterface.winding(::ForeignOverrides, ::GridInterface.Connectivity) = GridInterface.Clockwise()

# ---------------------------------------------------------------------------
# 5. The face hooks without the macro: not a grid.
# ---------------------------------------------------------------------------
struct Undeclared <: ElsewhereGrid end
Structured.facesize(::Undeclared, f) = (2, 2)
Structured.facevertex(::Undeclared, f, a, b) = (Float64(a), Float64(b))

# ---------------------------------------------------------------------------
# 6. One type, two parameterisations: only the planar one joins, through a
#    type expression.
# ---------------------------------------------------------------------------
struct SplitAxes{M} <: ElsewhereGrid
    manifold::M
    n::Int
end
@structured_quadrilateral SplitAxes{<:GOC.Planar}
GOC.best_manifold(g::SplitAxes) = g.manifold
Structured.facesize(g::SplitAxes, f) = (g.n, g.n)
Structured.facevertex(g::SplitAxes, f, a, b) = (Float64(a), Float64(b))

# ---------------------------------------------------------------------------
# 7. Types the macro is applied to inside the tests: one that already has its
#    own `cellshape` and `neighbors`, one that gets a method after the macro.
# ---------------------------------------------------------------------------
abstract type ElsewhereLattice <: ElsewhereGrid end
GOC.best_manifold(::ElsewhereLattice) = GOC.Planar()
Structured.facesize(::ElsewhereLattice, f) = (3, 2)
Structured.facevertex(::ElsewhereLattice, f, a, b) = (Float64(a), Float64(b))
struct OwnMethods <: ElsewhereLattice end
GridInterface.cellshape(::OwnMethods) = GridInterface.SimpleCells()
GridInterface.neighbors(g::OwnMethods, k::Int; connectivity::GridInterface.Connectivity=GridInterface.Vertex()) =
    reverse(Structured.structured_neighbors(g, k, connectivity))
abstract type ElsewhereWound <: ElsewhereLattice end
struct OwnOnSupertype <: ElsewhereWound end
GridInterface.winding(::ElsewhereWound, ::GridInterface.Connectivity) = GridInterface.Clockwise()
struct SharedA <: ElsewhereLattice end
struct SharedB <: ElsewhereLattice end
GridInterface.cellshape(::Union{SharedA,SharedB}) = GridInterface.SimpleCells()
struct DeclaredTwice <: ElsewhereLattice end
GridInterface.isgrid(::DeclaredTwice) = true
struct LateMethod <: ElsewhereLattice end
struct Listed <: ElsewhereLattice end

# What a macro call throws, or `nothing`.
macro_error(ex) = try
    Core.eval(@__MODULE__, ex)
    nothing
catch e
    e isa LoadError ? e.error : e
end
const ERR_OWN = macro_error(:(@structured_quadrilateral OwnMethods))
const OWN_JOINED_AFTER_ERROR = GridInterface.isgrid(OwnMethods())
const ERR_OWN_NARROW = macro_error(:(@structured_quadrilateral OwnMethods except = (cellshape,)))
@structured_quadrilateral OwnMethods except = (cellshape, neighbors)
# A method on a supertype is not the type's own: the macro's method wins, and `except` keeps the supertype's.
struct UnderSupertype <: ElsewhereWound end
@structured_quadrilateral UnderSupertype
@structured_quadrilateral OwnOnSupertype except = (winding,)
@structured_quadrilateral Listed except = (cellshape, GridInterface.neighbors)
const ERR_OWN_UNION = macro_error(:(@structured_quadrilateral SharedA))
@structured_quadrilateral SharedA except = (cellshape,)
const ERR_TRAIT = macro_error(:(@structured_quadrilateral DeclaredTwice))
const ERR_NAME = macro_error(:(@structured_quadrilateral Listed except = (bogus,)))
const ERR_LEVEL = macro_error(:(@lattice Listed except = (neighbors,)))
const ERR_OPTION = macro_error(:(@structured_quadrilateral Listed only = (cellshape,)))
const ERR_TWICE = macro_error(:(@structured_quadrilateral ForeignCubeSphere))
# An entry written as a call names one method of a verb. The macro defines the verb's other methods.
struct OneMethod <: ElsewhereLattice end
@structured_quadrilateral OneMethod except = (maxneighbors(g, ::Vertex), GridInterface.chunks(g),
    subtree(g, t::Structured.TileIndices; leaf_capacity), leaf_capacity(grid, ::GridInterface.ForSweeps), cellat(g, p))
GridInterface.maxneighbors(::OneMethod, ::GridInterface.Vertex) = nothing
struct OneOfTwo <: ElsewhereLattice end
GridInterface.maxneighbors(::OneOfTwo, ::GridInterface.Edge) = 3
const ERR_OWN_ONE = macro_error(:(@structured_quadrilateral OneOfTwo except = (maxneighbors(g, ::Vertex),)))
@structured_quadrilateral OneOfTwo except = (maxneighbors(g, ::Edge), maxneighbors)
const ERR_ENTRY_TYPE = macro_error(:(@structured_quadrilateral Listed except = (maxneighbors(g, ::Face),)))
const ERR_ENTRY_SEVERAL = macro_error(:(@structured_quadrilateral Listed except = (subtree(g, tile),)))
const ERR_ENTRY_COUNT = macro_error(:(@structured_quadrilateral Listed except = (chunks(g, a, b),)))
const ERR_ENTRY_NOGRID = macro_error(:(@structured_quadrilateral Listed except = (chunks(),)))
const ERR_ENTRY_NAME = macro_error(:(@structured_quadrilateral Listed except = (bogus(g),)))
const ERR_ENTRY_LEVEL = macro_error(:(@lattice Listed except = (maxneighbors(g, ::Edge),)))
# A method written after the macro, for a verb `except` does not list. Outside
# precompilation it replaces the macro's method.
@structured_quadrilateral LateMethod
GridInterface.cellshape(::LateMethod) = GridInterface.SimpleCells()
