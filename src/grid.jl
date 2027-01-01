# ===========================================================================
# The grid itself: what every API family builds on. A grid is anything that
# answers `isgrid`, counts its cells and names its manifold.
# ===========================================================================

"""
    isgrid(x) -> Bool

Whether `x` is a GridInterface grid. An instance trait, never
`Type{<:X}`, and `false` by default. A grid type declares itself:

    GridInterface.isgrid(::MyGrid) = true

That declaration is the only membership there is. GridInterface has no grid
supertype, so a type keeps whatever supertype it has elsewhere. The macros
[`Structured.@lattice`](@ref GridInterface.Structured.@lattice) and
[`Structured.@structured_quadrilateral`](@ref GridInterface.Structured.@structured_quadrilateral)
write it for a lattice grid.

A grid is an ordinary value, so broadcasting iterates it. A grid type that wants
`cell_area.(grid, 1:n)` also defines `Base.broadcastable(g::MyGrid) = Ref(g)`;
otherwise write `Ref(grid)`.
"""
isgrid(x) = false

"""
    gridify(x) -> grid

The GridInterface grid for `x`. A grid is returned as it is. Anything else
throws an `ArgumentError`.

This is the hook a package extends for its own objects, as
[`treeify`](@ref Trees.treeify) is for trees. A field returns the grid it lives
on. A native grid type that needs a provider struct returns that struct:

    GridInterface.gridify(field::MyField) = field.grid
    GridInterface.gridify(native::TheirGrid) = MyProvider(native)

The result answers [`isgrid`](@ref) with `true`. A consumer calls `gridify`
once on each input and works on the result.
"""
gridify(x) = isgrid(x) ? x : _throw_not_grid(x)
@noinline _throw_not_grid(x) = throw(ArgumentError(
    "`gridify` has no method for $(typeof(x)), which is not a GridInterface grid. " *
    "Define `GridInterface.gridify(::$(nameof(typeof(x))))` to return its grid, or " *
    "`GridInterface.isgrid(::$(nameof(typeof(x)))) = true` if the type implements the interface itself."))

"""
    ncells(grid) -> Int

The number of cells in `grid`. **Required.** O(1), constant for the
lifetime of the grid object.
"""
function ncells end

"""
    best_manifold(grid)

**Required.** The manifold the grid lives on (`Planar()`, `Spherical()`,
`Spherical(radius = r)`, ...). Every grid instance stores its manifold in a
field and returns that field here; it is never assumed from the grid's type.
Lengths and `cellsize` are in the unit of the manifold's radius, and areas in
the square of that unit. This is `GeometryOpsCore.best_manifold`, the binding
ConservativeRegridding calls.

On a spherical (or ellipsoidal) manifold every point is a `UnitSphericalPoint`
and every extent a `SphericalCap`; the core refuses other types. The radius is
the grid's **area unit**: [`cell_area`](@ref Geometry.cell_area) is in units of
`radius²`, and the cells of a global grid sum to `4π radius²`. Consumers taking
two grids never reconcile radii implicitly: two grids with different radii need
an explicit manifold (ConservativeRegridding's three-argument `Regridder`), and
bit-parity is defined per manifold.
"""
best_manifold

@noinline _throw_bounds(grid, i) = throw(BoundsError(grid, i))

# --- printing -----------------------------------------------------------------
# A grid prints as one line inside other displays, `RegularGrid(36×18 cells on Planar())`, and as a
# header with a few indented lines on its own. Every read is O(1): no cell geometry and no tree.

_show_manifold(io::IO, m::Manifold) = show(io, m)
_show_manifold(io::IO, ::Planar) = print(io, "Planar()")
_show_manifold(io::IO, m::Spherical) =
    print(io, "Spherical(radius = ", m.radius, m.oriented ? ", oriented = true)" : ")")

# The number of cells as a grid prints it. A one-face structured grid prints its shape.
_cellcount(grid) = string(ncells(grid), ncells(grid) == 1 ? " cell" : " cells")

function _show_line(io::IO, grid)
    print(io, nameof(typeof(grid)), "(", _cellcount(grid), " on ")
    _show_manifold(io, best_manifold(grid))
    print(io, ")")
end
function _show_header(io::IO, grid, count=_cellcount(grid))
    print(io, nameof(typeof(grid)), " on ")
    _show_manifold(io, best_manifold(grid))
    print(io, ": ", count)
end
# The grid that another one holds. A type with no `show` of its own would print all its fields.
_show_inner(io::IO, grid) =
    which(show, Tuple{IO,typeof(grid)}) === which(show, Tuple{IO,Any}) ? _show_line(io, grid) : show(io, grid)

# An ascending or descending vector by its ends. A range prints as it is.
_show_ends(io::IO, v::AbstractRange) = show(io, v)
_show_ends(io::IO, v::AbstractVector) =
    isempty(v) ? print(io, "none") : print(io, first(v), " … ", last(v), " (", length(v), " values)")
