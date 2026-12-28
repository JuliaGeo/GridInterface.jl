# ===========================================================================
# The grid itself: what every API family builds on. A grid is anything that
# answers `isgrid`, counts its cells and names its manifold.
# ===========================================================================

"""
    abstract type AbstractGrid

Optional convenience supertype for grids. The contract is duck-typed, so a type
that already has a supertype elsewhere joins by defining the verbs and
`GridInterface.isgrid(::MyGrid) = true`.
"""
abstract type AbstractGrid end
Base.broadcastable(g::AbstractGrid) = Ref(g)

"""
    isgrid(x) -> Bool

Whether `x` claims the GridInterface contract. An instance trait (never
`Type{<:X}`): `true` for an [`AbstractGrid`](@ref) or a wrapper, `false` by
default; a foreign grid type adds `isgrid(::MyGrid) = true`.
"""
isgrid(x) = false
isgrid(::AbstractGrid) = true

"""
    ncells(grid) -> Int

Length of the grid's dense order. **Required.** O(1), constant for the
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
