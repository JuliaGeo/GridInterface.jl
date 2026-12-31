# ===========================================================================
# Cell identity: the grid owns a dense order; typed ids are a layer on top.
# ===========================================================================

"""
    abstract type AbstractCellID

Supertype of typed cell ids. Contract: isbits and a canonical total order
(`isless`, consistent `==`/`hash`).

Ids of existing packages that cannot subtype this (DGG's ids subtype
`DiscreteGlobalGrids.AbstractCellID`) must add the typed-id geometry forms
(`cell_boundary(grid, c)`, ...) themselves: the generic typed-id forms dispatch
on this supertype, not on `iscellid`.
"""
abstract type AbstractCellID end

"""
    iscellid(c) -> Bool

Whether `c` is a typed cell id (not a bare `Int` index): an
[`AbstractCellID`](@ref) by default. Adapters add methods for foreign id
supertypes (`iscellid(::ForeignId) = true`).
"""
iscellid(c) = c isa AbstractCellID

"""
    cell_id(grid, i::Integer)

The canonical id of the cell at index `i`. A grid with no id scheme names
cells by index, so the default returns `i` after a bounds check.
Out-of-range `i` throws `BoundsError`.
"""
function cell_id(grid, i::Integer)
    1 <= i <= ncells(grid) || _throw_bounds(grid, i)
    return Int(i)
end

"""
    cellidtypes(grid) -> Tuple of types

The id schemes `grid` names cells in, canonical first. Default: the type
`cell_id(grid, 1)` returns (`Int` for an id-less grid).
"""
cellidtypes(grid) = ncells(grid) > 0 ? (typeof(cell_id(grid, 1)),) : (Int,)

@noinline _throw_scheme(grid, T) = throw(ArgumentError(
    "id scheme $T is not declared by $(typeof(grid)); cellidtypes = $(cellidtypes(grid))"))

_declares(grid, ::Type{T}) where {T} = any(S -> S === T, cellidtypes(grid))

"""
    cell_id(grid, i::Integer, T::Type)

The id of the cell at index `i` in scheme `T`. An undeclared `T` is refused
with an `ArgumentError` before any work.
"""
function cell_id(grid, i::Integer, ::Type{T}) where {T}
    _declares(grid, T) || _throw_scheme(grid, T)
    c = cell_id(grid, i)
    c isa T && return c
    return convertid(T, grid, c)
end

"""
    convertid(T, grid, c)

Convert id `c` to scheme `T` (same cell). `convertid(typeof(c), grid, c) === c`.
Undeclared `T` throws `ArgumentError`; a grid that declares several schemes
implements the conversion.
"""
function convertid(::Type{T}, grid, c) where {T}
    c isa T && return c
    _declares(grid, T) || _throw_scheme(grid, T)
    throw(ArgumentError("$(typeof(grid)) declares scheme $T but implements no `convertid` to it"))
end

"""
    localindex(grid, c) -> Union{Int,Nothing}

Index of the cell with id `c` in this grid (any declared scheme; canonicalised first), or
`nothing` for a non-member. For an id-less grid this is a bounds check. The
generic method for typed ids is a linear scan; every grid with an id scheme
should override it (the conformance suite measures it).
"""
function localindex(grid, c::Integer)
    T = first(cellidtypes(grid))
    T <: Integer || return _scan_localindex(grid, c)
    return 1 <= c <= ncells(grid) ? Int(c) : nothing
end
function localindex(grid, c)
    T = first(cellidtypes(grid))
    if !(c isa T)
        _declares(grid, typeof(c)) || return nothing
        c = convertid(T, grid, c)
    end
    return _scan_localindex(grid, c)
end
function _scan_localindex(grid, c)
    for i in 1:ncells(grid)
        cell_id(grid, i) == c && return i
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Relations a collection can have: none, or a parent grid. Three index spaces
# follow from them:
#   local     1:ncells(grid)                    every grid
#   parent    parentindices(s)[i]             a subset, in the grid it was cut from
#   complete  globalindex(s, c)                 a subset, in the complete grid at the
#                                               root of its parent chain
# For a subset of a complete grid, parent and complete coincide. For a subset of
# a subset they differ: chunk assembly into the subset's own matrix uses the
# parent space, halo exchange with the full grid uses the complete space.
# ---------------------------------------------------------------------------

"""
    abstract type GridRelation

What "index in the parent" means for a grid: [`NoParent`](@ref) or
[`ParentGrid`](@ref), answered by [`gridrelation`](@ref). A provider may
define another relation for a grid whose cells have no single complete grid
(cells drawn from several grids, say): such a grid refuses
[`globalindex`](@ref) and [`parentindices`](@ref).
"""
abstract type GridRelation end
"A complete grid: local indices are the only indices."
struct NoParent <: GridRelation end
"A subset of a parent grid: answers `parent`, [`parentindices`](@ref) and [`globalindex`](@ref)."
struct ParentGrid <: GridRelation end

"""
    gridrelation(grid) -> GridRelation

Whether `grid` is a subset of another grid: `NoParent()` (the default),
`ParentGrid()`, or a provider's own relation.
"""
gridrelation(grid) = NoParent()

"""
    globalindex(grid, c) -> Union{Int,Nothing}

Index of the cell with id `c` in the **complete** grid: for a complete grid the
same as [`localindex`](@ref); for a subset (at any nesting depth) the index in
the complete grid at the root of its parent chain. For the index in the
immediate parent use [`parentindices`](@ref). A grid with any other
[`GridRelation`](@ref) refuses (its members have no single complete-grid
index).
"""
globalindex(grid, c) = _globalindex(gridrelation(grid), grid, c)
_globalindex(::NoParent, grid, c) = localindex(grid, c)
_globalindex(::ParentGrid, grid, c) =
    localindex(grid, c) === nothing ? nothing : globalindex(parent(grid), c)
_globalindex(r::GridRelation, grid, c) = throw(ArgumentError(
    "$(typeof(grid)) has no complete grid ($(nameof(typeof(r)))): `globalindex` has no meaning. " *
    "Use the typed id (`cell_id`)."))

# Generic, for provider subsets (a DGG PartialGrid): lazily, through the ids.
# A `Subset` answers its stored indices (subsets.jl).
"""
    parentindices(s) -> AbstractVector{Int}

The indices of a subset's members in its **immediate** parent, in its own
order (the parent space; `subtree` emits these). For a subset of a subset this
differs from [`globalindex`](@ref), which answers in the complete grid.
"""
parentindices(grid) = _pindices(gridrelation(grid), grid)
_pindices(::ParentGrid, grid) = FuncVec(i -> localindex(parent(grid), cell_id(grid, i))::Int, ncells(grid))
_pindices(r::GridRelation, grid) = throw(ArgumentError("$(typeof(grid)) has no parent grid ($(typeof(r)))"))


# ---------------------------------------------------------------------------
# Stencil selectors: what a consumer wants neighbours as. The third argument of
# `neighbors(grid, i, sel)` is `LocalIndex()`, `GlobalIndex()` or
# `CellID{T}()` (`T` one of `cellidtypes(grid)`). Each is a singleton instance,
# so a selector held in a tuple or passed through a function keeps its type.
# The selector forms never clip: slot `k` is the same neighbour under every
# selector.
# ---------------------------------------------------------------------------

"""
    LocalIndex()

Selector for neighbours as local indices, `Int`s in `1:ncells(grid)`:
`neighbors(grid, i, LocalIndex())`. On a subset,
`neighbors(s, i, LocalIndex())` keeps every parent neighbour slot and puts
`0` (the outside sentinel, [`OUTSIDE`](@ref)) where the neighbour is not a member.
"""
struct LocalIndex end
"""
    GlobalIndex()

Selector for neighbours as `Int` indices in the complete grid:
`neighbors(grid, i, GlobalIndex())`. On a subset,
`neighbors(s, i, GlobalIndex())` is the **unclipped** neighbourhood: every
neighbour, inside or outside the subset, as a complete-grid index.
"""
struct GlobalIndex end
"""
    CellID{T}()
    CellID(T)

Selector for neighbours as ids of type `T`, one of [`cellidtypes`](@ref):
`neighbors(grid, i, CellID{T}())`. `CellID(T)` is the same selector, built
from the type. A `T` the grid does not declare throws an `ArgumentError`
naming `cellidtypes(grid)`.
"""
struct CellID{T} end
CellID(::Type{T}) where {T} = CellID{T}()

"""
    OUTSIDE = 0

The sentinel `neighbors(s, i, LocalIndex())` puts in a slot whose neighbour
lies outside subset `s`.
"""
const OUTSIDE = 0

# A selector is an instance. A bare type in its place (`LocalIndex`, `H3Cell`)
# is refused by name, with the spelling that works.
_selector_spelling(::Type{LocalIndex}) = "LocalIndex()"
_selector_spelling(::Type{GlobalIndex}) = "GlobalIndex()"
_selector_spelling(::Type{CellID{T}}) where {T} = "CellID{$T}()"
_selector_spelling(::Type{CellID}) = "CellID{T}()"
_selector_spelling(T::Type) = "CellID{$T}()"
@noinline _throw_bare_selector(T::Type) = throw(ArgumentError(
    "a selector is an instance, not a type: got `$T`, write `$(_selector_spelling(T))`"))

# `_resolve(grid, i, sel)`: the cell at local index `i` of `grid`, expressed as
# `sel` asks: a local index (`LocalIndex()`), a complete-grid index
# (`GlobalIndex()`), or an id of type `T` (`CellID{T}()`, `T` one of
# `cellidtypes(grid)`). Internal plumbing for `neighbors(grid, i, sel)`; the
# public spellings are `globalindex(grid, cell_id(grid, i))` and
# `cell_id(grid, i, T)`.
_resolve(grid, i::Integer, ::LocalIndex) = Int(i)
_resolve(grid, i::Integer, ::GlobalIndex) = _toglobal(gridrelation(grid), grid, i)::Int
_toglobal(::NoParent, grid, i) = Int(i)
_toglobal(::ParentGrid, grid, i) = globalindex(grid, cell_id(grid, i))   # provider subsets (DGG PartialGrid)
_toglobal(r::GridRelation, grid, i) = _globalindex(r, grid, i)
_resolve(grid, i::Integer, ::CellID{T}) where {T} = cell_id(grid, i, T)

# --- Wrapper forwards (forwarding.jl) ---------------------------------------
forward_wrapped!(@__MODULE__, :indices,
    (:cellidtypes, ()), (:cell_id, (Integer,)), (:cell_id, (Integer, Type)),
    (:localindex, (Integer,)), (:localindex, (Any,)), (:globalindex, (Any,)),
    (:gridrelation, ()), (:parentindices, ()))
# the grid is not the first argument
convertid(::Type{T}, g::AbstractWrappedGrid, c) where {T} = convertid(T, parent(g), c)
