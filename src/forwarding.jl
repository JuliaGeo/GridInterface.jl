# ===========================================================================
# Transparent wrappers, the shared part: their supertype and the forwarding
# registry. A wrapper is a grid plus something the caller holds for it (a tree,
# a chunking, a vertex table, the cells' polygons). Cell indices are unchanged, so every verb
# forwards to the parent once and a wrapper overrides the one or two verbs it
# changes. Each API family declares at the end of its own file which of its
# verbs a wrapper forwards (`forward_wrapped!`), so no file names another
# family's verbs. The concrete wrappers live with their families:
# `GridAndTree` (Trees, tree.jl), `ChunkedGrid` (Subsets, subsets.jl),
# `GridAndVertices` (Vertices, dual.jl), `GridAndGeometry` (Geometry,
# stored_geometry.jl), `GridAndFaceMatrices` (Structured, face_matrices.jl).
# `Subset` and `DualGrid` remap indices: not wrappers.
#
# Caches are owned by the caller through these: GridInterface holds no global
# state, and a fallback that needs a tree or a vertex table builds it per call
# unless the grid it is given is the wrapper that stores one.
# ===========================================================================

"""
    abstract type AbstractWrappedGrid

Supertype of GridInterface's transparent wrappers ([`GridAndTree`](@ref),
[`ChunkedGrid`](@ref), [`GridAndVertices`](@ref), [`GridAndGeometry`](@ref),
[`GridAndFaceMatrices`](@ref GridInterface.Structured.GridAndFaceMatrices)): a grid with the same
cell indices as `parent(g)` plus something the caller holds for it. Every verb in
[`WRAPPED_VERBS`](@ref) forwards to `parent(g)`; a subtype defines
`Base.parent` and overrides what it changes. Each API family defines its own
forwards with [`forward_wrapped!`](@ref) at the end of the file that defines
its verbs. Providers may subtype it for their own pass-through types but never
have to.
"""
abstract type AbstractWrappedGrid end
isgrid(::AbstractWrappedGrid) = true
Base.broadcastable(g::AbstractWrappedGrid) = Ref(g)

function Base.show(io::IO, g::AbstractWrappedGrid)
    print(io, nameof(typeof(g)), "(")
    _show_inner(io, parent(g))
    print(io, ")")
end
function Base.show(io::IO, ::MIME"text/plain", g::AbstractWrappedGrid)
    _show_header(io, g)
    print(io, "\n  grid: ")
    _show_inner(io, parent(g))
    _show_held(io, g)
end
# A line for what the wrapper holds beside its grid.
_show_held(io::IO, g::AbstractWrappedGrid) = nothing

# Whether `f(grid, ::T)` is GridInterface's generic method: on `grid` itself, or
# on the grid under wrappers that only forward `f`. A wrapper that holds what
# the generic method reads asks this once, when it is built.
function _isfallback(f, grid, ::Type{T}) where {T}
    slot = Base.unwrap_unionall(which(f, Tuple{typeof(grid),T}).sig).parameters[2]
    slot === Any && return true
    return slot === AbstractWrappedGrid && _isfallback(f, parent(grid), T)
end
# Whether the tree of `grid` is GridInterface's R-tree over the whole grid. Defined in tree.jl.
function _has_fallback_tree end

# Ordered `(family, verb, argument types after the grid)` triples. Filled only
# by `forward_wrapped!` at top level while the package's files are included,
# never after: `WRAPPED_VERBS` is built from it once every family file is
# included, and `forward_wrapped!` refuses to run once that constant exists.
const _WRAPPED_REGISTRY = Tuple{Symbol,Symbol,Tuple}[]

_fwd_args(Ts) = [Symbol(:a, k) for k in eachindex(Ts)]
_fwd_sig(Ts) = [:($a::$T) for (a, T) in zip(_fwd_args(Ts), Ts)]

"""
    forward_wrapped!(mod::Module, family::Symbol, (verb, Ts)...)

For each `(verb, Ts)`, define in module `mod` the forward

    verb(g::AbstractWrappedGrid, a1::Ts[1], a2::Ts[2], ...; kw...) = verb(parent(g), a1, a2, ...; kw...)

and record it under `family` in the registry behind [`WRAPPED_VERBS`](@ref)
and [`wrapped_verbs`](@ref). One entry per method shape of the verb, so that
each forward is at least as specific as the generic method it shadows. `verb`
is looked up in `mod`, so the method is added to the function `mod` owns or
imports: the family module's own verb.

Internal: each API family calls it once, as
`forward_wrapped!(@__MODULE__, :family, ...)` at top level at the end of its
own file, after the verb and every type in `Ts` exist. It refuses to run after
`WRAPPED_VERBS` is built, so the registry never changes after the module
loads. The two verbs whose grid is not the first argument (`convertid`,
`cell_boundary!`) have hand-written forwards next to their family.
"""
function forward_wrapped!(mod::Module, family::Symbol, entries::Tuple{Symbol,Tuple}...)
    isdefined(@__MODULE__, :WRAPPED_VERBS) &&
        error("forward_wrapped!: the wrapped-verb registry is sealed once WRAPPED_VERBS is built")
    for (f, Ts) in entries
        any(e -> e[2] === f && e[3] == Ts, _WRAPPED_REGISTRY) &&
            error("forward_wrapped!: ($(repr(f)), $Ts) is already registered")
        args = _fwd_args(Ts)
        Core.eval(mod, :($f(g::$AbstractWrappedGrid, $(_fwd_sig(Ts)...); kw...) =
            $f($(Base.parent)(g), $(args...); kw...)))
        push!(_WRAPPED_REGISTRY, (family, f, Ts))
    end
    return nothing
end

"""
    wrapped_verbs(family::Symbol) -> Tuple

The entries of [`WRAPPED_VERBS`](@ref) that API family `family` registered, as
`(verb, argument types after the grid)`, in registration order. The families:
`:core` (`ncells`, `best_manifold`), `:indices`, `:geometry`, `:location`
(point location and queries), `:trees`, `:subsets`, `:neighbors` and
`:vertices` (the dual).
"""
function wrapped_verbs(family::Symbol)
    any(e -> e[1] === family, _WRAPPED_REGISTRY) ||
        throw(ArgumentError("no wrapped verbs registered under family $(repr(family))"))
    return Tuple((f, Ts) for (fam, f, Ts) in _WRAPPED_REGISTRY if fam === family)
end

# `:core` is the minimum every grid defines (`isgrid` is answered by the
# supertype above).
forward_wrapped!(@__MODULE__, :core, (:ncells, ()), (:best_manifold, ()))
