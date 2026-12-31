# ===========================================================================
# `@lattice` and `@structured_quadrilateral`: how a type joins the family. Each
# macro defines the traits and one forwarding method per verb the family
# answers. The methods are ordinary methods on the type, defined in the module
# that calls the macro, so dispatch is on the verb itself.
# ===========================================================================

# The forwarding methods, as `name => (signature, definition)`. `name` is what
# `except` lists, and the call in `definition` is how `except` names that one
# method. `signature` is what the macro checks for a method the type already
# has. `T` is the type expression, escaped by the caller.
function _lattice_forwards(T)
    return [
        :ncells => (:(Tuple{$T}), :(GridInterface.ncells(g::$T) = lattice_ncells(g))),
        :leaf_capacity => (:(Tuple{$T,ForSweeps}), :(GridInterface.leaf_capacity(::$T, ::ForSweeps) = 16)),
        :leaf_capacity => (:(Tuple{$T,ForQueries}), :(GridInterface.leaf_capacity(::$T, ::ForQueries) = 4)),
        :treeify => (:(Tuple{$T,Integer}), :(GridInterface.treeify(g::$T, n::Integer) = lattice_treeify(g, n))),
        :chunks => (:(Tuple{$T}), :(GridInterface.chunks(g::$T) = lattice_chunks(g))),
        :chunks => (:(Tuple{$T,NTuple{2,Int}}),
            :(GridInterface.chunks(g::$T, tile::NTuple{2,Int}) = lattice_chunks(g, tile))),
        :subtree => (:(Tuple{$T,TileIndices}),
            :(GridInterface.subtree(g::$T, t::TileIndices; leaf_capacity=Balanced()) = lattice_subtree(g, t, leaf_capacity))),
        :subtree => (:(Tuple{$T,TileSubset}),
            :(GridInterface.subtree(g::$T, s::TileSubset; leaf_capacity=Balanced()) = lattice_subtree(g, s, leaf_capacity))),
    ]
end
# A read of four vertices: inlined, so that the ring is built where it is used.
_inlined(def::Expr) = (pushfirst!(def.args[2].args, Expr(:meta, :inline)); def)
function _structured_forwards(T)
    return [
        :cellshape => (:(Tuple{$T}), :(GridInterface.cellshape(::$T) = ConvexCells())),
        :cell_boundary => (:(Tuple{$T,Integer}),
            _inlined(:(GridInterface.cell_boundary(g::$T, k::Integer) = structured_cell_boundary(g, k)))),
        :cell_corners => (:(Tuple{$T,Integer}),
            _inlined(:(GridInterface.cell_corners(g::$T, k::Integer) = structured_cell_corners(g, k)))),
        :cell_extent => (:(Tuple{$T,Integer}),
            :(GridInterface.cell_extent(g::$T, k::Integer) = structured_cell_extent(g, k))),
        :has_analytic_neighbors => (:(Tuple{$T}), :(GridInterface.has_analytic_neighbors(::$T) = true)),
        :winding => (:(Tuple{$T,Connectivity}), :(GridInterface.winding(::$T, ::Connectivity) = CounterClockwise())),
        :maxneighbors => (:(Tuple{$T,Edge}), :(GridInterface.maxneighbors(::$T, ::Edge) = 4)),
        :maxneighbors => (:(Tuple{$T,Vertex}), :(GridInterface.maxneighbors(::$T, ::Vertex) = 8)),
        :neighbors => (:(Tuple{$T,Integer}),
            :(GridInterface.neighbors(g::$T, k::Integer; connectivity::Connectivity=Vertex()) =
                structured_neighbors(g, k, connectivity))),
        :has_analytic_vertices => (:(Tuple{$T}), :(GridInterface.has_analytic_vertices(::$T) = true)),
        :vertex_key => (:(Tuple{$T,Integer,Integer}),
            :(GridInterface.vertex_key(g::$T, k::Integer, c::Integer) = structured_vertex_key(g, k, c))),
        :vertex_cells => (:(Tuple{$T,VertexKey}),
            :(GridInterface.vertex_cells(g::$T, key::VertexKey) = structured_vertex_cells(g, key))),
        :has_analytic_location => (:(Tuple{$T}),
            :(GridInterface.has_analytic_location(g::$T) = structured_has_analytic_location(g))),
        :cellat => (:(Tuple{$T,Any}), :(GridInterface.cellat(g::$T, p) = structured_cellat(g, p))),
    ]
end

"""
    LATTICE_VERBS

The names of the verbs [`@lattice`](@ref) defines a method for. These are the
names its `except` accepts.
"""
const LATTICE_VERBS = Tuple(unique(first.(_lattice_forwards(:T))))

"""
    STRUCTURED_VERBS

The names of the verbs [`@structured_quadrilateral`](@ref) defines a method
for: [`LATTICE_VERBS`](@ref) and the verbs of the shared-vertex level. These
are the names its `except` accepts.
"""
const STRUCTURED_VERBS = (LATTICE_VERBS..., unique(first.(_structured_forwards(:T)))...)

# The type a method takes in the grid's place.
function _gridslot(m::Method)
    params = Base.unwrap_unionall(m.sig).parameters
    (length(params) < 2 || Base.isvarargtype(params[2])) && return Any
    return Base.rewrap_unionall(params[2], m.sig)
end

# A method written for `T`, for part of `T`, or for a union that names `T` is
# the provider's own. The macro's method would replace it or sit beside it.
# Refuse, and name the fix. A method on an abstract supertype of `T` stays: the
# macro's method is more specific. One call checks every trait and verb.
_isown(slot, T) = slot <: T || Base.unwrap_unionall(slot) isa Union
function _refuse_own(@nospecialize(T), macroname::String, Tstr::String, @nospecialize(traits::Tuple), @nospecialize(forwards::Tuple))
    for trait in traits, m in methods(trait, Tuple{T})
        _gridslot(m) == T || continue
        throw(ArgumentError("`$macroname $Tstr`: `$Tstr` already declares `$(nameof(trait))`, at $(m.file):$(m.line). " *
            "The macro declares it, so one of the two lines goes."))
    end
    for (entry, f, signature) in forwards, m in methods(f, signature)
        _isown(_gridslot(m), T) || continue
        throw(ArgumentError("`$macroname $Tstr`: `$Tstr` already has its own method for `$(nameof(f))`, at $(m.file):$(m.line). " *
            "List it to keep that method: `$macroname $Tstr except = ($entry,)`."))
    end
    return nothing
end

# A method as `except` reads it: the verb and the type of each argument, `Any`
# where none is written. `GridInterface.maxneighbors(g, ::GridInterface.Edge)`
# reads as `maxneighbors => [Any, Edge]`. Keyword arguments are not read.
_bare(x) = (Meta.isexpr(x, :.) && x.args[end] isa QuoteNode) ? x.args[end].value : x
function _entry(call::Expr)
    args = filter(a -> !Meta.isexpr(a, :parameters), call.args[2:end])
    return _bare(call.args[1]) => Any[Meta.isexpr(a, :(::)) ? _bare(a.args[end]) : :Any for a in args]
end
_spelling((verb, types)) = "$verb(g" * join(", ::" .* string.(types[2:end])) * ")"
# The grid is the first argument and is not compared. An argument without a type matches any.
_matches(given, types) = length(given) == length(types) &&
    all(k -> given[k] === :Any || given[k] == types[k], 2:length(types))

# The forwards `except` drops, as indices into `forwards`. A name drops every
# method of the verb. A call such as `maxneighbors(g, ::Vertex)` or
# `chunks(g, tile)` drops the one method it matches.
function _except(macroname::String, options, forwards)
    isempty(options) && return Int[]
    (length(options) == 1 && Meta.isexpr(options[1], :(=)) && options[1].args[1] === :except) ||
        throw(ArgumentError("`$macroname T except = (verb, ...)` is the only option; got `$(join(options, ' '))`"))
    list = options[1].args[2]
    entries = [_entry(def.args[1]) for (_, (_, def)) in forwards]
    dropped = Int[]
    for item in (Meta.isexpr(list, (:tuple, :vect)) ? list.args : Any[list])
        given = Meta.isexpr(item, :call) ? _entry(item) : (_bare(item) => nothing)
        rows = findall(e -> first(e) === first(given), entries)
        isempty(rows) && throw(ArgumentError("`$macroname`: `$item` in `except` is not a verb the macro defines. " *
            "The names are: $(join(unique(first.(entries)), ", "))."))
        if last(given) !== nothing
            candidates = rows
            rows = filter(k -> _matches(last(given), last(entries[k])), candidates)
            length(rows) == 1 || throw(ArgumentError("`$macroname`: `$item` in `except` matches no one method the macro defines. " *
                "Write `$(first(given))` for every method of the verb, or one of: " *
                join(("`$(_spelling(entries[k]))`" for k in candidates), ", ") * "."))
        end
        append!(dropped, rows)
    end
    return dropped
end

# The definition, reported at the line of the macro call.
function _at(def::Expr, source)
    body = def.args[2]
    if Meta.isexpr(body, :block)
        body.args = Any[a isa LineNumberNode ? source : a for a in body.args]
    end
    return def
end

function _join(level::Symbol, T, options, source)
    macroname = "@$level"
    structured = level === :structured_quadrilateral
    Tesc = esc(T)
    Tstr = string(T)
    table = structured ? vcat(_lattice_forwards(Tesc), _structured_forwards(Tesc)) : _lattice_forwards(Tesc)
    dropped = _except(macroname, options, table)
    forwards = table[setdiff(eachindex(table), dropped)]
    # What to list for a method the type already has: the verb, or the one method of a verb with several.
    several(verb) = count(fw -> first(fw) === verb, table) > 1
    listed(verb, def) = several(verb) ? _spelling(_entry(def.args[1])) : string(verb)
    traits = structured ? (:(GridInterface.isgrid), :islattice, :is_structured_quadrilateral_grid) : (:(GridInterface.isgrid), :islattice)
    checks = [:(($(listed(verb, def)), $(def.args[1].args[1]), $signature)) for (verb, (signature, def)) in forwards]
    out = Expr(:block, source)
    push!(out.args, :(_refuse_own($Tesc, $macroname, $Tstr, ($(traits...),), ($(checks...),))))
    for trait in traits
        owner = trait isa Symbol ? :(GridInterface.Structured.$trait) : trait
        push!(out.args, _at(:($owner(::$Tesc) = true), source))
    end
    for (_, (_, def)) in forwards
        push!(out.args, _at(def, source))
    end
    # A verb with a method dropped is the provider's, even where the macro defines its other methods.
    own = Set(first(table[k]) for k in dropped)
    verbs = Tuple(unique(verb for (verb, _) in forwards if !(verb in own)))
    push!(out.args, _at(:(GridInterface.Structured._family_verbs(::$Tesc) = $verbs), source))
    push!(out.args, nothing)
    return out
end

"""
    @lattice T
    @lattice T except = (verb, verb(g, ::Type), ...)

Make `T` a lattice grid: a grid that stores its cells in rectangular faces and
answers [`facesize`](@ref). `T` is a type name or a type expression such as
`Foo{<:Bar}`. Write it after the struct, in the module that owns the type.

The macro defines `isgrid` and [`islattice`](@ref) as `true` for `T`, and one
method on `T` for each verb in [`LATTICE_VERBS`](@ref):

| name in `except` | methods defined | what they call |
|---|---|---|
| `ncells` | `ncells(g)` | [`lattice_ncells`](@ref)`(g)` |
| `leaf_capacity` | `leaf_capacity(g, ::ForSweeps)`, `leaf_capacity(g, ::ForQueries)` | `16` and `4` |
| `treeify` | `treeify(g, n::Integer)` | [`lattice_treeify`](@ref)`(g, n)` |
| `chunks` | `chunks(g)`, `chunks(g, tile::NTuple{2,Int})` | [`lattice_chunks`](@ref) |
| `subtree` | `subtree(g, tile; leaf_capacity)` for a [`TileIndices`](@ref) or a `Subset` at one | [`lattice_subtree`](@ref)`(g, tile, leaf_capacity)` |

`treeify(g)` and `treeify(g; leaf_capacity)` reach the `treeify` method through
GridInterface's generic ones, so the one name covers them.

A verb listed in `except` gets no method, and `T` writes its own. A name covers
every method in its row. A call such as `chunks(g)` names one method of the row,
and the macro defines the others. Inside its own method `T` may call the
function in the last column for the family's answer.

List every method `T` has of its own. [`@structured_quadrilateral`](@ref) says
how a call is matched and what happens to a method that is not listed.
"""
macro lattice(T, options...)
    return _join(:lattice, T, options, __source__)
end

"""
    @structured_quadrilateral T
    @structured_quadrilateral T except = (verb, verb(g, ::Type), ...)

Make `T` a structured quadrilateral grid: a lattice grid whose cells are
quadrilaterals on a shared vertex lattice. Each face of `ni × nj` cells has
`(ni+1) × (nj+1)` vertices, read through [`facevertex`](@ref). A cell takes its
four corners from the lattice, and each side is drawn between two lattice
vertices. A side whose two corners coincide is dropped, so a pole cell is a
triangle. `T` is a type name or a type expression such as `Foo{<:Bar}`. Write
the macro after the struct, in the module that owns the type.

The macro defines `isgrid`, [`islattice`](@ref) and
[`is_structured_quadrilateral_grid`](@ref) as `true` for `T`, and one method on `T`
for each verb in [`STRUCTURED_VERBS`](@ref): everything [`@lattice`](@ref)
defines, and

| name in `except` | methods defined | what they call |
|---|---|---|
| `cellshape` | `cellshape(g)` | `ConvexCells()` |
| `cell_boundary` | `cell_boundary(g, k::Integer)` | [`structured_cell_boundary`](@ref)`(g, k)` |
| `cell_corners` | `cell_corners(g, k::Integer)` | [`structured_cell_corners`](@ref)`(g, k)` |
| `cell_extent` | `cell_extent(g, k::Integer)` | [`structured_cell_extent`](@ref)`(g, k)` |
| `has_analytic_neighbors` | `has_analytic_neighbors(g)` | `true` |
| `winding` | `winding(g, ::Connectivity)` | `CounterClockwise()` |
| `maxneighbors` | `maxneighbors(g, ::Edge)`, `maxneighbors(g, ::Vertex)` | `4` and `8` |
| `neighbors` | `neighbors(g, k::Integer; connectivity)` | [`structured_neighbors`](@ref)`(g, k, connectivity)` |
| `has_analytic_vertices` | `has_analytic_vertices(g)` | `true` |
| `vertex_key` | `vertex_key(g, k::Integer, c::Integer)` | [`structured_vertex_key`](@ref)`(g, k, c)` |
| `vertex_cells` | `vertex_cells(g, key::VertexKey)` | [`structured_vertex_cells`](@ref)`(g, key)` |
| `has_analytic_location` | `has_analytic_location(g)` | [`structured_has_analytic_location`](@ref)`(g)` |
| `cellat` | `cellat(g, p)` | [`structured_cellat`](@ref)`(g, p)` |

The other forms of a verb reach these through GridInterface's generic methods:
`neighbors` with a disc radius or a selector, `winding(g)`, `maxneighbors(g)`
and `maxneighbors(g, k)`. So the one name covers them.

A verb listed in `except` gets no method, and `T` writes its own. A name covers
every method in its row: a grid whose pole fans are unbounded lists
`maxneighbors` and writes both methods. Inside its own method `T` may call the
function in the last column for the family's answer:

    @structured_quadrilateral MyGrid except = (neighbors,)
    GridInterface.neighbors(g::MyGrid, k::Integer; connectivity = Vertex()) =
        reverse(Structured.structured_neighbors(g, k, connectivity))

An entry written as a call names one method, and the macro defines the verb's
other methods:

    @structured_quadrilateral MyGrid except = (maxneighbors(g, ::Vertex), chunks(g))

Write the call as the second column does: the grid, then the type of each
argument. A type may be left out where the number of arguments tells the
methods apart, so `chunks(g, tile)` names `chunks(g, tile::NTuple{2,Int})`.
Keyword arguments are not read. An entry that matches no one method throws an
`ArgumentError` that lists the calls the verb takes.

List every method `T` has of its own. The macro checks the methods that exist
when it runs. It throws an `ArgumentError` for a method that is not listed and
that `T` already has. A method on a union that names `T` counts. It throws too
when `T` already declares one of the traits. A method on an abstract supertype
of `T` stays, and the macro's method on `T` is the more specific one. List the
verb to keep the supertype's method for `T`.

The macro cannot see a method written after it. Such a method with the macro's
signature replaces the macro's method. In a package Julia reports that when it
precompiles, whether the method is in the same package or in another one:

    WARNING: Method definition cellshape(MyGrid) in module MyPackage at ... overwritten at ...
    ERROR: Method overwriting is not permitted during Module precompilation. Use `__precompile__(false)` to opt-out of precompilation.

The package then loads without a precompile cache, each time it loads. In a
script, a test file or the REPL the later method replaces the macro's with no
message. A later method with another signature, such as `k::Int` for
`k::Integer`, replaces nothing: both methods exist, and Julia says nothing.
"""
macro structured_quadrilateral(T, options...)
    return _join(:structured_quadrilateral, T, options, __source__)
end
