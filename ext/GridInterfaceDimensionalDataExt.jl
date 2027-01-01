"""
Grids from DimensionalData. Activates when DimensionalData is loaded, and adds
`gridify` for an `AbstractDimArray` and for a tuple of dimensions.

The lattice is a `Structured.RegularGrid`, whose axes ascend with X first, so its
cells are counter-clockwise. [`DimensionalGrid`](@ref) numbers those cells in the
array's storage order.
"""
module GridInterfaceDimensionalDataExt

import GridInterface
using GridInterface: Structured, Edge, Vertex
using GridInterface.Structured: RegularGrid, facecell, faceindex, facesize
import DimensionalData as DD
using DimensionalData.Lookups: AbstractSampled, Sampled, Cyclic, NoLookup, Unordered, Intervals,
    Regular, Irregular, Explicit, Start, End
import GeometryOpsCore as GOC
using GeometryOpsCore: Planar, Spherical

"""
    DimensionalGrid

A `RegularGrid` whose cell indices are the linear indices of an array over its X
and Y dimensions. `xfirst` says whether X is the array's first dimension. `xrev`
and `yrev` say whether the X and Y lookups descend.
"""
struct DimensionalGrid{G<:RegularGrid}
    lattice::G
    xfirst::Bool
    xrev::Bool
    yrev::Bool
end
Structured.@structured_quadrilateral DimensionalGrid except = (maxneighbors,)

Base.broadcastable(g::DimensionalGrid) = Ref(g)
function GridInterface._cellcount(g::DimensionalGrid)
    nx, ny = facesize(g, 1)
    return g.xfirst ? "$nx×$ny (X×Y) cells" : "$ny×$nx (Y×X) cells"
end
Base.show(io::IO, g::DimensionalGrid) = GridInterface._show_line(io, g)
# The edges of the cells, in the order of the array's dimensions and lookups.
function Base.show(io::IO, ::MIME"text/plain", g::DimensionalGrid)
    GridInterface._show_header(io, g)
    x, y = ("X", g.lattice.x, g.xrev), ("Y", g.lattice.y, g.yrev)
    for (name, edges, rev) in (g.xfirst ? (x, y) : (y, x))
        print(io, "\n  ", name, ": ")
        GridInterface._show_ends(io, rev ? view(edges, lastindex(edges):-1:1) : edges)
    end
end

# Lattice cell (i, j) counts from the west and the south; (ix, iy) are the array's subscripts along X and Y.
@inline function Structured.faceindex(g::DimensionalGrid, f, i, j)
    nx, ny = facesize(g, f)
    ix = g.xrev ? nx + 1 - i : i
    iy = g.yrev ? ny + 1 - j : j
    return g.xfirst ? ix + (iy - 1) * nx : iy + (ix - 1) * ny
end
@inline function Structured.facecell(g::DimensionalGrid, k)
    nx, ny = facesize(g, 1)
    slow, fast = fldmod1(k, g.xfirst ? nx : ny)
    ix, iy = g.xfirst ? (fast, slow) : (slow, fast)
    return (1, g.xrev ? nx + 1 - ix : ix, g.yrev ? ny + 1 - iy : iy)
end
Structured.facecolumnmajor(g::DimensionalGrid, f) = g.xfirst && !g.xrev && !g.yrev
# A fan is a set of cells, so its lattice indices are renumbered.
Structured.facefan(g::DimensionalGrid, f, a, b) =
    map(k -> faceindex(g, facecell(g.lattice, k)...), Structured.facefan(g.lattice, f, a, b))

# Everything that names no cell index is the lattice's answer.
GOC.best_manifold(g::DimensionalGrid) = GOC.best_manifold(g.lattice)
GridInterface.isglobal(g::DimensionalGrid) = GridInterface.isglobal(g.lattice)
GridInterface.has_expensive_cell_geometry(g::DimensionalGrid) = GridInterface.has_expensive_cell_geometry(g.lattice)
GridInterface.maxneighbors(g::DimensionalGrid, c::Edge) = GridInterface.maxneighbors(g.lattice, c)
GridInterface.maxneighbors(g::DimensionalGrid, c::Vertex) = GridInterface.maxneighbors(g.lattice, c)
Structured.facesize(g::DimensionalGrid, f) = facesize(g.lattice, f)
Base.@propagate_inbounds Structured.facevertex(g::DimensionalGrid, f, a, b) = Structured.facevertex(g.lattice, f, a, b)
@inline Structured.facecross(g::DimensionalGrid, f, i, j, s) = Structured.facecross(g.lattice, f, i, j, s)
Structured.has_faceaxes(::DimensionalGrid, f) = true
Structured.faceaxes(g::DimensionalGrid, f) = Structured.faceaxes(g.lattice, f)
Structured.facecoords(g::DimensionalGrid, f, p) = Structured.facecoords(g.lattice, f, p)
Structured.faceperiod(g::DimensionalGrid, f) = Structured.faceperiod(g.lattice, f)
Structured.blockextent(g::DimensionalGrid, f, ir::UnitRange{Int}, jr::UnitRange{Int}) =
    Structured.blockextent(g.lattice, f, ir, jr)

"""
    gridify(A::AbstractDimArray; manifold = Spherical())
    gridify(dims::Tuple; manifold = Spherical())

The grid of the cells of a two-dimensional array over an `X` and a `Y`
dimension, in either order. Cell index `i` is the cell of `A[i]`, whatever the
order of the dimensions and the direction of the lookups. No array value is read.

On `Spherical` the lookups are longitude and latitude in degrees. Pass
`manifold = Planar()` for plane coordinates.

Interval lookups give their own bounds. Evenly spaced points give cells one step
wide, centred on the points. On the sphere latitude edges stop at ±90. A lookup
that does not determine its cells throws an `ArgumentError`.
"""
GridInterface.gridify(A::DD.AbstractDimArray; manifold::Union{Planar,Spherical}=Spherical()) =
    _grid(manifold, DD.dims(A))
GridInterface.gridify(dims::Tuple{DD.Dimension,Vararg{DD.Dimension}}; manifold::Union{Planar,Spherical}=Spherical()) =
    _grid(manifold, dims)

_unsupported(msg) = throw(ArgumentError("`gridify`: " * msg))

function _grid(manifold, dims)
    names = join(DD.name.(dims), ", ")
    length(dims) == 2 || _unsupported("a grid needs exactly one X and one Y dimension, got ($names). " *
        "Take a two-dimensional slice, or pass only the X and Y dimensions.")
    xfirst = dims[1] isa DD.XDim && dims[2] isa DD.YDim
    xfirst || (dims[1] isa DD.YDim && dims[2] isa DD.XDim) ||
        _unsupported("a grid needs one X and one Y dimension, got ($names).")
    # a tuple of dimensions may hold bare vectors and unresolved lookup traits
    formatted = DD.format(dims)
    xdim, ydim = xfirst ? formatted : reverse(formatted)
    x, xrev, xtol = _edges(manifold, xdim)
    y, yrev, ytol = _edges(manifold, ydim)
    _fit!(manifold, x, xtol, y, ytol, DD.lookup(ydim))
    return DimensionalGrid(RegularGrid(manifold, x, y), xfirst, xrev, yrev)
end

# The ascending cell edges of a dimension, whether its lookup descends, and the
# rounding error allowed in them.
function _edges(manifold, dim)
    name, lookup = DD.name(dim), DD.lookup(dim)
    lookup isa NoLookup && _unsupported("the $name dimension has no lookup values, so its cells have no coordinates.")
    lookup isa AbstractSampled || _unsupported("the $name lookup is a `$(nameof(typeof(lookup)))`. " *
        "Only a `Sampled` lookup, aligned with its axis, has cell edges.")
    # A lookup type from another package may carry a CRS. Its values are plane coordinates as they
    # stand, but only the CRS says whether they are longitude and latitude.
    lookup isa Union{Sampled,Cyclic} || manifold isa Planar || _unsupported(
        "the $name lookup is a `$(nameof(typeof(lookup)))`, which may carry a CRS, and GridInterface reads no CRS. " *
        "Pass `manifold = Planar()` to use its values as plane coordinates, or " *
        "replace it by a `Sampled` lookup in degrees of longitude or latitude.")
    eltype(lookup) <: Real || _unsupported("the $name lookup holds `$(eltype(lookup))`, not real numbers.")
    isempty(lookup) && _unsupported("the $name dimension is empty.")
    DD.order(lookup) isa Unordered && _unsupported("the $name lookup is unordered.")
    values = collect(Float64, parent(lookup))
    all(isfinite, values) || _unsupported("the $name lookup has values that are not finite.")
    rounding = 4 * Float64(eps(float(eltype(lookup)))) * maximum(abs, values)
    span, sampling = DD.span(lookup), DD.sampling(lookup)
    span isa Explicit && return _explicit_edges(name, values, DD.val(span), rounding)
    return _even_edges(name, values, span, sampling, rounding)
end

function _explicit_edges(name, values, bounds, rounding)
    n = length(values)
    size(bounds) == (2, n) || _unsupported("the bounds of the $name lookup have size $(size(bounds)), not (2, $n).")
    lo = Float64[minimum(c) for c in eachcol(bounds)]
    hi = Float64[maximum(c) for c in eachcol(bounds)]
    tol = max(rounding, 1e-6 * minimum(hi .- lo))
    all(k -> lo[k] - tol <= values[k] <= hi[k] + tol, 1:n) ||
        _unsupported("the $name lookup has values outside their own interval bounds.")
    rev = first(lo) > last(lo)
    rev && (reverse!(lo); reverse!(hi))
    all(k -> abs(lo[k+1] - hi[k]) <= tol, 1:n-1) || _unsupported("the intervals of the $name lookup do not abut.")
    return _ascending(name, [lo; last(hi)]), rev, rounding
end

function _even_edges(name, values, span, sampling, rounding)
    n = length(values)
    declared = span isa Regular ? abs(Float64(DD.val(span))) : nothing
    n > 1 || declared !== nothing ||
        _unsupported("the $name lookup has one value and no step. Give it a `Regular` span or `Explicit` interval bounds.")
    step = n > 1 ? (last(values) - first(values)) / (n - 1) : declared
    tol = max(rounding, 1e-6 * abs(step))
    all(k -> abs(first(values) + (k - 1) * step - values[k]) <= tol, 1:n) || _unsupported(
        "the $name lookup is irregular, so its values do not determine the cell edges. " *
        "Give it `Intervals` sampling with an `Explicit` span that holds the bounds of each cell.")
    declared === nothing || abs(abs(step) - declared) <= tol ||
        _unsupported("the $name lookup declares a step of $declared, but its values are $(abs(step)) apart.")
    # a cell reaches `below` steps under its value and `1 - below` over it, whatever the direction of the lookup
    locus = sampling isa Intervals ? DD.locus(sampling) : nothing
    below = locus isa Start ? 0.0 : locus isa End ? 1.0 : 0.5
    lo, hi = minmax(first(values), last(values))
    lo -= below * abs(step)
    hi += (1 - below) * abs(step)
    if sampling isa Intervals && span isa Irregular && !any(isnothing, DD.val(span))
        all(abs.(extrema(DD.val(span)) .- (lo, hi)) .<= tol) || _unsupported(
            "the $name lookup declares the bounds $(DD.val(span)), but its evenly spaced intervals cover $((lo, hi)).")
    end
    return _ascending(name, collect(range(lo, hi; length=n + 1))), step < 0, rounding
end

_ascending(name, edges) = issorted(edges; lt=<=) ? edges :
    _unsupported("the $name lookup has cells of no width, so its edges do not ascend.")

# Fit the edges to the manifold: on the sphere a full circle closes exactly, and latitudes stop at the poles.
_fit!(::Planar, x, xtol, y, ytol, yvalues) = nothing
function _fit!(::Spherical, x, xtol, y, ytol, yvalues)
    span = last(x) - first(x)
    span <= 360 + 2xtol + 1e-9 * 360 || _unsupported("the X cells span $span degrees of longitude, which is more than 360. " *
        "Drop the repeated columns, or pass `manifold = Planar()` for plane coordinates.")
    span >= 360 - 2xtol - 1e-9 * 360 && (x[end] = x[1] + 360)
    # a cell whose value is a latitude may reach over a pole; a cell that starts at the pole may not
    tol = 2ytol + 1e-9 * 90
    islatitude = all(v -> abs(v) <= 90 + tol, yvalues) && y[2] > -90 + tol && y[end-1] < 90 - tol
    islatitude || _unsupported("the Y cells reach from $(first(y)) to $(last(y)), " *
        "which are not degrees of latitude. Pass `manifold = Planar()` for plane coordinates.")
    y[1] <= -90 + tol && (y[1] = -90.0)
    y[end] >= 90 - tol && (y[end] = 90.0)
    return nothing
end

end
