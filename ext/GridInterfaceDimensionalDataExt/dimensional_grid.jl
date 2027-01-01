"""
    DimensionalGrid

A `RegularGrid` whose cell indices are the linear indices of an array over its X
and Y dimensions. The axes of `lattice` run in the directions of the lookups, and
`xfirst` says whether X is the array's first dimension.
"""
struct DimensionalGrid{G<:RegularGrid}
    lattice::G
    xfirst::Bool
end
Structured.@structured_quadrilateral DimensionalGrid except = (maxneighbors,)

Base.broadcastable(g::DimensionalGrid) = Ref(g)
function GridInterface.Utils.cellcount(g::DimensionalGrid)
    nx, ny = facesize(g, 1)
    return g.xfirst ? "$nx×$ny (X×Y) cells" : "$ny×$nx (Y×X) cells"
end
Base.show(io::IO, g::DimensionalGrid) = GridInterface.Utils.show_line(io, g)
# The edges of the cells, in the order of the array's dimensions and lookups.
function Base.show(io::IO, ::MIME"text/plain", g::DimensionalGrid)
    GridInterface.Utils.show_header(io, g)
    x, y = ("X", g.lattice.x), ("Y", g.lattice.y)
    for (name, edges) in (g.xfirst ? (x, y) : (y, x))
        print(io, "\n  ", name, ": ")
        GridInterface.Utils.show_ends(io, edges)
    end
end

# The lattice numbers its cells along X first: the index in an array with Y first is that of the transpose.
@inline function _transposed(k, n, m)    # from n rows and m columns to m rows and n columns
    column, row = fldmod1(k, n)
    return column + (row - 1) * m
end
@inline function Structured.faceindex(g::DimensionalGrid, f, i, j)
    k = faceindex(g.lattice, f, i, j)
    return g.xfirst ? k : _transposed(k, facesize(g, f)...)
end
@inline function Structured.facecell(g::DimensionalGrid, k)
    nx, ny = facesize(g, 1)
    return facecell(g.lattice, g.xfirst ? k : _transposed(k, ny, nx))
end
Structured.facecolumnmajor(g::DimensionalGrid, f) = g.xfirst && Structured.facecolumnmajor(g.lattice, f)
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
Structured.has_faceaxes(g::DimensionalGrid, f) = Structured.has_faceaxes(g.lattice, f)
Structured.faceaxes(g::DimensionalGrid, f) = Structured.faceaxes(g.lattice, f)
Structured.facecoords(g::DimensionalGrid, f, p) = Structured.facecoords(g.lattice, f, p)
Structured.faceperiod(g::DimensionalGrid, f) = Structured.faceperiod(g.lattice, f)
Structured.blockextent(g::DimensionalGrid, f, ir::UnitRange{Int}, jr::UnitRange{Int}) =
    Structured.blockextent(g.lattice, f, ir, jr)
Structured._istransformed(g::DimensionalGrid) = Structured._istransformed(g.lattice)
@inline Structured._isdeepinside(g::DimensionalGrid, f, i, j, xy, p) = Structured._isdeepinside(g.lattice, f, i, j, xy, p)
