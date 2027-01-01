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
function GridInterface.Utils.cellcount(g::DimensionalGrid)
    nx, ny = facesize(g, 1)
    return g.xfirst ? "$nx×$ny (X×Y) cells" : "$ny×$nx (Y×X) cells"
end
Base.show(io::IO, g::DimensionalGrid) = GridInterface.Utils.show_line(io, g)
# The edges of the cells, in the order of the array's dimensions and lookups.
function Base.show(io::IO, ::MIME"text/plain", g::DimensionalGrid)
    GridInterface.Utils.show_header(io, g)
    x, y = ("X", g.lattice.x, g.xrev), ("Y", g.lattice.y, g.yrev)
    for (name, edges, rev) in (g.xfirst ? (x, y) : (y, x))
        print(io, "\n  ", name, ": ")
        GridInterface.Utils.show_ends(io, rev ? view(edges, lastindex(edges):-1:1) : edges)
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
Structured.has_faceaxes(g::DimensionalGrid, f) = Structured.has_faceaxes(g.lattice, f)
Structured.faceaxes(g::DimensionalGrid, f) = Structured.faceaxes(g.lattice, f)
Structured.facecoords(g::DimensionalGrid, f, p) = Structured.facecoords(g.lattice, f, p)
Structured.faceperiod(g::DimensionalGrid, f) = Structured.faceperiod(g.lattice, f)
Structured.blockextent(g::DimensionalGrid, f, ir::UnitRange{Int}, jr::UnitRange{Int}) =
    Structured.blockextent(g.lattice, f, ir, jr)
Structured._istransformed(g::DimensionalGrid) = Structured._istransformed(g.lattice)
@inline Structured._isdeepinside(g::DimensionalGrid, f, i, j, xy, p) = Structured._isdeepinside(g.lattice, f, i, j, xy, p)
