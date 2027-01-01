# ===========================================================================
# Printing. A grid prints as one line inside other displays,
# `RegularGrid(36×18 cells on Planar())`, and as a header with a few indented
# lines on its own. Every read is O(1): no cell geometry and no tree.
# ===========================================================================

# --- the parts of a display -----------------------------------------------------

show_manifold(io::IO, m::Manifold) = show(io, m)
show_manifold(io::IO, ::Planar) = print(io, "Planar()")
show_manifold(io::IO, m::Spherical) =
    print(io, "Spherical(radius = ", m.radius, m.oriented ? ", oriented = true)" : ")")

# The structured grids with one face.
const OneFaceGrid = Union{CellBasedGrid,RegularGrid,ExplicitPolygonGrid}

# The number of cells as a grid prints it. A one-face structured grid prints its shape.
cellcount(grid) = string(ncells(grid), ncells(grid) == 1 ? " cell" : " cells")
cellcount(g::OneFaceGrid) = string(join(facesize(g, 1), "×"), " cells")
cellcount(w::GridAndFaceMatrices) = cellcount(w.grid)

function show_line(io::IO, grid)
    print(io, nameof(typeof(grid)), "(", cellcount(grid), " on ")
    show_manifold(io, best_manifold(grid))
    print(io, ")")
end
function show_header(io::IO, grid, count=cellcount(grid))
    print(io, nameof(typeof(grid)), " on ")
    show_manifold(io, best_manifold(grid))
    print(io, ": ", count)
end
# The grid that another one holds. A type with no `show` of its own would print all its fields.
show_inner(io::IO, grid) =
    which(show, Tuple{IO,typeof(grid)}) === which(show, Tuple{IO,Any}) ? show_line(io, grid) : show(io, grid)

# An ascending or descending vector by its ends. A range prints as it is.
show_ends(io::IO, v::AbstractRange) = show(io, v)
show_ends(io::IO, v::AbstractVector) =
    isempty(v) ? print(io, "none") : print(io, first(v), " … ", last(v), " (", length(v), " values)")

# --- grids built from points, axes or polygons ----------------------------------

Base.show(io::IO, g::OneFaceGrid) = show_line(io, g)
function Base.show(io::IO, ::MIME"text/plain", g::CellBasedGrid)
    show_header(io, g)
    print(io, "\n  points: ", join(size(g.points), "×"))
    print(io, "\n  periodic: ", g.periodic, ", collapsed: ", g.collapsed)
end
function Base.show(io::IO, ::MIME"text/plain", g::RegularGrid)
    show_header(io, g)
    print(io, "\n  x: ")
    show_ends(io, g.x)
    print(io, "\n  y: ")
    show_ends(io, g.y)
    g.transform === identity || print(io, "\n  transform: ", summary(g.transform))
end
Base.show(io::IO, ::MIME"text/plain", g::ExplicitPolygonGrid) =
    (show_header(io, g); print(io, "\n  cellshape: GeneralCells()"))

Base.show(io::IO, g::PolygonVectorGrid) = show_line(io, g)
function Base.show(io::IO, ::MIME"text/plain", g::PolygonVectorGrid)
    show_header(io, g)
    print(io, "\n  cellshape: ", nameof(typeof(cellshape(g))), "()")
    print(io, "\n  tessellation: ", nameof(typeof(tessellation(g))), "()")
end

# --- grids made from another grid ----------------------------------------------

function Base.show(io::IO, g::AbstractWrappedGrid)
    print(io, nameof(typeof(g)), "(")
    show_inner(io, parent(g))
    print(io, ")")
end
function Base.show(io::IO, ::MIME"text/plain", g::AbstractWrappedGrid)
    show_header(io, g)
    print(io, "\n  grid: ")
    show_inner(io, parent(g))
    show_held(io, g)
end
# A line for what the wrapper holds beside its grid.
show_held(io::IO, g::AbstractWrappedGrid) = nothing
show_held(io::IO, g::GridAndTree) = print(io, "\n  tree: ", nameof(typeof(g.tree)))
show_held(io::IO, g::GridAndVertices) = print(io, "\n  vertices: ", nvertices(g))
show_held(io::IO, g::ChunkedGrid) = print(io, "\n  chunks: ", g.chunks === nothing ? "none" : length(g.chunks))
show_held(io::IO, w::GridAndFaceMatrices) = print(io, "\n  vertices: ",
    length(w.matrices) == 1 ? join(size(w.matrices[1]), "×") : "$(length(w.matrices)) matrices, one per face")

function Base.show(io::IO, s::Subset)
    print(io, "Subset(", cellcount(s), " of ")
    show_inner(io, s.parent)
    print(io, ")")
end
function Base.show(io::IO, ::MIME"text/plain", s::Subset)
    show_header(io, s, string(ncells(s), " of ", ncells(s.parent), " cells"))
    print(io, "\n  cells: ")
    show_ends(io, s.cells)
    print(io, "\n  parent: ")
    show_inner(io, s.parent)
end

function Base.show(io::IO, d::DualGrid)
    print(io, "DualGrid(")
    show_inner(io, d.primal)
    print(io, ")")
end
function Base.show(io::IO, ::MIME"text/plain", d::DualGrid)
    show_header(io, d)
    print(io, "\n  primal: ")
    show_inner(io, d.primal)
end

# --- trees and seams -------------------------------------------------------------

function Base.show(io::IO, q::TopDownQuadtreeCursor)
    print(io, "TopDownQuadtreeCursor(face ", q.face, ", (", q.irange, "), (", q.jrange, "))")
end
Base.show(io::IO, ::MIME"text/plain", q::TopDownQuadtreeCursor) = show(io, q)
Base.show(io::IO, t::FaceRootTree) = print(io, "FaceRootTree(", nfaces(t.grid), " faces)")
Base.show(io::IO, m::MaskedCursor) = print(io, "MaskedCursor(", m.node, ", ", length(m.cells), " members)")
Base.show(io::IO, t::FaceSeams) = print(io, "FaceSeams(", size(t.across, 2), " faces, ",
    count(x -> x[1] != 0, t.across), " seam sides)")
