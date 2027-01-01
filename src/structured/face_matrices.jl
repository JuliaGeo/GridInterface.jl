# ===========================================================================
# A structured quadrilateral grid paired with the vertices of every face, each face a matrix.
# The fourth wrapper that holds something read many times, beside `GridAndTree`,
# `GridAndVertices` and `GridAndGeometry`.
# ===========================================================================

"""
    GridAndFaceMatrices(grid)

A structured quadrilateral `grid` ([`is_structured_quadrilateral_grid`](@ref)) paired
with its lattice vertices, stored as one matrix per face. The constructor calls [`facevertex`](@ref) once per vertex: face `f` of
`ni × nj` cells gives an `(ni + 1) × (nj + 1)` matrix. `facevertex` on the pair
is then an array read. Nothing is written after construction, so several tasks
may read the pair at once.

The pair is the structured quadrilateral grid its parent is. The family's answers that read
vertices read the matrices: the ring ([`cell_boundary`](@ref), [`cell_corners`](@ref),
[`cell_geometry`](@ref)), the extents ([`cell_extent`](@ref), [`blockextent`](@ref))
and the quadtree and tiles (`treeify`, `subtree`, `chunks`), whose nodes hold
the pair. The results are those of `grid`, bit for bit. Every other verb
forwards to `grid`: seams, neighbours, vertex keys, point location, identity.

A verb `grid` answers itself forwards too, so the pair never replaces a
provider's method with the family's. That covers every verb `grid` lists in
`except`, its own [`blockextent`](@ref), its own `cell_geometry` and a
`treeify` method that catches an intent. A grid that joined the family without
[`@structured_quadrilateral`](@ref) forwards every verb. Wrap the grid itself
first and any other wrapper around the pair.

Use it where [`has_expensive_cell_geometry`](@ref GridInterface.Geometry.has_expensive_cell_geometry)`(grid)` and
[`is_structured_quadrilateral_grid`](@ref)`(grid)` are both `true`. The pair answers
`has_expensive_cell_geometry` with `false` once its polygon is read from the
matrices. A vertex takes 24 bytes on the sphere and 16 on the plane, and a grid
has about one vertex per cell. [`GridAndGeometry`](@ref GridInterface.Geometry.GridAndGeometry) stores the polygons
instead: 136 and 104 bytes per cell, for any grid.
"""
struct GridAndFaceMatrices{G,P} <: AbstractWrappedGrid
    grid::G
    matrices::Vector{Matrix{P}}
    own_geometry::Bool
    own_blockextent::Bool
    own_intent::Bool
end
function GridAndFaceMatrices(grid)
    is_structured_quadrilateral_grid(grid) || throw(ArgumentError(
        "GridAndFaceMatrices stores the lattice vertices of a structured quadrilateral grid, and $(typeof(grid)) is not one. " *
        "`GridAndGeometry` stores the polygons of any grid."))
    matrices = [_facematrix(grid, f) for f in 1:nfaces(grid)]
    P = eltype(eltype(matrices))
    G = typeof(grid)
    return GridAndFaceMatrices{G,P}(grid, matrices,
        !_isgeneric(cell_geometry, Tuple{G,Int}),
        !_isgeneric(blockextent, Tuple{G,Int,UnitRange{Int},UnitRange{Int}}),
        !all(H -> _isgeneric(treeify, Tuple{G,H}), (Balanced, ForSweeps, ForQueries)))
end
function _facematrix(grid, f)
    ni, nj = facesize(grid, f)
    return [facevertex(grid, f, a, b) for a in 1:ni+1, b in 1:nj+1]
end
# Whether the method a call reaches is GridInterface's generic one, which takes any grid.
_isgeneric(f, @nospecialize(signature)) = _gridslot(which(f, signature)) === Any

Base.parent(w::GridAndFaceMatrices) = w.grid
GridInterface._cellcount(w::GridAndFaceMatrices) = GridInterface._cellcount(w.grid)
GridInterface._show_held(io::IO, w::GridAndFaceMatrices) = print(io, "\n  vertices: ",
    length(w.matrices) == 1 ? join(size(w.matrices[1]), "×") : "$(length(w.matrices)) matrices, one per face")
Base.@propagate_inbounds facevertex(w::GridAndFaceMatrices, f, a, b) = w.matrices[f][a, b]

# The verbs `@lattice` or `@structured_quadrilateral` defined for the type of `grid`: the
# macro's names less its `except`. Each macro call adds a method. Empty for a type that never
# met a macro. The pair reads it to tell the family's method from a provider's own.
_family_verbs(grid) = ()
@inline _isfamily(w::GridAndFaceMatrices, verb::Symbol) = verb in _family_verbs(w.grid)
# The tree and the tiles hold the pair when the parent's are the family's, whatever intent is asked for.
@inline _isfamilytree(w::GridAndFaceMatrices) = _isfamily(w, :treeify) & !w.own_intent

@inline GridInterface.cell_boundary(w::GridAndFaceMatrices, k::Integer) =
    _isfamily(w, :cell_boundary) ? structured_cell_boundary(w, k) : cell_boundary(w.grid, k)
@inline GridInterface.cell_corners(w::GridAndFaceMatrices, k::Integer) =
    _isfamily(w, :cell_corners) ? structured_cell_corners(w, k) : cell_corners(w.grid, k)
# GridInterface's `cell_geometry` wraps `cell_boundary`, here the pair's.
@inline GridInterface.cell_geometry(w::GridAndFaceMatrices, k::Integer) =
    w.own_geometry ? cell_geometry(w.grid, k) : GridInterface.Geometry._cell_geometry(cellshape(w), w, k)
GridInterface.has_expensive_cell_geometry(w::GridAndFaceMatrices) =
    (w.own_geometry | !_isfamily(w, :cell_boundary)) && GridInterface.has_expensive_cell_geometry(w.grid)
GridInterface.cell_extent(w::GridAndFaceMatrices, k::Integer) =
    _isfamily(w, :cell_extent) ? structured_cell_extent(w, k) : cell_extent(w.grid, k)
blockextent(w::GridAndFaceMatrices, f, ir::UnitRange{Int}, jr::UnitRange{Int}) =
    w.own_blockextent ? blockextent(w.grid, f, ir, jr) : structured_blockextent(w, f, ir, jr)

GridInterface.treeify(w::GridAndFaceMatrices, hint::LeafHint) =
    _isfamilytree(w) ? treeify(w, leaf_capacity(w, hint)) : treeify(w.grid, hint)
GridInterface.treeify(w::GridAndFaceMatrices, n::Integer) =
    _isfamilytree(w) ? lattice_treeify(w, n) : treeify(w.grid, n)
GridInterface.subtree(w::GridAndFaceMatrices, t::TileIndices; leaf_capacity=Balanced()) =
    (_isfamilytree(w) & _isfamily(w, :subtree)) ? lattice_subtree(w, t, leaf_capacity) : subtree(w.grid, t; leaf_capacity)
GridInterface.subtree(w::GridAndFaceMatrices, s::TileSubset; leaf_capacity=Balanced()) =
    (_isfamilytree(w) & _isfamily(w, :subtree)) ? lattice_subtree(w, s, leaf_capacity) : subtree(w.grid, s; leaf_capacity)
GridInterface.chunks(w::GridAndFaceMatrices) =
    (_isfamilytree(w) & _isfamily(w, :chunks)) ? lattice_chunks(w) : chunks(w.grid)
GridInterface.chunks(w::GridAndFaceMatrices, tile::NTuple{2,Int}) =
    (_isfamilytree(w) & _isfamily(w, :chunks)) ? lattice_chunks(w, tile) : chunks(w.grid, tile)
