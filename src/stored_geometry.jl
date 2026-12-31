# ===========================================================================
# A grid paired with the polygon of every cell: the third of the wrappers that
# hold something read many times (`GridAndTree` a tree, `GridAndVertices` the
# vertex table).
# ===========================================================================

"""
    GridAndGeometry(grid)

`grid` paired with the polygon of every cell. The constructor calls
[`cell_geometry`](@ref)`(grid, i)` once per cell and stores the results in a
vector. `cell_geometry` on the pair is then an array read that allocates
nothing. Nothing is written after construction, so several tasks may read the
pair at once.

What GridInterface would compute from the grid's polygons, it computes from the
stored ones: [`cell_extent`](@ref) where the grid has no method of its own, and
the R-tree of [`treeify`](@ref GridInterface.Trees.treeify) and
[`subtree`](@ref GridInterface.Trees.subtree) where the grid has no tree of its
own. The results are the grid's, and the grid's `cell_geometry` is not called
again. A grid's own extents and tree stay the grid's. Every other verb forwards
to `grid`.

Use it where a cell's polygon is read many times and
[`has_expensive_cell_geometry`](@ref)`(grid)` is `true`. GridInterface holds no
size limit and never wraps a grid for you. The grid says whether the read is
expensive, and the consumer decides whether the stored polygons fit in memory.
A four-corner cell of a structured grid takes 136 bytes on the sphere and 104
on the plane; [`GridAndFaceMatrices`](@ref GridInterface.Structured.GridAndFaceMatrices)
stores such a grid's vertices instead, at 24 and 16. To bound the memory, wrap
a [`Subset`](@ref GridInterface.Subsets.Subset) of one chunk at a time.

The vector's element type is concrete whenever the cells' polygons share one
type. On a single-ring grid that leaves `cell_geometry` to GridInterface, the
stored polygon holds the ring [`cell_boundary`](@ref) returned, and
`cell_boundary` on the pair returns that ring. On any other grid
`cell_boundary` forwards. [`cell_corners`](@ref) always forwards, because a
grid's corners need not be the points of its polygon.
"""
struct GridAndGeometry{G,V<:AbstractVector} <: AbstractWrappedGrid
    grid::G
    geometries::V
    fallback_extent::Bool
    fallback_tree::Bool
    function GridAndGeometry(grid::G, geometries::V) where {G,V<:AbstractVector}
        length(geometries) == ncells(grid) || throw(ArgumentError(
            "GridAndGeometry: $(length(geometries)) geometries for a grid of $(ncells(grid)) cells"))
        return new{G,V}(grid, geometries, _isfallback(cell_extent, grid, Int), _has_fallback_tree(grid))
    end
end
GridAndGeometry(grid) = GridAndGeometry(grid, [cell_geometry(grid, i) for i in 1:ncells(grid)])

Base.parent(g::GridAndGeometry) = g.grid
has_expensive_cell_geometry(::GridAndGeometry) = false
Base.@propagate_inbounds function cell_geometry(g::GridAndGeometry, i::Integer)
    @boundscheck checkbounds(Bool, g.geometries, i) || _throw_bounds(g, i)
    return @inbounds g.geometries[i]
end

# The unclosed ring inside a polygon that `ring_polygon` built; `nothing` for any other polygon.
@inline _ring(poly::GI.Wrappers.Polygon) = _ring(poly.geom)
@inline _ring(v::OneVector) = _ring(v.x)
@inline _ring(r::GI.Wrappers.LinearRing) = _ring(r.geom)
@inline _ring(c::ClosedRing) = c.points
@inline _ring(x) = nothing

cell_boundary(g::GridAndGeometry, i::Integer) = _stored_boundary(cellshape(g), g, i)
_stored_boundary(::CellShape, g, i) = cell_boundary(parent(g), i)
@inline function _stored_boundary(::SingleRing, g, i)
    ring = _ring(cell_geometry(g, i))
    return ring === nothing ? cell_boundary(parent(g), i) : ring
end
cell_boundary!(buf::AbstractVector, g::GridAndGeometry, i::Integer) =
    invoke(cell_boundary!, Tuple{AbstractVector,Any,Integer}, buf, g, i)

# An extent that GridInterface computes from the polygon is computed from the stored one.
cell_extent(g::GridAndGeometry, i::Integer) =
    g.fallback_extent ? fallback_extent(best_manifold(g), g, i) : cell_extent(parent(g), i)
