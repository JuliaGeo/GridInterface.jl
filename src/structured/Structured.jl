"""
    GridInterface.Structured

Grids of one or more faces, each face a logically rectangular `ni × nj` array
of cells. At the [`@structured_quadrilateral`](@ref) level each cell takes its
four corners from a shared `(ni+1) × (nj+1)` vertex lattice, and each side is
drawn between two lattice vertices. A side whose two corners coincide is
dropped, so a pole cell is a triangle. [`@lattice`](@ref) is storage only: the
cells are kept in such faces, and their shape is the grid's own.

A type joins with one macro line after its struct and needs no supertype:

    struct MyGrid ... end
    Structured.@structured_quadrilateral MyGrid

`@lattice` gives indexing, quadtrees and tiles. `@structured_quadrilateral`
gives those, and cell boundaries, neighbours, vertex keys and point location.
Each macro defines ordinary methods on the type, one per verb, that call a
named function of this module such as [`structured_neighbors`](@ref).
[`LATTICE_VERBS`](@ref) and [`STRUCTURED_VERBS`](@ref) name the verbs. A grid
that writes its own method for one of them lists it:
`@structured_quadrilateral MyGrid except = (neighbors,)`.

A shared-vertex grid with one face implements `best_manifold`,
[`facesize`](@ref) and [`facevertex`](@ref). Dimensions are positive cell
counts. [`nfaces`](@ref) defaults to `1`. [`faceindex`](@ref) and
[`facecell`](@ref) default to face-major cell indices with `i` fastest. Several
faces add `nfaces`. The default maps scan face sizes, so a provider may write
faster ones. Custom numbering supplies both maps and declares
[`facecolumnmajor`](@ref) `false` when needed.

A planar grid that stores whole polygons uses `@lattice` and implements
`best_manifold`, `facesize` and
[`cell_geometry`](@ref GridInterface.Geometry.cell_geometry). It keeps the
ordinary geometry traits and fallbacks, and a block's extent unions every cell
extent. A curved storage grid must implement a conservative
[`blockextent`](@ref).

Shared-vertex faces with separable coordinates add the axis hooks
([`has_faceaxes`](@ref), [`faceaxes`](@ref), [`facecoords`](@ref),
[`faceperiod`](@ref), [`facelocalindex`](@ref)), and point location then reads
the axes. Seams are declared through [`facecross`](@ref). [`facefan`](@ref)
covers vertices the seam walk cannot reach, such as a lon/lat pole. A provider
with closed-form block bounds writes its own `blockextent`, which the cell,
tree and tile extents read.

[`islattice`](@ref) and [`is_structured_quadrilateral_grid`](@ref) say which level
a grid is at. The macros are not exported from GridInterface itself: write
`Structured.@structured_quadrilateral`, or `using GridInterface.Structured`.
"""
module Structured

import ..GridInterface
using ..GridInterface: AbstractWrappedGrid, ncells, check_point, iscurved, UnitSphericalPoint, SphericalCap,
    UnitSphereFromGeographic
using ..Indices: parentindices
using ..Geometry: cellshape, ConvexCells, GeneralCells, SingleRing, cell_boundary, cell_corners, cell_geometry,
    cell_extent, cell_contains, isglobal
using ..Location: cellat, has_analytic_location
using ..Trees: treeify, subtree, leaf_capacity, LeafHint, Balanced, ForSweeps, ForQueries, grid_extent
using ..Subsets: chunks, chunkat, Subset
using ..Neighbors: neighbors, Connectivity, Edge, Vertex, winding, CounterClockwise, Unordered, maxneighbors,
    has_analytic_neighbors
using ..Vertices: VertexKey, vertex_key, vertex_cells, has_analytic_vertices
import ..GridInterface: STI, split_weight, subtree_indices
import ..Trees: index_span, MaskedCursor
using SmallCollections: SmallVector, push
import GeometryOpsCore as GOC
using GeometryOpsCore: Manifold, Planar, Spherical, best_manifold
using UnitSphericalGeometryCore: GeographicFromUnitSphere, spherical_distance
import Extents
import GeoInterface as GI

include("faces.jl")
include("seams.jl")
include("grids.jl")
include("transformed.jl")
include("quadtree.jl")
include("tiles.jl")
include("macros.jl")
include("face_matrices.jl")

# GridInterface's own grids join the family here, where every type the macros name exists.
@structured_quadrilateral CellBasedGrid except = (maxneighbors,)
@structured_quadrilateral RegularGrid except = (maxneighbors,)
@lattice ExplicitPolygonGrid

# A transparent wrapper is the lattice its parent is: the traits and the face hooks forward.
islattice(g::AbstractWrappedGrid) = islattice(parent(g))
is_structured_quadrilateral_grid(g::AbstractWrappedGrid) = is_structured_quadrilateral_grid(parent(g))
for (hook, n) in ((:nfaces, 0), (:facesize, 1), (:facevertex, 3), (:faceindex, 3), (:facecell, 1),
        (:has_faceaxes, 1), (:faceaxes, 1), (:facecoords, 2), (:faceperiod, 1), (:facelocalindex, 3),
        (:facecolumnmajor, 1), (:facecross, 4), (:facefan, 3))
    args = [Symbol(:a, k) for k in 1:n]
    @eval @inline $hook(g::AbstractWrappedGrid, $(args...)) = $hook(parent(g), $(args...))
end
@inline blockextent(g::AbstractWrappedGrid, f, ir::UnitRange{Int}, jr::UnitRange{Int}) =
    blockextent(parent(g), f, ir, jr)

export islattice, is_structured_quadrilateral_grid, @lattice, @structured_quadrilateral
export LATTICE_VERBS, STRUCTURED_VERBS
export lattice_ncells, lattice_treeify, lattice_chunks, lattice_subtree, lattice_blockextent
export structured_cell_boundary, structured_cell_corners, structured_cell_extent, structured_neighbors
export structured_vertex_key, structured_vertex_cells, structured_has_analytic_location, structured_cellat
export structured_blockextent, structured_facefan
export nfaces, facesize, facevertex, faceindex, facecell
export has_faceaxes, faceaxes, facecoords, faceperiod, facelocalindex, facecolumnmajor
export facecross, facefan
export blockextent
# A provider whose storage tiles are irregular (a DiskArrays raster) builds its
# own `chunks` from these, and keeps O(1) chunk extents and subtrees.
export TileIndices
export FaceSeams, seamcross
export CellBasedGrid, RegularGrid, ExplicitPolygonGrid, GridAndFaceMatrices

end
