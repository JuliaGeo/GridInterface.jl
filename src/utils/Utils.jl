# Private helpers that no API family owns: how GridInterface's types print.
# Loaded last, so that every type exists here.
module Utils

using ..GridInterface: AbstractWrappedGrid, Manifold, Planar, Spherical, best_manifold, ncells
using ..Geometry: PolygonVectorGrid, cellshape, tessellation
using ..Trees: GridAndTree, MaskedCursor
using ..Vertices: DualGrid, GridAndVertices, nvertices
using ..Subsets: ChunkedGrid, Subset
using ..Structured: CellBasedGrid, ExplicitPolygonGrid, FaceRootTree, FaceSeams, GridAndFaceMatrices, RegularGrid,
    TopDownQuadtreeCursor, facesize, nfaces

include("show.jl")

end
