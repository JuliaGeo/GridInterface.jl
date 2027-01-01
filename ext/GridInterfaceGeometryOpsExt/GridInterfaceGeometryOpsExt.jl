"""
Geometry-backed fallbacks for GridInterface. Activates when GeometryOps is
loaded. Adds methods only to the hooks in `src/fallbacks.jl` (dispatching on the
manifold), never to a public verb, so provider methods can never be ambiguous
with these.

| hook | what it does |
|---|---|
| `fallback_treeify` / `fallback_subtree` | packed STR R-tree with the given node capacity. Leaves: the `cell_extent` box on the plane; on the sphere the XYZ box of the cell's polygon, or of its `cell_extent` cap when its edges are curved |
| `fallback_centroid` | planar: `GO.centroid` (or a point on surface); sphere: normalised vertex mean |
| `fallback_area` | `GO.area(manifold, cell_geometry)` (units of radius²) |
| `fallback_extent` | planar: bounding box; sphere: vertex cap (CAP_SLACK), whole sphere past π/2 |
| `fallback_contains` | half-space tests for `ConvexCells` on the sphere, winding number otherwise |
| `fallback_cellat` / `fallback_cellsat` | descend `treeify(grid; leaf_capacity = ForQueries())` by extent, interior test |
| `fallback_neighbors` | single ring: shared boundary points, CCW from edge (v1, v2); general: touching |
| `fallback_vertex_table` | merge corners (quantised): ≥ 3 cells or boundary, open fans flagged |
| `fallback_query` | candidates from the tree, then an exact predicate (plane and sphere) |

Every fallback checks the spherical type contract (`UnitSphericalPoint` points,
`SphericalCap` extents) at its boundary. Nothing is cached: a fallback that
needs a tree asks `treeify` per call; only a `GridAndTree` returns a stored tree.
"""
module GridInterfaceGeometryOpsExt

import GridInterface
using GridInterface: ncells, cellshape, cell_boundary, cell_geometry, cell_extent, cell_corners,
    cell_centroid, tessellation, treeify, ForQueries, SingleRing, ConvexCells, GeneralCells, Edge, Vertex, Connectivity,
    check_point, check_extent, check_ring
const STI = GridInterface.STI
import GeometryOps as GO
import GeometryOps: FlexibleRTrees
using GeometryOps.UnitSpherical: UnitSphericalPoint, SphericalCap, spherical_distance
import GeometryOpsCore as GOC
using GeometryOpsCore: Planar, Spherical, Manifold
import Extents
import GeoInterface as GI

# vector helpers, a cell's checked points, and the cap or box around points
include("primitives.jl")
# fallback extents, centroids (with the planar interior point) and areas
include("centroid_area_extent.jl")
# point-in-ring tests on the plane and sphere, and `fallback_contains`
include("containment.jl")
# stored polygons as coordinate rings, copied or read in place, and containment in them
include("rings.jl")
# how segments, arcs and polygon sets meet: crossing, touching, intersecting, within
include("relations.jl")
# query regions and their extents, and the generic `fallback_query`
include("queries.jl")
# point extents, the packed R-tree and its leaf boxes, and `fallback_cellat`/`fallback_cellsat`
include("trees_and_location.jl")
# neighbours from shared boundary points or touching, and their counter-clockwise order
include("neighbors.jl")
# the vertex table, from merged cell corners
include("vertices.jl")

end
