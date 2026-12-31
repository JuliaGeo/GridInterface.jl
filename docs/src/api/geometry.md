```@meta
CurrentModule = GridInterface
```

# Geometry

```@docs
Geometry
```

A grid declares the shape of its cells once ([`cellshape`](@ref)) and how boundary points relate to true edges ([`edgekind`](@ref)); the geometric verbs follow from the required boundary or geometry, with fallbacks in the GeometryOps extension.

```@docs
CellShape
Polygonal
SingleRing
ConvexCells
SimpleCells
GeneralCells
cellshape
EdgeKind
GeodesicEdges
CurvedEdges
edgekind
cell_geometry
cell_boundary
cell_boundary!
cell_corners
cell_centroid
cell_area
cell_extent
cellsize
has_expensive_cell_geometry
isglobal
Tessellation
Tessellating
Overlapping
tessellation
cell_contains
```

## Stored polygons

[`GridAndGeometry`](@ref) pairs a grid with the polygon of every cell, computed
once. It is for a consumer that reads each polygon many times from a grid whose
[`has_expensive_cell_geometry`](@ref) is `true`. A structured grid stores its
vertices instead, in a [`GridAndFaceMatrices`](@ref GridInterface.Structured.GridAndFaceMatrices).
[`PolygonVectorGrid`](@ref) is a vector of polygons as a grid. It reads the
polygons once to tell whether they are all convex, so that convex polygons are
clipped as convex cells; its `cellshape` keyword skips the read.

```@docs
GridAndGeometry
PolygonVectorGrid
```

## Internals

```@docs
Geometry.ClosedRing
Geometry.CollapsedRing
Geometry.ring_polygon
```
