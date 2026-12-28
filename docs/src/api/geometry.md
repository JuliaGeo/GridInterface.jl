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

## Internals

```@docs
Geometry.ClosedRing
Geometry.CollapsedRing
Geometry.ring_polygon
```
