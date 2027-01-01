```@meta
CurrentModule = GridInterface
```

# Geometry

Use these functions to get the shape, area, centre or extent of a cell.

```@example geometry
using GridInterface
using GridInterface.Geometry

grid = Structured.RegularGrid(0.0:3.0, 0.0:2.0)   # 3 by 2 unit squares
cell_boundary(grid, 2)
```

[`cell_boundary`](@ref) returns the corners of the cell counter-clockwise, without repeating
the first one. [`cell_geometry`](@ref) returns the same cell as a polygon, which you can pass
to any package that supports GeoInterface. It also works for cells with holes or several parts.

```@example geometry
import GeometryOps as GO
cell_area(grid, 2), cell_centroid(grid, 2)
```

[`cell_extent`](@ref) returns a simple shape around the cell, used to rule cells out quickly.
It is a box on the plane and a circle on a sphere.

```@example geometry
cell_extent(grid, 2)
```

```@docs
Geometry
```

## One cell

```@docs
cell_geometry
cell_boundary
cell_boundary!
cell_corners
cell_centroid
cell_area
cell_extent
cell_contains
```

## The shape of the cells

[`cellshape`](@ref) tells you what you can expect of every cell in a grid. Use it to check that
your algorithm supports a grid, for example if it only works for convex cells.
[Choosing `cellshape`](@ref) compares the three values.

```@docs
cellshape
CellShape
Polygonal
SingleRing
ConvexCells
SimpleCells
GeneralCells
```

## Curved edges

Cell edges are straight lines on the plane and great circle arcs on a sphere. In some grids,
such as HEALPix, the true edges are other curves, and the polygon of a cell only comes close
to the cell. [`edgekind`](@ref) tells you which is the case.

```@docs
edgekind
EdgeKind
GeodesicEdges
CurvedEdges
```

## All cells together

These tell you how the cells fit together: whether they may overlap, whether they cover the
whole sphere, and how large they are.

```@docs
tessellation
Tessellation
Tessellating
Overlapping
isglobal
cellsize
has_expensive_cell_geometry
```

## Any vector of polygons

[`PolygonVectorGrid`](@ref) makes a grid from polygons that have no other structure, such as
countries or an unstructured mesh. It looks at each polygon once to find out whether all of
them are convex. If you already know, pass `cellshape` to skip this. It does not look for
polygons that overlap, so pass `tessellation = Overlapping()` if yours do.

```@docs
PolygonVectorGrid
```

## Storing the polygons

Some grids compute the polygon of a cell each time you ask, and
[`has_expensive_cell_geometry`](@ref) is `true` for them. If you read each polygon many times,
[`GridAndGeometry`](@ref) computes them all once and stores them. For a structured grid,
[`GridAndFaceMatrices`](@ref GridInterface.Structured.GridAndFaceMatrices) does this with
less memory.

```@docs
GridAndGeometry
```

## Internals

These types let GridInterface make a polygon from the corners of a cell without copying them.

```@docs
Geometry.ClosedRing
Geometry.CollapsedRing
Geometry.ring_polygon
```
