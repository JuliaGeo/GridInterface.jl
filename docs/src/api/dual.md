```@meta
CurrentModule = GridInterface
```

# Vertices

Use these functions if you have data on the corners of cells, or need to know which cells meet at
a corner.

A *vertex* is a point where three or more cells meet, or a corner on the outer border of the grid.
Cells share vertices, so this grid of 3 by 2 squares has 12 of them, and not 24:

```@example vertices
using GridInterface
using GridInterface.Vertices
import GeometryOps as GO

grid = Structured.RegularGrid(0.0:3.0, 0.0:2.0)
nvertices(grid)
```

Vertices are numbered from 1, like cells. You can go from a cell to its vertices:

```@example vertices
collect(cell_vertices(grid, 2))
```

And from a vertex to its location and the cells around it:

```@example vertices
vertex_point(grid, 6), vertex_cells(grid, 6)
```

Each cell has to be a single ring, and cells have to meet edge to edge. If a corner of one cell
lies in the middle of another cell's edge, the vertices are not well defined, and you get an error.
[`conformity`](@ref) tells you whether a grid qualifies.

Most grids work out these numbers from all their cells on every call. If you call the functions more
than a few times, wrap the grid in [`GridAndVertices`](@ref) first.

```@docs
Vertices
nvertices
cell_vertices
vertex_cells
vertex_point
vertex_isopen
conformity
Conformity
Conforming
NonConforming
GridAndVertices
```

## The dual grid

The dual grid has one cell for each vertex of the original grid. You get its cells by joining the
centroids of the cells around each vertex. Use it to treat data on vertices as data on cells, or to
interpolate between cell centres.

```@example vertices
d = dual(grid)
ncells(d)
```

Here is the grid in blue and its dual in orange:

```@example vertices
using GLMakie
fig, ax, plt = lines([cell_geometry(grid, k) for k in 1:ncells(grid)])
lines!([cell_geometry(d, k) for k in 1:ncells(d)])
fig
```

```@example vertices
collect(cell_boundary(d, 6))
```

At the outer border there are no cells on one side of the vertex. The dual cell then ends at the
border: it also uses the vertex itself and the middle of the two border edges next to it.
[`dual_ring_cells`](@ref) tells you which point of a dual cell is the centroid of which original
cell.

```@docs
dual
DualGrid
dual_ring_cells
vertexat
```

## Naming a vertex without numbering them all

To number the vertices, you have to know all of them. A *key* names one vertex by a cell and one of
its corners, so a grid can find it without looking at the others. Several cells share a vertex, and
the key uses the one with the lowest index:

```@example vertices
vertex_key(grid, 2, 1)   # corner 1 of cell 2 is also corner 2 of cell 1
```

You need keys if you define the vertices of your own grid, or if the grid is too large to number.

```@docs
VertexKey
vertex_key
vertex_index
cell_vertex_keys
has_analytic_vertices
has_analytic_vertex_numbering
```

## Internals

`GridAndVertices` and `dual` store the results of these functions.

```@docs
Vertices.VertexTable
vertex_table
vertex_numbering
Vertices._vertex_precomputation
```
