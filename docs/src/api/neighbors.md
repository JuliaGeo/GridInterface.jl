```@meta
CurrentModule = GridInterface
```

# Neighbors

Use these functions to find the cells around a cell, for example to compute a gradient or a
moving average, and the cells around a region.

The examples use a grid of 6 by 4 squares, with these indices:

```@example neighbors
using GridInterface
using GridInterface.Neighbors

grid = Structured.RegularGrid(0.0:6.0, 0.0:4.0)
reverse(permutedims(reshape(1:24, 6, 4)); dims = 1)   # cell 1 is at the lower left
```

## Around a cell

[`neighbors`](@ref) returns the cells that share at least a corner with a cell:

```@example neighbors
neighbors(grid, 8)
```

Pass `connectivity = Edge()` for only those that share an edge:

```@example neighbors
neighbors(grid, 8; connectivity = Edge())
```

A number as third argument returns all cells within that many steps, the nearest first.
[`ring`](@ref) returns only those that are exactly that many steps away:

```@example neighbors
ring(grid, 8, 2)
```

Here are the neighbours of cell 8 in blue and ring 2 in orange:

```@example neighbors
using GLMakie
cells = [cell_geometry(grid, k) for k in 1:ncells(grid)]
fig, ax, plt = lines(cells)
poly!(cells[collect(neighbors(grid, 8))]; strokewidth = 1)
poly!(cells[ring(grid, 8, 2)]; strokewidth = 1)
fig
```

The neighbours above come counter-clockwise. That is not true for every grid, so call
[`winding`](@ref) if your algorithm depends on the order.

If the grid is a [`Subset`](@ref), cells outside it are left out. [Selectors](@ref) explains how to
get them too.

```@docs
Neighbors
neighbors
ring
Connectivity
Vertex
Edge
```

## Around a region

Suppose you process a grid in parts. To compute something from neighbours, each part also needs
the values just outside it. [`halo`](@ref) returns those cells. The region here is the block of
cells 8, 9, 10, 14, 15 and 16:

```@example neighbors
region = [8, 9, 10, 14, 15, 16]
halo(grid, region)
```

Here is the region in blue and its halo in orange:

```@example neighbors
fig, ax, plt = lines(cells)
poly!(cells[region]; strokewidth = 1)
poly!(cells[halo(grid, region)]; strokewidth = 1)
fig
```

[`border`](@ref) returns the cells of the region that have a neighbour outside it, and
[`interior`](@ref) those that do not. You can compute the interior before the values from outside
arrive.

These two count within the region: a result of 1 means its first cell, `region[1]`. `halo` returns
indices in the full grid. All three also take a [`Subset`](@ref) in place of a grid and a list of
indices.

```@docs
halo
border
interior
```

## Order and number of neighbours

These help you to write fast code for any grid. They tell you in which order the neighbours come,
how many there can be at most, and whether it is worth storing them because finding them is slow.

```@docs
winding
Winding
CounterClockwise
Clockwise
CustomOrder
Unordered
maxneighbors
maxring
has_analytic_neighbors
```
