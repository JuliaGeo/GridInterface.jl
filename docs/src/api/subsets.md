```@meta
CurrentModule = GridInterface
```

# Subsets

Use these functions to work on part of a grid, or to go through a large grid one block at a time.

## Part of a grid

[`subset`](@ref) takes the indices of the cells you want, in increasing order. The result is a grid
too, so everything you can do with a grid also works on it. Its own indices start at 1.

```@example subsets
using GridInterface
using GridInterface.Subsets, GridInterface.Location
import GeometryOps as GO

grid = Structured.RegularGrid(0.0:6.0, 0.0:4.0)   # 6 by 4 unit squares
part = subset(grid, [8, 9, 10, 14, 15, 16])
ncells(part)
```

```@example subsets
cellat(grid, (2.5, 1.5)), cellat(part, (2.5, 1.5))   # the same cell in both grids
```

`GridInterface.parentindices(part)` returns the indices in the original grid, so
`data[GridInterface.parentindices(part)]` are the values that belong to the subset.

You can combine subsets of the same grid with `union`, `intersect` and `setdiff`.
[`grow`](@ref) adds the cells around a subset:

```@example subsets
ncells(grow(part))
```

Here is the larger subset in blue, with the original one on top in orange:

```@example subsets
using GLMakie
cells = [cell_geometry(grid, k) for k in 1:ncells(grid)]
fig, ax, plt = lines(cells)
poly!(cells[GridInterface.parentindices(grow(part))]; strokewidth = 1)
poly!(cells[GridInterface.parentindices(part)]; strokewidth = 1)
fig
```

```@docs
Subsets
Subset
subset
union
grow
subset_extent
```

## Chunks

Large datasets are often stored in blocks, such as the tiles of a raster, and it is faster to read a
whole block than one cell at a time. [`chunks`](@ref) returns these blocks as subsets, or `nothing` if
the grid does not have any. You can tell where a block is without reading its cells, by asking
for its [`grid_extent`](@ref).

Structured grids have tiles of 64 by 64 cells, and let you ask for another size:

```@example subsets
tiles = chunks(grid, (3, 2))
length(tiles)
```

```@example subsets
GridInterface.grid_extent(tiles[1])
```

[`chunkat`](@ref) tells you which block a cell is in:

```@example subsets
chunkat(tiles, 8)
```

Here each tile has its own colour:

```@example subsets
poly(cells; color = [chunkat(tiles, k) for k in 1:ncells(grid)], strokewidth = 1)
```

To give a grid blocks of your own choice, use [`mockchunks`](@ref).

```@docs
chunks
chunkat
mockchunks
ChunkedGrid
```

## Your own vector of indices

When you make a subset, GridInterface checks that the indices increase. If you have your own vector type
that always increases, you can say so, and the check is skipped:

```@docs
is_strictly_ascending
```
