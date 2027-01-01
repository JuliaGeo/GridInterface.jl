```@meta
CurrentModule = GridInterface
```

# Indices

Use these functions if your cells have names of their own, such as H3 cell numbers, or if
you work with part of a grid and need to know where a cell is in the full grid.

Every function in GridInterface takes the *index* of a cell, a number from 1 to
`ncells(grid)`. An index only has meaning within one grid. In a subset, the same cell has
another index:

```@example indices
using GridInterface
using GridInterface.Indices, GridInterface.Subsets

grid = Structured.RegularGrid(0:6, 0:4)   # 24 cells on the plane
part = subset(grid, 8:10)
GridInterface.parentindices(part)         # cell 1 of `part` is cell 8 of `grid`
```

An *id* is a name that stays with the cell. This grid has no ids of its own, so it uses the
index in the full grid:

```@example indices
cell_id(part, 1)
```

[`localindex`](@ref) goes the other way. It returns `nothing` if the cell is not in the grid:

```@example indices
localindex(part, 10), localindex(part, 11)
```

[`globalindex`](@ref) returns the index in the full grid, also if you take a subset of a
subset. `parentindices` only goes back one step. Write `GridInterface.parentindices` in
full, because Julia has another function with that name.

```@docs
Indices
```

## Ids

```@docs
AbstractCellID
iscellid
cell_id
cellidtypes
convertid
localindex
```

## Indices in the full grid

`gridrelation` tells you whether a grid is part of another one. You need it only if you
define your own type of subset.

```@docs
globalindex
parentindices
gridrelation
GridRelation
NoParent
ParentGrid
```

## Selectors

By default, [`neighbors`](@ref) returns indices in the grid you pass, and leaves out cells
that are not in it. If you work on part of a grid, you may need those too, for example to
fetch their values from a neighbouring block. A *selector* as third argument says what to
return for each neighbour:

| selector | what you get | neighbours outside the grid |
|---|---|---|
| `LocalIndex()` | indices in this grid | `0`, which is also called `OUTSIDE` |
| `GlobalIndex()` | indices in the full grid | included |
| `CellID(T)` | ids of type `T`, which has to be in `cellidtypes(grid)` | included |

```@example indices
using GridInterface.Neighbors
collect(neighbors(part, 1, LocalIndex()))
```

```@example indices
collect(neighbors(part, 1, GlobalIndex()))
```

Both results list the same neighbours in the same order.

```@docs
LocalIndex
GlobalIndex
CellID
OUTSIDE
```
