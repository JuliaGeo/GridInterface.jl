```@meta
CurrentModule = GridInterface
```

# Indices

```@docs
Indices
```

Every function names a cell by its index, an `Int` in `1:ncells(grid)`, in an order the grid owns. Ids ([`AbstractCellID`](@ref)) are a layer on top: [`cell_id`](@ref)`(grid, i)` is the id of the cell at index `i`, [`localindex`](@ref)`(grid, id)` the index of the cell with that id, and [`globalindex`](@ref)`(grid, id)` its index in the complete grid a subset was cut from.

```@docs
AbstractCellID
iscellid
cell_id
cellidtypes
convertid
localindex
globalindex
GridRelation
NoParent
ParentGrid
gridrelation
parentindices
Index
Local
Global
OUTSIDE
Indices.toindex
```
