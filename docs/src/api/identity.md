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
```

## Selectors

A selector says what [`neighbors`](@ref) should return a cell's neighbours as. It is the third argument, and always an instance:

```julia
neighbors(grid, i, LocalIndex())       # Int indices in this grid, OUTSIDE for non-members
neighbors(grid, i, GlobalIndex())      # Int indices in the complete grid
neighbors(grid, i, CellID{T}())        # ids of type T, one of cellidtypes(grid)
```

`CellID(T)` builds `CellID{T}()` from the type. A bare type (`LocalIndex`, an id type) is refused with an `ArgumentError` that names the instance to write.

```@docs
LocalIndex
GlobalIndex
CellID
OUTSIDE
```
