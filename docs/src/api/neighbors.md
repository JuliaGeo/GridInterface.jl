```@meta
CurrentModule = GridInterface
```

# Neighbors

```@docs
Neighbors
```

`neighbors(grid, i)` answers local indices of member cells. A third argument selects another form: an integer `k` for the disc of radius `k`, or a selector instance, [`LocalIndex`](@ref)`()`, [`GlobalIndex`](@ref)`()` or [`CellID`](@ref)`{T}()`, for every neighbour slot as a local index, a complete-grid index or an id of type `T` ([Selectors](@ref)).


```@docs
Connectivity
Vertex
Edge
Winding
CounterClockwise
Clockwise
CustomOrder
Unordered
has_analytic_neighbors
maxneighbors
maxring
winding
neighbors
ring
halo
border
interior
```
