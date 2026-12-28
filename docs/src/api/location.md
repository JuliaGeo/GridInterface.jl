```@meta
CurrentModule = GridInterface
```

# Location

```@docs
Location
```

Point location finds the cell holding a point; a query selects the cells a region picks out. Both descend a tree and end in [`cell_contains`](@ref).

## Point location

```@docs
has_analytic_location
cellat
cellsat
```

## Queries

```@docs
QueryPredicate
CentroidIn
query
query_candidates
query_region
```
