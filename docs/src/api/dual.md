```@meta
CurrentModule = GridInterface
```

# Vertices

```@docs
Vertices
```

A vertex is a point where three or more cells meet, or a corner on the outer boundary of a regional grid. Identity has two layers: typed keys ([`VertexKey`](@ref), named locally by a grid with analytic vertices) and the dense numbering `1:nvertices(grid)`, the provider's own or derived.

```@docs
Conformity
Conforming
NonConforming
conformity
VertexKey
has_analytic_vertices
has_analytic_vertex_numbering
nvertices
cell_vertices
vertex_cells
vertex_point
vertex_isopen
vertex_key
vertex_index
cell_vertex_keys
vertexat
DualGrid
dual
dual_ring_cells
GridAndVertices
Vertices.VertexTable
vertex_table
vertex_numbering
Vertices._vertex_precomputation
```
