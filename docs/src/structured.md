```@meta
CurrentModule = GridInterface.Structured
```

# Structured grids

A structured grid has one or more faces, each a logically rectangular `ni × nj`
array of cells. At the [`@structured_quadrilateral`](@ref) level each cell takes
its four corners from a shared `(ni+1) × (nj+1)` vertex lattice, and each side
is drawn between two lattice vertices. A side whose two corners coincide is
dropped, so a pole cell is a triangle. [`@lattice`](@ref) is storage only.

```@docs
Structured
```

## Joining the family

A grid joins the family with one macro line after its struct. There are two
levels:

- `@lattice MyGrid`: the grid stores its cells in rectangular faces. It gets
  indexing, quadtrees and tiles.
- `@structured_quadrilateral MyGrid`: the cells are also quadrilaterals on the
  shared lattice vertices. It gets everything above, and cell boundaries,
  analytic neighbours, vertex keys and point location.

The type needs no supertype and keeps any it has elsewhere. Both levels require
[`facesize`](@ref) to return positive cell dimensions `(ni, nj)`.

A single-face shared-vertex provider writes the macro line and three methods:

```julia
using GridInterface
using GridInterface.Structured
import GeometryOpsCore as GOC

# Works on any manifold: the points are in that manifold's coordinates.
struct SharedVertices{M<:GOC.Manifold,P<:AbstractMatrix}
    manifold::M
    points::P
end
@structured_quadrilateral SharedVertices
GOC.best_manifold(g::SharedVertices) = g.manifold
Structured.facesize(g::SharedVertices, f) = (size(g.points, 1) - 1, size(g.points, 2) - 1)
Structured.facevertex(g::SharedVertices, f, a, b) = g.points[a, b]
```

The macros are exported by `GridInterface.Structured`, not by GridInterface.
Without `using GridInterface.Structured`, write
`Structured.@structured_quadrilateral`. The type may be a type expression, as
in `@structured_quadrilateral SharedVertices{<:GOC.Planar}`, which joins the
planar grids only.

### What the macro defines

The macro defines ordinary methods on your type, in your module. It defines
`isgrid`, [`islattice`](@ref) and, for `@structured_quadrilateral`,
[`is_structured_quadrilateral_grid`](@ref) as `true`, so the type writes no `isgrid`
line of its own. It defines one method
for each verb the family answers. Each method is
one line that calls a named function of this module:
`neighbors(g::MyGrid, k; connectivity)` calls
[`structured_neighbors`](@ref)`(g, k, connectivity)`.
[`LATTICE_VERBS`](@ref) and [`STRUCTURED_VERBS`](@ref) name the verbs. The
tables in the docstrings of [`@lattice`](@ref) and
[`@structured_quadrilateral`](@ref) give every method and the function it calls.

### Your own method for a verb

List the verb in `except` and write the method. The named function gives the
family's answer as a starting point:

```julia
@structured_quadrilateral MyGrid except = (cellshape, neighbors)
GridInterface.cellshape(::MyGrid) = GridInterface.SimpleCells()
GridInterface.neighbors(g::MyGrid, k::Integer; connectivity = GridInterface.Vertex()) =
    reverse(Structured.structured_neighbors(g, k, connectivity))
```

A listed verb gets no method from the macro. One name covers every method the
macro defines under it. `maxneighbors` covers `maxneighbors(g, ::Edge)` and
`maxneighbors(g, ::Vertex)`, so a grid whose pole fans are unbounded lists it
and writes both. `chunks` covers `chunks(g)` and `chunks(g, tile)`. A name the
macro does not define is an error that lists the valid names.

To write one method of a verb and keep the family's others, list that method as
a call:

```julia
@structured_quadrilateral MyGrid except = (maxneighbors(g, ::Vertex), chunks(g))
GridInterface.maxneighbors(::MyGrid, ::GridInterface.Vertex) = nothing
GridInterface.chunks(g::MyGrid) = my_chunks(g)
```

The macro still defines `maxneighbors(g, ::Edge)` and `chunks(g, tile)`. Write
the call as the macro's table does: the grid, then the type of each argument. A
type may be left out where the number of arguments tells the methods apart, so
`chunks(g, tile)` names one method. A call that matches no one method is an
error that lists the calls the verb takes.

List every verb you write a method for, wherever the method is. The methods of
one type are often spread over several files, and some are added by another
module. The `except` list names all of them. When a verb is missing from the
list, what happens depends on where your method is:

| your method is | what happens |
|---|---|
| before the macro line | The macro throws an `ArgumentError` that names the verb and the fix. A method on a union that names your type counts. |
| after the macro line, in the same package | Julia reports the overwrite when the package precompiles. |
| in another package | Julia reports the overwrite when that package precompiles. |
| in a script, a test file or the REPL | Your method replaces the macro's with no message. |

After Julia's report the package loads without a precompile cache, and your
method is the one in effect. The fix is to list the verb.

Julia reports only a method with the macro's signature. A later method with
another signature, such as `k::Int` where the macro has `k::Integer`, replaces
nothing. Both methods exist and Julia says nothing. A method on an abstract
supertype of your type is not your type's own: the macro's method is more
specific and wins. List the verb to keep the supertype's method.

The named functions take any grid that has the hooks and `ncells`. They are
ordinary functions, so a type can also call them without the macro.

### Faces and numbering

The default [`nfaces`](@ref) is `1`. Default [`faceindex`](@ref) and
[`facecell`](@ref) use column-major indices (`i` fastest) within each face
and concatenate faces in face order.

Several faces require a fourth method, `Structured.nfaces(g::MyGrid) = ...`, with
`facesize` and `facevertex` handling each face. The default maps scan face sizes
and can be slower than provider-specific arithmetic. A provider may write its
own maps; the concrete grids do. Custom numbering implements both maps and
declares [`facecolumnmajor`](@ref) `false` when indices do not ascend with `i`
fastest. Seam and axis hooks remain optional. The default [`facefan`](@ref) is
[`structured_facefan`](@ref) and the default [`blockextent`](@ref) is
[`structured_blockextent`](@ref). A provider's own method calls these for the
cases it does not treat itself.

### Stored polygons

A planar provider storing whole polygons uses the lattice level and writes
three methods, without shared-vertex geometry:

```julia
# Planar only: the field's type says so.
struct StoredPolygons{P<:AbstractMatrix}
    manifold::GOC.Planar
    polygons::P
end
@lattice StoredPolygons
GOC.best_manifold(g::StoredPolygons) = g.manifold
Structured.facesize(g::StoredPolygons, f) = size(g.polygons)
GridInterface.cell_geometry(g::StoredPolygons, k::Integer) = g.polygons[k]
```

It keeps the ordinary [`GeneralCells`](@ref GridInterface.Geometry.GeneralCells) geometry
contract. Load GeometryOps to enable geometric extent, location and neighbour
fallbacks. Planar [`blockextent`](@ref) unions every cell extent in the block;
storage order does not imply adjacent polygon coordinates. Curved storage
providers must implement `blockextent(g, f, ir, jr)` with conservative bounds
covering every cell in the block.

### Types outside the family

A type without the macro gets none of these methods. [`islattice`](@ref) and
[`is_structured_quadrilateral_grid`](@ref) are `false` for it, and nothing reads its face hooks.

The transparent wrappers ([`GridAndTree`](@ref GridInterface.Trees.GridAndTree),
[`GridAndVertices`](@ref GridInterface.Vertices.GridAndVertices),
[`GridAndGeometry`](@ref GridInterface.Geometry.GridAndGeometry),
[`ChunkedGrid`](@ref GridInterface.Subsets.ChunkedGrid)) answer both traits and
every face hook from their parent. [`GridAndFaceMatrices`](@ref) does too, and
reads [`facevertex`](@ref) from the matrices it stores. A
[`Subset`](@ref GridInterface.Subsets.Subset) renumbers the cells, so it is not
a lattice and reaches the family through its parent.

```@docs
@lattice
@structured_quadrilateral
LATTICE_VERBS
STRUCTURED_VERBS
islattice
is_structured_quadrilateral_grid
```

## The functions behind the macros

```@docs
lattice_ncells
lattice_treeify
lattice_chunks
lattice_subtree
lattice_blockextent
structured_cell_boundary
structured_cell_corners
structured_cell_extent
structured_neighbors
structured_vertex_key
structured_vertex_cells
structured_has_analytic_location
structured_cellat
structured_blockextent
structured_facefan
```

## The face protocol

```@docs
nfaces
facesize
facevertex
faceindex
facecell
has_faceaxes
faceaxes
facecoords
faceperiod
facelocalindex
facecolumnmajor
facecross
facefan
blockextent
```

## Seams

```@docs
FaceSeams
seamcross
```

## Trees and tiles

A single storage face has a quadtree; several faces add a root over their
quadtrees. Each node is an index block of a face. Its
[`index_span`](@ref GridInterface.Trees.index_span) is a
[`LatticeBlock`](@ref GridInterface.Trees.LatticeBlock) when indices are column-major,
so [`subtree`](@ref GridInterface.Trees.subtree) prunes it exactly against a tile.
Tiles are lazy `Subset`s whose indices stay in their type ([`TileIndices`](@ref)).
A tile's extent and its tree nodes use [`blockextent`](@ref); the cost of computing
bounds depends on the provider's implementation.

```@docs
TopDownQuadtreeCursor
FaceRootTree
LeafEntries
block_indices
TileIndices
TileChunks
```

## Concrete grids

```@docs
CellBasedGrid
RegularGrid
ExplicitPolygonGrid
```

## Stored vertices

[`GridAndFaceMatrices`](@ref) stores the vertices of a structured quadrilateral
grid, each computed once. A consumer
that reads the cells many times wraps a grid whose polygons are expensive in
two lines:

```julia
has_expensive_cell_geometry(grid) && is_structured_quadrilateral_grid(grid) && (grid = GridAndFaceMatrices(grid))
has_expensive_cell_geometry(grid) && (grid = GridAndGeometry(grid))
```

The first line stores the vertices of a structured quadrilateral grid, which
serve its polygons, its extents and its tree at 24 bytes per cell on the
sphere. The second stores the polygons of any grid that is still expensive: a
grid at another level, or a structured quadrilateral grid that answers
[`cell_boundary`](@ref GridInterface.Geometry.cell_boundary) or
[`cell_geometry`](@ref GridInterface.Geometry.cell_geometry) itself.

```@docs
GridAndFaceMatrices
```

## Internals

```@docs
Corners
circle_from_four_corners
```
