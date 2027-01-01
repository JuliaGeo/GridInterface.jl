```@meta
CurrentModule = GridInterface
```

# Trees and restriction

To find which of a million cells contains a point, you do not want to test every cell.
A *spatial tree* groups cells that are close together, and groups those groups again. Each
group, or *node*, has an extent that encloses all of its cells. If the extent of a node does not
contain your point, none of its cells do, and the search skips them all. The smallest
groups, which hold the cells themselves, are called *leaves*.

GridInterface builds and searches trees for you in [`cellat`](@ref), [`query`](@ref) and
[`neighbors`](@ref). Read this page if you want to:

- make repeated searches faster, by [keeping the tree](#Keeping-a-tree);
- [search a tree yourself](#Searching-a-tree-yourself);
- [limit a tree to some of the cells](#A-tree-of-some-of-the-cells), which this package
  calls *restriction*;
- [write a tree for your grid](#Writing-a-tree-for-your-grid).

## Keeping a tree

GridInterface does not store trees behind your back. For a grid of arbitrary polygons, each
call to `cellat` therefore builds the tree again. Here are 500 by 200 squares, stored as a
vector of polygons:

```@example trees
using GridInterface
using GridInterface.Trees, GridInterface.Location, GridInterface.Geometry
import GeometryOps as GO

squares = Structured.RegularGrid(GO.Planar(), 0.0:500.0, 0.0:200.0)
polygons = PolygonVectorGrid(GO.Planar(), [cell_geometry(squares, i) for i in 1:ncells(squares)])
```

[`GridAndTree`](@ref) builds the tree once and keeps it together with the grid. Use the
result in place of the grid:

```@example trees
with_tree = GridAndTree(polygons)
cellat(with_tree, (1.5, 1.5))
```

Compare the time, in seconds, that one search takes without and with the stored tree:

```@example trees
cellat(polygons, (1.5, 1.5)) # hide
@elapsed cellat(polygons, (1.5, 1.5))
```

```@example trees
@elapsed cellat(with_tree, (1.5, 1.5))
```

[Structured grids](structured.md) do not need this. Their tree follows from the rows and
columns, and takes no time to build.

## Getting a tree

[`treeify`](@ref) returns the tree of a grid. What you get depends on the grid. A structured
grid has a quadtree, which splits the rows and columns in half again and again:

```@example trees
treeify(squares)
```

Here are the extents of the nodes one level below the top in orange, and two levels below in blue:

```@example trees
using GridInterface: STI
using GLMakie
children = collect(STI.getchild(treeify(squares)))
grandchildren = collect(Iterators.flatmap(STI.getchild, children))
fig, ax, plt = lines(GO.extent_to_polygon.(STI.node_extent.(grandchildren)))
lines!(GO.extent_to_polygon.(STI.node_extent.(children)))
fig
```

A grid without a tree of its own gets an [R-tree](https://en.wikipedia.org/wiki/R-tree),
which sorts the cells by location:

```@example trees
treeify(polygons)
```

The best number of cells in a leaf depends on what you do with the tree. You can say what it
is for, or give the number:

| call | use it for | cells in a leaf |
|---|---|---|
| `treeify(grid)` | a bit of everything | 4 |
| `treeify(grid, ForQueries())` | finding points and regions | as few as possible |
| `treeify(grid, ForSweeps())` | comparing all cells of two grids, as in regridding | 8 |
| `treeify(grid, 20)` | your own choice | about 20 |

A grid can choose other numbers for the first three. Structured grids use 4 for queries and
16 for sweeps.

## Searching a tree yourself

The trees follow
[SpatialTreeInterface](https://github.com/JuliaGeo/GeometryOps.jl/tree/main/SpatialTreeInterface),
a small package that defines how to walk through any spatial tree. It is available as
`GridInterface.STI`. This lists the cells whose extent overlaps a box:

```@example trees
using GridInterface: STI, Extents
STI.query(treeify(squares), Extents.Extent(X = (1.2, 1.8), Y = (0.5, 2.5)))
```

The result contains cell indices. A tree only compares extents, which are boxes on the plane
and circles on a sphere, so it may return cells that come close to your box without touching
it. Use [`query`](@ref) if you need an exact answer.

[`GridAndTree`](@ref) is also how you pass a tree to other packages. They ask the tree which
cells are near each other, and the grid for everything about those cells.

## A tree of some of the cells

If you work on one part of a grid at a time, such as one tile of a large raster, you want a
search that ignores all other cells. [`subtree`](@ref) returns one. It takes the indices of the
cells, in increasing order:

```@example trees
part = subtree(squares, 501:1000)   # the second row
STI.query(part, Extents.Extent(X = (1.2, 1.8), Y = (0.5, 2.5)))
```

Of the three cells found before, only the one in the second row is left. The tree still uses
the indices of the full grid.

If you have a [`Subset`](@ref), you can choose which indices you get. `treeify(s)` returns the
indices of the subset, which start at 1, and `subtree(grid, s)` those of the full grid:

```@example trees
using GridInterface.Subsets
row = subset(squares, 501:1000)
STI.query(treeify(row), Extents.Extent(X = (1.2, 1.8), Y = (0.5, 2.5)))
```

`subtree` does not build a new tree if the grid has one of its own. It uses that tree, skips
the nodes that hold none of your cells, and starts at the smallest node that holds all
of them. For a grid without its own tree, it builds an R-tree of only your cells.

## Writing a tree for your grid

If your grid is already a hierarchy, it can describe its own tree, and searches do not
have to build one. Discrete global grids are an example, since each coarse cell contains a
group of finer ones.

Define a type for a node of the tree, and the functions of SpatialTreeInterface for it:

| method | what it returns |
|---|---|
| `STI.isspatialtree(::Type{<:MyNode}) = true` | declares that this is a tree |
| `STI.isleaf(node)` | whether the node holds cells, and not other nodes |
| `STI.nchild(node)` and `STI.getchild(node, k)` | the number of nodes directly below, and the `k`-th of them |
| `STI.child_indices_extents(node)` | for a leaf, its cells as pairs of index and extent |
| `STI.node_extent(node)` | an extent that encloses all cells below the node |

Every cell index must appear in exactly one leaf. Then return the top node from `treeify`:

```julia
GridInterface.treeify(grid::MyGrid, n::Integer) = MyNode(...)   # about n cells in a leaf
```

Write `n::Integer` here, and not `n::Int`. `subtree` calls this method with an integer type of
its own, and with `n::Int` you get an error that tells you to change it.

Three more methods are optional:

- [`leaf_capacity`](@ref)`(grid, ForQueries())`, and the same for `ForSweeps()` and
  `Balanced()`, set the numbers of cells in the table above.
- `STI.node_extent_is_expensive(::Type{<:MyNode}) = true` says that `node_extent` has to
  compute the extent. Searches then avoid asking for it twice.
- [`index_span`](@ref)`(node)` makes `subtree` fast. It tells which cell indices can be below a
  node, so that `subtree` can skip the node if it needs none of them.

`index_span` may return too many indices, which only costs time, but it must never leave one
out. Return one of these:

| return value | when to use it |
|---|---|
| a range, such as `101:200` | the cells below the node are numbered consecutively |
| a [`LatticeBlock`](@ref) | they are a rectangle in a matrix, so that each column is a separate run of numbers |
| a type of your own | neither fits. Define [`span_range`](@ref), and [`span_mayhold`](@ref) if you can be more precise than a range |
| `nothing`, the default | you cannot tell |

`GridInterfaceConformance` checks your tree, including `subtree`. See
[Checking your work](@ref).
