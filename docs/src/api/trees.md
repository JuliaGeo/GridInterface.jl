```@meta
CurrentModule = GridInterface
```

# Trees

A spatial tree groups nearby cells, so that a search can skip most of them. You need these functions
if you search the same grid many times, if you write your own search, or if your grid has a tree of
its own. [Trees and restriction](../trees.md) explains them with examples.

## Using a tree

```@docs
Trees
treeify
GridAndTree
subtree
grid_extent
LeafHint
Balanced
ForSweeps
ForQueries
```

## Defining a tree

You need these if you return a tree of your own from `treeify`. The `span_` functions are only for
trees whose cell indices do not fit a range or a [`LatticeBlock`](@ref).

```@docs
leaf_capacity
index_span
LatticeBlock
span_range
span_mayhold
span_inside
split_weight
subtree_indices
```

## Internals

`subtree` uses these to limit the tree of a grid to some of its cells.

```@docs
MaskedCursor
Trees.SubtreeCapacity
Trees.own_tree
```
