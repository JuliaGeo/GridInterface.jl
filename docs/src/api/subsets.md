```@meta
CurrentModule = GridInterface
```

# Subsets

```@docs
Subsets
```

A subset is a grid that remembers its parent; a chunking is a declared partition into subsets, each with a cheap covering extent.

```@docs
Subset
subset
union
grow
subset_extent
chunks
chunkat
ChunkedGrid
mockchunks
```

A subset's indices are strictly ascending. An index vector type of your own
that is ascending by construction says so, and the constructor skips its scan:

```@docs
is_strictly_ascending
```
