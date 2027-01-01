```@meta
CurrentModule = GridInterface
```

# Defining a grid

This page shows how to make your own grid type work with GridInterface. You tell it
how many cells there are, which surface they lie on, and what each cell looks like.
It can then compute areas, find the cell at a point, list neighbours, build spatial
trees and take subsets, and packages such as
[ConservativeRegridding.jl](https://github.com/JuliaGeo/ConservativeRegridding.jl)
can regrid to and from your grid.

If your cells form rows and columns and share corners, as in a raster, a curvilinear
ocean grid or a cubed sphere, read [Structured grids](structured.md) instead. Such a
grid needs fewer methods and gets faster answers.

## The minimum

Your grid answers five questions, one method each:

| question | method |
|---|---|
| Is this type a grid? | [`isgrid`](@ref)`(::MyGrid) = true` |
| How many cells does it have? | [`ncells`](@ref)`(grid)` |
| Is it on the plane or on a sphere? | [`best_manifold`](@ref)`(grid)` returns `Planar()` or `Spherical(radius = r)` |
| What kind of shape do the cells have? | [`cellshape`](@ref)`(grid)` returns `ConvexCells()`, `SimpleCells()` or `GeneralCells()` |
| What is the outline of cell `i`? | [`cell_boundary`](@ref)`(grid, i)` returns its corners. For `GeneralCells()`, define [`cell_geometry`](@ref)`(grid, i)`, which returns a polygon, instead |

Your type does not need a particular supertype, so it can keep the one it has.

GridInterface works everything else out from these five methods, using the geometry
algorithms in GeometryOps. Load GeometryOps in your session, or make your package
depend on it. [Working without GeometryOps](#Working-without-GeometryOps) says what
to add if you cannot.

## A worked example

This grid covers the Earth with cells bounded by longitudes and latitudes. It stores
two vectors of cell edges, in degrees, and its manifold.

```@example defining
using GridInterface
import GeometryOps as GO

struct LonLatGrid{V<:AbstractVector{Float64}, M<:GO.Spherical}
    lon::V        # cell column a spans lon[a] to lon[a + 1]
    lat::V        # cell row b spans lat[b] to lat[b + 1]
    manifold::M   # the sphere the cells lie on
end
```

The first four methods are one line each. Every cell is convex, because its four
corners are joined by great circle arcs that never bend inwards.

```@example defining
GridInterface.isgrid(::LonLatGrid) = true
GridInterface.ncells(g::LonLatGrid) = (length(g.lon) - 1) * (length(g.lat) - 1)
GridInterface.best_manifold(g::LonLatGrid) = g.manifold
GridInterface.cellshape(::LonLatGrid) = ConvexCells()
```

The fifth turns a cell index into a column and a row, and returns the corners of that
cell. On a sphere the corners are points on the unit sphere, so the method converts
them from longitude and latitude.

```@example defining
function GridInterface.cell_boundary(g::LonLatGrid, i::Integer)
    ncolumns = length(g.lon) - 1
    a, b = mod1(i, ncolumns), fld1(i, ncolumns)   # column and row of cell i
    topoint = GO.UnitSphereFromGeographic()
    return GridInterface.SmallVector{4}((         # a vector of at most 4 points
        topoint((g.lon[a],     g.lat[b])),        # counter-clockwise,
        topoint((g.lon[a + 1], g.lat[b])),        # without repeating the first point
        topoint((g.lon[a + 1], g.lat[b + 1])),
        topoint((g.lon[a],     g.lat[b + 1])),
    ))
end
```

That is a complete grid. Make one with 10° cells on a sphere of the Earth's size:

```@example defining
g = LonLatGrid(-180.0:10.0:180.0, -90.0:10.0:90.0, GO.Spherical())
ncells(g)
```

Makie can plot its cells, here on a globe from GeoMakie:

```@example defining
using GLMakie, GeoMakie
cells = [cell_geometry(g, k) for k in 1:ncells(g)]
cells = GO.transform(GO.GeographicFromUnitSphere(), cells)   # back to longitude and latitude
poly(cells; strokewidth = 1, axis = (; type = GlobeAxis))
```

You defined no method for finding a point, but you can find the cell that contains one:

```@example defining
using GridInterface.Location, GridInterface.Neighbors, GridInterface.Geometry

p = GO.UnitSphereFromGeographic()((5.0, 45.0))   # longitude, latitude
i = cellat(g, p)
```

You can also ask which cells touch it, counter-clockwise:

```@example defining
neighbors(g, i)
```

Here are the cell and its neighbours:

```@example defining
near = [i; neighbors(g, i)]
poly(cells[near]; color = near .== i, strokewidth = 1)
```

Its area is in square metres, because the radius of `GO.Spherical()` is in metres:

```@example defining
cell_area(g, i)
```

The areas of all cells add up to the area of the sphere:

```@example defining
sum(cell_area(g, i) for i in 1:ncells(g)) / (4π * best_manifold(g).radius^2)
```

To find a point, GridInterface builds a spatial tree of the cells and searches it. It
does not store that tree, so each call to `cellat` or `neighbors` on this grid builds
it again. If you have many points, build the tree once and use the result in place of
the grid:

```@example defining
using GridInterface.Trees
with_tree = GridAndTree(g)
cellat(with_tree, p)
```

Julia's dot syntax treats an unknown type as a collection. To write
`cell_area.(g, 1:ncells(g))`, also define
`Base.broadcastable(g::LonLatGrid) = Ref(g)`.

GridInterface already has this grid, with faster methods, as
[`Structured.RegularGrid`](@ref GridInterface.Structured.RegularGrid).

## Cells are numbered `1:ncells(grid)`

The number of a cell is its *index*, and every function takes it. You choose the
order. It must stay the same for as long as the grid object exists, because data on
the grid is usually a vector in that order: `data[i]` belongs to cell `i`.

Your cells may also have names of their own, such as H3 cell numbers or HEALPix pixel
numbers. GridInterface calls such a name an *id*. If yours have none, there is nothing
to define. Otherwise see [Identity](#Identity).

## Choosing `cellshape`

`cellshape` is a promise about every cell in the grid. A stronger promise lets
GridInterface do more, or do it faster, so choose the first row that is true of all
your cells:

| value | every cell is | what you gain |
|---|---|---|
| [`ConvexCells`](@ref)`()` | one ring of points that never bends inwards, and on the sphere smaller than a hemisphere | all of the below, a faster containment test on the sphere, and use as the destination of a conservative regridding on the sphere |
| [`SimpleCells`](@ref)`()` | one ring of points, which may bend inwards | neighbours in counter-clockwise order, a choice between sharing an edge and sharing a corner, and numbered vertices |
| [`GeneralCells`](@ref)`()` | any polygon, with holes or several parts | areas, centroids, point location and region queries. Neighbours are the cells that touch, in no order |

The default is `GeneralCells()`. A grid that has `cell_boundary` must therefore
declare one of the other two. If you forget, you get an error that says so.

For `ConvexCells()` and `SimpleCells()`, [`cell_boundary`](@ref) returns the points of
the ring counter-clockwise, and does not repeat the first point at the end. Return a
vector whose maximum length is part of its type, such as a `GridInterface.SmallVector`
or an `SVector` from StaticArrays. Julia can then go through all the cells without
allocating memory, which a plain `Vector` prevents.

For `GeneralCells()`, [`cell_geometry`](@ref) returns any polygon or multipolygon that
[GeoInterface.jl](https://github.com/JuliaGeo/GeoInterface.jl) understands.

## Planar or spherical

On the plane, a point is an `(x, y)` tuple or any other point that GeoInterface
understands.

On a sphere, a point is a `UnitSphericalPoint`: the `x`, `y` and `z` coordinates of a
point on the unit sphere, whatever the radius of the manifold. Convert from degrees
with `GO.UnitSphereFromGeographic()((lon, lat))`. Passing a plain `(lon, lat)` tuple is
an error:

```@example defining
try # hide
cellat(g, (5.0, 45.0))
catch err # hide
showerror(stdout, err) # hide
end # hide
```

An *extent* is a simple shape that encloses a cell, which the spatial tree uses to rule
out most cells quickly. It is a box (`Extents.Extent`) on the plane, and a circle on the
sphere (`SphericalCap`, a centre and an angular radius) on a sphere.

## Every grid holds its manifold

Store the manifold in a field of your grid, and return that field from
`best_manifold`, as `LonLatGrid` does. The user who builds the grid then chooses the
units: areas are in the square of the radius' unit, and [`cellsize`](@ref) is in that
unit.

```@example defining
unit = LonLatGrid(g.lon, g.lat, GO.Spherical(radius = 1.0))
cell_area(unit, i)
```

The type of the field can say where your grid makes sense. `LonLatGrid` only accepts
`Spherical`, because longitudes and latitudes lie on a sphere. Use `GO.Planar` for a
grid that only works on the plane, and `GO.Manifold` for one that works on either.

## Working without GeometryOps

GeometryOps is a large dependency. If your package should work without it, define two
more methods:

- [`cell_extent`](@ref)`(grid, i)` returns an extent that encloses cell `i`.
- [`treeify`](@ref)`(grid, n::Integer)` returns a spatial tree of the cells. See
  [Writing a tree for your grid](@ref).

Areas, centroids, point location, region queries, neighbours and vertices are also
computed by GeometryOps. Without it, each one works only if you define it. A call that
needs GeometryOps throws a [`NoGeometryBackend`](@ref) error that names the method.
[Structured grids](structured.md) get extents, trees and neighbours without
GeometryOps.

Some grids know the extent of each cell but have no polygons. On the plane, a grid with
`cell_extent` and no geometry can still be used with `treeify`, [`subtree`](@ref) and
[`query_candidates`](@ref), but not with anything that reads a polygon, such as
[`query`](@ref). On the sphere the default tree reads the polygons, so such a grid also
defines `treeify(grid, n::Integer)`. `GridInterfaceConformance`, which
[checks your work](#Checking-your-work), needs the cell geometry.

## Optional methods

Everything below already works once you have defined the minimum. Define a method
yourself for one of two reasons:

- **You know a faster way.** A raster can find the cell at a point with two divisions
  instead of a search.
- **GridInterface cannot know the answer.** Only you can say that your cells cover the
  whole sphere, or that they have names.

| if your grid | see |
|---|---|
| has exact formulas for areas or extents, or cells with curved edges | [Geometry extras](#Geometry-extras) |
| has names for its cells | [Identity](#Identity) |
| is already arranged as a hierarchy, such as a quadtree | [Trees](#Trees) |
| can compute which cell a point is in | [Point location](#Point-location) |
| can compute which cells are next to each other | [Neighbours](#Neighbours) |
| numbers its vertices, or has cells that do not meet edge to edge | [Vertices and the dual](#Vertices-and-the-dual) |
| stores its data in blocks | [Subsets, chunks and wrappers](#Subsets,-chunks-and-wrappers) |
| is held inside another object, such as a field | [Objects that are not grids](#Objects-that-are-not-grids) |

One method can speed up others. The default tree is built from cell extents, for
example, so a fast `cell_extent` also gives you a faster tree. In this map, an arrow
from A to B means that the defaults in B are computed from A:

```@raw html
<figure class="gi-famgraph" style="margin: 1.5em 0;">
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 824 264" width="100%" style="display: block; max-width: 824px; height: auto; margin: 0 auto;" role="img" aria-label="Which defaults are computed from which methods. The minimum feeds Geometry extras. Geometry extras feeds Trees, and Vertices and the dual. Trees feeds Point location and Neighbours. Identity, and Subsets, chunks and wrappers, have no arrows.">
  <style>
    .gi-famgraph a:hover text, .gi-famgraph a:focus text { text-decoration: underline; }
  </style>
  <defs>
    <marker id="gi-famgraph-arrow" viewBox="0 0 10 10" refX="10" refY="5" markerWidth="9" markerHeight="9" markerUnits="userSpaceOnUse" orient="auto">
      <path d="M0 0 L10 5 L0 10 z" fill="currentColor" fill-opacity="0.75"/>
    </marker>
  </defs>

  <!-- edges: the target's default is computed from the source -->
  <g fill="none" stroke="currentColor" stroke-opacity="0.75" stroke-width="1.6" marker-end="url(#gi-famgraph-arrow)">
    <path d="M180 150 C203 150 203 102 225 102"/>  <!-- minimum -> Geometry extras -->
    <path d="M396 102 H431"/>                       <!-- Geometry extras -> Trees -->
    <path d="M311 78 V48 Q311 36 323 36 H643"/>    <!-- Geometry extras -> Vertices and the dual -->
    <path d="M602 102 H643"/>                       <!-- Trees -> Point location -->
    <path d="M602 114 C623 114 623 166 643 166"/>  <!-- Trees -> Neighbours -->
  </g>

  <!-- nodes -->
  <g fill="currentColor" fill-opacity="0.05" stroke="currentColor" stroke-opacity="0.5" stroke-width="1">
    <rect x="226" y="78"  width="170" height="48" rx="6"/>
    <rect x="226" y="206" width="170" height="48" rx="6"/>
    <rect x="432" y="78"  width="170" height="48" rx="6"/>
    <rect x="432" y="206" width="170" height="48" rx="6"/>
    <rect x="644" y="12"  width="170" height="48" rx="6"/>
    <rect x="644" y="78"  width="170" height="48" rx="6"/>
    <rect x="644" y="142" width="170" height="48" rx="6"/>
  </g>
  <rect x="10" y="130" width="170" height="72" rx="6" fill="currentColor" fill-opacity="0.1" stroke="currentColor" stroke-width="2.5"/>
  <text x="95" y="187" text-anchor="middle" font-size="14" fill="currentColor" fill-opacity="0.8">required</text>

  <g font-size="16" font-weight="600" text-anchor="middle">
    <a href="#The-minimum"><rect x="10" y="130" width="170" height="72" fill="currentColor" fill-opacity="0"/><text x="95" y="162" fill="currentColor">The minimum</text></a>
    <a href="#Geometry-extras"><rect x="226" y="78" width="170" height="48" fill="currentColor" fill-opacity="0"/><text x="311" y="107" fill="currentColor">Geometry extras</text></a>
    <a href="#Identity"><rect x="226" y="206" width="170" height="48" fill="currentColor" fill-opacity="0"/><text x="311" y="235" fill="currentColor">Identity</text></a>
    <a href="#Trees"><rect x="432" y="78" width="170" height="48" fill="currentColor" fill-opacity="0"/><text x="517" y="107" fill="currentColor">Trees</text></a>
    <a href="#Vertices-and-the-dual"><rect x="644" y="12" width="170" height="48" fill="currentColor" fill-opacity="0"/><text x="729" y="41" fill="currentColor">Vertices and the dual</text></a>
    <a href="#Point-location"><rect x="644" y="78" width="170" height="48" fill="currentColor" fill-opacity="0"/><text x="729" y="107" fill="currentColor">Point location</text></a>
    <a href="#Neighbours"><rect x="644" y="142" width="170" height="48" fill="currentColor" fill-opacity="0"/><text x="729" y="171" fill="currentColor">Neighbours</text></a>
    <a href="#Subsets,-chunks-and-wrappers"><rect x="432" y="206" width="170" height="48" fill="currentColor" fill-opacity="0"/><text x="517" y="225" fill="currentColor"><tspan x="517">Subsets, chunks</tspan><tspan x="517" dy="18">and wrappers</tspan></text></a>
  </g>
</svg>
<figcaption style="text-align: center; font-size: 0.9em; margin-top: 0.5em;">An arrow from A to B means that the defaults in B are computed from A. Each box links to its section.</figcaption>
</figure>
```

Each group is a submodule. `using GridInterface.Neighbors` brings its names into your
session. To add a method you do not need to know the submodule, because every name is
also available from GridInterface itself:

```julia
GridInterface.cell_area(g::MyGrid, i::Integer) = ...
```

Some functions begin with `has_analytic_`. They tell other packages that your grid
computes an answer directly, without a search. Return `true` only if you also define
the methods that do so.

### Geometry extras

These are in `GridInterface.Geometry`.

| method | define it when | otherwise |
|---|---|---|
| [`cell_area`](@ref)`(grid, i)` | you have a formula for the area | the area of the polygon |
| [`cell_centroid`](@ref)`(grid, i)` | you store or can compute the centres | on the plane, the centroid of the polygon, or another point inside it if the centroid falls outside. On the sphere, the normalised mean of the boundary points |
| [`cell_extent`](@ref)`(grid, i)` | you can enclose a cell without computing its corners | the box or circle around the boundary points |
| [`cell_boundary!`](@ref)`(buffer, grid, i)` | `cell_boundary` has to allocate, and you can write into an existing vector instead | copies `cell_boundary(grid, i)` into `buffer` |
| [`cellsize`](@ref)`(grid)` | you know a typical cell width | the square root of the mean area of up to 64 cells |
| [`isglobal`](@ref)`(grid)` | your cells cover the whole sphere | `false` |
| [`tessellation`](@ref)`(grid)` | your cells may overlap: return `Overlapping()` | `Tessellating()`, which promises that they do not |
| [`has_expensive_cell_geometry`](@ref)`(grid)` | each polygon takes real work to compute, such as a map projection: return `true` | `false`. Code that reads each polygon many times uses this to decide whether to [store them](@ref "Storing the polygons") |
| [`edgekind`](@ref)`(grid)` | the true edges are curves: return `CurvedEdges()` | `GeodesicEdges()`: straight lines on the plane, great circle arcs on the sphere |
| [`cell_corners`](@ref)`(grid, i)` | you declare `CurvedEdges()` | the boundary points, without repeats |

The last two go together. The edges of a HEALPix cell, for example, are neither straight
lines nor great circle arcs. Such a grid adds points along each edge in
`cell_boundary`, so that the polygon follows the curve. `cell_corners` then returns only
the true corners, and not the points that were added.

### Identity

These are in `GridInterface.Indices`.

An index depends on the grid: cell 7 of a global grid and cell 7 of a regional grid are
different places. An id always names the same cell. Define ids if your cells already
have names that users or other grids refer to.

| method | define it when | otherwise |
|---|---|---|
| [`cell_id`](@ref)`(grid, i)` | your cells have ids | returns `i` |
| [`localindex`](@ref)`(grid, id)` | you define `cell_id`. Returns the index of the cell, or `nothing` if it is not in this grid | compares `id` with every cell in turn, which is slow |
| [`cellidtypes`](@ref)`(grid)` | your cells have ids of more than one type. Returns a tuple, with the type that `cell_id` returns first | the type that `cell_id` returns |
| [`convertid`](@ref)`(T, grid, id)` | you list more than one type | an error |

Make your id type a subtype of [`AbstractCellID`](@ref). It should hold plain values,
with no references to other objects, and have an order (`isless`). Here `LonLatGrid`
names its cells by column and row:

```@example defining
struct ColumnRow <: GridInterface.AbstractCellID
    column::Int
    row::Int
end
Base.isless(a::ColumnRow, b::ColumnRow) = isless((a.row, a.column), (b.row, b.column))

function GridInterface.cell_id(g::LonLatGrid, i::Integer)
    1 <= i <= ncells(g) || throw(BoundsError(g, i))
    ncolumns = length(g.lon) - 1
    return ColumnRow(mod1(i, ncolumns), fld1(i, ncolumns))
end

function GridInterface.localindex(g::LonLatGrid, id::ColumnRow)
    ncolumns, nrows = length(g.lon) - 1, length(g.lat) - 1
    1 <= id.column <= ncolumns && 1 <= id.row <= nrows || return nothing
    return id.column + (id.row - 1) * ncolumns
end
```

You can go from index to id and back:

```@example defining
GridInterface.cell_id(g, 487)
```

```@example defining
GridInterface.localindex(g, ColumnRow(19, 14))
```

The functions that describe one cell (`cell_boundary`, `cell_geometry`, `cell_corners`,
`cell_centroid`, `cell_area` and `cell_extent`) now accept an id as well:

```@example defining
cell_area(g, ColumnRow(19, 14))
```

If your id type already has another supertype, define
`GridInterface.iscellid(::MyID) = true`, and add the methods that take an id yourself.

### Trees

These are in `GridInterface.Trees`.

A spatial tree groups nearby cells so that a search can skip most of them. The default
is an [R-tree](https://en.wikipedia.org/wiki/R-tree), which has to sort all the cells.
If your grid is already a hierarchy, you can return a tree that needs no building.
[Trees and restriction](trees.md) explains how.

| method | define it when | otherwise |
|---|---|---|
| [`treeify`](@ref)`(grid, n::Integer)` | you have a tree of your own. `n` is the number of cells to aim for in each leaf | an R-tree |
| [`leaf_capacity`](@ref)`(grid, hint)` | your tree works best with other leaf sizes | 4, 8 or 1, depending on what the tree is for |
| [`index_span`](@ref)`(node)` | you define `treeify`, and can tell which cell indices are below a node | `nothing`: a search limited to some of the cells has to open every node |

### Point location

`cell_contains` is in `GridInterface.Geometry`, and the other two are in
`GridInterface.Location`.

| method | define it when | otherwise |
|---|---|---|
| [`cellat`](@ref)`(grid, p)` | you can compute which cell holds a point. Returns `nothing` if none does | searches the tree, then tests each candidate with `cell_contains` |
| [`has_analytic_location`](@ref)`(grid)` | you define `cellat`: return `true` | `false` |
| [`cell_contains`](@ref)`(grid, i, p)` | you have a faster test | tests the point against the polygon, where a point on the edge counts as inside |

Your `cellat` has to agree with `cell_contains`, also close to an edge. This is easy to
get wrong on a sphere. The corners of a `LonLatGrid` cell are joined by great circle
arcs, which do not follow the parallels, so rounding the latitude sometimes gives the
cell next door.

You do not need to define [`cellsat`](@ref) or [`query`](@ref), which use the tree and
the polygons.

### Neighbours

These are in `GridInterface.Neighbors`.

By default, GridInterface finds neighbours by comparing the outlines of nearby cells.
That works for any polygons, but it needs a tree and is slow for a whole grid. If the
neighbours follow from your numbering, define `neighbors`.

| method | define it when | otherwise |
|---|---|---|
| [`neighbors`](@ref)`(grid, i; connectivity)` | you can compute the neighbours. `connectivity` is `Vertex()` for cells that share a corner or `Edge()` for cells that share an edge | compares outlines |
| [`has_analytic_neighbors`](@ref)`(grid)` | you define `neighbors`: return `true` | `false`. Code that visits the grid many times may then store the neighbours first |
| [`winding`](@ref)`(grid, connectivity)` | your `neighbors` returns them in a fixed order, such as `CounterClockwise()` | `Unordered()` if you define `neighbors`. `CounterClockwise()` if you do not, and the cells are single rings that do not overlap |
| [`maxneighbors`](@ref)`(grid, connectivity)` | you know the largest number of neighbours a cell can have, so that callers can reserve space | `nothing`: unknown |
| [`maxring`](@ref)`(grid, k, connectivity)` | you know how many cells can be exactly `k` steps away, such as `6k` for hexagons | `nothing` for `k` above 1 |
| [`halo`](@ref), [`border`](@ref), [`interior`](@ref)`(grid, indices)` | you can find the edge of a region without visiting every cell in it | calls `neighbors` on the cells of the region |

`neighbors(grid, i, k)`, which returns all cells within `k` steps, uses your
`neighbors(grid, i)`.

### Vertices and the dual

These are in `GridInterface.Vertices`.

A vertex is a point where cells meet. Vertices are useful for data that lives on
corners, and for the *dual* grid, which has one cell around each vertex. They are only
well defined if each cell is a single ring and the cells meet edge to edge.

| method | define it when | otherwise |
|---|---|---|
| [`conformity`](@ref)`(grid)` | a corner of one cell can lie in the middle of another cell's edge, as where coarse and fine cells meet: return `NonConforming()` | `Conforming()` if the cells are single rings that do not overlap |
| [`has_analytic_vertices`](@ref)`(grid)` | you define the two methods below: return `true` | `false`: GridInterface compares the corners of all cells, and builds a table |
| [`vertex_key`](@ref)`(grid, i, k)` | you can name the vertex at corner `k` of cell `i`. The name is a [`VertexKey`](@ref) | read from the table |
| [`vertex_cells`](@ref)`(grid, key)` | you can list the cells around that vertex | read from the table |
| [`has_analytic_vertex_numbering`](@ref)`(grid)` | you also number the vertices from 1 to `nvertices(grid)`. Its docstring lists the methods to define | `false`: the numbers are derived from the keys or the table |

### Subsets, chunks and wrappers

These are in `GridInterface.Subsets`, except for `gridrelation`, `parentindices`,
`cell_id` and `localindex`, which are in `GridInterface.Indices`.

Large datasets are often stored in blocks, such as the tiles of a raster or the chunks
of a Zarr array. If you tell GridInterface about them, other packages can work on one
block at a time.

| method | define it when | otherwise |
|---|---|---|
| [`chunks`](@ref)`(grid)` | your data is stored in blocks. Returns a vector of subsets that together hold each cell once. [`grid_extent`](@ref) of each has to be cheap | `nothing` |
| [`chunkat`](@ref)`(grid, i)` | you can compute which block holds cell `i` | looks in each block |
| [`subset`](@ref)`(grid, indices)` | you have your own type for a part of the grid | a [`Subset`](@ref), which looks everything up in the full grid |

Your own subset type is a grid too, so it needs the minimum. In addition, define
[`gridrelation`](@ref)`(s) = ParentGrid()`, `Base.parent(s)`, `cell_id` and
`localindex`. GridInterface then finds the indices in the full grid from the ids.

A *wrapper* holds a grid together with something that is slow to compute, and is used in
place of the grid. You have seen [`GridAndTree`](@ref), which stores the tree.
Wrappers are for the users of your grid, so you do not have to define anything for
them. [Wrapper forwarding](@ref) lists them all.

### Objects that are not grids

Your package may have objects that contain a grid, such as a field with values on it.
Define [`gridify`](@ref) to return the grid, and your users can pass the object to
packages that expect one:

```julia
GridInterface.gridify(field::MyField) = field.grid
```

`gridify` is also the place to convert a grid type that you cannot add methods to. A
package that accepts grids calls `gridify` on each input. It returns a grid unchanged,
and throws an error for anything it does not know.

## Checking your work

The `GridInterfaceConformance` package, in `lib/GridInterfaceConformance` of this
repository, tests whether your methods agree with each other. It checks, for example,
that `cellat` at the centroid of a cell returns that cell, that neighbours are mutual,
and that the areas of a global grid add up to the area of the sphere.

```julia
using GridInterfaceConformance

report = check_grid(g; name = "LonLatGrid")
print_report(report)
```

For the grid on this page, the report begins like this:

```text
== LonLatGrid ==  (seed 20260813)
  identity=pass  tree=pass  geometry=pass  location=pass  neighbors=pass  dual=pass  subsets=pass  performance=pass
```

The rest of the report explains each failure, lists the functions that used
GridInterface's defaults, and gives some measurements. Parts that your grid does not
support are marked `skip`. A grid that returns `true` from a `has_analytic_` function
without defining the methods fails.

In your package's tests, use `test_grid`, which runs the same checks as a `@testset`:

```julia
test_grid(g; name = "LonLatGrid")
```

The cells and points to check are chosen at random from a fixed seed, so a failure
happens again when you run the tests again.
