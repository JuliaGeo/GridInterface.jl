```@meta
CurrentModule = GridInterface
```

# Defining a grid

To make your grid type work with GridInterface you declare it a grid and define
four methods: how many cells it has, what manifold it lives on, what shape its
cells are, and the geometry of one cell. With GeometryOps loaded that is enough for the rest of
the package (areas, point location, neighbours, spatial trees, subsets,
regridding) to work on your grid. Everything else on this page is optional: a
family of methods you write when you want something faster, or something the
defaults cannot work out.

## Cells are numbered `1:ncells(grid)`

Every function in GridInterface names a cell by its **index**, an `Int` in
`1:ncells(grid)`. You choose the order; it must not change for the lifetime of
the grid object. Data attached to the grid is a vector in the same order.

The words used throughout these pages:

| word | meaning |
|---|---|
| index | an `Int` slot in `1:ncells(grid)` |
| id | an identifier your grid already has for a cell (an H3 index, a HEALPix pixel number, a `(face, i, j)` triple); [`cell_id`](@ref)`(grid, i)` returns it, and defaults to `i` |
| local index | [`localindex`](@ref)`(grid, id)`: the index of the cell with that id in this grid, or `nothing` |
| global index | [`globalindex`](@ref)`(grid, id)`: for a subset, the index in the complete grid it was cut from |

A grid with no id scheme of its own needs none of this: its cells are named by
index and ids are indices.

Functions that answer yes or no have one of two names. `isx` is a property of
the thing itself (`isgrid`, `iscellid`, `isglobal`). Everything else is
`has_x`, with underscores between the words (`has_analytic_location`,
`has_expensive_cell_geometry`, `has_faceaxes`).

## The minimum

With GeometryOps loaded (`import GeometryOps` in the session; loading
ConservativeRegridding does it too), define:

1. [`isgrid`](@ref)`(::MyGrid) = true`. There is no supertype to subtype, so the
   type keeps whatever supertype it has elsewhere.
2. [`ncells`](@ref)`(grid)`: the number of cells, in O(1).
3. [`best_manifold`](@ref)`(grid)`: `Planar()` or `Spherical(radius = r)`,
   returned from a field of the grid (see below).
4. [`cellshape`](@ref)`(grid)`: `ConvexCells()`, `SimpleCells()` or
   `GeneralCells()` (the default, so only a grid with general cells may skip it).
5. The geometry of cell `i`: [`cell_boundary`](@ref)`(grid, i)` for `ConvexCells`
   and `SimpleCells`, or [`cell_geometry`](@ref)`(grid, i)` for `GeneralCells`.

Without GeometryOps (a standalone grid that does not want the dependency),
define the same and also:

- [`cell_extent`](@ref)`(grid, i)`: an `Extents.Extent` box on the plane, a
  `SphericalCap` on the sphere, containing the cell.
- [`treeify`](@ref)`(grid, n::Integer)`: a SpatialTreeInterface tree whose
  leaves emit each cell index once (see [Trees and restriction](trees.md)).

The generic `cell_extent` and `treeify` need GeometryOps and throw
[`NoGeometryBackend`](@ref) without it. So do the other generic fallbacks
(`cell_area`, `cell_centroid`, `cell_contains`, `cellat`, `neighbors`, `query`,
the vertex verbs): a standalone grid gets each of those only by defining it.
A `Structured` lattice grid gets `treeify` without GeometryOps (see
[The shortcut for lattice grids](#The-shortcut-for-lattice-grids)).

### Choosing `cellshape`

`cellshape` is required in practice. Its default is `GeneralCells()`, under
which `cell_boundary` is refused, so a grid whose cells are single rings must
declare which kind. Declare the strongest value that is true of every cell:

| value | what you promise | what you define | what it buys |
|---|---|---|---|
| [`ConvexCells`](@ref)`()` | every cell is one convex ring, inside an open hemisphere on the sphere | `cell_boundary` | everything `SimpleCells` gives, plus faster containment tests on the sphere; ConservativeRegridding's spherical engine needs it on the destination grid |
| [`SimpleCells`](@ref)`()` | every cell is one ring without holes, possibly concave | `cell_boundary` | corners, vertices and the dual grid; geometric neighbours ordered counter-clockwise, with edge and vertex adjacency told apart |
| [`GeneralCells`](@ref)`()` | cells may have holes or several parts | `cell_geometry` | areas, centroids, extents, containment and queries; neighbours are the cells that touch, unordered; no vertices or dual |

`cell_boundary(grid, i)` returns the exterior ring of cell `i`:
counter-clockwise, **unclosed** (the first point is not repeated at the end),
with points on the manifold. Return a small fixed-size vector (`SmallVector`,
available as `GridInterface.SmallVector`, or an `SVector`) rather than a `Vector`:
sweeps over the grid then allocate nothing, which the conformance suite checks. `cell_geometry` is then derived from it.
`cell_geometry(grid, i)` returns any GeoInterface polygon or multipolygon.

### Planar or spherical

On `Planar()` a point is anything GeoInterface reads as a point, such as an
`(x, y)` tuple. On `Spherical(radius = r)` every point is a
`UnitSphericalPoint` and every extent a `SphericalCap`; GridInterface refuses
other types up front. Convert longitude and latitude with GeometryOps'
`UnitSphereFromGeographic()((lon, lat))`. Areas are in units of
`r²`, so the cells of a global grid sum to `4πr²`.

A grid that defines only `cell_extent` and no cell geometry still gets a tree,
`subtree` and candidate queries, but nothing that reads a polygon.

## Every grid holds its manifold

Every grid instance stores its manifold in a field, and `best_manifold(grid)`
returns that field. The manifold is never assumed from the grid's type.
Lengths and `cellsize` are in the unit of the manifold's radius, and areas in
the square of that unit. To work in other units, build the grid on another
manifold.

The type of the field says where the grid makes sense. A grid defined by
longitudes and latitudes takes `manifold::M` with `M<:Spherical`; a grid that
only works in the plane takes `manifold::Planar`; a grid that works on either
takes any `Manifold`.

## A worked example

A global longitude/latitude grid stored as two vectors of vertex coordinates,
with the declaration, the four required methods and nothing else:

```julia
using GridInterface
using GridInterface: SmallVector
import GridInterface: isgrid, ncells, best_manifold, cellshape, cell_boundary
import GeometryOps as GO

# Cell (a, b) spans lon[a]..lon[a+1] and lat[b]..lat[b+1], in degrees.
# Cell indices run with longitude fastest.
# Longitudes and latitudes only mean something on a sphere, so the manifold
# is restricted to `Spherical`. The default is `Spherical()` as GeometryOpsCore
# constructs it.
struct LonLatGrid{R<:AbstractVector{Float64},M<:GO.Spherical}
    lon::R
    lat::R
    manifold::M
end
LonLatGrid(lon, lat) = LonLatGrid(lon, lat, GO.Spherical())

isgrid(::LonLatGrid) = true
ncells(g::LonLatGrid) = (length(g.lon) - 1) * (length(g.lat) - 1)
best_manifold(g::LonLatGrid) = g.manifold
cellshape(::LonLatGrid) = ConvexCells()

function cell_boundary(g::LonLatGrid, i::Integer)
    ni = length(g.lon) - 1
    a, b = mod1(i, ni), fld1(i, ni)
    p = GO.UnitSphereFromGeographic()
    return SmallVector{4}((p((g.lon[a], g.lat[b])), p((g.lon[a+1], g.lat[b])),
                           p((g.lon[a+1], g.lat[b+1])), p((g.lon[a], g.lat[b+1]))))
end
```

Everything else now works:

```julia
using GridInterface.Geometry, GridInterface.Location, GridInterface.Neighbors

lon, lat = range(-180.0, 180.0; length = 37), range(-90.0, 90.0; length = 19)  # 10° cells
g = LonLatGrid(lon, lat)                     # on `GO.Spherical()`
r = best_manifold(g).radius

ncells(g)                                    # 648
sum(cell_area(g, i) for i in 1:ncells(g))    # 4π r², to within rounding

u = LonLatGrid(lon, lat, GO.Spherical(radius = 1.0))   # another manifold, other units
sum(cell_area(u, i) for i in 1:ncells(u))    # 4π, to within rounding

p = GO.UnitSphereFromGeographic()((5.0, 45.0))
i = cellat(g, p)                             # 487
neighbors(g, i)                              # [451, 452, 488, 524, 523, 522, 486, 450]
```

`cell_area` comes from GeometryOps, `cellat` and `neighbors` from an R-tree over
the cell extents, and the neighbours are ordered counter-clockwise because the
grid declared single-ring cells. This grid passes every family of the
conformance suite (see [Checking your work](#Checking-your-work)).

The generic `cellat` and `neighbors` build that R-tree on every call. To locate
many points, build it once and pass the pair wherever the grid is accepted:

```julia
gt = GridInterface.GridAndTree(g)
cellat(gt, p)     # descends the stored tree
```

A grid is an ordinary value, so broadcasting iterates it. To write
`cell_area.(g, 1:ncells(g))`, also define
`Base.broadcastable(g::LonLatGrid) = Ref(g)`, or pass `Ref(g)`.

This particular grid is also available ready-made, with analytic point location
and neighbours, as `Structured.RegularGrid(GO.Spherical(radius = 1.0), lon, lat)`.

## Optional families

Everything beyond the minimum has a working default, and the families build on
each other as the map shows; each box links to its section below. A solid arrow
means define the source first; a dashed arrow means the target's default is
computed from the source, so the target works without you writing anything,
gets faster when you define the source (a closed-form `cell_extent` speeds up
the default tree), and stops needing it once you define the target yourself (an
analytic `cellat` needs no tree).

Each family is a submodule of GridInterface that exports its own names:
`using GridInterface` brings in only the minimum and the submodule names,
`using GridInterface.Neighbors` adds the neighbour functions, and so on. Every
name is also reachable as `GridInterface.name`, which is how you extend it
(`GridInterface.neighbors(g::MyGrid, i::Integer; connectivity = Vertex()) = ...`)
without naming its family.

Hierarchical, multi-level grid systems are provided by
[DiscreteGlobalGrids](https://github.com/JuliaGeo/DiscreteGlobalGrids.jl).

```@raw html
<figure class="gi-famgraph" style="margin: 1.5em 0;">
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 824 300" width="100%" style="display: block; max-width: 824px; height: auto; margin: 0 auto;" role="img" aria-label="How the optional families depend on the minimum and on each other. The minimum is required. Solid arrows, define the source first: the minimum before Identity. Dashed arrows, the target's default is computed from the source: the minimum feeds Geometry extras; Geometry extras feeds Trees and Vertices and the dual; Trees feeds Point location and Neighbours. Subsets, chunks and wrappers has no arrows.">
  <style>
    .gi-famgraph a:hover text, .gi-famgraph a:focus text { text-decoration: underline; }
  </style>
  <defs>
    <marker id="gi-famgraph-solid" viewBox="0 0 10 10" refX="10" refY="5" markerWidth="9" markerHeight="9" markerUnits="userSpaceOnUse" orient="auto">
      <path d="M0 0 L10 5 L0 10 z" fill="currentColor"/>
    </marker>
    <marker id="gi-famgraph-dashed" viewBox="0 0 10 10" refX="10" refY="5" markerWidth="9" markerHeight="9" markerUnits="userSpaceOnUse" orient="auto">
      <path d="M0 0 L10 5 L0 10 z" fill="currentColor" fill-opacity="0.75"/>
    </marker>
  </defs>

  <!-- edges: solid = define the source first -->
  <g fill="none" stroke="currentColor" stroke-width="1.6" marker-end="url(#gi-famgraph-solid)">
    <path d="M180 182 C203 182 203 230 225 230"/>  <!-- minimum -> Identity -->
  </g>
  <!-- edges: dashed = the target's default is computed from the source -->
  <g fill="none" stroke="currentColor" stroke-opacity="0.75" stroke-width="1.6" stroke-dasharray="5 4" marker-end="url(#gi-famgraph-dashed)">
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

  <!-- legend -->
  <g font-size="14" fill="currentColor">
    <line x1="10" y1="281" x2="52" y2="281" stroke="currentColor" stroke-width="1.6" marker-end="url(#gi-famgraph-solid)"/>
    <text x="60" y="285.5">define the source first</text>
    <line x1="250" y1="281" x2="292" y2="281" stroke="currentColor" stroke-opacity="0.75" stroke-width="1.6" stroke-dasharray="5 4" marker-end="url(#gi-famgraph-dashed)"/>
    <text x="300" y="285.5">the target's default is computed from the source</text>
  </g>
</svg>
<figcaption style="text-align: center; font-size: 0.9em; margin-top: 0.5em;">The minimum and the optional families: solid arrows are prerequisites, dashed arrows are defaults computed from another family.</figcaption>
</figure>
```

Each method below carries one of four tags:

| tag | meaning |
|---|---|
| Required | the grid does not work without it |
| If you opt in | needed only for the capability the family adds |
| Accelerates | a faster replacement for a default that already works |
| Declares | a trait telling consumers that a property holds or a fast path exists; declaring a fast path without defining it is a conformance failure |

### Geometry extras

These live in `GridInterface.Geometry`.

Opt in when you already know an answer the defaults would compute from the
polygon (an exact area, a closed-form extent), or when your boundary is an
approximation of curved edges.

| method | tag | if you leave it out |
|---|---|---|
| [`cell_area`](@ref)`(grid, i)` | Accelerates | computed by GeometryOps from the polygon, in units of `radius²` |
| [`cell_centroid`](@ref)`(grid, i)` | Accelerates | computed from the polygon: the area centroid (or a point on the surface) on the plane, the normalised mean of the boundary points on the sphere |
| [`cell_extent`](@ref)`(grid, i)` | Accelerates (Required standalone) | the box or cap around the boundary points |
| [`cell_boundary!`](@ref)`(buf, grid, i)` | Accelerates | copies `cell_boundary(grid, i)` into `buf` |
| [`cellsize`](@ref)`(grid)` | Accelerates | the square root of the mean area of up to 64 sampled cells |
| [`edgekind`](@ref)`(grid)` | Declares | `GeodesicEdges()`: boundary points joined by geodesics are the exact cell |
| [`cell_corners`](@ref)`(grid, i)` | If you opt in | the boundary with repeated points removed; a grid declaring [`CurvedEdges`](@ref) defines it to return the true corners without the densification points |
| [`has_expensive_cell_geometry`](@ref)`(grid)` | Declares | `false`: consumers read the polygon each time; when `true` they may wrap the grid in [`GridAndFaceMatrices`](@ref GridInterface.Structured.GridAndFaceMatrices) (structured) or [`GridAndGeometry`](@ref) |
| [`isglobal`](@ref)`(grid)` | Declares | `false`: the grid is not assumed to cover the sphere |
| [`tessellation`](@ref)`(grid)` | Declares | `Tessellating()`; declare `Overlapping()` if cells may overlap |

### Identity

These live in `GridInterface.Indices`.

Opt in when your cells already have names that users or other grids refer to.

| method | tag | if you leave it out |
|---|---|---|
| [`cell_id`](@ref)`(grid, i)` | If you opt in | returns `i` |
| [`localindex`](@ref)`(grid, id)` | Accelerates | a linear scan over every cell; any grid with ids should define it (the conformance suite measures it) |
| [`cellidtypes`](@ref)`(grid)` | If you opt in | the type `cell_id(grid, 1)` returns; list several when the grid names cells in several schemes, canonical first |
| [`convertid`](@ref)`(T, grid, id)` | If you opt in | refuses every scheme but the id's own; define it when you list several schemes |

An id type subtypes [`AbstractCellID`](@ref): isbits, with `isless`, `==` and
`hash` agreeing. Then every geometry function also accepts the id in place of
the index. An id type that already has another supertype adds
`GridInterface.iscellid(::MyId) = true` and defines the id forms it needs
(`cell_boundary(grid, id)`, ...) itself.

### Trees

These live in `GridInterface.Trees`.

Opt in when your grid has spatial structure of its own (a quadtree, a
lattice) that gives a tree cheaply. The default R-tree costs O(n log n) to
build and is rebuilt by every call that needs it unless the caller holds it in
a [`GridAndTree`](@ref).

| method | tag | if you leave it out |
|---|---|---|
| [`treeify`](@ref)`(grid, n::Integer)` | Accelerates (Required standalone) | an STR R-tree with `n` entries per node, over the `cell_extent` boxes on the plane and the cells' polygon boxes on the sphere |
| [`leaf_capacity`](@ref)`(grid, hint)` | Accelerates | 4 cells per leaf for `Balanced()`, 8 for `ForSweeps()`, 1 for `ForQueries()` |
| [`index_span`](@ref)`(node)`, on your node type | Accelerates | `nothing`: [`subtree`](@ref) cannot skip a node by its index range and visits it |

Type the leaf size as `n::Integer`, not `n::Int`: `subtree` passes a special
integer type through `treeify`, and a method typed `n::Int` makes that call
throw an `ArgumentError` that says so. The tree's leaves must emit every cell
index exactly once.

### Point location

These live in `GridInterface.Location`, except `cell_contains`, which is in `GridInterface.Geometry`.

Opt in when you can find the cell containing a point by arithmetic (a raster's
index computation, a DGGS inverse projection). Region queries
([`query`](@ref), [`cellsat`](@ref)) are not defined by the grid: they come from
the tree and the containment test.

| method | tag | if you leave it out |
|---|---|---|
| [`cellat`](@ref)`(grid, p)` | Accelerates | descends the tree by extent and tests each candidate with `cell_contains`; returns the lowest containing index |
| [`has_analytic_location`](@ref)`(grid)` | Declares | `false`; declare `true` only together with your own `cellat` |
| [`cell_contains`](@ref)`(grid, i, p)` | Accelerates | half-plane tests for `ConvexCells`, a winding number otherwise |

An analytic `cellat` must agree with `cell_contains` on points near edges too,
so a grid with curved true edges densifies its boundary.

### Neighbours

These live in `GridInterface.Neighbors`.

Opt in when adjacency follows from your grid's structure. The default compares
cell boundaries: correct for any polygonal grid, but it needs GeometryOps and a
tree for every call.

| method | tag | if you leave it out |
|---|---|---|
| [`neighbors`](@ref)`(grid, i; connectivity)` | Accelerates | the geometric fallback: cells sharing boundary points, counter-clockwise on single-ring grids; cells that touch, unordered, on `GeneralCells` grids |
| [`has_analytic_neighbors`](@ref)`(grid)` | Declares | `false`: consumers sweeping many times precompute an adjacency |
| [`winding`](@ref)`(grid, connectivity)` | Declares | `CounterClockwise()` for the fallback on tessellating single-ring grids, `Unordered()` otherwise; declare the order your own `neighbors` returns |
| [`maxneighbors`](@ref)`(grid, connectivity)` | Declares | `nothing`: no bound for static stencil buffers |
| [`maxring`](@ref)`(grid, k, connectivity)` | Declares | `nothing` beyond `k = 1` (a hexagonal grid declares `6k`) |
| [`halo`](@ref), [`border`](@ref), [`interior`](@ref) on `(parent, indices)` | Accelerates | breadth-first search over `neighbors` |

Discs (`neighbors(grid, i, k)`) and rings come from `neighbors` generically.

### Vertices and the dual

These live in `GridInterface.Vertices`.

Opt in when your grid knows its vertices (a lattice, a DGGS with analytic
vertex numbering). The default merges cell corners into a table, which needs
GeometryOps and O(ncells) per call; callers hold it in
[`GridAndVertices`](@ref) or [`dual`](@ref). Vertices exist only for
conforming grids: by default, single-ring cells that tessellate.

| method | tag | if you leave it out |
|---|---|---|
| [`conformity`](@ref)`(grid)` | Declares | `Conforming()` for single-ring tessellating grids; declare `NonConforming()` when cells have hanging vertices |
| [`has_analytic_vertices`](@ref)`(grid)` with [`vertex_key`](@ref)`(grid, i, k)` and [`vertex_cells`](@ref)`(grid, key)` | Declares | `false`: the geometric vertex table is built |
| [`has_analytic_vertex_numbering`](@ref)`(grid)` with the dense functions | Declares | `false`: the dense numbering is derived from the keys or the table |

With analytic keys, the dense functions are [`nvertices`](@ref),
`vertex_key(grid, v)` and [`vertex_index`](@ref); without keys they are
`nvertices`, [`cell_vertices`](@ref), `vertex_cells(grid, v)`,
[`vertex_point`](@ref) and [`vertex_isopen`](@ref).

### Subsets, chunks and wrappers

These live in `GridInterface.Subsets`; `GridAndTree` is in `GridInterface.Trees`, `GridAndVertices` in `GridInterface.Vertices`, `GridAndGeometry` in `GridInterface.Geometry`, `GridAndFaceMatrices` in `GridInterface.Structured`, and `gridrelation` and `parentindices` in `GridInterface.Indices`.

Opt in when your data is stored in blocks (tiles, chunks of a disk array) or
your package already has its own subset type.

| method | tag | if you leave it out |
|---|---|---|
| [`chunks`](@ref)`(grid)` | If you opt in | `nothing`: no storage partition declared; each chunk you return must answer `grid_extent` cheaply |
| [`chunkat`](@ref)`(grid, i)` | Accelerates | scans the chunks for the one holding `i` |
| [`subset`](@ref)`(grid, indices)` | Accelerates | the generic [`Subset`](@ref), which forwards geometry and identity to the parent |

A subset type of your own answers [`gridrelation`](@ref) with
[`ParentGrid`](@ref)`()`, `Base.parent`, `cell_id` and `localindex`;
[`parentindices`](@ref) and `globalindex` then follow from the ids.

The wrappers ([`GridAndTree`](@ref), [`GridAndVertices`](@ref),
[`GridAndGeometry`](@ref), [`GridAndFaceMatrices`](@ref GridInterface.Structured.GridAndFaceMatrices),
[`mockchunks`](@ref)) are for the caller, not the implementer. They hold a tree,
a vertex table, the polygon of every cell, the lattice vertices of a structured
grid or a different chunking. A pass-through type of your own may subtype
[`AbstractWrappedGrid`](@ref), but does not have to.

### Objects that are not grids

A package often has objects that carry a grid without being one: a field, or a
native grid type that needs a provider struct. Give those a method of
[`gridify`](@ref), which returns the GridInterface grid for its argument:

```julia
GridInterface.gridify(field::MyField) = field.grid
GridInterface.gridify(native::TheirGrid) = MyProvider(native)
```

A consumer calls `gridify` once on each input. A grid is returned as it is, and
anything without a method throws an `ArgumentError`.

## The shortcut for lattice grids

If your grid is a logically rectangular lattice, or several of them (a raster,
a curvilinear ocean grid, a cubed sphere), write
[`Structured.@structured_quadrilateral`](@ref GridInterface.Structured.@structured_quadrilateral)
after the struct and define the lattice instead of the cells:

```julia
struct MyGrid ... end
Structured.@structured_quadrilateral MyGrid
```

| method | what it says |
|---|---|
| `best_manifold(grid)` | the manifold the grid stores |
| [`Structured.facesize`](@ref GridInterface.Structured.facesize)`(grid, f)` | `(ni, nj)` cells on face `f` |
| [`Structured.facevertex`](@ref GridInterface.Structured.facevertex)`(grid, f, a, b)` | the point at lattice vertex `(a, b)` of face `f` |
| [`Structured.nfaces`](@ref GridInterface.Structured.nfaces)`(grid)` | only with several faces (default 1) |
| [`Structured.facecross`](@ref GridInterface.Structured.facecross)`(grid, f, i, j, side)` | optional: the seams (a periodic longitude, cube edges); without it every face border is a boundary |

The macro makes `MyGrid` a grid and defines `ncells`, `cellshape`
(`ConvexCells()`), `cell_boundary`, `cell_corners`, `cell_extent`, a quadtree
from `treeify`, tile chunks, analytic neighbours with their winding and bounds,
analytic vertex keys and `cellat`. These are ordinary methods on `MyGrid`, each
one line that calls a named function such as
[`Structured.structured_neighbors`](@ref GridInterface.Structured.structured_neighbors).
`Structured.STRUCTURED_VERBS` names the verbs. To write your own method for one,
list it: `Structured.@structured_quadrilateral MyGrid except = (cellshape,)`.

Separable coordinates add the axis hooks
([`Structured.has_faceaxes`](@ref GridInterface.Structured.has_faceaxes) and
friends) for analytic point location, [`Structured.facefan`](@ref GridInterface.Structured.facefan)
covers poles, and [`Structured.blockextent`](@ref GridInterface.Structured.blockextent)
gives closed-form extents. A lattice that stores whole polygons instead of
shared vertices uses
[`Structured.@lattice`](@ref GridInterface.Structured.@lattice) and defines
`cell_geometry`. Ready-made grids:
[`Structured.RegularGrid`](@ref GridInterface.Structured.RegularGrid),
[`Structured.CellBasedGrid`](@ref GridInterface.Structured.CellBasedGrid) and
[`Structured.ExplicitPolygonGrid`](@ref GridInterface.Structured.ExplicitPolygonGrid).
Details are on the [Structured grids](structured.md) page.

## Checking your work

The conformance library `GridInterfaceConformance`, in this repository's
`lib/GridInterfaceConformance`, runs the laws of every family your grid claims
and records the others as skipped:

```julia
using GridInterfaceConformance

rep = check_grid(g; name = "LonLatGrid")   # a report; never throws
print_report(rep)

test_grid(g; name = "LonLatGrid")          # the same, as a @testset for your test suite
```

The report gives a pass, fail or skip per family (identity, tree, geometry,
location, neighbours, dual, subsets, performance), checks that `best_manifold`
returns a GeometryOpsCore manifold that is the same on every call, lists every
function that a
generic fallback answered, and fails a grid that declares a fast path
(`has_analytic_location`, `has_analytic_neighbors`, `has_analytic_vertices`)
without defining it. Sampling is seeded, so a failure reproduces.
