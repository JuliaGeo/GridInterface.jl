```@meta
CurrentModule = GridInterface.Structured
```

# Structured grids

In a structured grid, the cells form rows and columns, like the elements of a matrix.
Rasters, longitude and latitude grids, curvilinear ocean grids and cubed spheres are all
structured. The rows and columns may bend, and the cells may have different sizes.

On such a grid, the neighbours of a cell follow from its row and column, and a block
of rows and columns is also a region in space. GridInterface uses this to find
neighbours and points faster than it can for an arbitrary set of polygons.

You have two options:

- Use one of the [ready-made grids](#Ready-made-grids), if you have coordinates in
  vectors or matrices.
- [Make your own type structured](#Making-your-own-type-structured), if you already
  have a grid type. You say how many rows and columns it has and where the corners
  are, and GridInterface defines the other methods.

Two words are used throughout this page. A *face* is one rectangular array of cells. A
raster has one face, and a cubed sphere has six. A *vertex* is a corner point of a
cell. A face of `ni` by `nj` cells has `ni + 1` by `nj + 1` vertices, which neighbouring
cells share.

```@docs
Structured
```

## Ready-made grids

| what you have | grid |
|---|---|
| a vector of x or longitude cell edges, and one of y or latitude cell edges | [`RegularGrid`](@ref) |
| the same in the coordinates of a map projection | [`RegularGrid`](@ref) with a `transform` |
| a matrix with the corner points of the cells | [`CellBasedGrid`](@ref) |
| a matrix of polygons | [`ExplicitPolygonGrid`](@ref) |

`RegularGrid` takes the edges of the cells, and not their centres, so there is one more
edge than there are cells. The edges must increase or decrease, but they do not have to be
evenly spaced:

```@example structured
using GridInterface
using GridInterface.Structured, GridInterface.Location, GridInterface.Neighbors
import GeometryOps as GO

lonlat = RegularGrid(
    GO.Spherical(),
    [0, 5, 10, 20, 40],    # longitudes of the cell edges, in degrees
    [30, 40, 45, 50],      # latitudes of the cell edges
)
ncells(lonlat)
```

The cells are numbered along the first coordinate first, like the elements of a Julia
matrix. Here cells 1 to 4 have latitudes from 30° to 40°. With the latitudes in the other
order, as in an image whose first row is the northernmost, they have latitudes from 45° to 50°.

The colour shows the index of each cell:

```@example structured
using GLMakie, GeoMakie
poly(lonlat; color = 1:ncells(lonlat), strokewidth = 1)
```

The edges can also be coordinates of a map projection. Pass the function that takes them to
points on the sphere as `transform`, and the function that leads back as `inverse`. These
are the 8 by 8 web Mercator tiles of zoom level 3, with edges in metres:

```@example structured
R = 6378137.0    # radius of the web Mercator sphere, in metres
tolonlat((x, y)) = (rad2deg(x / R), 90 - 2atand(exp(-y / R)))
tometres((lon, lat)) = (R * deg2rad(lon), R * log(tand(45 + lat / 2)))

topoint = GO.UnitSphereFromGeographic()      # from longitude and latitude to a point on the sphere
edges = range(-π * R, π * R, length = 9)
tiles = RegularGrid(GO.Spherical(), edges, edges; transform = topoint ∘ tolonlat, inverse = tometres ∘ inv(topoint))
cellat(tiles, topoint((13.4, 52.5)))    # the tile of Berlin
```

```@example structured
poly(tiles; color = 1:ncells(tiles), strokewidth = 1, axis = (; type = GlobeAxis))
```

A transformation from Proj or CoordinateTransformations knows its inverse, so there
`transform` is enough. For a grid in any CRS that Proj knows, it is:

```julia
transform = GO.UnitSphereFromGeographic() ∘ Proj.Transformation(crs, "EPSG:4326"; always_xy = true)
```

The example file [`docs/examples/scene_collection.jl`](https://github.com/JuliaGeo/GridInterface.jl/blob/main/docs/examples/scene_collection.jl)
uses this to join satellite images in several map projections into one grid.

Both `RegularGrid` and `CellBasedGrid` look at the coordinates to see whether the last
column of cells meets the first, as on a global grid, and whether a row ends in a pole.
The keywords `periodic` and `collapsed` let you state this yourself.

```@docs
RegularGrid
CellBasedGrid
ExplicitPolygonGrid
```

## Making your own type structured

Suppose your type stores a matrix of corner points:

```@example structured
struct CornerGrid{M<:GO.Manifold, P<:AbstractMatrix}
    manifold::M
    corners::P
end
```

Write the macro [`@structured_quadrilateral`](@ref) after it. This declares that
`CornerGrid` is a grid, and that its cells are quadrilaterals in rows and columns.

```@example structured
@structured_quadrilateral CornerGrid
nothing # hide
```

Then define three methods. Each face has a number, `f`, which is always 1 for this
grid.

```@example structured
GridInterface.best_manifold(g::CornerGrid) = g.manifold

# the number of cells along each side of face f
Structured.facesize(g::CornerGrid, f) = size(g.corners) .- 1

# the corner point in row a and column b of face f
Structured.facevertex(g::CornerGrid, f, a, b) = g.corners[a, b]
```

The grid is ready. This one is a band around the Earth between 60° south and 60° north,
with 12 cells around and 6 cells from south to north:

```@example structured
topoint = GO.UnitSphereFromGeographic()
band = CornerGrid(
    GO.Spherical(),
    [topoint((lon, lat)) for lon in 0:30:360, lat in -60:20:60],
)
ncells(band)
```

```@example structured
GridInterface.@enable_makie Makie CornerGrid   # once for your type
poly(band; color = 1:ncells(band), strokewidth = 1, axis = (; type = GlobeAxis))
```

```@example structured
cellat(band, topoint((100.0, 10.0)))
```

Cell `(i, j)` has the corners `(i, j)`, `(i + 1, j)`, `(i + 1, j + 1)` and `(i, j + 1)`.
They have to run counter-clockwise, as seen from above the plane or from outside the
sphere. If yours run clockwise, swap the two dimensions or reverse one of them in
`facevertex`.

### Cells that meet across a border

The first and the last column of this band touch each other at longitude 0. GridInterface
does not know that yet, so cell 1 has no neighbours to the west:

```@example structured
neighbors(band, 1)
```

A place where two borders meet is called a *seam*. You describe seams with
[`facecross`](@ref). It is called for a cell on the border of a face, and returns the
cell on the other side, or `nothing` if there is none. The sides of a cell are numbered
counter-clockwise. If `i` increases to the east and `j` to the north, then 1 is south, 2
is east, 3 is north and 4 is west.

```@example structured
function Structured.facecross(g::CornerGrid, f, i, j, side)
    ni, nj = facesize(g, f)
    side == 2 && return (f, 1, j, 4)    # going east, arrive at the west side of column 1
    side == 4 && return (f, ni, j, 2)   # going west, arrive at the east side of column ni
    return nothing                      # the grid ends in the south and the north
end
neighbors(band, 1)
```

Cells 12 and 24, at the other end of the matrix, are now neighbours too. The
[conformance tests](@ref "Checking your work") report a missing seam.

Here are cell 1 in yellow and its neighbours in green, in the rows and columns of the matrix:

```@example structured
marks = zeros(facesize(band, 1))
marks[neighbors(band, 1)] .= 1
marks[1] = 2
heatmap(marks)
```

### Several faces

If your grid has several faces, define [`nfaces`](@ref) too, and let `facesize` and
`facevertex` use their argument `f`. The cells of face 1 come first in the numbering, then
those of face 2, and so on.

On a cubed sphere, the seams are the edges of the cube. [`FaceSeams`](@ref) can find them
for you by comparing the corners of the faces. Compute it once, store it in your grid, and
let `facecross` call [`seamcross`](@ref):

```julia
Structured.facecross(g::MyCubedSphere, f, i, j, side) =
    seamcross(g.seams, g, f, i, j, side)
```

### More methods you can define

The functions in this table are optional.

| method | define it when | otherwise |
|---|---|---|
| [`facecross`](@ref)`(grid, f, i, j, side)` | cells meet across the border of a face | the grid ends at each border |
| [`facefan`](@ref)`(grid, f, a, b)` | more than four cells meet at a vertex, as at the pole of a longitude and latitude grid. Returns all the cells around that vertex, counter-clockwise. Also [replace](#Replacing-a-method-the-macro-defines) `maxneighbors`, which the macro sets to 8 | follows `facecross` around the vertex |
| [`has_faceaxes`](@ref)`(grid, f)` | the x coordinate depends only on the column and the y coordinate only on the row, as in a raster: return `true`, and define [`faceaxes`](@ref) and [`facecoords`](@ref) | `cellat` starts in the middle and walks from cell to cell towards the point |
| [`faceperiod`](@ref)`(grid, f)` | one of those coordinates repeats, such as longitude after 360° | neither repeats |
| [`blockextent`](@ref)`(grid, f, irange, jrange)` | you can enclose a block of cells without visiting its corners | encloses the corners on the border of the block |
| [`faceindex`](@ref)`(grid, f, i, j)` and [`facecell`](@ref)`(grid, k)` | your cells are numbered in another order. Also define [`facecolumnmajor`](@ref)`(grid, f) = false` if the numbers do not run along `i` first | `i` runs fastest, then `j`, then `f` |

If two corners of a cell are the same point, as at a pole, GridInterface treats the cell
as a triangle.

### Replacing a method the macro defines

The macro defines ordinary methods for your type, such as `ncells(::CornerGrid)` and
`neighbors(::CornerGrid, i)`. Its docstring [below](#The-macros) lists them. To write one
yourself, name it after `except`:

```julia
@structured_quadrilateral MyGrid except = (cellshape,)
GridInterface.cellshape(::MyGrid) = SimpleCells()
```

This is what to do if some of your cells are not convex, because the macro declares
`ConvexCells()`.

Each of these methods calls a function that you can use in your own version. This
one returns the usual neighbours in the opposite order:

```julia
@structured_quadrilateral MyGrid except = (neighbors, winding)
GridInterface.winding(::MyGrid, ::Connectivity) = Clockwise()
GridInterface.neighbors(g::MyGrid, i::Integer; connectivity = Vertex()) =
    reverse(structured_neighbors(g, i, connectivity))
```

Some names stand for two methods. To replace only one, write it as a call, such as
`except = (maxneighbors(g, ::Vertex),)`.

Do not leave out `except`. If your method comes before the macro, you get an error
that says what to write. If it comes after, two methods with the same signature compete:
Julia complains when it precompiles a package, and silently uses the later one in a
script.

## Storing polygons in rows and columns

Your cells may be in rows and columns but be stored as whole polygons, which do not
share corners. Use the macro [`@lattice`](@ref) for these. You define the number of rows
and columns, and the polygon of each cell:

```@example structured
import GeoInterface as GI

struct PolygonMatrix{P<:AbstractMatrix}
    manifold::GO.Planar
    polygons::P
end
@lattice PolygonMatrix
GridInterface.best_manifold(g::PolygonMatrix) = g.manifold
Structured.facesize(g::PolygonMatrix, f) = size(g.polygons)
GridInterface.cell_geometry(g::PolygonMatrix, i::Integer) = g.polygons[i]
```

```@example structured
# 3 by 2 rectangles with gaps between them
rectangle(x, y) = GI.Polygon([[(x, y), (x + 0.8, y), (x + 0.8, y + 0.8), (x, y + 0.8), (x, y)]])
plots = PolygonMatrix(GO.Planar(), [rectangle(x, y) for x in 0.0:2.0, y in 0.0:1.0])
cellat(plots, (1.5, 1.5))
```

```@example structured
GridInterface.@enable_makie Makie PolygonMatrix
poly(plots; color = 1:ncells(plots))
```

GridInterface uses the rows and columns only for the spatial tree and for dividing the
grid into tiles. Everything else comes from the polygons, as for any other grid. Cells
that are close in the matrix should therefore be close in space, or searches are slow. On a
sphere, you also have to define [`blockextent`](@ref).

If you do not need a type of your own, [`ExplicitPolygonGrid`](@ref) does the same.

## Storing the vertices

Some grids compute each corner when asked, for example by converting it from longitude
and latitude. That takes little memory, but it is slow if the corners are needed many
times, as in regridding. [`GridAndFaceMatrices`](@ref) computes every corner once and
stores it. Use the result in place of the grid:

```@example structured
stored = GridAndFaceMatrices(lonlat)
neighbors(stored, 6) == neighbors(lonlat, 6)
```

It takes about 24 bytes per cell on a sphere, and 16 on the plane.
[`GridAndGeometry`](@ref GridInterface.Geometry.GridAndGeometry), which works for any
grid, stores whole polygons and takes 136 and 104 bytes per cell.

If you write a package that reads the cells of an unknown grid many times, these two
lines store only what is worth storing:

```julia
if has_expensive_cell_geometry(grid) && is_structured_quadrilateral_grid(grid)
    grid = GridAndFaceMatrices(grid)
end
if has_expensive_cell_geometry(grid)    # not structured, or has its own polygons
    grid = GridAndGeometry(grid)
end
```

```@docs
GridAndFaceMatrices
```

## The macros

`islattice` and `is_structured_quadrilateral_grid` tell you which of the two macros a
grid uses. Both are `true` for `@structured_quadrilateral`, and only the first for
`@lattice`. A [`Subset`](@ref GridInterface.Subsets.Subset) of a structured grid is not
structured, because it may leave out any of the cells.

```@docs
@lattice
@structured_quadrilateral
LATTICE_VERBS
STRUCTURED_VERBS
islattice
is_structured_quadrilateral_grid
```

## Describing the faces

These are the functions that you define for your grid. Only `facesize` is always needed,
and `facevertex` too if you use `@structured_quadrilateral`.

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

### Seams

Use these if the faces of your grid share whole sides, as on a cubed sphere.

```@docs
FaceSeams
seamcross
```

## The functions behind the macros

The methods that the macros define call these functions. You need them only to build on
the default answer when you replace a method.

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

## Trees and tiles

The spatial tree of a structured grid is a quadtree: each node is a block of rows and
columns, which is split in half along each side to get the nodes below it. It takes no
time to build, because a node only stores the numbers of its rows and columns. If there
are several faces, one more node holds the trees of all the faces.

[`chunks`](@ref GridInterface.Subsets.chunks)`(grid)` divides each face into tiles of 64
by 64 cells. Give another size as a second argument:

```@example structured
length(GridInterface.chunks(band, (4, 3)))   # tiles of 4 by 3 cells
```

You meet the types below only if you write code that works on the nodes or the tiles
themselves.

```@docs
TopDownQuadtreeCursor
FaceRootTree
LeafEntries
block_indices
TileIndices
TileChunks
```

## Internals

These are not part of the interface, and may change.

```@docs
Corners
circle_from_four_corners
```
