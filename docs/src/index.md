```@meta
CurrentModule = GridInterface
```

# GridInterface

GridInterface is a common interface for grids on the plane and on the sphere.

Once a grid type implements it, you can locate which cell a point is in, obtain a cell's
geometry, and query for its neighbours and other properties.  You will also have access
to a spatial tree which can be used for queries, enabling regridding, zonal statistics, 
and many other use cases.

```julia
using Pkg
Pkg.add(["GridInterface", "GeometryOps"])
```

## What is a grid?

A grid divides a region into polygonal cells.  The most general form of this is some array of polygons.
In many cases, though, grids will have more structure than that which can be exploited to gain much 
faster performance.

[Discrete global grids](https://en.wikipedia.org/wiki/Discrete_global_grid) are good examples of grids, but GridInterface
isn't limited to discrete global grids (DGGs).  Consider a coverage of raster tiles derived from satellite imagery across the glob

In GridInterface, **a grid is a finite, numbered collection of polygonal cells
that all lie on the same surface.**

- **Numbered.** Cells are numbered from 1 to `ncells(grid)`. The number of a cell
  is its *index*. The grid chooses the order, which stays fixed for the life of the
  grid object.
- **Polygonal cells.** A cell is an area with a boundary. Its geometry is one
  polygon, or several taken together.
- **The surface.** The surface, called the *manifold*, is the plane or a sphere of
  a given radius. It decides what a straight edge is and how area is measured.

GridInterface does not prescribe what value (or values) live in each grid cell.
It concerns itself only with the "two-dimensional" (on the plane or sphere) geometry.

Through its downstream package [DiscreteGlobalGrids.jl](https://github.com/JuliaGeo/DiscreteGlobalGrids.jl), 
you can place a GridInterface compatible grid into an array from [DimensionalData.jl](https://github.com/rafaqz/DimensionalData.jl), which has nice properties and allows for other dimensions like time and vertical (Z) coordinates,

But you can use GridInterface grids as purely reference and have your own array type of values.

The cells need not form rows and columns, have the same size or number of corners,
or cover the whole surface. There may be gaps between them.

Cells may share edges and corners, but are assumed not to overlap. A grid whose
cells do overlap has to [declare it](#Overlap-and-coverage).

## Examples of grids

Rasters, the grids of ocean and atmosphere models, unstructured meshes, the
countries on a map, and discrete global grids such as H3, S2 and HEALPix are all
grids. The examples below use grid types that come with GridInterface.

GeometryOps provides geometric fallbacks for methods which aren't (or can't) be 
implemented analytically for a given grid type, so load it too. 
GridInterface groups its functions by topic in submodules, such as 
[`GridInterface.Neighbors`](@ref Neighbors).

```@example home
using GridInterface, GridInterface.Geometry, GridInterface.Location, GridInterface.Neighbors
import GeometryOps as GO
import GeoInterface as GI
nothing # hide
```

### A regular longitude and latitude grid

Two vectors of cell edges describe this grid, whose 10° cells cover the Earth.

```@example home
lonlat = Structured.RegularGrid(
  GO.Spherical(),         # This grid lives on the sphere
  -180:10:180, -90:10:90  # By default, coordinates are in long lat for this grid
)
```
```@example home
GridInterface.ncells(lonlat)
```

Makie can plot the cell polygons. GeoMakie adds the globe:

```@example home
using GLMakie, GeoMakie
cells = [cell_geometry(lonlat, k) for k in 1:ncells(lonlat)]
cells = GO.transform(GO.GeographicFromUnitSphere(), cells)  # back to longitude and latitude
poly(cells; strokewidth = 1, axis = (; type = GlobeAxis))
```

In general, when on the sphere, we use points on the unit sphere (XYZ) as the unit of work.
Convert longitude and latitude first.

[`cellat`](@ref) then returns the index of the cell that contains the point:

```@example home
zurich = GO.UnitSphereFromGeographic()((8.5, 47.4))
i = cellat(lonlat, zurich)
```

You can then use the index to ask about the cell:

```@example home
neighbors(lonlat, i)
```

```@example home
cell_area(lonlat, i)    # in the units of the manifold
                        # in this case square meters
```

Here are Zurich, the cell that contains it, and the neighbours of that cell:

```@example home
near = [i; neighbors(lonlat, i)]
fig, ax, plt = poly(cells[near]; color = near .== i, strokewidth = 1)
scatter!(8.5, 47.4; color = :red)
fig
```

### A curvilinear grid

Ocean and regional models often store a matrix of cell corners. The cells form rows
and columns that can bend.

GridInterface provides a convenience constructor for such grids called [`CellBasedGrid`](@ref Structured.CellBasedGrid).

```@example home
corners = [GO.UnitSphereFromGeographic()((-20 + 2a + 0.5b, 40 + 1.5b - 0.3a)) for a in 0:12, b in 0:8]
curvilinear = Structured.CellBasedGrid(GO.Spherical(), corners)
```
```@example home
curvilinear_cells = [cell_geometry(curvilinear, k) for k in 1:ncells(curvilinear)]
curvilinear_cells = GO.transform(GO.GeographicFromUnitSphere(), curvilinear_cells)
lines(curvilinear_cells)
```
```@example home
ncells(curvilinear), cellat(curvilinear, GO.UnitSphereFromGeographic()((-5.0, 45.0)))
```

This grid covers only part of the sphere, and Zurich is outside it.  Thus, `cellat` returns `nothing`,
just like the other `find*` functions in Julia.

```@example home
cellat(curvilinear, zurich)
```

### Any vector of polygons

An unstructured mesh or a set of administrative regions can be a vector of
polygons, where cell `i` is polygon `i`. Of these four cells on the plane, one is
L-shaped and one touches none of the others.

```@example home
regions = PolygonVectorGrid(GO.Planar(), GI.Polygon.(GI.LinearRing.([
    [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 2.0), (0.0, 2.0), (0.0, 0.0)],
    [(1.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0), (1.0, 1.0)],
    [(2.0, 0.0), (3.0, 1.0), (2.0, 2.0), (2.0, 1.0), (2.0, 0.0)],
    [(3.5, 0.0), (4.5, 0.0), (4.0, 1.0), (3.5, 0.0)],
])))
```

```@example home
```

```@example home
neighbors(regions, 1), neighbors(regions, 4)
```

Each cell has its own colour here:

```@example home
poly([cell_geometry(regions, k) for k in 1:ncells(regions)]; color = 1:ncells(regions))
```

For polygons stored in a matrix,
[`Structured.ExplicitPolygonGrid`](@ref GridInterface.Structured.ExplicitPolygonGrid)
uses the rows and columns to search faster.

### An array that knows its coordinates

[`gridify`](@ref) returns the grid of an object that has one. With DimensionalData
loaded, this works on a two-dimensional array with evenly spaced `X` and `Y`
coordinates. Cell `k` of the grid is element `k` of the array.

```@example home
using DimensionalData
temperature = DimArray([30 * cosd(lat) for lat in 85:-10:-85, lon in -175:10:175],
    (Y(85:-10:-85), X(-175:10:175)))
k = cellat(gridify(temperature), zurich)
temperature[k]
```

```@example home
plot(temperature)
```

[Grids from DimensionalData](@ref) lists the arrays it accepts.

### Grids from other packages

| grid | how to get it |
|---|---|
| H3, HEALPix, S2, IGeo7, A5 and ISEA4R | [DiscreteGlobalGrids.jl](https://github.com/JuliaGeo/DiscreteGlobalGrids.jl) implements them as grids |
| Oceananigans grids and fields, including tripolar grids and the cubed sphere | `gridify(x)` with [ConservativeRegridding.jl](https://github.com/JuliaGeo/ConservativeRegridding.jl) loaded |
| ClimaCore cubed sphere spaces and fields | the same |
| RingGrids grids and fields, and Healpix.jl maps | the same |

## What a grid knows about itself

### Index and id

An index only has meaning within one grid. An *id* is a name that stays with the
cell, such as an H3 cell number. [`cell_id`](@ref) turns an index into an id, and
[`localindex`](@ref) does the reverse. A grid without names of its own uses the
index as the id. See [Indices](api/identity.md).

### Manifold and units

[`best_manifold`](@ref) returns the manifold, which each grid stores. The same
edges describe different cells on the plane and on the sphere:

```@example home
flat = Structured.RegularGrid(GO.Planar(), -180:10:180, -90:10:90)
cell_area(flat, i), cell_area(lonlat, i)
```

The first area is in square degrees. The second is in square metres, because
`GO.Spherical()` has the Earth's mean radius in metres. Use
`GO.Spherical(radius = 1.0)` for areas on the unit sphere.

Cell corners are joined by straight lines on the plane and by great circle arcs on
the sphere, so the northern edge of a longitude and latitude cell does not follow
the parallel. Where the true edges are other curves, as in HEALPix, the polygon is
an approximation, and [`edgekind`](@ref) says so.

### Cell shape, area and centroid

[`cell_geometry`](@ref) returns the polygon of a cell, [`cell_area`](@ref) its
area, and [`cell_centroid`](@ref) a point inside it. [`cellshape`](@ref) is a
promise about the shape of every cell:

- `ConvexCells()`: one convex ring.
- `SimpleCells()`: one ring, which may have inward corners.
- `GeneralCells()`: anything polygonal, including holes and several parts.

Convex cells have the fastest containment test on the sphere, and only cells with
one ring can have numbered vertices. See [Geometry](api/geometry.md).

### Overlap and coverage

[`tessellation`](@ref) says whether cells may overlap. The default,
`Tessellating()`, means that a point is inside at most one cell; there may still be
gaps. For a grid that declares `Overlapping()`, [`cellsat`](@ref) returns every
cell at a point, and `cellat` only one.

[`isglobal`](@ref) says whether the cells cover the whole sphere. It is `false`
unless the grid declares it.

### Neighbours and vertices

Two cells are neighbours if they share at least a corner, or a whole edge if you
ask for `connectivity = Edge()`. Cells that meet across the date line or at a pole
count too. `GeneralCells()` are neighbours if they touch at all. See
[Neighbors](api/neighbors.md).

Where cells have one ring each and meet edge to edge, the vertices are numbered
too. Joining the centroids of the cells around each vertex gives another grid, the
*dual*. See [Vertices](api/dual.md).

Here is the curvilinear grid in blue and its dual in orange:

```@example home
using GridInterface.Vertices
dualgrid = dual(curvilinear)
dual_cells = [cell_geometry(dualgrid, k) for k in 1:ncells(dualgrid)]
fig, ax, plt = lines(curvilinear_cells)
lines!(GO.transform(GO.GeographicFromUnitSphere(), dual_cells))
fig
```

### Structured grids

The cells of a structured grid form one or more rectangular arrays, called faces,
and neighbouring cells share corners. Rasters, curvilinear grids and cubed spheres
are like this. Neighbours and the spatial tree then follow from rows and columns,
without any geometry. See [Structured grids](structured.md).

### Finding cells

[`cellat`](@ref) finds the cell at a point, and [`query`](@ref) the cells in a
region. Both can use a *spatial tree*, which groups nearby cells so that a search
skips most of them. Every grid has one, and some grids find a point by
arithmetic and need none. See [Location](api/location.md) and
[Trees and restriction](trees.md).

### Parts of a grid

[`subset`](@ref) selects some cells of a grid. The result is a grid with its own
indices, starting at 1, and it remembers which parent cells they are. A grid can
also say how its data is divided into [`chunks`](@ref), each of which is a subset.
See [Subsets](api/subsets.md).

Here is a subset of the curvilinear grid, filled in:

```@example home
using GridInterface.Subsets
part = subset(curvilinear, 20:50)
part_cells = [cell_geometry(part, k) for k in 1:ncells(part)]
fig, ax, plt = lines(curvilinear_cells)
poly!(GO.transform(GO.GeographicFromUnitSphere(), part_cells))
fig
```

### Storing what is expensive

GridInterface keeps no cache. If a grid computes its polygons on each request
([`has_expensive_cell_geometry`](@ref)), wrap it in [`GridAndGeometry`](@ref) to
store them. [`GridAndTree`](@ref) stores the spatial tree and
[`GridAndVertices`](@ref) the vertices. Use the wrapped grid in place of the
original.

## Make your own type a grid

Your type keeps its own supertype and storage. With GeometryOps loaded, define:

| method | what it says |
|---|---|
| [`isgrid`](@ref)`(::MyGrid) = true` | this type is a grid |
| [`ncells`](@ref)`(grid)` | how many cells there are |
| [`best_manifold`](@ref)`(grid)` | the manifold, which the grid stores in a field |
| [`cellshape`](@ref)`(grid)` | the promise about the shape of the cells |
| [`cell_boundary`](@ref)`(grid, i)`, or [`cell_geometry`](@ref)`(grid, i)` for `GeneralCells()` | the corners, or the polygon, of cell `i` |

Areas, centroids, point location, region queries, neighbours, spatial trees and
subsets then work on your grid, as do vertices where the cell shape allows them.
[ConservativeRegridding.jl](https://github.com/JuliaGeo/ConservativeRegridding.jl)
uses the same methods to regrid data. If your grid can answer a question faster,
add a method for it.

- [Defining a grid](defining.md) works through an example and lists the optional
  methods.
- [Structured grids](structured.md) is the shorter way for rasters, curvilinear
  grids and cubed spheres.
- [Checking your work](@ref) shows how to test your type with
  `GridInterfaceConformance`, in `lib/GridInterfaceConformance` of this repository.
- The [API](api.md) page lists every function.

GridInterface requires Julia 1.11. Its guarantees that certain operations allocate
no memory hold from Julia 1.12.
