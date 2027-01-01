```@meta
CurrentModule = GridInterface
```

# Location

Use these functions to find the cell at a point, or all the cells in a region.

## Point location

```@example location
using GridInterface
using GridInterface.Location
import GeometryOps as GO

grid = Structured.RegularGrid(0.0:6.0, 0.0:4.0)   # 6 by 4 unit squares
cellat(grid, (1.5, 1.5))
```

`cellat` returns `nothing` if no cell contains the point. A point on an edge belongs to more
than one cell. `cellat` returns one of them, and [`cellsat`](@ref) returns them all:

```@example location
cellsat(grid, (2.0, 1.5))
```

Use `cellsat` also if your cells overlap.

On a sphere, points have to be on the unit sphere. Convert them from degrees with
`GO.UnitSphereFromGeographic()((lon, lat))`.

To look up many points, wrap the grid in a [`GridAndTree`](@ref) first, unless
[`has_analytic_location`](@ref) is `true` for it. See [Keeping a tree](@ref).

```@docs
Location
cellat
cellsat
has_analytic_location
```

## Queries

[`query`](@ref) returns the cells in a region. The region can be a polygon, a box, or a circle
on a sphere (`SphericalCap`):

```@example location
using GridInterface: Extents
box = Extents.Extent(X = (0.6, 3.0), Y = (0.4, 2.0))
query(grid, box)
```

These are all the cells that touch the box, even if only at an edge. To ask for something else,
wrap the region in a predicate. `Within` selects the cells that lie completely inside:

```@example location
query(grid, Within(box))
```

`CentroidIn` selects the cells whose centre is inside. This is a common choice for zonal
statistics, because no cell counts for two regions that only share a border, unless its centre
lies exactly on it:

```@example location
query(grid, CentroidIn(box))
```

Here are the cells that touch the box in blue, those whose centre is inside in orange, and those
that lie completely inside in green. The box is in red:

```@example location
using GLMakie
cells = [cell_geometry(grid, k) for k in 1:ncells(grid)]
fig, ax, plt = lines(cells)
poly!(cells[query(grid, box)])
poly!(cells[query(grid, CentroidIn(box))])
poly!(cells[query(grid, Within(box))])
lines!(GO.extent_to_polygon(box); color = :red)
fig
```

[`QueryPredicate`](@ref) lists the others. On a sphere, a box gives longitudes and latitudes in
degrees.

[`query_candidates`](@ref) is faster but less precise. It only compares extents, so it can return
cells that do not touch the region, and never misses one that does.

```@docs
query
QueryPredicate
CentroidIn
query_candidates
query_region
```
