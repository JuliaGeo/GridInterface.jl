# ---------------------------------------------------------------------------
# Plotting: the macros that turn it on for one grid type, after GeoInterface's
# macros of the same names. There is no grid supertype for Makie's and
# RecipesBase's functions to dispatch on, so each grid type gets its own methods.
# The macros define those methods where they are called. What the methods do is
# in `GridInterfaceMakieExt` and `GridInterfaceRecipesBaseExt`, which add the
# methods of the two hooks below.
# ---------------------------------------------------------------------------

function _makie_convert_arguments end
function _plots_apply_recipe end

# What a plot takes after the grid: the index of one cell, or indices in any order.
const _PlotIndices = Union{Integer,AbstractVector{<:Integer}}

# The polygons of `cells`, in that order and in the coordinates a plot uses. Always a
# `Vector`, which Makie needs, whatever vector the indices are, or if there is one index.
function _plotcells(grid, cells=1:ncells(grid))
    f = _plotpoint(best_manifold(grid))
    return [GOC.apply(f, GI.PointTrait(), cell_geometry(grid, i)) for i in vec(collect(cells))]
end
_plotpoint(m) = iscurved(m) ? _lonlat : _planarxy
_planarxy(p) = (GI.x(p), GI.y(p))
_lonlat(p) = GeographicFromUnitSphere()(UnitSphericalPoint(GI.x(p), GI.y(p), GI.z(p)))

"""
    GridInterface.@enable_makie(Makie, GridType)

Make Makie plot grids of type `GridType`.

- `poly(grid)` draws one polygon per cell, in index order, so `color` takes a
  vector with one value per cell.
- `lines(grid)` draws the outlines of the cells.
- `plot(grid)` is `poly(grid)`.

An index, or a vector of indices in any order, after the grid draws only those
cells: `poly(grid, neighbors(grid, i))`. `color` then follows the order of the
indices.

Planar coordinates are plotted as they are. Cells on a sphere are plotted in
longitude and latitude in degrees, for an `Axis` or GeoMakie's `GeoAxis` and
`GlobeAxis`. Cells that cross the antimeridian or contain a pole are not split,
so they can look wrong on a flat axis.

GridInterface's own grids already have this. `GridType` can be an abstract type,
which covers its subtypes. In a package, call the macro in an extension that
Makie triggers:

```julia
module MyGridsMakieExt

import GridInterface, Makie
using MyGrids: MyGrid

GridInterface.@enable_makie Makie MyGrid

end
```

See also [`@enable_plots`](@ref).
"""
macro enable_makie(LocalMakie, Grid)
    return esc(_expr_enable_makie(LocalMakie, Grid))
end

# The caller passes its own `Makie`, because this module does not load it.
function _expr_enable_makie(LocalMakie, Grid)
    return quote
        $LocalMakie.plottype(::$Grid) = $LocalMakie.Poly
        $LocalMakie.plottype(::$Grid, ::$_PlotIndices) = $LocalMakie.Poly
        $LocalMakie.convert_arguments(P::Type{<:$LocalMakie.Poly}, grid::$Grid; kw...) =
            $_makie_convert_arguments(P, grid)
        $LocalMakie.convert_arguments(P::Type{<:$LocalMakie.Poly}, grid::$Grid, cells::$_PlotIndices; kw...) =
            $_makie_convert_arguments(P, grid, cells)
        $LocalMakie.convert_arguments(P::$LocalMakie.PointBased, grid::$Grid; kw...) =
            $_makie_convert_arguments(P, grid)
        $LocalMakie.convert_arguments(P::$LocalMakie.PointBased, grid::$Grid, cells::$_PlotIndices; kw...) =
            $_makie_convert_arguments(P, grid, cells)
    end
end

"""
    GridInterface.@enable_plots(RecipesBase, GridType)

Make Plots plot grids of type `GridType`.

`plot(grid)` draws the cells as one series of filled shapes, in index order.
`plot(grid; seriestype = :path)` draws their outlines. Where every cell is a
single ring, `fill_z` takes a vector with one value per cell. Holes are drawn
filled. An index, or a vector of indices in any order, after the grid draws only
those cells: `plot(grid, neighbors(grid, i))`.

The coordinates are those of [`@enable_makie`](@ref): as they are on the plane,
and longitude and latitude in degrees on a sphere, where cells that cross the
antimeridian or contain a pole are not split.

GridInterface's own grids already have this. `GridType` can be an abstract type,
which covers its subtypes. In a package, call the macro in an extension that
RecipesBase triggers:

```julia
module MyGridsRecipesBaseExt

import GridInterface, RecipesBase
using MyGrids: MyGrid

GridInterface.@enable_plots RecipesBase MyGrid

end
```
"""
macro enable_plots(LocalRecipesBase, Grid)
    return esc(_expr_enable_plots(LocalRecipesBase, Grid))
end

# `@recipe` cannot be nested in a macro, so this writes out the method it would define.
function _expr_enable_plots(LocalRecipesBase, Grid)
    return quote
        $LocalRecipesBase.apply_recipe(plotattributes::$(AbstractDict{Symbol,Any}), grid::$Grid) =
            $_plots_apply_recipe(plotattributes, grid)
        $LocalRecipesBase.apply_recipe(plotattributes::$(AbstractDict{Symbol,Any}), grid::$Grid, cells::$_PlotIndices) =
            $_plots_apply_recipe(plotattributes, grid, cells)
    end
end
