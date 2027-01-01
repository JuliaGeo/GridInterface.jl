"""
Plots recipes for grids. Activates when RecipesBase is loaded, as Plots does.
GeoInterface's RecipesBase extension draws the cells' polygons.
"""
module GridInterfaceRecipesBaseExt

import GridInterface
using GridInterface: Structured
import GeoInterface as GI
import RecipesBase

# One multipolygon, so that a grid is one series however many cells it has.
function GridInterface._plots_apply_recipe(plotattributes, grid, cells...)
    polygons = [p for cell in GridInterface._plotcells(grid, cells...) for p in _polygons(GI.trait(cell), cell)]
    return [RecipesBase.RecipeData(plotattributes, (GI.MultiPolygon(polygons),))]
end
_polygons(::GI.PolygonTrait, cell) = (cell,)
_polygons(::GI.MultiPolygonTrait, cell) = GI.getpolygon(cell)

GridInterface.@enable_plots RecipesBase Structured.RegularGrid
GridInterface.@enable_plots RecipesBase Structured.CellBasedGrid
GridInterface.@enable_plots RecipesBase Structured.ExplicitPolygonGrid
GridInterface.@enable_plots RecipesBase GridInterface.PolygonVectorGrid
GridInterface.@enable_plots RecipesBase GridInterface.Subset
GridInterface.@enable_plots RecipesBase GridInterface.DualGrid
GridInterface.@enable_plots RecipesBase GridInterface.AbstractWrappedGrid

end
