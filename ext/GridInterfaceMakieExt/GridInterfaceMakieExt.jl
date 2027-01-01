"""
Makie plots of grids. Activates when Makie is loaded. GeoInterface's Makie
extension, which the same package activates, draws the cells' polygons.
"""
module GridInterfaceMakieExt

import GridInterface
using GridInterface: Structured
import Makie

GridInterface._makie_convert_arguments(P, grid, cells...) =
    Makie.convert_arguments(P, GridInterface._plotcells(grid, cells...))

GridInterface.@enable_makie Makie Structured.RegularGrid
GridInterface.@enable_makie Makie Structured.CellBasedGrid
GridInterface.@enable_makie Makie Structured.ExplicitPolygonGrid
GridInterface.@enable_makie Makie GridInterface.PolygonVectorGrid
GridInterface.@enable_makie Makie GridInterface.Subset
GridInterface.@enable_makie Makie GridInterface.DualGrid
GridInterface.@enable_makie Makie GridInterface.AbstractWrappedGrid

end
