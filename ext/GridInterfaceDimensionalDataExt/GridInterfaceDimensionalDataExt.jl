"""
Grids from DimensionalData. Activates when DimensionalData is loaded, and adds
`gridify` for an `AbstractDimArray` and for a tuple of dimensions.

The lattice is a `Structured.RegularGrid`, whose axes ascend with X first, so its
cells are counter-clockwise. [`DimensionalGrid`](@ref) numbers those cells in the
array's storage order.
"""
module GridInterfaceDimensionalDataExt

import GridInterface
using GridInterface: Structured, Edge, Vertex
using GridInterface.Structured: RegularGrid, facecell, faceindex, facesize
import DimensionalData as DD
using DimensionalData.Lookups: AbstractSampled, Sampled, Cyclic, NoLookup, Unordered, Intervals,
    Regular, Irregular, Explicit, Start, End
import GeometryOpsCore as GOC
using GeometryOpsCore: Planar, Spherical

# the `DimensionalGrid` type: a `RegularGrid` numbered in the array's storage order
include("dimensional_grid.jl")
# the `gridify` methods, and the cell edges they read from lookups
include("gridify.jl")

end
