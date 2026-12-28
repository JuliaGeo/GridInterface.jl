"""
    GridInterface.Indices

Cell ids and index spaces. Every verb names a cell by its index, an `Int` in
`1:ncells(grid)`; ids ([`AbstractCellID`](@ref)) are a layer on top
([`cell_id`](@ref), [`localindex`](@ref), [`convertid`](@ref)). A subset's
cells have three indices: local, in the parent ([`parentindices`](@ref)) and
in the complete grid ([`globalindex`](@ref)); [`LocalIndex`](@ref) and
[`GlobalIndex`](@ref) select one of them for a stencil, and [`CellID`](@ref)
selects ids of a type.
"""
module Indices

import ..GridInterface: AbstractWrappedGrid, FuncVec, _throw_bounds, forward_wrapped!, ncells

include("../identity.jl")

export AbstractCellID, iscellid, cell_id, cellidtypes, convertid, localindex, globalindex
export GridRelation, NoParent, ParentGrid, gridrelation, parentindices
export LocalIndex, GlobalIndex, CellID, OUTSIDE

end
