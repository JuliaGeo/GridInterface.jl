"""
    GridInterfaceConformance

Executable laws of GridInterface, one suite per API family. Suites are gated
by what a grid claims; a family the grid does not claim is recorded as
`:skip`, not failed. The zero-allocation laws hold from Julia 1.12 on; on an
older Julia a law that allocates is recorded as `:broken`, not failed. A
generic fallback answering where the grid claims a provider method (an
analytic `cellat`, analytic neighbours) is detected and failed; every verb
answered by a fallback is listed.

    rep = check_grid(grid; name = "my grid")        # report only, never throws
    test_grid(grid; name = "my grid")               # same, as @testset/@test, @test_skip per unclaimed suite
    rep = check_laziness(small, large)              # no verb's bytes scale between two sizes of a grid
    print_report(rep); family_status(rep)

Sampling is seeded (`DEFAULT_SEED`, printed in the report header; `rng` to
explore), so a failure reproduces. A declared analytic trait answered by a
generic fallback is a failure, detected by [`has_nonfallback_method`](@ref).
The `Mocks` submodule holds single-fault wrappers (`BrokenNeighbors(grid)`,
`BrokenTree(grid)`, ...) that each break exactly one law family: the suite's
own tests, and a provider's example of what each family catches.

A provider with a contract of its own on top of the grid contract states its
laws in its own suite: it runs `check_grid` on the grids it builds, merges the
reports, and adds its laws under families of its own, which `print_report`,
`family_status` and the test forms report after GridInterface's.
"""
module GridInterfaceConformance

using Test
using Printf
import Random
import GridInterface
using GridInterface: ncells, cell_id, cellidtypes, localindex, globalindex, convertid,
    cell_geometry, cell_boundary, cell_centroid, cell_area, cell_extent, cellshape, best_manifold,
    treeify, subtree, cellat, neighbors, ring, maxneighbors, winding, tessellation, conformity,
    SingleRing, ConvexCells, GeneralCells, Tessellating, Overlapping, Conforming, NonConforming,
    Edge, Vertex, CounterClockwise, Clockwise, Unordered
const STI = GridInterface.STI
const Structured = GridInterface.Structured
import GeometryOps as GO
using GeometryOps.UnitSpherical: UnitSphericalPoint, SphericalCap, spherical_distance
import GeometryOpsCore as GOC
using GeometryOpsCore: Planar, Spherical
import Extents
import GeoInterface as GI

export check_grid, test_grid, check_laziness,
    print_report, family_status, ConformanceReport, fallback_verbs, has_nonfallback_method, DEFAULT_SEED,
    Mocks

include("report.jl")
include("helpers.jl")
include("families.jl")
include("laziness.jl")
include("mocks.jl")

end
