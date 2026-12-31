module StructuredDefaultsTests
using Test, GeometryOps, GridInterfaceConformance
import GridInterface
import GridInterface.Structured
import GeometryOpsCore as GOC
import GeoInterface as GI
import Extents

struct SharedDefaults{P}
    points::P
end
Structured.@structured_quadrilateral SharedDefaults
GOC.best_manifold(::SharedDefaults) = GOC.Planar()
Structured.facesize(g::SharedDefaults, f) = (size(g.points, 1)-1, size(g.points, 2)-1)
Structured.facevertex(g::SharedDefaults, f, a, b) = g.points[a,b]

struct MultiDefaults
    sizes::Vector{Tuple{Int,Int}}
end
Structured.@structured_quadrilateral MultiDefaults
GOC.best_manifold(::MultiDefaults) = GOC.Planar()
Structured.nfaces(g::MultiDefaults) = length(g.sizes)
Structured.facesize(g::MultiDefaults, f) = g.sizes[f]
Structured.facevertex(g::MultiDefaults, f, a, b) = (Float64(200*f+a), Float64(b))

struct ReversedDefaults{G}
    grid::G
end
Structured.@structured_quadrilateral ReversedDefaults
GOC.best_manifold(g::ReversedDefaults) = GOC.best_manifold(g.grid)
Structured.facesize(g::ReversedDefaults, f) = Structured.facesize(g.grid, f)
Structured.facevertex(g::ReversedDefaults, f, a, b) = Structured.facevertex(g.grid, f, a, b)
Structured.faceindex(g::ReversedDefaults, f, i, j) = GridInterface.ncells(g)+1-Structured.faceindex(g.grid, f, i, j)
Structured.facecell(g::ReversedDefaults, k) = Structured.facecell(g.grid, GridInterface.ncells(g)+1-k)
Structured.facecolumnmajor(::ReversedDefaults, f) = false

struct StoredDefaults{M,P}
    manifold::M
    polygons::P
end
Structured.@lattice StoredDefaults
GOC.best_manifold(g::StoredDefaults) = g.manifold
Structured.facesize(g::StoredDefaults, f) = size(g.polygons)
GridInterface.cell_geometry(g::StoredDefaults, k::Integer) = g.polygons[k]

struct ForeignRaster{P}
    points::P
end
GOC.best_manifold(::ForeignRaster) = GOC.Planar()
Structured.facesize(g::ForeignRaster, f) = (size(g.points,1)-1, size(g.points,2)-1)
Structured.facevertex(g::ForeignRaster, f, a, b) = g.points[a,b]

@testset "optional face numbering and storage-only grids" begin
    shared = SharedDefaults([(Float64(i),Float64(j)) for i in 0:4,j in 0:3])
    multi = MultiDefaults([(2,3),(5,1),(1,4)])
    reversed = ReversedDefaults(shared)
    @test Structured.nfaces(shared) == 1
    @test GridInterface.ncells(shared) == 12 && GridInterface.ncells(multi) == 15
    @test Structured.facecell(multi,7) == (2,1,1)
    @test Structured.facecell(multi,12) == (3,1,1)
    for g in (shared,multi,reversed)
        @test all(k -> Structured.faceindex(g,Structured.facecell(g,k)...) == k, 1:GridInterface.ncells(g))
        @test @inferred(Structured.facecell(g,2)) isa NTuple{3,Int}
        @test @inferred(Structured.faceindex(g,1,2,1)) isa Int
        @test sort!(collect(GridInterface.subtree_indices(GridInterface.treeify(g)))) ==
            collect(1:GridInterface.ncells(g))
        tiles = GridInterface.chunks(g,(2,2))
        @test sort!(vcat([collect(GridInterface.parentindices(c)) for c in tiles]...)) ==
            collect(1:GridInterface.ncells(g))
        @test all(c -> issorted(GridInterface.parentindices(c)),tiles)
        @test all(k -> k in GridInterface.parentindices(tiles[GridInterface.chunkat(tiles,k)]),
            1:GridInterface.ncells(g))
        @test_throws BoundsError GridInterface.cell_boundary(g,0)
        @test_throws BoundsError GridInterface.cell_boundary(g,GridInterface.ncells(g)+1)
        @test isempty([r for r in check_grid(g).results if r.status === :fail])
    end
    @test Structured.faceindex(reversed,1,1,1) == 12
    @test Structured.facecell(reversed,1) == (1,4,3)
    foreign = ForeignRaster(shared.points)
    # the face hooks alone make no grid: without the macro no verb has a method
    @test !Structured.is_structured_quadrilateral_grid(foreign) && !Structured.islattice(foreign) && !GridInterface.isgrid(foreign)
    @test_throws MethodError GridInterface.ncells(foreign)

    outer = [(0.,0.),(4.,0.),(4.,4.),(0.,4.),(0.,0.)]
    hole = [(1.,1.),(1.,3.),(3.,3.),(3.,1.),(1.,1.)]
    p = GI.Polygon([outer,hole])
    stored = StoredDefaults(GOC.Planar(),fill(p,3,3))
    @test GridInterface.cellshape(stored) isa GridInterface.GeneralCells
    @test GridInterface.conformity(stored) isa GridInterface.NonConforming
    @test !GridInterface.has_analytic_neighbors(stored) && !GridInterface.has_analytic_vertices(stored) &&
        !GridInterface.has_analytic_location(stored)
    @test GridInterface.maxneighbors(stored,GridInterface.Edge()) === nothing
    @test GridInterface.maxneighbors(stored,GridInterface.Vertex()) === nothing
    @test_throws ArgumentError GridInterface.cell_boundary(stored,1)
    @test_throws ArgumentError GridInterface.cell_corners(stored,1)
    @test GridInterface.cellat(stored,(0.5,0.5)) == 1
    @test GridInterface.cellat(stored,(2.,2.)) === nothing
    @test Structured.blockextent(stored,1,1:3,1:3) == GridInterface.cell_extent(stored,1)
    @test_throws ArgumentError Structured.blockextent(stored,1,1:0,1:3)
    @test_throws ArgumentError Structured.blockextent(stored,1,1:3,1:0)
    @test_throws ArgumentError Structured.blockextent(StoredDefaults(GOC.Spherical(),stored.polygons),1,1:3,1:3)
    # A cell's matrix index does not imply geometric proximity to the block perimeter.
    stored.polygons[2,2] = GI.Polygon([[(100.,100.),(101.,100.),(101.,101.),(100.,101.),(100.,100.)]])
    expected = Extents.Extent(X=(0.,101.),Y=(0.,101.))
    @test Structured.blockextent(stored,1,1:3,1:3) == expected
    @test GridInterface.grid_extent(GridInterface.chunks(stored,(3,3))[1]) == expected
    @test sort!(collect(GridInterface.subtree_indices(GridInterface.treeify(stored)))) == collect(1:9)
end
end
