# The read of a cell's polygon from a stored structured grid: what it skips must not change what it returns.

@testset "cell reads from stored structured grids" begin
    RP = GridInterface.Geometry.ring_polygon
    CR = GridInterface.Geometry.ClosedRing
    OV = GridInterface.Geometry.OneVector
    generic(g, k) = ((f, i, j) = Structured.facecell(g, k); Structured.Corners(Structured._lattice_corners(g, f, i, j)))

    @testset "the polygon is the one GeoInterface's constructors build" begin
        plane = Structured.Corners(((0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)))
        pole = UnitSphericalPoint(0.0, 0.0, -1.0)
        sphere = Structured.Corners((pole, pole, UnitSphericalPoint(1.0, 0.0, 0.0), UnitSphericalPoint(0.0, 1.0, 0.0)))
        other = [(0.0f0, 0.0f0), (1.0f0, 0.0f0), (0.0f0, 1.0f0)]         # not a grid's point type: GeoInterface's own path
        for ring in (plane, sphere, other, SRing(((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))))
            built = GI.Polygon(OV(GI.LinearRing(CR(ring))))
            @test typeof(RP(ring)) === typeof(built)
            @test collect(GI.getpoint(GI.getexterior(RP(ring)))) == collect(GI.getpoint(GI.getexterior(built)))
            @test GI.is3d(RP(ring)) == GI.is3d(built) && GI.ismeasured(RP(ring)) == GI.ismeasured(built)
        end
        @test RP(plane) === GI.Polygon(OV(GI.LinearRing(CR(plane)))) && RP(sphere) === GI.Polygon(OV(GI.LinearRing(CR(sphere))))
        @test_noalloc RP(plane)
        # a ring of two points is a polygon to GeoInterface; one point or none is not
        two = Structured.Corners(((0.0, 0.0), (0.0, 0.0), (0.0, 0.0), (0.0, 1.0)))
        @test length(two) == 2 && RP(two) === GI.Polygon(OV(GI.LinearRing(CR(two))))
        none = Structured.Corners(((0.0, 0.0), (0.0, 0.0), (0.0, 0.0), (0.0, 0.0)))
        @test length(none) == 0
        @test_throws ArgumentError RP(none)
        @test_throws "a ring of 0 distinct points is no polygon" RP(none)
    end

    @testset "a planar axis pair skips the test of the sides only where no side can collapse" begin
        regular = RegularGrid(collect(0.0:0.5:4.0), collect(-1.0:0.25:1.0))
        @test regular.distinct
        # neighbouring values within the tolerance, in one order only, and equal
        tight = RegularGrid([0.0, nextfloat(1e-12), 1.0, 2.0], [0.0, 1.0, 2.0])
        @test !GridInterface.Geometry._nearcoord(0.0, nextfloat(1e-12)) && GridInterface.Geometry._nearcoord(nextfloat(1e-12), 0.0)
        repeated = RegularGrid([0.0, 1.0, 2.0], [0.0, 1.0, 1.0, 2.0])
        close = RegularGrid([0.0, 1.0, 1.0 + 1e-13, 2.0], [0.0, 1.0])
        @test !tight.distinct && !repeated.distinct && !close.distinct
        descending = RegularGrid([3.0, 2.0, 1.0], [0.0, 1.0])
        integers = RegularGrid(0:4, 0:3)
        @test descending.distinct && integers.distinct
        for g in (regular, tight, repeated, close, descending, integers)
            @test all(k -> cell_boundary(g, k) === generic(g, k), 1:ncells(g))
            @test all(k -> cell_corners(g, k) === generic(g, k), 1:ncells(g))
            @test all(k -> length(generic(g, k)) < 2 || cell_geometry(g, k) === RP(generic(g, k)), 1:ncells(g))
        end
        @test length(cell_boundary(tight, 1)) == 3 && length(cell_boundary(repeated, 3)) == 2 && length(cell_boundary(close, 2)) == 2
        @test all(k -> length(cell_boundary(regular, k)) == 4, 1:ncells(regular))
        # the five-argument constructor finds the flag itself
        @test RegularGrid(GOC.Planar(), [0.0, 1.0], [0.0, 0.0], (false, false), (false, false)).distinct == false
        @test_noalloc cell_geometry(regular, 7)
        @test @inferred(cell_geometry(regular, 7)) == cell_geometry(regular, 7)
    end

    @testset "a pole cell keeps its three corners" begin
        for g in (RegularGrid(GOC.Spherical(), collect(-180.0:30.0:180.0), collect(-90.0:30.0:90.0)),
                  CellBasedGrid([GO.UnitSphereFromGeographic()((lo, la)) for lo in -180.0:30.0:180.0, la in -90.0:30.0:90.0]))
            ni, nj = Structured.facesize(g, 1)
            @test all(k -> cell_boundary(g, k) === generic(g, k), 1:ncells(g))
            @test all(i -> length(cell_boundary(g, i)) == 3, 1:ni)                                  # the south row
            @test all(i -> cell_boundary(g, i).sides == (2, 3, 4, 0), 1:ni)
            @test all(i -> cell_boundary(g, (nj - 1) * ni + i).sides == (1, 2, 4, 0), 1:ni)         # the north row
            @test all(k -> length(cell_boundary(g, k)) == 4, ni+1:(nj-1)*ni)
            @test GI.npoint(cell_geometry(g, 1)) == 4 && GI.npoint(cell_geometry(g, ni + 1)) == 5
        end
    end

    @testset "what the stored grids declare" begin
        sphere = RegularGrid(GOC.Spherical(), collect(-180.0:30.0:180.0), collect(-90.0:30.0:90.0))
        plane = RegularGrid(collect(0.0:4.0), collect(0.0:3.0))
        # a spherical axis pair computes each vertex from its longitude and latitude; the others read memory
        @test has_expensive_cell_geometry(sphere) && !has_expensive_cell_geometry(plane)
        @test !has_expensive_cell_geometry(CellBasedGrid([(Float64(i), Float64(j)) for i in 0:3, j in 0:2]))
        # the planar axis pair's block extent is the hook, four reads
        slot = Structured._gridslot(which(Structured.blockextent, Tuple{typeof(plane),Int,UnitRange{Int},UnitRange{Int}}))
        @test slot <: RegularGrid && slot !== Any
        @test Structured.blockextent(plane, 1, 2:3, 1:2) === Extents.Extent(X=(1.0, 3.0), Y=(0.0, 2.0))
        @test cell_extent(plane, 6) === Extents.Extent(X=(1.0, 2.0), Y=(1.0, 2.0))
        @test Structured.blockextent(plane, 1, 2:3, 1:2) == Structured.structured_blockextent(plane, 1, 2:3, 1:2)
        @test Structured.blockextent(sphere, 1, 2:3, 1:2) === Structured.structured_blockextent(sphere, 1, 2:3, 1:2)
    end
end
