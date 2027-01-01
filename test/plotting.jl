# Plots of grids. No backend is loaded: a figure can be built and inspected without one.
# `grids.jl` is included before this file.
import Makie, RecipesBase

# The same type twice: one stays without plots, the other gets them from the macros.
for T in (:UnplottedGrid, :MacroGrid)
    @eval begin
        struct $T end
        GridInterface.isgrid(::$T) = true
        GridInterface.ncells(::$T) = 2
        GOC.best_manifold(::$T) = GOC.Planar()
        GridInterface.cellshape(::$T) = ConvexCells()
        GridInterface.cell_boundary(::$T, i::Integer) =
            [(i - 1.0, 0.0), (i - 0.0, 0.0), (i - 0.0, 1.0), (i - 1.0, 1.0)]
    end
end
GridInterface.@enable_makie Makie MacroGrid
GridInterface.@enable_plots RecipesBase MacroGrid

plotted(plt) = plt[1][]                                  # what the plot draws, after conversion
nrings(points) = count(p -> any(isnan, p), points) + 1   # Makie separates outlines with NaN
recipe(args...) = only(RecipesBase.apply_recipe(Dict{Symbol,Any}(), args...)).args[1]

@testset "plotting" begin
    lonlatpoint = GO.UnitSphereFromGeographic()
    square(f, x, y) = GI.Polygon([GI.LinearRing(f.([(x, y), (x + 10.0, y), (x + 10.0, y + 10.0), (x, y + 10.0), (x, y)]))])
    function owngrids(m, f)
        regular = RegularGrid(m, 0:10:40, 0:10:30)
        return [regular, CellBasedGrid(m, [f((x, y)) for x in 0.0:10:40, y in 0.0:10:30]),
            Structured.ExplicitPolygonGrid(m, [square(f, x, y) for x in 0.0:10:30, y in 0.0:10:20]),
            PolygonVectorGrid(m, [square(f, x, 0.0) for x in 0.0:10:30]),
            subset(regular, [2, 3, 7]), dual(regular), GridAndTree(regular), GridAndGeometry(regular),
            GridAndVertices(regular), Structured.GridAndFaceMatrices(regular), mockchunks(regular, nothing)]
    end
    @testset "$(nameof(typeof(m))) $(nameof(typeof(g)))" for (m, f) in ((GOC.Planar(), identity), (GOC.Spherical(), lonlatpoint)),
            g in owngrids(m, f)
        n = ncells(g)
        plt = Makie.poly(g; color=1:n).plot
        @test plt isa Makie.Poly && length(plotted(plt)) == n
        @test Makie.plot(g).plot isa Makie.Poly
        outlines = Makie.lines(g).plot
        @test outlines isa Makie.Lines && nrings(plotted(outlines)) == n
        @test GI.ngeom(recipe(g)) == n
        # every cell in its place, in degrees on the sphere
        for (i, p) in enumerate(plotted(plt))
            cell = cell_geometry(g, i)
            m isa GOC.Spherical && (cell = GO.transform(GO.GeographicFromUnitSphere(), cell))
            @test all(splat(isapprox), zip(Iterators.flatten(GI.getpoint(p)), Iterators.flatten(GI.getpoint(cell))))
        end
    end

    @testset "chosen cells, in the order given" begin
        g = RegularGrid(0:10:40, 0:10:30)
        polygons = plotted(Makie.poly(g).plot)
        around = neighbors(g, 6)      # a `SmallVector`, in ring order
        @test !issorted(around)
        for cells in (around, collect(around), 2:5, 7)
            @test plotted(Makie.poly(g, cells; color=1:length(cells)).plot) == polygons[vec(collect(cells))]
            @test nrings(plotted(Makie.lines(g, cells).plot)) == length(cells)
            @test Makie.plot(g, cells).plot isa Makie.Poly
            @test GI.ngeom(recipe(g, cells)) == length(cells)
        end
    end

    @testset "holes and several parts" begin
        ring(x, y, s) = GI.LinearRing([(x, y), (x + s, y), (x + s, y + s), (x, y + s), (x, y)])
        holed = GI.Polygon([ring(0.0, 0.0, 4.0), ring(1.0, 1.0, 2.0)])
        parts = GI.MultiPolygon([GI.Polygon([ring(10.0, 0.0, 1.0)]), GI.Polygon([ring(12.0, 0.0, 1.0)])])
        g = PolygonVectorGrid(GOC.Planar(), [holed, parts])
        @test length(plotted(Makie.poly(g; color=[1, 2]).plot)) == 2
        @test GI.ngeom(recipe(g)) == 3
    end

    @testset "a grid type of one's own" begin
        @test_throws "UnplottedGrid" Makie.poly(UnplottedGrid())
        @test_throws MethodError RecipesBase.apply_recipe(Dict{Symbol,Any}(), UnplottedGrid())
        @test length(plotted(Makie.poly(MacroGrid()).plot)) == 2
        @test Makie.plot(MacroGrid()).plot isa Makie.Poly
        @test GI.ngeom(recipe(MacroGrid())) == 2
    end
end
