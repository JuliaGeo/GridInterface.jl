# How grids print: one line inside other displays, a few lines on their own.
@testset "show" begin
    line(g) = sprint(show, g)
    text(g) = sprint(show, MIME"text/plain"(), g)
    unit = GOC.Spherical(radius=1.0)
    sphere = RegularGrid(unit, -180:10:180, -90:10:90)
    plane = RegularGrid(0:3, [0.0, 1.0, 2.5])
    polys = [cell_geometry(plane, i) for i in 1:6]
    bag = PolygonVectorGrid(GOC.Planar(), polys)
    points = [GO.UnitSphereFromGeographic()((x, y)) for x in 0:3, y in 0:2]
    lonlat = "RegularGrid(36×18 cells on Spherical(radius = 1.0))"
    dims = gridify(zeros(DD.Y(89.5:-1:-89.5), DD.X(-179.5:179.5)))

    # (grid, its line, its manifold, its cell count)
    cases = [
        (sphere, lonlat, "Spherical(radius = 1.0)", "36×18 cells"),
        (plane, "RegularGrid(3×2 cells on Planar())", "Planar()", "3×2 cells"),
        (CellBasedGrid(unit, points), "CellBasedGrid(3×2 cells on Spherical(radius = 1.0))", "Spherical(radius = 1.0)", "3×2 cells"),
        (ExplicitPolygonGrid(GOC.Planar(), reshape(polys, 3, 2)), "ExplicitPolygonGrid(3×2 cells on Planar())", "Planar()", "3×2 cells"),
        (bag, "PolygonVectorGrid(6 cells on Planar())", "Planar()", "6 cells"),
        (subset(sphere, 5:16), "Subset(12 cells of $lonlat)", "Spherical(radius = 1.0)", "12 of 648 cells"),
        (GridInterface.dual(sphere), "DualGrid($lonlat)", "Spherical(radius = 1.0)", "614 cells"),
        (GridAndTree(sphere), "GridAndTree($lonlat)", "Spherical(radius = 1.0)", "648 cells"),
        (GridAndGeometry(sphere), "GridAndGeometry($lonlat)", "Spherical(radius = 1.0)", "648 cells"),
        (GridAndVertices(sphere), "GridAndVertices($lonlat)", "Spherical(radius = 1.0)", "648 cells"),
        (GridAndFaceMatrices(sphere), "GridAndFaceMatrices($lonlat)", "Spherical(radius = 1.0)", "36×18 cells"),
        (mockchunks(sphere, nothing), "ChunkedGrid($lonlat)", "Spherical(radius = 1.0)", "648 cells"),
        (dims, "DimensionalGrid(180×360 (Y×X) cells on Spherical(radius = 6.3710088e6))", "Spherical(radius = 6.3710088e6)", "180×360 (Y×X) cells"),
    ]
    @testset "$(nameof(typeof(g)))" for (g, l, manifold, count) in cases
        @test line(g) == l
        t = text(g)
        @test startswith(t, "$(nameof(typeof(g))) on $manifold: $count\n")
        @test 2 <= length(split(t, '\n')) <= 5
    end

    @test text(sphere) == "RegularGrid on Spherical(radius = 1.0): 36×18 cells\n  x: -180:10:180\n  y: -90:10:90"
    @test endswith(text(plane), "\n  y: 0.0 … 2.5 (3 values)")
    @test endswith(text(dims), "\n  Y: 90.0 … -90.0 (181 values)\n  X: -180.0 … 180.0 (361 values)")
    @test endswith(text(subset(sphere, 5:16)), "\n  cells: 5:16\n  parent: $lonlat")
    @test occursin("\n  cells: none\n", text(subset(sphere, Int[])))
    @test line(subset(sphere, [3])) == "Subset(1 cell of $lonlat)"
    @test line(RegularGrid(GOC.Spherical(radius=1.0, oriented=true), 0:3, 0:2)) ==
          "RegularGrid(3×2 cells on Spherical(radius = 1.0, oriented = true))"
    # a grid type without a `show` of its own prints no fields inside another grid
    @test line(GridAndTree(TinyPlanar(4, 3))) == "GridAndTree(TinyPlanar(12 cells on Planar()))"
    @test line(subset(subset(sphere, 1:9), 2:3)) == "Subset(2 cells of Subset(9 cells of $lonlat))"
    @test occursin(line(plane), line([plane]))
end
