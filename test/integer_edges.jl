# A grid of integer coordinates answers as the same grid of floats does.
@testset "integer edges" begin
    topoint = GO.UnitSphereFromGeographic()
    near(a, b) = all(isapprox.(Tuple(a), Tuple(b); atol=1e-12))
    nearring(a, b) = length(a) == length(b) && all(splat(near), zip(a, b))
    plane, sphere = GOC.Planar(), GOC.Spherical(radius=1.0)
    corners(T) = [(T(i), T(j)) for i in 0:3, j in 0:3]
    ring_of(g, i) = collect(GI.getpoint(GI.getexterior(cell_geometry(g, i))))
    polygons(g) = [cell_geometry(g, i) for i in 1:ncells(g)]
    planar = [(0.5, 0.5), (1.5, 1.5), (2.2, 0.7), (1.0, 2.0), (3.0, 3.0), (4.0, 1.0)]
    lonlat = topoint.([(5.0, 5.0), (15.0, 12.0), (29.0, 1.0), (-170.0, 80.0)])
    cases = [
        ("planar ranges", RegularGrid(plane, 0:3, 0:3), RegularGrid(plane, 0.0:3.0, 0.0:3.0), planar),
        ("planar vectors", RegularGrid(plane, [0, 1, 3], [0, 2, 3]), RegularGrid(plane, [0.0, 1.0, 3.0], [0.0, 2.0, 3.0]), planar),
        ("one integer axis", RegularGrid(plane, 0:3, 0.0:3.0), RegularGrid(plane, 0.0:3.0, 0.0:3.0), planar),
        ("corner matrix", CellBasedGrid(corners(Int)), CellBasedGrid(corners(Float64)), planar),
        ("polygons", PolygonVectorGrid(plane, polygons(RegularGrid(0:3, 0:3))),
            PolygonVectorGrid(plane, polygons(RegularGrid(0.0:3.0, 0.0:3.0))), planar),
        ("regional degrees", RegularGrid(sphere, 0:10:30, 0:10:30), RegularGrid(sphere, 0.0:10.0:30.0, 0.0:10.0:30.0), lonlat),
        ("global degrees", RegularGrid(sphere, -180:30:180, -90:30:90), RegularGrid(sphere, -180.0:30.0:180.0, -90.0:30.0:90.0), lonlat),
    ]
    @testset "$name" for (name, whole, float, points) in cases
        some = [1, 2, 4]
        pairs = [(whole, float), (subset(whole, some), subset(float, some)),
                 (GridInterface.dual(whole), GridInterface.dual(float)),
                 (GridInterface.dual(subset(whole, some)), GridInterface.dual(subset(float, some)))]
        for (a, b) in pairs
            @test ncells(a) == ncells(b)
            cells = 1:ncells(a)
            @test all(i -> nearring(cell_boundary(a, i), cell_boundary(b, i)), cells)
            @test all(i -> nearring(cell_corners(a, i), cell_corners(b, i)), cells)
            @test all(i -> near(cell_centroid(a, i), cell_centroid(b, i)), cells)
            @test all(i -> cell_area(a, i) ≈ cell_area(b, i), cells)
            @test all(i -> nearring(ring_of(a, i), ring_of(b, i)), cells)
            @test all(i -> collect(neighbors(a, i)) == collect(neighbors(b, i)), cells)
            @test all(p -> cellat(a, p) == cellat(b, p), points)
            @test leaves(treeify(a)) == cells
        end
        @test nvertices(whole) == nvertices(float)
        @test all(v -> near(vertex_point(whole, v), vertex_point(float, v)), 1:nvertices(whole))
        @test all(v -> collect(vertex_cells(whole, v)) == collect(vertex_cells(float, v)), 1:nvertices(whole))
        @test all(p -> GridInterface.vertexat(whole, p) == GridInterface.vertexat(float, p), points)
    end
    # the dual of an integer grid has the centroids and the edge midpoints as they are
    d = GridInterface.dual(RegularGrid(plane, 0:3, 0:3))
    @test eltype(cell_boundary(d, 1)) == NTuple{2,Float64}
    @test sum(cell_area(d, v) for v in 1:ncells(d)) ≈ 9
end
