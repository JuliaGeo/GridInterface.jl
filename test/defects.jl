# Each test states the right answer for a defect. `@test_broken` marks one that is still there.

# A wrapped grid that answers `query_candidates` itself.
struct OwnCandidates
    grid::RegularGrid
end
GridInterface.isgrid(::OwnCandidates) = true
GridInterface.ncells(g::OwnCandidates) = ncells(g.grid)
GOC.best_manifold(g::OwnCandidates) = best_manifold(g.grid)
GridInterface.cellshape(::OwnCandidates) = ConvexCells()
GridInterface.cell_boundary(g::OwnCandidates, i::Integer) = cell_boundary(g.grid, i)
GridInterface.query_candidates(::OwnCandidates, region) = [1, 2, 3]

# A grid whose cells meet at hanging vertices, as it declares.
struct HangingVertices
    grid::RegularGrid
end
GridInterface.isgrid(::HangingVertices) = true
GridInterface.ncells(g::HangingVertices) = ncells(g.grid)
GOC.best_manifold(g::HangingVertices) = best_manifold(g.grid)
GridInterface.cellshape(::HangingVertices) = ConvexCells()
GridInterface.cell_boundary(g::HangingVertices, i::Integer) = cell_boundary(g.grid, i)
GridInterface.Vertices.conformity(::HangingVertices) = GridInterface.NonConforming()

@testset "defects" begin
    plane, sphere = GOC.Planar(), GOC.Spherical()
    topoint = GO.UnitSphereFromGeographic()
    lonlat(x, y) = topoint((Float64(x), Float64(y)))
    antipode(p) = UnitSphericalPoint(-p[1], -p[2], -p[3])
    closed(points) = GI.LinearRing([points; points[1:1]])
    polygon(rings...) = GI.Polygon([closed(r) for r in rings])
    refuses(f) = try f(); false catch e; e isa ArgumentError end
    within(e, p) = GO.UnitSpherical.spherical_distance(e.point, p) <= e.radius
    unit = RegularGrid(0.0:4.0, 0.0:4.0)
    globe = RegularGrid(sphere, -180.0:10.0:180.0, -90.0:10.0:90.0)
    box = Extents.Extent(X=(0.2, 0.4), Y=(0.2, 0.4))
    cells_of(g) = [polygon(collect(cell_boundary(g, i))) for i in 1:ncells(g)]

    @testset "axes of a RegularGrid" begin
        # an axis may descend, and the cells are numbered along it (axis_directions.jl)
        @test all(RegularGrid(sphere, -180.0:10.0:180.0, 90.0:-10.0:-90.0).collapsed)
        @test RegularGrid(sphere, 180.0:-10.0:-180.0, -90.0:10.0:90.0).periodic[1]
        @test refuses(() -> RegularGrid([0.0, 2.0, 1.0, 3.0], 0.0:4.0))
        @test refuses(() -> RegularGrid([3.0, 1.0, 2.0, 0.0], 0.0:4.0))
        @test refuses(() -> RegularGrid(0.0:4.0, [0.0, 1.0, 1.0, 2.0]))     # a row of no height
        @test refuses(() -> RegularGrid(sphere, 380.0:-10.0:0.0, -90.0:10.0:90.0))
        @test refuses(() -> RegularGrid(sphere, 360.0:-180.0:0.0, -90.0:90.0:90.0))
        @test refuses(() -> RegularGrid([0.0, NaN, 2.0], 0.0:4.0))
        @test refuses(() -> RegularGrid(Float64[], 0.0:4.0))
        # 380° of longitude: cells would overlap
        @test refuses(() -> RegularGrid(sphere, 0.0:10.0:380.0, -90.0:10.0:90.0))
        # an axis that closes on itself to the tolerance of `periodic` covers the circle
        nearly = RegularGrid(sphere, [0.0, 120.0, 240.0, 360.0 - 1e-8], [-90.0, 0.0, 90.0])
        @test nearly.periodic[1]
        @test isglobal(nearly)
        # one or two columns around the globe: no geodesic ring bounds such a cell
        @test refuses(() -> RegularGrid(sphere, 0.0:180.0:360.0, -90.0:90.0:90.0))
        @test refuses(() -> RegularGrid(sphere, 0.0:360.0:360.0, -90.0:90.0:90.0))
        @test refuses(() -> gridify((DD.X([90.0, 270.0]), DD.Y(-85.0:10.0:85.0))))
        @test sum(i -> cell_area(RegularGrid(sphere, 0.0:120.0:360.0, -90.0:90.0:90.0), i), 1:6) ≈ 4π * sphere.radius^2
        @test ncells(RegularGrid(0.0:400.0:800.0, 0.0:4.0)) == 8            # a plane has no such limit
    end

    @testset "a longitude on the axis is not shifted" begin
        x = collect(range(-180.0, 180.0; length=4321))
        for k in 2:10:4320, v in (prevfloat(x[k]), x[k], nextfloat(x[k]))
            @test Structured._axisfloor(x, v, 360.0) == Structured._axisfloor(x, v, nothing)
        end
        @test Structured._axisfloor([0.0, 90.0, 180.0, 270.0, 360.0], -45.0, 360.0) == 4
        for x in (0.0:4, collect(0.0:4))
            @test cellat(RegularGrid(x, x), (-0.0, -0.0)) == 1
        end
    end

    @testset "lon/lat boxes on the sphere" begin
        band = Extents.Extent(X=(-180.0, 180.0), Y=(-60.0, 60.0))
        @test query(globe, CentroidIn(band)) == 109:540
        @test issubset(109:540, query(globe, band))
        @test issubset(109:540, query_candidates(globe, band))
        most = Extents.Extent(X=(-170.0, 170.0), Y=(-80.0, 80.0))
        @test cellat(globe, lonlat(5, 5)) in query(globe, most)
        # every kind of box against the longitudes and latitudes of the centroids
        place = [GO.UnitSpherical.GeographicFromUnitSphere()(cell_centroid(globe, i)) for i in 1:ncells(globe)]
        for (x0, x1) in ((-180, 180), (0, 360), (-170, 170), (-120, 120), (-91, 91), (0, 350), (-180, 0), (20, 50), (170, 190)),
            (y0, y1) in ((-90, 90), (-60, 60), (-80, 80), (-90, 21), (-21, 90), (30, 60), (60, 90), (-90, -60))
            b = Extents.Extent(X=(Float64(x0), Float64(x1)), Y=(Float64(y0), Float64(y1)))
            inside = [i for (i, (lon, lat)) in enumerate(place) if y0 < lat < y1 && mod(lon - x0, 360) < x1 - x0]
            @test query(globe, CentroidIn(b)) == inside
            hit = query(globe, b)
            @test issubset(inside, hit) && issubset(hit, query_candidates(globe, b))
            @test issubset(query(globe, Within(b)), inside) && query(globe, Disjoint(b)) == setdiff(1:ncells(globe), hit)
        end
        whole = Extents.Extent(X=(-180.0, 180.0), Y=(-90.0, 90.0))
        @test query(globe, Within(whole)) == query(globe, whole) == 1:ncells(globe) && isempty(query(globe, Contains(whole)))
        @test refuses(() -> query(globe, Extents.Extent(X=(170.0, -170.0), Y=(0.0, 10.0))))
        # the order of the names in an extent carries no meaning
        xy = Extents.Extent(X=(0.0, 20.0), Y=(0.0, 20.0))
        yx = Extents.Extent(Y=(0.0, 20.0), X=(0.0, 20.0))
        @test query(globe, yx) == query(globe, xy)
        @test query_candidates(globe, yx) == query_candidates(globe, xy)
    end

    @testset "Within a region with a notch or a hole" begin
        notched = polygon([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (2.0, 1.0), (2.0, 0.0), (3.0, 0.0), (3.0, 2.0), (0.0, 2.0)])
        bar = PolygonVectorGrid(plane, [polygon([(0.0, 0.0), (3.0, 0.0), (3.0, 1.0), (0.0, 1.0)])])
        @test isempty(query(bar, Within(notched)))
        holed = polygon([(-1.0, -1.0), (4.0, -1.0), (4.0, 4.0), (-1.0, 4.0)], [(1.0, 1.0), (1.0, 2.0), (2.0, 2.0), (2.0, 1.0)])
        @test !(5 in query(RegularGrid(0.0:3.0, 0.0:3.0), Within(holed)))
        # the same on the sphere, and regions that share edges with the cells they hold
        corner(x, y) = lonlat(x, y)
        gap = polygon([corner(0, 0), corner(40, 0), corner(40, 40), corner(0, 40)], [corner(10, 10), corner(10, 20), corner(20, 20), corner(20, 10)])
        inner = RegularGrid(sphere, 0.0:10.0:40.0, 0.0:10.0:40.0)
        @test !(6 in query(inner, Within(gap))) && 7 in query(inner, Within(gap))
        @test query(inner, Within(polygon(collect(cell_boundary(inner, 6))))) == [6] == query(inner, Contains(polygon(collect(cell_boundary(inner, 6)))))
        tilt(x, y) = (5.0e6 + 0.3x - 0.1y, 4.0e6 + 0.1x + 0.3y)          # metres of a map projection
        rotated = CellBasedGrid([tilt(x, y) for x in 0:4, y in 0:4])
        block = polygon([tilt(1, 1), tilt(2, 1), tilt(3, 1), tilt(3, 2), tilt(3, 3), tilt(2, 3), tilt(1, 3), tilt(1, 2)])
        @test query(rotated, Within(block)) == [6, 7, 10, 11]
        ell = polygon([(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 2.0), (0.0, 2.0)])
        @test query(unit, Within(ell)) == [1, 2, 5]
        @test query(PolygonVectorGrid(plane, [ell]; cellshape=SimpleCells()), Contains(polygon([(1.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0)]))) == Int[]
    end

    @testset "extents" begin
        # a Float32 cell 1e-4° wide
        small = RegularGrid(sphere, Float32[10, 10.0001], Float32[40, 40.0001])
        e = cell_extent(small, 1)
        spread(p) = GO.UnitSpherical.spherical_distance(UnitSphericalPoint(Float64.(Tuple(e.point))...), UnitSphericalPoint(Float64.(Tuple(p))...))
        @test all(p -> spread(p) <= e.radius, cell_boundary(small, 1))
        # one face that reaches 150° from the pole: its border surrounds the small side
        vertex(u, v) = (r = hypot(u, v) * 150 / sqrt(2); lonlat(atand(v, u), 90 - r))
        disc = CellBasedGrid([vertex(u, v) for u in range(-1, 1; length=13), v in range(-1, 1; length=13)])
        @test within(grid_extent(disc), lonlat(0, 90))
        @test within(grid_extent(chunks(disc)[1]), lonlat(0, 90))
        # the corners of the eight octants sum to zero, so they have no mean direction
        octants = [s > 0 ? polygon([lonlat(a, 0), lonlat(a + 90, 0), lonlat(0, 90)]) :
                           polygon([lonlat(a + 90, 0), lonlat(a, 0), lonlat(0, -90)]) for a in 0:90:270, s in (1, -1)]
        stored = ExplicitPolygonGrid(sphere, octants)
        @test within(grid_extent(stored), lonlat(45, 45))
        # a block wider than a hemisphere: the cap around its vertices need not hold its edges
        quarter = ExplicitPolygonGrid(sphere, reshape(cells_of(globe), 36, 18)[:, 1:12])
        @test (e = grid_extent(quarter); e.radius <= π / 2 || e.radius >= π)
        # every cell that touches the region is a candidate, whatever its own extent does
        centers = [(x, y) for x in -175:25:175 for y in -80:7:80]
        for g in (globe, CellBasedGrid([Structured.facevertex(globe, 1, a, b) for a in 1:37, b in 1:19]), PolygonVectorGrid(sphere, cells_of(globe)))
            @test all(centers) do (x, y)
                found = query_candidates(g, GridInterface.SphericalCap(lonlat(x, y), 0.02))
                inside = [lonlat(x + a / cosd(y), y + b) for a in (-0.7, 0, 0.7), b in (-0.7, 0, 0.7)]
                all(i -> i in found || !any(p -> cell_contains(g, i, p), inside), 1:ncells(g))
            end
        end
    end

    @testset "spherical cells of any shape" begin
        triangle = [polygon([lonlat(0, 0), lonlat(40, 0), lonlat(0, 40)])]
        as(shape) = PolygonVectorGrid(sphere, triangle; cellshape=shape)
        @test Tuple(cell_centroid(as(GeneralCells()), 1)) == Tuple(cell_centroid(as(ConvexCells()), 1))
        # the antipode of a point on a cell's edge is far from the cell
        general = PolygonVectorGrid(sphere, cells_of(globe); cellshape=GeneralCells())
        mid(g, i) = (r = cell_boundary(g, i); p = Tuple(r[1]) .+ Tuple(r[2]); UnitSphericalPoint((p ./ sqrt(sum(abs2, p)))...))
        @test !any(i -> cell_contains(general, i, antipode(mid(globe, i))), 1:ncells(globe))
        simple = PolygonVectorGrid(sphere, cells_of(globe); cellshape=SimpleCells())
        clockwise = PolygonVectorGrid(sphere, [polygon(reverse(collect(cell_boundary(globe, i)))) for i in 1:ncells(globe)])
        for g in (general, simple, clockwise), i in 1:ncells(globe)
            r = collect(cell_boundary(globe, i))
            @test !any(p -> cell_contains(g, i, antipode(p)), (mid(globe, i), r...)) && all(p -> cell_contains(g, i, p), (mid(globe, i), r...))
        end
        # a cell wider than a hemisphere holds the antipodes of its edge
        wide = PolygonVectorGrid(sphere, [polygon([lonlat(x, -40) for x in 0:30:330])]; cellshape=SimpleCells())
        edge = mid(wide, 1)
        @test cell_contains(wide, 1, antipode(edge)) && cell_contains(wide, 1, antipode(lonlat(30, -40))) && !cell_contains(wide, 1, lonlat(0, -50))
    end

    @testset "location on the border of a region" begin
        regional = RegularGrid(sphere, 10.0:10.0:20.0, 30.0:10.0:40.0)
        @test_broken cellat(regional, lonlat(15, 40.1)) == 1            # under the edge's great circle
        @test_broken (p = lonlat(15, 30.05); cellat(regional, p) === nothing || cell_contains(regional, 1, p))
        cap = RegularGrid(sphere, 10.0:10.0:30.0, 70.0:10.0:90.0)
        @test_broken cellat(cap, lonlat(0, 90)) isa Int                 # the pole has every longitude
        one = subset(unit, 1:1)
        @test cell_contains(one, 1, (1.0, 0.5)) && cellsat(one, (1.0, 0.5)) == [1]
        # the whole grid puts that point in cell 2, so of two subsets only the one with cell 2 has it
        @test cellat(unit, (1.0, 0.5)) == 2
        @test cellat(one, (1.0, 0.5)) === nothing && cellat(subset(unit, 2:2), (1.0, 0.5)) == 1
    end

    @testset "neighbours across a gap of one rounding" begin
        x = 3 * 0.1                                                     # 0.30000000000000004
        left = polygon([(0.0, 0.0), (0.3, 0.0), (0.3, 1.0), (0.0, 1.0)])
        right = polygon([(x, 0.0), (0.6, 0.0), (0.6, 1.0), (x, 1.0)])
        g = PolygonVectorGrid(plane, [left, right])
        @test neighbors(g, 1) == [2] && neighbors(g, 2) == [1]
    end

    @testset "containment in small planar cells" begin
        tilted = CellBasedGrid([(1e-7 * (i + j), 1e-7 * (j - i)) for i in 0:3, j in 0:3])
        @test length(cellsat(tilted, (1.2e-7, 1e-9))) == 1
        # every predicate answers as it does for the same picture at unit size
        answers = map((1.0, 1e-7)) do s
            g = CellBasedGrid([(s * (i + j), s * (j - i)) for i in 0:5, j in 0:5])
            region = polygon([(s * x, s * y) for (x, y) in ((1.3, -2.1), (6.7, -1.9), (5.8, 2.6), (2.2, 1.7))])
            [query(g, p(region)) for p in (Intersects, Within, CoveredBy, Disjoint, CentroidIn)]
        end
        @test answers[1] == answers[2] && !isempty(answers[1][2])
    end

    @testset "orientation of a CellBasedGrid" begin
        @test refuses(() -> CellBasedGrid([lonlat(10i, -10j) for i in 0:3, j in 0:3]))
        @test refuses(() -> CellBasedGrid([(i, -j) for i in 0:3, j in 0:3]))
        # cells without area, here a pole row and a row of no points, say nothing of the orientation
        masked = [j == 0 ? lonlat(0, -90) : j == 1 ? UnitSphericalPoint(NaN, NaN, NaN) : lonlat(10i, 10j) for i in 0:3, j in 0:4]
        @test ncells(CellBasedGrid(masked)) == 12
    end

    @testset "subsets, tiles and wrappers" begin
        hanging = HangingVertices(unit)
        @test conformity(hanging) isa NonConforming
        @test conformity(subset(hanging, 1:4)) isa NonConforming
        @test refuses(() -> dual(subset(hanging, 1:4)))
        # a tile of an array stored from north to south is not in lattice order
        array = DD.DimArray(zeros(4, 4), (DD.X(0.0:3.0), DD.Y(3.0:-1.0:0.0)))
        tile = Structured.TileIndices(gridify(array; manifold=plane), 1, 1:2, 1:2)
        @test collect(tile) == [13, 14, 9, 10]
        @test !GridInterface.is_strictly_ascending(tile)
        @test refuses(() -> Subset(tile.grid, tile))
        own = OwnCandidates(unit)
        @test_broken query_candidates(mockchunks(own, nothing), box) == query_candidates(own, box)
    end
end
