# `gridify`, `PolygonVectorGrid` and `GridAndGeometry`.

# A single-ring grid of its own type that declares `Overlapping()`.
struct OverlappingSquares
    rings::Vector{Vector{NTuple{2,Float64}}}
end
GridInterface.isgrid(::OverlappingSquares) = true
GridInterface.ncells(g::OverlappingSquares) = length(g.rings)
GOC.best_manifold(::OverlappingSquares) = GOC.Planar()
GridInterface.cellshape(::OverlappingSquares) = GridInterface.ConvexCells()
GridInterface.tessellation(::OverlappingSquares) = GridInterface.Overlapping()
GridInterface.cell_boundary(g::OverlappingSquares, i::Integer) = g.rings[i][1:4]

# A planar grid of hexagons that computes its ring on every call and counts the calls.
struct CountedHexes
    nx::Int
    ny::Int
    calls::Base.RefValue{Int}
end
CountedHexes(nx, ny) = CountedHexes(nx, ny, Ref(0))
GridInterface.isgrid(::CountedHexes) = true
GridInterface.ncells(g::CountedHexes) = g.nx * g.ny
GOC.best_manifold(::CountedHexes) = GOC.Planar()
GridInterface.cellshape(::CountedHexes) = GridInterface.ConvexCells()
GridInterface.has_expensive_cell_geometry(::CountedHexes) = true
function GridInterface.cell_boundary(g::CountedHexes, i::Integer)
    1 <= i <= GridInterface.ncells(g) || throw(BoundsError(g, i))
    g.calls[] += 1
    a = (i - 1) % g.nx; b = (i - 1) ÷ g.nx
    cx = sqrt(3) * (a + 0.5 * isodd(b)); cy = 1.5b
    return SRing(ntuple(k -> ((s, c) = sincospi((2k - 1) / 6); (cx + c, cy + s)), 6))
end

# A spherical ring grid that counts every ring it computes.
struct CountedRings
    grid::MinLonLat
    calls::Base.RefValue{Int}
end
CountedRings(nlon, nlat) = CountedRings(MinLonLat(nlon, nlat), Ref(0))
GridInterface.isgrid(::CountedRings) = true
GridInterface.ncells(g::CountedRings) = ncells(g.grid)
GOC.best_manifold(g::CountedRings) = GOC.best_manifold(g.grid)
GridInterface.cellshape(::CountedRings) = GridInterface.SimpleCells()
GridInterface.has_expensive_cell_geometry(::CountedRings) = true
GridInterface.cell_boundary(g::CountedRings, i::Integer) = (g.calls[] += 1; cell_boundary(g.grid, i))
# The hexagons under a grid that catches one intent itself.
struct QueryTreeHexes
    hexes::CountedHexes
end
GridInterface.isgrid(::QueryTreeHexes) = true
GridInterface.ncells(g::QueryTreeHexes) = ncells(g.hexes)
GOC.best_manifold(::QueryTreeHexes) = GOC.Planar()
GridInterface.cellshape(::QueryTreeHexes) = GridInterface.ConvexCells()
GridInterface.cell_boundary(g::QueryTreeHexes, i::Integer) = cell_boundary(g.hexes, i)
GridInterface.treeify(::QueryTreeHexes, ::GridInterface.ForQueries) = :finest

# Two objects a package owns that are not grids themselves.
struct FieldOn{G}
    grid::G
    values::Vector{Float64}
end
GridInterface.gridify(f::FieldOn) = f.grid
struct NativeBox
    nx::Int
    ny::Int
end
GridInterface.gridify(b::NativeBox) = TinyPlanar(b.nx, b.ny)

polypoints(poly) = collect(GI.getpoint(GI.getexterior(poly)))

@testset "gridify" begin
    g = TinyPlanar(3, 2)
    rg = RegularGrid(collect(0.0:1.0:4.0), collect(0.0:1.0:3.0))
    for x in (g, rg, subset(g, 2:4), GridAndTree(rg), dual(g))
        @test gridify(x) === x
    end
    @test @inferred(gridify(rg)) === rg
    @test_noalloc gridify(rg)
    for x in (1, [1.0 2.0; 3.0 4.0], TinyPlanar, "grid")
        @test_throws ArgumentError gridify(x)
    end
    @test_throws "GridInterface.gridify(::Int64)" gridify(1)
    @test_throws "isgrid" gridify(1)
    # a package's own objects: a field hands back its grid, a native grid its provider struct
    f = FieldOn(rg, zeros(ncells(rg)))
    @test !isgrid(f) && gridify(f) === rg
    @test !isgrid(NativeBox(3, 2)) && gridify(NativeBox(3, 2)) === g && isgrid(gridify(NativeBox(3, 2)))
end

@testset "PolygonVectorGrid" begin
    src = TinyPlanar(4, 3)
    polys = [cell_geometry(src, i) for i in 1:ncells(src)]
    p = PolygonVectorGrid(GOC.Planar(), polys)
    @test isgrid(p) && gridify(p) === p && !Structured.islattice(p)
    @test ncells(p) == 12 && cellshape(p) isa ConvexCells && best_manifold(p) == GOC.Planar()
    @test cell_geometry(p, 5) === polys[5] && !has_expensive_cell_geometry(p)
    @test @inferred(cell_geometry(p, 5)) === polys[5]
    @test_noalloc cell_geometry(p, 5)
    @test_throws BoundsError cell_geometry(p, 0)
    @test_throws BoundsError cell_geometry(p, 13)
    for i in 1:ncells(p)
        @test cell_extent(p, i) == cell_extent(src, i)
        @test cell_area(p, i) ≈ cell_area(src, i)
        @test collect(cell_centroid(p, i)) ≈ collect(cell_centroid(src, i))
    end
    @test collect(cell_boundary(p, 1)) == collect(cell_boundary(src, 1))
    @test cellat(p, (2.5, 1.5)) == cellat(src, (2.5, 1.5)) == 7
    @test sort(collect(neighbors(p, 6))) == sort(collect(neighbors(src, 6)))
    @test leaves(treeify(p)) == 1:12 && treeify(p) isa typeof(treeify(src))
    gt = GridAndTree(p)
    @test treeify(gt) === gt.tree && cellat(gt, (2.5, 1.5)) == 7
    @test cell_area.(p, 1:3) ≈ [1.0, 1.0, 1.0]
    @test sprint(show, p) == "PolygonVectorGrid(12 cells on Planar())"
    # the manifold is required: nothing is guessed from the points
    @test_throws MethodError PolygonVectorGrid(polys)
    # any GeoInterface polygon, holes and multipolygons included
    bag = PolygonBag()
    pb = PolygonVectorGrid(GOC.Planar(), bag.geoms)
    @test cell_area(pb, 3) ≈ cell_area(bag, 3) ≈ 12.0 && cell_extent(pb, 4) == cell_extent(bag, 4)
    # on the sphere
    sph = MinLonLat(12, 6)
    ps = PolygonVectorGrid(best_manifold(sph), [cell_geometry(sph, i) for i in 1:ncells(sph)])
    @test sum(i -> cell_area(ps, i), 1:ncells(ps)) ≈ 4π
    @test cellat(ps, GO.UnitSphereFromGeographic()((10.0, 20.0))) == cellat(sph, GO.UnitSphereFromGeographic()((10.0, 20.0)))
    # Conformance. The polygons pass every law, read as convex cells and as general cells.
    @test cellshape(ps) isa ConvexCells
    for grid in (p, ps)
        @test isempty([r.law for r in check_grid(grid).results if r.status === :fail])
        general = PolygonVectorGrid(best_manifold(grid), grid.polygons; cellshape=GeneralCells())
        @test isempty([r.law for r in check_grid(general).results if r.status === :fail])
    end
end

@testset "PolygonVectorGrid: general cells are read in place" begin
    sphere = GOC.Spherical(; radius=1.0)
    onsphere = GO.UnitSphereFromGeographic()
    square(x, y, s) = [(x, y), (x + s, y), (x + s, y + s), (x, y + s), (x, y)]
    project(ring) = [onsphere((10x, 10y)) for (x, y) in ring]
    # an L, two cells that fill around it, and one apart
    cells = [GI.Polygon([[ring; ring[1:1]]]) for ring in (
        [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 2.0), (0.0, 2.0)], [(1.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0)],
        [(2.0, 0.0), (3.0, 1.0), (2.0, 2.0), (2.0, 1.0)], [(3.5, 0.0), (4.5, 0.0), (4.0, 1.0)])]
    g = PolygonVectorGrid(GOC.Planar(), cells)
    @test cellshape(g) isa GeneralCells
    test_grid(g; name="a PolygonVectorGrid with a concave cell")
    # holes are open and a multipolygon is the union of its parts
    holed = [square(0.0, 0.0, 4.0), square(1.0, 1.0, 2.0)]
    parts = [[square(0.0, 0.0, 1.0)], [square(2.0, 0.0, 1.0)]]
    for (m, at, shapes) in ((GOC.Planar(), identity, (GI.Polygon(holed), GI.MultiPolygon(parts))),
                            (sphere, p -> onsphere(10 .* p), (GI.Polygon(project.(holed)), GI.MultiPolygon([project.(q) for q in parts]))))
        h, mp = (PolygonVectorGrid(m, [s]) for s in shapes)
        @test [cell_contains(h, 1, at(q)) for q in ((0.5, 0.5), (2.0, 2.0), (1.0, 2.0), (5.0, 2.0))] == [true, false, true, false]
        @test [cell_contains(mp, 1, at(q)) for q in ((0.5, 0.5), (1.5, 0.5), (2.5, 0.5))] == [true, false, true]
        q = at((0.5, 0.5))
        for grid in (h, mp)
            cell_contains(grid, 1, q); cell_extent(grid, 1)
            @test_noalloc cell_contains(grid, 1, q)
            @test_noalloc cell_extent(grid, 1)
        end
    end
    # a hole is a hole whichever way its ring runs
    clockwise = [holed[1], reverse(holed[2])]
    for (m, rings, at) in ((GOC.Planar(), clockwise, identity), (sphere, project.(clockwise), p -> onsphere(10 .* p)))
        g = PolygonVectorGrid(m, [GI.Polygon(rings)])
        @test cellat(g, at((2.0, 2.0))) === nothing && isempty(cellsat(g, at((2.0, 2.0)))) && cellat(g, at((0.5, 0.5))) == 1
    end
    # the sphere refuses points that are not `UnitSphericalPoint`s
    bad = PolygonVectorGrid(sphere, [GI.Polygon([[(0.0, 0.0, 1.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)]])]; cellshape=GeneralCells())
    @test_throws ArgumentError cell_contains(bad, 1, onsphere((0.0, 0.0)))
    @test_throws ArgumentError cell_centroid(bad, 1)
    @test_throws ArgumentError cell_extent(bad, 1)
end

@testset "overlapping cells are neighbours when the grid declares Overlapping" begin
    square(x, y, s) = [(x, y), (x + s, y), (x + s, y + s), (x, y + s), (x, y)]
    onsphere = GO.UnitSphereFromGeographic()
    # two that overlap, one that touches the first along an edge, one apart
    rings = [square(0.0, 0.0, 2.0), square(1.0, 1.0, 2.0), square(-2.0, 0.0, 2.0), square(8.0, 0.0, 1.0)]
    for (m, at) in ((GOC.Planar(), identity), (GOC.Spherical(; radius=1.0), onsphere)), shape in (nothing, SimpleCells(), GeneralCells())
        polys = [GI.Polygon([at.(r)]) for r in rings]
        pair = PolygonVectorGrid(m, polys[1:2]; cellshape=shape, tessellation=Overlapping())
        g = PolygonVectorGrid(m, polys; cellshape=shape, tessellation=Overlapping())
        @test cellshape(g) === something(shape, ConvexCells()) && @inferred(tessellation(g)) === Overlapping()
        @test neighbors(pair, 1) == [2] && cellsat(pair, at((1.5, 1.5))) == [1, 2] && cellat(pair, at((1.5, 1.5))) == 1
        @test [neighbors(g, i) for i in 1:4] == [[2, 3], [1], [1], Int[]]
        @test neighbors(g, 1; connectivity=Edge()) == neighbors(g, 1; connectivity=Vertex()) && winding(g) === Unordered()
        for w in (GridAndTree(g), GridAndGeometry(g), subset(g, [1, 2]))
            @test tessellation(w) === Overlapping()
        end
        @test neighbors(GridAndTree(g), 1) == neighbors(GridAndGeometry(g), 1) == [2, 3] && neighbors(subset(g, [1, 2]), 1) == [2]
        test_grid(g; name="overlapping squares")
    end
    # a grid that declares nothing keeps the boundary test
    quiet = PolygonVectorGrid(GOC.Planar(), [GI.Polygon([r]) for r in rings])
    @test tessellation(quiet) === Tessellating() && neighbors(quiet, 1) == [3] && winding(quiet) === CounterClockwise()
    # any grid type that declares it, not only `PolygonVectorGrid`
    @test neighbors(OverlappingSquares(rings), 1) == [2, 3]
end

@testset "a planar cell whose centroid lies outside it" begin
    square(x, y, s) = [(x, y), (x + s, y), (x + s, y + s), (x, y + s), (x, y)]
    u = [(0.0, 0.0), (3.0, 0.0), (3.0, 3.0), (2.0, 3.0), (2.0, 1.0), (1.0, 1.0), (1.0, 3.0), (0.0, 3.0), (0.0, 0.0)]
    general(geom) = PolygonVectorGrid(GOC.Planar(), [geom]; cellshape=GeneralCells())
    for (name, geom) in (("a U", GI.Polygon([u])), ("a central hole", GI.Polygon([square(0.0, 0.0, 4.0), square(1.0, 1.0, 2.0)])),
                         ("separate parts", GI.MultiPolygon([[square(0.0, 0.0, 1.0)], [square(4.0, 0.0, 1.5)]])))
        g = general(geom)
        @test !cell_contains(g, 1, GO.centroid(geom)) && cell_contains(g, 1, cell_centroid(g, 1))
        @test_noalloc cell_centroid(g, 1)
        test_grid(g; name)
    end
    # the larger part holds the point
    @test cell_centroid(general(GI.MultiPolygon([[square(0.0, 0.0, 1.0)], [square(4.0, 0.0, 1.5)]])), 1)[1] > 4
    # star-shaped rings, half of them with a hole, asked for the interior point directly
    Ext = Base.get_extension(GridInterface, :GridInterfaceGeometryOpsExt)
    rng = GridInterfaceConformance.Random.Xoshiro(7)
    star(n, radius) = (ring = [(r = radius * (0.2 + 0.8rand(rng)); (r * cospi(2k / n), r * sinpi(2k / n))) for k in 1:n]; push!(ring, ring[1]))
    strictly(geom) = (p = Ext._point_on_surface(geom); cell_contains(general(geom), 1, p) && !any(r -> Ext._on_ring_planar(Ext._unclosed(GOC.Planar(), GI.getpoint(r)), p), GI.getring(geom)))
    @test all(k -> strictly(GI.Polygon(isodd(k) ? [star(rand(rng, 5:40), 1.0)] : [star(rand(rng, 5:40), 1.0), star(7, 0.1)])), 1:500)
end

@testset "a stored ring encloses the same region either way round" begin
    sphere = GOC.Spherical(; radius=1.0)
    onsphere = GO.UnitSphereFromGeographic()
    ring(pts) = onsphere.([pts; pts[1:1]])
    parallel(lat) = ring([(10.0k, lat) for k in 0:35])
    general(rings; m=sphere) = PolygonVectorGrid(m, [GI.Polygon(rings)]; cellshape=GeneralCells())
    points = [onsphere((lon, lat)) for lon in -177.0:12.0:180.0 for lat in -88.0:8.0:88.0]
    inside(g) = [cell_contains(g, 1, p) for p in points]
    square, hole = ring([(0.0, 0.0), (40.0, 0.0), (40.0, 40.0), (0.0, 40.0)]), ring([(10.0, 10.0), (30.0, 10.0), (30.0, 30.0), (10.0, 30.0)])
    concave = ring([(0.0, 0.0), (40.0, 0.0), (40.0, 40.0), (20.0, 10.0), (0.0, 40.0)])
    antimeridian = ring([(160.0, -20.0), (-160.0, -20.0), (-160.0, 20.0), (160.0, 20.0)])
    for (rings, within, outside) in (([square], (20.0, 20.0), (50.0, 20.0)), ([concave], (5.0, 10.0), (20.0, 30.0)),
                                     ([square, hole], (5.0, 20.0), (20.0, 20.0)), ([parallel(60.0)], (0.0, 90.0), (0.0, 50.0)),
                                     ([parallel(1.0)], (0.0, 2.0), (0.0, -2.0)), ([antimeridian], (180.0, 0.0), (0.0, 0.0)))
        twins = [general(r) for r in (length(rings) == 1 ? (rings, reverse.(rings)) :
            (rings, reverse.(rings), [rings[1], reverse(rings[2])], [reverse(rings[1]), rings[2]]))]
        cells = MinLonLat(36, 18)
        for g in twins
            p, q = onsphere(within), onsphere(outside)
            @test cellat(g, p) == 1 && cellsat(g, p) == [1] && cellat(g, q) === nothing && isempty(cellsat(g, q))
            @test inside(g) == inside(twins[1])
            @test_noalloc cell_contains(g, 1, p)
            # a query region, and a small cell inside the large one
            polygon = cell_geometry(g, 1)
            for pred in (GridInterface.CentroidIn, GridInterface.Intersects, GridInterface.Within)
                @test query(cells, pred(polygon)) == query(cells, pred(cell_geometry(twins[1], 1)))
            end
            speck = GI.Polygon([ring([within .+ d for d in ((0.0, -0.2), (0.1, -0.1), (0.0, -0.1))])])
            both = PolygonVectorGrid(sphere, [polygon, speck]; cellshape=GeneralCells())
            @test neighbors(both, 1) == [2] && neighbors(both, 2) == [1]
        end
    end
    # a ring encloses its smaller side, as its area says; `oriented` declares the left
    south = parallel(-60.0)
    oriented = GOC.Spherical(; radius=1.0, oriented=true)
    for (g, side) in ((general([south]), -1), (general([reverse(south)]), -1), (general([south]; m=oriented), 1), (general([reverse(south)]; m=oriented), -1))
        @test cell_contains(g, 1, onsphere((0.0, 80.0side))) && !cell_contains(g, 1, onsphere((0.0, -80.0side)))
    end
    # a great circle encloses its left
    @test cell_contains(general([parallel(0.0)]), 1, onsphere((0.0, 5.0))) && !cell_contains(general([parallel(0.0)]), 1, onsphere((0.0, -5.0)))
    @test cell_contains(general([reverse(parallel(0.0))]), 1, onsphere((0.0, -5.0)))
end

@testset "PolygonVectorGrid: the shape of the polygons it holds" begin
    plane, sphere = GOC.Planar(), GOC.Spherical(; radius=1.0)
    closed(pts) = GI.Polygon([GI.LinearRing([pts; pts[1:1]])])
    shape(m, polys; kw...) = cellshape(PolygonVectorGrid(m, polys; kw...))
    usp(lon, lat) = GO.UnitSphereFromGeographic()((lon, lat))
    square = closed([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])

    @testset "convex rings are convex cells" begin
        # regular lon/lat cells, poles included, at several resolutions
        for (nlon, nlat) in ((12, 6), (72, 36), (360, 180), (1440, 720))
            g = RegularGrid(sphere, collect(range(-180.0, 180.0; length=nlon + 1)), collect(range(-90.0, 90.0; length=nlat + 1)))
            cells = unique!(vcat(1:nlon, ncells(g)-nlon+1:ncells(g), 1:max(1, ncells(g) ÷ 1999):ncells(g)))
            @test all(i -> GridInterface.Geometry.isconvexpolygon(sphere, cell_geometry(g, i)), cells)
        end
        # cells a few metres across, anywhere on the sphere
        tiny = RegularGrid(sphere, collect(range(13.0, 13.0 + 1e-3; length=41)), collect(range(52.0, 52.0 + 1e-3; length=41)))
        @test shape(sphere, [cell_geometry(tiny, i) for i in 1:ncells(tiny)]) === ConvexCells()
        # every cell of a cubed sphere, coarse and fine
        for n in (1, 2, 8, 64)
            cube = TinyCubeSphere(n)
            @test shape(sphere, [cell_geometry(cube, i) for i in 1:ncells(cube)]) === ConvexCells()
        end
        # planar rectangles far from the origin, hexagons, triangles
        far = RegularGrid(collect(5.0e6:0.25:5.0e6+8), collect(-3.0e6:0.25:-3.0e6+8))
        @test shape(plane, [cell_geometry(far, i) for i in 1:ncells(far)]) === ConvexCells()
        hexes = CountedHexes(6, 5)
        @test shape(plane, [cell_geometry(hexes, i) for i in 1:ncells(hexes)]) === ConvexCells()
        @test shape(plane, [closed([(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)])]) === ConvexCells()
        # points along an edge and repeated points keep a ring convex
        along = closed([(0.0, 0.0), (0.5, 0.0), (1.0, 0.0), (1.0, 1.0), (1.0, 1.0), (0.3, 1.0), (0.0, 1.0)])
        @test shape(plane, [along]) === ConvexCells()
        slanted = closed([(0.1, 0.1), (0.1 + 1 / 3, 0.1 + 0.7 / 3), (0.1 + 2 / 3, 0.1 + 1.4 / 3), (1.1, 0.8), (0.0, 2.0)])
        @test shape(plane, [slanted]) === ConvexCells()
        a, b = usp(10.0, 20.0), usp(40.0, 35.0)
        mid(t) = (v = (1 - t) .* (a[1], a[2], a[3]) .+ t .* (b[1], b[2], b[3]); n = sqrt(sum(abs2, v)); UnitSphericalPoint((v ./ n)...))
        arc = closed(UnitSphericalPoint{Float64}[a, (mid(t) for t in 0.1:0.1:0.9)..., b, usp(20.0, 50.0)])
        @test shape(sphere, [arc]) === ConvexCells()
        # an unclosed ring and other point types
        @test shape(plane, [GI.Polygon([GI.LinearRing([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])])]) === ConvexCells()
        @test shape(plane, [closed([(0, 0), (2, 0), (2, 1), (0, 1)])]) === ConvexCells()
    end

    @testset "anything else is general" begin
        notch = closed([(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (1.0, 0.5), (0.0, 2.0)])
        barely = closed([(0.0, 0.0), (1.0, 1e-9), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)])         # a reflex turn of 2e-9 radians
        clockwise = closed([(0.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0)])
        pentagram = closed([(cospi(4k / 5), sinpi(4k / 5)) for k in 0:4])                       # every turn left, twice round
        bowtie = closed([(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)])
        spike = closed([(0.0, 0.0), (2.0, 0.0), (1.0, 0.0), (1.0, 1.0)])                        # back along its own edge
        line = closed([(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)])
        point = closed([(0.0, 0.0), (0.0, 0.0), (0.0, 0.0)])
        nan = closed([(0.0, 0.0), (1.0, 0.0), (NaN, 1.0), (0.0, 1.0)])
        bag = PolygonBag().geoms
        holey, multi = bag[3], bag[4]
        for poly in (notch, barely, clockwise, pentagram, bowtie, spike, line, point, nan, holey, multi)
            @test !GridInterface.Geometry.isconvexpolygon(plane, poly)
            @test shape(plane, [square, poly, square]) === GeneralCells()                        # one makes the whole vector general
        end
        @test shape(plane, bag) === GeneralCells() && shape(plane, typeof(square)[]) === ConvexCells()
        # on the sphere: concave, clockwise, a reflex turn of a millionth of a degree, a cell wider than a hemisphere
        dart = closed([usp(0.0, 0.0), usp(20.0, 0.0), usp(20.0, 20.0), usp(10.0, 5.0), usp(0.0, 20.0)])
        cw = closed(reverse([usp(0.0, 0.0), usp(20.0, 0.0), usp(20.0, 20.0), usp(0.0, 20.0)]))
        mid = GO.UnitSphereFromGeographic()((10.0, 0.0))
        bent = closed([usp(0.0, 0.0), UnitSphericalPoint(mid[1], mid[2], mid[3] + 1e-8), usp(20.0, 0.0), usp(20.0, 20.0), usp(0.0, 20.0)])
        wide = closed([usp(0.0, -80.0), usp(120.0, -80.0), usp(240.0, -80.0)])                 # a cap of 170° about the north pole
        belt = closed([usp(0.0, 0.0), usp(90.0, 0.0), usp(180.0, 0.0), usp(270.0, 0.0)])        # no mean direction
        for poly in (dart, cw, bent, wide, belt)
            @test !GridInterface.Geometry.isconvexpolygon(sphere, poly)
            @test shape(sphere, [poly]) === GeneralCells()
        end
        @test_throws ArgumentError cell_boundary(PolygonVectorGrid(plane, [notch]), 1)
    end

    @testset "the keyword skips the read" begin
        notch = closed([(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (1.0, 0.5), (0.0, 2.0)])
        @test shape(plane, [notch]; cellshape=ConvexCells()) === ConvexCells()                # the caller's word is taken
        @test shape(plane, [notch]; cellshape=SimpleCells()) === SimpleCells()
        @test shape(plane, [square]; cellshape=GeneralCells()) === GeneralCells()
        # nothing is read: a vector that throws on every read is accepted
        struct Unreadable <: AbstractVector{Any} end
        Base.size(::Unreadable) = (3,)
        Base.getindex(::Unreadable, i::Int) = error("read")
        @test ncells(PolygonVectorGrid(plane, Unreadable(); cellshape=GeneralCells())) == 3
        @test_throws ErrorException PolygonVectorGrid(plane, Unreadable())
        # the shape is in the type, so `cellshape` and the constructor with a keyword infer
        polys = [square, square]
        @test @inferred(cellshape(PolygonVectorGrid(plane, polys))) === ConvexCells()
        @test @inferred(PolygonVectorGrid(plane, polys; cellshape=GeneralCells())) isa PolygonVectorGrid{<:Any,<:Any,GeneralCells}
        @test PolygonVectorGrid(plane, polys) isa PolygonVectorGrid{GOC.Planar,typeof(polys),ConvexCells}
        @test Base.return_types(PolygonVectorGrid, (GOC.Planar, typeof(polys))) |> only <: PolygonVectorGrid{GOC.Planar,typeof(polys)}
    end

    @testset "a convex vector is a single-ring grid" begin
        src = MinLonLat(12, 6)
        polys = [cell_geometry(src, i) for i in 1:ncells(src)]
        p = PolygonVectorGrid(sphere, polys)
        @test cellshape(p) === ConvexCells() && cell_geometry(p, 9) === polys[9]
        @test all(i -> collect(cell_boundary(p, i)) == collect(cell_boundary(src, i)), 1:ncells(src))     # unclosed, counter-clockwise
        @test eltype(cell_boundary(p, 9)) === UnitSphericalPoint{Float64} && length(cell_boundary(p, 9)) == 4
        @test length(cell_corners(p, 1)) == 3                                                         # a pole cell
        @test @inferred(cell_boundary(p, 9)) == collect(cell_boundary(src, 9))
        @test_noalloc cell_boundary(p, 9)
        @test_throws BoundsError cell_boundary(p, 0)
        @test all(i -> cell_area(p, i) ≈ cell_area(src, i), 1:ncells(src))
        @test cellat(p, usp(10.0, 20.0)) == cellat(src, usp(10.0, 20.0))
        q = PolygonVectorGrid(plane, [closed([(0, 0), (2, 0), (2, 1), (0, 1)])])                    # integer points come out as Float64
        @test collect(cell_boundary(q, 1)) == [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)]
        test_grid(p; name="a convex PolygonVectorGrid on the sphere")
        test_grid(PolygonVectorGrid(plane, [cell_geometry(TinyPlanar(4, 3), i) for i in 1:12]); name="a convex PolygonVectorGrid on the plane")
    end
end

@testset "GridAndGeometry" begin
    hex = CountedHexes(8, 6)
    w = GridAndGeometry(hex)
    n = ncells(hex)

    @testset "polygons are computed once, at construction" begin
        @test hex.calls[] == n
        @test w isa AbstractWrappedGrid && isgrid(w) && parent(w) === hex && gridify(w) === w
        @test has_expensive_cell_geometry(hex) && !has_expensive_cell_geometry(w)
        @test isconcretetype(eltype(w.geometries)) && length(w.geometries) == n
        before = hex.calls[]
        for i in 1:n
            @test polypoints(cell_geometry(w, i)) == polypoints(cell_geometry(hex, i))
        end
        @test hex.calls[] == before + n          # the comparison above read the parent; the pair did not
        before = hex.calls[]
        foreach(i -> cell_geometry(w, i), 1:n)
        foreach(i -> cell_boundary(w, i), 1:n)
        buf = NTuple{2,Float64}[]
        foreach(i -> cell_boundary!(buf, w, i), 1:n)
        @test hex.calls[] == before
        @test @inferred(cell_geometry(w, 7)) === w.geometries[7]
        @test_noalloc cell_geometry(w, 7)
        @test_noalloc cell_boundary(w, 7)
        @test_throws BoundsError cell_geometry(w, 0)
        @test_throws BoundsError cell_geometry(w, n + 1)
        @test_throws ArgumentError GridAndGeometry(hex, w.geometries[1:3])
    end

    @testset "the ring of a single-ring grid is the stored one" begin
        for i in (1, 9, n)
            @test collect(cell_boundary(w, i)) == collect(cell_boundary(hex, i))
            @test typeof(cell_boundary(w, i)) == typeof(cell_boundary(hex, i))
            @test collect(cell_boundary!(NTuple{2,Float64}[], w, i)) == collect(cell_boundary(hex, i))
            @test collect(cell_corners(w, i)) == collect(cell_corners(hex, i))
        end
        # a grid of general cells has no ring: the refusal forwards
        pb = PolygonBag()
        bag = GridAndGeometry(pb)
        @test_throws ArgumentError cell_boundary(bag, 1)
        @test all(i -> cell_geometry(bag, i) === pb.geoms[i], 1:4)
        # a provider's own polygon type is stored as it is, and the ring forwards
        own = GridAndGeometry(TinyPlanar(3, 2), [GI.Polygon([GI.LinearRing([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 0.0)])]) for _ in 1:6])
        @test collect(cell_boundary(own, 2)) == collect(cell_boundary(TinyPlanar(3, 2), 2))
    end

    @testset "every other verb forwards" begin
        for (f, args) in ((ncells, ()), (cell_id, (5,)), (cell_centroid, (7,)), (cell_extent, (9,)), (cell_area, (1,)),
                          (cellat, ((3.3, 2.2),)), (cellshape, ()), (best_manifold, ()), (localindex, (7,)), (grid_extent, ()))
            @test f(w, args...) == f(hex, args...)
        end
        @test sort(collect(neighbors(w, 12))) == sort(collect(neighbors(hex, 12)))
        @test leaves(treeify(w)) == 1:n
        rg = RegularGrid(collect(0.0:1.0:16.0), collect(0.0:1.0:12.0))
        wr = GridAndGeometry(rg)
        @test Structured.is_structured_quadrilateral_grid(wr) && Structured.islattice(wr) && Structured.facesize(wr, 1) == Structured.facesize(rg, 1)
        @test treeify(wr) == treeify(rg) && chunks(wr, (4, 4)) == chunks(rg, (4, 4))
        @test collect(neighbors(wr, 20)) == collect(neighbors(rg, 20)) && cellat(wr, (3.3, 7.7)) == cellat(rg, (3.3, 7.7))
        @test cell_boundary(wr, 20) === cell_boundary(rg, 20) && cell_geometry(wr, 20) == cell_geometry(rg, 20)
        @test_noalloc cell_geometry(wr, 20)
        @test_noalloc cell_boundary(wr, 20)
        @test_noalloc cell_extent(wr, 20)
    end

    @testset "it composes with the other wrappers, in either order" begin
        rg = RegularGrid(collect(0.0:1.0:16.0), collect(0.0:1.0:12.0))
        t = treeify(rg)
        same(a, i) = polypoints(cell_geometry(a, i)) == polypoints(cell_geometry(rg, i))
        for a in (GridAndGeometry(GridAndTree(rg, t)), GridAndTree(GridAndGeometry(rg), t))
            @test treeify(a) === t && !has_expensive_cell_geometry(a) && all(i -> same(a, i), 1:ncells(rg))
            @test_noalloc cell_geometry(a, 5)
        end
        q = TinyPlanar(4, 3)
        for a in (GridAndGeometry(GridAndVertices(q)), GridAndVertices(GridAndGeometry(q)))
            @test nvertices(a) == nvertices(q) && collect(cell_vertices(a, 3)) == collect(cell_vertices(q, 3))
            @test polypoints(cell_geometry(a, 3)) == polypoints(cell_geometry(q, 3))
            @test_noalloc cell_geometry(a, 3)
        end
        ch = chunks(rg, (4, 4))
        for a in (GridAndGeometry(mockchunks(rg, ch)), mockchunks(GridAndGeometry(rg), ch))
            @test chunks(a) == ch && chunkat(a, 100) == chunkat(ch, 100) && all(i -> same(a, i), (1, 77, ncells(rg)))
            @test_noalloc cell_geometry(a, 5)
        end
        # a subset of the pair reads the pair's polygons
        cells = [3, 40, 41, 100]
        sw = subset(GridAndGeometry(rg), cells)
        @test ncells(sw) == 4 && !has_expensive_cell_geometry(sw)
        @test all(k -> cell_geometry(sw, k) === cell_geometry(parent(sw), cells[k]), 1:4)
        @test parentindices(sw) == cells
    end

    @testset "wrapping a subset bounds the memory to one chunk" begin
        big = CountedHexes(40, 30)
        chunk = subset(big, 101:164)
        wc = GridAndGeometry(chunk)
        @test big.calls[] == 64 && length(wc.geometries) == 64 && ncells(wc) == 64
        @test !has_expensive_cell_geometry(wc) && has_expensive_cell_geometry(chunk)
        @test parentindices(wc) == 101:164 && gridrelation(wc) isa ParentGrid
        @test all(k -> polypoints(cell_geometry(wc, k)) == polypoints(cell_geometry(big, 100 + k)), 1:64)
        before = big.calls[]
        foreach(k -> cell_geometry(wc, k), 1:64)
        @test big.calls[] == before
        @test_noalloc cell_geometry(wc, 9)
        @test Base.summarysize(wc.geometries) < Base.summarysize(GridAndGeometry(big).geometries) / 10
        @test leaves(treeify(wc)) == 1:64
        # the chunk's tree and extents come from its stored polygons
        big.calls[] = 0
        tree = treeify(wc; leaf_capacity=ForSweeps())
        foreach(k -> cell_extent(wc, k), 1:64)
        @test big.calls[] == 0 && wc.fallback_tree && wc.fallback_extent
        @test tree.levels == treeify(chunk; leaf_capacity=ForSweeps()).levels
    end

    @testset "the tree and the extents read the stored polygons" begin
        function candidates(w, tree, other)
            found = Ref(0)
            STI.dual_depth_first_search((i, j) -> (cell_geometry(w, i); found[] += 1; nothing), Extents.intersects, tree, treeify(other))
            return found[]
        end
        sphere = GOC.Spherical(; radius=1.0)
        partners = (TinyPlanar(14, 9), PolygonVectorGrid(sphere, [cell_geometry(MinLonLat(30, 15), i) for i in 1:450]))
        # a grid that leaves its tree and its extents to GridInterface is read once per cell, at construction
        for (g, other) in zip((CountedHexes(8, 6), CountedRings(24, 12)), partners)
            w = GridAndGeometry(g)
            n = ncells(g)
            @test g.calls[] == n && w.fallback_tree && w.fallback_extent
            tree = treeify(w; leaf_capacity=ForSweeps())
            foreach(hint -> treeify(w; leaf_capacity=hint), (Balanced(), ForQueries()))
            st = subtree(w, 2:n÷2)
            part = subset(w, 3:n÷3)
            subtree(w, part); treeify(part); GridInterface.grid_extent(w)
            foreach(i -> cell_extent(w, i), 1:n)
            @test candidates(w, tree, other) > n
            @test g.calls[] == n
            # the tree, the subtree and the extents the grid has without the pair
            own = treeify(g; leaf_capacity=ForSweeps())
            @test tree.indices == own.indices && tree.levels == own.levels && tree.nodecapacity == own.nodecapacity
            @test st.indices == subtree(g, 2:n÷2).indices && st.levels == subtree(g, 2:n÷2).levels
            @test all(i -> cell_extent(w, i) === cell_extent(g, i), 1:n)
            @test GridInterface.grid_extent(w) == GridInterface.grid_extent(g)
            # under and over another wrapper
            g.calls[] = 0
            for a in (GridAndGeometry(GridAndVertices(g)), GridAndVertices(GridAndGeometry(g)))
                before = g.calls[]
                treeify(a; leaf_capacity=ForSweeps()); subtree(a, 2:n÷2); foreach(i -> cell_extent(a, i), 1:n)
                @test g.calls[] == before
            end
        end
        # a grid with a tree and extents of its own keeps them
        rg = RegularGrid(sphere, collect(-180.0:30.0:180.0), collect(-90.0:30.0:90.0))
        w = GridAndGeometry(rg)
        @test !w.fallback_tree && !w.fallback_extent
        @test treeify(w) isa typeof(treeify(rg)) && subtree(w, 3:9) isa typeof(subtree(rg, 3:9))
        @test all(i -> cell_extent(w, i) === cell_extent(rg, i), 1:ncells(rg))
        t = treeify(rg)
        @test !GridAndGeometry(GridAndTree(rg, t)).fallback_tree && treeify(GridAndGeometry(GridAndTree(rg, t))) === t
        # a grid that catches one intent keeps every tree it has
        q = GridAndGeometry(QueryTreeHexes(CountedHexes(4, 3)))
        @test !q.fallback_tree && q.fallback_extent
        @test treeify(q; leaf_capacity=ForQueries()) === :finest && leaves(treeify(q)) == 1:12
    end

    @testset "bytes per cell" begin
        @test sizeof(eltype(GridAndGeometry(TinyCubeSphere(2)).geometries)) == 136     # a four-corner cell on the sphere
        @test sizeof(eltype(GridAndGeometry(RegularGrid(collect(0.0:4.0), collect(0.0:4.0))).geometries)) == 104   # and on the plane
    end

    @testset "conformance on a wrapped grid" begin
        test_grid(GridAndGeometry(TinyCubeSphere(3)); name="GridAndGeometry of TinyCubeSphere")
        test_grid(GridAndGeometry(TinyPlanar(4, 3)); name="GridAndGeometry of TinyPlanar")
        test_grid(GridAndGeometry(subset(TinyPlanar(4, 3), [1, 2, 5, 6, 7])); name="GridAndGeometry of a Subset")
        test_grid(GridAndGeometry(CountedHexes(5, 4)); name="GridAndGeometry of CountedHexes")
        rg = RegularGrid(collect(0.0:1.0:8.0), collect(0.0:1.0:8.0))
        # the pair answers `cell_geometry` itself; every other verb is whatever the grid's is
        @test setdiff(fallback_verbs(GridAndTree(rg)), fallback_verbs(GridAndGeometry(rg))) == [:cell_geometry]
        @test fallback_verbs(GridAndGeometry(rg)) ⊆ fallback_verbs(GridAndTree(rg))
    end
end
