# The leaves of the generic R-tree: tight polygon boxes on the sphere, `cell_extent` boxes elsewhere.

# MinLonLat with curved edges declared: its cells are more than their polygons.
struct CurvedLonLat
    grid::MinLonLat
end
GridInterface.isgrid(::CurvedLonLat) = true
GridInterface.ncells(g::CurvedLonLat) = ncells(g.grid)
GOC.best_manifold(g::CurvedLonLat) = GOC.best_manifold(g.grid)
GridInterface.cellshape(::CurvedLonLat) = GridInterface.SimpleCells()
GridInterface.edgekind(::CurvedLonLat) = GridInterface.CurvedEdges()
GridInterface.cell_boundary(g::CurvedLonLat, i::Integer) = cell_boundary(g.grid, i)

@testset "the generic R-tree's leaves" begin
    sphere = GOC.Spherical(; radius=1.0)
    # leaf boxes by cell index
    leafboxes(tree) = (b = Vector{eltype(tree.levels[end])}(undef, length(tree.indices)); b[tree.indices] = tree.levels[end]; b)
    capbox(g, i) = convert(Extents.Extent, cell_extent(g, i))
    inside(a, b) = all(k -> b[k][1] <= a[k][1] && a[k][2] <= b[k][2], (:X, :Y, :Z))
    volume(e) = prod(k -> e[k][2] - e[k][1], (:X, :Y, :Z))
    function pairs(t1, t2)
        n = Ref(0)
        STI.dual_depth_first_search((i, j) -> (n[] += 1; nothing), Extents.intersects, t1, t2)
        return n[]
    end
    ring = MinLonLat(24, 12)
    vector = PolygonVectorGrid(sphere, [cell_geometry(ring, i) for i in 1:ncells(ring)])
    general = PolygonVectorGrid(sphere, vector.polygons; cellshape=GeneralCells())

    @testset "$name: on the sphere a leaf is the polygon's box" for (name, g) in (("a ring grid", ring), ("a convex polygon vector", vector), ("a general polygon vector", general))
        for hint in (ForSweeps(), Balanced(), ForQueries())
            tree = treeify(g; leaf_capacity=hint)
            boxes = leafboxes(tree)
            @test tree.nodecapacity == max(leaf_capacity(g, hint), 2)
            @test all(i -> boxes[i] === Extents.extent(sphere, cell_geometry(g, i)), 1:ncells(g))
            @test all(i -> inside(boxes[i], capbox(g, i)), 1:ncells(g))                       # never looser than the cap's
        end
        boxes = leafboxes(treeify(g))
        @test sum(volume, boxes) < 0.75 * sum(i -> volume(capbox(g, i)), 1:ncells(g))
        # a subtree packs the same boxes
        cells = 5:3:ncells(g)
        st = subtree(g, cells)
        @test sort(st.indices) == collect(cells) && all(k -> st.levels[end][k] === boxes[st.indices[k]], eachindex(st.indices))
        @test leaves(treeify(g)) == 1:ncells(g)
    end

    @testset "a small cell's box comes from its arcs" begin
        ext = Base.get_extension(GridInterface, :GridInterfaceGeometryOpsExt)
        arcs(geom) = ext._arcs_box(GI.trait(geom), geom)
        usp = GO.UnitSphereFromGeographic()
        polygon(points...) = GI.Polygon([GI.LinearRing([points..., points[1]])])
        # where the arcs decide, the box is GeometryOps'
        decided = filter(i -> arcs(cell_geometry(ring, i)) !== nothing, 1:ncells(ring))
        @test all(i -> arcs(cell_geometry(ring, i)) === Extents.extent(sphere, cell_geometry(ring, i)), decided)
        @test 0.7 * ncells(ring) < length(decided) < ncells(ring)
        # a cell that reaches a pole or a coordinate axis is left to GeometryOps
        onaxis(i) = any(p -> maximum(abs, p) > 1 - 1e-12, cell_boundary(ring, i))
        @test all(i -> !onaxis(i), decided) && count(onaxis, 1:ncells(ring)) == 2 * 24 + 4 * 4
        cap = polygon(usp((0.0, 80.0)), usp((120.0, 80.0)), usp((240.0, 80.0)))          # holds the pole inside
        @test arcs(cap) === nothing && Extents.extent(sphere, cap).Z[2] == 1.0
        # so is a clockwise ring, a ring with a hole, a cell a quarter of the sphere wide, and other point types
        small = polygon(usp((10.0, 10.0)), usp((12.0, 10.0)), usp((12.0, 12.0)), usp((10.0, 12.0)))
        @test arcs(small) === Extents.extent(sphere, small)
        @test arcs(polygon(usp((10.0, 12.0)), usp((12.0, 12.0)), usp((12.0, 10.0)), usp((10.0, 10.0)))) === nothing
        hole = GI.LinearRing([usp((10.5, 10.5)), usp((10.5, 11.0)), usp((11.0, 11.0)), usp((10.5, 10.5))])
        @test arcs(GI.Polygon([GI.getexterior(small), hole])) === nothing
        @test arcs(polygon(usp((5.0, 5.0)), usp((95.0, 5.0)), usp((50.0, 85.0)))) === nothing
        @test arcs(polygon((10.0, 10.0), (12.0, 10.0), (12.0, 12.0))) === nothing
        @test arcs(GI.MultiPolygon([small])) === nothing
        # nothing is allocated for a stored ring
        rg = RegularGrid(sphere, collect(-180.0:15.0:180.0), collect(-90.0:15.0:90.0))
        k = findfirst(i -> arcs(cell_geometry(rg, i)) !== nothing, 1:ncells(rg))
        @test arcs(cell_geometry(rg, k)) === Extents.extent(sphere, cell_geometry(rg, k))
        bytes(f, geom) = @allocated f(GI.PolygonTrait(), geom)       # behind a function barrier
        bytes(ext._arcs_box, cell_geometry(rg, k))
        @test bytes(ext._arcs_box, cell_geometry(rg, k)) == 0 broken = !ZERO_ALLOC && bytes(ext._arcs_box, cell_geometry(rg, k)) != 0
    end

    @testset "fewer candidates, none lost" begin
        other = PolygonVectorGrid(sphere, [cell_geometry(MinLonLat(30, 15), i) for i in 1:450])
        captree(g) = GO.FlexibleRTrees.RTree(GO.FlexibleRTrees.STR(), Base.OneTo(ncells(g));
            extents=[capbox(g, i) for i in 1:ncells(g)], indices=collect(1:ncells(g)), nodecapacity=8)
        tight, loose = pairs(treeify(vector), treeify(other)), pairs(captree(vector), captree(other))
        @test tight < 0.8 * loose
        # every pair of cells that overlap is among the candidates
        found = Set{Tuple{Int,Int}}()
        STI.dual_depth_first_search((i, j) -> (push!(found, (i, j)); nothing), Extents.intersects, treeify(vector), treeify(other))
        @test length(found) == tight
        overlap(i, j) = GO.area(sphere, GO.intersection(GO.ConvexConvexSutherlandHodgman(sphere), cell_geometry(vector, i), cell_geometry(other, j); target=GI.PolygonTrait())) > 1e-12
        @test all(((i, j),) -> (i, j) in found, [(i, j) for i in 1:17:ncells(vector) for j in 1:ncells(other) if overlap(i, j)])
    end

    @testset "curved edges and the plane keep the cell_extent box" begin
        curved = CurvedLonLat(ring)
        boxes = leafboxes(treeify(curved))
        @test all(i -> boxes[i] === capbox(curved, i), 1:ncells(curved))
        @test all(i -> inside(Extents.extent(sphere, cell_geometry(curved, i)), boxes[i]), 1:ncells(curved))
        planar = TinyPlanar(6, 4)
        pboxes = leafboxes(treeify(planar))
        @test all(i -> pboxes[i] === cell_extent(planar, i), 1:ncells(planar))
        pv = PolygonVectorGrid(GOC.Planar(), [cell_geometry(planar, i) for i in 1:ncells(planar)])
        @test all(i -> leafboxes(treeify(pv))[i] === cell_extent(pv, i) == cell_extent(planar, i), 1:ncells(pv))
    end

    @testset "the sphere's point type is still checked" begin
        @test_throws ArgumentError treeify(TupleLonLat())
        @test_throws "UnitSphericalPoint" treeify(TupleLonLat())
    end

    @testset "the capacities" begin
        @test leaf_capacity(vector, ForSweeps()) == 8 && leaf_capacity(vector, Balanced()) == 4 && leaf_capacity(vector, ForQueries()) == 1
    end
end
