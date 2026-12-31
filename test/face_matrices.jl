# `GridAndFaceMatrices`: a structured grid paired with its lattice vertices. Needs foreign_grids.jl.

# A lon/lat grid that computes every vertex and counts the reads.
struct CountedLonLat
    lon::Vector{Float64}
    lat::Vector{Float64}
    calls::Base.RefValue{Int}
end
CountedLonLat(nlon, nlat) = CountedLonLat(collect(range(-180.0, 180.0; length=nlon + 1)),
    collect(range(-90.0, 90.0; length=nlat + 1)), Ref(0))
@structured_quadrilateral CountedLonLat
GOC.best_manifold(::CountedLonLat) = GOC.Spherical(; radius=1.0)
GridInterface.isglobal(::CountedLonLat) = true
GridInterface.has_expensive_cell_geometry(::CountedLonLat) = true
Structured.facesize(g::CountedLonLat, f) = (length(g.lon) - 1, length(g.lat) - 1)
Structured.facevertex(g::CountedLonLat, f, a, b) = (g.calls[] += 1; GO.UnitSphereFromGeographic()((g.lon[a], g.lat[b])))
Structured.facecross(g::CountedLonLat, f, i, j, side) =
    side == 2 ? (1, 1, j, 4) : side == 4 ? (1, length(g.lon) - 1, j, 2) : nothing

# Structured grids that answer one verb themselves. Each must be read through the pair as it is read alone.
abstract type OwnVerbGrid end
GOC.best_manifold(::OwnVerbGrid) = GOC.Planar()
GridInterface.has_expensive_cell_geometry(::OwnVerbGrid) = true
Structured.facesize(::OwnVerbGrid, f) = (6, 4)
Structured.facevertex(::OwnVerbGrid, f, a, b) = (Float64(a) + 0.1b, Float64(b))
struct OwnRing <: OwnVerbGrid end                  # its ring starts at another corner
@structured_quadrilateral OwnRing except = (cell_boundary, cell_corners)
GridInterface.cell_boundary(g::OwnRing, k::Integer) = (c = collect(Structured.structured_cell_boundary(g, k)); SRing((c[2], c[3], c[4], c[1])))
GridInterface.cell_corners(g::OwnRing, k::Integer) = cell_boundary(g, k)
struct OwnBlock <: OwnVerbGrid end                 # its block extents are padded
@structured_quadrilateral OwnBlock
Structured.blockextent(g::OwnBlock, f, ir::UnitRange{Int}, jr::UnitRange{Int}) =
    Extents.buffer(Structured.structured_blockextent(g, f, ir, jr), (X=0.5, Y=0.5))
struct OwnPolygon <: OwnVerbGrid end               # its polygon is a closed vector
@structured_quadrilateral OwnPolygon
GridInterface.cell_geometry(g::OwnPolygon, k::Integer) = (c = collect(cell_boundary(g, k)); GI.Polygon([GI.LinearRing([c; c[1:1]])]))
struct OwnExtent <: OwnVerbGrid end                # its cell extents are padded
@structured_quadrilateral OwnExtent except = (cell_extent,)
GridInterface.cell_extent(g::OwnExtent, k::Integer) = Extents.buffer(Structured.structured_cell_extent(g, k), (X=0.25, Y=0.25))
struct OwnTree <: OwnVerbGrid end                  # its tree is an R-tree
@structured_quadrilateral OwnTree except = (treeify, subtree, chunks)
struct OwnIntent <: OwnVerbGrid end                # it catches one intent
@structured_quadrilateral OwnIntent
GridInterface.treeify(g::OwnIntent, ::ForQueries) = :finest
struct HandJoined <: OwnVerbGrid end               # the traits and the ring by hand, no macro
GridInterface.isgrid(::HandJoined) = true
Structured.islattice(::HandJoined) = true
Structured.is_structured_quadrilateral_grid(::HandJoined) = true
GridInterface.ncells(g::HandJoined) = Structured.lattice_ncells(g)
GridInterface.cellshape(::HandJoined) = ConvexCells()
GridInterface.cell_boundary(g::HandJoined, k::Integer) = Structured.structured_cell_boundary(g, k)
GridInterface.treeify(g::HandJoined, n::Integer) = Structured.lattice_treeify(g, n)

# Two trees with the same nodes, extents and leaf indices, in the same order.
function sametree(a, b)
    STI.node_extent(a) == STI.node_extent(b) || return false
    STI.isleaf(a) == STI.isleaf(b) || return false
    if STI.isleaf(a)
        return collect(STI.child_indices_extents(a)) == collect(STI.child_indices_extents(b))
    end
    ca, cb = collect(STI.getchild(a)), collect(STI.getchild(b))
    return length(ca) == length(cb) && all(k -> sametree(ca[k], cb[k]), eachindex(ca))
end
samebits(a, b) = typeof(a) === typeof(b) && isequal(a, b)
ringbits(a, b) = typeof(a) === typeof(b) && length(a) == length(b) && all(t -> a[t] === b[t], eachindex(a))
polybits(a, b) = ringbits(collect(GI.getpoint(GI.getexterior(a))), collect(GI.getpoint(GI.getexterior(b))))

@testset "GridAndFaceMatrices" begin
    @testset "vertices are read once, at construction" begin
        g = CountedLonLat(24, 12)
        w = GridAndFaceMatrices(g)
        @test g.calls[] == 25 * 13
        @test w isa AbstractWrappedGrid && isgrid(w) && parent(w) === g && gridify(w) === w
        @test Structured.is_structured_quadrilateral_grid(w) && Structured.islattice(w)
        @test has_expensive_cell_geometry(g) && !has_expensive_cell_geometry(w)
        @test w.matrices isa Vector{Matrix{UnitSphericalPoint{Float64}}} && size(only(w.matrices)) == (25, 13)
        before = g.calls[]
        for k in 1:ncells(w)
            cell_geometry(w, k); cell_boundary(w, k); cell_corners(w, k); cell_extent(w, k)
        end
        tree = treeify(w; leaf_capacity=ForSweeps())
        @test leaves(tree) == 1:ncells(g)
        STI.depth_first_search(i -> nothing, _ -> true, tree)
        foreach(s -> (GridInterface.grid_extent(s); leaves(treeify(s)); subtree(w, s)), chunks(w, (5, 5)))
        subtree(w, 7:90)
        # a dual sweep that reads a polygon for every candidate pair
        other = GridAndFaceMatrices(CountedLonLat(17, 9))
        pairs = Ref(0)
        STI.dual_depth_first_search((i, j) -> (cell_geometry(w, i); cell_geometry(other, j); pairs[] += 1; nothing),
            Extents.intersects, tree, treeify(other; leaf_capacity=ForSweeps()))
        @test pairs[] > ncells(g) && g.calls[] == before && parent(other).calls[] == 18 * 10
        @test_throws BoundsError cell_geometry(w, 0)
        @test_throws BoundsError cell_boundary(w, ncells(w) + 1)
        @test_throws ArgumentError GridAndFaceMatrices(TinyPlanar(3, 2))
        @test_throws "GridAndGeometry" GridAndFaceMatrices(stored_squares(ForeignStored))
    end

    grids = (("lon/lat axes", lonlat_axes(ForeignAxes)), ("planar axes", planar_axes(ForeignAxes)),
             ("cube sphere", ForeignCubeSphere(4)), ("counted lon/lat", CountedLonLat(12, 6)),
             ("RegularGrid on the sphere", RegularGrid(GOC.Spherical(), collect(-180.0:30.0:180.0), collect(-90.0:30.0:90.0))),
             ("RegularGrid on the plane", RegularGrid(collect(0.0:1.0:9.0), collect(0.0:1.0:7.0))),
             ("CellBasedGrid", CellBasedGrid([(i + 0.1j, Float64(j)) for i in 0:8, j in 0:6])),
             ("own ring", OwnRing()), ("own blockextent", OwnBlock()), ("own cell_geometry", OwnPolygon()),
             ("own cell_extent", OwnExtent()), ("own tree", OwnTree()), ("own intent", OwnIntent()), ("joined by hand", HandJoined()))

    @testset "$name: the pair answers as the grid does, bit for bit" for (name, g) in grids
        w = GridAndFaceMatrices(g)
        n = ncells(g)
        @test ncells(w) == n && cellshape(w) === cellshape(g) && best_manifold(w) == best_manifold(g)
        for f in 1:Structured.nfaces(g)
            ni, nj = Structured.facesize(g, f)
            @test all(Structured.facevertex(w, f, a, b) === Structured.facevertex(g, f, a, b) for a in 1:ni+1, b in 1:nj+1)
        end
        @test all(k -> ringbits(collect(cell_boundary(w, k)), collect(cell_boundary(g, k))), 1:n)
        @test all(k -> ringbits(collect(cell_corners(w, k)), collect(cell_corners(g, k))), 1:n)
        @test all(k -> polybits(cell_geometry(w, k), cell_geometry(g, k)), 1:n)
        @test all(k -> samebits(cell_extent(w, k), cell_extent(g, k)), 1:n)
        @test all(k -> cell_area(w, k) === cell_area(g, k), 1:n)
        ni, nj = Structured.facesize(g, 1)
        for (ir, jr) in ((1:ni, 1:nj), (2:3, 1:2), (ni:ni, nj:nj))
            @test samebits(Structured.blockextent(w, 1, ir, jr), Structured.blockextent(g, 1, ir, jr))
        end
        for hint in (Balanced(), ForSweeps(), 4, 1)
            @test sametree(treeify(w; leaf_capacity=hint), treeify(g; leaf_capacity=hint))
        end
        @test sametree(treeify(w), treeify(g)) && samebits(GridInterface.grid_extent(w), GridInterface.grid_extent(g))
        if chunks(g) !== nothing
            cw, cg = chunks(w, (3, 2)), chunks(g, (3, 2))
            @test length(cw) == length(cg) && length(chunks(w)) == length(chunks(g))
            for c in eachindex(cw)
                @test parentindices(cw[c]) == parentindices(cg[c])
                @test samebits(GridInterface.grid_extent(cw[c]), GridInterface.grid_extent(cg[c]))
                @test sametree(treeify(cw[c]), treeify(cg[c])) && sametree(subtree(w, cw[c]), subtree(g, cg[c]))
            end
            @test chunkat(w, n) == chunkat(g, n)
        end
        @test all(k -> collect(neighbors(w, k)) == collect(neighbors(g, k)), 1:n)
        @test all(k -> collect(neighbors(w, k; connectivity=Edge())) == collect(neighbors(g, k; connectivity=Edge())), 1:n)
        @test vertex_key(w, n, 1) == vertex_key(g, n, 1)
        @test cellat(w, cell_centroid(g, n ÷ 2)) == cellat(g, cell_centroid(g, n ÷ 2))
        @test Structured.facecross(w, 1, 1, 1, 4) == Structured.facecross(g, 1, 1, 1, 4)
        @test collect(Structured.facefan(w, 1, 2, 2)) == collect(Structured.facefan(g, 1, 2, 2))
        # the grid's own polygon type joins the family's in a union: which one is read is settled at construction
        Tw, Tg = only(Base.return_types(cell_geometry, (typeof(w), Int))), only(Base.return_types(cell_geometry, (typeof(g), Int)))
        @test g isa OwnPolygon ? (Tg <: Tw && Tw isa Union) : Tw === Tg
        @test only(Base.return_types(cell_boundary, (typeof(w), Int))) === only(Base.return_types(cell_boundary, (typeof(g), Int)))
        @test only(Base.return_types(cell_extent, (typeof(w), Int))) === only(Base.return_types(cell_extent, (typeof(g), Int)))
    end

    @testset "a verb the grid answers itself forwards" begin
        stored(g) = !has_expensive_cell_geometry(GridAndFaceMatrices(g))
        @test stored(OwnBlock()) && stored(OwnExtent()) && stored(OwnTree()) && stored(OwnIntent())
        @test !stored(OwnRing()) && !stored(OwnPolygon()) && !stored(HandJoined())
        @test GridAndFaceMatrices(OwnBlock()).own_blockextent && GridAndFaceMatrices(OwnPolygon()).own_geometry &&
            GridAndFaceMatrices(OwnIntent()).own_intent
        w = GridAndFaceMatrices(OwnBlock())
        @test !w.own_geometry && !w.own_intent && !GridAndFaceMatrices(OwnRing()).own_blockextent
        # the planar axis pair answers `blockextent` itself: four reads
        rg = RegularGrid(collect(0.0:1.0:9.0), collect(0.0:1.0:7.0))
        @test GridAndFaceMatrices(rg).own_blockextent && !GridAndFaceMatrices(lonlat_axes(ForeignAxes)).own_blockextent
        # the tree holds the pair only when the tree is the family's
        holds(w) = treeify(w) isa Structured.TopDownQuadtreeCursor{typeof(w)}
        @test holds(GridAndFaceMatrices(OwnBlock())) && holds(GridAndFaceMatrices(OwnRing())) && holds(GridAndFaceMatrices(rg))
        @test !holds(GridAndFaceMatrices(OwnIntent())) && !holds(GridAndFaceMatrices(OwnTree())) && !holds(GridAndFaceMatrices(HandJoined()))
        @test treeify(GridAndFaceMatrices(OwnIntent()); leaf_capacity=ForQueries()) === :finest
        @test chunks(GridAndFaceMatrices(OwnTree())) === chunks(OwnTree())
        # the record the macros leave
        @test Structured._family_verbs(OwnBlock()) == Structured.STRUCTURED_VERBS
        @test Structured._family_verbs(OwnRing()) == Tuple(setdiff(Structured.STRUCTURED_VERBS, (:cell_boundary, :cell_corners)))
        @test Structured._family_verbs(stored_squares(ForeignStored)) == Structured.LATTICE_VERBS
        @test Structured._family_verbs(HandJoined()) == () && Structured._family_verbs(GridAndTree(OwnBlock())) == ()
        @test !(:maxneighbors in Structured._family_verbs(rg)) && :cell_boundary in Structured._family_verbs(rg)
    end

    @testset "reads allocate nothing and infer" begin
        for g in (lonlat_axes(ForeignAxes), ForeignCubeSphere(4), planar_axes(ForeignAxes))
            w = GridAndFaceMatrices(g)
            @test @inferred(GridAndFaceMatrices(g)) isa GridAndFaceMatrices
            @test @inferred(cell_geometry(w, 5)) == cell_geometry(g, 5)
            @test collect(@inferred(cell_boundary(w, 5))) == collect(cell_boundary(g, 5))
            @test @inferred(cell_extent(w, 5)) == cell_extent(g, 5)
            @test @inferred(Structured.facevertex(w, 1, 2, 2)) === Structured.facevertex(g, 1, 2, 2)
            @test_noalloc cell_geometry(w, 5)
            @test_noalloc cell_boundary(w, 5)
            @test_noalloc cell_extent(w, 5)
            @test_noalloc Structured.blockextent(w, 1, 1:2, 1:2)
        end
    end

    @testset "bytes per cell" begin
        sphere = GridAndFaceMatrices(lonlat_axes(ForeignAxes, 360, 180))
        plane = GridAndFaceMatrices(planar_axes(ForeignAxes, 200, 200))
        @test sizeof(eltype(only(sphere.matrices))) == 24 && sizeof(eltype(only(plane.matrices))) == 16
        @test 24 < Base.summarysize(sphere.matrices) / ncells(sphere) < 24.3
        @test 16 < Base.summarysize(plane.matrices) / ncells(plane) < 16.2
    end

    @testset "it composes with the other wrappers" begin
        g = lonlat_axes(ForeignAxes)
        w = GridAndFaceMatrices(g)
        t = treeify(w)
        gt = GridAndTree(w, t)
        @test treeify(gt) === t && !has_expensive_cell_geometry(gt) && polybits(cell_geometry(gt, 7), cell_geometry(g, 7))
        gg = GridAndGeometry(w)
        @test polybits(cell_geometry(gg, 7), cell_geometry(g, 7)) && Structured.is_structured_quadrilateral_grid(gg)
        s = subset(w, [3, 40, 41])
        @test polybits(cell_geometry(s, 2), cell_geometry(g, 40)) && !has_expensive_cell_geometry(s)
        # a consumer's two lines: the matrices where the family reads them, the polygons otherwise
        function stored(grid)
            has_expensive_cell_geometry(grid) && Structured.is_structured_quadrilateral_grid(grid) && (grid = GridAndFaceMatrices(grid))
            has_expensive_cell_geometry(grid) && (grid = GridAndGeometry(grid))
            return grid
        end
        @test stored(CountedLonLat(6, 3)) isa GridAndFaceMatrices && stored(OwnBlock()) isa GridAndFaceMatrices
        @test stored(OwnRing()) isa GridAndGeometry{<:GridAndFaceMatrices} && stored(CountedHexes(3, 2)) isa GridAndGeometry{CountedHexes}
        @test stored(planar_axes(ForeignAxes)) isa ForeignAxes
        @test all(g -> !has_expensive_cell_geometry(stored(g)), (CountedLonLat(6, 3), OwnRing(), OwnPolygon(), HandJoined(), CountedHexes(3, 2)))
    end

    @testset "conformance on a wrapped grid" begin
        for (name, g) in (("lon/lat axes", lonlat_axes(ForeignAxes)), ("cube sphere", ForeignCubeSphere(3)),
                          ("planar axes", planar_axes(ForeignAxes)), ("own ring", OwnRing()))
            w = GridAndFaceMatrices(g)
            @test [r.law for r in check_grid(w).results if r.status === :fail] == [r.law for r in check_grid(g).results if r.status === :fail]
        end
        test_grid(GridAndFaceMatrices(ForeignCubeSphere(3)); name="GridAndFaceMatrices of a cube sphere")
        test_grid(GridAndFaceMatrices(lonlat_axes(ForeignAxes)); name="GridAndFaceMatrices of lon/lat axes")
    end
end
