using Test
include("grids.jl")
using GridInterfaceConformance
const STI = GridInterface.STI

leaves(tree) = (out = Int[]; STI.depth_first_search(i -> (push!(out, i); nothing), _ -> true, tree); sort!(out))

# Zero-allocation checks hold from Julia 1.12 on. An older compiler leaves a
# few bytes behind the same code, so there a non-zero count is recorded as
# broken and a count of zero still passes.
const ZERO_ALLOC = VERSION >= v"1.12"
macro test_noalloc(ex)
    check = :($(Expr(:macrocall, Symbol("@allocated"), __source__, ex)) == 0)
    return esc(Expr(:macrocall, Symbol("@test"), __source__, check, :(broken = !ZERO_ALLOC && !$(copy(check)))))
end
# the laws a report fails: on Julia < 1.12 the zero-allocation laws are broken, not failed
expected_fails(laws) = ZERO_ALLOC ? laws : filter(l -> !occursin("allocates nothing", l), laws)

@testset "GridInterface" begin

@testset "identity" begin
    g = TinyPlanar(3, 2)
    @test ncells(g) == 6
    @test cell_id(g, 4) == 4
    @test_throws BoundsError cell_id(g, 0)
    @test_throws BoundsError cell_id(g, 7)
    @test localindex(g, 5) == 5
    @test localindex(g, 9) === nothing
    @test cellidtypes(g) == (Int,)
    @test cell_id(g, 2, Int) == 2
    @test_throws ArgumentError cell_id(g, 2, Float64)
    @test globalindex(g, 3) == 3
    @test localindex(g, cell_id(g, 2)) == 2
    @test globalindex(g, cell_id(g, 2)) == 2
    ig = IdPlanar(3, 2)                       # typed ids
    @test cell_id(ig, 5) == PlanarCell(1, 1)
    @test localindex(ig, PlanarCell(1, 1)) == 5
    @test localindex(ig, PlanarCell(3, 0)) === nothing
    @test cellidtypes(ig) == (PlanarCell,)
    @test cell_id(ig, 3, PlanarCell) == PlanarCell(2, 0)
    # `CellID{T}()` selects ids of type `T`; an undeclared one is refused up front
    @test collect(neighbors(ig, 3, CellID{PlanarCell}())) == [cell_id(ig, j) for j in neighbors(ig, 3)]
    @test_throws ArgumentError neighbors(ig, 3, CellID{Float64}())
    @test_throws "cellidtypes" neighbors(ig, 3, CellID{Float64}())
    @test CellID(PlanarCell) === CellID{PlanarCell}()
    # a selector is an instance: a bare type is refused, naming the spelling that works
    @test_throws "write `CellID{PlanarCell}()`" neighbors(ig, 3, PlanarCell)
    @test_throws "write `LocalIndex()`" neighbors(ig, 3, LocalIndex)
    @test_throws "write `GlobalIndex()`" neighbors(ig, 3, GlobalIndex)
    @test_throws "write `CellID{T}()`" neighbors(ig, 3, CellID)
    @test_throws "write `CellID{PlanarCell}()`" neighbors(ig, 3, CellID{PlanarCell})
end

@testset "geometry" begin
    g = TinyPlanar(3, 2)
    @test cellshape(g) isa SingleRing
    @test collect(cell_boundary(g, 1)) == [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    poly = cell_geometry(g, 5)
    @test GI.trait(poly) isa GI.PolygonTrait
    @test GI.npoint(poly) == 5
    @test cell_area(g, 1) ≈ 1.0
    @test all(cell_centroid(g, 1) .≈ (0.5, 0.5))
    @test cell_extent(g, 6) == Extents.Extent(X=(2.0, 3.0), Y=(1.0, 2.0))
    s = TinyCubeSphere(2)
    @test sum(cell_area(s, i) for i in 1:ncells(s)) ≈ 4π rtol = 1e-10
    @test cell_extent(s, 1) isa SphericalCap
    bag = PolygonBag()
    @test cellshape(bag) isa GeneralCells
    @test_throws ArgumentError cell_boundary(bag, 1)
    @test cell_area(bag, 3) ≈ 16 - 4
end

@testset "location" begin
    g = TinyPlanar(3, 2)
    @test cellat(g, (0.5, 0.5)) == 1
    @test cellat(g, (2.5, 1.5)) == 6
    @test cellat(g, (1.0, 0.5)) == 1          # shared edge: lowest index
    @test cellat(g, (5.0, 5.0)) === nothing
    bag = PolygonBag()
    @test cellat(bag, (1.5, 1.5)) == 1        # overlap: lowest index
    @test cellat(bag, (2.5, 2.5)) == 2
    @test cellat(bag, (12.0, 2.0)) === nothing  # in the hole
    @test cellat(bag, (22.5, 0.5)) == 4         # second part of the multipolygon
    s = TinyCubeSphere(2)
    for i in 1:ncells(s)
        @test cellat(s, cell_centroid(s, i)) == i
    end
    rg = RegularGrid(collect(0.0:1.0:16.0), collect(0.0:1.0:16.0))     # analytic location
    @test cellat(rg, (3.3, 7.7)) == GridInterface.fallback_cellat(GOC.Planar(), rg, (3.3, 7.7))
    @test_noalloc cellat(rg, (3.3, 7.7))
end

@testset "tree" begin
    g = TinyPlanar(4, 3)
    t = treeify(g)
    @test STI.isspatialtree(t)
    @test leaves(t) == 1:12
    @test leaves(subtree(g, [2, 5, 7])) == [2, 5, 7]
    gt = GridAndTree(g, t)
    @test treeify(gt) === t
    @test ncells(gt) == 12 && cell_area(gt, 3) == cell_area(g, 3) && cellat(gt, (1.5, 0.5)) == 2
    @test query(g, Extents.Extent(X=(0.5, 1.5), Y=(0.5, 0.6))) == [1, 2]
    rg = RegularGrid(collect(0.0:1.0:16.0), collect(0.0:1.0:16.0))     # a grid with its own tree
    ct = treeify(rg)
    @test ct isa Structured.TopDownQuadtreeCursor
    @test leaves(ct) == 1:ncells(rg)
    @test_noalloc treeify(rg)
    @test leaves(subtree(rg, [3, 40, 41, 200])) == [3, 40, 41, 200]
    s = subset(rg, 17:32)
    @test leaves(treeify(s)) == 1:16
end

@testset "subsets and chunks" begin
    g = TinyPlanar(4, 3)
    s = subset(g, [2, 3, 6, 7])
    @test ncells(s) == 4 && parent(s) === g
    @test cell_id(s, 3) == 6
    @test globalindex(s, cell_id(s, 3)) == 6
    @test localindex(s, 7) == 4 && localindex(s, 1) === nothing
    @test cell_boundary(s, 1) == cell_boundary(g, 2)
    @test gridrelation(s) isa ParentGrid
    @test halo(s) == [1, 4, 5, 8, 9, 10, 11, 12]
    @test border(s) == [1, 2, 3, 4]
    @test isempty(interior(s))
    @test neighbors(s, 1; connectivity=Edge()) |> sort == [2, 3]
    rg = RegularGrid(collect(0.0:1.0:16.0), collect(0.0:1.0:16.0))
    ch = chunks(rg, (8, 8))
    @test length(ch) == 4
    @test sort(reduce(vcat, [collect(parentindices(c)) for c in ch])) == 1:256
    @test grid_extent(ch[2]) == Extents.Extent(X=(8.0, 16.0), Y=(0.0, 8.0))
    # a subset's extent is its parent's answer: the members' union by default
    @test grid_extent(subset(g, [2, 3, 6, 7])) == Extents.Extent(X=(1.0, 3.0), Y=(0.0, 2.0))
    @test grid_extent(subset(subset(g, [2, 3, 6, 7]), [1, 3])) == Extents.Extent(X=(1.0, 2.0), Y=(0.0, 2.0))
end

@testset "neighbours" begin
    g = TinyPlanar(3, 3)
    @test sort(neighbors(g, 5)) == [1, 2, 3, 4, 6, 7, 8, 9]
    @test sort(neighbors(g, 5; connectivity=Edge())) == [2, 4, 6, 8]
    @test sort(neighbors(g, 1)) == [2, 4, 5]
    @test sort(ring(g, 1, 2)) == [3, 6, 7, 8, 9]
    @test neighbors(g, 1, LocalIndex()) == neighbors(g, 1)
    s = TinyCubeSphere(2)
    @test length(neighbors(s, 1)) == 7               # cube corner: 3-valent vertex
    @test length(neighbors(s, 1; connectivity=Edge())) == 4
    rg = RegularGrid(collect(0.0:1.0:4.0), collect(0.0:1.0:4.0))       # analytic neighbours
    @test sort(neighbors(rg, 1)) == sort(GridInterface.fallback_neighbors(GOC.Planar(), rg, 1, Vertex()))
end

@testset "dual" begin
    g = TinyPlanar(3, 2)
    @test nvertices(g) == 12
    @test length(cell_vertices(g, 1)) == 4
    v = cell_vertices(g, 1)[3]                        # (1,1): shared by cells 1,2,4,5
    @test sort(collect(vertex_cells(g, v))) == [1, 2, 4, 5]
    D = dual(g)
    @test ncells(D) == 12
    @test length(cell_boundary(D, v)) == 4
    @test cell_centroid(D, v) == vertex_point(g, v)
    @test_throws ArgumentError dual(PolygonBag())
    s = TinyCubeSphere(2)
    @test nvertices(s) == 26                          # 6·(3²) − 12·3 + 8 = 26
    @test all(v -> length(vertex_cells(s, v)) in (3, 4), 1:26)
end

@testset "analytic vertex numbering" begin
    # explicit connectivity, no keys: nothing is built, the keys are derived
    m = ExplicitQuads()
    @test has_analytic_vertex_numbering(m) && !has_analytic_vertices(m)
    @test dual(m).table === nothing && GridAndVertices(m).table === nothing
    @test ncells(dual(m)) == 9 && nvertices(GridAndVertices(m)) == 9
    @test all(v -> vertex_index(m, vertex_key(m, v)) == v, 1:9)
    @test vertex_key(m, 5) == VertexKey(1, 3) && vertex_key(m, 2, 4) == VertexKey(1, 3) && vertex_key(m, 9) == VertexKey(4, 3)
    @test all(i -> [vertex_index(m, k) for k in cell_vertex_keys(m, i)] == cell_vertices(m, i), 1:4)
    @test all(i -> all(k -> vertex_key(m, i, k) == cell_vertex_keys(m, i)[k], 1:4), 1:4)
    @test all(v -> vertex_cells(m, vertex_key(m, v)) == vertex_cells(m, v), 1:9)
    @test all(v -> vertex_point(m, vertex_key(m, v)) == vertex_point(m, v), 1:9)
    @test all(v -> vertex_isopen(m, vertex_key(m, v)) == vertex_isopen(m, v), 1:9)
    @test count(v -> vertex_isopen(m, v), 1:9) == 8
    gv = GridAndVertices(m)
    @test cell_vertices(gv, 2) === cell_vertices(m, 2) && vertex_key(gv, 5) == VertexKey(1, 3)
    D = dual(m)
    @test length(cell_boundary(D, 5)) == 4 && cell_centroid(D, 5) == (1.0, 1.0) && cellat(D, (1.1, 0.9)) == 5
    @test dual_ring_cells(D, 5) == [4, 3, 1, 2] && dual_ring_cells(D, 2) == [0, 0, 2, 1, 0]
    rep = check_grid(m; name="ExplicitQuads")
    @test !any(r -> r.status === :fail, rep.results)
    any(r -> r.status === :fail, rep.results) && print_report(rep)
    @test any(r -> r.family === :dual && occursin("no vertex precomputation", r.law) && r.status === :pass, rep.results)
    @test any(r -> r.family === :dual && occursin("derived keyed verbs", r.law) && r.status === :pass, rep.results)
    # A planar regional dual fails the same two laws as dual(TinyPlanar(3, 2)):
    # its rings are built per call, and its own (second-order) median dual has
    # degenerate rings.
    dual_fails = ["dual cells are valid CCW rings (≥ 3 points)", "forwarding sweep over extent allocates nothing"]
    rep = check_grid(D; name="dual of ExplicitQuads")
    @test [r.law for r in rep.results if r.status === :fail] == expected_fails(dual_fails)
    # the declaration without the methods is a provider error, not a silent fallback
    f = ForgetfulQuads()
    @test_throws ArgumentError nvertices(f)
    @test_throws ArgumentError cell_vertices(f, 1)
    @test_throws ArgumentError vertex_key(f, 1)
    e = try nvertices(f); nothing catch e; e end
    @test occursin("has_analytic_vertex_numbering", e.msg) && occursin("nvertices", e.msg)
    # analytic keys without a numbering: the numbering is derived and held by the dual
    k = KeyedPlanar(3, 2)
    @test has_analytic_vertices(k) && !has_analytic_vertex_numbering(k)
    @test nvertices(k) == 12 && dual(k).table isa GridInterface.Vertices.VertexNumbering &&
        GridAndVertices(k).table isa GridInterface.Vertices.VertexNumbering
    @test all(v -> vertex_index(k, vertex_key(k, v)) == v, 1:12)
    @test collect(cell_vertices(k, 5)) == collect(cell_vertices(TinyPlanar(3, 2), 5))
    rep = check_grid(k; name="KeyedPlanar")
    @test !any(r -> r.status === :fail, rep.results)
    any(r -> r.status === :fail, rep.results) && print_report(rep)
    rep = check_grid(dual(k); name="dual of KeyedPlanar")
    @test [r.law for r in rep.results if r.status === :fail] == expected_fails(dual_fails)
end

@testset "round-one revisions" begin
    # required set of four, on the sphere, with collapsing pole corners
    g = MinLonLat(12, 6)
    @test sum(cell_area(g, i) for i in 1:ncells(g)) ≈ 4π rtol = 1e-10
    @test length(cell_boundary(g, 1)) == 4 && length(cell_corners(g, 1)) == 3   # south-pole cell
    @test length(cell_corners(g, 20)) == 4
    buf = UnitSphericalPoint{Float64}[]
    @test cell_boundary!(buf, g, 20) == collect(cell_boundary(g, 20)) && buf == collect(cell_boundary(g, 20))
    @test edgekind(g) isa GeodesicEdges
    @test cellsize(g) > 0
    @test cellat(g, cell_centroid(g, 30)) == 30
    @test cellat(g, GO.UnitSphereFromGeographic()((-179.0, 89.0))) == 61          # north-pole fan
    # the antipode of a cell is outside it (signed winding)
    c = cell_centroid(g, 30)
    @test !cell_contains(g, 30, UnitSphericalPoint(-c[1], -c[2], -c[3]))
    # spherical types are enforced
    @test_throws ArgumentError cellat(g, (10.0, 20.0))
    @test_throws ArgumentError cell_extent(TupleLonLat(), 1)
    rep = check_grid(TupleLonLat())
    @test any(r -> r.status === :fail && occursin("UnitSphericalPoint", r.law), rep.results)
    # dual: pole vertices are 12-cell fans, everything closes on a global grid
    @test nvertices(g) == 12 * 5 + 2
    pole = cell_vertices(g, 1)[1]
    @test length(vertex_cells(g, pole)) == 12 && !vertex_isopen(g, pole)
    @test !any(v -> vertex_isopen(g, v), 1:nvertices(g))
    D = dual(g)
    @test sum(v -> cell_area(D, v), 1:ncells(D)) ≈ 4π rtol = 1e-8
    @test cellat(D, vertex_point(g, 7)) == 7
    k = vertex_key(g, 7)
    @test vertex_index(g, k) == 7 && k isa VertexKey
    @test [vertex_index(g, kk) for kk in cell_vertex_keys(g, 20)] == collect(cell_vertices(g, 20))
    # GridAndTree, split_weight
    gt = GridAndTree(g)
    @test split_weight(gt) == split_weight(gt.tree)
    @test cellat(gt, cell_centroid(g, 3)) == 3

    # neighbours: disc, maxring, subsets clipped and unclipped
    p = TinyPlanar(5, 5)
    @test neighbors(p, 13, 1) |> sort == sort(neighbors(p, 13))
    @test length(neighbors(p, 13, 2)) == 24
    @test neighbors(p, 1; connectivity=Edge()) == [2, 6]                     # aligned CCW from edge (c1, c2)
    s = subset(p, [7, 8, 9, 12, 13, 14])
    @test collect(neighbors(s, 5)) |> sort == [1, 2, 3, 4, 6]
    loc = collect(neighbors(s, 5, LocalIndex()))
    @test length(loc) == 8 && count(==(OUTSIDE), loc) == 3
    @test collect(neighbors(s, 5, GlobalIndex())) == collect(neighbors(p, 13))
    @test halo(s) == halo(p, [7, 8, 9, 12, 13, 14])
    @test collect(interior(subset(p, collect(1:25)))) == 1:25
    bag = PolygonBag()
    @test neighbors(bag, 1) == [2]                                            # touching
    @test winding(bag) isa Unordered

    # collections: three spaces, algebra, cellsat, query predicates
    a = subset(p, [1, 2, 3, 4]); b = subset(p, [3, 4, 5, 6])
    @test parentindices(union(a, b)) == 1:6
    @test parentindices(intersect(a, b)) == [3, 4]
    @test parentindices(setdiff(a, b)) == [1, 2]
    @test parentindices(grow(subset(p, [13]), 1)) == [7, 8, 9, 12, 13, 14, 17, 18, 19]
    @test cellsat(bag, (1.5, 1.5)) == [1, 2]
    box = Extents.Extent(X=(0.5, 2.0), Y=(0.5, 2.0))
    @test query(p, Intersects(box)) == [1, 2, 3, 6, 7, 8, 11, 12, 13]
    @test query(p, Within(Extents.Extent(X=(0.0, 2.0), Y=(0.0, 1.0)))) == [1, 2]
    @test query(p, CentroidIn(box)) == [1, 2, 6, 7]
    @test query(p, Contains(Extents.Extent(X=(0.2, 0.4), Y=(0.2, 0.4)))) == [1]
    q = query(g, Intersects(Extents.Extent(X=(-10.0, 10.0), Y=(-10.0, 10.0))))
    @test !isempty(q) && all(i -> 2 <= (i - 1) ÷ 12 <= 3, q)
    @test query(g, CentroidIn(Extents.Extent(X=(-180.0, 180.0), Y=(60.0, 90.0)))) == 61:72
    # the predicates are DE9IM.jl's; CentroidIn is GridInterface's own
    @test Intersects === GridInterface.DE9IM.Intersects && Intersects(box) isa QueryPredicate
    @test CentroidIn(box) isa QueryPredicate && !(CentroidIn(box) isa DE9IMPredicate)
    @test parent(Intersects(box)) === box && parent(CentroidIn(box)) === box
    @test query(p, box) == query(p, Intersects(box))
    @test query(p, CoveredBy(Extents.Extent(X=(0.0, 2.0), Y=(0.0, 1.0)))) == [1, 2]
    @test query(p, Covers(Extents.Extent(X=(0.2, 0.4), Y=(0.2, 0.4)))) == [1]
    @test query(p, Disjoint(box)) == setdiff(1:ncells(p), query(p, Intersects(box)))
    cap = GridInterface.SphericalCap(GridInterface.UnitSphereFromGeographic()((0.0, 0.0)), 0.3)
    @test query(g, Disjoint(cap)) == setdiff(1:ncells(g), query(g, Intersects(cap)))
    @test query(g, CoveredBy(cap)) == query(g, Within(cap))
    @test query(g, Covers(cap)) == query(g, Contains(cap))
    for P in (Touches, Crosses, Overlaps, Equals)   # no generic test for these
        @test_throws "has no test for $(nameof(P))" query(p, P(box))
        @test_throws ArgumentError query(g, P(cap))
    end
    @test_throws "needs a region" query(p, Intersects())
    @test_throws "no keyword arguments" query(p, Intersects(box; tol=1))
    @test query(GridAndTree(p), Disjoint(box)) == query(p, Disjoint(box))

    # chunks: lazy, chunkat, a provider's second chunking
    rg = RegularGrid(collect(0.0:1.0:16.0), collect(0.0:1.0:16.0))
    ch = chunks(rg, (8, 8))
    @test length(ch) == 4 && chunkat(ch, 200) == 3 && 200 in parentindices(ch[3])
    @test length(chunks(rg, (4, 4))) == 16
    @test leaves(subtree(rg, subset(rg, 17:32))) == 17:32
end

@testset "restriction: the grid's own tree over a subset of its cells" begin
    g = RegularGrid(collect(0.0:1.0:16.0), collect(0.0:1.0:16.0))   # its own quadtree, 2x2 leaves
    walk(n) = STI.isleaf(n) ? Int[i for (i, _) in STI.child_indices_extents(n)] :
              reduce(vcat, (walk(c) for c in STI.getchild(n)); init=Int[])
    depth(n) = STI.isleaf(n) ? 0 : 1 + maximum(depth, STI.getchild(n))
    entries(n) = STI.isleaf(n) ? collect(STI.child_indices_extents(n)) :
                 reduce(vcat, (entries(c) for c in STI.getchild(n)); init=Tuple{Int,Any}[])
    # spans: every tree GridInterface builds answers, the R-tree does not
    t = treeify(g)
    @test span_range(index_span(t)) == 1:ncells(g)
    @test all(c -> sort(collect(subtree_indices(c))) == filter(i -> span_mayhold(index_span(c), [i]), 1:ncells(g)), STI.getchild(t))
    @test index_span(treeify(TinyPlanar(6, 5))) === nothing
    # a chunk roots at its own node (the tile's block): the span is the chunk
    c = chunks(g, (8, 8))[3]
    st = subtree(g, c)
    @test sort(collect(subtree_indices(st))) == sort(collect(parentindices(c))) && depth(st) < depth(t)
    @test split_weight(st) == ncells(c) && sort!(walk(st)) == sort(collect(parentindices(c)))
    @test filter(i -> span_mayhold(index_span(st), [i]), 1:ncells(g)) == sort(collect(parentindices(c)))
    @test_noalloc subtree(g, c)
    # a vector of members prunes by span and filters leaves; emitted in leaf order
    v = [3, 40, 41, 200, 201, 202, 203, 255]
    sv = subtree(g, v)
    @test sort!(walk(sv)) == v && sort(subtree_indices(sv)) == v && split_weight(sv) <= split_weight(sv.node)
    @test STI.nchild(sv) == 4 && all(c -> !isempty(walk(c)), STI.getchild(sv))      # every quarter holds members
    @test STI.getchild(sv, 2) == collect(STI.getchild(sv))[2]
    @test sort!(walk(subtree(g, [255, 3, 40]))) == [3, 40, 255]                          # unsorted members are sorted
    @test sort!(walk(subtree(g, 201:204))) == 201:204
    @test STI.nchild(subtree(g, Int[])) == 0 && isempty(walk(subtree(g, Int[])))
    # a subset's own tree is the parent's, restricted, emitting the subset's local indices
    s = subset(g, v)
    ts = treeify(s)
    @test ts isa MaskedCursor{<:Structured.TopDownQuadtreeCursor} && sort!(walk(ts)) == 1:length(v) && sort(subtree_indices(ts)) == 1:length(v)
    @test index_span(ts) == 1:length(v) && all(e -> e[2] == cell_extent(s, e[1]), entries(ts))
    r = subset(g, 17:32)
    tr = treeify(r)
    @test index_span(tr) == 1:16 && sort!(walk(tr)) == 1:16 && sort(subtree_indices(tr)) == 1:16 && split_weight(tr) == 16
    ss = subset(r, [2, 5, 9])           # a subset of a subset restricts twice
    @test sort!(walk(treeify(ss))) == 1:3 && index_span(treeify(ss)) == 1:3
    @test leaves(subtree(r, ss)) == [2, 5, 9]
    # the exception: a grid with no tree of its own keeps the R-tree over just the cells
    p = TinyPlanar(6, 5)
    @test GridInterface.Trees.own_tree(p, 4) === nothing && !(subtree(p, 1:30) isa MaskedCursor) &&
        leaves(subtree(p, [2, 9])) == [2, 9]
    @test !(treeify(subset(p, 1:4)) isa MaskedCursor) && leaves(treeify(subset(p, 1:4))) == 1:4
    @test GridInterface.Trees.own_tree(g, 4) isa Structured.TopDownQuadtreeCursor &&
        Int(GridInterface.Trees.SubtreeCapacity(3)) == 3 &&
        GridInterface.Trees.SubtreeCapacity(3) == 3 && max(GridInterface.Trees.SubtreeCapacity(3), 2) == 3
    # a lattice block: three rows of two from a stride of ten; the rows' gaps hold nothing
    b = LatticeBlock(11, 2, 10, 3)
    @test span_range(b) == 11:32 && span_mayhold(b, 11:12) && span_mayhold(b, 32:40) && span_mayhold(b, 1:11)
    @test !span_mayhold(b, 13:20) && !span_mayhold(b, 23:30) && !span_mayhold(b, 33:40) && !span_mayhold(b, 1:10) && !span_mayhold(b, 5:4)
    @test span_mayhold(b, [5, 22, 40]) && span_inside(b, 11:32) && !span_inside(b, 12:32) && span_inside(11:32, 1:40) && !span_inside(11:32, 12:40)
    @test span_mayhold(nothing, 1:0) && !span_inside(nothing, 1:10) && span_range(1:3) == 1:3
end

@testset "restriction laws over every tree kind and cell set" begin
    # A point under an extent: planar boxes, or caps over unit-sphere vertices.
    holds(e::Extents.Extent, v) = e.X[1] - 1e-9 <= GI.x(v) <= e.X[2] + 1e-9 && e.Y[1] - 1e-9 <= GI.y(v) <= e.Y[2] + 1e-9
    holds(e::SphericalCap, v) = e.radius >= pi ||
        GO.UnitSpherical.spherical_distance(e.point, UnitSphericalPoint(v[1], v[2], v[3])) <= e.radius + 1e-9
    bounds(e, grid, p) = all(v -> holds(e, v), cell_boundary(grid, p))
    # (a) the leaves emit exactly `want`, once each; (b) every node and leaf extent
    # bounds its members' cells; (c) `subtree_indices` is the members in traversal
    # order; (d) `split_weight` bounds the members and never grows going down.
    # `pos(k)` is the grid's cell index that an emitted `k` names.
    function laws(t, want, grid, pos)
        ok = true
        function visit(n, w0)
            es = STI.isleaf(n) ? collect(STI.child_indices_extents(n)) : nothing
            mem = es === nothing ? reduce(vcat, (visit(c, split_weight(n)) for c in STI.getchild(n)); init=Int[]) :
                  Int[k for (k, _) in es]
            w, ext = split_weight(n), STI.node_extent(n)
            ok &= collect(subtree_indices(n)) == mem && length(mem) <= w <= w0
            ok &= all(k -> bounds(ext, grid, pos(k)), mem)
            es === nothing || (ok &= all(((k, e),) -> bounds(e, grid, pos(k)), es))
            return mem
        end
        mem = visit(t, typemax(Int))
        return ok && sort(mem) == want && allunique(mem)
    end
    # contiguous, a chunk, sparse (deterministic scatter), single and empty
    function cellsets(grid)
        N = ncells(grid)
        scatter(m, k) = sort!(unique([mod(i * 7919 + k * 104729, N) + 1 for i in 1:m]))
        sets = Any[1:N, 2:N÷3, N÷2:N, [N ÷ 2], N:N, scatter(5, 1), scatter(N ÷ 4, 2), scatter(N ÷ 2, 3), Int[], 1:0]
        ch = chunks(grid)
        ch === nothing || append!(sets, (ch[1], ch[length(ch)], collect(parentindices(ch[(length(ch) + 1) ÷ 2]))))
        return sets
    end
    grids = (("TopDownQuadtreeCursor", RegularGrid(collect(0.0:1.0:24.0), collect(0.0:1.0:6.0))),
             ("FaceRootTree", TinyCubeSphere(4)), ("R-tree", TinyPlanar(7, 5)))
    for (name, g) in grids, cs in cellsets(g), hint in (ForQueries(), Balanced(), ForSweeps())
        cells = collect(Int, isgrid(cs) ? parentindices(cs) : cs)
        name == "R-tree" && isempty(cells) && continue      # an R-tree over no cells does not build
        @test laws(subtree(g, cs; leaf_capacity=hint), cells, g, identity)
        isgrid(cs) && continue
        # (e) a subset's own tree emits its local indices, which name the parent's cells
        s = subset(g, cells)
        @test laws(treeify(s; leaf_capacity=hint), collect(1:length(cells)), g, k -> cells[k])
        @test all(k -> cell_extent(s, k) == cell_extent(g, cells[k]), unique([1, length(cells)]) ∩ (1:length(cells)))
    end
    # a lattice block against a vector is exact: members in the row gaps hold nothing,
    # so one member under a wide face roots the restriction at its leaf
    b = LatticeBlock(11, 2, 10, 3)
    @test !span_mayhold(b, [13, 20, 23, 30, 33]) && span_mayhold(b, [13, 31]) && !span_mayhold(b, Int[]) && !span_mayhold(b, [1, 10, 40])
    rg = RegularGrid(collect(0.0:1.0:64.0), collect(0.0:1.0:8.0))
    @test STI.isleaf(subtree(rg, [300]).node) && subtree_indices(subtree(rg, [300])) == [300]
    @test STI.isleaf(subtree(rg, [3, 4]).node) == STI.isleaf(subtree(rg, 3:4).node)
end

@testset "is_strictly_ascending" begin
    asc = GridInterface.is_strictly_ascending
    @test Base.ispublic(GridInterface, :is_strictly_ascending) && !Base.isexported(GridInterface, :is_strictly_ascending)
    @test Docs.hasdoc(GridInterface, :is_strictly_ascending)
    @test asc(3:9) && asc(1:0) && asc(Base.OneTo(4)) && asc(Int[]) && asc([5]) && asc([1, 2, 9])
    @test !asc([1, 1, 2]) && !asc([2, 1]) && !asc([1, 3, 2])
    @test asc(GridInterface.RangeCat([1:3, 5:6])) && !asc(GridInterface.RangeCat([1:3, 3:6])) && !asc(GridInterface.RangeCat([5:6, 1:3]))
    g = RegularGrid(collect(0.0:1.0:16.0), collect(0.0:1.0:16.0))
    tile = parentindices(chunks(g, (8, 8))[3])
    @test tile isa Structured.TileIndices && asc(tile) && asc(collect(tile))
    @test which(asc, Tuple{typeof(tile)}).sig.parameters[2] <: Structured.TileIndices   # its own method, no scan
    # a custom index vector promises the order and skips the scan
    @test asc(Promised(4)) && @allocated(asc(Promised(10^6))) == 0
    @test parentindices(Subset(g, Promised(4))) isa Promised
    @test_throws ArgumentError Subset(g, [2, 1])
end

@testset "intents and wrappers" begin
    maxleaf(t) = STI.isleaf(t) ? length(STI.child_indices_extents(t)) : maximum(maxleaf, STI.getchild(t); init=0)
    g = RegularGrid(collect(0.0:1.0:16.0), collect(0.0:1.0:16.0))   # its own quadtree, intents tuned
    @test leaf_capacity(g, Balanced()) == 4 && leaf_capacity(g, ForSweeps()) == 16 && leaf_capacity(g, ForQueries()) == 4
    # an integer is the leaf size itself, on a grid, a wrapper and a subset alike
    for grid in (g, GridAndTree(g), subset(g, 1:8), PolygonVectorGrid(GOC.Planar(), [cell_geometry(g, k) for k in 1:4]))
        @test leaf_capacity(grid, 7) === 7 && leaf_capacity(grid, Int32(7)) === 7 && leaf_capacity(grid, 0x07) === 7
        @test only(Base.return_types(leaf_capacity, (typeof(grid), Int32))) === Int
    end
    @test hasmethod(leaf_capacity, Tuple{Any,Integer}) && !isdefined(GridInterface.Trees, :_capacity)
    @test subtree(g, 5:40; leaf_capacity=Int32(3)).node isa typeof(treeify(g, 3))
    ts = treeify(g; leaf_capacity=ForSweeps())
    @test ts isa Structured.TopDownQuadtreeCursor && ts isa typeof(treeify(g, 16))
    @test maxleaf(ts) <= leaf_capacity(g, ForSweeps()) && leaves(ts) == 1:ncells(g)
    @test maxleaf(treeify(g; leaf_capacity=ForQueries())) <= 4
    @test maxleaf(treeify(g, 3)) <= 3 && leaves(treeify(g, 3)) == 1:ncells(g)
    @test treeify(g, Balanced()) == treeify(g)
    # subtree takes the same keyword, on every route: the grid's own tree, restricted
    @test subtree(g, 5:40) isa MaskedCursor{<:Structured.TopDownQuadtreeCursor}
    @test subtree(g, 5:40).node isa typeof(treeify(g)) && subtree(g, 5:40; leaf_capacity=ForSweeps()).node isa typeof(ts)
    @test subtree(g, 5:40; leaf_capacity=3).node isa typeof(treeify(g, 3)) && leaves(subtree(g, 5:40; leaf_capacity=3)) == 5:40
    @test subtree(g, subset(g, 17:32); leaf_capacity=ForSweeps()).node isa typeof(ts)
    @test subtree(g, chunks(g, (8, 8))[3]; leaf_capacity=ForSweeps()) isa typeof(ts)
    # the R-tree fallback takes the capacity as its node capacity (floored at 2)
    p = TinyPlanar(6, 5)
    @test maxleaf(treeify(p; leaf_capacity=ForSweeps())) <= 8 && leaves(treeify(p; leaf_capacity=ForSweeps())) == 1:30
    @test maxleaf(treeify(p; leaf_capacity=ForQueries())) <= 2 && leaves(treeify(p, 5)) == 1:30
    @test leaf_capacity(p, Balanced()) == 4 && leaf_capacity(p, ForSweeps()) == 8 && leaf_capacity(p, ForQueries()) == 1
    @test leaf_capacity(subset(p, 1:4), ForSweeps()) == 8
    @test maxleaf(subtree(p, 1:30; leaf_capacity=ForSweeps())) <= 8 && leaves(subtree(p, 1:30; leaf_capacity=3)) == 1:30
    # GridAndTree: the stored tree for every hint and an integer
    t = treeify(g)
    gt = GridAndTree(g, t)
    for h in (Balanced(), ForSweeps(), ForQueries(), 2)
        @test treeify(gt; leaf_capacity=h) === t
        @test treeify(gt, h) === t
    end
    @test treeify(gt) === t && treeify(GridAndTree(g; leaf_capacity=ForSweeps())) isa typeof(ts)
    @test split_weight(gt) == split_weight(t) && subtree_indices(gt) == subtree_indices(t)
    @test gt isa AbstractWrappedGrid && isgrid(gt) && parent(gt) === g
    @test isgrid(g) && !isgrid(1) && !isgrid(TinyPlanar) && iscellid(PlanarCell(1, 0)) && !iscellid(3)
    @test grid_extent(gt) == grid_extent(g) && cellat(gt, (3.3, 7.7)) == cellat(g, (3.3, 7.7))
    # the specific methods win over the forwarding loop
    spec(f, T, args...) = Base.unwrap_unionall(which(f, Tuple{T,args...}).sig).parameters[2]
    @test spec(treeify, typeof(gt), ForQueries) === GridAndTree
    @test spec(treeify, typeof(gt), Int) === GridAndTree
    @test spec(ncells, typeof(gt)) === AbstractWrappedGrid
    # mockchunks: chunks is the mock, chunkat agrees, everything else forwards
    c = mockchunks(g, chunks(g, (4, 4)))
    @test c isa ChunkedGrid && chunks(c) == chunks(g, (4, 4)) && length(chunks(c)) == 16 && length(chunks(g)) == 1
    @test chunkat(c, 100) == chunkat(chunks(g, (4, 4)), 100) == 5 && chunkat(g, 100) == 1
    @test spec(chunks, typeof(c)) === ChunkedGrid
    @test chunks(c, (8, 8)) == chunks(g, (8, 8)) && chunks(gt, (8, 8)) == chunks(g, (8, 8))   # a provider's second chunking forwards
    for (f, args) in ((ncells, ()), (cell_id, (5,)), (cell_centroid, (7,)), (cell_extent, (9,)), (cell_area, (1,)),
                      (cellat, ((3.3, 7.7),)), (cellshape, ()), (best_manifold, ()),
                      (localindex, (7,)), (maxneighbors, (Edge(),)), (grid_extent, ()))
        @test f(c, args...) == f(g, args...)
    end
    @test collect(neighbors(c, 6)) == collect(neighbors(g, 6)) && collect(ring(c, 6, 2)) == collect(ring(g, 6, 2))
    @test collect(cell_boundary(c, 3)) == collect(cell_boundary(g, 3)) && cell_id(c, 2, Int) == cell_id(g, 2)
    @test leaves(treeify(c)) == 1:ncells(g) && leaves(subtree(c, [2, 9])) == [2, 9]
    @test chunks(mockchunks(g, nothing)) === nothing
    # composition: GridAndTree(mockchunks(subset(g, cells), chunks), t)
    s = subset(g, 17:48)
    cs = mockchunks(s, [subset(s, k:k+3) for k in 1:4:29])
    tcs = treeify(cs; leaf_capacity=ForSweeps())     # a tree over the subset's local indices
    gts = GridAndTree(cs, tcs)
    @test treeify(gts) === tcs && leaves(treeify(gts)) == 1:32 && chunks(gts) === chunks(cs) && length(chunks(gts)) == 8
    @test ncells(gts) == 32 && cell_id(gts, 1) == cell_id(s, 1) && parentindices(gts) == 17:48
    @test gridrelation(gts) isa ParentGrid && globalindex(gts, cell_id(gts, 3)) == 19
    @test cell_boundary(gts, 2) == cell_boundary(g, 18) && halo(gts) == halo(s)
    # the point location of a pair descends its stored tree
    pt = GridAndTree(p, treeify(p; leaf_capacity=ForQueries()))
    @test cellat(pt, (2.5, 3.5)) == cellat(p, (2.5, 3.5)) == 21 && cellsat(pt, (2.0, 3.0)) == [14, 15, 20, 21]
    @test query(pt, Extents.Extent(X=(0.5, 1.5), Y=(0.5, 0.6))) == query(p, Extents.Extent(X=(0.5, 1.5), Y=(0.5, 0.6)))
    # GridAndVertices holds the vertex table; the dual holds the same one
    q = TinyPlanar(3, 2)
    gv = GridAndVertices(q)
    @test nvertices(gv) == nvertices(q) == 12 && collect(cell_vertices(gv, 1)) == collect(cell_vertices(q, 1))
    @test_noalloc nvertices(gv)
    @test vertex_cells(gv, 5) == vertex_cells(q, 5) && vertex_key(gv, 5) == vertex_key(q, 5)
    D = dual(gv)
    @test D.table === gv.table && ncells(D) == 12 && cellat(D, vertex_point(q, 3)) == 3
    @test dual(q).table isa GridInterface.Vertices.VertexTable
    # no global state: the greps of the outline, on the sources
    files(d) = [joinpath(r, f) for (r, _, fs) in walkdir(joinpath(@__DIR__, "..", d)) for f in fs if endswith(f, ".jl")]
    srcs = vcat(files("src"), files("ext"), files("lib"))
    @test !any(f -> occursin(r"clear_caches!|IdDict|ReentrantLock", read(f, String)), srcs)
    @test !any(f -> occursin(r"isgrid\(::Type|iscellid\(::Type", read(f, String)), files("src"))
end

@testset "conformance" begin
    for (name, g) in (("TinyPlanar", TinyPlanar(4, 3)), ("TinyCubeSphere", TinyCubeSphere(3)),
                      ("MinLonLat (four methods)", MinLonLat(12, 6)),
                      ("Subset of TinyPlanar", subset(TinyPlanar(4, 3), [1, 2, 5, 6, 7])))
        test_grid(g; name)
    end
    # The polygon bag stores `Vector{Any}`: the conformance suite must catch the
    # type instability (performance family) and nothing else.
    rep = check_grid(PolygonBag(); name="PolygonBag")
    st = family_status(rep)
    @test st[:performance] === :fail
    @test all(f -> st[f] !== :fail, setdiff(keys(st), [:performance]))
    @test st[:dual] === :pass && st[:neighbors] === :pass   # dual: refusal is the law that passes; touching neighbours
    # The dual of the cube builds each ring per call from stack-allocated fans:
    # even the allocation-free extent sweep passes.
    rep = check_grid(dual(TinyCubeSphere(2)); name="dual of TinyCubeSphere")
    fails = [r.law for r in rep.results if r.status === :fail]
    @test isempty(fails)
    rep = check_laziness(RegularGrid(collect(0.0:1.0:8.0), collect(0.0:1.0:8.0)), RegularGrid(collect(0.0:1.0:32.0), collect(0.0:1.0:32.0)))
    @test any(r -> r.family === :performance && occursin("laziness: cellat", r.law) && r.status === :pass, rep.results)
    test_grid(IdPlanar(4, 3); name="IdPlanar (typed ids)")
    rep = check_laziness(TinyPlanar(4, 3), TinyPlanar(16, 12))
    @test !any(r -> r.status === :fail, rep.results)
    any(r -> r.status === :fail, rep.results) && print_report(rep)
    test_grid(GridAndTree(TinyCubeSphere(2)); name="GridAndTree of TinyCubeSphere")
end

include("structured.jl")
include("structured_defaults.jl")
include("structured_foreign.jl")
include("stored_geometry.jl")
include("face_matrices.jl")
include("fallback_rtree.jl")
include("structured_corners.jl")
include("cell_reads.jl")
include("streaming_extents.jl")
include("defaults_and_errors.jl")
include("dimensionaldata.jl")
# An environment resolved without the plotting packages skips their tests.
if all(!isnothing ∘ Base.find_package, ("Makie", "RecipesBase"))
    include("plotting.jl")
else
    @info "Makie or RecipesBase is not installed: skipping the plotting tests"
end
include("show.jl")
include("integer_edges.jl")

end
