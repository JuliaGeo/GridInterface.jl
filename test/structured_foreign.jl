# The structured family has no supertypes. A type owned elsewhere implements the
# face hooks and joins with `@structured_quadrilateral` (or `@lattice`). The macro gives it a
# method for every verb of the family, at the cost a type with no supertype pays.
include("foreign_grids.jl")

# Bytes allocated by one call, behind a function barrier so the grid's type is known.
function call_bytes(f::F, g, args...) where {F}
    f(g, args...)
    return @allocated f(g, args...)
end
# The inferred return type of `f(g, args...)`, with the grid's type name erased so twins compare.
inferred_type(f, g, args...) = replace(string(only(Base.return_types(f, typeof.((g, args...))))),
    r"\b(Plain|Foreign)(Axes|Stored)\b" => s"\2", r"\b(Tiny|Foreign)CubeSphere\b" => "CubeSphere")
points(ring) = collect(ring)
ringpoints(poly) = collect(GI.getpoint(GI.getexterior(poly)))
nbrs_edge(g, k) = neighbors(g, k; connectivity=Edge())
nbrs_vertex(g, k) = neighbors(g, k; connectivity=Vertex())
failed_laws(g) = [r.law for r in check_grid(g).results if r.status === :fail]
tree_leaves(g) = (n = Ref(0); STI.depth_first_search(i -> (n[] += i; nothing), _ -> true, treeify(g)); n[])

@testset "structured grids on foreign types" begin
    twins = (("planar axes", planar_axes(PlainAxes), planar_axes(ForeignAxes)),
             ("lon/lat axes", lonlat_axes(PlainAxes), lonlat_axes(ForeignAxes)),
             ("cube sphere", TinyCubeSphere(4), ForeignCubeSphere(4)))

    @testset "the declaration is the membership" begin
        for (_, plain, foreign) in twins
            @test foreign isa ElsewhereGrid && supertype(typeof(plain)) === Any
            @test Structured.is_structured_quadrilateral_grid(foreign) && Structured.islattice(foreign) && isgrid(foreign)
            @test Structured.is_structured_quadrilateral_grid(plain) && Structured.islattice(plain) && isgrid(plain)
        end
        stored = stored_squares(ForeignStored)
        @test Structured.islattice(stored) && !Structured.is_structured_quadrilateral_grid(stored) && isgrid(stored)
        @test Structured.islattice(stored_squares(PlainStored)) && !Structured.is_structured_quadrilateral_grid(stored_squares(PlainStored))
        @test !Structured.islattice(TinyPlanar(2, 2)) && !Structured.is_structured_quadrilateral_grid(TinyPlanar(2, 2))
        @test !Structured.islattice(1) && !isgrid(1)
        # the declarations are the only membership: there is no grid supertype to subtype
        @test !isdefined(GridInterface, :AbstractGrid) && !isdefined(Structured, :AbstractLatticeGrid) &&
            !isdefined(Structured, :AbstractStructuredGrid)
        @test !isdefined(GridInterface, :derived) && !isdefined(GridInterface, :isderived)
        for own in (RegularGrid(collect(0.0:2.0), collect(0.0:2.0)), CellBasedGrid([(Float64(i), Float64(j)) for i in 0:2, j in 0:2]),
                    subset(TinyPlanar(2, 2), 1:2), dual(TinyPlanar(2, 2)))
            @test supertype(typeof(own)) === Any && isgrid(own)
            @test cell_area.(own, 1:2) == [cell_area(own, 1), cell_area(own, 2)]      # each broadcasts as a scalar
        end
        @test Structured.is_structured_quadrilateral_grid(RegularGrid(collect(0.0:2.0), collect(0.0:2.0))) && Structured.islattice(stored_squares(PlainStored))
    end

    @testset "$name: every derived verb agrees with the twin" for (name, plain, foreign) in twins
        n = ncells(plain)
        @test ncells(foreign) == n
        @test cellshape(foreign) === cellshape(plain) === ConvexCells()
        @test winding(foreign) === winding(plain) && has_analytic_neighbors(foreign) && has_analytic_vertices(foreign)
        @test has_analytic_location(foreign) == has_analytic_location(plain)
        @test maxneighbors(foreign, Edge()) == 4 && maxneighbors(foreign, Vertex()) == maxneighbors(plain, Vertex())
        @test leaf_capacity(foreign, ForSweeps()) == 16 && leaf_capacity(foreign, ForQueries()) == 4 &&
            leaf_capacity(foreign, Balanced()) == 4
        @test all(k -> points(cell_boundary(foreign, k)) == points(cell_boundary(plain, k)), 1:n)
        @test all(k -> points(cell_corners(foreign, k)) == points(cell_corners(plain, k)), 1:n)
        @test all(k -> ringpoints(cell_geometry(foreign, k)) == ringpoints(cell_geometry(plain, k)), 1:n)
        @test all(k -> cell_extent(foreign, k) == cell_extent(plain, k), 1:n)
        @test all(k -> cell_area(foreign, k) == cell_area(plain, k), 1:n)
        @test all(k -> nbrs_edge(foreign, k) == nbrs_edge(plain, k), 1:n)
        @test all(k -> nbrs_vertex(foreign, k) == nbrs_vertex(plain, k), 1:n)
        @test all(k -> collect(neighbors(foreign, k, 2)) == collect(neighbors(plain, k, 2)), 1:n)
        @test all(k -> all(c -> vertex_key(foreign, k, c) == vertex_key(plain, k, c), 1:length(cell_corners(plain, k))), 1:n)
        @test all(k -> vertex_cells(foreign, vertex_key(foreign, k, 1)) == vertex_cells(plain, vertex_key(plain, k, 1)), 1:n)
        @test nvertices(foreign) == nvertices(plain)
        @test all(k -> cellat(foreign, cell_centroid(plain, k)) == cellat(plain, cell_centroid(plain, k)) == k, 1:n)
        @test leaves(treeify(foreign)) == leaves(treeify(plain)) == 1:n
        @test STI.node_extent(treeify(foreign)) == STI.node_extent(treeify(plain))
        @test grid_extent(foreign) == grid_extent(plain)
        tiles = chunks(foreign, (3, 2))
        @test [collect(parentindices(c)) for c in tiles] == [collect(parentindices(c)) for c in chunks(plain, (3, 2))]
        @test length(chunks(foreign)) == length(chunks(plain))
        @test all(k -> chunkat(foreign, k) == chunkat(plain, k), 1:n)
        @test all(c -> grid_extent(c) == Structured.blockextent(foreign, c.cells.face, c.cells.ir, c.cells.jr), tiles)
        @test all(c -> leaves(subtree(foreign, c)) == collect(parentindices(c)), tiles)
        @test all(c -> subtree(foreign, c) isa Structured.TopDownQuadtreeCursor, tiles)
        @test leaves(subtree(foreign, 2:5)) == 2:5
        @test sprint(show, FaceSeams(foreign)) == sprint(show, FaceSeams(plain))
        @test FaceSeams(foreign).across == FaceSeams(plain).across
        @test collect(query(foreign, Intersects(cell_geometry(plain, 1)))) == collect(query(plain, Intersects(cell_geometry(plain, 1))))
        @test_throws BoundsError cell_boundary(foreign, 0)
        @test_throws BoundsError cell_extent(foreign, n + 1)
    end

    @testset "$name: the same inferred types and the same bytes" for (name, plain, foreign) in twins
        k = ncells(plain) ÷ 2
        p = cell_centroid(plain, k)
        key = vertex_key(plain, k, 1)
        calls = ((ncells, ()), (cellshape, ()), (cell_boundary, (k,)), (cell_corners, (k,)), (cell_geometry, (k,)),
            (cell_extent, (k,)), (nbrs_edge, (k,)), (nbrs_vertex, (k,)), (maxneighbors, (Vertex(),)),
            (winding, (Vertex(),)), (has_analytic_neighbors, ()), (has_analytic_vertices, ()),
            (has_analytic_location, ()), (vertex_key, (k, 1)), (vertex_cells, (key,)), (cellat, (p,)),
            (treeify, ()), (treeify, (ForSweeps(),)), (treeify, (4,)), (leaf_capacity, (ForQueries(),)),
            (chunks, ()), (chunks, ((3, 2),)), (tree_leaves, ()),
            (Structured.blockextent, (1, 1:2, 1:2)), (Structured.faceindex, (1, 1, 1)), (Structured.facecell, (k,)))
        for (f, args) in calls
            @test inferred_type(f, foreign, args...) == inferred_type(f, plain, args...)
            @test call_bytes(f, foreign, args...) == call_bytes(f, plain, args...)
        end
        @test @inferred(cell_boundary(foreign, k)) isa Structured.Corners
        @test @inferred(cellshape(foreign)) === ConvexCells()
        @test @inferred(cell_extent(foreign, k)) == cell_extent(plain, k)
        @test @inferred(nbrs_edge(foreign, k)) == nbrs_edge(plain, k)
        @test @inferred(Union{Int,Nothing}, cellat(foreign, p)) == k
        @test @inferred(vertex_key(foreign, k, 1)) == key
        @test @inferred(ncells(foreign)) == ncells(plain)
        @test_noalloc cell_boundary(foreign, k)
        @test_noalloc cell_geometry(foreign, k)
        @test_noalloc cell_extent(foreign, k)
        @test_noalloc nbrs_edge(foreign, k)
        @test_noalloc nbrs_vertex(foreign, k)
        @test_noalloc cellat(foreign, p)
        @test_noalloc treeify(foreign)
    end

    @testset "$name passes the conformance suite" for (name, plain, foreign) in twins
        rep = test_grid(foreign; name="foreign $name")
        @test fallback_verbs(foreign) == fallback_verbs(plain)
        @test has_nonfallback_method(neighbors, foreign, 1) && has_nonfallback_method(treeify, foreign, 4)
        @test has_nonfallback_method(cellat, foreign, cell_centroid(foreign, 1)) == has_nonfallback_method(cellat, plain, cell_centroid(plain, 1))
        @test !has_nonfallback_method(cell_area, foreign, 1)
        @test any(r -> r.family === :neighbors && occursin("structured seams", r.law) && r.status === :pass, rep.results)
    end

    @testset "wrappers forward the declaration and the hooks" begin
        for (name, plain, foreign) in twins
            n = ncells(foreign)
            k = n ÷ 2
            for w in (GridAndTree(foreign), GridAndVertices(foreign), mockchunks(foreign, [subset(foreign, 1:k), subset(foreign, k+1:n)]),
                      GridAndTree(GridAndVertices(foreign)))
                @test Structured.is_structured_quadrilateral_grid(w) && Structured.islattice(w) && isgrid(w)
                @test Structured.nfaces(w) == Structured.nfaces(foreign) && Structured.facesize(w, 1) == Structured.facesize(foreign, 1)
                @test Structured.facevertex(w, 1, 2, 2) == Structured.facevertex(foreign, 1, 2, 2)
                @test Structured.faceindex(w, 1, 2, 1) == Structured.faceindex(foreign, 1, 2, 1)
                @test Structured.facecell(w, k) == Structured.facecell(foreign, k)
                @test Structured.facecross(w, 1, 1, 1, 4) == Structured.facecross(foreign, 1, 1, 1, 4)
                @test collect(Structured.facefan(w, 1, 2, 2)) == collect(Structured.facefan(foreign, 1, 2, 2))
                @test Structured.has_faceaxes(w, 1) == Structured.has_faceaxes(foreign, 1)
                @test Structured.facecolumnmajor(w, 1) == Structured.facecolumnmajor(foreign, 1)
                @test Structured.blockextent(w, 1, 1:2, 1:2) == Structured.blockextent(foreign, 1, 1:2, 1:2)
                @test ncells(w) == n && cellshape(w) === ConvexCells()
                @test points(cell_boundary(w, k)) == points(cell_boundary(foreign, k)) && cell_extent(w, k) == cell_extent(foreign, k)
                @test nbrs_vertex(w, k) == nbrs_vertex(foreign, k) && vertex_key(w, k, 1) == vertex_key(foreign, k, 1)
                @test cellat(w, cell_centroid(foreign, k)) == k
                @test leaf_capacity(w, ForSweeps()) == 16 && maxneighbors(w, Edge()) == 4
                @test @inferred(cell_extent(w, k)) == cell_extent(foreign, k)
                @test_noalloc cell_boundary(w, k)
            end
            @test chunks(GridAndTree(foreign)) isa Structured.TileChunks
            @test chunks(mockchunks(foreign, nothing)) === nothing
            test_grid(GridAndTree(foreign); name="GridAndTree of foreign $name")
            # a subset renumbers the cells, so it is not a lattice; it answers through its parent
            s = subset(foreign, 2:2:n)
            @test !Structured.islattice(s) && !Structured.is_structured_quadrilateral_grid(s) && cellshape(s) === ConvexCells()
            @test points(cell_boundary(s, 3)) == points(cell_boundary(foreign, 6))
            @test_throws MethodError Structured.facesize(s, 1)
            @test failed_laws(s) == failed_laws(subset(plain, 2:2:n))
        end
    end

    # the type a method takes in the grid's place, and whether the method is one a macro wrote here
    slot(f, g, args...) = Structured._gridslot(which(f, typeof.((g, args...))))
    macro_method(f, g, args...) = (m = which(f, typeof.((g, args...))); m.module === @__MODULE__)

    @testset "the macro defines real methods on the type" begin
        g = planar_axes(ForeignAxes, 6, 4)
        for (f, args) in ((ncells, ()), (cellshape, ()), (cell_boundary, (1,)), (cell_corners, (1,)), (cell_extent, (1,)),
                (neighbors, (1,)), (winding, (Edge(),)), (has_analytic_neighbors, ()), (has_analytic_vertices, ()),
                (vertex_key, (1, 1)), (vertex_cells, (VertexKey(1, 1),)), (has_analytic_location, ()),
                (cellat, ((0.5, 0.5),)), (treeify, (4,)), (leaf_capacity, (ForSweeps(),)), (leaf_capacity, (ForQueries(),)),
                (chunks, ()), (chunks, ((2, 2),)), (subtree, (chunks(g, (2, 2))[1],)), (subtree, (parentindices(chunks(g, (2, 2))[1]),)))
            @test slot(f, g, args...) === ForeignAxes && macro_method(f, g, args...)
        end
        @test leaf_capacity(g, Balanced()) == 4 && slot(leaf_capacity, g, Balanced()) === Any     # not one of the macro's
        # the lattice level defines the lattice verbs only
        st = stored_squares(ForeignStored)
        @test slot(ncells, st) === ForeignStored && slot(treeify, st, 4) === ForeignStored && slot(chunks, st) === ForeignStored
        @test slot(cellshape, st) === Any && slot(neighbors, st, 1) === Any && slot(cellat, st, (0.5, 0.5)) === Any
        # the names `except` takes, and the docstrings that list them
        @test Structured.LATTICE_VERBS == (:ncells, :leaf_capacity, :treeify, :chunks, :subtree)
        @test Structured.STRUCTURED_VERBS[1:5] == Structured.LATTICE_VERBS && length(Structured.STRUCTURED_VERBS) == 18
        @test allunique(Structured.STRUCTURED_VERBS)
        @test all(v -> occursin("| `$v` |", string(@doc Structured.@lattice)), Structured.LATTICE_VERBS)
        @test all(v -> occursin("| `$v` |", string(@doc Structured.@structured_quadrilateral)), setdiff(Structured.STRUCTURED_VERBS, Structured.LATTICE_VERBS))
        @test all(v -> isdefined(GridInterface, v), Structured.STRUCTURED_VERBS)
    end

    @testset "except: the type's own methods" begin
        base = planar_axes(PlainAxes, 6, 4)
        g = ForeignOverrides(base)
        @test Structured.is_structured_quadrilateral_grid(g) && ncells(g) == 24
        @test cellshape(g) === SimpleCells()                                   # its own
        @test winding(g) === Clockwise()
        @test nbrs_vertex(g, 9) == reverse(nbrs_vertex(base, 9))               # its own, built on the family's
        @test Structured.structured_neighbors(g, 9, Edge()) == nbrs_edge(base, 9)
        @test points(cell_boundary(g, 9)) == points(cell_boundary(base, 9))    # the macro's
        @test Structured.structured_cellat(g, (2.5, 1.5)) == cellat(g, (2.5, 1.5)) == cellat(base, (2.5, 1.5))
        @test has_nonfallback_method(neighbors, g, 1) && has_nonfallback_method(cell_extent, g, 1)
        # a listed verb gets no method: the generic one answers until the type writes its own
        l = Listed()
        @test isgrid(l) && Structured.is_structured_quadrilateral_grid(l) && ncells(l) == 6
        @test cellshape(l) isa GeneralCells && slot(cellshape, l) === Any && slot(neighbors, l, 1) === Any
        @test slot(cell_boundary, l, 1) === Listed && slot(cellat, l, (1.5, 1.5)) === Listed
        # one name covers every method under it
        ax = lonlat_axes(ForeignAxes)
        @test maxneighbors(ax, Edge()) == 4 && maxneighbors(ax, Vertex()) === nothing
        @test maxneighbors(planar_axes(ForeignAxes), Vertex()) == 8
        @test !macro_method(maxneighbors, ax, Edge()) || slot(maxneighbors, ax, Edge()) === ForeignAxes
    end

    @testset "except: a name the macro does not define is refused" begin
        @test ERR_NAME isa ArgumentError && occursin("`bogus` in `except` is not a verb the macro defines", ERR_NAME.msg)
        @test all(v -> occursin(string(v), ERR_NAME.msg), Structured.STRUCTURED_VERBS)
        # `neighbors` is a verb of the structured level only
        @test ERR_LEVEL isa ArgumentError && occursin("`neighbors` in `except`", ERR_LEVEL.msg)
        @test occursin("ncells, leaf_capacity, treeify, chunks, subtree.", ERR_LEVEL.msg) && !occursin("cellat", ERR_LEVEL.msg)
        @test ERR_OPTION isa ArgumentError && occursin("is the only option", ERR_OPTION.msg)
    end

    @testset "except: one method of a verb" begin
        o = OneMethod()
        # the method named is left to the type, and the verb's other methods are the macro's
        @test maxneighbors(o, Vertex()) === nothing && maxneighbors(o, Edge()) == 4
        @test slot(maxneighbors, o, Edge()) === OneMethod && macro_method(maxneighbors, o, Edge())
        @test slot(chunks, o) === Any && slot(chunks, o, (2, 2)) === OneMethod              # `chunks(g)` only
        @test leaf_capacity(o, ForSweeps()) == 8 && leaf_capacity(o, ForQueries()) == 4     # the generic 8, the macro's 4
        @test slot(cellat, o, (1.5, 1.5)) === Any && slot(cell_boundary, o, 1) === OneMethod
        tile = parentindices(chunks(o, (2, 2))[1])
        @test tile isa Structured.TileIndices && slot(subtree, o, tile) === Any
        @test slot(subtree, o, chunks(o, (2, 2))[1]) === OneMethod                          # the `Subset` method stays
        # a verb with a method named is the type's own in the macro's record
        @test Structured._family_verbs(o) ==
            Tuple(setdiff(Structured.STRUCTURED_VERBS, (:maxneighbors, :chunks, :subtree, :leaf_capacity, :cellat)))
        # a name and a call for one verb: the name covers the call
        t = OneOfTwo()
        @test maxneighbors(t, Edge()) == 3 && slot(maxneighbors, t, Vertex()) === Any
        # a method the type has and did not list: the error names that one method
        @test ERR_OWN_ONE isa ArgumentError && occursin("already has its own method for `maxneighbors`", ERR_OWN_ONE.msg)
        @test occursin("@structured_quadrilateral OneOfTwo except = (maxneighbors(g, ::Edge),)", ERR_OWN_ONE.msg)
        # an entry that matches no one method lists what the verb takes
        spellings = "Write `maxneighbors` for every method of the verb, or one of: `maxneighbors(g, ::Edge)`, `maxneighbors(g, ::Vertex)`."
        @test ERR_ENTRY_TYPE isa ArgumentError && endswith(ERR_ENTRY_TYPE.msg, spellings)
        @test occursin("`maxneighbors(g, ::Face)` in `except` matches no one method the macro defines", ERR_ENTRY_TYPE.msg)
        @test ERR_ENTRY_SEVERAL isa ArgumentError && occursin("`subtree(g, ::TileIndices)`, `subtree(g, ::TileSubset)`", ERR_ENTRY_SEVERAL.msg)
        @test ERR_ENTRY_COUNT isa ArgumentError && occursin("`chunks(g)`, `chunks(g, ::NTuple{2, Int})`", ERR_ENTRY_COUNT.msg)
        @test ERR_ENTRY_NOGRID isa ArgumentError && occursin("`chunks()` in `except` matches no one method", ERR_ENTRY_NOGRID.msg)
        @test ERR_ENTRY_NAME isa ArgumentError && occursin("`bogus(g)` in `except` is not a verb the macro defines", ERR_ENTRY_NAME.msg)
        @test ERR_ENTRY_LEVEL isa ArgumentError && occursin("is not a verb the macro defines", ERR_ENTRY_LEVEL.msg)
    end

    @testset "a forgotten except" begin
        # the type already has a method: the macro refuses, names the verb, and defines nothing
        @test ERR_OWN isa ArgumentError && occursin("already has its own method for `cellshape`", ERR_OWN.msg)
        @test occursin("@structured_quadrilateral OwnMethods except = (cellshape,)", ERR_OWN.msg) && !OWN_JOINED_AFTER_ERROR
        # a method with a narrower argument (`k::Int`) counts
        @test ERR_OWN_NARROW isa ArgumentError && occursin("except = (neighbors,)", ERR_OWN_NARROW.msg)
        o = OwnMethods()
        @test isgrid(o) && cellshape(o) === SimpleCells() && slot(neighbors, o, 1) === OwnMethods
        @test nbrs_vertex(o, 2) == reverse(collect(Structured.structured_neighbors(o, 2)))
        # a method on a supertype is not the type's own: the macro's method is more specific, and `except` keeps the supertype's
        @test winding(UnderSupertype()) === CounterClockwise() && slot(winding, UnderSupertype(), Edge()) === UnderSupertype
        @test winding(OwnOnSupertype()) === Clockwise() && slot(winding, OwnOnSupertype(), Edge()) === ElsewhereWound
        # a method on a union that names the type counts as the type's own
        @test ERR_OWN_UNION isa ArgumentError && occursin("@structured_quadrilateral SharedA except = (cellshape,)", ERR_OWN_UNION.msg)
        @test cellshape(SharedA()) === SimpleCells() && Structured.is_structured_quadrilateral_grid(SharedA()) && !isgrid(SharedB())
        # a trait the type already declares: the macro declares it, so the line goes
        @test ERR_TRAIT isa ArgumentError && occursin("already declares `isgrid`", ERR_TRAIT.msg)
        @test isgrid(DeclaredTwice()) && !Structured.islattice(DeclaredTwice())
        @test_throws MethodError ncells(DeclaredTwice())
        # the macro twice on one type
        @test ERR_TWICE isa ArgumentError && occursin("already declares `isgrid`", ERR_TWICE.msg)
        # A method written after the macro replaces the macro's. Here nothing is
        # precompiled, so Julia says nothing; in a package it reports the overwrite.
        @test cellshape(LateMethod()) === SimpleCells() && length(methods(cellshape, Tuple{LateMethod})) == 1
    end

    @testset "a type expression" begin
        p = SplitAxes(GOC.Planar(), 3); s = SplitAxes(GOC.Spherical(; radius=1.0), 3)
        @test isgrid(p) && Structured.is_structured_quadrilateral_grid(p) && ncells(p) == 9 && cellshape(p) === ConvexCells()
        @test nbrs_edge(p, 5) == [2, 6, 8, 4] && cellat(p, (2.5, 2.5)) == 5
        @test slot(ncells, p) == SplitAxes{<:GOC.Planar}
        @test !isgrid(s) && !Structured.islattice(s) && cellshape(s) isa GeneralCells
        @test_throws MethodError ncells(s)
        test_grid(p; name="SplitAxes{<:Planar}")
    end

    @testset "the lattice level alone" begin
        plain = stored_squares(PlainStored); foreign = stored_squares(ForeignStored)
        @test ncells(foreign) == ncells(plain) == 12
        @test cellshape(foreign) isa GeneralCells
        @test !has_analytic_neighbors(foreign) && !has_analytic_vertices(foreign) && !has_analytic_location(foreign)
        @test maxneighbors(foreign, Edge()) === nothing
        @test_throws ArgumentError cell_boundary(foreign, 1)
        @test_throws ArgumentError Structured.facevertex(foreign, 1, 1, 1)     # a lattice with no shared vertices
        @test_throws ArgumentError FaceSeams(foreign)                          # reads `facevertex`
        @test leaf_capacity(foreign, ForSweeps()) == 16
        @test treeify(foreign) isa Structured.TopDownQuadtreeCursor && leaves(treeify(foreign)) == 1:12
        @test [collect(parentindices(c)) for c in chunks(foreign, (2, 2))] == [collect(parentindices(c)) for c in chunks(plain, (2, 2))]
        @test Structured.blockextent(foreign, 1, 1:4, 1:3) == Structured.blockextent(plain, 1, 1:4, 1:3) ==
            Extents.Extent(X=(0.0, 4.0), Y=(0.0, 3.0))
        @test Structured.facecell(foreign, 6) == (1, 2, 2) && Structured.faceindex(foreign, 1, 2, 2) == 6
        @test cellat(foreign, (1.5, 1.5)) == cellat(plain, (1.5, 1.5)) == 6
        @test fallback_verbs(foreign) == fallback_verbs(plain)
        @test failed_laws(foreign) == failed_laws(plain)
    end

    @testset "without the macro no verb has a method" begin
        u = Undeclared()
        @test !Structured.islattice(u) && !Structured.is_structured_quadrilateral_grid(u) && !isgrid(u)
        for f in (() -> ncells(u), () -> chunks(u, (2, 2)), () -> ncells(1), () -> Structured.facesize(1, 1))
            @test_throws MethodError f()
        end
        @test_throws "no method matching ncells(::Int" ncells(1)
        @test chunks(u) === nothing && !has_analytic_neighbors(u) && cellshape(u) isa GeneralCells
        @test_throws ArgumentError gridify(u)
        # the family's functions are ordinary functions of the hooks
        @test Structured.lattice_ncells(u) == 4 && Structured.nfaces(u) == 1 && Structured.faceindex(u, 1, 2, 2) == 4
    end

    @testset "no method ambiguities" begin
        # the conversions of `SubtreeCapacity <: Integer` against Base's are the only ones, and predate this
        ours(m) = Base.moduleroot(m.module) === GridInterface || m.module === @__MODULE__
        amb = filter(((a, b),) -> ours(a) || ours(b), Test.detect_ambiguities(GridInterface, @__MODULE__; recursive=true))
        @test isempty(filter(((a, b),) -> !occursin("SubtreeCapacity", string(a) * string(b)), amb))
    end
end
