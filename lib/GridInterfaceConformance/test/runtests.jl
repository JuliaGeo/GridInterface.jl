# The suite proves itself: every mock fails exactly its family and nothing
# else, every GridInterface test grid passes, unclaimed suites are recorded as
# skipped, and the test_* forms emit one @test per law.
using Test
using GridInterface
using GridInterface.Indices, GridInterface.Geometry, GridInterface.Trees, GridInterface.Location,
    GridInterface.Neighbors, GridInterface.Vertices, GridInterface.Subsets
using GridInterfaceConformance
using GridInterfaceConformance.Mocks
import GridInterfaceConformance
using GridInterface.Structured
include(joinpath(@__DIR__, "..", "..", "..", "test", "grids.jl"))

failed_families(rep) = sort!(unique!([r.family for r in rep.results if r.status === :fail]); by=string)
failed_laws(rep) = [r.law for r in rep.results if r.status === :fail]
skipped_families(rep) = unique!([r.family for r in rep.results if r.status === :skip])
function expect_clean(rep)
    @test isempty(failed_families(rep))
    isempty(failed_families(rep)) || print_report(rep)
end

# A captured, silenced test set: (passes, failures, skips). A known-broken law
# (a zero-allocation law on Julia < 1.12) is a `Test.Broken` too, but not a skip.
function count_results(ts)
    passes = hasproperty(ts, :n_passed) ? ts.n_passed : 0
    fails = 0; skips = 0
    for r in ts.results
        if r isa Test.Pass
            passes += 1
        elseif r isa Test.Fail || r isa Test.Error
            fails += 1
        elseif r isa Test.Broken
            r.test_type === :skipped && (skips += 1)
        elseif r isa Test.AbstractTestSet
            p, f, k = count_results(r)
            passes += p; fails += f; skips += k
        end
    end
    return passes, fails, skips
end
# Julia 1.13 replaced the mutable testset stack with a scoped value entered
# through `Test.@with_testset`; a macro only reachable on one version has to be
# branched on at parse time.
@static if isdefined(Test, :push_testset)
    function with_testset(f, ts)
        Test.push_testset(ts)
        try
            f()
        finally
            Test.pop_testset()
        end
    end
else
    with_testset(f, ts) = Test.@with_testset ts f()
end
function capture(f)
    ts = Test.DefaultTestSet("capture")
    logger = Test.TestLogger()
    try
        Base.CoreLogging.with_logger(logger) do
            with_testset(ts) do
                redirect_stdout(devnull) do
                    f()
                end
            end
        end
    catch err
        err isa Test.TestSetException || rethrow()
    end
    return count_results(ts)..., [string(r.message) for r in logger.logs]
end

rg = RegularGrid(collect(0.0:1.0:5.0), collect(0.0:1.0:4.0))
# a regional lon/lat grid reaching the north pole: the pole is an open fan of
# the eight polar-row cells, the only open fan with three or more cells
polar = RegularGrid(GOC.Spherical(), collect(-40.0:10.0:40.0), collect(50.0:10.0:90.0))
lonlat = CellBasedGrid([GO.UnitSphereFromGeographic()((lo, la)) for lo in range(-180, 180; length=37), la in range(-90, 90; length=19)])
ids = IdPlanar(6, 5)      # typed ids and a provider's own cell_area

# Keep the disc and rings internally consistent so only the independent
# adjacency-distance law can expose a missing or misplaced second ring.
struct WrongSecondRing{G} <: GridInterface.AbstractWrappedGrid
    grid::G
    fault::Symbol
end
Base.parent(g::WrongSecondRing) = g.grid
function GridInterface.ring(g::WrongSecondRing, i::Integer, k::Integer;
    connectivity::GridInterface.Connectivity=Vertex())
    k == 2 || return ring(parent(g), i, k; connectivity)
    return g.fault === :missing ? Int[] : ring(parent(g), i, 3; connectivity)
end
function GridInterface.neighbors(g::WrongSecondRing, i::Integer, k::Integer;
    connectivity::GridInterface.Connectivity=Vertex())
    k == 2 || return neighbors(parent(g), i, k; connectivity)
    return vcat(ring(g, i, 1; connectivity), ring(g, i, 2; connectivity))
end

function neighbor_report(g)
    rep = ConformanceReport(string(typeof(g)))
    GridInterfaceConformance.check_neighbors!(rep, g, best_manifold(g), collect(1:ncells(g)))
    return rep
end

@testset "GridInterfaceConformance" begin

@testset "parent-distance rings and compact Edge order" begin
    path = TinyPlanar(5, 1)
    s = subset(path, [1, 3, 5])
    nested = subset(subset(path, [1, 3, 4, 5]), [1, 2, 4])
    for g in (s, nested, GridAndTree(s), GridAndVertices(s), GridAndTree(GridAndVertices(nested)),
              subset(GridAndTree(s), [1, 2, 3]))
        @test isempty(neighbors(g, 1))
        @test ring(g, 1, 2) == [2]
        @test collect(neighbors(g, 1, 2)) == [2]
        expect_clean(neighbor_report(g))
    end
    # At the left boundary the only Edge neighbour is across edge 2, although
    # it occupies slot 1 in the compact vector.
    @test collect(neighbors(path, 1; connectivity=Edge())) == [2]
    expect_clean(neighbor_report(path))
    for g in (WrongSecondRing(path, :missing), WrongSecondRing(path, :distant),
              WrongSecondRing(s, :missing), WrongSecondRing(nested, :missing),
              subset(WrongSecondRing(path, :missing), [1, 3, 5]))
        rep = neighbor_report(g)
        @test failed_laws(rep) == ["rings partition the disc (k ≤ 2)"]
        @test any(r -> startswith(r.law, "rings 0:k concatenate") && r.status === :pass, rep.results)
    end
end

@testset "every test grid passes the families it claims" begin
    for (name, g) in (("TinyPlanar", TinyPlanar(4, 3)), ("MinLonLat", MinLonLat(12, 6)), ("TinyCubeSphere", TinyCubeSphere(3)),
                      ("RegularGrid (Planar)", rg), ("RegularGrid regional to the pole (Spherical)", polar),
                      ("CellBasedGrid lon/lat (Spherical)", lonlat),
                      ("IdPlanar (typed ids)", ids),
                      ("GridAndTree of TinyCubeSphere", GridAndTree(TinyCubeSphere(2))),
                      ("Subset of TinyPlanar", subset(TinyPlanar(4, 3), [1, 2, 5, 6, 7])),
                      ("mockchunks of RegularGrid", mockchunks(rg, chunks(rg, (2, 2)))))
        expect_clean(check_grid(g; name))
    end
    # the polygon bag stores Vector{Any}: only the performance family may fail
    @test failed_families(check_grid(PolygonBag(); name="PolygonBag")) == [:performance]
    polys = [GI.Polygon([[(i + 0.2j, j), (i + 1 + 0.2j, j), (i + 1.2 + 0.2j, j + 1), (i + 0.2 + 0.2j, j + 1), (i + 0.2j, j)]]) for i in 0:7, j in 0:5]
    expect_clean(check_grid(ExplicitPolygonGrid(GOC.Planar(), polys); name="ExplicitPolygonGrid"))
    expect_clean(check_laziness(TinyPlanar(4, 3), TinyPlanar(16, 12)))
    expect_clean(check_laziness(TinyCubeSphere(2), TinyCubeSphere(8)))
end

@testset "unclaimed suites are recorded as skipped" begin
    rep = check_grid(PolygonBag(); name="PolygonBag")
    @test :dual in skipped_families(rep) && :geometry in skipped_families(rep)      # no rings, no dual
    @test any(r -> r.family === :dual && r.status === :skip && occursin("NonConforming", r.detail), rep.results)
    rep = check_grid(TupleLonLat(); name="TupleLonLat")
    @test :tree in skipped_families(rep)                                            # the spherical type contract failed first
    # test_grid turns every skip into a @test_skip and names it in one @info
    passes, fails, skips, msgs = capture(() -> test_grid(PolygonBag(); name="PolygonBag"))
    @test skips >= 2 && passes > 0
    @test any(m -> occursin("suite(s) skipped for PolygonBag", m) && occursin("dual:", m), msgs)
    # a grid that claims everything is told nothing
    _, _, skips, msgs = capture(() -> test_grid(TinyCubeSphere(2); name="TinyCubeSphere"))
    @test skips == 0 && !any(m -> occursin("skipped", m), msgs)
end

# A grid with extents and no polygons, and one whose point location throws.
struct ExtentOnly{M}
    manifold::M
end
GridInterface.isgrid(::ExtentOnly) = true
GridInterface.ncells(::ExtentOnly) = 4
GridInterface.best_manifold(g::ExtentOnly) = g.manifold
GridInterface.cell_extent(::ExtentOnly{<:GOC.Planar}, i::Integer) = GridInterface.Extents.Extent(X=(i - 1.0, i + 0.0), Y=(0.0, 1.0))
struct ThrowingLocation{G}
    grid::G
end
GridInterface.isgrid(::ThrowingLocation) = true
GridInterface.ncells(g::ThrowingLocation) = ncells(g.grid)
GridInterface.best_manifold(g::ThrowingLocation) = GridInterface.best_manifold(g.grid)
GridInterface.cellshape(g::ThrowingLocation) = GridInterface.cellshape(g.grid)
GridInterface.cell_boundary(g::ThrowingLocation, i::Integer) = GridInterface.cell_boundary(g.grid, i)
GridInterface.cellat(::ThrowingLocation, p) = error("no location here")

@testset "check_grid reports an error instead of throwing" begin
    rep = check_grid(ExtentOnly(GOC.Planar()))
    @test failed_laws(rep) == ["the cell geometry can be read"]
    @test any(r -> r.status === :fail && occursin("defines no `cell_geometry`", r.detail), rep.results)
    @test family_status(rep)[:identity] === :pass && :tree in skipped_families(rep) && :location in skipped_families(rep)
    @test failed_laws(check_grid(ExtentOnly(GOC.Spherical(; radius=1.0)))) == ["the cell geometry can be read"]
    rep = check_grid(ThrowingLocation(TinyPlanar(4, 3)))
    @test any(r -> r.family === :location && r.status === :fail && occursin("no location here", r.detail), rep.results)
    @test family_status(rep)[:neighbors] === :pass
    @test failed_families(check_grid(1)) == [:identity]
end

@testset "each mock fails exactly its family" begin
    for (mock, fam) in ((BrokenNeighbors(TinyPlanar(4, 3)), :neighbors),
                        (BrokenTree(TinyPlanar(4, 3)), :tree),
                        (BrokenIntent(rg), :tree),
                        (LeakyWrapper(rg), :tree),
                        (NarrowCapacity(rg), :tree),
                        (BrokenAreas(TinyPlanar(4, 3)), :geometry),
                        (BrokenExtent(TinyPlanar(4, 3)), :geometry),
                        (BrokenLocation(rg), :location),
                        (FalseAnalytic(TinyPlanar(4, 3)), :location),
                        (BrokenDual(rg), :dual),
                        (BrokenDual(polar), :dual))
        name = string(nameof(typeof(mock)))
        rep = check_grid(mock; name)
        @test failed_families(rep) == [fam]
        failed_families(rep) == [fam] || print_report(rep)
    end
    small, large = stateful_pair(TinyPlanar(4, 3), TinyPlanar(16, 12))
    rep = check_laziness(small, large)
    @test failed_families(rep) == [:performance]
    @test "laziness: cell_extent" in failed_laws(rep) && length(failed_laws(rep)) == 1
    # the stateful extent sweep allocates by design: a failure where the
    # zero-allocation laws hold, a known-broken law where they do not
    rep = check_grid(small; name="Stateful")
    @test failed_families(rep) == (GridInterfaceConformance.ZERO_ALLOC ? [:performance] : Symbol[])
    alloc_status = GridInterfaceConformance.ZERO_ALLOC ? :fail : :broken
    @test any(r -> occursin("sweep over extent allocates nothing", r.law) && r.status === alloc_status, rep.results)
    # the law each one trips, by name
    @test any(l -> occursin("symmetry", l), failed_laws(check_grid(BrokenNeighbors(TinyPlanar(4, 3)))))
    @test any(l -> occursin("leaves emit exactly 1:ncells once", l), failed_laws(check_grid(BrokenTree(TinyPlanar(4, 3)))))
    @test any(l -> occursin("ForSweeps", l), failed_laws(check_grid(BrokenIntent(rg))))
    @test failed_laws(check_grid(LeakyWrapper(rg))) == ["a wrapper does not demote a verb its parent provides to a fallback"]
    # a builder typed `n::Int` makes every law that takes a subtree throw, with the fix in the detail
    rep = check_grid(NarrowCapacity(rg))
    @test "subtree restricts treeify(grid, n)'s own tree (its integer method takes any Integer)" in failed_laws(rep)
    @test all(r -> occursin("n::Integer", r.detail), filter(r -> r.status === :fail, rep.results))
    @test failed_laws(check_grid(BrokenAreas(TinyPlanar(4, 3)))) == ["overridden area equals the geometric answer (rtol 0.001)"]
    @test failed_laws(check_grid(BrokenExtent(TinyPlanar(4, 3)))) == ["cell_extent contains the cell"]
    @test failed_laws(check_grid(FalseAnalytic(TinyPlanar(4, 3)))) == ["declared analytic location is provided (not the fallback)"]
    @test any(l -> occursin("fans wind CCW", l), failed_laws(check_grid(BrokenDual(rg))))
    # the reversed pole fan trips the open-fan branch
    @test any(l -> occursin("fans wind CCW", l), failed_laws(check_grid(BrokenDual(polar))))
    # ...and through the @testset entry points
    _, fails, _, _ = capture(() -> test_grid(BrokenNeighbors(TinyPlanar(4, 3))))
    @test fails > 0
end

@testset "open-fan winding" begin
    # an open fan sweeps CCW by less than a turn, wherever the azimuth branch cut falls
    pole = deg2rad.(-35.0:10.0:35.0)
    @test GridInterfaceConformance.is_ccw_open_sequence(pole) && !GridInterfaceConformance.is_ccw_open_sequence(reverse(pole))
    cut = deg2rad.([170.0, 179.0, -179.0, -170.0])
    @test GridInterfaceConformance.is_ccw_open_sequence(cut) && !GridInterfaceConformance.is_ccw_open_sequence(reverse(cut))
    @test !GridInterfaceConformance.is_ccw_open_sequence(deg2rad.([0.0, 120.0, 240.0, 350.0, 10.0]))   # a full turn
    @test !GridInterfaceConformance.is_ccw_open_sequence(deg2rad.([0.0, 10.0, 10.0]))                   # a repeated azimuth
end

@testset "has_nonfallback_method" begin
    @test !has_nonfallback_method(cellat, TinyPlanar(2, 2), (0.5, 0.5))
    @test has_nonfallback_method(cellat, rg, (0.5, 0.5))
    @test has_nonfallback_method(cell_boundary, TinyPlanar(2, 2), 1)
    @test !has_nonfallback_method(cell_area, TinyPlanar(2, 2), 1)
    # wrappers forward: the question is asked of the parent
    @test has_nonfallback_method(cell_area, GridAndTree(ids), 1)
    @test !has_nonfallback_method(cell_area, GridAndTree(TinyPlanar(2, 2)), 1)
    @test has_nonfallback_method(treeify, GridAndTree(TinyPlanar(2, 2)), 3)      # the wrapper's own override
    @test !has_nonfallback_method(cellat, FalseAnalytic(TinyPlanar(2, 2)), (0.5, 0.5))
    @test has_nonfallback_method(cellat, BrokenLocation(rg), (0.5, 0.5))
    # a method `@structured_quadrilateral` defined on the grid type is a provider method
    @test has_nonfallback_method(neighbors, rg, 1) && has_nonfallback_method(cellat, rg, (0.5, 0.5))
    @test !has_nonfallback_method(cellat, 1, (0.5, 0.5))                           # no subject
    @test :cell_area in fallback_verbs(TinyPlanar(2, 2)) && !(:cell_area in fallback_verbs(ids))
    # a package's own contract types join through `issubject`
    @test !GridInterfaceConformance.issubject(1) && GridInterfaceConformance.issubject(ids)
end

@testset "seeded sampling reproduces" begin
    a = check_grid(MinLonLat(36, 18); nsamples=16)
    b = check_grid(MinLonLat(36, 18); nsamples=16)
    @test [(r.law, r.status) for r in a.results] == [(r.law, r.status) for r in b.results]
    @test a.seed == DEFAULT_SEED
    @test occursin("(seed $(DEFAULT_SEED))", sprint(print_report, a))
    c = check_grid(MinLonLat(36, 18); nsamples=16, rng=GridInterfaceConformance.Random.MersenneTwister(7))
    @test c.seed === nothing && !occursin("seed", first(split(sprint(print_report, c), '\n')))
    @test GridInterfaceConformance.sample_indices(GridInterfaceConformance._default_rng(), 1000, 10) ==
          GridInterfaceConformance.sample_indices(GridInterfaceConformance._default_rng(), 1000, 10)
    s = GridInterfaceConformance.sample_indices(GridInterfaceConformance._default_rng(), 1000, 10)
    @test issorted(s) && allunique(s) && 1 in s && 1000 in s && length(s) <= 10
    @test GridInterfaceConformance.sample_indices(GridInterfaceConformance._default_rng(), 5, 10) == 1:5
end

end
