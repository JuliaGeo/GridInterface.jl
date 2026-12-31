# Defaults an implementer may leave out, and the errors that name their fix:
# `winding`, a `treeify` method typed `n::Int`, and `NoGeometryBackend`.
module DefaultsAndErrorsTests
using Test, GeometryOps
import GridInterface
using GridInterface: ncells, treeify
using GridInterface.Trees: subtree, ForQueries
using GridInterface.Neighbors: neighbors, winding, Connectivity, Edge, Vertex, CounterClockwise, Clockwise, Unordered
using GridInterface.Subsets: subset
import GeometryOpsCore as GOC

# a strip of `n` unit squares; nothing beyond the minimum contract
struct Strip
    n::Int
end
GridInterface.isgrid(::Strip) = true
GridInterface.ncells(g::Strip) = g.n
GOC.best_manifold(::Strip) = GOC.Planar()
GridInterface.cellshape(::Strip) = GridInterface.ConvexCells()
function GridInterface.cell_boundary(g::Strip, i::Integer)
    x = Float64(i - 1)
    return [(x, 0.0), (x + 1, 0.0), (x + 1, 1.0), (x, 1.0)]
end

# the minimum contract forwarded, for the grids below
abstract type OverStrip end
GridInterface.isgrid(::OverStrip) = true
GridInterface.ncells(g::OverStrip) = g.n
GOC.best_manifold(::OverStrip) = GOC.Planar()
GridInterface.cellshape(::OverStrip) = GridInterface.ConvexCells()
GridInterface.cell_boundary(g::OverStrip, i::Integer) = GridInterface.cell_boundary(Strip(g.n), i)

# its own `neighbors`, and no `winding`
struct OwnNeighbors <: OverStrip
    n::Int
end
GridInterface.neighbors(g::OwnNeighbors, i::Integer; connectivity::Connectivity=Vertex()) =
    filter(j -> 1 <= j <= g.n, [i + 1, i - 1])

# its own `neighbors`, with the order declared through the two-argument method
struct DeclaredNeighbors <: OverStrip
    n::Int
end
GridInterface.neighbors(g::DeclaredNeighbors, i::Integer; connectivity::Connectivity=Vertex()) =
    filter(j -> 1 <= j <= g.n, [i + 1, i - 1])
GridInterface.winding(::DeclaredNeighbors, ::Connectivity) = Clockwise()

# a tree builder typed `n::Int`, and the same typed `n::Integer`
struct NarrowTree <: OverStrip
    n::Int
end
GridInterface.treeify(g::NarrowTree, n::Int) = treeify(Strip(g.n), n)
struct WideTree <: OverStrip
    n::Int
end
GridInterface.treeify(g::WideTree, n::Integer) = treeify(Strip(g.n), n)

message(f) = try
    f()
    ""
catch e
    sprint(showerror, e)
end

@testset "winding has a default" begin
    # the geometric fallback on a tessellating single-ring grid sorts counter-clockwise
    @test winding(Strip(4)) isa CounterClockwise
    @test winding(Strip(4), Edge()) isa CounterClockwise && winding(Strip(4), Vertex()) isa CounterClockwise
    # a grid with its own `neighbors` and no `winding` promises no order
    g = OwnNeighbors(4)
    @test neighbors(g, 2) == [3, 1]
    @test winding(g) isa Unordered && winding(g, Edge()) isa Unordered && winding(g, Vertex()) isa Unordered
    @test winding(subset(g, 1:3)) isa Unordered
    # the two-argument method is the one to define; the one-argument form follows it
    @test winding(DeclaredNeighbors(4)) isa Clockwise && winding(DeclaredNeighbors(4), Edge()) isa Clockwise
end

@testset "a treeify method typed n::Int is refused, with the fix" begin
    g = NarrowTree(6)
    # the calls its narrow method does catch still work
    @test treeify(g, 4) !== nothing && treeify(g) !== nothing && treeify(g; leaf_capacity=ForQueries()) !== nothing
    # the calls it misses used to fall through to the generic R-tree; now they say what to change
    @test_throws ArgumentError subtree(g, 1:3)
    @test_throws ArgumentError subtree(g, [1, 3]; leaf_capacity=2)
    @test_throws ArgumentError treeify(subset(g, 1:3))
    @test_throws ArgumentError treeify(g, Int32(4))
    msg = message(() -> subtree(g, 1:3))
    @test occursin("treeify(::NarrowTree, n::Int)", msg) && occursin("n::Integer", msg) && occursin("SubtreeCapacity", msg)
    # the same builder typed `n::Integer` is accepted, and a grid with no builder is untouched
    w = WideTree(6)
    @test subtree(w, 1:3) !== nothing && treeify(subset(w, 1:3)) !== nothing && treeify(w, Int32(4)) !== nothing
    @test subtree(Strip(6), 1:3) !== nothing && treeify(Strip(6), Int32(4)) !== nothing
    @test GridInterface.Trees.own_tree(Strip(6), 4) === nothing
end

@testset "NoGeometryBackend names what is missing and both fixes" begin
    # a hook reached with no extension method for its manifold argument is the no-GeometryOps path
    @test_throws GridInterface.NoGeometryBackend GridInterface.fallback_extent(nothing, Strip(2), 1)
    @test_throws GridInterface.NoGeometryBackend GridInterface.fallback_treeify(nothing, Strip(2), 4)
    for verb in (:cell_extent, :treeify, :cell_area, :query)
        msg = sprint(showerror, GridInterface.NoGeometryBackend(verb))
        @test occursin("no `$verb` method of its own", msg) && occursin("GeometryOps, which is not loaded", msg)
        @test occursin("`import GeometryOps`", msg) && occursin("define `$verb` for your grid type", msg)
        @test occursin("`cell_extent(grid, i)`", msg) && occursin("`treeify(grid, n::Integer)`", msg)
    end
    @test occursin("must define both", sprint(showerror, GridInterface.NoGeometryBackend(:treeify)))
    @test occursin("such as `cell_area`", sprint(showerror, GridInterface.NoGeometryBackend(:cell_area)))
end

end # module
