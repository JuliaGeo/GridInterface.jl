struct NotAScheme end   # an id scheme no grid declares

"""
    check_grid(grid; name, nsamples = 64, seed = DEFAULT_SEED, rng = nothing,
               full_tree_limit = 200_000, nonmember = nothing) -> ConformanceReport

Run every family's laws that `grid` claims. Never throws: an error in the grid's
methods is a failed law carrying the message. A grid without cell geometry fails
"the cell geometry can be read", and only its identity is checked. Samples `nsamples`
cell indices with a fresh generator on `seed` (printed in the report header), or
with `rng` when given. `nonmember` is an id of the grid's own scheme that names
no cell of it, for the law that `localindex` answers `nothing` for one; without
it the suite constructs one where it can (an id of a subset's parent, an
integer past `ncells`).
"""
function check_grid(grid; name::AbstractString=string(nameof(typeof(grid))), nsamples::Int=64,
        full_tree_limit::Int=200_000, area_rtol::Real=1e-3, total_area_limit::Int=2_000_000,
        seed::Integer=DEFAULT_SEED, rng::Union{Nothing,Random.AbstractRNG}=nothing, quiet::Bool=true,
        nonmember=nothing)
    rng, seed = sampling_rng(seed, rng)
    rep = ConformanceReport(String(name); seed)
    completes!(() -> _check_families!(rep, grid, nsamples, full_tree_limit, area_rtol, total_area_limit, rng, nonmember),
        rep, :identity)
    quiet || print_report(rep)
    return rep
end

# Run a family's checks. An error that escapes its laws is a failed law, never an abort.
function completes!(f, rep, family)
    try
        return f()
    catch e
        law!(rep, family, "the checks run to the end", false, "threw: " * first(sprint(showerror, e), 300))
        return nothing
    end
end

function _check_families!(rep, grid, nsamples, full_tree_limit, area_rtol, total_area_limit, rng, nonmember)
    n = ncells(grid)
    m = best_manifold(grid)
    S = sample_indices(rng, n, nsamples)
    append!(rep.fallbacks, fallback_verbs(grid))
    metric!(rep, "ncells", n)
    metric!(rep, "manifold", string(nameof(typeof(m))))
    metric!(rep, "cellshape", string(nameof(typeof(cellshape(grid)))))
    # the grid holds its manifold: a GeometryOpsCore manifold, the same on every call
    law!(rep, :identity, "best_manifold is a Manifold, the same on every call",
        m isa GOC.Manifold && best_manifold(grid) == m, string(typeof(m)))
    completes!(() -> check_identity!(rep, grid, n, S, nonmember), rep, :identity)
    # every later family reads the polygons
    if n > 0 && !guarded!(() -> (_cellpts(grid, S[1]); true), rep, :geometry, "the cell geometry can be read")
        for F in (:tree, :location, :neighbors, :dual, :subsets, :performance)
            skip!(rep, F, "the cell geometry cannot be read (see geometry)")
        end
        return
    end
    # spherical type contract first: every fallback refuses other types, so a
    # grid that breaks it would otherwise fail every family with the same error
    if m isa Spherical && n > 0 && !check_spherical_types!(rep, grid, S)
        skip!(rep, :tree, "spherical type contract broken (see geometry)")
        return
    end
    tree = completes!(() -> check_tree!(rep, grid, n, m, S, rng, full_tree_limit), rep, :tree)
    completes!(() -> check_geometry!(rep, grid, m, S, area_rtol, total_area_limit), rep, :geometry)
    completes!(() -> check_structured!(rep, grid, S, rng), rep, :geometry)
    completes!(() -> check_location!(rep, grid, m, S, tree), rep, :location)
    completes!(() -> check_neighbors!(rep, grid, m, S), rep, :neighbors)
    completes!(() -> check_dual!(rep, grid, m, S, rng), rep, :dual)
    completes!(() -> check_subsets!(rep, grid, m, S, rng), rep, :subsets)
    completes!(() -> check_grid_performance!(rep, grid, S), rep, :performance)
    return
end

"""
    test_grid(grid; nsamples = 64, kw...) -> ConformanceReport

[`check_grid`](@ref), emitted as a `@testset` with one `@test` per law and a
`@test_skip` per suite the grid does not claim (every skip is also named in
one `@info` at the end, so a CI log shows what was not checked).
"""
function test_grid(grid; nsamples::Int=64, kw...)
    rep = check_grid(grid; nsamples, kw...)
    emit_tests(rep)
    return rep
end

# ------------------------------------------------------------------ identity
function check_identity!(rep, grid, n, S, nonmember=nothing)
    F = :identity
    law!(rep, F, "ncells is a non-negative Int", n isa Int && n >= 0)
    n == 0 && return
    guarded!(rep, F, "localindex ∘ cell_id == id (canonical)") do
        bad = [i for i in S if localindex(grid, cell_id(grid, i)) != i]
        isempty(bad), "indices $(first(bad, 5))"
    end
    for T in cellidtypes(grid)
        guarded!(rep, F, "bijection through scheme $T") do
            bad = [i for i in S if localindex(grid, cell_id(grid, i, T)) != i]
            isempty(bad), "indices $(first(bad, 5))"
        end
        guarded!(rep, F, "convertid round trip $T") do
            all(i -> convertid(first(cellidtypes(grid)), grid, cell_id(grid, i, T)) == cell_id(grid, i), S)
        end
    end
    guarded!(rep, F, "BoundsError at 0 and n+1") do
        e0 = try cell_id(grid, 0); nothing catch e; e end
        e1 = try cell_id(grid, n + 1); nothing catch e; e end
        e0 isa BoundsError && e1 isa BoundsError, "got $(typeof(e0)), $(typeof(e1))"
    end
    guarded!(rep, F, "undeclared scheme refused up front") do
        e = try cell_id(grid, 1, NotAScheme); nothing catch e; e end
        e isa ArgumentError, "got $(typeof(e))"
    end
    # nothing for non-members
    nonmember === nothing && (nonmember = _nonmember(grid, n))
    if nonmember === nothing
        info!(rep, F, "nothing for non-members", "no non-member id constructible generically")
    else
        guarded!(rep, F, "localindex(non-member) === nothing") do
            localindex(grid, nonmember) === nothing, "for $nonmember"
        end
    end
    # localindex answers without a search (measured)
    c = cell_id(grid, n)
    localindex(grid, c)
    t = @elapsed for _ in 1:100; localindex(grid, c); end
    metric!(rep, "localindex(last) ns", round(t / 100 * 1e9; digits=1))
    generic = :localindex in rep.fallbacks && !(c isa Integer)
    law!(rep, F, "localindex is not the linear-scan fallback for typed ids", !generic,
        generic ? "generic scan answers ($(round(t/100*1e9))) ns at index $n" : "")
end

function _nonmember(grid, n)
    rel = GridInterface.gridrelation(grid)
    if rel isa GridInterface.ParentGrid
        P = parent(grid)
        members = Set(cell_id(grid, i) for i in 1:min(n, 100_000))
        for j in 1:min(ncells(P), 100_000)
            c = cell_id(P, j)
            c in members || return c
        end
        return nothing
    end
    c = cell_id(grid, 1)
    c isa Integer && return n + 1
    return nothing
end

# ------------------------------------------------------------------ spherical types
# Points on a spherical manifold are `UnitSphericalPoint`, extents `SphericalCap`.
function check_spherical_types!(rep, grid, S)
    F = :geometry
    ok = guarded!(rep, F, "spherical points are UnitSphericalPoint") do
        bad = Any[]
        for i in S
            pts = cellshape(grid) isa SingleRing ? cell_boundary(grid, i) : all_points(cell_geometry(grid, i))
            for p in pts
                p isa UnitSphericalPoint || (push!(bad, (i, typeof(p))); break)
            end
        end
        isempty(bad), isempty(bad) ? "" : "cell $(bad[1][1]) has $(bad[1][2]); convert with GeometryOps.UnitSphereFromGeographic()"
    end
    ok || return false
    guarded!(rep, F, "spherical centroid is UnitSphericalPoint, extent is SphericalCap") do
        bad = [i for i in S if !(cell_centroid(grid, i) isa UnitSphericalPoint && cell_extent(grid, i) isa SphericalCap)]
        isempty(bad), isempty(bad) ? "" : "cell $(bad[1]): $(typeof(cell_centroid(grid, bad[1]))), $(typeof(cell_extent(grid, bad[1])))"
    end
    return true
end

# ------------------------------------------------------------------ tree
function check_tree!(rep, grid, n, m, S, rng, full_tree_limit)
    F = :tree
    tree = try
        treeify(grid)
    catch e
        law!(rep, F, "treeify", false, "threw: " * first(sprint(showerror, e), 300))
        return nothing
    end
    law!(rep, F, "treeify returns an STI tree", STI.isspatialtree(tree), string(typeof(tree)))
    metric!(rep, "tree type", string(nameof(typeof(tree))))
    if n <= full_tree_limit
        guarded!(rep, F, "leaves emit exactly 1:ncells once each") do
            ls = sort!(collect_leaves(tree))
            ls == collect(1:n), "got $(length(ls)) leaves, $(length(unique(ls))) unique, range $(isempty(ls) ? "∅" : extrema(ls))"
        end
    else
        info!(rep, F, "leaves emit exactly 1:ncells once each", "skipped: ncells = $n > $full_tree_limit")
    end
    # extents: node contains its leaves' geometry; node contains child extents (PRD wording)
    nested_bad = Ref(0); geom_bad = Ref(0); visited = Ref(0)
    guarded!(rep, F, "every node's extent contains its leaves' geometry") do
        _walk_extents!(grid, m, tree, nested_bad, geom_bad, visited, 400)
        geom_bad[] == 0, "$(geom_bad[]) violations over $(visited[]) nodes"
    end
    # Only R-trees promise nested extents; a cursor's node extent covers its
    # descendants' geometry (law above) but a child's cap may poke out of it.
    if nameof(typeof(tree)) === :RTree
        law!(rep, F, "every node's extent contains its children's extents (R-tree)",
            nested_bad[] == 0, "$(nested_bad[]) non-nested parent/child extent pairs over $(visited[]) nodes")
    else
        info!(rep, F, "nested child extents (promised by R-trees only)",
            "$(nested_bad[]) non-nested pairs over $(visited[]) nodes")
    end
    guarded!(rep, F, "subtree(grid, cells) emits parent indices") do
        cells = S[1:2:end]
        ls = sort!(collect_leaves(subtree(grid, cells)))
        ls == cells, "expected $(length(cells)) got $(length(ls))"
    end
    # `subtree` asks for the tree it restricts with an `Integer` stand-in,
    # `SubtreeCapacity`, which the generic R-tree path answers with `nothing`. A
    # provider method typed `n::Int` never sees it; the generic `treeify` then
    # throws rather than skip the provider's tree for an R-tree over the cells.
    # The type comparison also catches a grid that reaches the R-tree some other way.
    guarded!(rep, F, "subtree restricts treeify(grid, n)'s own tree (its integer method takes any Integer)") do
        cap = GridInterface.leaf_capacity(grid, GridInterface.Balanced())
        t = treeify(grid, cap)
        own = GridInterface.Trees.own_tree(grid, cap)
        ok = own === nothing ? nameof(typeof(t)) === :RTree : typeof(own) == typeof(t)
        ok, "treeify(grid, $cap) is a $(nameof(typeof(t))) but subtree restricts " *
            (own === nothing ? "none (it builds an R-tree over the cells)" : string(nameof(typeof(own)))) *
            ": type the provider's leaf size `n::Integer`, not `::Int`"
    end
    if n <= full_tree_limit
        guarded!(rep, F, "subtree_indices(node) is the leaf walk, for the root and sampled nodes") do
            nodes = sample_nodes(rng, tree, 6)
            bad = count(nd -> collect(GridInterface.subtree_indices(nd)) != leaf_walk(nd), nodes)
            bad == 0, "$bad of $(length(nodes)) nodes"
        end
    end
    # a leaf's entries are read, not rebuilt: re-reading costs no more than the
    # first read, and a read is O(entries) (an extent per entry, which may be a
    # computed cap), never O(ncells)
    leaf = first_leaf(tree)
    leaf === nothing || guarded!(rep, F, "a leaf's child_indices_extents re-reads at the same cost (O(1) re-read, no rebuild)") do
        _read_leaf(leaf)
        b1 = @allocated _read_leaf(leaf)
        b2 = @allocated _read_leaf(leaf)
        k = length(STI.child_indices_extents(leaf))
        metric!(rep, "leaf re-read bytes", "$b1 / $b2 over $k entries")
        b2 <= b1 && (b1 <= 8192 * (k + 1) || b1 <= 64n), "first read $b1 B, second $b2 B, $k entries"
    end
    # the intents: every hint yields the tree of its integer capacity, over 1:ncells
    for hint in (GridInterface.Balanced(), GridInterface.ForSweeps(), GridInterface.ForQueries())
        cap = GridInterface.leaf_capacity(grid, hint)
        guarded!(rep, F, "treeify(grid; leaf_capacity = $hint) is the tree of leaf_capacity = $cap, over 1:ncells") do
            t = treeify(grid; leaf_capacity=hint)
            ti = treeify(grid, cap)
            ok = STI.isspatialtree(t) && _treekey(t) == _treekey(ti) && _max_leaf(t, 2000) == _max_leaf(ti, 2000)
            n <= full_tree_limit && (ok &= sort!(collect_leaves(t)) == 1:n)
            ok, "$(typeof(t)): largest leaf $(_max_leaf(t, 2000)) vs $(_max_leaf(ti, 2000)) for the integer"
        end
    end
    guarded!(rep, F, "treeify(grid, 3) is a tree over 1:ncells") do
        t = treeify(grid, 3)
        ok = STI.isspatialtree(t)
        n <= full_tree_limit && (ok &= sort!(collect_leaves(t)) == 1:n)
        ok, string(typeof(t))
    end
    # GridInterface's own trees honour the capacity; a provider with one tree
    # shape may ignore it (reported, not failed)
    cap = GridInterface.leaf_capacity(grid, GridInterface.ForSweeps())
    ts = treeify(grid; leaf_capacity=GridInterface.ForSweeps())
    worst = _max_leaf(ts, 2000)
    metric!(rep, "ForSweeps max leaf size", worst)
    if nameof(typeof(ts)) === :RTree
        law!(rep, F, "ForSweeps leaves hold at most leaf_capacity(grid, ForSweeps()) = $cap cells", worst <= cap,
            "a leaf holds $worst")
    else
        info!(rep, F, "ForSweeps leaves vs leaf_capacity = $cap (provider tree)", "largest leaf $worst")
    end
    # wrappers: GridAndTree and mockchunks forward every verb in WRAPPED_VERBS
    nbr_ok = cellshape(grid) isa GridInterface.Polygonal || !(:neighbors in rep.fallbacks)
    for (wname, w) in (("GridAndTree", GridInterface.GridAndTree(grid, tree)),
        ("mockchunks", GridInterface.mockchunks(grid, GridInterface.chunks(grid))))
        guarded!(rep, F, "$wname forwards every verb in WRAPPED_VERBS") do
            bad = String[]; k = 0
            for (f, Ts) in GridInterface.WRAPPED_VERBS
                args = _wrapper_args(grid, S, f, Ts, nbr_ok)
                args === nothing && continue
                k += 1
                fn = getfield(GridInterface, f)
                _wrapper_key(f, fn(w, args...)) == _wrapper_key(f, fn(grid, args...)) || push!(bad, "$f$Ts")
            end
            metric!(rep, "$wname verbs exercised", "$k / $(length(GridInterface.WRAPPED_VERBS))")
            isempty(bad), "differ: " * join(first(bad, 6), ", ")
        end
    end
    guarded!(rep, F, "GridAndTree returns its tree for every hint and an integer") do
        g = GridInterface.GridAndTree(grid, tree)
        GridInterface.treeify(g) === tree && all(h -> treeify(g; leaf_capacity=h) === tree,
            (GridInterface.Balanced(), GridInterface.ForSweeps(), GridInterface.ForQueries(), 3))
    end
    guarded!(rep, F, "split_weight and subtree_indices survive GridAndTree") do
        g = GridInterface.GridAndTree(grid, tree)
        # the root's indices are every cell: compared only where a full walk is
        GridInterface.split_weight(g) == GridInterface.split_weight(tree) &&
            (n > full_tree_limit ||
                collect(GridInterface.subtree_indices(g)) == collect(GridInterface.subtree_indices(tree)))
    end
    guarded!(rep, F, "mockchunks answers the given chunks and chunkat agrees") do
        ch = GridInterface.chunks(grid)
        cells = S[1:2:end]
        rest = n <= full_tree_limit ? setdiff(1:n, cells) : setdiff(S, cells)   # S holds n
        mine = [GridInterface.subset(grid, cells), GridInterface.subset(grid, rest)]
        w = GridInterface.mockchunks(grid, mine)
        GridInterface.chunks(w) === mine && GridInterface.chunkat(w, cells[1]) == 1 &&
            GridInterface.chunkat(w, n) == (n in cells ? 1 : 2) &&
            (ch === nothing ? GridInterface.chunks(GridInterface.mockchunks(grid, nothing)) === nothing : true)
    end
    # the grid under test is itself a wrapper: a verb its parent answers with a
    # provided method is not demoted to a fallback by the wrapper (an
    # AbstractWrappedGrid forwards by construction; a hand-written pass-through
    # can forget one)
    P = grid isa GridInterface.AbstractWrappedGrid ? parent(grid) : handwritten_wrapper_parent(grid)
    P === nothing || guarded!(rep, F, "a wrapper does not demote a verb its parent provides to a fallback") do
        bad = String[]; k = 0
        for (f, Ts) in GridInterface.WRAPPED_VERBS
            args = _wrapper_args(grid, S, f, Ts, nbr_ok)
            args === nothing && continue
            k += 1
            fn = getfield(GridInterface, f)
            has_nonfallback_method(fn, P, args...) && !has_nonfallback_method(fn, grid, args...) && push!(bad, "$f$Ts")
        end
        metric!(rep, "wrapper verbs exercised", "$k / $(length(GridInterface.WRAPPED_VERBS))")
        isempty(bad), "demoted: " * join(first(bad, 6), ", ")
    end
    return tree
end

# iterate a leaf's entries (what a sweep does), returning something so the
# read is not optimised away
function _read_leaf(leaf)
    s = 0
    for (i, _) in STI.child_indices_extents(leaf)
        s += i
    end
    return s
end

function _walk_extents!(grid, m, node, nested_bad, geom_bad, visited, budget)
    visited[] >= budget && return
    visited[] += 1
    ext = STI.node_extent(node)
    if STI.isleaf(node)
        for (i, e) in STI.child_indices_extents(node)
            pts = _cellpts(grid, i)
            all(p -> extent_contains_point(m, ext, p), pts) || (geom_bad[] += 1)
            all(p -> extent_contains_point(m, e, p), pts) || (geom_bad[] += 1)
        end
        return
    end
    for child in STI.getchild(node)
        ce = STI.node_extent(child)
        extent_contains_extent(m, ext, ce) || (nested_bad[] += 1)
        # leaf geometry under child must be inside this node's extent too
        if STI.isleaf(child)
            for (i, _) in STI.child_indices_extents(child)
                all(p -> extent_contains_point(m, ext, p), _cellpts(grid, i)) || (geom_bad[] += 1)
            end
        end
        _walk_extents!(grid, m, child, nested_bad, geom_bad, visited, budget)
        visited[] >= budget && return
    end
end

_cellpts(grid, i) = cellshape(grid) isa SingleRing ? collect(cell_boundary(grid, i)) : all_points(cell_geometry(grid, i))

# the largest leaf (entries) over the first `budget` nodes
function _max_leaf(tree, budget)
    worst = 0; seen = 0
    stack = Any[tree]
    while !isempty(stack) && seen < budget
        node = pop!(stack); seen += 1
        if STI.isleaf(node)
            worst = max(worst, length(STI.child_indices_extents(node)))
        else
            for c in STI.getchild(node); push!(stack, c); end
        end
    end
    return worst
end

# Whether the grid's members have indices in one complete grid: a complete
# grid or a subset of one (any other `GridRelation` refuses `globalindex`).
_has_complete_grid(grid) = GridInterface.gridrelation(grid) isa Union{GridInterface.NoParent,GridInterface.ParentGrid}

# Sample arguments for a forwarded verb shape, or `nothing` when the suite does
# not exercise it (O(ncells) dense vertex verbs, verbs the grid cannot answer).
function _wrapper_args(grid, S, f, Ts, nbr_ok)
    i = S[end]
    nbr = (:neighbors, :ring, :halo, :border, :interior)
    f in (:dual, :nvertices, :vertex_table, :vertex_numbering, :vertexat, :cell_vertices, :cell_vertex_keys,
          :vertex_cells, :vertex_point, :vertex_isopen, :vertex_key, :vertex_index) && return nothing
    f in nbr && !nbr_ok && return nothing
    f in (:cell_boundary, :cell_corners) && !(cellshape(grid) isa SingleRing) && return nothing
    f === :parentindices && !(GridInterface.gridrelation(grid) isa GridInterface.ParentGrid) && return nothing
    f === :globalindex && !_has_complete_grid(grid) && return nothing
    f === :chunkat && GridInterface.chunks(grid) === nothing && return nothing
    f === :chunks && Ts == (Any,) && return nothing
    f === :localindex && Ts == (Integer,) && return cell_id(grid, i) isa Integer ? (i,) : nothing
    Ts == () && return ()
    Ts == (Integer,) && return f in (:halo, :maxring, :maxneighbors) ? (1,) : f === :treeify ? (3,) : (i,)
    Ts == (Integer, Type) && return (i, first(cellidtypes(grid)))
    Ts == (Integer, Integer) && return f in nbr ? (i, 1) : nothing
    Ts == (Integer, Any) && return (i, cell_centroid(grid, i))
    Ts == (Any,) && return f in (:localindex, :globalindex) ? (cell_id(grid, i),) :
                           f === :query ? (cell_extent(grid, i),) : (cell_centroid(grid, i),)
    Ts == (GridInterface.QueryPredicate,) && return (GridInterface.CentroidIn(cell_extent(grid, i)),)
    Ts == (GridInterface.Connectivity,) && return (Edge(),)
    Ts == (Integer, GridInterface.Connectivity) && return (1, Edge())
    Ts == (GridInterface.LeafHint,) &&
        return f === :treeify ? (GridInterface.ForQueries(),) : (GridInterface.ForSweeps(),)
    Ts == (GridInterface.Balanced,) && return (GridInterface.Balanced(),)
    Ts == (GridInterface.ForSweeps,) && return (GridInterface.ForSweeps(),)
    Ts == (GridInterface.ForQueries,) && return (GridInterface.ForQueries(),)
    Ts == (Integer, GridInterface.LocalIndex) && return (i, GridInterface.LocalIndex())
    Ts == (Integer, GridInterface.GlobalIndex) && return (i, GridInterface.GlobalIndex())
    Ts == (Integer, GridInterface.CellID) && return (i, GridInterface.CellID(first(cellidtypes(grid))))
    Ts == (AbstractVector{<:Integer},) && return (S[1:2:end],)
    Ts == (AbstractVector{<:Integer}, Integer) && return (S[1:2:end], 1)
    Ts == (GridInterface.Subset,) && return (GridInterface.subset(grid, S[1:2:end]),)
    return nothing
end
# a comparable key for a verb's answer (lazy vectors, trees, polygons)
function _wrapper_key(f, x)
    f === :chunks && return x === nothing ? nothing : length(x)
    STI.isspatialtree(x) && return (typeof(x), GridInterface.split_weight(x))
    f === :cell_geometry && return collect(GI.getpoint(x))
    # a whole-grid answer (`interior()` is `OneTo(ncells)`) is not collected
    x isa AbstractRange && return x
    x isa AbstractVector && length(x) > 1_000_000 && return (typeof(x), length(x), first(x), last(x))
    x isa AbstractVector && return collect(x)
    return x
end

# ------------------------------------------------------------------ geometry
function check_geometry!(rep, grid, m, S, area_rtol, total_area_limit=2_000_000)
    F = :geometry
    sh = cellshape(grid)
    n = ncells(grid)
    guarded!(rep, F, "cell_geometry is polygonal") do
        all(i -> GI.trait(cell_geometry(grid, i)) isa Union{GI.PolygonTrait,GI.MultiPolygonTrait}, S)
    end
    if m isa Spherical
        guarded!(rep, F, "vertices lie on the unit sphere") do
            bad = count(i -> any(p -> abs(_norm(_v(p)) - 1) > 1e-10, _cellpts(grid, i)), S)
            bad == 0, "$bad cells"
        end
    end
    if sh isa SingleRing
        guarded!(rep, F, "ring is unclosed, ≥ 3 points, single ring") do
            bad = Int[]
            for i in S
                b = collect(cell_boundary(grid, i))
                ok = length(b) >= 3 && b[1] != b[end] && length(collect(GI.getring(cell_geometry(grid, i)))) == 1
                ok || push!(bad, i)
            end
            isempty(bad), "cells $(first(bad, 5))"
        end
        guarded!(rep, F, "ring is counter-clockwise") do
            bad = Int[]
            for i in S
                b = collect(cell_boundary(grid, i))
                ring_is_ccw(m, b, ccw_centre(m, b, cell_centroid(grid, i))) || push!(bad, i)
            end
            isempty(bad), "$(length(bad)) of $(length(S)) cells, e.g. $(first(bad, 5))"
        end
        guarded!(rep, F, "cell_corners: a subsequence of the ring, no consecutive repeats") do
            bad = Int[]
            for i in S
                cs = collect(GridInterface.cell_corners(grid, i)); b = collect(cell_boundary(grid, i))
                ok = length(cs) >= 3 && is_cyclic_subsequence(m, cs, b) &&
                     all(k -> !_close(m, cs[k], cs[mod1(k + 1, length(cs))]; tol=1e-12), eachindex(cs))
                ok || push!(bad, i)
            end
            isempty(bad), "cells $(first(bad, 5))"
        end
        guarded!(rep, F, "cell_boundary! fills a buffer with the ring") do
            buf = similar(collect(cell_boundary(grid, S[1])), 0)
            all(i -> collect(GridInterface.cell_boundary!(buf, grid, i)) == collect(cell_boundary(grid, i)), S)
        end
    else
        skip!(rep, F, "ring laws: grid declares $(nameof(typeof(sh)))")
    end
    if sh isa ConvexCells
        guarded!(rep, F, "ConvexCells: convex and inside an open hemisphere") do
            bad = [i for i in S if !ring_is_convex(m, collect(cell_boundary(grid, i)))]
            isempty(bad), "$(length(bad)) of $(length(S)) cells, e.g. $(first(bad, 5))"
        end
    end
    guarded!(rep, F, "centroid inside its cell") do
        bad = [i for i in S if !GridInterface.cell_contains(grid, i, cell_centroid(grid, i))]
        isempty(bad), "$(length(bad)) of $(length(S)), e.g. $(first(bad, 5))"
    end
    guarded!(rep, F, "area positive") do
        all(i -> cell_area(grid, i) > 0, S)
    end
    if !(:cell_area in rep.fallbacks) && GridInterface.edgekind(grid) isa GridInterface.CurvedEdges
        # the boundary only approximates curved edges: report the gap, do not fail
        worst = maximum(i -> (g = GridInterface.fallback_area(m, grid, i); abs(cell_area(grid, i) - g) / abs(g)), S)
        metric!(rep, "area max rel diff vs geometry", worst)
        info!(rep, F, "overridden area vs the densified boundary (CurvedEdges)", "max rel diff $worst")
    elseif !(:cell_area in rep.fallbacks)
        guarded!(rep, F, "overridden area equals the geometric answer (rtol $area_rtol)") do
            worst = 0.0
            for i in S
                a = cell_area(grid, i)
                g = GridInterface.fallback_area(m, grid, i)
                worst = max(worst, abs(a - g) / abs(g))
            end
            metric!(rep, "area max rel diff vs geometry", worst)
            worst <= area_rtol, "max rel diff $worst"
        end
    end
    guarded!(rep, F, "cellsize is positive and finite") do
        h = GridInterface.cellsize(grid)
        metric!(rep, "cellsize", h)
        h > 0 && isfinite(h), "got $h"
    end
    _check_total_area!(rep, grid, m, n, total_area_limit)
    guarded!(rep, F, "cell_extent contains the cell") do
        bad = [i for i in S if !all(p -> extent_contains_point(m, cell_extent(grid, i), p), _cellpts(grid, i))]
        isempty(bad), "cells $(first(bad, 5))"
    end
end

# A global tessellating grid on the sphere covers it: areas sum to 4πr².
function _check_total_area!(rep, grid, m, n, limit)
    F = :geometry
    m isa Spherical || return
    want = 4π * Float64(m.radius)^2
    if !(tessellation(grid) isa Tessellating)
        return
    elseif n > limit
        return info!(rep, F, "total area 4πr² (global grids)", "skipped: ncells = $n > $limit")
    end
    guarded!(rep, F,
        GridInterface.isglobal(grid) ? "total area equals 4πr² (global grid)" : "total area at most 4πr²") do
        A = 0.0
        for i in 1:n
            A += cell_area(grid, i)
        end
        metric!(rep, "total area / 4πr²", A / want)
        GridInterface.isglobal(grid) ? (isapprox(A, want; rtol=1e-6), "sum = $(A / want) × 4πr²") :
            (A <= want * (1 + 1e-6), "sum = $(A / want) × 4πr²")
    end
end

# ------------------------------------------------------------------ structured
# The face hooks of a lattice grid: cell indices are a bijection with
# (face, i, j), and a face with axes charts its own vertices.
# The seams (neighbours and fans across faces) are checked with the neighbour
# family against a shared-vertex oracle.
function check_structured!(rep, grid, S, rng)
    Structured.islattice(grid) || return
    nf = Structured.nfaces(grid)
    guarded!(rep, :identity, "structured: faceindex ∘ facecell is the identity on sampled indices; the faces tile 1:ncells") do
        bad = [k for k in S if Structured.faceindex(grid, Structured.facecell(grid, k)...) != k]
        total = sum(f -> prod(Structured.facesize(grid, f)), 1:nf)
        isempty(bad) && total == ncells(grid), "indices $(first(bad, 5)); faces hold $total cells"
    end
    guarded!(rep, :identity, "structured: facecell ∘ faceindex is the identity on every face's corners and a sampled cell") do
        bad = Tuple{Int,Int,Int}[]
        for f in 1:nf
            ni, nj = Structured.facesize(grid, f)
            for (i, j) in ((1, 1), (ni, 1), (ni, nj), (1, nj), (rand(rng, 1:ni), rand(rng, 1:nj)))
                Structured.facecell(grid, Structured.faceindex(grid, f, i, j)) == (f, i, j) || push!(bad, (f, i, j))
            end
        end
        isempty(bad), "cells $(first(bad, 5))"
    end
    # a face that declares lattice order has it: the restriction reads a block's
    # cell indices as one run per row from that declaration alone
    guarded!(rep, :identity, "structured: a facecolumnmajor face numbers i fastest, then j") do
        bad = Tuple{Int,Int,Int}[]
        for f in 1:nf
            Structured.facecolumnmajor(grid, f) || continue
            ni, nj = Structured.facesize(grid, f)
            p0 = Structured.faceindex(grid, f, 1, 1)
            for (i, j) in ((ni, 1), (1, nj), (min(2, ni), min(2, nj)), (rand(rng, 1:ni), rand(rng, 1:nj)))
                Structured.faceindex(grid, f, i, j) == p0 + (i - 1) + (j - 1) * ni || push!(bad, (f, i, j))
            end
        end
        isempty(bad), "cells $(first(bad, 5)) are not at their lattice-order index; answer facecolumnmajor(grid, f) = false"
    end
    axed = [f for f in 1:nf if Structured.has_faceaxes(grid, f)]
    if isempty(axed)
        info!(rep, :geometry, "structured: faceaxes", "no face declares axes")
    else
        guarded!(rep, :geometry,
            "structured: faceaxes agree with facevertex through facecoords (has_faceaxes faces)") do
            bad = 0; checked = 0
            for f in axed
                xs, ys = Structured.faceaxes(grid, f)
                ni, nj = Structured.facesize(grid, f)
                (length(xs) == ni + 1 && length(ys) == nj + 1 && issorted(xs) && issorted(ys)) || (bad += 1; continue)
                period = Structured.faceperiod(grid, f)
                verts = [(1, 1), (ni + 1, nj + 1), (rand(rng, 1:ni+1), rand(rng, 1:nj+1)), (rand(rng, 1:ni+1), rand(rng, 1:nj+1))]
                for (a, b) in verts
                    p = Structured.facevertex(grid, f, a, b)
                    c = Structured.facecoords(grid, f, p)
                    # a collapsed row (a pole) has no x coordinate to agree on
                    collapsed = ni >= 1 && GridInterface._near(p, Structured.facevertex(grid, f, a == 1 ? 2 : 1, b))
                    checked += 1
                    (c !== nothing && (collapsed || _coord_close(c[1], xs[a], period[1])) && _coord_close(c[2], ys[b], period[2])) || (bad += 1)
                end
            end
            bad == 0, "$bad of $checked vertices disagree"
        end
    end
end
function _coord_close(got, want, period)
    d = Float64(got) - Float64(want)
    period === nothing || (d = rem(d, Float64(period), RoundNearest))
    return abs(d) <= 1e-6 * max(1.0, abs(Float64(want)))
end

# ------------------------------------------------------------------ location
function check_location!(rep, grid, m, S, tree)
    F = :location
    tree === nothing && return skip!(rep, F, "no tree")
    analytic = GridInterface.has_analytic_location(grid)
    if analytic && !has_nonfallback_method(cellat, grid, cell_centroid(grid, S[1]))
        law!(rep, F, "declared analytic location is provided (not the fallback)", false,
            "has_analytic_location is true but cellat resolves to the generic fallback")
    end
    tess = tessellation(grid)
    pts = Tuple{Int,Any}[]
    for i in S
        c = cell_centroid(grid, i)
        push!(pts, (i, c))
        b = _cellpts(grid, i)
        for k in 1:min(length(b), 4)
            push!(pts, (i, _toward(m, c, b[k], 0.5)))
        end
    end
    multi = 0; agree_geo = 0; agree_n = 0; ties_bad = 0; centroid_bad = Int[]
    for (i, p) in pts
        cs = containing_cells(grid, tree, m, p)
        length(cs) > 1 && (multi += 1)
        geo = isempty(cs) ? nothing : first(cs)
        a = cellat(grid, p)
        agree_n += 1
        # PRD: on an overlapping grid an analytic answer wins over the lowest-index
        # tie rule, so there it only has to be one of the containing cells
        (a == geo || (analytic && tess isa Overlapping && a !== nothing && a in cs)) && (agree_geo += 1)
        if tess isa Overlapping && length(cs) > 1 && !analytic && a != first(cs)
            ties_bad += 1
        end
        if p === cell_centroid(grid, i) || p == cell_centroid(grid, i)
            tess isa Tessellating && a != i && push!(centroid_bad, i)
        end
    end
    metric!(rep, "points with >1 containing cell", "$multi / $(length(pts))")
    if tess isa Tessellating
        law!(rep, F, "at most one containing cell (tessellation law)", multi == 0,
            "$multi of $(length(pts)) interior sample points lie in more than one cell")
        law!(rep, F, "cellat(centroid of i) == i", isempty(centroid_bad), "cells $(first(centroid_bad, 5))")
    else
        info!(rep, F, "tessellation law", "grid declares Overlapping; $multi multiply-covered sample points")
        law!(rep, F, "tie rule (lowest index) on overlapping grid", ties_bad == 0, "$ties_bad violations")
    end
    if cellshape(grid) isa SingleRing
        # Points 1 % and 10 % of the centroid-to-edge distance inside each edge
        # midpoint (the tolerance); the 0.01 % rate is reported, not failed.
        guarded!(rep, F, "cellat(p) contains p, sampled near edges (within 1 %)") do
            bad = 0; tot = 0; close_bad = 0; close_tot = 0
            for i in S
                c = cell_centroid(grid, i)
                b = collect(GridInterface.cell_corners(grid, i))
                for k in eachindex(b)
                    mid = _toward(m, b[k], b[mod1(k + 1, length(b))], 0.5)
                    for t in (0.9, 0.99, 0.9999)
                        p = _toward(m, c, mid, t)
                        j = cellat(grid, p)
                        ok = j !== nothing && GridInterface.cell_contains(grid, j, p)
                        if t == 0.9999
                            close_tot += 1; ok || (close_bad += 1)
                        else
                            tot += 1; ok || (bad += 1)
                        end
                    end
                end
            end
            metric!(rep, "near-edge cellat disagreement (1 %, 10 %)", "$bad / $tot")
            metric!(rep, "near-edge cellat disagreement (0.01 %)", "$close_bad / $close_tot")
            bad == 0, "$bad of $tot near-edge points ($(round(100bad/tot; digits=2)) %)"
        end
    end
    if tess isa Overlapping
        guarded!(rep, F, "cellsat returns every containing cell") do
            all(((i, p),) -> collect(GridInterface.cellsat(grid, p)) == containing_cells(grid, tree, m, p),
                pts[1:min(end, 64)])
        end
    end
    law!(rep, F, analytic ? "analytic cellat agrees with the geometric answer (a containing cell when Overlapping)" : "cellat agrees with the geometric answer",
        agree_geo == agree_n, "$(agree_n - agree_geo) of $agree_n disagree")
end

# ------------------------------------------------------------------ neighbours
# Build distance two from one-step adjacency, independently of provider rings
# and discs. Subsets clip parent distances, including through nested subsets;
# transparent wrappers retain that domain rather than inducing a member graph.
function _ring2_oracle(grid, i)
    domain = grid
    while domain isa GridInterface.AbstractWrappedGrid
        domain = parent(domain)
    end
    if domain isa GridInterface.Subset
        P = parent(domain)
        ps = _ring2_oracle(P, GridInterface.parentindices(domain)[i])
        out = Set{Int}()
        for p in ps
            j = localindex(domain, cell_id(P, p))
            j === nothing || push!(out, j)
        end
        return out
    end
    r1 = Set(neighbors(grid, i))
    return Set{Int}(j for k in r1 for j in neighbors(grid, k) if j != i && !(j in r1))
end

function check_neighbors!(rep, grid, m, S)
    F = :neighbors
    sh = cellshape(grid)
    provided = has_nonfallback_method(neighbors, grid, S[1])
    if !(sh isa GridInterface.Polygonal) && !provided
        return skip!(rep, F, "non-polygonal grid without its own neighbors")
    end
    if GridInterface.has_analytic_neighbors(grid) && !provided
        law!(rep, F, "declared analytic neighbours are provided (not the fallback)", false,
            "has_analytic_neighbors is true but neighbors resolves to the generic fallback")
    end
    SS = S[1:min(end, 24)]
    N = Dict{Tuple{Int,Symbol},Vector{Int}}()
    nb(i, conn) = get!(() -> collect(neighbors(grid, i; connectivity=conn)), N, (i, nameof(typeof(conn))))
    guarded!(rep, F, "symmetry (Vertex and Edge)") do
        bad = 0
        # (a polar cell may touch tens of thousands of cells: check its first 64)
        for i in SS, conn in (Vertex(), Edge()), j in first(nb(i, conn), 64)
            i in nb(j, conn) || (bad += 1)
        end
        bad == 0, "$bad asymmetric pairs"
    end
    guarded!(rep, F, "Edge neighbours ⊆ Vertex neighbours") do
        all(i -> issubset(nb(i, Edge()), nb(i, Vertex())), SS)
    end
    guarded!(rep, F, "no self, no duplicates") do
        all(i -> !(i in nb(i, Vertex())) && allunique(nb(i, Vertex())), SS)
    end
    for conn in (Vertex(), Edge())
        mx = maxneighbors(grid, conn)
        if mx === nothing
            info!(rep, F, "maxneighbors($(nameof(typeof(conn))))", "nothing (unbounded/undeclared)")
        else
            guarded!(rep, F, "maxneighbors($(nameof(typeof(conn)))) = $mx never exceeded") do
                worst = maximum(i -> length(nb(i, conn)), SS)
                worst <= mx, "max seen $worst"
            end
        end
        w = winding(grid, conn)
        if w isa CounterClockwise || w isa Clockwise
            guarded!(rep, F, "declared winding $(nameof(typeof(w))) ($(nameof(typeof(conn))))") do
                bad = Int[]
                for i in SS
                    js = nb(i, conn)
                    c = cell_centroid(grid, i)
                    az = [_azimuth(m, c, cell_centroid(grid, j)) for j in js]
                    w isa Clockwise && reverse!(az)
                    is_ccw_sequence(az) || push!(bad, i)
                end
                isempty(bad), "cells $(first(bad, 5))"
            end
        else
            info!(rep, F, "winding($(nameof(typeof(conn))))", string(nameof(typeof(w))))
        end
    end
    # rings 0:k concatenate to the k-disc with cell i in front: element for
    # element when the grid declares an order (rings are never interleaved or
    # sorted by id), as sets when it declares none; maxneighbors(grid, k) and
    # maxring bound them (they size stack buffers, so an overrun is not a loose law)
    ordered = !(winding(grid, Vertex()) isa Unordered)
    guarded!(rep, F, "rings 0:k concatenate to the disc (k ≤ 2, " * (ordered ? "in order" : "as sets") * "); maxneighbors / maxring bound them") do
        ok = true; detail = ""
        for i in filter(i -> length(nb(i, Vertex())) <= 64, SS)[1:min(end, 8)], k in 1:2
            d = collect(neighbors(grid, i, k))
            rs = [collect(ring(grid, i, j)) for j in 0:k]
            ok &= allunique(d) && !(i in d) && rs[1] == [i]
            cat = reduce(vcat, rs)
            if ordered ? vcat(i, d) != cat : Set(vcat(i, d)) != Set(cat)
                ok = false; detail = "cell $i: disc $k is $d, rings 0:$k are $rs"
            end
            mx = GridInterface.maxneighbors(grid, k, Vertex())
            if mx !== nothing && length(d) > mx
                ok = false; detail = "disc $k of cell $i has $(length(d)) > maxneighbors $mx"
            end
            mr = GridInterface.maxring(grid, k, Vertex())
            if mr !== nothing && length(rs[end]) > mr
                ok = false; detail = "ring $k of cell $i has $(length(rs[end])) > maxring $mr"
            end
        end
        ok, detail
    end
    if cellshape(grid) isa SingleRing && conformity(grid) isa Conforming && winding(grid, Edge()) isa CounterClockwise
        guarded!(rep, F, "alignment: Edge neighbours follow increasing boundary-edge indices, omitting missing neighbours") do
            # each Edge neighbour holds both ends of one edge of i (corners are
            # shared exactly); edge indices increase, and equal 1:n on a full cell
            bad = Int[]
            for i in SS
                js = nb(i, Edge()); cs = collect(GridInterface.cell_corners(grid, i)); n = length(cs)
                es = [something(findfirst(e -> GridInterface.cell_contains(grid, j, cs[e]) &&
                    GridInterface.cell_contains(grid, j, cs[mod1(e + 1, n)]), 1:n), 0)
                      for j in js]
                ok = all(>(0), es) && issorted(es) && allunique(es) && (length(js) != n || es == 1:n)
                ok || push!(bad, i)
            end
            isempty(bad), "$(length(bad)) of $(length(SS)) cells, e.g. $(first(bad, 5))"
        end
    end
    if Structured.is_structured_quadrilateral_grid(grid) && sh isa SingleRing
        check_seams!(rep, grid, S)
    end
    guarded!(rep, F, "rings partition the disc (k ≤ 2)") do
        ok = true
        for i in filter(i -> length(nb(i, Vertex())) <= 64, SS)[1:min(end, 8)]
            r0 = ring(grid, i, 0); r1 = ring(grid, i, 1); r2 = ring(grid, i, 2)
            r0 = collect(r0); r1 = collect(r1); r2 = collect(r2)
            ok &= r0 == [i]
            ok &= Set(r1) == Set(nb(i, Vertex()))
            ok &= isempty(intersect(r1, r2)) && !(i in r2) && allunique(r2)
            ok &= Set(r2) == _ring2_oracle(grid, i)
        end
        ok
    end
    metric!(rep, "neighbors answered by", provided ? "provider" : "geometric fallback")
end

# --- structured seams: the arithmetic hooks against a shared-vertex scan ---------
# The oracle knows nothing of `facecross`: a cell touches another when they
# hold a common lattice vertex point, and lies across a side when it holds
# both of the side's points. Candidates are the in-face block around the cell
# and the border cells of every face (the only cells a seam can lead to).
struct SeamOracle{T}
    border::Vector{Tuple{Int,T}}       # (cell index, lattice corners) of every face's border cells
end
function SeamOracle(grid)
    c1 = Structured._lattice_corners(grid, 1, 1, 1)
    border = Tuple{Int,typeof(c1)}[]
    for f in 1:Structured.nfaces(grid)
        ni, nj = Structured.facesize(grid, f)
        for i in 1:ni, j in (1, nj)
            push!(border, (Structured.faceindex(grid, f, i, j), Structured._lattice_corners(grid, f, i, j)))
        end
        for j in 2:nj-1, i in (1, ni)
            push!(border, (Structured.faceindex(grid, f, i, j), Structured._lattice_corners(grid, f, i, j)))
        end
    end
    return SeamOracle(border)
end
# every candidate (cell index, corners) for cell (f, i, j): its in-face block, then the borders
function _candidates(o::SeamOracle, grid, f, i, j)
    ni, nj = Structured.facesize(grid, f)
    block = [(Structured.faceindex(grid, f, i2, j2), Structured._lattice_corners(grid, f, i2, j2))
             for i2 in max(1, i - 1):min(ni, i + 1), j2 in max(1, j - 1):min(nj, j + 1)]
    return Iterators.flatten((vec(block), o.border))
end
_holds(c, p) = any(q -> GridInterface._near(q, p), c)
# the cell's sides as (start, end), skipping collapsed ones
_sides(c) = ((c[s], c[mod1(s + 1, 4)]) for s in 1:4 if !GridInterface._near(c[s], c[mod1(s + 1, 4)]))
_hasside(c, a, b) = any(
    ((x, y),) -> (GridInterface._near(x, a) && GridInterface._near(y, b)) ||
    (GridInterface._near(x, b) && GridInterface._near(y, a)),
    _sides(c))
function _oracle_edge(o, grid, k, f, i, j, c)
    out = Set{Int}()
    for (a, b) in _sides(c), (q, cq) in _candidates(o, grid, f, i, j)
        q != k && _hasside(cq, a, b) && push!(out, q)
    end
    return out
end
function _oracle_vertex(o, grid, k, f, i, j, c)
    out = Set{Int}()
    for (q, cq) in _candidates(o, grid, f, i, j)
        q != k && any(p -> _holds(cq, p), c) && push!(out, q)
    end
    return out
end
_oracle_fan(o, grid, f, i, j, p) = Set{Int}(q for (q, cq) in _candidates(o, grid, f, i, j) if _holds(cq, p))

function check_seams!(rep, grid, S)
    F = :neighbors
    o = try
        SeamOracle(grid)
    catch e
        return law!(rep, F, "structured seams: shared-vertex oracle", false, "threw: " * first(sprint(showerror, e), 200))
    end
    # every cell on a small grid, else the sampled cells plus border cells spread along the borders
    cells = ncells(grid) <= 2_000 ? collect(1:ncells(grid)) :
        unique!(vcat(S[1:min(end, 16)], [o.border[k][1] for k in round.(Int, range(1, length(o.border); length=32))]))
    guarded!(rep, F, "structured seams: Edge and Vertex neighbours equal the shared-vertex oracle") do
        bad = Int[]
        for k in cells
            f, i, j = Structured.facecell(grid, k)
            c = Structured._lattice_corners(grid, f, i, j)
            Set(_nbrs(grid, k, Edge())) == _oracle_edge(o, grid, k, f, i, j, c) || push!(bad, k)
            Set(_nbrs(grid, k, Vertex())) == _oracle_vertex(o, grid, k, f, i, j, c) || push!(bad, k)
        end
        isempty(bad), "$(length(bad)) of $(length(cells)) cells, e.g. $(first(bad, 5))"
    end
    guarded!(rep, F, "structured seams: facecross lands on the side holding both points of the side, and crosses back") do
        bad = Int[]; seams = 0
        for k in cells
            f, i, j = Structured.facecell(grid, k)
            ni, nj = Structured.facesize(grid, f)
            c = Structured._lattice_corners(grid, f, i, j)
            for s in 1:4
                ((s == 1 && j == 1) || (s == 2 && i == ni) || (s == 3 && j == nj) || (s == 4 && i == 1)) || continue
                x = Structured.facecross(grid, f, i, j, s)
                x === nothing && continue
                seams += 1
                f2, i2, j2, s2 = x
                cq = Structured._lattice_corners(grid, f2, i2, j2)
                # the landing side runs the seam the other way: corner s is corner s2+1 across, corner s+1 is corner s2
                ok = 1 <= s2 <= 4 && _hasside(cq, c[s], c[mod1(s + 1, 4)]) &&
                     GridInterface._near(cq[mod1(s2 + 1, 4)], c[s]) && GridInterface._near(cq[s2], c[mod1(s + 1, 4)]) &&
                     Structured.facecross(grid, f2, i2, j2, s2) == (f, i, j, s)
                ok || push!(bad, k)
            end
        end
        metric!(rep, "seam crossings checked", seams)
        isempty(bad), "$(length(bad)) cells, e.g. $(first(bad, 5))"
    end
    guarded!(rep, F, "structured seams: vertex_cells at every corner equals the shared-vertex oracle") do
        bad = Int[]
        for k in cells
            f, i, j = Structured.facecell(grid, k)
            cs = GridInterface.cell_corners(grid, k)
            for t in 1:length(cs)
                key = GridInterface.vertex_key(grid, k, t)
                fan = collect(GridInterface.vertex_cells(grid, key))
                ok = Set(fan) == _oracle_fan(o, grid, f, i, j, cs[t]) && allunique(fan) &&
                     key.cell == minimum(fan) && GridInterface.vertex_key(grid, key.cell, key.corner) == key
                ok || push!(bad, k)
            end
        end
        isempty(bad), "$(length(bad)) cells, e.g. $(first(bad, 5))"
    end
end
_nbrs(grid, k, conn) = collect(neighbors(grid, k; connectivity=conn))

# ------------------------------------------------------------------ dual
function check_dual!(rep, grid, m, S, rng)
    F = :dual
    if !(conformity(grid) isa Conforming)
        guarded!(rep, F, "dual refused on a non-conforming grid") do
            e = try GridInterface.dual(grid); nothing catch e; e end
            e isa ArgumentError, "got $(typeof(e))"
        end
        return skip!(rep, F, "grid is $(nameof(typeof(conformity(grid)))) / $(nameof(typeof(cellshape(grid))))")
    end
    # a declared analytic trait backed only by the generic is a provider error,
    # not a silent fallback (the core throws when the verbs are called; the law
    # names the trait)
    if GridInterface.has_analytic_vertices(grid)
        law!(rep, F, "declared analytic vertices are provided (vertex_key, vertex_cells on keys; not the fallback)",
            has_nonfallback_method(GridInterface.vertex_key, grid, S[1], 1) &&
                has_nonfallback_method(GridInterface.vertex_cells, grid, GridInterface.VertexKey(S[1], 1)),
            "has_analytic_vertices is true but the keyed verbs resolve to the generic")
    end
    if GridInterface.has_analytic_vertex_numbering(grid)
        # with analytic keys the numbering is vertex_key / vertex_index and the
        # dense verbs derive from the keys; without keys the dense verbs are the
        # numbering and the keys derive from them
        verbs = GridInterface.has_analytic_vertices(grid) ?
            Any[(GridInterface.nvertices, ()), (GridInterface.vertex_key, (1,)),
                (GridInterface.vertex_index, (GridInterface.VertexKey(S[1], 1),))] :
            Any[(GridInterface.nvertices, ()), (GridInterface.cell_vertices, (S[1],)),
                (GridInterface.vertex_cells, (1,)), (GridInterface.vertex_point, (1,))]
        law!(rep, F, "declared analytic numbering is provided (nvertices; vertex_key and vertex_index with analytic keys, the dense verbs without; not the fallback)",
            all(((f, args),) -> has_nonfallback_method(f, grid, args...), verbs),
            "has_analytic_vertex_numbering is true but a numbering verb resolves to the generic")
    end
    if ncells(grid) > 50_000 && :nvertices in rep.fallbacks
        return skip!(rep, F, "geometric vertex merge skipped above 50k cells (ncells = $(ncells(grid)))")
    end
    if ncells(grid) > 2_000_000 && !GridInterface.has_analytic_vertex_numbering(grid)
        # the dense numbering is derived in O(n): check the keyed layer only
        GridInterface.has_analytic_vertices(grid) || return skip!(rep, F, "ncells = $(ncells(grid)) > 2M")
        guarded!(rep, F, "keyed vertices: each cell is in the fan of each of its corner keys") do
            all(i -> all(k -> i in GridInterface.vertex_cells(grid, GridInterface.vertex_key(grid, i, k)),
                1:length(GridInterface.cell_corners(grid, i))), S)
        end
        return skip!(rep, F, "dense-numbering laws skipped: ncells = $(ncells(grid)) > 2M")
    end
    # The dense verbs are O(ncells) per call on a plain grid: the suite holds the
    # precomputation once, as a caller would, and checks the grid's own verbs
    # against it on a few samples.
    V = try
        GridInterface.GridAndVertices(grid)
    catch e
        return law!(rep, F, "vertex precomputation (GridAndVertices)", false, "threw: " * first(sprint(showerror, e), 200))
    end
    nv = try
        GridInterface.nvertices(V)
    catch e
        return law!(rep, F, "nvertices", false, "threw: " * first(sprint(showerror, e), 200))
    end
    metric!(rep, "nvertices", nv)
    metric!(rep, "vertex identity answered by", :nvertices in rep.fallbacks ? "geometric fallback" : "provider")
    if GridInterface.has_analytic_vertex_numbering(grid)
        guarded!(rep, F, "analytic numbering: no vertex precomputation is built") do
            V.table === nothing && GridInterface.dual(grid).table === nothing
        end
        guarded!(rep, F, "analytic numbering: vertex_key and vertex_index are inverse on the plain grid") do
            all(v -> GridInterface.vertex_index(grid, GridInterface.vertex_key(grid, v)) == v,
                sample_indices(rng, nv, length(S))) &&
            all(i -> all(k -> GridInterface.vertex_key(grid, GridInterface.vertex_index(grid, k)) == k,
                GridInterface.cell_vertex_keys(grid, i)), S)
        end
        if !GridInterface.has_analytic_vertices(grid)
            guarded!(rep, F, "analytic numbering: the derived keyed verbs agree with the provider's dense verbs") do
                all(sample_indices(rng, nv, length(S))) do v
                    k = GridInterface.vertex_key(grid, v)
                    collect(GridInterface.vertex_cells(grid, k)) == collect(GridInterface.vertex_cells(grid, v)) &&
                    _close(m, GridInterface.vertex_point(grid, k), GridInterface.vertex_point(grid, v)) &&
                    GridInterface.vertex_isopen(grid, k) == GridInterface.vertex_isopen(grid, v)
                end
            end
        end
    end
    guarded!(rep, F, "the grid's own dense vertex verbs agree with the held table (sampled)") do
        GridInterface.nvertices(grid) == nv &&
        all(i -> collect(GridInterface.cell_vertices(grid, i)) ==
            collect(GridInterface.cell_vertices(V, i)), S[1:min(end, 3)]) &&
        all(v -> collect(GridInterface.vertex_cells(grid, v)) == collect(GridInterface.vertex_cells(V, v)) &&
                 GridInterface.vertex_point(grid, v) == GridInterface.vertex_point(V, v), sample_indices(rng, nv, 3))
    end
    grid = V
    guarded!(rep, F, "cell_vertices and vertex_cells are inverse incidences") do
        ok = true
        for i in S, v in GridInterface.cell_vertices(grid, i)
            ok &= i in GridInterface.vertex_cells(grid, v)
        end
        for v in sample_indices(rng, nv, length(S)), c in GridInterface.vertex_cells(grid, v)
            ok &= v in GridInterface.cell_vertices(grid, c)
        end
        ok
    end
    guarded!(rep, F, "cell_vertices are a subsequence of cell_corners") do
        bad = [i for i in S if !is_cyclic_subsequence(m,
            [GridInterface.vertex_point(grid, v) for v in GridInterface.cell_vertices(grid, i)],
                                                      collect(GridInterface.cell_corners(grid, i)))]
        isempty(bad), "cells $(first(bad, 5))"
    end
    guarded!(rep, F, "vertex keys round-trip; dense numbering derived from them") do
        all(v -> GridInterface.vertex_index(grid, GridInterface.vertex_key(grid, v)) == v,
            sample_indices(rng, nv, length(S))) &&
        all(i -> [GridInterface.vertex_index(grid, k) for k in GridInterface.cell_vertex_keys(grid, i)] ==
            collect(GridInterface.cell_vertices(grid, i)), S)
    end
    guarded!(rep, F, "vertex_isopen: open iff the fan does not close; none on a global grid") do
        Vs = sample_indices(rng, nv, 4length(S))
        nopen = count(v -> GridInterface.vertex_isopen(grid, v), Vs)
        metric!(rep, "open vertices (sampled)", "$nopen / $(length(Vs))")
        GridInterface.isglobal(grid) ? (nopen == 0, "$nopen open vertices on a global grid") : true
    end
    # a reversed fan reads as open (its consecutive cells share no edge), so the
    # order is checked on the fan itself, not only on the closed dual rings
    guarded!(rep, F, "vertex fans wind CCW about the vertex (fans of ≥ 3 cells)") do
        bad = Int[]
        for v in sample_indices(rng, nv, length(S))
            cs = collect(GridInterface.vertex_cells(grid, v))
            length(cs) < 3 && continue
            p = GridInterface.vertex_point(grid, v)
            # an open fan's centroids are an arc beside the vertex: they turn by
            # nothing about it in any order, so check the azimuths themselves
            ok = GridInterface.vertex_isopen(grid, v) ?
                is_ccw_open_sequence([_azimuth(m, p, cell_centroid(grid, c)) for c in cs]) :
                ring_is_ccw(m, [cell_centroid(grid, c) for c in cs], p)
            ok || push!(bad, v)
        end
        isempty(bad), "$(length(bad)) vertices, e.g. $(first(bad, 5))"
    end
    guarded!(rep, F, "dual ring point k corresponds to fan cell k") do
        D = GridInterface.dual(grid); bad = 0
        for v in sample_indices(rng, nv, length(S))
            GridInterface.vertex_isopen(grid, v) && continue
            cs = collect(GridInterface.vertex_cells(grid, v)); b = collect(cell_boundary(D, v))
            length(cs) == length(b) || (bad += 1; continue)
            all(k -> _close(m, b[k], cell_centroid(grid, cs[k]); tol=1e-6) ||
                GridInterface.cell_contains(grid, cs[k], b[k]), eachindex(cs)) || (bad += 1)
        end
        bad == 0, "$bad vertices"
    end
    if m isa Spherical && GridInterface.isglobal(grid) && nv <= 200_000
        guarded!(rep, F, "the dual of a global grid tiles the sphere (areas sum to 4πr²)") do
            D = GridInterface.dual(grid)
            A = sum(v -> cell_area(D, v), 1:nv)
            want = 4π * Float64(m.radius)^2
            metric!(rep, "dual total area / 4πr²", A / want)
            isapprox(A, want; rtol=1e-6), "sum = $(A / want) × 4πr²"
        end
    end
    D = GridInterface.dual(grid)
    guarded!(rep, F, "dual cells are valid CCW rings (≥ 3 points)") do
        bad = Int[]; degenerate = 0
        for v in sample_indices(rng, nv, length(S))
            b = cell_boundary(D, v)
            if length(b) < 3
                degenerate += 1; push!(bad, v); continue
            end
            # open fans put the vertex itself on the ring, so wind about the ring's own mean
            ring_is_ccw(m, b, ccw_centre(m, b, GridInterface.vertex_point(grid, v))) || push!(bad, v)
        end
        metric!(rep, "dual degenerate cells (sampled)", degenerate)
        isempty(bad), "$(length(bad)) bad dual cells (degenerate: $degenerate), e.g. $(first(bad, 5))"
    end
end

# ------------------------------------------------------------------ subsets and chunks
function check_subsets!(rep, grid, m, S, rng)
    F = :subsets
    rel = GridInterface.gridrelation(grid)
    if rel isa GridInterface.ParentGrid
        # a transparent wrapper's `parent` is the grid it wraps: the subset's parent is one level further
        inner = grid
        while inner isa GridInterface.AbstractWrappedGrid
            inner = parent(inner)
        end
        P = parent(inner)
        guarded!(rep, F, "globalindex round-trips through the parent") do
            all(i -> (c = cell_id(grid, i); g = globalindex(grid, c); g isa Int && cell_id(P, g) == c), S)
        end
        guarded!(rep, F, "geometry equals the parent's") do
            all(i -> (c = cell_id(grid, i); j = localindex(P, c); cell_centroid(grid, i) == cell_centroid(P, j) &&
                cell_extent(grid, i) == cell_extent(P, j)), S)
        end
    elseif !(rel isa GridInterface.NoParent)
        guarded!(rep, F, "a grid with no complete grid ($(nameof(typeof(rel)))) refuses globalindex") do
            e = try globalindex(grid, cell_id(grid, 1)); nothing catch e; e end
            e isa ArgumentError
        end
    end
    # the generic Subset over this grid
    guarded!(rep, F, "generic subset: own order, globalindex, forwarded geometry") do
        cells = S[1:2:end]
        s = GridInterface.subset(grid, cells)
        ok = ncells(s) == length(cells)
        for (k, p) in enumerate(cells)
            c = cell_id(s, k)
            ok &= c == cell_id(grid, p) && localindex(s, c) == k && cell_centroid(s, k) == cell_centroid(grid, p)
            _has_complete_grid(grid) && (ok &= globalindex(s, c) == globalindex(grid, c))
        end
        ok
    end
    guarded!(rep, F, "subset algebra agrees with set algebra on parent indices") do
        n = ncells(grid)
        a = GridInterface.subset(grid, S[1:2:end]); b = GridInterface.subset(grid, S[1:3:end])
        pa, pb = collect(GridInterface.parentindices(a)), collect(GridInterface.parentindices(b))
        collect(GridInterface.parentindices(union(a, b))) == sort!(union(pa, pb)) &&
        collect(GridInterface.parentindices(intersect(a, b))) == sort!(intersect(pa, pb)) &&
        collect(GridInterface.parentindices(setdiff(a, b))) == sort!(setdiff(pa, pb))
    end
    if cellshape(grid) isa SingleRing || !(:neighbors in rep.fallbacks)
        guarded!(rep, F, "subset neighbours: clipped plain form, unclipped selector forms") do
            s = GridInterface.subset(grid, S[1:2:end]); ok = true
            for k in 1:min(ncells(s), 6)
                p = GridInterface.parentindices(s)[k]
                full = collect(neighbors(grid, p))
                loc = collect(neighbors(s, k, GridInterface.LocalIndex()))
                ok &= length(loc) == length(full)
                ok &= all(((j, l),) -> l == something(localindex(s, cell_id(grid, j)), GridInterface.OUTSIDE),
                    zip(full, loc))
                ok &= collect(neighbors(s, k)) == filter(!=(GridInterface.OUTSIDE), loc)
                if rel isa GridInterface.NoParent
                    T = first(cellidtypes(grid))
                    ok &= collect(neighbors(s, k, GridInterface.GlobalIndex())) == full
                    ok &= collect(neighbors(s, k, GridInterface.CellID{T}())) == [cell_id(grid, j, T) for j in full]
                end
            end
            ok
        end
    end
    ch = GridInterface.chunks(grid)
    if ch === nothing
        info!(rep, F, "chunks", "none declared")
    else
        metric!(rep, "nchunks", length(ch))
        if ncells(grid) <= 10_000_000
            guarded!(rep, F, "chunks partition the grid") do
                seen = zeros(Int, ncells(grid))
                for c in ch, k in 1:ncells(c)
                    seen[localindex(grid, cell_id(c, k))] += 1
                end
                all(==(1), seen), "counts $(extrema(seen))"
            end
        end
        guarded!(rep, F, "chunkat agrees with chunk membership (sampled)") do
            bad = 0
            for j in sample_indices(rng, length(ch), 16)
                c = ch[j]
                for k in sample_indices(rng, ncells(c), 8)
                    GridInterface.chunkat(grid, localindex(grid, cell_id(c, k))) == j || (bad += 1)
                end
            end
            bad == 0, "$bad cells"
        end
        guarded!(rep, F, "chunk extents are cheap") do
            c = ch[1]; GridInterface.grid_extent(c)
            t = @elapsed for j in sample_indices(rng, length(ch), 16); GridInterface.grid_extent(ch[j]); end
            metric!(rep, "chunk extent μs", round(t / 16 * 1e6; digits=2))
            t / 16 < 1e-3, "$(t/16) s per chunk extent"
        end
        guarded!(rep, F, "each chunk's extent covers its cells") do
            bad = 0
            for c in ch[sample_indices(rng, length(ch), 16)]
                e = GridInterface.grid_extent(c)
                for k in sample_indices(rng, ncells(c), 8)
                    all(p -> extent_contains_point(m, e, p), _cellpts(c, k)) || (bad += 1)
                end
            end
            bad == 0, "$bad cells outside their chunk extent"
        end
    end
end

# ------------------------------------------------------------------ performance (grid side)
function _sweep_centroid(grid, S)
    s = 0.0
    for i in S
        p = cell_centroid(grid, i)
        s += Float64(GI.x(p))
    end
    return s
end
function _sweep_extent(grid, S)
    s = 0
    for i in S
        e = cell_extent(grid, i)
        s += sizeof(e)
    end
    return s
end
function _sweep_identity(grid, S)
    s = 0
    for i in S
        s += localindex(grid, cell_id(grid, i))::Int
    end
    return s
end
_alloc(f, args...) = (f(args...); @allocated f(args...))

function check_grid_performance!(rep, grid, S)
    F = :performance
    for (name, f) in (("centroid", _sweep_centroid), ("extent", _sweep_extent), ("identity", _sweep_identity))
        guarded!(rep, F, "forwarding sweep over $name allocates nothing") do
            a = _alloc(f, grid, S)
            metric!(rep, "sweep $name bytes", a)
            allocation_verdict(a), "$a bytes over $(length(S)) cells"
        end
    end
    guarded!(rep, F, "cell_centroid infers") do
        T = Base.return_types(cell_centroid, Tuple{typeof(grid),Int})
        length(T) == 1 && isconcretetype(only(T)), string(T)
    end
    guarded!(rep, F, "key verbs infer to one concrete type (literal k; a small Union{Nothing, T} for the lookups)") do
        problems = inference_problems(grid, S[1])
        isempty(problems), join(problems, "; ")
    end
    try
        GridInterface.treeify(grid)
    catch e
        return law!(rep, F, "treeify", false, "threw: " * first(sprint(showerror, e), 200))
    end
    t = @elapsed GridInterface.treeify(grid)
    a = _alloc(GridInterface.treeify, grid)
    metric!(rep, "treeify time", t)
    metric!(rep, "treeify bytes", a)
    p = cell_centroid(grid, S[end])
    if GridInterface.has_analytic_location(grid) && has_nonfallback_method(cellat, grid, p)
        guarded!(rep, F, "analytic cellat allocates nothing") do
            a = _alloc(cellat, grid, p)
            metric!(rep, "cellat bytes", a)
            allocation_verdict(a), "$a bytes"
        end
    else
        # a fallback (or a false claim, failed by the location family) is measured, not held
        metric!(rep, "cellat (fallback) bytes", _alloc(cellat, grid, p))
    end
end

# One wrapper per literal `k`, so inference sees the shape a caller's kernel
# has: the grid and the cell arrive as arguments while `k` is written into the
# source. These must be real methods for `return_types` to have something to infer.
_infer_cell_id(g, i) = cell_id(g, i)
_infer_localindex(g, i) = localindex(g, cell_id(g, i))
_infer_centroid(g, i) = cell_centroid(g, i)
_infer_extent(g, i) = cell_extent(g, i)
_infer_area(g, i) = cell_area(g, i)
_infer_boundary(g, i) = cell_boundary(g, i)
_infer_cellat(g, p) = cellat(g, p)
_infer_nb(g, i) = neighbors(g, i)
_infer_nb_1(g, i) = neighbors(g, i, 1)
_infer_nb_2(g, i) = neighbors(g, i, 2)
_infer_rg_1(g, i) = ring(g, i, 1)
_infer_rg_2(g, i) = ring(g, i, 2)
_infer_nb_e(g, i) = neighbors(g, i; connectivity=Edge())

# concrete, or a small union of concrete types (what `Union{Nothing,Int}` splits to)
_inferred_ok(t) = isconcretetype(t) || (t isa Union && all(isconcretetype, Base.uniontypes(t)) && length(Base.uniontypes(t)) <= 3)

"""
    inference_problems(grid, i) -> Vector{String}

Whether the key verbs return a concrete type when `k` is a literal and the
grid and cell index are run-time values (the shape every kernel has): identity,
geometry, point location (a small `Union{Nothing,Int}` is allowed, it splits),
neighbours and rings. A verb that infers a wider union is boxed for every
caller, including the hot one-ring. Reported as one law in the performance
family, listing each verb that does not infer.
"""
function inference_problems(grid, i)
    problems = String[]
    p = cell_centroid(grid, i)
    checks = Any[("cell_id(g, i)", _infer_cell_id, Int), ("localindex(g, cell_id(g, i))", _infer_localindex, Int),
        ("cell_centroid(g, i)", _infer_centroid, Int), ("cell_extent(g, i)", _infer_extent, Int),
        ("cell_area(g, i)", _infer_area, Int), ("cellat(g, p)", _infer_cellat, typeof(p))]
    cellshape(grid) isa SingleRing && push!(checks, ("cell_boundary(g, i)", _infer_boundary, Int))
    if cellshape(grid) isa GridInterface.Polygonal
        append!(checks, Any[("neighbors(g, i)", _infer_nb, Int), ("neighbors(g, i, 1)", _infer_nb_1, Int),
            ("neighbors(g, i, 2)", _infer_nb_2, Int), ("ring(g, i, 1)", _infer_rg_1, Int), ("ring(g, i, 2)", _infer_rg_2, Int),
            ("neighbors(g, i; connectivity = Edge())", _infer_nb_e, Int)])
    end
    for (label, f, A) in checks
        types = Base.return_types(f, Tuple{typeof(grid),A})
        if length(types) != 1
            push!(problems, "$label infers $(length(types)) return types, not one")
        elseif !_inferred_ok(only(types))
            push!(problems, "$label infers $(only(types))")
        end
    end
    return problems
end
