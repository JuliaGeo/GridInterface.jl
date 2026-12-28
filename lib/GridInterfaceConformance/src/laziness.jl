# ------------------------------------------------------------------ laziness
"""
    check_laziness(small, large; name, measure_trees = true) -> ConformanceReport

The laziness law on two sizes of the same grid type (two resolutions of a
raster, of a cube sphere): no verb's bytes scale with `ncells` between
them, and no verb retains state across sizes. Each verb is called on `small`,
then `large`, then `small` again: the two small answers are equal, the second
small call allocates no more than the first, and the large call allocates no
more than a constant over the small one. Point location on a grid without an
analytic `cellat` is measured through `GridAndTree` (the caller's tree);
geometric neighbours are reported, not measured (they build a tree per call).
A grid whose own tree is O(ncells) to build by design passes
`measure_trees = false`: its tree verbs are then reported, not measured.
"""
function check_laziness(small, large; name::AbstractString="$(nameof(typeof(small))) × 2", quiet::Bool=true,
        measure_trees::Bool=true)
    rep = ConformanceReport(String(name))
    check_laziness!(rep, small, large; measure_trees)
    quiet || print_report(rep)
    return rep
end

_treekey(t) = (typeof(t), GridInterface.split_weight(t))
# a middle index: the last one is a polar cell on lon/lat grids, whose
# neighbourhood is legitimately proportional to the resolution
_mid(g) = (ncells(g) + 1) ÷ 2
_midpt(g) = cell_centroid(g, _mid(g))

function check_laziness!(rep, small, large; measure_trees::Bool=true)
    F = :performance
    typeof(small) === typeof(large) || return info!(rep, F, "laziness law", "needs two sizes of one grid type, got $(typeof(small)) and $(typeof(large))")
    ncells(small) < ncells(large) || return info!(rep, F, "laziness law", "the second grid is not larger")
    metric!(rep, "laziness sizes", "$(ncells(small)) / $(ncells(large))")
    verbs = Pair{String,Any}[
        "cell_id" => g -> cell_id(g, _mid(g)),
        "localindex ∘ cell_id" => g -> localindex(g, cell_id(g, _mid(g))),
        "cell_centroid" => g -> cell_centroid(g, _mid(g)),
        "cell_extent" => g -> cell_extent(g, _mid(g)),
        "cell_area" => g -> cell_area(g, _mid(g)),
        "cell_boundary" => g -> collect(_cellpts(g, _mid(g))),
        "chunks" => g -> (c = GridInterface.chunks(g); c === nothing ? nothing : length(c)),
        "subset" => g -> ncells(GridInterface.subset(g, [1, ncells(g)])),
    ]
    # The R-tree fallback is O(ncells) by contract, and so is a tree the caller
    # declares O(ncells) to build (`measure_trees = false`); a grid with its own
    # O(1) tree is measured.
    fb = fallback_verbs(small)
    if :treeify in fb
        info!(rep, F, "laziness: treeify", "the R-tree fallback is O(ncells) to build: wrap once in GridAndTree; not measured")
    elseif !measure_trees
        info!(rep, F, "laziness: treeify", "the grid's tree is O(ncells) to build by design (measure_trees = false); not measured")
    else
        push!(verbs, "treeify" => g -> _treekey(treeify(g)),
            "treeify ForSweeps" => g -> _treekey(treeify(g; leaf_capacity=GridInterface.ForSweeps())),
            "treeify ForQueries" => g -> _treekey(treeify(g; leaf_capacity=GridInterface.ForQueries())),
            "grid_extent" => g -> GridInterface.grid_extent(g),
            "subtree" => g -> _treekey(subtree(g, [1, ncells(g)])))
    end
    if :neighbors in fb
        info!(rep, F, "laziness: neighbors", "geometric fallback builds a tree per call; not measured")
    else
        push!(verbs, "neighbors" => g -> collect(neighbors(g, _mid(g))))
    end
    if GridInterface.has_analytic_location(small)
        push!(verbs, "cellat" => g -> cellat(g, _midpt(g)))
    else
        # the caller's tree, built outside the measured call
        ws, wl = GridInterface.GridAndTree(small; leaf_capacity=GridInterface.ForQueries()),
            GridInterface.GridAndTree(large; leaf_capacity=GridInterface.ForQueries())
        push!(verbs, "cellat through GridAndTree" => g -> cellat(g === small ? ws : wl, _midpt(g)))
    end
    for (vname, f) in verbs
        guarded!(rep, F, "laziness: $vname") do
            f(small); f(large)                       # compile
            r1 = f(small); b1 = @allocated f(small)
            bL = @allocated f(large)
            r2 = f(small); b2 = @allocated f(small)
            metric!(rep, "laziness bytes $vname", "$b1 / $bL / $b2")
            ok = r1 == r2 && b2 <= b1 && bL <= 2b1 + 256
            ok, "small $b1 B, large $bL B, small again $b2 B" * (r1 == r2 ? "" : "; answers differ")
        end
    end
end

