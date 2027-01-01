# --- point extents ----------------------------------------------------------
_point_extent(::Planar, p) = (q = _xy(p); Extents.Extent(X=(q[1], q[1]), Y=(q[2], q[2])))
_point_extent(::Spherical, p) = SphericalCap(_usp(_v(p)), 0.0)
GridInterface.fallback_point_extent(m::Manifold, p) = _point_extent(m, p)

# --- R-tree fallback --------------------------------------------------------
_box(::Planar, e::Extents.Extent) = e
_box(m::Spherical, e) = convert(Extents.Extent, check_extent(m, e))

# The box the R-tree packs for cell i. On the sphere a cell with geodesic edges is its
# polygon, so the box is the polygon's as a region: its arcs' bulge and any pole it encloses.
# That box lies inside the box of any cap around the cell, and a sweep meets fewer candidates.
# A cell with curved edges is more than its polygon, so its box is its `cell_extent`'s.
_leafbox(m, grid, i) = _box(m, cell_extent(grid, i))
_leafbox(m::Spherical, grid, i) = _leafbox(m, GridInterface.edgekind(grid), grid, i)
_leafbox(m::Spherical, ::GridInterface.EdgeKind, grid, i) = _box(m, cell_extent(grid, i))
function _leafbox(m::Spherical, ::GridInterface.GeodesicEdges, grid, i)
    geom = cell_geometry(grid, i)
    check_point(m, _firstpoint(GI.trait(geom), geom))
    box = _arcs_box(GI.trait(geom), geom)
    return box === nothing ? Extents.extent(m, geom) : box
end
_firstpoint(::GI.PolygonTrait, geom) = GI.getpoint(GI.getexterior(geom), 1)
_firstpoint(::GI.AbstractGeometryTrait, geom) = first(GI.getpoint(geom))

# The box of a polygon's arcs, where that is the polygon's box: one counter-clockwise ring
# whose points lie within 90° of their mean, with no coordinate axis inside that cap. Such a
# region holds no axis point, so its box is its boundary's. It is the box GeometryOps returns
# for the polygon, without the ring GeometryOps copies. `nothing` for any other geometry.
_arcs_box(::GI.AbstractGeometryTrait, geom) = nothing
function _arcs_box(::GI.PolygonTrait, geom)
    GI.nhole(geom) == 0 || return nothing
    ring = GI.getexterior(geom)
    n = GI.npoint(ring) - 1
    (n >= 3 && GI.getpoint(ring, 1) isa UnitSphericalPoint{Float64}) || return nothing
    GI.getpoint(ring, 1) == GI.getpoint(ring, n + 1) || return nothing
    mass = _v(GI.getpoint(ring, 1))
    for k in 2:n
        mass = _add(mass, _v(GI.getpoint(ring, k)))
    end
    len = _norm(mass)
    len > 1e-6 * n || return nothing
    c = _scale(mass, inv(len))
    costheta = 1.0
    for k in 1:n
        costheta = min(costheta, _dot(_v(GI.getpoint(ring, k)), c))
    end
    (costheta > 1e-6 && max(abs(c[1]), abs(c[2]), abs(c[3])) < costheta - 1e-9) || return nothing
    a = GI.getpoint(ring, 1)
    b = GI.getpoint(ring, 2)
    box = GO.UnitSpherical.spherical_arc_extent(a, b)
    turn = _dot(_cross(_v(a), _v(b)), c)
    for k in 2:n
        a = b
        b = GI.getpoint(ring, k + 1)
        box = Extents.union(box, GO.UnitSpherical.spherical_arc_extent(a, b))
        turn += _dot(_cross(_v(a), _v(b)), c)
    end
    # twice the ring's signed area as seen from its mean: positive for a counter-clockwise ring
    return turn > 1e-12 ? box : nothing
end

# The R-tree's node capacity is its fan-out too, so a one-cell leaf (the
# `ForQueries` capacity) becomes the smallest fan-out it accepts.
function _rtree(m, grid, cells, n)
    isempty(cells) && throw(ArgumentError("cannot build a tree over no cells"))
    exts = [_leafbox(m, grid, i) for i in cells]
    return FlexibleRTrees.RTree(FlexibleRTrees.STR(), Base.OneTo(ncells(grid));
        extents=exts, indices=collect(Int, cells), nodecapacity=max(Int(n), 2))
end
GridInterface.fallback_treeify(m::Manifold, grid, n) = _rtree(m, grid, 1:ncells(grid), n)
GridInterface.fallback_subtree(m::Manifold, grid, cells, n) = _rtree(m, grid, cells, n)
# `split_weight` and `subtree_indices` of the R-tree are GeometryOps' own methods.

# The tree a per-call fallback descends: the finest one the grid has in O(1),
# or the stored tree of a GridAndTree. No cache: a caller who locates or
# queries repeatedly wraps the grid once.
_query_tree(grid) = treeify(grid; leaf_capacity=ForQueries())

# --- point location (function barriers around the tree) ----------------------
GridInterface.fallback_cellat(m::Manifold, grid, p) = _cellat_in(m, grid, _query_tree(grid), p)
function _cellat_in(m, grid, tree, p)
    q = _point_extent(m, p)
    best = Ref(typemax(Int))
    STI.depth_first_search(e -> _ext_intersects(e, q), tree) do i
        if i < best[] && GridInterface.cell_contains(grid, i, p)
            best[] = i
        end
        nothing
    end
    return best[] == typemax(Int) ? nothing : best[]
end
GridInterface.fallback_cellsat(m::Manifold, grid, p) = _cellsat_in(m, grid, _query_tree(grid), p)
function _cellsat_in(m, grid, tree, p)
    q = _point_extent(m, p)
    out = Int[]
    STI.depth_first_search(e -> _ext_intersects(e, q), tree) do i
        GridInterface.cell_contains(grid, i, p) && push!(out, i)
        nothing
    end
    return sort!(out)
end
