# A collection of satellite scenes as one grid.
#
# Each scene is a `RegularGrid` over its pixel columns and rows, with a transform from pixels to
# points on the sphere. A `SceneCollection` holds the scenes and an R-tree over their outlines,
# and is itself a grid: its cells are the pixels of all scenes. No pixel geometry is stored.
#
#     julia --project=docs -e 'using Pkg; Pkg.instantiate()'
#     julia --project=docs -i docs/examples/scene_collection.jl

using GridInterface
using GridInterface.Geometry, GridInterface.Location, GridInterface.Trees
using GridInterface: STI    # SpatialTreeInterface
using GridInterface.Structured: RegularGrid, facesize, facevertex
using StaticArrays: @SMatrix, SMatrix, SVector
using Extents: Extent
import CoordinateTransformations, Proj
import GeoInterface as GI
import GeometryOps as GO

# ## From pixels to the map

"""
    PixelToMap(matrix)

Map the pixel coordinates `(column, row)` to map coordinates `(x, y)` with a 3×3 projective matrix.

An affine geotransform has the last row `0 0 1`. A camera above flat ground fills all nine entries.
"""
struct PixelToMap <: CoordinateTransformations.Transformation
    matrix::SMatrix{3,3,Float64,9}
end
function (t::PixelToMap)((column, row))
    x, y, w = t.matrix * SVector(column, row, 1)
    return x / w, y / w
end
Base.inv(t::PixelToMap) = PixelToMap(inv(t.matrix))

"""
    scene(pixel_to_map, crs, (columns, rows))

Return the grid of an image, where `pixel_to_map` leads to coordinates of `crs`.

Pixel `i` of the grid is `image[i]` for an image stored as a matrix `image[column, row]`, the order
in which GDAL reads one. Rows may count down from the north or up from the south.
"""
function scene(pixel_to_map::PixelToMap, crs, (columns, rows))
    # A Proj transformation is not safe to call from several tasks at once: build the scenes once per task.
    map_to_lonlat = Proj.Transformation(crs, "EPSG:4326"; always_xy = true)
    transform = GO.UnitSphereFromGeographic() ∘ map_to_lonlat ∘ pixel_to_map
    # `inverse` has this default. Giving it makes the return type inferable.
    return RegularGrid(GO.Spherical(), 0:columns, 0:rows; transform, inverse = inv(transform))
end

# ## Three kinds of scene

"""
    image_scene(geotransform, crs, (columns, rows))

Return the grid of an image with a GDAL geotransform `(x0, dx, rx, y0, ry, dy)`.
"""
image_scene((x0, dx, rx, y0, ry, dy), crs, size) =
    scene(PixelToMap(@SMatrix [dx rx x0; ry dy y0; 0 0 1]), crs, size)

"""
    stac_scene(item, asset)

Return the grid of one asset of a STAC item, from the fields of the projection extension alone.
"""
function stac_scene(item, asset)
    fields = merge(item["properties"], item["assets"][asset])    # an asset overrides its item
    crs = get(() -> "EPSG:$(fields["proj:epsg"])", fields, "proj:code")
    dx, rx, x0, ry, dy, y0 = fields["proj:transform"]            # STAC writes the matrix row by row
    rows, columns = fields["proj:shape"]
    return image_scene((x0, dx, rx, y0, ry, dy), crs, (columns, rows))
end

"""
    camera_scene((x, y, height), crs, (columns, rows); heading, tilt, focal)

Return the grid of a photo taken from `(x, y)` in `crs`, `height` metres above the ground.

`heading` is in degrees clockwise from north, `tilt` in degrees from straight down, and the focal
length `focal` in pixels. The horizon must be outside the photo.
"""
function camera_scene((x, y, height), crs, (columns, rows); heading, tilt, focal)
    # A deliberately simple model: a pinhole without lens distortion, above flat ground.
    right = SVector(cosd(heading), -sind(heading), 0)
    forward = SVector(sind(tilt) * sind(heading), sind(tilt) * cosd(heading), -cosd(tilt))
    down = SVector(-cosd(tilt) * sind(heading), -cosd(tilt) * cosd(heading), -sind(tilt))
    rays = hcat(right, down, focal * forward - columns / 2 * right - rows / 2 * down)
    ray_to_ground = @SMatrix [height 0 -x; 0 height -y; 0 0 -1]  # where a ray meets the ground
    return scene(PixelToMap(ray_to_ground * rays), crs, (columns, rows))
end

# ## The collection

"The outline of a scene as a polygon, through every pixel corner on its border."
function footprint(scene)
    m, n = facesize(scene, 1)
    corners = [[(a, 1) for a in 1:m]; [(m + 1, b) for b in 1:n];
               [(a, n + 1) for a in m+1:-1:2]; [(1, b) for b in n+1:-1:1]]
    return GI.Polygon([GI.LinearRing([facevertex(scene, 1, a, b) for (a, b) in corners])])
end

"""
    SceneCollection(scenes)

The pixels of all `scenes` as one grid, numbered scene after scene. Scenes may overlap.

`cellsat` returns one pixel from each scene that covers the point, also
where the point is on an edge between two pixels.
"""
struct SceneCollection{S,F}
    scenes::Vector{S}
    footprints::F          # the scene outlines as a grid, with their R-tree
    offsets::Vector{Int}   # the pixels of scene s are numbered offsets[s] + 1 to offsets[s + 1]
end
function SceneCollection(scenes)
    outlines = PolygonVectorGrid(GO.Spherical(), footprint.(scenes);
        cellshape = SimpleCells(), tessellation = Overlapping())
    return SceneCollection(scenes, GridAndTree(outlines), cumsum([0; ncells.(scenes)]))
end
Base.show(io::IO, c::SceneCollection) =
    print(io, "SceneCollection(", length(c.scenes), " scenes, ", ncells(c), " pixels)")

"The scene that pixel `i` of the collection is in, and its index there."
function scene_pixel(c::SceneCollection, i)
    s = searchsortedlast(c.offsets, i - 1)
    return s, i - c.offsets[s]
end
"The index in the collection of pixel `k` of scene `s`."
collection_pixel(c::SceneCollection, s, k) = c.offsets[s] + k

# The five required methods, and the declaration that cells may overlap.
GridInterface.isgrid(::SceneCollection) = true
GridInterface.ncells(c::SceneCollection) = last(c.offsets)
GridInterface.best_manifold(c::SceneCollection) = best_manifold(c.footprints)
GridInterface.cellshape(::SceneCollection) = ConvexCells()
function GridInterface.cell_boundary(c::SceneCollection, i::Integer)
    s, k = scene_pixel(c, i)
    return cell_boundary(c.scenes[s], k)
end
GridInterface.tessellation(::SceneCollection) = Overlapping()

# The pixel tree: an R-tree over the scene outlines that ends in the scenes, and below each scene the
# scene's own quadtree. A search computes the quadtree nodes that it visits, so nothing is built.

"A node of the R-tree over the scene outlines. The children of its leaves are the quadtrees of the scenes."
struct SceneTree{C,N}
    collection::C
    node::N
    leaf_capacity::Int
end
STI.isspatialtree(::Type{<:SceneTree}) = true
STI.isleaf(::SceneTree) = false
STI.node_extent(t::SceneTree) = STI.node_extent(t.node)
STI.nchild(t::SceneTree) = STI.isleaf(t.node) ? length(STI.child_indices_extents(t.node)) : STI.nchild(t.node)
function STI.getchild(t::SceneTree)
    (; collection, node, leaf_capacity) = t
    STI.isleaf(node) || return (SceneTree(collection, child, leaf_capacity) for child in STI.getchild(node))
    return (ShiftedTree(treeify(collection.scenes[s], leaf_capacity), collection.offsets[s], extent)
            for (s, extent) in STI.child_indices_extents(node))
end
STI.getchild(t::SceneTree, i::Integer) = first(Iterators.drop(STI.getchild(t), i - 1))
STI.split_weight(t::SceneTree) = sum(s -> ncells(t.collection.scenes[s]), STI.subtree_indices(t.node))

"A quadtree node of a scene, with the scene's offset added to its indices. `extent` is `nothing` below the top."
struct ShiftedTree{T,E}
    tree::T
    offset::Int
    extent::E
end
STI.isspatialtree(::Type{<:ShiftedTree}) = true
STI.node_extent_is_expensive(::Type{<:ShiftedTree{T,Nothing}}) where {T} = STI.node_extent_is_expensive(T)
STI.isleaf(t::ShiftedTree) = STI.isleaf(t.tree)
STI.node_extent(t::ShiftedTree) = t.extent === nothing ? STI.node_extent(t.tree) : t.extent
STI.nchild(t::ShiftedTree) = STI.nchild(t.tree)
STI.getchild(t::ShiftedTree, i::Integer) = ShiftedTree(STI.getchild(t.tree, i), t.offset, nothing)
STI.child_indices_extents(t::ShiftedTree) = ((k + t.offset, e) for (k, e) in STI.child_indices_extents(t.tree))
STI.split_weight(t::ShiftedTree) = STI.split_weight(t.tree)
STI.subtree_indices(t::ShiftedTree) = STI.subtree_indices(t.tree) .+ t.offset
function GridInterface.index_span(t::ShiftedTree)    # lets `subtree` skip nodes
    span = index_span(t.tree)
    return span === nothing ? nothing : span_range(span) .+ t.offset
end

# `query`, `neighbors`, `subtree` and regridding use this tree.
GridInterface.treeify(c::SceneCollection, n::Integer) = SceneTree(c, treeify(c.footprints), Int(n))

# The default `cellsat` and `cellat` would search the quadtrees, whose extents are slow to compute
# under a transform. The inverse transform leads to the pixel directly.
function GridInterface.cellsat(c::SceneCollection, p)
    pixels = Int[]
    for s in query_candidates(c.footprints, GridInterface.SphericalCap(p, 0.0))
        k = cellat(c.scenes[s], p)
        k === nothing || push!(pixels, collection_pixel(c, s, k))
    end
    return pixels
end
function GridInterface.cellat(c::SceneCollection, p)
    pixels = cellsat(c, p)
    return isempty(pixels) ? nothing : first(pixels)
end

# ## Demo: Sentinel-2 tiles on both sides of 12°E, two images and a photo from orbit

# An item as a STAC catalog returns it, without the fields that are not used here.
sentinel_item(id, code, x0, y0) = Dict(
    "type" => "Feature", "id" => id,
    "properties" => Dict{String,Any}("proj:code" => code),
    "assets" => Dict("red" => Dict{String,Any}(
        "proj:shape" => [10980, 10980], "proj:transform" => [10, 0, x0, 0, -10, y0])))
catalog = [
    sentinel_item("32TQT", "EPSG:32632", 699960, 5300040),
    sentinel_item("32UQU", "EPSG:32632", 699960, 5400000),
    sentinel_item("33TUN", "EPSG:32633", 300000, 5300040),
    sentinel_item("33UUP", "EPSG:32633", 300000, 5400000),
]
scenes = [
    stac_scene.(catalog, "red");
    image_scene((690000, 30, 0, 5330000, 0, -30), "EPSG:32632", (1200, 1500));
    image_scene((390000, 14, 5, 5340000, 5, -14), "EPSG:32633", (3000, 2000));    # a rotated image
    camera_scene((390000, 5120000, 400000), "EPSG:32633", (5568, 3712); heading = -10, tilt = 20, focal = 50000);
]
collection = SceneCollection(scenes)
println(collection)

lonlat = GO.UnitSphereFromGeographic()
places = ["Salzburg" => (13.05, 47.80), "Rosenheim" => (12.12, 47.86), "Linz" => (14.29, 48.31)]
for (name, point) in places
    pixels = cellsat(collection, lonlat(point))
    println(name, ", number of scenes: ", length(pixels))
    for i in pixels
        s, k = scene_pixel(collection, i)
        column, row = Tuple(CartesianIndices(facesize(scenes[s], 1))[k])
        println("  scene $s, row $row, column $column (pixel $i)")
    end
end

box = Extent(X = (13.049, 13.051), Y = (47.799, 47.801))
found = query(collection, box)
for s in unique(first.(scene_pixel.(Ref(collection), found)))
    println("the box meets ", count(i -> first(scene_pixel(collection, i)) == s, found), " pixels of scene $s")
end

using GLMakie
fig, ax, plt = poly(collection.footprints; color = eachindex(scenes), colormap = (:tab10, 0.3),
    colorrange = (1, 10), strokewidth = 1, axis = (; xlabel = "longitude", ylabel = "latitude"))
scatter!(ax, last.(places); color = :black)
text!(ax, last.(places); text = first.(places), align = (:right, :bottom), offset = (-6, 6))
fig
