# A `RegularGrid` whose axes ascend or descend, plain and with a transform that keeps or mirrors the
# orientation, on both manifolds. Needs DimensionalData as `DD`.
using Random
import CoordinateTransformations as CT
using StaticArrays: SMatrix, SVector

@testset "axis directions of a RegularGrid" begin
    sphere, plane = GOC.Spherical(radius=1.0), GOC.Planar()
    usp, geo = GO.UnitSphereFromGeographic(), GO.UnitSpherical.GeographicFromUnitSphere()
    affine(m...) = CT.AffineMap(SMatrix{2,2}(m...), SVector(5.0, -2.0))
    # degrees from pixels, with rows from the south or from the north
    south_up, north_up = usp ∘ affine(2.0, 0.1, -0.1, 2.0), usp ∘ affine(2.0, -0.1, -0.1, -2.0)
    uneven = [0.0, 1.0, 1.5, 4.0, 5.0, 7.0]
    cases = (
        ("plane", plane, 0.0:0.5:4.0, uneven, (;)),
        ("plane, integer edges", plane, 0:8, [0, 1, 3, 4, 6, 7], (;)),
        ("plane, a transform", plane, 0.0:0.5:4.0, uneven, (; transform=affine(2.0, 1.0, -1.0, 3.0))),
        ("plane, a mirroring transform", plane, 0.0:0.5:4.0, uneven, (; transform=affine(2.0, 1.0, 1.0, -3.0))),
        ("sphere, regional", sphere, 10.0:5.0:50.0, [30.0, 35.0, 45.0, 50.0, 52.0, 60.0], (;)),
        ("sphere, to the south pole", sphere, 10.0:5.0:50.0, -90.0:10.0:-40.0, (;)),
        ("sphere, global", sphere, -180.0:30.0:180.0, -90.0:30.0:90.0, (;)),
        ("sphere, a transform", sphere, 0:8, 0:5, (; transform=south_up)),
        ("sphere, a mirroring transform", sphere, 0:8, 0:5, (; transform=north_up)),
        ("sphere, a mirroring transform without an inverse", sphere, 0:8, 0:5, (; transform=north_up, inverse=nothing)),
        ("sphere, global, a transform", sphere, -180.0:30.0:180.0, -90.0:30.0:90.0, (; transform=usp)),
        ("sphere, global, a mirroring transform", sphere, -180.0:30.0:180.0, -90.0:30.0:90.0, (; transform=usp ∘ CT.LinearMap(SMatrix{2,2}(1.0, 0.0, 0.0, -1.0)))),
    )
    edgeset(g, i) = Set(Tuple(round.(Tuple(p); digits=9)) .+ 0.0 for p in cell_boundary(g, i))
    for (name, m, x, y, kw) in cases
        base = RegularGrid(m, x, y; kw...)
        nx, ny = length(x) - 1, length(y) - 1
        indices = reshape(1:nx*ny, nx, ny)
        rng = Xoshiro(5)
        for (xrev, yrev) in ((false, false), (true, false), (false, true), (true, true))
            turn(v, rev) = rev ? reverse(v) : v
            g = RegularGrid(m, turn(x, xrev), turn(y, yrev); kw...)
            label = "$name, x $(xrev ? "descends" : "ascends"), y $(yrev ? "descends" : "ascends")"
            @testset "$label" begin
                test_grid(g; name=label)
                test_grid(GridAndFaceMatrices(g); name="$label, stored vertices")
                # cell i is the cell of image[i]
                same = vec(indices[turn(1:nx, xrev), turn(1:ny, yrev)])
                @test all(i -> edgeset(g, i) == edgeset(base, same[i]), 1:nx*ny)
                transform = get(kw, :transform, m isa GOC.Planar ? identity : usp)
                @test all(CartesianIndices((nx, ny))) do c
                    corners = [transform((g.x[a], g.y[b])) for a in c[1]:c[1]+1, b in c[2]:c[2]+1]
                    edgeset(g, LinearIndices((nx, ny))[c]) == Set(Tuple(round.(Tuple(p); digits=9)) .+ 0.0 for p in corners)
                end
                @test isglobal(g) == isglobal(base)
                @test all(i -> cell_area(g, i) > 0 && cell_area(g, i) ≈ cell_area(base, same[i]), 1:nx*ny)
                @test all(i -> cell_contains(g, i, cell_centroid(g, i)) && cellat(g, cell_centroid(g, i)) == i, 1:nx*ny)
                # the same cell for a point anywhere, whatever the directions
                @test all(1:500) do _
                    c = cell_centroid(base, rand(rng, 1:nx*ny)); d = 0.2 .* (rand(rng, 3) .- 0.5)
                    p = m isa GOC.Planar ? (c[1] + 9d[1], c[2] + 9d[2]) : _usp(c[1] + d[1], c[2] + d[2], c[3] + d[3])
                    i, j = cellat(g, p), cellat(base, p)
                    i === nothing ? j === nothing : j !== nothing && same[i] == j
                end
                @test all(i -> Set(same[neighbors(g, i)]) == Set(neighbors(base, same[i])), 1:nx*ny)
            end
        end
    end
    # one type for either direction of an axis, of every kind of vector, and no copy of an axis that ascends
    for v in (0.0:3.0, collect(0.0:3.0), LinRange(0, 3, 4), 0:1:3, 0:3, view(collect(0.0:6.0), 1:4)), w in (v, reverse(v)), mirror in (false, true)
        g = @inferred RegularGrid(plane, w, w; transform=affine(1.0, 0.0, 0.0, mirror ? -1.0 : 1.0))
        @test g.x === w && g.y === w && issorted(Structured.faceaxes(g, 1)[1]) && issorted(Structured.faceaxes(g, 1)[2])
        @test @inferred(RegularGrid(plane, w, w)) isa RegularGrid
    end
    edges = collect(0.0:3.0)
    @test Structured.faceaxes(RegularGrid(plane, edges, edges), 1) === (edges, edges)
    down = RegularGrid(sphere, -180.0:1.0:180.0, 90.0:-1.0:-90.0)
    @test_noalloc cellat(down, usp((10.5, 20.5)))
    @test_noalloc cell_extent(down, 40_000)
    @test cellat(down, usp((-179.5, 89.5))) == 1 && down.y === 90.0:-1.0:-90.0

    # gridify: both orders of the dimensions, both directions of each lookup, and a mirroring transform
    for (manifold, kw) in ((plane, (;)), (sphere, (;)), (sphere, (; transform=north_up)), (plane, (; transform=affine(2.0, 1.0, 1.0, -3.0)))),
        xs in (0.5:7.5, 7.5:-1:0.5), ys in (0.5:4.5, 4.5:-1:0.5), dims in ((DD.X(xs), DD.Y(ys)), (DD.Y(ys), DD.X(xs)))
        g = gridify(dims; manifold, kw...)
        test_grid(g; name="gridify, X $xs, Y $ys")
        transform = get(kw, :transform, manifold isa GOC.Planar ? identity : usp)
        array = DD.DimArray(reshape(1:40, length.(dims)), dims)
        @test all(x -> all(y -> cellat(g, transform((x, y))) == array[DD.X(DD.At(x)), DD.Y(DD.At(y))], ys), xs)
    end
end
