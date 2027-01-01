# The extent of every block of a spherical `RegularGrid` covers the block's cells: all their
# vertices and the points along their geodesic edges, which bulge poleward of the parallels.
using Random

@testset "spherical RegularGrid: a block's cap covers its cells" begin
    # slack for the rounding of the sample points
    covers(cap, p, slack=1e-15) = GO.UnitSpherical.spherical_distance(UnitSphericalPoint(Float64.(Tuple(cap.point))...), p) <= cap.radius + slack
    f64(p) = UnitSphericalPoint(Float64.(Tuple(p))...)
    function between(p, q, t)
        x, y, z = (1 - t) .* Tuple(p) .+ t .* Tuple(q)
        return _usp(x, y, z)
    end
    # the vertices of the block, and points along the south and north edges of its cells
    function uncovered(g, cap, ir, jr)
        n = 0
        # the cap of a single small cell on Float32 axes holds its corners to the rounding of Float32
        slack = length(ir) == length(jr) == 1 ? 8rounding(g) : 1e-15
        for b in first(jr):last(jr)+1, a in first(ir):last(ir)+1
            p = f64(Structured.facevertex(g, 1, a, b))
            n += !covers(cap, p, slack)
            a > last(ir) && continue
            q = f64(Structured.facevertex(g, 1, a + 1, b))
            p == -q && continue
            n += count(t -> !covers(cap, between(p, q, t), slack), (0.25, 0.5, 0.75))
        end
        return n
    end
    rounding(g) = Float64(max(eps(eltype(g.x)), eps(eltype(g.y))))
    subrange(rng, n) = (a = rand(rng, 1:n); a:min(n, a + rand(rng, (0, 1, 3, n ÷ 4, n ÷ 2, n))))

    rng = Xoshiro(20)
    sphere(x, y) = RegularGrid(GOC.Spherical(), x, y)
    uneven(rng, lo, hi, n) = (v = sort!(lo .+ (hi - lo) .* rand(rng, n + 1)); v[1] = lo; v[end] = hi; v)
    grids = (
        "global" => sphere(range(-180.0, 180.0; length=73), range(-90.0, 90.0; length=37)),
        "global, uneven axes" => sphere(uneven(rng, -180.0, 180.0, 50), uneven(rng, -90.0, 90.0, 40)),
        "across the antimeridian" => sphere(range(100.0, 260.0; length=65), range(-80.0, 85.0; length=34)),
        "around the sphere from 170" => sphere(range(170.0, 530.0; length=61), range(-90.0, 90.0; length=31)),
        "three wide columns" => sphere([-180.0, -60.0, 60.0, 180.0], range(-90.0, 90.0; length=13)),
        "a column wider than 180" => sphere([0.0, 200.0, 360.0], range(-90.0, 90.0; length=13)),
        "north polar cap" => sphere(range(0.0, 360.0; length=91), range(60.0, 90.0; length=31)),
        "small cells at a pole" => sphere(range(0.0, 360.0; length=41), range(-90.0, -89.999; length=21)),
        "small cells" => sphere(range(179.999, 180.001; length=41), range(45.0, 45.002; length=41)),
        "Float32 axes" => sphere(collect(range(-180.0f0, 180.0f0; length=73)), collect(range(-90.0f0, 90.0f0; length=37))),
        "small cells, Float32 axes" => sphere(Float32.(10 .+ (0:40) .* 1e-3), Float32.(50 .+ (0:40) .* 1e-3)),
        "small cells, one Float32 axis" => sphere(Float32.(10 .+ (0:40) .* 1e-3), 50 .+ (0:40) .* 1e-3),
        "rows past the poles" => sphere(range(-180.0, 180.0; length=37), range(-95.0, 95.0; length=20)),
    )
    @testset "$name" for (name, g) in grids
        ni, nj = Structured.facesize(g, 1)
        stored = GridAndFaceMatrices(g)
        blocks = [(subrange(rng, ni), subrange(rng, nj)) for _ in 1:400]
        append!(blocks, [(1:ni, 1:nj), (1:ni, 1:1), (1:ni, nj:nj), (1:1, 1:nj), (1:ni, 1:nj÷2), (1:ni, nj÷2+1:nj), (1:ni÷2+1, nj:nj)])
        for _ in 1:50       # blocks on a pole row
            push!(blocks, (subrange(rng, ni), 1:rand(rng, 1:nj)), (subrange(rng, ni), rand(rng, 1:nj):nj))
        end
        caps = [Structured.blockextent(g, 1, ir, jr) for (ir, jr) in blocks]
        @test sum(uncovered(g, cap, ir, jr) for (cap, (ir, jr)) in zip(caps, blocks)) == 0
        # no wider than the cap the vertices on the block's border give, which leaves out the
        # parallels inside a column wider than 180
        name == "a column wider than 180" || @test all(cap.radius <= Structured.structured_blockextent(g, 1, ir, jr).radius * (1 + 1e-4) + 32rounding(g)
                  for (cap, (ir, jr)) in zip(caps, blocks))
        @test all(caps[q] === Structured.blockextent(stored, 1, blocks[q]...) for q in eachindex(caps))
    end

    # around a pole the cap is the polar cap
    g = last(first(grids))
    cap = Structured.blockextent(g, 1, 1:72, 35:36)
    @test cap.point == UnitSphericalPoint(0.0, 0.0, 1.0)
    @test cap.radius ≈ deg2rad(10) rtol = 2e-4
    # the tree finds every cell with a corner in a cap, and only cells whose own extent meets it
    tree = treeify(g)
    extents = [cell_extent(g, k) for k in 1:ncells(g)]
    for _ in 1:200
        c = SphericalCap(rand(rng, UnitSphericalPoint{Float64}), 0.3rand(rng))
        hits(e) = GO.UnitSpherical._intersects(c, e)
        found = STI.query(tree, hits)
        @test allunique(found) && all(k -> hits(extents[k]), found)
        @test filter(k -> any(p -> covers(c, p), cell_corners(g, k)), 1:ncells(g)) ⊆ found
    end
end

# A point far enough inside its lon/lat cell is located without the polygon test. The answer
# is the one the polygon test gives, also near and on the sides and corners of the cells.
@testset "spherical RegularGrid: cellat agrees with the polygon test" begin
    function tested(g, p)
        i, j = Structured.facelocalindex(g, 1, Structured.facecoords(g, 1, p)...)
        return Structured._repair(best_manifold(g), g, 1, i, j, p)
    end
    usp = GO.UnitSphereFromGeographic()
    rng = Xoshiro(21)
    x = sort!([-180; 180; 360 .* rand(rng, 30) .- 180]); y = sort!([-90; 90; 180 .* rand(rng, 30) .- 90])
    for (x, y) in ((range(-180.0, 180.0; length=4), range(-90.0, 90.0; length=7)), (range(-180.0, 180.0; length=37), range(-90.0, 90.0; length=19)),
                   (range(-180.0, 180.0; length=4321), range(-90.0, 90.0; length=2161)), (x, y),
                   (range(0.0f0, 360.0f0; length=361), range(-90.0f0, 90.0f0; length=181)))
        g = RegularGrid(GOC.Spherical(), x, y)
        differ = 0; skipped = 0
        for n in 1:40_000
            p = if isodd(n)
                rand(rng, UnitSphericalPoint{Float64})
            else            # a lattice point, a point on a side, or one a little off either
                i, j = rand(rng, 1:length(x)-1), rand(rng, 1:length(y)-1)
                s, t = rand(rng, (0.0, 1.0, rand(rng))), rand(rng, (0.0, 1.0, rand(rng)))
                off() = rand(rng, (0.0, 1e-15, 1e-12, 1e-9, 1e-6, 1e-4, 1e-3, 1.1e-3, 1e-2)) * rand(rng, (-1, 1))
                usp((x[i] + (s + off()) * (x[i+1] - x[i]), clamp(y[j] + (t + off()) * (y[j+1] - y[j]), -90, 90)))
            end
            differ += cellat(g, p) != tested(g, p)
            xy = Structured.facecoords(g, 1, p)
            skipped += Structured._isdeepinside(g, 1, Structured.facelocalindex(g, 1, xy...)..., xy, p)
        end
        @test differ == 0
        @test (skipped > 0) == (eltype(x) === Float64 && length(x) > 4)     # not for columns 120 wide
    end
end
