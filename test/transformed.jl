# A `RegularGrid` whose axes are not coordinates on its manifold: map projections, a rotated pole, an affine map.
using Random
import CoordinateTransformations as CT
using StaticArrays: SMatrix, SVector

const EARTH = 6378137.0
mercator_lonlat((x, y)) = (rad2deg(x / EARTH), 90 - 2atand(exp(-y / EARTH)))
lonlat_mercator((lon, lat)) = (EARTH * deg2rad(lon), EARTH * log(tand(45 + lat / 2)))
# polar stereographic about the north pole, in units of the radius
stereo_lonlat((x, y)) = (atand(x, -y), 90 - 2atand(hypot(x, y) / 2))
lonlat_stereo((lon, lat)) = (r = 2tand(45 - lat / 2); (r * sind(lon), -r * cosd(lon)))
# longitude and latitude about a pole at 30°W, 50°N
struct RotatedPole <: CT.Transformation end
struct UnrotatedPole <: CT.Transformation end
Base.inv(::RotatedPole) = UnrotatedPole()
Base.inv(::UnrotatedPole) = RotatedPole()
_turned(x, z, a) = (x * cosd(a) + z * sind(a), z * cosd(a) - x * sind(a))
function (::RotatedPole)((rlon, rlat))
    x, z = _turned(cosd(rlat) * cosd(rlon), sind(rlat), 40)
    y = cosd(rlat) * sind(rlon)
    return atand(y, x) - 30, atand(z, hypot(x, y))
end
function (::UnrotatedPole)((lon, lat))
    x, z = _turned(cosd(lat) * cosd(lon + 30), sind(lat), -40)
    y = cosd(lat) * sind(lon + 30)
    return atand(y, x), atand(z, hypot(x, y))
end

@testset "RegularGrid with a transform" begin
    sphere, plane = GOC.Spherical(radius=1.0), GOC.Planar()
    usp, geo = GO.UnitSphereFromGeographic(), GO.UnitSpherical.GeographicFromUnitSphere()
    half = EARTH * pi
    mercator(x, y; kw...) = RegularGrid(sphere, x, y; transform=usp ∘ mercator_lonlat, inverse=lonlat_mercator ∘ geo, kw...)
    stereo(r, n; kw...) = RegularGrid(sphere, range(-r, r; length=n + 1), range(-r, r; length=n + 1);
        transform=usp ∘ stereo_lonlat, inverse=lonlat_stereo ∘ geo, kw...)
    affine = CT.AffineMap(SMatrix{2,2}(2.0, 1.0, -1.0, 3.0), SVector(5.0, -2.0))

    world = mercator(range(-half, half; length=33), range(-half, half; length=33))
    grids = (
        "web Mercator" => world,
        "web Mercator across the antimeridian" => mercator(range(0.8half, 1.3half; length=17), range(-0.2half, 0.3half; length=18);
            inverse=p -> ((x, y) = lonlat_mercator(geo(p)); (x < 0 ? x + 2half : x, y))),
        "polar stereographic" => stereo(1.0, 20),
        "polar stereographic into the south" => stereo(4.0, 20),
        "rotated pole" => RegularGrid(sphere, -24.0:2.0:30.0, -20.0:2.0:22.0; transform=usp ∘ RotatedPole()),
        "rotated pole, global" => RegularGrid(sphere, 0.0:15.0:360.0, -90.0:15.0:90.0; transform=usp ∘ RotatedPole()),
        "affine on the plane" => RegularGrid(plane, 0.0:0.5:6.0, [0.0, 1.0, 1.5, 4.0]; transform=affine),
        "projected on the plane" => RegularGrid(plane, range(-1.0, 1.0; length=13), range(-1.5, -0.5; length=9);
            transform=((x, y),) -> (-y * sin(x), y * cos(x)), inverse=((X, Y),) -> (atan(X, -Y), -hypot(X, Y))),
        "without an inverse" => stereo(1.0, 8; inverse=nothing),
    )
    for (name, g) in grids
        test_grid(g; name)
        test_grid(GridAndFaceMatrices(g); name="$name, stored vertices")
    end
    named = Dict(grids)

    @testset "seams" begin
        flags(g) = (g.periodic, g.collapsed, isglobal(g))
        @test flags(world) == ((true, false), (false, false), false)
        @test flags(named["rotated pole, global"]) == ((true, false), (true, true), true)
        @test flags(named["polar stereographic"]) == ((false, false), (false, false), false)
        @test flags(mercator(range(-half, half; length=5), range(-half, half; length=5); periodic=(false, false))) == ((false, false), (false, false), false)
        @test 32 in neighbors(world, 1) && 33 in neighbors(world, 1)
        @test Structured.faceperiod(world, 1) == (2half, nothing)
    end

    # every block's cap holds the cells of the block, the border and the inside
    @testset "block extents: $name" for (name, g) in grids
        rng = Xoshiro(3)
        ni, nj = Structured.facesize(g, 1)
        stored = GridAndFaceMatrices(g)
        holds(e::SphericalCap, p) = GO.UnitSpherical.spherical_distance(e.point, p) <= e.radius
        holds(e, p) = e.X[1] <= p[1] <= e.X[2] && e.Y[1] <= p[2] <= e.Y[2]
        for n in 1:300
            i, j = rand(rng, 1:ni), rand(rng, 1:nj)
            ir, jr = n == 1 ? (1:ni, 1:nj) : (i:rand(rng, i:ni), j:rand(rng, j:nj))
            e = Structured.blockextent(g, 1, ir, jr)
            @test all(holds(e, Structured.facevertex(g, 1, a, b)) for a in first(ir):last(ir)+1, b in first(jr):last(jr)+1)
            @test e === Structured.blockextent(stored, 1, ir, jr)
        end
    end
    @test Structured.blockextent(named["polar stereographic into the south"], 1, 1:20, 1:20).radius > pi
    @test Structured.blockextent(named["polar stereographic"], 1, 1:20, 1:20).radius < 1.4

    # the cells `cellat` finds are those a scan of every cell finds, on and off the grid
    @testset "cellat against a scan: $name" for (name, g) in grids
        rng = Xoshiro(4)
        e = best_manifold(g) isa GOC.Planar ? GridInterface.grid_extent(g) : nothing
        wrong = 0
        for n in 1:1500
            if e === nothing
                k = rand(rng, 1:ncells(g)); cs = cell_corners(g, k)
                # anywhere, near a side of a cell, and on a vertex
                p = n % 3 == 0 ? rand(rng, UnitSphericalPoint{Float64}) : n % 3 == 1 ? cs[1] :
                    _usp(((cs[1] + cs[2]) / 2 + 1e-3 * (rand(rng) - 0.5) * rand(rng, UnitSphericalPoint{Float64}))...)
            else
                p = (e.X[1] - 1 + rand(rng) * (e.X[2] - e.X[1] + 2), e.Y[1] - 1 + rand(rng) * (e.Y[2] - e.Y[1] + 2))
            end
            inside = filter(k -> cell_contains(g, k, p), 1:ncells(g))
            k = cellat(g, p)
            wrong += k === nothing ? !isempty(inside) : !(k in inside)
        end
        @test wrong == 0
    end

    @testset "the inverse" begin
        @test has_analytic_location(named["rotated pole"]) && named["rotated pole"].inverse === UnrotatedPole() ∘ geo
        @test named["affine on the plane"].inverse ≈ inv(affine)
        plain = RegularGrid(sphere, -1.0:0.25:1.0, -1.0:0.25:1.0; transform=usp ∘ stereo_lonlat)
        @test plain.inverse === nothing && !has_analytic_location(plain)
        @test cellat(plain, usp((20.0, 70.0))) == cellat(stereo(1.0, 8), usp((20.0, 70.0))) !== nothing
        @test cellat(plain, usp((20.0, -70.0))) === nothing
        @test_throws "no `inverse`" Structured.facecoords(plain, 1, usp((20.0, 70.0)))
        # an axis from 0 to 360 and an inverse that returns -180 to 180, on a grid that does not close on itself
        @test_throws "in the range of the axes" RegularGrid(sphere, 100.0:10.0:260.0, 0.0:10.0:50.0; transform=usp ∘ RotatedPole())
        @test_throws "no `transform`" RegularGrid(0:3, 0:3; inverse=lonlat_mercator)
        @test_throws "mirrors" RegularGrid(0:3, 0:3; transform=((x, y),) -> (x, -y))
        # `transform` leads to the manifold, and longitude and latitude are not on it
        @test_throws "UnitSphereFromGeographic() ∘ transform" RegularGrid(sphere, 0:3, 0:3; transform=p -> p .* 2)
        @test_throws "on the plane" RegularGrid(plane, 0:3, 0:3; transform=usp)
        degrees = RegularGrid(sphere, 0.0:3.0, 0.0:3.0; transform=usp)
        @test degrees.inverse === geo && cellat(degrees, usp((1.5, 2.5))) == 8
        @test @inferred(RegularGrid(sphere, 0.0:3.0, 0.0:3.0; transform=usp ∘ RotatedPole())) isa RegularGrid
    end

    # the axes still ascend, and no limit in degrees holds for them
    @testset "axes" begin
        @test_throws "must ascend" mercator(range(half, -half; length=5), range(-half, half; length=5))
        @test_throws "must ascend" RegularGrid(plane, [0.0, NaN, 2.0], 0.0:3.0; transform=affine)
        @test_throws "cell edges" RegularGrid(plane, [0.0], 0.0:3.0; transform=affine)
        # hundredths of a degree: a column of 1000, and 4000 in all
        hundredths = RegularGrid(sphere, 0.0:1000.0:4000.0, 0.0:1000.0:3000.0; transform=usp ∘ (p -> p ./ 100), inverse=(p -> p .* 100) ∘ geo)
        @test cellat(hundredths, usp((25.0, 15.0))) == cellat(RegularGrid(sphere, 0.0:10.0:40.0, 0.0:10.0:30.0), usp((25.0, 15.0))) == 7
        # the columns past a full turn lie over the first ones, which the inverse shows
        @test_throws "in the range of the axes" RegularGrid(sphere, 0.0:1000.0:38000.0, 0.0:1000.0:3000.0; transform=usp ∘ (p -> p ./ 100), inverse=(p -> p .* 100) ∘ geo)
    end

    # the identity is no transform
    @test RegularGrid(sphere, 0:3, 0:3; transform=identity) === RegularGrid(sphere, 0:3, 0:3)
    @test sizeof(RegularGrid(0:3, 0:3)) == sizeof((0:3, 0:3, (true, true), (true, true), true))
    @test !STI.node_extent_is_expensive(treeify(RegularGrid(0:3, 0:3))) && STI.node_extent_is_expensive(treeify(named["affine on the plane"]))
    @test GridInterface.has_expensive_cell_geometry(named["affine on the plane"])
    @test occursin("RotatedPole", sprint(show, MIME"text/plain"(), named["rotated pole"]))
    @test_noalloc cellat(world, usp((10.0, 20.0)))
    @test_noalloc cell_extent(world, 40)

    # an array whose lookups are in another CRS, stored from the north
    lookup = range(-half, half; length=33)
    centres = (lookup[1:end-1] .+ lookup[2:end]) ./ 2
    g = gridify((DD.Y(reverse(centres)), DD.X(centres)); transform=usp ∘ mercator_lonlat, inverse=lonlat_mercator ∘ geo)
    test_grid(g; name="gridify with a transform")
    i, j = Tuple(CartesianIndices((32, 32))[cellat(g, usp((10.0, 20.0)))])
    @test (j - 1) * 32 + i != cellat(world, usp((10.0, 20.0))) == j + (32 - i) * 32
end
