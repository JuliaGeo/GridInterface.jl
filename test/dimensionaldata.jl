# `gridify` for DimensionalData arrays and dimensions.
import DimensionalData as DD
using DimensionalData: DimArray, X, Y, Ti, Dim
using DimensionalData.Lookups: Sampled, Cyclic, Categorical, Transformed, Intervals, Points, Start, Center, End,
    Regular, Irregular, Explicit, Unordered

# A lookup type owned by another package, as Rasters' `Projected` is.
struct ForeignLookup{T,O,Sp,Sa} <: DD.Lookups.AbstractSampled{T,O,Sp,Sa}
    data::Vector{T}
    order::O
    span::Sp
    sampling::Sa
end
DD.Lookups.rebuild(l::ForeignLookup; data=l.data, order=l.order, span=l.span, sampling=l.sampling, kw...) =
    ForeignLookup(data, order, span, sampling)
foreign(v) = ForeignLookup(collect(v), DD.Lookups.ForwardOrdered(), Regular(step(v)), Points())

# An array over X and Y, in either order, whose value at each element is that element's (x, y).
coordinates(::typeof(identity), x, y) = DimArray([(a, b) for a in x, b in y], (X(x), Y(y)))
coordinates(::typeof(reverse), x, y) = DimArray([(a, b) for b in y, a in x], (Y(y), X(x)))
# the extent of a cell along each axis, from its corners
xspan(g, i) = extrema(first, cell_boundary(g, i))
yspan(g, i) = extrema(last, cell_boundary(g, i))
const PLANE = GOC.Planar()

@testset "DimensionalData" begin
    @test Base.get_extension(GridInterface, :GridInterfaceDimensionalDataExt) !== nothing
    xs, ys = 10.0:2.0:20.0, -30.0:5.0:-10.0
    layouts = [(order, x, y) for order in (identity, reverse) for x in (xs, reverse(xs)) for y in (ys, reverse(ys))]

    @testset "cell i is the cell of A[i]" for (order, x, y) in layouts
        A = coordinates(order, x, y)
        g = gridify(A; manifold=PLANE)
        @test isgrid(g) && ncells(g) == length(A) && best_manifold(g) === PLANE
        @test all(i -> all(cell_centroid(g, i) .≈ A[i]), 1:length(A))
        @test all(i -> cellat(g, A[i]) == i, 1:length(A))
        @test all(i -> all(xspan(g, i) .≈ A[i][1] .+ (-1, 1)) && all(yspan(g, i) .≈ A[i][2] .+ (-2.5, 2.5)), 1:length(A))
        # neighbours, by the values they index
        for i in 1:length(A)
            near = [j for j in 1:length(A) if j != i && all(abs.(A[j] .- A[i]) .<= (2, 5))]
            @test sort(collect(neighbors(g, i))) == near
        end
        @test leaves(treeify(g)) == 1:length(A)
        @test sort(reduce(vcat, [collect(parentindices(c)) for c in chunks(g, (2, 2))])) == 1:length(A)
        s = gridify(A)
        @test best_manifold(s) === GOC.Spherical()
        @test all(1:length(A)) do i
            lon, lat = GO.UnitSpherical.GeographicFromUnitSphere()(cell_centroid(s, i))
            isapprox(lon, A[i][1]; atol=1e-9) && isapprox(lat, A[i][2]; atol=0.05)
        end
        @test all(i -> cellat(s, GO.UnitSphereFromGeographic()(A[i])) == i, 1:length(A))
        # the dimensions alone give the same grid
        d = gridify(DD.dims(A))
        @test all(i -> cell_boundary(d, i) == cell_boundary(s, i), 1:length(A))
    end

    @testset "global grids" for order in (identity, reverse), lat in (-85.0:10.0:85.0, 85.0:-10.0:-85.0)
        A = coordinates(order, 0.0:10.0:350.0, lat)
        g = gridify(A; manifold=GOC.Spherical(radius=1.0))
        @test GridInterface.isglobal(g)
        @test sum(i -> cell_area(g, i), 1:ncells(g)) ≈ 4π rtol = 1e-10
        @test all(i -> cellat(g, GO.UnitSphereFromGeographic()(A[i])) == i, 1:length(A))
        # the seam and the pole, by value
        west = findfirst(==((0.0, 5.0)), vec(A)); east = findfirst(==((350.0, 5.0)), vec(A))
        @test east in neighbors(g, west; connectivity=Edge())
        polar = findall(p -> p[2] == 85.0, vec(A))
        @test issubset(setdiff(polar, polar[1]), neighbors(g, polar[1]))
    end

    @testset "edges" begin
        along(l; kw...) = Structured.faceaxes(gridify((X(l), Y(0.0:1.0)); manifold=PLANE, kw...), 1)[1]
        vals = [1.0, 2.0, 3.0]
        for v in (1.0:3.0, vals, 1:3, Float32.(vals))
            @test along(v) == 0.5:3.5
            @test along(reverse(v)) == 0.5:3.5
        end
        for (locus, edges) in ((Start(), 1.0:4.0), (Center(), 0.5:3.5), (End(), 0.0:3.0)), v in (vals, reverse(vals))
            l = Sampled(v; span=Regular(v[2] - v[1]), sampling=Intervals(locus))
            @test along(l) == edges
            @test along(Sampled(v; sampling=Intervals(locus))) == edges
            # DimensionalData's own bounds, element by element
            g = gridify((X(l), Y(0.0:1.0)); manifold=PLANE)
            bounds = DD.Lookups.intervalbounds(DD.lookup(DD.format((X(l),))[1]))
            @test all(i -> all(xspan(g, i) .≈ bounds[i]), 1:3)
        end
        bounds = [0.0 1.0 4.0; 1.0 4.0 9.0]
        explicit(v, b) = Sampled(v; span=Explicit(b), sampling=Intervals(Center()))
        @test along(explicit([0.5, 2.0, 5.0], bounds)) == [0, 1, 4, 9]
        @test along(explicit([5.0, 2.0, 0.5], bounds[:, 3:-1:1])) == [0, 1, 4, 9]
        g = gridify((X(explicit([5.0, 2.0, 0.5], bounds[:, 3:-1:1])), Y(0.0:1.0)); manifold=PLANE)
        @test xspan(g, 1) == (4, 9) && xspan(g, 3) == (0, 1)
        @test along(Sampled([5.0]; span=Regular(2.0))) == [4, 6]
        @test along(Cyclic(1.0:3.0; cycle=3.0)) == 0.5:3.5
        @test along(foreign(1.0:3.0)) == 0.5:3.5                       # its values are plane coordinates

        # the sphere: edges stop at the poles, and Float32 longitudes still close the circle
        lats(l) = Structured.faceaxes(gridify((X(0.0:10.0:350.0), Y(l))), 1)[2]
        @test lats(-90.0:45.0:90.0) == [-90, -67.5, -22.5, 22.5, 67.5, 90]
        @test lats(Sampled(-90.0:45.0:45.0; sampling=Intervals(Start()))) == -90:45:90
        lon = Float32[-180 + 0.1f0 * (k - 0.5f0) for k in 1:3600]
        lat = Float32[-90 + 0.1f0 * (k - 0.5f0) for k in 1:1800]
        @test GridInterface.isglobal(gridify((X(lon), Y(lat))))
    end

    @testset "unsupported" begin
        y = Y(0.0:10.0:30.0)
        plane(ds...) = gridify(ds; manifold=PLANE)
        @test_throws "exactly one X and one Y" gridify(DimArray(zeros(2, 4, 3), (X(1.0:2.0), y, Ti(1:3))))
        @test_throws "exactly one X and one Y" gridify((X(1.0:2.0),))
        @test_throws "one X and one Y" gridify((X(1.0:2.0), X(1.0:2.0)))
        @test_throws "one X and one Y" gridify((Dim{:lon}(1.0:2.0), y))
        @test_throws "no lookup values" gridify(DimArray(zeros(2, 3), (X, Y)))
        @test_throws "irregular" gridify((X([1.0, 2.0, 4.0]), y))
        @test_throws "irregular" plane(X(Sampled([1.0, 2.0, 4.0]; sampling=Intervals(Center()))), y)
        @test_throws "unordered" gridify((X([1.0, 3.0, 2.0]), y))
        @test_throws "Categorical" gridify((X(Categorical([1.0, 2.0])), y))
        @test_throws "Transformed" gridify(DimArray(zeros(2, 2), (X(Transformed(identity)), Y(Transformed(identity)))))
        @test_throws "CRS" gridify((X(foreign(1.0:3.0)), y))
        @test_throws "not real numbers" gridify((X([1.0im, 2.0im]), y))
        @test_throws "empty" gridify((X(1.0:0.0), y))
        @test_throws "one value and no step" gridify((X([1.0]), y))
        @test_throws "declares a step" plane(X(Sampled([1.0, 2.0]; span=Regular(3.0))), y)
        @test_throws "declares the bounds" plane(X(Sampled([1.0, 2.0]; span=Irregular(1.0, 9.0), sampling=Intervals(Start()))), y)
        @test_throws "do not abut" plane(X(Sampled([0.5, 3.0]; span=Explicit([0.0 2.0; 1.0 4.0]), sampling=Intervals(Center()))), y)
        @test_throws "outside their own" plane(X(Sampled([0.5, 9.0]; span=Explicit([0.0 1.0; 1.0 4.0]), sampling=Intervals(Center()))), y)
        @test_throws "more than 360" gridify((X(0.0:10.0:360.0), y))
        @test_throws "not degrees of latitude" gridify((X(1.0:3.0), Y(0.0:1000.0:9000.0)))
        @test_throws "not degrees of latitude" gridify((X(1.0:3.0), Y(-100.0:100.0:100.0)))
        @test_throws "not degrees of latitude" gridify((X(1.0:3.0), Y(Sampled(70.0:10.0:90.0; sampling=Intervals(Start())))))
        for ds in ((X([1.0, 2.0, 4.0]), y), (X(1.0:2.0),), (X(foreign(1.0:3.0)), y))
            @test_throws ArgumentError gridify(ds)
        end
    end

    @testset "conformance" begin
        test_grid(gridify(rand(X(-175.0:10.0:175.0), Y(-85.0:10.0:85.0))); name="global X×Y DimArray")
        test_grid(gridify(rand(Y(85.0:-10.0:-85.0), X(-175.0:10.0:175.0))); name="global Y×X DimArray, latitude descending")
        test_grid(gridify(rand(X(20.0:-2.0:10.0), Y(-30.0:5.0:-10.0)); manifold=PLANE); name="planar DimArray, X descending")
        test_grid(gridify(rand(Y(-30.0:5.0:-10.0), X(10.0:2.0:20.0)); manifold=PLANE); name="planar Y×X DimArray")
    end
end
