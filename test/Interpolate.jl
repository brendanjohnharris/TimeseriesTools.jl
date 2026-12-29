@testitem "Upsampling" begin
    using DataInterpolations
    using Unitful

    # * Vector
    ts = (rand(100) .- 0.5) * 2π
    x = Timeseries(sinc.(ts), ts)
    @test_throws "`interpolate` only supports forward" TimeseriesTools.interpolate(x)

    sort!(ts)
    x = Timeseries(sinc.(ts), ts)
    itp = TimeseriesTools.interpolate(x)
    y = itp(dims(x) |> only)
    @test x ≈ y

    ts = (-π):0.1:π
    x = Timeseries(sinc.(ts), ts)
    itp = TimeseriesTools.interpolate(x)
    z = @test_nowarn upsample(x, 2)
    @test all(z[𝑡(At(ts))] .≈ x)
    @test z ≈ sinc.(lookup(z) |> only) atol = 1.0e-2

    # upsample is a thin wrapper over resample onto a `factor`× denser grid
    @test upsample(x, 2) == resample(x, upsample(dims(x, 𝑡), 2))
    @test step(lookup(upsample(x, 3), 𝑡)) ≈ step(ts) / 3

    # * Matrix
    x = Timeseries(randn(100, 100), 0.1:0.1:10, Var(1:100))
    y = @test_nowarn upsample(x, 2)
    z = @test_nowarn upsample(x, 2, dims = 1)
    @test y == z
    z = @test_nowarn upsample(x, 2, dims = (1, 2))
    @test all(y .≈ z[𝑡(At(lookup(y, 𝑡))), Var(At(lookup(y, Var)))])
    @test all(x .≈ z[𝑡(At(lookup(x, 𝑡))), Var(At(lookup(x, Var)))])
    @test DimensionalData.name.(dims(x)) == DimensionalData.name.(dims(z))
    @test length(dims(z, 1)) == length(dims(z, 2)) == 199

    # * 3D array
    x = Timeseries(randn(100, 100, 100), 0.1:0.1:10, Var(1:100), X(1:100))
    y = @test_nowarn upsample(x, 2)
    z = @test_nowarn upsample(x, 2, dims = 1)
    @test y == z
    z = @test_nowarn upsample(x, 2, dims = (3, 2, 1))
    @test all(y .≈ z[𝑡(At(lookup(y, 𝑡))), Var(At(lookup(y, Var))), X(At(lookup(y, X)))])
    @test all(x .≈ z[𝑡(At(lookup(x, 𝑡))), Var(At(lookup(x, Var))), X(At(lookup(x, X)))])
    @test DimensionalData.name.(dims(x)) == DimensionalData.name.(dims(z))
    @test length(dims(z, 1)) == length(dims(z, 2)) == 199

    # * Unitful data
    ts = ((-π):0.1:π) * u"s"
    x = Timeseries(sinc.(ustrip(ts)), ts) * u"V"
    itp = TimeseriesTools.interpolate(x)
    @test unit(eltype(itp(dims(x) |> only))) == NoUnits
    z = @test_nowarn upsample(x, 2)
    @test unit(eltype(z)) == u"V"
    @test unit(eltype(lookup(z) |> only)) == u"s"
    @test all(z[𝑡(At(ts))] .≈ x)
end

@testitem "Resampling" begin
    using DataInterpolations
    using Unitful
    using DimensionalData.Dimensions.Lookups: Intervals, Start, Center, Regular, Irregular, Explicit, NoMetadata

    # * Univariate, regular -> regular via Number dt
    ts = 0.0:0.1:10.0
    x = Timeseries(sin.(ts), ts)
    y = @test_nowarn resample(x, 0.25)
    @test y isa RegularTimeseries
    @test step(lookup(y, 𝑡)) ≈ 0.25
    @test first(lookup(y, 𝑡)) == first(ts)
    @test last(lookup(y, 𝑡)) ≤ last(ts)
    @test y ≈ sin.(lookup(y, 𝑡)) atol = 1.0e-3

    # * Number dt: grid stops at-or-before last sample
    y = resample(x, 0.3)
    @test last(lookup(y, 𝑡)) ≤ last(ts)
    @test last(lookup(y, 𝑡)) + 0.3 > last(ts)

    # * Univariate, irregular -> regular via Number dt
    using Random
    its = sort(rand(MersenneTwister(1), 200)) .* 10
    xi = Timeseries(sin.(its), its)
    yi = @test_nowarn resample(xi, 0.05)
    @test step(lookup(yi, 𝑡)) ≈ 0.05
    @test yi ≈ sin.(lookup(yi, 𝑡)) atol = 1.0e-2

    # * Univariate -> arbitrary target vector
    target = [0.1, 0.5, 1.0, 3.3, 7.7]
    yv = @test_nowarn resample(x, target)
    @test collect(lookup(yv, 𝑡)) == target
    @test yv ≈ sin.(target) atol = 1.0e-3

    # * Univariate -> target Dimension passed directly
    td = 𝑡(0.0:0.2:5.0)
    yd = @test_nowarn resample(x, td)
    @test lookup(yd, 𝑡) == lookup(td)
    @test yd ≈ sin.(lookup(yd, 𝑡)) atol = 1.0e-3

    # * Explicit interpolation type + forwarded kwarg
    yl = @test_nowarn resample(x, 0.25, LinearInterpolation)
    @test step(lookup(yl, 𝑡)) ≈ 0.25
    @test yl ≈ sin.(lookup(yl, 𝑡)) atol = 1.0e-2
    yc = @test_nowarn resample(
        x, 0.25, CubicSpline;
        extrapolation = ExtrapolationType.Constant
    )
    @test yc ≈ sin.(lookup(yc, 𝑡)) atol = 1.0e-3

    @test resample(Timeseries([0.0, 1.0, 0.0, 2.0], 0:3), [0.5, 4.0], LinearInterpolation; extrapolation = ExtrapolationType.Constant) == [0.5, 2]
    @test upsample(Timeseries([0.0, 1.0, 4.0], [0.0, 1.0, 3.0]), 2, LinearInterpolation) ≈ [0, 0.75, 1.75, 2.875, 4] # Irregular

    # * B-splines take a degree and knots, Hermite splines their derivatives in a function
    hermite(u, t; kwargs...) = CubicHermiteSpline(cos.(t), u, t; kwargs...)
    knots = pkgversion(DataInterpolations) < v"10" ? (:ArcLen, :Average) : (:Average,)
    for args in ((BSplineInterpolation, 3, knots...), (PCHIPInterpolation,), (hermite,))
        @test resample(x, 0.25, args...) ≈ sin.(0:0.25:10) atol = 1.0e-2
    end

    # * Multivariate (matrix)
    M = Timeseries(
        hcat(sin.(ts), cos.(ts), sinc.(ts)),
        ts,
        Var(1:3)
    )
    yM = @test_nowarn resample(M, 0.25)
    @test size(yM, 2) == 3
    @test step(lookup(yM, 𝑡)) ≈ 0.25
    @test lookup(yM, Var) == 1:3
    @test DimensionalData.name.(dims(yM)) == DimensionalData.name.(dims(M))
    @test yM[:, 1] ≈ sin.(lookup(yM, 𝑡)) atol = 1.0e-3
    @test yM[:, 2] ≈ cos.(lookup(yM, 𝑡)) atol = 1.0e-3

    # * 3D array
    T3 = Timeseries(
        randn(length(ts), 4, 5),
        ts, Var(1:4), X(1:5)
    )
    y3 = @test_nowarn resample(T3, 0.25)
    @test size(y3, 1) == length(lookup(y3, 𝑡))
    @test size(y3, 2) == 4 && size(y3, 3) == 5
    @test step(lookup(y3, 𝑡)) ≈ 0.25
    @test DimensionalData.name.(dims(y3)) == DimensionalData.name.(dims(T3))

    # * Unitful time dim (target Number with units)
    tsu = (0.0:0.1:10.0) * u"s"
    xu = Timeseries(sin.(ustrip.(tsu)), tsu)
    yu = @test_nowarn resample(xu, 0.25u"s")
    @test unit(eltype(lookup(yu, 𝑡))) == u"s"
    @test step(lookup(yu, 𝑡)) == 0.25u"s"
    @test ustripall(yu) ≈ sin.(ustrip.(lookup(yu, 𝑡))) atol = 1.0e-3

    # * Unitful values (and unitful time)
    xv = Timeseries(sin.(ustrip.(tsu)), tsu) * u"V"
    yv2 = @test_nowarn resample(xv, 0.25u"s")
    @test unit(eltype(lookup(yv2, 𝑡))) == u"s"
    @test unit(eltype(yv2)) == u"V"
    @test step(lookup(yv2, 𝑡)) == 0.25u"s"
    @test ustripall(yv2) ≈ sin.(ustrip.(lookup(yv2, 𝑡))) atol = 1.0e-3

    # * Unitful + target Dimension
    td_u = 𝑡((0.0:0.5:8.0) * u"s")
    yd_u = @test_nowarn resample(xu, td_u)
    @test lookup(yd_u, 𝑡) == lookup(td_u)
    @test ustripall(yd_u) ≈ sin.(ustrip.(lookup(yd_u, 𝑡))) atol = 1.0e-3

    # * Targets in another unit
    @test parent(resample(xu, Any[500u"ms", 1u"s"])) ≈ parent(yd_u)[2:3]
    for target in (500u"ms", (0:500:8000)u"ms", 𝑡((0:500:8000)u"ms"))
        ym = resample(xu, target)
        @test ym isa RegularTimeseries
        @test ym[1:17] ≈ yd_u
    end

    # * Targets keep their lookups
    @test resample(xu, lookup(xu, 1)) isa RegularTimeseries
    @test samplingrate(resample(xu, lookup(yd_u, 1))) == 2u"s^-1"
    for u in (1, u"s"), md in (Dict(:id => 1), NoMetadata())
        z = u == 1 ? ustripall(xu) : xu
        starts = DimensionalData.Sampled((1:0.5:2) * u; sampling = Intervals(Start()), metadata = md)
        d = dims(ToolsArray(zeros(3), (𝑡(starts),)), 1)
        for target in (d, lookup(d))
            y = resample(z, target)
            @test dims(y, 1) == d && metadata(dims(y, 1)) == md
            @test y[𝑡(Contains(1.7u))] ≈ sin(1.5) atol = 1.0e-3
        end
    end
    labels = Dim{:depth}(DimensionalData.Categorical([0.5, 1.5]; order = DimensionalData.ForwardOrdered()))
    y = resample(ToolsArray([1.0 2 3; 2 3 4], (𝑡(1:2), Dim{:depth}(0:2))), labels, LinearInterpolation; dims = 2)
    @test lookup(y, 2) isa DimensionalData.Categorical && y == [1.5 2.5; 2.5 3.5]

    # * also if the unit changes
    @test parent(resample(xu, 𝑡(Number[500u"ms", 1u"s", 1.5u"s"]))) ≈ sin.([0.5, 1, 1.5]) atol = 1.0e-3
    @test parent(resample(xu, 𝑡(Any[500u"ms", 1u"s", 1.5u"s"]))) ≈ sin.([0.5, 1, 1.5]) atol = 1.0e-3
    ms(x; kwargs...) = 𝑡(DimensionalData.Sampled(x * u"ms"; order = DimensionalData.ForwardOrdered(), kwargs...))
    starts, centers = Intervals(Start()), Intervals(Center())
    for d in (
            ms(1000:500:2000; sampling = starts, metadata = Dict(:id => 1)),
            ms([1000, 1500, 2000]; sampling = starts, span = Regular(500u"ms"), metadata = Dict(:id => 1)),
        )
        y = resample(xu, d)
        @test bounds(y, 1) == (1u"s", 2.5u"s") && metadata(lookup(y, 1)) == Dict(:id => 1)
        @test y[𝑡(Contains(1700u"ms"))] ≈ sin(1.5) atol = 1.0e-3
    end
    y = resample(xu, ms([1000, 1500, 2000]; sampling = centers, span = Irregular(900u"ms", 2100u"ms")))
    @test all(bounds(y, 1) .≈ (0.9u"s", 2.1u"s"))
    y = resample(xu, ms([1000, 1500]; sampling = centers, span = Explicit([900 1400; 1400 1700]u"ms")))
    @test all(bounds(y, 1) .≈ (0.9u"s", 1.7u"s"))
end

@testitem "Imputation" begin
    using DataInterpolations
    using Unitful

    ts = 0.0:0.1:10.0
    truth = sin.(ts)

    # * NaN values are filled
    v = collect(truth)
    bad = [10, 25, 60]
    v[bad] .= NaN
    x = Timeseries(v, ts)
    y = @test_nowarn impute(x)
    @test !any(isnan, parent(y))
    @test lookup(y, 𝑡) == lookup(x, 𝑡)
    @test y ≈ truth atol = 1.0e-2
    @test impute(x, PCHIPInterpolation) ≈ truth atol = 1.0e-2

    # * missing values are filled (Union eltype)
    vm = Vector{Union{Missing, Float64}}(truth)
    vm[bad] .= missing
    xm = Timeseries(vm, ts)
    ym = @test_nowarn impute(xm)
    @test !any(ismissing, parent(ym))
    @test eltype(ym) <: Real
    @test ym ≈ truth atol = 1.0e-2

    # * nothing values (Nothing in default replace set)
    vn = Vector{Any}(collect(truth))
    vn[bad] .= nothing
    xn = Timeseries(vn, ts)
    yn = @test_nowarn impute(xn)
    @test !any(isnothing, parent(yn))
    @test yn ≈ truth atol = 1.0e-2

    # * clean series passes through unchanged (to interpolation precision)
    xc = Timeseries(collect(truth), ts)
    yc = @test_nowarn impute(xc)
    @test yc ≈ xc atol = 1.0e-6
    @test lookup(yc, 𝑡) == lookup(xc, 𝑡)

    # * custom replace: a sentinel value
    vs = collect(truth)
    vs[bad] .= -999.0
    xs = Timeseries(vs, ts)
    ys = @test_nowarn impute(xs; replace = [-999.0])
    @test all(!=(-999.0), parent(ys))
    @test ys ≈ truth atol = 1.0e-2

    # * custom replace: a type (Complex)
    vcpx = Vector{Any}(collect(truth))
    vcpx[bad] = [1.0 + 2.0im for _ in bad]
    xcpx = Timeseries(vcpx, ts)
    ycpx = @test_nowarn impute(xcpx; replace = [NaN, Nothing, Missing, Complex])
    @test !any(z -> z isa Complex, parent(ycpx))
    @test ycpx ≈ truth atol = 1.0e-2

    # * explicit interpolation type forwarded
    yl = @test_nowarn impute(x, LinearInterpolation)
    @test !any(isnan, parent(yl))
    @test yl ≈ truth atol = 5.0e-2

    # * multivariate: each column imputed along dims = 1
    M = hcat(collect(truth), collect(cos.(ts)))
    M[bad, 1] .= NaN
    M[[15, 40], 2] .= NaN
    xM = Timeseries(M, ts, Var(1:2))
    yM = @test_nowarn impute(xM)
    @test !any(isnan, parent(yM))
    @test size(yM) == size(xM)
    @test DimensionalData.name.(dims(yM)) == DimensionalData.name.(dims(xM))
    @test yM[:, 1] ≈ truth atol = 1.0e-2
    @test yM[:, 2] ≈ cos.(ts) atol = 1.0e-2

    # * unitful values and unitful time
    tsu = (0.0:0.1:10.0) * u"s"
    vu = collect(sin.(ustrip.(tsu)))
    vu[bad] .= NaN
    xu = Timeseries(vu, tsu) * u"V"
    yu = @test_nowarn impute(xu)
    @test unit(eltype(yu)) == u"V"
    @test unit(eltype(lookup(yu, 𝑡))) == u"s"
    @test !any(z -> isnan(ustrip(z)), parent(yu))
    @test ustripall(yu) ≈ sin.(ustrip.(tsu)) atol = 1.0e-2
end

@testitem "Downsampling" begin
    using DSP
    using FFTW
    using Statistics
    using Unitful

    fs = 200.0
    t = 0.0:(1 / fs):2.0   # an AbstractRange, so a RegularTimeseries

    # * Low-frequency signal: well below the new Nyquist, both modes preserve it
    lo = Timeseries(sin.(2π * 5 .* t), t)
    @test lo isa RegularTimeseries
    d = @test_nowarn downsample(lo, 4)
    @test d isa RegularTimeseries
    @test samplingrate(d) ≈ fs / 4
    @test step(lookup(d, 𝑡)) ≈ 4 / fs
    @test first(lookup(d, 𝑡)) == first(t)
    # compare on the interior, away from FIR filter edge transients
    interior = 6:(length(d) - 5)
    @test d[interior] ≈ sin.(2π * 5 .* lookup(d, 𝑡))[interior] atol = 1.0e-2

    # * factor = 1 is a no-op
    @test downsample(lo, 1) === lo
    @test_throws ArgumentError downsample(lo, 0)

    # * antialias = false is exact plain decimation
    d0 = @test_nowarn downsample(lo, 4; antialias = false)
    @test parent(d0) == parent(lo)[1:4:end]
    @test step(lookup(d0, 𝑡)) ≈ 4 / fs

    # * Aliasing: a 70 Hz tone, decimating by 4 (new Nyquist 25 Hz) must fold without filter
    hi = Timeseries(sin.(2π * 70 .* t), t)
    naive = downsample(hi, 4; antialias = false)
    filt = downsample(hi, 4; antialias = true)
    # the filtered version suppresses the out-of-band tone -> much less power.
    # (loose factor leaves margin for FIR transition-band leakage and edge transients)
    @test var(parent(filt)) < 0.5 * var(parent(naive))
    # naive decimation retains near-full power: the 70 Hz tone aliased fully into the
    # kept band, so its variance stays close to a unit sine's ~0.5.
    @test var(parent(naive)) > 0.3

    # * Multivariate: each column downsampled along the time dim
    M = Timeseries(hcat(sin.(2π * 5 .* t), sin.(2π * 3 .* t)), t, Var(1:2))
    dM = @test_nowarn downsample(M, 4)
    @test size(dM, 2) == 2
    @test samplingrate(dM) ≈ fs / 4
    @test DimensionalData.name.(dims(dM)) == DimensionalData.name.(dims(M))
    intM = 6:(size(dM, 1) - 5)
    @test dM[intM, 1] ≈ sin.(2π * 5 .* lookup(dM, 𝑡))[intM] atol = 1.0e-2
    @test dM[intM, 2] ≈ sin.(2π * 3 .* lookup(dM, 𝑡))[intM] atol = 1.0e-2

    # * Unitful values and time
    xu = Timeseries(sin.(2π * 5 .* t), t * u"s") * u"V"
    du = @test_nowarn downsample(xu, 4)
    @test unit(eltype(du)) == u"V"
    @test unit(eltype(lookup(du, 𝑡))) == u"s"
    @test step(lookup(du, 𝑡)) == (4 / fs) * u"s"
end

@testitem "DataInterpolationsNDExt" begin
    using DataInterpolationsND
    using Unitful

    tx = 0.0:0.5:5.0
    ty = 0.0:0.5:4.0
    # * Bilinear field: linear ND interpolation is exact on it
    bilin(x, y) = 1.0 + 2.0x - 0.5y + 0.3x * y
    U = [bilin(x, y) for x in tx, y in ty]
    X = Timeseries(U, 𝑡(tx), Var(ty))

    # * interpolate -> NDInterpolation, callable on target dims
    itp = @test_nowarn TimeseriesTools.interpolate(X, LinearInterpolationDimension)
    @test itp isa NDInterpolation
    # evaluate on the original grid -> recovers the data
    Y = itp((𝑡(tx), Var(ty)))
    @test Y ≈ U atol = 1.0e-10
    # evaluate on a finer grid -> matches the analytic field (bilinear is exact)
    fxt = 𝑡(0.0:0.25:5.0)
    fyt = Var(0.0:0.25:4.0)
    Yf = itp((fxt, fyt))
    @test Yf ≈ [bilin(x, y) for x in lookup(fxt), y in lookup(fyt)] atol = 1.0e-10
    @test DimensionalData.name.(dims(Yf)) == DimensionalData.name.(dims(X))

    # * upsample, joint over both axes
    Z = @test_nowarn upsample(X, 2, LinearInterpolationDimension)
    @test length(dims(Z, 1)) == 2 * length(tx) - 1
    @test length(dims(Z, 2)) == 2 * length(ty) - 1
    @test DimensionalData.name.(dims(Z)) == DimensionalData.name.(dims(X))
    @test Z ≈ [bilin(x, y) for x in lookup(Z, 1), y in lookup(Z, 2)] atol = 1.0e-10
    # original samples preserved
    @test Z[𝑡(At(collect(tx))), Var(At(collect(ty)))] ≈ U atol = 1.0e-10

    # * upsample along a single axis only
    Z1 = @test_nowarn upsample(X, 2, LinearInterpolationDimension; dims = 1)
    @test length(dims(Z1, 1)) == 2 * length(tx) - 1
    @test length(dims(Z1, 2)) == length(ty)

    # * per-axis dimension specs (tuple)
    itp2 = @test_nowarn TimeseriesTools.interpolate(
        X, (LinearInterpolationDimension, LinearInterpolationDimension)
    )
    @test itp2 isa NDInterpolation

    # * resample onto explicit target lookups
    R = @test_nowarn resample(X, (0.0:1.0:5.0, 0.0:1.0:4.0), LinearInterpolationDimension)
    @test lookup(R, 1) == 0.0:1.0:5.0
    @test lookup(R, 2) == 0.0:1.0:4.0
    @test R ≈ [bilin(x, y) for x in lookup(R, 1), y in lookup(R, 2)] atol = 1.0e-10

    # * resample with a single Number (common period on all axes)
    Rn = @test_nowarn resample(X, 0.25, LinearInterpolationDimension)
    @test step(lookup(Rn, 1)) ≈ 0.25
    @test step(lookup(Rn, 2)) ≈ 0.25
    @test last(lookup(Rn, 1)) ≤ last(tx)
    @test last(lookup(Rn, 2)) ≤ last(ty)
    @test Rn ≈ [bilin(x, y) for x in lookup(Rn, 1), y in lookup(Rn, 2)] atol = 1.0e-10

    # * unitful values and unitful lookups
    Xu = Timeseries(U, 𝑡(tx * u"s"), Var(ty)) * u"V"
    Zu = @test_nowarn upsample(Xu, 2, LinearInterpolationDimension)
    @test unit(eltype(Zu)) == u"V"
    @test unit(eltype(lookup(Zu, 1))) == u"s"
    @test ustripall(Zu) ≈ [bilin(x, y) for x in ustrip.(lookup(Zu, 1)), y in lookup(Zu, 2)] atol = 1.0e-8

    # * ConstantInterpolationDimension also works as a grid interpolator
    Rc = @test_nowarn resample(X, (0.0:1.0:5.0, 0.0:1.0:4.0), ConstantInterpolationDimension)
    @test lookup(Rc, 1) == 0.0:1.0:5.0
    @test lookup(Rc, 2) == 0.0:1.0:4.0
    # constant interpolation reproduces grid points exactly
    @test Rc[𝑡(At(0.0)), Var(At(0.0))] ≈ bilin(0.0, 0.0) atol = 1.0e-10

    # * BSplineInterpolationDimension: degree 1 is exact piecewise-linear interpolation
    itpb1 = @test_nowarn TimeseriesTools.interpolate(X, BSplineInterpolationDimension; degree = 1)
    @test itpb1 isa NDInterpolation
    Yb1 = itpb1((𝑡(tx), Var(ty)))
    @test Yb1 ≈ U atol = 1.0e-10                      # degree 1 -> passes through samples
    Ub1 = @test_nowarn upsample(X, 2, BSplineInterpolationDimension; degree = 1)
    @test Ub1 ≈ [bilin(x, y) for x in lookup(Ub1, 1), y in lookup(Ub1, 2)] atol = 1.0e-10

    # * BSplineInterpolationDimension: degree 2 runs (smoothing, not exact) and stays bounded
    Yb2 = @test_nowarn upsample(X, 2, BSplineInterpolationDimension; degree = 2)
    @test length(dims(Yb2, 1)) == 2 * length(tx) - 1
    @test DimensionalData.name.(dims(Yb2)) == DimensionalData.name.(dims(X))
    @test all(minimum(U) - 1 .≤ Yb2 .≤ maximum(U) + 1)   # bounded, smoothed

    # * a tuple of one type per axis is fine; mixing types is rejected up front, since
    # * `NDInterpolation` only stores a homogeneous `NTuple{N, ID}`
    @test TimeseriesTools.interpolate(
        X, (LinearInterpolationDimension, LinearInterpolationDimension)
    ) isa NDInterpolation
    @test_throws ArgumentError TimeseriesTools.interpolate(
        X, (LinearInterpolationDimension, BSplineInterpolationDimension)
    )
    @test_throws "expected 2 dimension specs" TimeseriesTools.interpolate(X, (LinearInterpolationDimension,))
    @test_throws "expected 2 target lookups" resample(X, (𝑡(tx),), LinearInterpolationDimension)
    @test_throws "needs at least 10 samples" upsample(X, 2, BSplineInterpolationDimension; degree = 5)

    # * a tuple can mix a type with a prebuilt dimension, which keeps its knots
    knots = [0.0; 0.75; 1.0:0.5:5.0] # the second sample moves from 0.5 to 0.75
    prebuilt = BSplineInterpolationDimension(knots, 1)
    Yp = resample(X, ([0.5], ty), (prebuilt, BSplineInterpolationDimension); degree = 1)
    @test vec(Yp) ≈ bilin.(1 / 3, ty) # two thirds of the way to the second sample

    # * Targets in another unit
    Xu = Timeseries([i + 10j for i in 0.0:5.0, j in 0.0:4.0], (0:5)u"ms", Dim{:depth}((0:4)u"mm"))
    Yu = resample(Xu, ([0.001, 0.002]u"s", Dim{:depth}([0.003]u"m")), LinearInterpolationDimension)
    @test parent(Yu) ≈ [31; 32;;]
end

@testitem "Downsampling keeps metadata" begin
    using DSP
    t = 0.0:0.005:2.0
    x = rebuild(Timeseries(sin.(2π * 5 .* t), t); metadata = Dict(:channel => "a"))
    @test DimensionalData.metadata(downsample(x, 4)) == DimensionalData.metadata(x)
    @test DimensionalData.metadata(downsample(x, 4; antialias = false)) == DimensionalData.metadata(x)
end

@testitem "DataInterpolationsNDExt accepts keywords for every dimension type" begin
    using DataInterpolationsND
    tx = 0.0:0.5:5.0; ty = 0.0:0.5:4.0
    X = Timeseries([1.0 + 2.0x - 0.5y for x in tx, y in ty], 𝑡(tx), Var(ty))
    @test upsample(X, 2, LinearInterpolationDimension; degree = 1) isa ToolsArray
    @test resample(X, 0.25, ConstantInterpolationDimension; degree = 1) isa ToolsArray
    @test resample(X, 0.25, BSplineInterpolationDimension; degree = 1) isa ToolsArray
end

@testitem "Interpolants convert target dimensions" begin
    using DataInterpolations
    using Unitful

    t = 0.0:10.0
    x = Timeseries(t .^ 2, t * u"s") * u"V"
    hermite(u, t; kwargs...) = CubicHermiteSpline(2 .* t, u, t; kwargs...)
    for interp in (LinearInterpolation, AkimaInterpolation, PCHIPInterpolation, hermite)
        curve = TimeseriesTools.interpolate(x, interp)
        @test parent(curve(𝑡([2000.0, 4000.0]u"ms"))) ≈ [4, 16]
    end

    curve = @inferred TimeseriesTools.interpolate(x, LinearInterpolation)
    y = curve(dims(Timeseries(1:3, (2000:1000:4000)u"ms"), 𝑡))
    @test y isa RegularTimeseries
    @test parent(y) == [4, 9, 16]
    @test lookup(y, 𝑡) == (2:4)u"s"
    @test parent(curve(𝑡(Any[500u"ms", 1u"s", 2u"s"]))) == [0.5, 1, 4]
    @test parent(curve(𝑡(view([1000.0, 2000.0, 3000.0]u"ms", 3:-1:2)))) == [9, 4]
    z = resample(x, 𝑡(view([1.0, 2.0, 3.0]u"s", 3:-1:2)), LinearInterpolation)
    @test parent(z) == [9, 4]u"V"
    @test times(z) isa Vector # Not the view, which holds the whole array
    z = resample(x, 𝑡(ToolsArray([2.0, 3.0]u"s", (Dim{:event}(1:2),))), LinearInterpolation)
    @test parent(z .* times(z)) == [8, 27]u"V*s" # No event labels in the time axis
    labeled = rebuild(dims(x, 𝑡), rebuild(lookup(x, 𝑡); metadata = Dict(:id => 1)))
    @test metadata(dims(curve(labeled), 𝑡)) == Dict(:id => 1)
    @test_throws Unitful.DimensionError curve(𝑡([2.0, 4.0]u"V"))
    named = curve(𝑡([2.0, 4.0]u"s"); name = :v, metadata = Dict(:id => 1))
    @test DimensionalData.name(named) == :v && metadata(named) == Dict(:id => 1)
    out = zeros(2)
    curve(out, [2000.0, 4000.0]u"ms")
    @test out == [4, 16]
    @test curve(2000.0u"ms") == curve(2.0u"s") == curve.outer(2.0) == 4
    @test curve([2.0, 4.0]u"s") == parent(curve(𝑡([2.0, 4.0]u"s"))) == curve.outer([2.0, 4.0]) == [4, 16]
    @test_throws Exception curve(30u"dBm")
    warm = Timeseries([0.0, 1.0, 2.0], [0.0, 1.0, 2.0]u"°C")
    @test TimeseriesTools.interpolate(warm, LinearInterpolation)((273.15:275.15)u"K") ≈ [0, 1, 2]
    @test DataInterpolations.derivative(curve.outer, 2.5) == 5
    @test sprint(show, MIME("text/plain"), curve) == sprint(show, MIME("text/plain"), curve.outer)
    @test TimeseriesTools.interpolate(ustripall(x), LinearInterpolation) isa LinearInterpolation
    long = Timeseries(1.0:1000, collect(1.0:1000)u"s")
    @test Base.summarysize(TimeseriesTools.interpolate(long, LinearInterpolation).inner) < 1000 # Without the lookup

    strict(u::Vector, t::Vector; kwargs...) = LinearInterpolation(u, t; kwargs...)
    @test parent(TimeseriesTools.interpolate(x, strict)(𝑡([2000.0]u"ms"))) == [4]
    gappy = Timeseries([0.0, missing, 4.0], (0:2)u"s")
    @test parent(TimeseriesTools.interpolate(gappy, LinearInterpolation)(𝑡([1000]u"ms"))) == [2]
    mixed = 𝑡(DimensionalData.Sampled(Quantity{Float64}[0.0u"s", 1000.0u"ms"]; order = DimensionalData.ForwardOrdered()))
    @test parent(TimeseriesTools.interpolate(ToolsArray([0.0, 1.0], (mixed,)), LinearInterpolation)(𝑡([500.0]u"ms"))) == [0.5]
end

@testitem "N-D interpolants convert target dimensions" begin
    using DataInterpolationsND
    using Unitful

    u = [i + 10j for i in 0.0:5.0, j in 0.0:4.0]
    x = Timeseries(u, (0:5)u"ms", Dim{:depth}((0:4)u"mm")) * u"V"
    targets = (𝑡([0.001, 0.002]u"s"), Dim{:depth}([0.003]u"m"))
    grid = TimeseriesTools.interpolate(x, LinearInterpolationDimension)
    @test parent(grid(targets)) ≈ [31; 32;;]
    @test parent(grid.outer((𝑡([1, 2]), Dim{:depth}([3])))) == [31; 32;;]
    @test parent(resample(x, (𝑡(view([0, 1, 2]u"ms", 2:3)), [3]u"mm"), LinearInterpolationDimension)) == [31; 32;;]u"V"
    @test grid((0.001u"s", 0.003u"m")) ≈ grid(0.001u"s", 0.003u"m") ≈ grid.outer((1.0, 3.0)) == 31
    @test_throws Unitful.DimensionError grid((targets[1], Dim{:depth}([3]u"s")))
    @test_throws ArgumentError grid((targets..., Var([1])))
    @test grid.outer isa NDInterpolation
    y = resample(x, (lookup(x, 1), [1.5, 2.5]u"mm"), LinearInterpolationDimension) # An unchanged time axis
    @test samplingrate(y) == 1u"ms^-1"

    x = Timeseries(u, (0:5)u"ms", Var(0:4)) # units on one axis only
    @test parent(TimeseriesTools.interpolate(x, LinearInterpolationDimension)((targets[1], Var([3])))) ≈ [31; 32;;]
    x = Timeseries(u, 0:5, Dim{:depth}((0:4)u"mm"))
    @test TimeseriesTools.interpolate(x, LinearInterpolationDimension)((1, 0.003u"m")) ≈ 31
    x = Timeseries([1.0 2.0; 3.0 4.0], (0:1)u"s", Dim{:loss}([0.0, 10.0]u"dB_p/m"))
    @test parent(upsample(x, 2, LinearInterpolationDimension; dims = 1)) == [1 2; 2 3; 3 4]
end

@testitem "Targets with mismatched units" begin
    using DataInterpolations, DataInterpolationsND, Unitful
    import Unitful: DimensionError
    interpolate = TimeseriesTools.interpolate

    # One axis
    plain = Timeseries((0.0:10) .^ 2, 0.0:10)
    x = Timeseries((0.0:10) .^ 2, (0.0:10)u"s")
    grids(u) = (2.0u, [2.0, 4.0]u, (2.0:2:4)u, 𝑡([2.0, 4.0]u), 𝑡((2.0:2:4)u), lookup(𝑡((2.0:2:4)u)), 𝑡(Any[2.0u, 4.0u]))
    for (y, right, wrong) in ((plain, (1,), (u"s", u"m")), (x, (u"s", u"ms"), (1, u"m")))
        curve = interpolate(y, LinearInterpolation)
        for u in wrong, target in grids(u)
            @test_throws DimensionError curve(target)
            @test_throws DimensionError resample(y, target, LinearInterpolation)
        end
        for u in right, target in grids(u)[2:end]
            r = resample(y, target, LinearInterpolation)
            @test parent(curve(target)) ≈ parent(r) ≈ parent(curve(only(lookup(r))))
            @test unit(eltype(lookup(r, 1))) == unit(eltype(lookup(y, 1)))
        end
    end
    curve = interpolate(x, LinearInterpolation)
    @test_throws DimensionError curve(𝑡(Any[2.0u"s", 4.0]))
    @test_throws DimensionError resample(x, Any[2.0u"s", 4.0], LinearInterpolation)
    @test_throws DimensionError curve.outer(𝑡([2.0]u"s")) # The field takes plain numbers
    @test parent(curve.outer(𝑡([2.0]))) == [4]

    # Dimensionless units convert
    turn = ToolsArray([0.0, 1, 2], (Dim{:angle}([0.0, 90, 180]u"°"),))
    @test interpolate(turn, LinearInterpolation)(Dim{:angle}([π / 2])) ≈ [1]
    @test resample(ustripall(turn), Dim{:angle}([90.0 * 180 / π]u"°"), LinearInterpolation) ≈ [1]

    # A mixed axis is in the unit of its first point
    mixed = 𝑡(DimensionalData.Sampled(Quantity{Float64}[0.0u"s", 1000.0u"ms", 2.0u"s"]; order = DimensionalData.ForwardOrdered()))
    y = ToolsArray([0.0, 1, 4], (mixed,))
    @test interpolate(y, LinearInterpolation)(1500u"ms") ≈ 2.5
    @test parent(resample(y, [0.5, 1.5]u"s", LinearInterpolation)) ≈ [0.5, 2.5]
    @test_throws DimensionError interpolate(y, LinearInterpolation)(1.5)

    # Logarithmic axes
    loss = ToolsArray([0.0, 1, 2], (Dim{:loss}([0.0, 1, 2]u"dBm"),))
    @test interpolate(loss, LinearInterpolation)(0.5u"dBm") ≈ 0.5
    @test parent(resample(loss, Dim{:loss}([0.5]u"dBm"), LinearInterpolation)) ≈ [0.5]

    # `impute` and `upsample` use the times of the series
    gaps = Timeseries([0.0, NaN, 2, NaN, 4], (0:4)u"s") * u"V"
    @test impute(gaps, LinearInterpolation) ≈ Timeseries(0.0:4, (0:4)u"s") * u"V"
    gappy = ToolsArray([0.0, NaN, 2], (mixed,))
    @test parent(impute(gappy, LinearInterpolation)) ≈ [0, 1, 2]
    @test parent(upsample(x, 2, LinearInterpolation))[1:3] ≈ [0, 0.5, 1]

    # Two axes
    a = Timeseries([i + 10j for i in 0.0:5, j in 0.0:4], (0.0:5)u"ms", Dim{:depth}((0.0:4)u"mm"))
    for y in (a, ustripall(a), Timeseries(parent(a), (0.0:5)u"ms", Dim{:depth}(0.0:4)))
        us = map(l -> eltype(l) <: Quantity ? unit(eltype(l)) : 1, lookup(y))
        grid = interpolate(y, LinearInterpolationDimension)
        targets(us) = (𝑡([1.0, 2.0] * us[1]), Dim{:depth}([3.0] * us[2]))
        @test parent(grid(targets(us))) ≈ parent(resample(y, targets(us), LinearInterpolationDimension)) ≈ [31; 32;;]
        @test grid((1.0 * us[1], 3.0 * us[2])) ≈ 31
        for i in 1:2
            bad = Base.setindex(us, us[i] == 1 ? u"s" : 1, i)
            @test_throws DimensionError grid(targets(bad))
            @test_throws DimensionError resample(y, targets(bad), LinearInterpolationDimension)
            @test_throws DimensionError resample(y, map(collect ∘ lookup, targets(bad)), LinearInterpolationDimension)
            @test_throws Exception grid((1.0 * bad[1], 3.0 * bad[2]))
        end
    end
end
