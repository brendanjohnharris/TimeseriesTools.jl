@testitem "AutocorrelationsExt" begin # Optimize this some more?
    using Autocorrelations, StatsBase, BenchmarkTools, MeanSquaredDisplacement, Unitful
    import TimeseriesTools: Timeseries
    x = colorednoise(1:10)
    @test Autocorrelations.default_lags(x) == 0:1:9

    lags = 1:5
    out1 = Vector{eltype(x)}(undef, length(lags))
    out2 = Vector{eltype(x)}(undef, length(lags))
    acf!(out1, x, lags)
    acf!(out2, parent(x), lags)
    @test out1 == out2
    @test parent(acf(x)) == acf(parent(x))
    @test times(acf(x)) == range(0, length(x) - 1) * samplingperiod(x)
    @test fftacf(x) == fftacf(parent(x))
    @test acf(x) == dotacf(x)
    # @test acf(x) != fftacf(x)
    # @test acf(x) ≈ fftacf(x)
    # @test dotacf(x) == fftacf(x) # Newer DSP versions have their own internal switch between FFT and direct conv.

    x = colorednoise(0.01:0.01:100)
    lags = 1:1000
    out1 = Vector{eltype(x)}(undef, length(lags))
    out2 = Vector{eltype(x)}(undef, length(lags))
    acf!(out1, x, lags)
    acf!(out2, parent(x), lags)
    @test out1 == out2
    @test parent(acf(x)) == acf(parent(x))
    @test times(acf(x)) == range(0, length(x) - 1) * samplingperiod(x)
    @test fftacf(x) == fftacf(parent(x))
    @test acf(x) == fftacf(x)
    @test acf(x) != dotacf(x)
    @test acf(x) ≈ dotacf(x)
    @test !(acf(x .+ 10; demean = true) ≈ acf(x .+ 10; demean = false))

    # ? StatsBase is biased
    y = set(x, sin.(times(x)))
    r1 = autocor(y, 800:1000; demean = true) # StatsBase method is biased
    r2 = dotacf(y, 800:1000; demean = false, normalize = true)
    @test minimum(r2) ≈ -1 rtol = 1.0e-3
    @test minimum(r1) > -0.95 # This is no bueno

    m = @test_nowarn msdist(x)
    @test m ≈ imsd(parent(x))
    @test m == msdist(parent(x))
    a = @benchmark msdist($x)
    b = @benchmark msdist($(parent(x)))
    c = @benchmark imsd($(parent(x))) # Compare to MeanSquaredDisplacement
    @test median(a.times) < median(c.times) .* 2.5
    @test b.allocs ≤ c.allocs

    x = Timeseries(cumsum(randn(10000, 100), dims = 1), 0.1:0.1:1000, 1:100)
    m = msdist(x, 1:1000)
    @test size(m, 2) == 100
    @test_throws ArgumentError msdist([1.0, 2.0, 4.0], [2, 1])

    y = Timeseries(rand(3), [1, 2, 4]) # irregular, so a lag is not a time
    for f in (fftacf, dotacf)
        @test_throws MethodError f(y)
    end
    for f! in (fftacf!, dotacf!)
        @test_throws MethodError f!(zeros(3), y, 0:2)
    end
end

@testitem "DSPExt" begin
    using DSP
    using TimeseriesTools
    import TimeseriesTools.Timeseries # or TS
    using StatsBase

    N = 100000
    dt = 0.005
    t = dt:dt:10
    x = [0.0 .* colorednoise(t) .+ sin.(2 * t .+ 2 * randn()) for _ in 1:200]
    y = ToolsArray(x, Var(1:200)) |> stack
    x̂ = Timeseries(vcat(collect.(x)...), dt:dt:(sum(length.(x)) * dt))
    x = phasestitch(x)


    # And a power spectrum of a 'perfect' signal
    _t = dt:dt:(dt * N)
    p = Timeseries(sin.(2 * _t), _t)
    S′ = powerspectrum(p, dt * 4)

    # Power spectrum of the concatenated time series
    Ŝ = powerspectrum(x̂[1:N], dt * 4)

    # Power spectrum of the phasestitched time series
    S = powerspectrum(x[1:N], dt * 4)

    pac = autocor(p, [10])[1]
    @test ≈(pac, autocor(x[𝑡(1:10000)] |> collect, [10])[1]; rtol = 1.0e-2)
    # @test pac - autocor(x̂[ 𝑡(1:10000)] |> collect, [10])[1] >   pac -
    # autocor(x[ 𝑡(1:10000)] |> collect, [10])[1]
end

@testitem "DSPExt: instantaneousfreq on a unitful time axis" begin
    using DSP, Unitful, Statistics
    t = (0:0.001:2)u"s"
    x = Timeseries(sin.(2π * 10 .* ustrip.(t)), t)
    f = instantaneousfreq(x)
    @test unit(eltype(f)) == u"s^-1"
    @test median(ustrip.(f[100:(end - 100)])) ≈ 10 rtol = 1.0e-3
end

@testitem "DSPExt: isoamplitude is in phase with its input" begin
    using DSP, Unitful
    ts = 0:0.01:10
    x = Timeseries((1 .+ ts) .* cos.(2π .* ts), ts * u"s") * u"V"
    y = isoamplitude(x)
    @test parent(y)[100:900] ≈ cos.(2π .* ts[100:900]) rtol = 1.0e-2
    @test isoamplitude(Timeseries(parent(x) .* [1 -2], times(x), Var(1:2))) ≈ parent(y) .* [1 -1]
    @test all(iszero, isoamplitude(Timeseries(zeros(100), 1:100)))
    envelope = 2 .+ cos.(2π .* (0:0.01:9.99))
    z = Timeseries(envelope .* cos.(2π * 10 .* (0:0.01:9.99)), (0:0.01:9.99) * u"s") * u"V"
    @test parent(analyticamplitude(z)) ≈ envelope * u"V"
end

@testitem "DSPExt: filters convert units" begin
    using DSP, Unitful
    ts = 0:0.001:4
    x = randn(length(ts))
    x, X = Timeseries(x, ts), Timeseries(x, ts * u"s")
    opts = (; designmethod = DSP.Butterworth(2))
    @test bandpass(X, (3.0u"Hz", 0.008u"kHz"); opts...) ≈ bandpass(X, [3, 8]u"Hz"; opts...)
    @test bandpass(X, 3u"Hz" .. 8u"Hz"; opts...) ≈ bandpass(X, [3, 8]u"Hz"; opts...)
    for (f, pass) in ((bandpass, [3, 8]), (highpass, 50), (lowpass, 50))
        @test parent(f(reverse(X), pass * u"Hz")) ≈ parent(f(reverse(x), pass))
        @test parent(f(X, pass * u"Hz")) ≈ parent(f(X, pass / 1000 * u"kHz")) ≈ parent(f(x, pass))
    end
    @test bandpass(parent(x), 1000, (3, 8.0)) == bandpass(parent(x), 1000, 3 .. 8) == bandpass(parent(x), 1000, [3, 8])
end

@testitem "BootstrapExt" begin
    using Bootstrap, Statistics, Unitful
    x = rand(1:9, 100, 2)
    μ, ci = bootstrapmean(x; dims = 1)
    @test μ ≈ vec(mean(x; dims = 1))
    @test all(ci.lower .< μ .< ci.upper)
    @test isnan(bootstrapmean([1, 2, NaN]).average) # too few values
    @test isnan(bootstrapmean([1, 2, NaN]).confint.lower)
    for v in (Int[], [1, 2, missing, 3, 4], [1.0, 2, 3, NaN, Inf])
        @test isnan(bootstrapmean(v).average)
    end

    # Infinite values are kept
    limits(r) = [r.confint.lower, r.confint.upper]
    for x in ([1:6; Inf; Inf; Inf], [1:6; Inf; Inf; Inf; NaN], [1:6; Inf; Inf; Inf; missing])
        m = bootstrapmedian(x)
        @test m.average == 5
        @test 1 ≤ m.confint.lower < 5 && m.confint.upper == Inf
        m = bootstrapmean(x)
        @test m.average == Inf && all(isnan, limits(m))
    end
    m = bootstrapmedian([1:4; fill(Inf, 5)]u"V")
    @test m.average == Inf * u"V" && all(isnan, limits(m)) && unit(m.confint.lower) == u"V"
    m = bootstrapmedian([1:5; fill(Inf, 4)]) # Infinite without one of the first five
    @test m.average == 5 && all(isnan, limits(m))
    @test isnan(bootstrapmean([-Inf; 1:6; Inf]).average)
    m = bootstrapaverage(x -> mean(log, x), 0:6)
    @test m.average == -Inf && all(isnan, limits(m))
    @test bootstrapmean([[1.0:6; Inf] 1.0:7]).average ≈ [Inf, 4]

    # Arrays keep their metadata, and need no concrete element type
    B = rebuild(Timeseries(rand(30, 2), 1:30, Var(1:2)); metadata = Dict(:id => 1))
    m = bootstrapmean(B)
    @test all(a -> metadata(a) == Dict(:id => 1) && dims(a) == dims(B, (Var,)), (m.average, m.confint...))
    @test m.confint.lower !== m.confint.upper && all(m.confint.lower .< m.average .< m.confint.upper)
    @test only(bootstrapmean(reshape(Any[1.0:6;], 6, 1)).average) ≈ 3.5
    @test all(isnan, bootstrapmean(zeros(Int, 0, 2)).average)
    v = bootstrapmean([1 2; 3 4; 5 6]u"V").average
    @test all(isnan, v) && unit(eltype(v)) == u"V"
    @test bootstrapmean(reshape(1:20, 10, 2); dims = (1, 2)).average ≈ 10.5
    m = bootstrapmedian([1:9; 1000]) # the outlier moves the mean to 104.5
    @test m.average == 5.5
    @test 1 ≤ m.confint.lower < 5.5 < m.confint.upper ≤ 9
end

@testitem "ContinuousWaveletsExt" begin
    import TimeseriesTools: Timeseries
    using ContinuousWavelets, CUDA, BenchmarkTools
    # Define a test time series
    fs = 200
    t = range(0, stop = 5, length = 100 * fs + 1)
    x = (0.8 .* sin.(2 * π * 40 * t) + 1.1 .* sin.(2 * π * 100 * t)) .^ 2
    ts = x = TimeseriesTools.Timeseries(x, t)
    f_min = fs / 100
    S = waveletspectrogram(x)
    @test S isa TimeseriesTools.TimeseriesBase.Spectra.RegularSpectrogram

    # Multivariate: one batched transform, identical to transforming each column
    x = cat(ts, ts .* randn(length(ts)), dims = Var(1:2))
    S = @test_nowarn waveletspectrogram(x)
    @test all(isa.(dims(S), (𝑡, 𝑓, Var)))
    @test all(i -> S[:, :, i] ≈ waveletspectrogram(x[:, i]), 1:2)

    # Keywords reach the multivariate path
    @test size(waveletspectrogram(x; Q = 8), 2) < size(S, 2)

    # `pass` limits the returned frequencies on both paths
    P = waveletspectrogram(ts; pass = 50)
    @test maximum(lookup(P, 𝑓)) <= 50
    PM = waveletspectrogram(x; pass = 50)
    @test size(PM) == (size(P)..., 2)
    @test all(i -> PM[:, :, i] ≈ waveletspectrogram(x[:, i]; pass = 50), 1:2)

    # `cwt` rejects array wrappers (it reads the device off the outermost wrapper), so views
    # must be materialised first
    @test_nowarn waveletspectrogram(view(ts, 1:500))
    @test_nowarn waveletspectrogram(view(x, 1:500, :))

    # GPU: the transform must stay on the device and agree with the host result
    if CUDA.functional()
        y = set(x, CuArray(Float32.(x.data)))
        G = @test_nowarn waveletspectrogram(y)
        @test parent(G) isa CuArray
        @test all(isa.(dims(G), (𝑡, 𝑓, Var)))
        @test dims(G) == dims(S)
        H = waveletspectrogram(set(x, Float32.(x.data)))
        @test Array(parent(G)) ≈ parent(H) rtol = 1.0e-4
    end
end

@testitem "GeneralizedPhaseExt" begin
    using GeneralizedPhase, Unitful
    t = 0.001:0.001:2
    wrapped(ϕ) = maximum(abs, rem2pi.(ϕ, RoundNearest))
    x = Timeseries(cos.(2π * 20 .* t), t)
    @test wrapped(parent(_generalized_phase(x)) .- 2π * 20 .* t) < 1.0e-10
    y = generalized_phase(x .+ 5 .* cos.(2π * 0.5 .* t)) # the slow wave is filtered out
    @test wrapped((parent(y) .- 2π * 20 .* t)[500:1500]) < 0.05
    @test dims(y) == dims(x)

    # `lp` and the sampling rate are in Hz, whatever the unit of the times. `z` drops below 5 Hz at times
    z = [cos(2π * 20t) + 2cos(2π * 6t + ϕ) for t in t, ϕ in (0, 1)]
    X = Timeseries(z * u"mV", 1000t * u"ms", Var([:a, :b]))
    for f in (_generalized_phase, generalized_phase), lp in (0, 5)
        @test dims(f(X, lp)) == dims(X)
        @test wrapped(parent(f(X, lp)) .- mapslices(z -> f(z, 1000, lp), z; dims = 1)) < 1.0e-6
    end
end

@testitem "NaturalNeighboursExt" begin
    using NaturalNeighbours, Unitful
    plane(t, v) = 2t + 3v + 1 # reproduced exactly inside the grid
    t, v = 0:0.5:4, [1.0, 2, 4, 7, 11]
    X = Timeseries([plane(t, v) for t in t, v in v], t, Var(v))
    itp, N = TimeseriesTools.interpolate(X)
    targets = 𝑡(0.25:0.25:3.75), Var([1.5, 3, 9])
    y = itp(targets..., N)
    @test y ≈ [plane(t, v) for t in targets[1], v in targets[2]]
    @test y isa ToolsArray && dims(y) == dims(ToolsArray(y, targets))
    @test itp(dims(X)..., N) ≈ X
    for (grid, whole) in ((t, 0:4), (t * u"s", (0:1000:4000)u"ms")) # targets can be integers, and have another unit
        f, M = TimeseriesTools.interpolate(Timeseries(parent(X), grid, Var(v)))
        @test f(𝑡(whole), Var([1, 3, 9]), M) ≈ [plane(t, v) for t in 0:4, v in [1, 3, 9]]
    end
end

@testitem "ComplexityMeasuresExt" begin
    using Distributions, LinearAlgebra, ComplexityMeasures
    μ = [1.0, -4.0]
    σ = [2.0, 2.0]
    𝒩 = MvNormal(μ, LinearAlgebra.Diagonal(map(abs2, σ)))
    N = 500
    D = Timeseries(hcat(sort([rand(𝒩) for i in 1:N])...)', 1:N, 1:2)
    p = probabilities(NaiveKernel(1.5), StateSpaceSet(D))

    ComplexityMeasures.entropy(
        Shannon(), ValueBinning(RectangularBinning(100)),
        StateSpaceSet(D)
    )
end

@testitem "Unit Power" begin
    using Unitful
    using Statistics
    N = UnitPower
    _X = Timeseries(rand(100), 0.01:0.01:1)
    y = copy(_X)
    T = fit(N, y)
    x = normalize(y, T)
    @test mean(x .^ 2) ≈ 1
    @test !isnothing(T.p)
    @test denormalize(x, T) ≈ y
    @test_nowarn normalize!(y, T)
    @test y == x
    @test_nowarn denormalize!(x, T)
    @test all(x .≈ _X)

    _X = set(y, 𝑡 => times(y) * u"s") * u"V"
    # _X = X * u"V"
    y = copy(_X)
    T = fit(N, y)
    x = normalize(y, T)
    @test ustripall(mean(x .^ 2)) ≈ 1
    @test !isnothing(T.p)
    @test denormalize(x, T) == y
end

@testitem "MAPPLE" begin
    using ComponentArrays
    components = ComponentVector(
        [
            ComponentVector(; β = 4.0, log_f_stop = 5.0),
            ComponentVector(; β = 2.0, log_f_stop = 1.5),
        ]
    )
    peaks = ComponentVector(
        [
            ComponentArray(; log_f = 2.5, log_σ = 0.1, log_A = 0.5),
            ComponentVector(; log_f = 0.7, log_σ = 0.1, log_A = 1.5),
        ]
    )
    params = ComponentVector(; components, peaks, transition_width = 0.2, log_A = 1.0)

    log_f = range(0, 3, length = 500)
    f = map(exp10, log_f)
    s = mapple(f, params)
    log_s = log10.(s) .+ 0.1 * randn(length(s))
    s = exp10.(log_s)

    m = MAPPLE(params)
    @test !issorted(m.params.peaks.log_f)
    @test !issorted(m.params.components.log_f_stop)

    m2 = sort(m)
    @test issorted(m2.params.peaks.log_f)
    @test issorted(m2.params.components.log_f_stop)

    sort!(m)
    @test issorted(m.params.peaks.log_f)
    @test issorted(m.params.components.log_f_stop)
end

@testitem "MAPPLE MAD" begin
    using CairoMakie
    using Optim
    # `OptimExt` (which defines `fit!(::MAPPLE, ...)`) triggers on *both* Optim and ForwardDiff.
    # Newer Optim no longer hard-depends on ForwardDiff, so it must be loaded explicitly or the
    # extension --- and the `fit!` method --- never loads.
    using ForwardDiff

    x = zeros(100000)
    x[1] = 0.0
    noise_strength = 0.1
    for i in 2:length(x)
        x[i] = x[i - 1] - 0.01 * x[i - 1] + 0.0001 * randn()
    end
    x = ToolsArray(x, 𝑡(1:length(x)))

    mad = madev(x)

    m = fit(MAPPLE, logsample(mad[10:end]); peaks = 0, components = 2)
    mad_guess = predict(m, mad)
    _mad = logsample(mad[1:end])
    fit!(m, _mad; show_trace = true)
    mad_refined = predict(m, mad)

    f = Figure()
    ax = CairoMakie.Axis(f[1, 1]; xscale = log10, yscale = log10)
    lines!(ax, mad; label = "MAD", color = :green)
    scatter!(ax, _mad; color = :green, markersize = 10)
    lines!(ax, mad_guess; label = "MAPPLE fit", color = :red)
    lines!(ax, mad_refined; label = "MAPPLE refined", color = :black)
    display(f)

    @test m.params.components[1].β ≈ 0.5 atol = 0.06
    @test m.params.components[2].β ≈ 0.0 atol = 0.06
end

@testitem "DSPExt: phasestitch trim edge cases" begin
    using DSP, TimeseriesTools, Random
    import TimeseriesTools: Timeseries
    # whether any phases match depends on the random offsets, so pin them: this test was a
    # coin flip that failed on roughly one CI job in twelve
    Random.seed!(42)
    dt = 0.005
    t = dt:dt:4                                                    # longer than one period of sin(2t)
    segs = [Timeseries(sin.(2 .* t .+ randn()), t) for _ in 1:3]
    @test phasestitch(segs; trim = 0.0) isa AbstractVector         # was a BoundsError at index 0
    @test phasestitch(segs[1], segs[2]; trim = 0.0) isa AbstractVector
    ts = dt:dt:(5dt)                                               # fewer than 1/trim samples
    short = [Timeseries(sin.(2 .* ts .+ randn()), ts) for _ in 1:3]
    @test phasestitch(short) isa AbstractVector
    @test_throws ArgumentError phasestitch(segs; trim = 0.5)

    # A skipped segment does not count: the third one continues the first
    P = [Timeseries(collect(r), 0:0.1:(0.1 * (length(r) - 1))) for r in (-2:0.1:1, -3:0.1:-2, -3:0.1:3)]
    y = @test_logs (:warn, r"No matching phases") phasestitch(P, P; trim = 0)
    @test maximum(abs, diff(parent(y))) < 0.15 && last(y) ≈ 3
    Q = (P[1], P[2], P[2], P[3])
    z = @test_logs (:warn, r"No matching phases") (:warn, r"No matching phases") phasestitch(Q, Q; trim = 0)
    @test z == y
end

@testitem "DSPExt: phasestitch in a band" begin
    using DSP, Unitful
    t = 0.001:0.001:2
    segment(ϕ) = Timeseries(cos.(2π * 10 .* t .+ ϕ) .+ 3cos.(π .* t), t)
    a, b, c = segment(0), segment(2), segment(4)
    phases = [analyticphase(bandpass(s, (8, 12))) for s in (a, b, c)]
    x = phasestitch(a, b, (8, 12))
    n = 1800 # samples left of `a`; the rest of `x` is the end of `b`
    @test x[1:n] == a[1:n] && parent(x)[(n + 1):end] == parent(b)[(end - length(x) + n + 1):end]
    i = length(b) - length(x) + n + 1
    @test 0 < phases[2][i] - phases[1][n] < 0.05 # the 10 Hz wave continues
    @test x == phasestitch(a, b, [8, 12]) == phasestitch(a, b, 8 .. 12)
    @test a[1:n] == @test_logs (:warn, r"No matching phases") phasestitch(a, b, (8, 12); tol = 0)

    y = phasestitch([a, b, c], phases)
    @test phasestitch([a, b, c], (8, 12)) == phasestitch((a, b, c), [8, 12]) == y
    inseconds(s) = set(s, 𝑡 => t * u"s")
    @test parent(phasestitch(inseconds.([a, b, c]), (8, 12) .* u"Hz")) == parent(y)
end

@testitem "CUDAExt" begin
    using CUDA
    if CUDA.functional()
        x = Timeseries(randn(Float32, 5, 2), 1:5, Var([:a, :b]))
        y = CuArray(x)
        @test parent(y) isa CuArray && dims(y) == dims(x)
        @test Array(parent(y)) == parent(x)
        @test occursin("CuArray", sprint(show, MIME("text/plain"), y))
    end
end
