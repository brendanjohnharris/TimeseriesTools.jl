using TestItems
using TestItemRunner

@run_package_tests

@testitem "Aqua" begin
    using Aqua
    Aqua.test_all(TimeseriesTools)
end

@testitem "Doctests" begin
    using Documenter
    doctest(TimeseriesTools; manual = false)
end

@testitem "Dates" tags = [:fast] begin
    using Dates, Unitful
    x = 1:100
    t = DateTime(1901):Year(1):DateTime(2000)
    y = @test_nowarn Timeseries(x, t)
    @test y isa RegularTimeseries
    @test samplingperiod(y) == Year(1)
    @test times(y) == t
    @test duration(y) == last(t) - first(t)
    @test unit(y) == NoUnits
end

@testitem "Spectra" begin
    using Unitful
    # Define a test time series
    fs = 1000
    t = range(0, stop = 1, length = fs + 1)
    x = 0.8 .* sin.(2 * π * 50 * t) + 1.1 .* sin.(2 * π * 100 * t)
    ts = x = TimeseriesTools.Timeseries(x, t)
    f_min = fs / 100
    Pxx = powerspectrum(ts, f_min)
    @test Pxx isa RegularSpectrum

    xu = set(x, 𝑡 => ustripall(t) * u"s")
    Pxu = @test_nowarn powerspectrum(xu, f_min)
    @test unit(eltype(Pxu)) == u"s"
    @test unit(eltype(lookup(Pxu, 1))) == u"s^-1"
    @test all(ustripall(Pxu) .≈ Pxx)

    @test_throws "DomainError" powerspectrum(x, 1.0e-6)

    freqs = dims(Pxx, 𝑓)
    peaks = findall(x -> x > maximum(Pxx) / 2, Pxx)
    @test collect(freqs[peaks]) ≈ [50.0, 100.0] rtol = 1.0e-2

    xx = hcat(ts, ts)
    mts = ToolsArray(xx, (𝑡(t), Var(:)))
    Pxx_mts = powerspectrum(mts, f_min)
    @test Pxx_mts isa MultivariateSpectrum
    @test Pxx_mts[:, 1] == Pxx_mts[:, 2] == Pxx

    for i in axes(Pxx_mts, 2)
        local Pxx = Pxx_mts[:, i]
        local freqs = dims(Pxx, 𝑓)
        local peaks = findall(x -> x > maximum(Pxx) / 2, Pxx)
        @test collect(freqs[peaks]) ≈ [50.0, 100.0] rtol = 1.0e-2
    end

    #  !!!Test padding
    fs = 1000
    t = range(0, stop = 1, length = fs + 1)
    x = 0.8 .* sin.(2 * π * 50 * t) + 1.1 .* sin.(2 * π * 100 * t)
    ts = x = TimeseriesTools.Timeseries(x, t)
    f_min = fs / 100
    Pa = powerspectrum(ts, f_min; padding = 0)
    Pb = powerspectrum(ts, f_min / 10; padding = 100)
    @test Pb isa RegularSpectrum

    freqs = dims(Pb, 𝑓)
    peaks = findall(x -> x > maximum(Pb) / 2, Pb)
    @test collect(freqs[peaks]) ≈ [50.0, 100.0] rtol = 1.0e-2

    # @test 2 * sum(energyspectrum(x) .^ 2) .= sum(x .^ 2)
    @test sum(x .^ 2) .* samplingperiod(x) ≈ sum(Pa) .* step(TimeseriesTools.freqs(Pa)) * 2 rtol = 1.0e-3
    @test sum(x .^ 2) .* samplingperiod(x) ≈ sum(Pb) .* step(TimeseriesTools.freqs(Pb)) * 2 rtol = 1.0e-5
    # # Plotting
    # f = Figure() ax = Axis(f[1, 1]) @test_nowarn lines!(ax, TimeseriesTools.freqs(Pa), Pa)
    # @test_nowarn lines!(ax, TimeseriesTools.freqs(Pb), Pb) save("tmp.pdf", f)
end

@testitem "Operators" tags = [:fast] begin
    import TimeseriesTools.TimeseriesBase.Operators: ℬ!, ℒ!, ℬ, ℒ, 𝒯
    x = colorednoise(1:1000)
    _x = deepcopy(x)
    @test_nowarn ℬ!(x)
    @test all(x[2:end] .== parent(_x)[1:(end - 1)])
    ℬ!(x, 3)
    @test all(x[5:end] .== parent(_x)[1:(end - 4)])
    @test ℬ(_x, 4) == x

    x = deepcopy(_x)
    @test_nowarn ℒ!(x)
    @test all(_x[2:end] .== parent(x)[1:(end - 1)])
    ℒ!(x, 3)
    @test all(_x[5:end] .== parent(x)[1:(end - 4)])
    @test ℒ(_x, 4) == x

    x = colorednoise(0.0:0.01:1)
    T = 𝒯(-1)
    @test times(T(x)) == -1:step(x):0
end

@testitem "Extension hints" tags = [:fast] begin
    hint(f, args) = sprint(showerror, MethodError(f, args))
    @test occursin("using Distributions", hint(gammarenewal, (10, 1.0, 1.0)))
    @test occursin("using Distributions", hint(pointprocess!, (1,)))
    @test occursin("using DSP", hint(downsample, (1, 2)))
    @test occursin("using DataInterpolations", hint(upsample, (1, 2)))
    @test occursin("using DataInterpolations", hint(TimeseriesTools.interpolate, (1,)))
    @test occursin("using ContinuousWavelets", hint(waveletspectrogram, (1,)))
    @test occursin("using Autocorrelations", hint(msdist, (1,)))
    @test occursin("using Bootstrap", hint(bootstrapmedian, (1,)))
end

@testitem "Functions completed by other packages" tags = [:fast] begin
    x = Timeseries(randn(10), 1:10)
    @test bandpass(x) === highpass(x) === lowpass(x) === x # no band, no filter
    TimeseriesTools.timescale(x::UnivariateTimeseries, ::Val{:length}) = length(x) # as in TimeseriesFeatures
    @test TimeseriesTools.timescale(x; method = :length) == 10
end

@testitem "Logarithmic frequency bins" tags = [:fast] begin
    f = [1.0, 2, 4, 8, 16]
    @test logsample(ToolsArray(f .^ -2, 𝑓(f))) ≈ f .^ -2 # one sample in each bin
    x = ToolsArray(collect(1.0:100), 𝑓(1.0:100))
    @test lookup(logbin(x), 1) ≈ exp2.(0:7)
    @test collect.(logbin(x))[1:4] == [[1], [2], 3:5, 6:11]
    @test logsample(x)[1:3] ≈ [1, 2, cbrt(3 * 4 * 5)]
    @test_throws "positive" logbin(ToolsArray(ones(3), 𝑓(0:2)))
    @test_throws "ascending" logbin(ToolsArray(ones(3), 𝑓(3:-1:1)))
end

@testitem "Known values" begin
    using DSP, Unitful, Statistics

    # No spikes coincide, and the value cannot depend on where time starts
    a, b = [-10.0, -5, 0, 5], [-9.0, -4, 1, 6]
    @test sttc(a, b; Δt = 0.025) ≈ sttc(a .+ 20, b .+ 20; Δt = 0.025) ≈ -0.2 / 16.05
    @test sttc([50.3], 1:100) ≈ -(0.05 + 5) / 2 / 99.05 # one recording time for both trains
    c, d = [0, 10], [0.0625, 10.0625] # Float32 times are 0.0625 apart at 1e6
    @test sttc(Float32.(c .+ 1.0e6), Float32.(d .+ 1.0e6); Δt = 0.04f0) ≈ sttc(c, d; Δt = 0.04) rtol = 1.0e-6
    @test sttc(a * u"s", b * u"s"; Δt = 25u"ms") ≈ -0.2 / 16.05
    @test sttc([0, 1], [0, 1]; Δt = 1) == sttc([5.0], [5.0]) == 1 # windows that cover all of the time
    @test sttc([0, 10], [1, 11]; Δt = 1) == sttc(UInt[1, 11], UInt[0, 10]; Δt = 1) == 1 # exactly Δt apart
    x, y = (Timeseries(in.(0:0.25:5, Ref(s)), 0:0.25:5) for s in ([1, 2.5, 4], [1, 3]))
    @test sttc(x, y) == sttc([1, 2.5, 4], [1, 3]) # `false` entries are not spikes
    @test stoic(x, y) == stoic([1, 2.5, 4], [1, 3])
    for f in (sttc, stoic)
        @test f([x, y]; τ = 1) == f([x, y], [x, y]; τ = 1)
    end
    @test all(iszero, powerspectrum(Timeseries(falses(3), 1:3), 0:0.25:0.75))
    @test sttc([2.0], [2.0]; Δt = 0) == 1
    @test_throws ArgumentError sttc([1, 2], [1, 2]; Δt = -0.1)
    a, b = [1, 2, 50], [1, 20, 50]
    for T in (UInt, UInt8) # differences and their squares could wrap around
        @test stoic(T.(a), T.(b); σ = 2) ≈ stoic(a, b; σ = 2)
    end
    @test stoic(a * u"s", b * u"s"; σ = 2000u"ms") ≈ stoic(a, b; σ = 2)
    @test stoic([a, b]; σ = 2, normalize = false) ≈ stoic([a, b], [a, b]; σ = 2, normalize = false)

    ts = 0:0.05:50
    x = Timeseries(sin.(ts) .+ 0.3 .* sin.(10 .* ts), ts)
    X = Timeseries(hcat(parent(x), 2 .* parent(x)), ts, Var(1:2))
    @test length.(findpeaks(X, 40)[1]) == [7, 7] # 80 with the default window
    pks, proms, widths = findpeaks(x; N = 2)
    @test length(pks) == length(proms) == length(widths) == 2
    @test collect(proms) == sort(collect(findpeaks(x)[2]); rev = true)[1:2]
    @test length(findpeaks(x, 40; N = 1000)[1]) == 7
    flat, gap = Timeseries([0.0, 1, 1, 1, 0], 1:5), Timeseries([0.0, 2, 1.8, NaN, 0], 1:5)
    @test only.(findpeaks(flat)) == only.(findpeaks(flat; strict = false)) == (1, 1, 2 .. 4)
    @test only.(findpeaks(gap; strict = false)) == (2, 2, 2 .. 3)
    @test isempty(findpeaks(gap)[1])
    @test findpeaks(Timeseries([0.0, 2, NaN, 0, 1, 0], 1:6); strict = false)[1] == [2, 1]
    falling = ToolsArray([0.0, 2, 4, 2, 0], 𝑡(5:-1:1))
    @test only(findpeaks(falling)[3]) == 2 .. 4
    @test maskpeaks(falling) == [0, 1, 1, 1, 0]
    @test findpeaks(X; dims = (1,)) == findpeaks(X; dims = 𝑡) == findpeaks(X)

    x = Timeseries(randn(2001), (0:2000)u"ms")
    @test powerspectrum(x, 1u"Hz") == powerspectrum(x, 0.001u"ms^-1")
    @test powerspectrum(x, 0u"Hz") == powerspectrum(x, 0)

    # Two spikes 1 s apart: |1 + exp(2πif)|² / 4
    S = parent(energyspectrum(spiketrain([0.0, 1.0]), 0:0.25:0.75; method = :schild))
    @test vec(S ./ S[1]) ≈ [1, 0.5, 0, 0.5] atol = 1.0e-12

    for u in (1, u"s")
        m = madev(Timeseries(collect(1.0:10.0), (0.5:0.5:5.0) * u)) # a ramp: the lag in samples
        @test collect(lookup(m, 1)) ≈ (0.5:0.5:2.5) * u
        @test collect(m) ≈ 1:5

        s = sin.(2π .* 5 .* (0.001:0.001:2))
        f = instantaneousfreq(Timeseries(s, (0.001:0.001:2) * u))
        @test median(f) ≈ 5 / u rtol = 1.0e-6
        F = instantaneousfreq(Timeseries(hcat(s, -s), (0.001:0.001:2) * u, Var(1:2)))
        @test parent(F)[:, 1] == parent(f)
    end
    @test madev(UInt8[4, 2, 0]) == [2, 4]
    @test madev(Timeseries([1, 2, 3]u"V", 1:3), [1, 5]) == [1, 0]u"V"
    @test_throws ArgumentError madev([1.0, 2.0, 3.0], [-1])
    @test_throws ArgumentError madev([1.0, 2.0, 3.0], [2, 1])
    X = Timeseries(cumsum(randn(20, 2); dims = 1), (0.5:0.5:10)u"s", Var([:a, :b]))
    @test dims(madev(X), Var) == dims(X, Var)
    @test all(madev(X; p = 2)[:, i] == madev(X[:, i]; p = 2) for i in 1:2)
    @test_throws ArgumentError madev(Timeseries([1.0, 2, 4], 1:3), [1.0, 0.8])
    @test_throws ArgumentError madev(Timeseries(rand(3, 2), 1:3, Var(1:2)), [1.0, 0.8])
end

@testitem "Peak windows and widths" begin
    x = Timeseries([0.0, 0, 0, 0, 2, 2, 2, 0, 0, 0, 0], 1:11)
    @test only.(findpeaks(x, 4; minprom = 0.5)) == (2, 2, 5 .. 7)
    x[6] = 0 # Two equal peaks within the window
    @test times(first(findpeaks(x, 4))) == [5]
    y = Timeseries(Int8[-100, 100, 100, 100, -100], 1:5)
    @test only(findpeaks(y; minprom = 60)[2]) === 200.0
    z = Timeseries([prevfloat(1.0), 1.0, 1.0, 1.0, prevfloat(1.0)], 1:5)
    @test maskpeaks(z) == [0, 1, 1, 1, 0]
    @test only(findpeaks(Timeseries([0.0, Inf, 0.0], 1:3); strict = false)[3]) == 1 .. 3
    X = Timeseries([0.0 0; 2 0; 0 3; 1 3; 0 0], 1:5, Var(1:2))
    @test parent(maskpeaks(X)) == [0 0; 1 0; 0 1; 2 1; 0 0]
    @test parent(maskpeaks(permutedims(X, (2, 1)); dims = 2)) == [0 1 0 2 0; 0 0 1 1 0]
    a = Timeseries([0.0, 2.0, 0.0, 1.0, 0.0], 1:5)
    @test findpeaks(a; strict = false, minprom = step)[1] == [2.0, 1.0]
    @test_throws DomainError findpeaks(a, 0)
end
