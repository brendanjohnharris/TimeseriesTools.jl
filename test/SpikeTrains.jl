@testitem "Spike FFT" begin
    import TimeseriesTools: Timeseries
    ts = 0:0.01:100
    t = [abs(_t - round(_t)) < 0.05 ? 1 : 0 for _t in ts][1:(end - 1)]
    t = findall(t .> 0) ./ 100 # Should have a period of 1 second
    t = Timeseries(trues(length(t)), t)
    @test t isa SpikeTrain

    p = @test_nowarn spikefft(0:0.1:10, t)
    @test_nowarn spikefft(0.1, times(t), Val(:schild))
    fs = (0.01, 50)
    e = @test_nowarn energyspectrum(t, fs; method = :schild)
    @test (2 * sum(e[2:end]) + e[1]) * fs[1] ≈ sum(t)
    p = @test_nowarn powerspectrum(t, fs; method = :schild)

    # :schild is proportional to a single periodogram, and leaves the spike times untouched
    st = collect(times(t))
    P = abs2.(spikefft(freqs(p), st, Val(:schild)))
    r = vec(p) ./ P
    @test all(r .≈ first(r))
    @test st == times(t)
    @test_throws "no spikes" spikefft(freqs(p), Timeseries(falses(3), 1:3))

    # Test this returns an identical result for spikes measured at regular intervals
    x = Timeseries(zeros(length(ts)), ts)
    x[𝑡(Near(times(t)))] .= 1.0 / sqrt(samplingperiod(x))
    et = energyspectrum(x, 0.01)
    @test (2 * sum(et[2:end]) + et[1]) * fs[1] ≈ sum(t)


    # Multivariate
    T = cat(t, t, t, t, dims = Var(1:4))
    P = @test_nowarn powerspectrum(T, fs; method = :schild)
    @test P[:, 1] == p

    # * Autocovariance spectrum
    p = energyspectrum(t, fs; method = stoic(; σ = 0.01))
    @test (2 * sum(p[2:end]) + p[1]) * fs[1] ≈ sum(t)

end

@testitem "Spike spectra: frequencies and units" begin
    using Unitful
    ts = [0.5, 1.2, 2.9, 3.1]
    x, X = spiketrain(ts), spiketrain(1000ts * u"ms")
    P(f) = abs2(sum(cispi.(-2f .* ts)))
    energy(S, fs) = (2sum(S) - sum(S[iszero.(fs)])) * step(fs) # f > 0 also stands for -f

    for fs in (0:0.1:1, 0:0.1:0.9, 0.5:0.1:1.4)
        @test energyspectrum(x, fs; method = :schild) ≈ 4P.(fs) ./ energy(P.(fs), fs)
        g = P.(fs) .* exp.(-(0.01π .* fs) .^ 2) # Gaussians of width 0.005
        @test energyspectrum(x, fs) ≈ 4g ./ energy(g, fs)
    end
    fs = 0:0.1:10
    G = P.(fs) .* exp.(-(0.1π .* fs) .^ 2) # Gaussians of width 0.05
    @test energyspectrum(x, fs; method = stoic(; σ = 0.05)) ≈ 4G ./ energy(G, fs) rtol = 1.0e-3
    @test_throws ArgumentError energyspectrum(x, 0.5:0.1:1.4; method = stoic(; σ = 0.05))

    # `σ` is the width of the default Gaussian, and sets the lags of an overlap function
    @test energyspectrum(x, fs; σ = 0.05) ≈ 4G ./ energy(G, fs)
    calls = Ref(0)
    counted(σ) = (a, b) -> (calls[] += 1; stoic(a, b; σ))
    S = energyspectrum(x, fs; method = counted(0.05), σ = 0.05)
    @test calls[] == 400 # 2 / (0.05 * 0.1)
    @test S ≈ energyspectrum(x, fs; σ = 0.05) rtol = 1.0e-3
    calls[] = 0
    @test parent(energyspectrum(spiketrain(1000ts), fs / 1000; method = counted(50), σ = 50)) ≈ 1000parent(S)
    @test calls[] == 400
    @test parent(powerspectrum(X, fs * u"Hz"; method = stoic(; σ = 50u"ms"), σ = 50u"ms")) ≈ parent(powerspectrum(x, fs; method = stoic(; σ = 0.05), σ = 0.05))
    @test_throws ArgumentError energyspectrum(x, fs; method = counted(0.05), σ = 0)
    @test_throws Unitful.DimensionError energyspectrum(X, fs * u"Hz"; σ = 0.05)

    fs = 0:0.1:1
    @test parent(energyspectrum(X, fs * u"Hz")) ≈ parent(energyspectrum(x, fs)) * u"s"
    @test parent(powerspectrum(X, fs * u"Hz"; method = :schild)) ≈ parent(powerspectrum(x, fs; method = :schild))
    @test spikefft(0.3, x) ≈ spikefft(300u"mHz", X) ≈ sum(cispi.(-0.6 .* ts))
end

@testitem "Spike-time tiling coefficient" begin
    using IntervalSets
    using LinearAlgebra
    using Distributions
    ts = 0:0.01:100
    t = [abs(_t - round(_t)) < 0.05 ? 1 : 0 for _t in ts][1:(end - 1)]
    t = findall(t .> 0) ./ 100 # Should have a period of 1 second
    t = Timeseries(trues(length(t)), t)
    Δt = 0.025
    c = @test_nowarn sttc(t, t .+ 0.02; Δt)

    t1 = rand(0 .. 10, 200)
    η = 8000.0
    t2 = t1 .+ η .* randn(length(t1)) * Δt
    sort!.([t1, t2])
    @test_nowarn sttc(t1, t2; Δt)

    # Positive semi-definite? Not quite, but almost.
    η = 1
    t1 = findall(rand(Poisson(0.01), 100000) .> 0) ./ 1000
    t2 = findall(rand(Poisson(0.05), 100000) .> 0) ./ 1000
    t3 = vcat(t1 .* η .* randn(length(t1)) * Δt, t2 .* η .* randn(length(t2)) * Δt)
    t4 = vcat(t2 .* η .* randn(length(t2)) * Δt, t1 .* η .* randn(length(t1)) * Δt)
    t5 = vcat(t1 .* η .* randn(length(t1)) * Δt, t1 .* η .* randn(length(t1)) * Δt)
    t6 = vcat(t2 .* η .* randn(length(t2)) * Δt, t2 .* η .* randn(length(t2)) * Δt)
    sort!.([t3, t4, t5, t6])

    ts = [t1, t2, t3, t4, t5, t6]

    is = Iterators.product(ts, ts)
    Λ = [sttc(i...) for i in is]
    λ = eigvals(Λ)
end

@testitem "Spike-time overlap-integral coefficient (stoic)" begin
    using Distances, LinearAlgebra, CairoMakie, StatsBase
    x = randn(1000) |> sort
    y = randn(1000) |> sort
    σ = 0.25
    Δt = σ * 10

    # * Verify the integral of the product of two gaussians
    G = TimeseriesTools.normal
    t1 = 0.025
    t2 = 0.0
    ff(x) = G(t1, σ)(x) * G(t2, σ)(x)
    I1 = sum(ff.(-1:0.001:1)) * 0.001
    I2 = G(t1, sqrt(2) * σ)(t2)
    @test I1 ≈ I2 rtol = 1.0e-6
    # Aw yeah

    D = @test_nowarn closeneighbours(x, y; Δt)
    @test stoic(x, y; Δt, σ) ≈ 1.0 rtol = 5.0e-2

    x = y
    @test stoic(x, y; Δt, σ) == 1.0

    x = rand(0 .. 1000, 1000) |> sort
    y = rand(0 .. 1000, 1000) |> sort
    σ = 100
    Δt = σ * 10
    @test stoic(x, y; Δt, σ) ≈ 1.0 rtol = 0.02
    σ = 0.001
    Δt = σ * 10
    @test stoic(x, y; σ) ≈ 0.0 atol = 1.0e-2

    @test stoic([0.0], [0.0]; σ = 1, normalize = false) ≈ 0.5 / sqrt(π)
    @test stoic([0.0], [1.0]; σ = 1, normalize = false) ≈ 1 / (2 * exp(1 / 4) * sqrt(π))
    @test stoic([0.0, 10.0], [1.0, 10.0]; σ = 1, normalize = false) ≈ 0.50179 rtol = 1.0e-4

    # * Is it positive semi-definite?
    x = [rand(0 .. 100, 100) |> sort for _ in 1:100]
    [_x .= x[22] for _x in x[round.(Int, rand(1 .. length(x), 20))]]
    [
        _x .= sort(x[22] .+ 0.01 .* randn(100))
            for _x in x[round.(Int, rand(1 .. length(x), 20))]
    ]
    [
        _x .= sort(x[22] .+ 0.05 .* randn(100))
            for _x in x[round.(Int, rand(1 .. length(x), 20))]
    ]
    ρ = @test_nowarn pairwise(stoic(; σ = 0.01), x)
    e = eigvals(ρ)
    @test minimum(real.(e)) + 1.0e-10 > 0.0
    @test all(isapprox.(imag.(e), 0.0; atol = 1.0e-10))
end

@testitem "Stoic spike-train length" begin
    using Distances, LinearAlgebra, CairoMakie, StatsBase, Distributions
    # * Set up independent gamma renewal processes and verify stoic scaling with length vs.
    #   kernel width
    Ns = range(start = 100, step = 100, length = 100)
    xs = [gammarenewal(N, 1, 1) for N in Ns]
    ρ = @test_nowarn pairwise(stoic(; σ = 0.01), xs; symmetric = true)
    @test mean(ρ[ρ .!= 1]) ≈ 0 atol = 0.05
    ρ[ρ .== 1] .= NaN

    f = Figure()
    ax = Axis(f[1, 1]; aspect = 1, xlabel = "N₁", ylabel = "N₂")
    p = heatmap!(ax, Ns, Ns, ρ)
    Colorbar(f[1, 2], p, label = "stoic")
end
@testitem "Stoic spike-train fano" begin
    using Distances, LinearAlgebra, CairoMakie, StatsBase, Distributions
    # * Set up independent gamma renewal processes and verify stoic scaling with length vs.
    #   kernel width
    θs = range(start = 0.1, step = 0.01, length = 150)
    xs = [gammarenewal(10000, 1, θ) for θ in θs]
    ρ = pairwise(stoic(; σ = 0.01), xs; symmetric = true)
    ρ[ρ .== 1] .= NaN

    f = Figure(size = (720, 360))
    ax = Axis(f[1, 1]; aspect = 1, xlabel = "θ₁", ylabel = "θ₂")
    p = heatmap!(ax, θs, θs, ρ)
    Colorbar(f[1, 2], p, label = "stoic")
    f

    ρ2 = pairwise(sttc(; Δt = 0.03), xs; symmetric = true)
    ρ2[ρ2 .== 1] .= NaN

    ax = Axis(f[1, 3]; aspect = 1, xlabel = "θ₁", ylabel = "θ₂")
    p = heatmap!(ax, θs, θs, abs.(ρ2))
    Colorbar(f[1, 4], p, label = "|sttc|")

    rowsize!(f.layout, 1, Relative(0.6))
    f
end

# @testitem "Stoic firing rate and fano factor" begin N = 5000

#     fr = range(start = 0.1, stop = 500, length = 100) # 1 the mean ISI θs = range(start =
#     0.1, stop = 2, length = 100) # 1 the mean ISI αs = 1 ./ (fr .* θs)

#     ps = Iterators.product(αs, θs)

#     ρ = zeros(length(fr), length(θs)) n = 50 Threads.@threads for i in 1:n _ρ = map(ps) do
#     (α, θ) x = gammarenewal(N, α, θ) y = gammarenewal(N, α, θ) # sttc(x, y; Δt = 0.025) |>
#     abs stoic(x, y; σ = 0.01) |> abs end ρ .+= _ρ end ρ ./= n # Mean

#     f = Figure()
#     ax = Axis(f[1, 1]; aspect = 1, xlabel = "Mean firing rate", ylabel = "Fano factor")
#     p = heatmap!(ax, fr, θs, ρ)
#     Colorbar(f[1, 2], p, label = "stoic")
#     f
# end

@testitem "gammarenewal from a spike train" begin
    using Distributions, Random
    x = gammarenewal(spiketrain([1, 2, 4]), 2, 0.5)
    @test x isa SpikeTrain
    @test length(x) == 3
    a, b = (gammarenewal(3, 2, 0.5; rng = Xoshiro(1)) for _ in 1:2)
    @test times(a) == times(b)
end

@testitem "convolve: no spikes within range gives zero" begin
    import TimeseriesTools: Timeseries
    t = Timeseries(trues(3), [1.0, 2.0, 3.0])
    g = TimeseriesTools.convolve(t, 0.1; range = 0.5)
    @test g(10.0) == 0.0
    @test g(2.0) > 0
end

@testitem "convolve and closeneighbours use the times of the spikes" begin
    a, b = [1.0, 5.0, 9.0], [1.25, 7.0]
    D = closeneighbours(a, b; Δt = 0.5)
    @test D == [0.25 0; 0 0; 0 0]
    @test closeneighbours(spiketrain(a), spiketrain(b); Δt = 0.5) == D
    binned = Timeseries(in.(0:0.25:9, Ref(a)), 0:0.25:9)
    @test closeneighbours(binned, spiketrain(b); Δt = 0.5) == D
    for range in (0, 1)
        @test TimeseriesTools.convolve(binned, 0.5; range)(1.5) ≈ TimeseriesTools.convolve(spiketrain(a), 0.5; range)(1.5) > 0
    end
    @test TimeseriesTools.convolve(binned, 2.0)(3.0) ≈ sum(TimeseriesTools.normal(2.0).(3.0 .- a))
end

@testitem "Spike spectra on short and two-sided grids" begin
    using Unitful
    x = spiketrain([0.0, 1.0])
    f = 0:0.25:1
    G = abs2.(1 .+ cispi.(-2 .* f)) .* exp.(-(2π * 0.005 .* f) .^ 2)
    expected = 2G ./ ((2sum(G) - G[1]) * step(f))
    @test parent(energyspectrum(x, f)) ≈ expected
    @test all(iszero, powerspectrum(spiketrain(Float64[]), f))
    for method in (:schild, :gaussian)
        @test sum(energyspectrum(x, -1.0:0.5:1; method)) * 0.5 ≈ 2
        @test all(iszero, energyspectrum(x, 0.5:1.0:1.5; method))
        @test_throws ArgumentError energyspectrum(x, 0:0.1:-1; method)
        @test_throws ArgumentError energyspectrum(x, range(0.0; step = 0.0, length = 1); method)
        b = Timeseries(Bool[1, 0, 1], 2:-1:0)
        @test parent(powerspectrum(b, f; method)) ≈ parent(powerspectrum(reverse(b), f; method))
        @test parent(powerspectrum(spiketrain(Int8[-100, 100]), f; method)) ≈ parent(powerspectrum(spiketrain([-100, 100]), f; method))
    end
    X = spiketrain([0.0, 1000.0]u"ms")
    S = energyspectrum(X, f * u"Hz"; method = stoic(; σ = 50u"ms", normalize = false))
    @test parent(S) ≈ parent(energyspectrum(x, f; method = stoic(; σ = 0.05))) * u"s"
    @test all(isfinite, energyspectrum(Timeseries(collect(1.0:8), (1:8)u"s")))
    @test all(isfinite, energyspectrum(Timeseries([1.0, 2.0], (1:2)u"s"), 0u"Hz"))
    @test_throws ArgumentError energyspectrum(Timeseries([1.0], 1:1))
end

@testitem "Spike spectra of long trains" begin
    using Random, Statistics, Unitful
    fs = 0:0.5:49.5
    s = cumsum(randexp(Xoshiro(1), 4000) ./ 20) # A constant rate of 20 Hz for 200 s
    G = exp.(-(0.01π .* fs) .^ 2)
    flat = (parent(energyspectrum(spiketrain(s), fs)) ./ G)[2:end]
    @test std(flat) < 0.15mean(flat) # The periodogram of the whole train gives about 1
    @test maximum(flat) < 1.6mean(flat)
    @test energyspectrum(spiketrain(s), fs; method = :schild)[2:end] |> v -> std(v) > 0.7mean(v)

    for f0 in (10.0, 10.1, 10.25, 10.4) # Rhythms at and between the frequencies
        r = (0:1999) ./ f0 .+ 0.002 .* randn(Xoshiro(7), 2000)
        x = spiketrain(sort([r; s[s .< maximum(r)]]))
        S = powerspectrum(x, fs)
        band = S[𝑓(2 .. 18)]
        @test abs(freqs(band)[argmax(parent(band))] - f0) ≤ 0.25
        @test maximum(band) > 5median(band)
        E = energyspectrum(x, fs)
        @test (2sum(E) - E[1]) * step(fs) ≈ length(x)
    end

    # A spike at the edge of a segment stays there despite rounding: (4.001 - 2.001) / 2 > 1
    k = [2001, 2501, 4001, 4701]
    @test parent(energyspectrum(spiketrain(k ./ 1000), fs)) ≈ ustrip.(u"s", parent(energyspectrum(spiketrain(k * u"ms"), fs * u"Hz")))

    # Segments of 2 s, closed on the right
    a = [0.0, 0.5, 2.0, 2.25, 3.5, 7.0]
    P = sum(b -> abs2.([sum(cispi.(-2f .* b)) for f in fs]), (a[1:3], a[4:5], a[6:6])) .* G
    expected = 6P ./ ((2sum(P) - P[1]) * step(fs))
    @test parent(energyspectrum(spiketrain(a), fs)) ≈ expected
    @test parent(energyspectrum(spiketrain(a .+ 2^30), fs)) ≈ expected
    @test parent(energyspectrum(reverse(spiketrain(a)), fs)) ≈ expected
    @test parent(energyspectrum(spiketrain(1000a * u"ms"), fs * u"Hz")) ≈ expected * u"s"
end

@testitem "Spike windows and kernels" begin
    using Unitful, SparseArrays
    # Pairs at the end of the window, where 1.1 == 1.0 + 0.1 but 1.1 - 1.0 > 0.1
    @test nnz(closeneighbours([1.1], [1.0]; Δt = 0.1)) == nnz(closeneighbours([1.0], [1.1]; Δt = 0.1)) == 1
    @test stoic([1.1], [1.0]; σ = 0.1, Δt = 0.1) ≈ exp(-1 / 4)
    @test nnz(closeneighbours([1.1]u"s", [1.0]u"s"; Δt = 0.1u"s")) == 1
    @test nnz(closeneighbours([1.1], [1.0]; Δt = 0.09)) == 0
    ticks = 1:200
    n = [count(j -> (k + j) / 1000 ≤ k / 1000 + 0.005 && k + j in ticks, 1:5) for k in ticks]
    @test nnz(closeneighbours(ticks ./ 1000, ticks ./ 1000; Δt = 0.005)) == length(ticks) + 2sum(n)
    @test stoic(Int8[-100], Int8[100]; σ = 100) ≈ exp(-1)
    @test closeneighbours(Int8[-100], Int8[100]; Δt = 200)[1, 1] == 200
    @test closeneighbours(Real[1], Real[1.5]; Δt = 1)[1, 1] == 0.5
    @test closeneighbours(Int8[127], Int8[117]; Δt = Int8(10))[1, 1] == 10
    @test iszero(closeneighbours(Float32[1.0e8], Float32[1.0e8 + 8]; Δt = 5.0f0)[1, 1])
    @test closeneighbours(spiketrain([1.0]u"s"), spiketrain([1001]u"ms"); Δt = 5u"ms")[1, 1] ≈ 1u"ms"
    @test sttc([0.1], [0.4]; Δt = 0.3) == 1
    @test sttc([2^55], [2^55 + 1]; Δt = 0) == 0
    a = [0.0, 0.5]
    @test stoic(a, a; σ = 1, kpi = σ -> d -> iszero(d) ? 1 : exp(-d), normalize = false) ≈ 2 + 2exp(-0.5)
    xs = [a, a .+ 1]
    for f in (sttc, stoic)
        @test f(xs; τ = 1) == [f(x, y .+ 1) for x in xs, y in xs]
        @test f(a * u"s", a * u"s") ≈ f(a, a)
    end
    y = Timeseries(Bool[0, 1, 0], (0:2)u"s")
    @test TimeseriesTools.convolve(y, 1u"s"; range = 2u"s")(0u"s") ≈ TimeseriesTools.normal(1u"s")(1u"s")
    @test unit(TimeseriesTools.convolve(y, 1u"s"; range = 2u"s")(5u"s")) == u"s^-1"
    @test TimeseriesTools.convolve(spiketrain(UInt8[2]), 1; range = 2)(UInt8(1)) > 0
end

@testitem "Matrices of spike-train correlations" begin
    xs = [[0.0, 0.5], [0.01, 1.5], [0.0, 2.0, 2.02]]
    X = ToolsArray(xs, Var([:a, :b, :c]))
    for f in (sttc, stoic)
        C = [f(x, y) for x in xs, y in xs]
        @test f(xs) ≈ parent(f(X)) ≈ C
        @test parent(f(X, X[1:2])) ≈ C[:, 1:2]
        @test collect.(lookup(f(X, X[1:2]))) == ([:a, :b, :c], [:a, :b])
        @test collect.(lookup(f(X))) == ([:a, :b, :c], [:a, :b, :c])
    end
    @test sttc(Float64[], [1.0]) == 0
end

@testitem "Fano factor" begin
    using Distributions, Random, Statistics, Unitful
    ts = [0, 1, 1.5, 2, 5, 6]
    counts = [[1, 2, 1, 0, 0, 1], [3, 1, 1]] # in bins of width 1 and 2; the last spike closes the last bin
    F = [var(c) / mean(c) for c in counts]
    @test fano_factor(ts, 2) ≈ fano_factor(spiketrain(ts), 2) ≈ F[2]
    @test fano_factor(ts, [1, 2]) ≈ fano_factor(spiketrain(ts), [1, 2]) ≈ F
    @test times(fano_factor(ts, [1, 2])) == [1, 2]
    @test fano_factor([ts, 2ts], 2) ≈ [F[2], F[1]]
    @test fano_factor([ts, 2ts], [2])[1, :] ≈ [F[2], F[1]]
    @test TimeseriesTools.rates(ts, 2) == [1.5, 0.5, 0.5]

    x = gammarenewal(100_000, 4, 0.25; rng = Xoshiro(1)) # the variance of the intervals is 1/4 of their squared mean
    @test fano_factor(x, 20) ≈ 0.25 rtol = 0.1
    widths = times(fano_factor(x[1:1000])) # from the mean interval to a tenth of the duration
    @test length(widths) == 100
    @test [first(widths), last(widths)] ≈ duration(x[1:1000]) .* [1 / 999, 1 / 10]

    mixed = Quantity[0u"s", 1000u"ms", 1.5u"s", 2u"s", 5000u"ms", 6u"s"]
    for us in (ts * u"s", spiketrain(ts * u"s"), mixed)
        @test fano_factor(us, 2u"s") == fano_factor(us, 2000u"ms") == fano_factor(ts, 2)
        @test parent(fano_factor(us)) == parent(fano_factor(ts))
        @test times(fano_factor(us)) == times(fano_factor(ts)) * u"s"
        @test times(fano_factor(us, [1000, 2000]u"ms")) == [1, 2]u"s"
    end
    @test fano_factor([1, 3, 4, 9]u"s", 500u"ms") == fano_factor([1, 3, 4, 9], 0.5)
    @test fano_factor([1000, 3000, 4000, 9000]u"ms", 0.5u"s") == fano_factor([1, 3, 4, 9], 0.5)
    @test TimeseriesTools.rates(ts * u"s", 2000u"ms") == [1.5, 0.5, 0.5]u"s^-1"
    @test_throws Unitful.DimensionError fano_factor(ts * u"s", 2)
    clock = (0:9:90) .// 1000 # each spike lies on the edge of a bin
    @test fano_factor(clock * u"s", 9u"ms") == fano_factor(float(clock) * u"s", 9.0u"ms") == 0
end
