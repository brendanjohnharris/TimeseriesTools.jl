using FFTW
using Statistics
using Unitful
using StatsAPI
using StatsBase
using ComponentArrays

import TimeseriesBase.Operators.𝒯

export spectrum, energyspectrum, powerspectrum, _energyspectrum, _powerspectrum,
    colorednoise, logsample, logbin

function _periodogram(
        x::AbstractVector, fs::Number,
        f_min::Number = fs / clamp(size(x, 1) ÷ 4, 2, 1000); padding = 0,
        kwargs...
    )
    n = length(x)
    n ≥ 2 || throw(ArgumentError("a periodogram needs at least two samples"))
    fs isa Quantity && f_min isa Quantity && (f_min = uconvert(unit(fs), f_min))
    validfreqs = rfftfreq(n, fs)
    isfinite(f_min) || throw(ArgumentError("frequency spacing must be finite"))
    if iszero(f_min)
        f_min = validfreqs[2]
        nfft = floor(Int, n / 2) * 2
    else
        nfft = ceil(Int, ustripall(fs) / ustripall(f_min))
    end
    if ustripall(f_min) < ustripall(validfreqs[2])
        throw(DomainError(f_min, "Cannot resolve an `f_min` of $f_min"))
    end

    isodd(nfft) && (nfft += 1)
    isodd(padding) && (padding += 1)
    nfft = nfft - padding
    overlap = nfft ÷ 2
    2 ≤ nfft ≤ n || throw(ArgumentError("invalid window length after padding"))
    hann_window = nfft == 2 ? ones(2) : 0.5 .- 0.5 .* cos.(2 * π * (0:(nfft - 1)) / (nfft - 1))
    A = sum(hann_window .^ 2)
    n_segments = floor(Int, (n - nfft) / (nfft - overlap) + 1)

    # Get the type of the spectrum
    u = unit(eltype(x)) / unit(fs)
    S̄ = zeros((nfft + padding) ÷ 2 + 1, n_segments) * u^2
    @debug "Calculating spectrum for $n_segments segments of length $(nfft + padding)"
    for i in 1:n_segments
        start_idx = (i - 1) * (nfft - overlap) + 1
        end_idx = start_idx + nfft - 1
        segment = x[start_idx:end_idx] .* hann_window
        if padding > 0
            dt = samplingperiod(segment)
            padts = range(
                start = minimum(times(segment)) + dt, step = dt,
                length = padding + length(segment)
            )
            segment = Timeseries(
                [segment.data; zeros(padding) * unit(eltype(segment))],
                padts
            )
        end

        y = rfft(segment) / (nfft + padding)
        y |> eltype |> unit == NoUnits && (y = y * u)
        S̄[:, i] .= (abs.(y) .^ 2) / A
    end

    # Calculate the frequencies
    freqs = range((0)unit(fs), stop = fs / 2, length = size(S̄, 1))
    df = step(freqs)

    # Normalize the mean energy spectrum to obey Parseval's theorem
    meanS̄ = mean(S̄, dims = 2)
    iszero(sum(meanS̄)) && return Spectrum(freqs, Dim{:window}(1:n_segments), S̄; kwargs...)
    S̄ = S̄ ./ ustripall((sum(meanS̄) - 0.5 .* meanS̄[1]) .* df) # Subtract the zero frequency component twice, so that it doesn't bias when we divide by a half
    S̄ = 0.5 * S̄ * ustripall(sum(x .^ 2) ./ fs) # Normalized to have total energy equal to energy of signal. Ala parseval. 0.5 because we only return the positive half of the spectrum.
    return Spectrum(freqs, Dim{:window}(1:n_segments), S̄; kwargs...)
end

"""
    _energyspectrum(x::RegularTimeseries, f_min=samplingrate(x)/clamp(size(x, 1)÷4, 2, 1000))

Computes the energy spectrum of a regularly sampled time series `x` with an optional minimum frequency `f_min`.
"""
function _energyspectrum(
        x::typeintersect(RegularTimeseries, UnivariateTimeseries),
        f_min::Number = samplingrate(x) / clamp(size(x, 1) ÷ 4, 2, 1000);
        kwargs...
    )
    return _periodogram(x, samplingrate(x), f_min; kwargs...)
end

"""
    _energyspectrum(x::RegularTimeseries, f_min=samplingrate(x)/clamp(size(x, 1)÷4, 2, 1000))

Computes the energy spectrum of a time series using the fast Fourier transform.

If `f_min > 0`, the energy spectrum is calculated for windows of the time series determined by `f_min`,  the minimum frequency that will be resolved in the spectrum.
If `f_min > 0`, the second dimension of the output will correspond to the windows. For an averaged periodogram, see [`energyspectrum`](@ref).

If the input time series is a [`UnitfulTimeseries`](@ref), the frequency will also have units.
Moreover if the elements of `x` are unitful, so are the elements of the spectrum.

# Examples
```jldoctest
julia> using TimeseriesTools

julia> t = range(0.0, stop=1.0, length=1000);

julia> x = sin.(2 * π * 5 * t);

julia> ts = Timeseries(x, t);

julia> S = _energyspectrum(ts);

julia> S isa MultivariateSpectrum
true
```
"""
function _energyspectrum(x::MultivariateTimeseries, args...; kwargs...)
    X = [
        _energyspectrum(_x, args...; kwargs...)
            for _x in eachslice(x, dims = 2)
    ]
    return ToolsArray(X, dims(x, 2)) |> stack
end

"""
    energyspectrum(x::RegularTimeseries, f_min=samplingrate(x)/clamp(size(x, 1)÷4, 2, 1000); kwargs...)

    energyspectrum(x::UnivariateSpikeTrain, frequencies; method = :gaussian, σ = 0.005)

Computes the average energy spectrum of a regularly sampled time series `x`.
At least two samples are required. Two-sample windows use equal weights.
`f_min` determines the minimum frequency that will be resolved in the spectrum.
See [`_energyspectrum`](@ref).

For spikes, supply a range with finite nonzero spacing or a pair of spacing and
upper frequency. The default averages the periodograms of consecutive segments of the
train, each as long as the inverse of the frequency spacing, so that a rhythm between two
frequencies appears at both. The mean rate then reaches only the frequency 0, unless the range
misses the multiples of its spacing. The average is multiplied by the squared Fourier
amplitude of a Gaussian of width `σ` (5 ms by default for unitful times). Use
`method = :schild` for the periodogram of the whole train, without the Gaussian. A function computes the overlap with
a shifted train on a sampled lag grid, and requires a range starting at zero. Set `σ` to the width of its
kernel, since the lags are at most `σ / 2` apart: `energyspectrum(x, f; method = stoic(; σ = 5), σ = 5)`.
Normalization counts missing mirror frequencies and gives the number of spikes
as integrated energy. A band of spectral zeros returns zeros.
"""
function energyspectrum(x, args...; kwargs...)
    return dropdims(
        mean(_energyspectrum(x, args...; kwargs...), dims = Dim{:window});
        dims = Dim{:window}
    )
end

"""
    _powerspectrum(x::AbstractTimeseries, f_min=samplingrate(x)/clamp(size(x, 1)÷4, 2, 1000); kwargs...)

Computes the power spectrum of a time series `x` in Welch periodogram windows.
Note that the `_powerspectrum` is simply the [`_energyspectrum`](@ref) divided by the duration of `x`.
See [`_energyspectrum`](@ref).
"""
function _powerspectrum(x::AbstractTimeseries, args...; kwargs...)
    S̄ = _energyspectrum(x, args...; kwargs...)
    if x isa SpikeTrain
        t = times(x)
        isempty(t) && return S̄ ./ oneunit(eltype(t))
        return S̄ ./ abs(_spiketime(last(t)) - _spiketime(first(t)))
    end
    return S̄ ./ duration(x)
end

"""
    powerspectrum(x::AbstractTimeseries, f_min=samplingrate(x)/clamp(size(x, 1)÷4, 2, 1000); kwargs...)

    powerspectrum(x::UnivariateSpikeTrain, frequencies; kwargs...)

Computes the average power spectrum using Welch windows. For spikes, divide
[`energyspectrum`](@ref) by the elapsed time between the lookup endpoints.
"""
function powerspectrum(x::AbstractTimeseries, args...; kwargs...)
    return dropdims(
        mean(_powerspectrum(x, args...; kwargs...), dims = Dim{:window});
        dims = Dim{:window}
    )
end

spectrum = powerspectrum

"""
    colorednoise(ts::AbstractRange; α=2.0)

Generate a colored-noise time series with a specified power-law exponent `α` on the given times `ts`.

# Arguments
- `ts`: An `AbstractRange` representing the time range of the generated noise.
- `α`: The power-law exponent of the colored noise, which will have a spectrum given by 1/f^α. Defaults to 2.0.

# Returns
- A [`Timeseries`](@ref) containing the generated colored noise.

# Example

```julia
using TimeseriesTools
pink_noise = colorednoise(1:0.01:10; α=1.0)
pink_noise isa RegularTimeseries
```
"""
function colorednoise(
        ts::AbstractRange{T}, args...; α = 2.0,
        kwargs...
    ) where {T}
    u = unit(T)
    ts = T <: Quantity ? ustrip(ts) : ts
    dt = step(ts)
    f = rfftfreq(length(ts), dt)
    x̂ = sqrt.(1.0 ./ f .^ α) .* exp.(2π .* rand(length(f)) * im)
    x̂[1] = 0
    x = irfft(x̂, length(ts))
    dt = length(ts) * step(f)
    t = range(0, (length(x) - 1) * dt, length = length(x))
    @assert all(t .+ first(ts) .≈ ts)
    return Timeseries(x, ts * u, args...; kwargs...)
end

function spikefft(t::AbstractVector, ::Val{:schild})
    # AN EFFICIENT METHOD FOR THE FOURIER TRANSFORM OF A NEURONAL  SPIKE  TRAIN
    # Schild 1982
    @debug "Calculating spike FFT using :schild method"
    return f -> sum(s -> cispi(uconvert(NoUnits, -2.0 * f * s)), t; init = 0.0im)
end

spikefft(fs, t::AbstractVector, method) = spikefft(t, method).(fs)

"""
    spikefft(fs, t::UnivariateSpikeTrain, method = :schild)
    spikefft(fs, t::AbstractVector, ::Val{:schild})

Fourier transform of a spike train at the frequencies `fs`: the sum of `exp(-2πi f tₖ)` over
spike times `tₖ`, computed directly from the spike times rather than from a binned signal
(Schild, 1982). Returns a complex [`Spectrum`](@ref) for a univariate spike train, or a vector for a
vector of spike times; for a single frequency, a complex number. `abs2` of the result, divided by the
duration, is the periodogram.
"""
function spikefft(fs, t::UnivariateSpikeTrain, method = :schild)
    any(t) || error("Spike train contains no spikes")
    F = spikefft(times(t[t]), Val(method))
    return fs isa Number ? F(fs) : Spectrum(fs, F.(fs))
end

# Times since the first spike, split into segments of length `L` that hold at least one spike
function _segments(t, L)
    t = sort(_spiketime.(t))
    t = float.(t .- first(t))
    k = max.(1, ceil.(Int, uconvert.(NoUnits, t ./ L) .- 1.0e-6)) # A spike on an edge belongs to the segment before, despite rounding
    return [view(t, searchsorted(k, i)) for i in unique(k)]
end

function _energyspectrum(
        x::SpikeTrain{T, 1} where {T}, frange::AbstractRange;
        method = :gaussian, σ = eltype(spiketimes(x)) <: Quantity ? 0.005u"s" : 0.005, kwargs...
    )
    t = spiketimes(x)
    n = length(t)
    df = abs(step(frange))
    nfft = length(frange)
    nfft > 0 && isfinite(df) && !iszero(df) || throw(ArgumentError("expected a nonempty range with finite nonzero spacing"))

    u = unit(eltype(t))
    n == 0 && return Spectrum(frange, Dim{:window}([1]), zeros(nfft, 1) * u; kwargs...)
    if method isa Function
        σ > zero(σ) || throw(ArgumentError("`σ` must be positive"))
        iszero(first(frange)) || throw(ArgumentError("the frequencies must start at 0 for an overlap function"))
        first(times(x)) > last(times(x)) && (x = reverse(x))
        m = max(2nfft - 1, ceil(Int, 2 / uconvert(NoUnits, σ * df))) # Resolve narrow overlaps even at low frequencies
        τs = (-(m ÷ 2):((m - 1) ÷ 2)) ./ (m * df)
        ρ = [method(x, 𝒯(τ)(x)) for τ in τs]
        S̄ = abs.(rfft(ustripall(ρ)))[1:nfft]
    elseif method === :gaussian
        S̄ = sum(s -> abs2.(spikefft(frange, s, Val(:schild))), _segments(t, inv(df)))
        maximum(S̄) ≤ (n * eps(Float64))^2 && fill!(S̄, 0)
        S̄ .*= exp.(-(2π .* uconvert.(NoUnits, σ .* frange)) .^ 2)
    else
        S̄ = abs2.(spikefft(frange, t, Val(method)))
        maximum(S̄) ≤ (n * eps(Float64))^2 && fill!(S̄, 0)
    end

    E = sum((-f in frange ? s : 2s) for (f, s) in zip(frange, S̄)) * df
    S̄ = iszero(E) ? zeros(nfft) * u : uconvert.(u, n .* S̄ ./ E)
    return Spectrum(frange, Dim{:window}([1]), Matrix(S̄')'; kwargs...)
end

function _energyspectrum(x::SpikeTrain{T, 1} where {T}, frange::Tuple; kwargs...)
    return _energyspectrum(x, zero(first(frange)):first(frange):last(frange); kwargs...)
end

"""
    logbin(s::AbstractDimVector)

Group a spectrum `s` (positive, ascending frequency lookup) into bins of equal width in log-10
frequency. Returns the grouped spectrum, with each bin's lookup value set to its geometric
(log-space) centre. The bin width is the spacing of the original frequencies in log space, so
low-frequency decades (sparsely sampled on a linear grid) keep their points while dense
high-frequency decades are collapsed into bins. See [`logsample`](@ref) to reduce each bin.
"""
function logbin(_s::AbstractDimVector{T, D}) where {T, d, D <: Tuple{<:d}}
    __f = lookup(_s, 1)
    if first(__f) <= 0
        throw(ArgumentError("Frequencies must be positive"))
    end
    if !issorted(__f)
        throw(ArgumentError("Frequencies must be ascending"))
    end
    _s = set(_s, d => map(log10, __f))
    _f = lookup(_s, 1)

    df = _f[2] - _f[1] # The smallest sensible binning
    f = range(first(_f) - df / 2, stop = last(_f), step = df)
    bins = intervals(f)
    s = groupby(_s, d => Bins(bins))
    ds = set(dims(s), d => map(exp10, mean.(bins)))
    return rebuild(s; dims = ds)
end

"""
    logsample(s::AbstractDimArray, average = geomean)

Resample a spectrum `s` onto a logarithmically-spaced frequency grid: bin into equal-width
log-10 frequency bins (see [`logbin`](@ref)) and reduce each bin with `average` (the geometric
mean by default, i.e. the arithmetic mean in log space).

This equalises the sample density across decades and averages down high-frequency noise. It is
the recommended preprocessing before fitting a [`MAPPLE`](@ref) model to a measured spectrum: the
MAPPLE loss is an unweighted sum of squared log-residuals, so without log-sampling the densely-
and noisily-sampled high-frequency decades dominate the fit. Use `average = mean` for the
arithmetic (rather than geometric) mean within each bin.
"""
function logsample(s::A, average = geomean) where {A <: AbstractDimArray}
    return map(logbin(s)) do _s
        average(_s)
    end
end
