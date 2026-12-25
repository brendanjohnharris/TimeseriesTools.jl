module DSPExt

using TimeseriesTools
using DimensionalData
using Unitful
using IntervalSets
import TimeseriesTools: bandpass, highpass, lowpass, isoamplitude, phasestitch,
    instantaneousfreq, analyticphase, analyticamplitude, downsample
import TimeseriesTools.TimeseriesBase.Utils: stitch
import DSP
import DSP: hilbert, Bandpass, digitalfilter, filtfilt, unwrap!

hilbert(X::AbstractTimeseries) = set(X, hilbert(ustripall(X.data)) * unit(eltype(X.data)))

analyticphase(x) = x |> hilbert .|> angle
analyticamplitude(x) = x |> hilbert .|> abs
function instantaneousfreq(x)
    y = analyticphase(x)
    unwrap!(y; dims = 1)
    return centralderiv(y) ./ (2π) # Out-of-place, since a unitful time step changes the eltype
end

## Bandpass filters
function bandpass(
        x::AbstractArray, fs::A,
        pass::AbstractVector{B};
        designmethod = DSP.Butterworth(4)
    ) where {A <: Real, B <: Real}
    # Normalize to Nyquist upfront so we don't depend on DSP's `Bandpass(...; fs)`
    # kwarg, which was removed in DSP 0.8.
    Wn = 2 .* pass ./ abs(fs)
    f = x -> DSP.filtfilt(digitalfilter(DSP.Bandpass(Wn...), designmethod), x)
    return mapslices(f, x; dims = 1)
end
function bandpass(
        x::AbstractArray, fs::A,
        pass::AbstractVector{B};
        designmethod = DSP.Butterworth(4)
    ) where {A <: Quantity, B <: Quantity}
    Wn = 2 .* uconvert.(NoUnits, pass ./ abs(fs))
    f = x -> DSP.filtfilt(
        digitalfilter(DSP.Bandpass(Wn...), designmethod),
        ustripall.(x)
    ) * unit(eltype(x))
    return mapslices(f, x; dims = 1)
end

function bandpass(
        x::AbstractDimArray, fs::A,
        pass::AbstractVector{B};
        kwargs...
    ) where {A <: Quantity, B <: Quantity}
    return set(x, bandpass(x.data, fs, pass; kwargs...))
end
function bandpass(
        x::AbstractDimArray, fs::A,
        pass::AbstractVector{B}; kwargs...
    ) where {A <: Real, B <: Real}
    return set(x, bandpass(x.data, fs, pass; kwargs...))
end

function bandpass(x::RegularTimeseries, pass::AbstractVector; kwargs...)
    return bandpass(x, samplingrate(x), pass; kwargs...)
end

bandpass(x, pass::Tuple{Number, Number}; kwargs...) = bandpass(x, collect(promote(pass...)); kwargs...)
bandpass(x, fs, pass::Tuple{Number, Number}; kwargs...) = bandpass(x, fs, collect(promote(pass...)); kwargs...)
bandpass(x, pass::AbstractInterval; kwargs...) = bandpass(x, extrema(pass); kwargs...)
bandpass(x, fs, pass::AbstractInterval; kwargs...) = bandpass(x, fs, extrema(pass); kwargs...)

## Other filters
function highpass(
        x::AbstractArray, fs::A,
        pass::B;
        designmethod = DSP.Butterworth(4)
    ) where {A <: Real, B <: Real}
    # Normalize to Nyquist upfront; DSP 0.8 removed the `; fs` kwarg on Highpass.
    Wn = 2 * pass / abs(fs)
    return DSP.filtfilt(digitalfilter(DSP.Highpass(Wn), designmethod), x)
end
function highpass(
        x::AbstractArray, fs::A,
        pass::B;
        designmethod = DSP.Butterworth(4)
    ) where {A <: Quantity, B <: Quantity}
    Wn = 2 * uconvert(NoUnits, pass / abs(fs))
    return DSP.filtfilt(
        digitalfilter(DSP.Highpass(Wn), designmethod),
        ustripall(x)
    ) * unit(eltype(x))
end
function highpass(
        x::AbstractDimArray, fs::A,
        pass::B;
        kwargs...
    ) where {A <: Quantity, B <: Quantity}
    return set(x, highpass(x.data, fs, pass; kwargs...))
end
function highpass(
        x::AbstractDimArray, fs::A,
        pass::B; kwargs...
    ) where {A <: Real, B <: Real}
    return set(x, highpass(x.data, fs, pass; kwargs...))
end
function highpass(x::RegularTimeseries, pass::Number; kwargs...)
    return highpass(x, samplingrate(x), pass; kwargs...)
end

function lowpass(
        x::AbstractArray, fs::A,
        pass::B;
        designmethod = DSP.Butterworth(4)
    ) where {A <: Real, B <: Real}
    # Normalize to Nyquist upfront; DSP 0.8 removed the `; fs` kwarg on Lowpass.
    Wn = 2 * pass / abs(fs)
    return DSP.filtfilt(digitalfilter(DSP.Lowpass(Wn), designmethod), x)
end
function lowpass(
        x::AbstractArray, fs::A,
        pass::B;
        designmethod = DSP.Butterworth(4)
    ) where {A <: Quantity, B <: Quantity}
    Wn = 2 * uconvert(NoUnits, pass / abs(fs))
    return DSP.filtfilt(
        digitalfilter(DSP.Lowpass(Wn), designmethod),
        ustripall(x)
    ) * unit(eltype(x))
end
function lowpass(
        x::AbstractDimArray, fs::A,
        pass::B;
        kwargs...
    ) where {A <: Quantity, B <: Quantity}
    return set(x, lowpass(x.data, fs, pass; kwargs...))
end
function lowpass(
        x::AbstractDimArray, fs::A,
        pass::B; kwargs...
    ) where {A <: Real, B <: Real}
    return set(x, lowpass(x.data, fs, pass; kwargs...))
end
function lowpass(x::RegularTimeseries, pass::Number; kwargs...)
    return lowpass(x, samplingrate(x), pass; kwargs...)
end

## Other utilities
TimeseriesTools.isoamplitude(x::AbstractVector) = real.(sign.(hilbert(ustrip.(x)))) # cos of the phase; 0 for silence
function TimeseriesTools.isoamplitude(x::AbstractArray; dims = 1)
    return mapslices(TimeseriesTools.isoamplitude, x; dims)
end

phasewrap(ϕ::Number) = mod(ϕ + π, 2π) - π

# Samples to discard at an interface: a fraction `trim` of `n`, validated so a slice never starts at
# index 0 or runs backwards.
function _trimcount(n, trim)
    0 ≤ trim < 0.5 || throw(ArgumentError("trim must satisfy 0 ≤ trim < 0.5 (got $trim)"))
    return floor(Int, n * trim)
end

function _phasestitch(a::Tuple, b::Tuple; tol = 0.05, trim = 0.1) # a = (LFP1, PHI1)
    x, xp = a
    y, yp = b

    # Drop a fraction `trim` of the samples at each interface to suppress Hilbert edge effects.
    # This is a coarse heuristic; tune `trim` (or pre-window the inputs) for edge-sensitive uses.
    c = _trimcount(length(xp), trim)
    x = x[1:(end - c)]
    xp = xp[1:(end - c)]
    c = _trimcount(length(yp), trim)
    y = y[(c + 1):end]
    yp = yp[(c + 1):end]

    idxs = 0 .< (yp .- xp[end]) .< tol # Phase is close in value
    i = findfirst(idxs)
    if isnothing(i)
        _, ix = findmin(abs.(yp .- xp[end]))
        ss = (yp .- xp[end])
        @warn "No matching phases found. b is of length $(length(b[1])). The final phase of a is $(xp[end]). The extrema of phases in b is $(extrema(yp)). The smallest difference in phase is $(ss[ix]), at index $ix."
        return a
    else
        x = stitch(x, y[i:end])
        xp = stitch(xp, yp[i:end])
    end
    return x
end

function phasestitch(a::UnivariateTimeseries, b::UnivariateTimeseries; kwargs...)
    pha = hilbert(a) .|> angle
    phb = hilbert(b) .|> angle
    return _phasestitch((a, pha), (b, phb); kwargs...)
end

"""
    phasestitch(a::UnivariateTimeseries, b::UnivariateTimeseries, [pass]; kwargs...)

Perform phase stitching on two univariate time series `a` and `b` using a specified frequency passband `pass`.
The function applies a bandpass filter to both time series, computes the phase using the Hilbert transform, and then stitches the phases together.

# Arguments
- `a::UnivariateTimeseries`: The first univariate time series.
- `b::UnivariateTimeseries`: The second univariate time series.
- `pass`: The frequency passband for the bandpass filter.

# Keyword Arguments
- `kwargs...`: Additional keyword arguments to be passed to the `_phasestitch` function.

# Returns
- The stitched time series.

"""
function phasestitch(a::UnivariateTimeseries, b::UnivariateTimeseries, pass; kwargs...)
    _a = bandpass(a, pass)
    _b = bandpass(b, pass)
    pha = hilbert(_a) .|> angle
    phb = hilbert(_b) .|> angle
    return _phasestitch((a, pha), (b, phb); kwargs...)
end

"""
    phasestitch(X::Union{Tuple, AbstractVector}, [P]; tol = 0.05, trim = 0.1)

Discard a fraction `trim` at each end, then match each segment to the last
phase of the last retained segment. Warn and skip a segment if no phase matches.

## Arguments
- `X`: A tuple or vector of univariate time series.
- `P`: Optional. The phase information of the time series. If not provided, it will be calculated using the Hilbert transform.
- `tol`: Optional. The tolerance for matching phases. Default is 0.05.
- `trim`: Optional. The fraction of samples discarded at both ends of every series to suppress Hilbert edge effects. Default is 0.1.

## Returns
- A single univariate time series obtained by stitching together the input time series.
"""
function TimeseriesTools.phasestitch(
        X::Union{
            Tuple{Vararg{UnivariateTimeseries}},
            AbstractVector{<:UnivariateTimeseries},
        },
        P = [hilbert(x) .|> angle for x in X]; tol = 0.05, trim = 0.1
    )
    _a = deepcopy(X)
    _ap = deepcopy(P)
    a = []
    ap = []
    aa = []

    # Drop a fraction `trim` of the samples at each interface to suppress Hilbert edge effects.
    for i in eachindex(_a)
        c = _trimcount(length(_a[i]), trim)
        push!(a, _a[i][(c + 1):(end - c)])
        push!(ap, _ap[i][(c + 1):(end - c)])
    end

    # Now match phases, ready for stitching. The first segment is always kept whole; each
    # later one contributes the tail that starts where its phase meets the end of the last.
    # Seeding `aa` here also keeps the reduction below total: a run where nothing matches
    # would otherwise reduce over an empty collection and throw.
    isempty(a) || push!(aa, a[1])
    last_kept = 1
    for i in collect(eachindex(a))[2:end]
        y = a[i]
        xp = ap[last_kept]
        yp = ap[i]

        idxs = -tol .< (yp .- xp[end]) .< tol
        idx = findfirst(idxs)
        if isnothing(idx)
            _, ix = findmin(abs.(yp .- xp[end]))
            ss = (yp .- xp[end])
            @warn "No matching phases found. y is of length $(length(y)). The final phase of x is $(xp[end]). The extrema of phases in y is $(extrema(yp)). The smallest difference in phase is $(ss[ix]), at index $ix."
        else
            push!(aa, y[idx:end])
            last_kept = i
        end
    end
    return reduce(stitch, aa)
end

function phasestitch(
        X::Union{
            Tuple{Vararg{UnivariateTimeseries}},
            AbstractVector{<:UnivariateTimeseries},
        },
        pass::Union{Tuple{Number, Number}, AbstractVector{<:Number}}; kwargs...
    )
    a = bandpass.(X, [pass])
    P = [hilbert(x) .|> angle for x in a] # Bandpass for phases only
    return phasestitch(X, P; kwargs...)
end

"""
    downsample(x::RegularTimeseries, factor::Integer; antialias = true)

Reduce the sampling rate of `x` by an integer `factor`, returning a series regularly
sampled at `samplingrate(x) / factor`. Operates along the time (first) dimension; other
dimensions are carried through unchanged.

`antialias` selects between two distinct intents:

- `antialias = true` (default): apply an anti-aliasing FIR filter (`DSP.resample`) *before*
  decimating, so content above the new Nyquist (`samplingrate(x) / 2factor`) is suppressed
  rather than folded back into the retained band. Use this when you want a faithful
  lower-rate *representation* of the low-frequency band.
- `antialias = false`: plain decimation (`x[1:factor:end]`), no filtering. Use this when you
  want to *simulate having physically sampled the process at the lower rate*, aliasing and
  all; the fold-back is the acquisition behaviour you are reproducing.

Prefer this over `resample` onto a coarser grid, which subsamples a fitted interpolant
without anti-aliasing. For *increasing* the rate see [`upsample`](@ref).
"""
function downsample(x::RegularTimeseries, factor::Integer; antialias = true)
    factor ≥ 1 || throw(ArgumentError("downsample factor must be a positive integer"))
    factor == 1 && return x
    u = unit(eltype(x))
    raw = ustripall(parent(x))
    # `DSP.resample` applies a polyphase anti-aliasing FIR filter, then decimates.
    op = antialias ? (c -> DSP.resample(c, 1 // factor)) : (c -> c[1:factor:end])
    data = mapslices(op, raw; dims = 1)
    t = DimensionalData.dims(x, 1)
    newt = rebuild(t, range(start = first(t), step = step(t) * factor, length = size(data, 1)))
    otherdims = ntuple(i -> DimensionalData.dims(x, i + 1), ndims(x) - 1)
    # `format` gives the new time axis a `Sampled`/`Regular` lookup, as the `ToolsArray` constructor would.
    newdims = DimensionalData.Dimensions.format((newt, otherdims...), data)
    return rebuild(x; data = data * u, dims = newdims)
end

end # module
