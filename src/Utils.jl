import DimensionalData.Dimensions: At, Near, Dimension
import Normalization: NormUnion, AbstractNormalization, nansafe
using Peaks
using LinearAlgebra

export findpeaks, maskpeaks!, maskpeaks, madev

"""
    findpeaks(x, w = 1; minprom = nothing, maxprom = nothing, strict = true, N = nothing)

Find local maxima of `x` that remain maxima over a window of `w` points either side, returning
`(values, prominences, widths)`. Each is indexed by the position of its peak along the lookup of
`x`; `widths` holds the interval spanned by each peak at half its prominence.

`minprom`/`maxprom` bound the prominences kept, and may be given as a function of `x` (e.g.
`minprom = x -> 3std(x)`). `N` keeps only the `N` most prominent peaks. For an array of more than
one dimension, pass `dims` to select the axis to search; the other dimensions are carried through.

If `strict`, a peak is left out when a gap (`NaN` or `missing`) lies within `w` points or leaves its
prominence undefined. With `strict = false`, gaps are skipped as if they were not there. A flat top
is represented by its first sample, and equal peaks within `w` points of each other by the first.

Wraps [Peaks.jl](https://github.com/halleysfifthinc/Peaks.jl). See [`maskpeaks`](@ref) to label
the samples each peak occupies.
"""
function findpeaks(
        x::DimensionalData.AbstractDimVector, w = 1;
        minprom = nothing,
        maxprom = nothing,
        strict = true, N = nothing
    )
    w > 0 || throw(DomainError(w, "the window must be positive"))
    if !strict
        keep = findall(v -> !(ismissing(v) || isnan(v)), parent(x))
        length(keep) == length(x) || (x = x[keep])
    end
    minprom isa Function && (minprom = minprom(x))
    maxprom isa Function && (maxprom = maxprom(x))
    v = map(float, parent(x)) # Prominences of small integers would overflow
    starts = [i for i in eachindex(v) if i == firstindex(v) || coalesce(v[i] != v[i - 1], true)]
    runs = v[starts]
    pks, _ = findmaxima(runs)
    previous = 0
    filter!(pks) do k # Peaks.jl loses flat tops for larger windows
        i = starts[k]
        i > previous + w && i + w ≤ length(v) || return false
        all(j -> coalesce(v[j] ≤ v[i], false), (i - w):(i + w)) || return false
        previous = i # The first of several equal peaks within `w`
        return true
    end
    pks, proms = peakproms(pks, runs; min = minprom, max = maxprom)
    keep = findall(p -> coalesce(p > zero(p), false), proms)
    ends = starts[pks[keep] .+ 1] .- 1
    pks, proms = starts[pks[keep]], proms[keep]
    vals = x[pks]
    if !isempty(pks)
        _, _, left, right = peakwidths(pks, v, proms)
        for i in eachindex(proms)
            if !isfinite(proms[i]) # An infinite peak has no finite half-height
                left[i], right[i] = pks[i] - 1, ends[i] + 1
            end
        end
        t = only(lookup(x))
        leftedge = [t[coalesce(isfinite(l), false) ? min(p, ceil(Int, l)) : p] for (p, l) in zip(pks, left)]
        rightedge = [t[coalesce(isfinite(r), false) ? max(p, floor(Int, r)) : p] for (p, r) in zip(ends, right)]
    else
        leftedge = []
        rightedge = []
    end
    proms = set(vals, proms)
    widths = set(vals, [(..)(minmax(l, r)...) for (l, r) in zip(leftedge, rightedge)]) # A lookup can descend
    if !isnothing(N)
        ps = first(sortperm(proms; rev = true), N) # fewer than N if there are fewer peaks
        vals = vals[ps]
        proms = proms[ps]
        widths = widths[ps]
    end
    return vals, proms, widths
end

function findpeaks(x::DimensionalData.AbstractDimArray, args...; dims = 1, kwargs...)
    _dims = DimensionalData.otherdims(x, dims)
    @assert length(_dims) == ndims(x) - 1
    P = findpeaks.(eachslice(x; dims = _dims), args...; kwargs...)
    return [getindex.(P, i) for i in 1:3] # vals, proms, widths
end

"""
    maskpeaks!(y, x, args...; kwargs...)

In-place [`maskpeaks`](@ref), writing the labels into `y`.
"""
function maskpeaks!(y, x::DimensionalData.AbstractDimVector, args...; kwargs...)
    vals, proms, widths = findpeaks(x, args...; kwargs...)
    y .= 0
    for (i, I) in enumerate(widths)
        y[I] .= i
    end
    return y
end
"""
    maskpeaks(x, args...; dims = 1, kwargs...)

Label every sample of `x` with the index of the peak it belongs to, returning an integer array of
the same shape: samples within the width of the `i`th peak take the value `i`, and samples in no
peak take `0`. Arguments are passed to [`findpeaks`](@ref), so peak selection is controlled the
same way. See [`maskpeaks!`](@ref) for the in-place form.
"""
function maskpeaks(x::DimensionalData.AbstractDimVector, args...; kwargs...)
    y = set(x, similar(x, Int))
    maskpeaks!(y, x, args...; kwargs...)
    return y
end

function maskpeaks(x::DimensionalData.AbstractDimArray, args...; dims = 1, kwargs...)
    _dims = DimensionalData.otherdims(x, dims)
    @assert length(_dims) == ndims(x) - 1
    y = similar(x, Int)
    maskpeaks!.(
        eachslice(y; dims = _dims), eachslice(x; dims = _dims), args...;
        kwargs...
    )
    return y
end


_default_lags(x::AbstractVector) = range(1, length(x) - Int(length(x) ÷ 2), step = 1)
_default_lags(x::AbstractMatrix) = range(1, size(x, 1) - Int(size(x, 1) ÷ 2), step = 1)

"""
    madev(x, lags = 1:cld(size(x, 1), 2); p = 1)

Mean absolute deviation of `x` at each of `lags`: the `p`-norm of `x[k+1:n] - x[1:n-k]`, divided by
the number of pairs. For a `RegularTimeseries` the lags are given in time units (by default, the
same lags multiplied by the sampling period) and the result is returned as a `Timeseries` indexed by
lag.

Unlike the mean-squared displacement this is finite for heavy-tailed processes, since it does not
rely on a variance: for a Lévy process with `1 < α < 2` the MSD diverges while `madev` does not. Lags
must be sorted in sample order. On a regular time axis they are rounded to samples.
Negative sample indices are rejected after rounding. A lag at or beyond the length of `x` contributes `0`.
"""
function madev(x::AbstractVector, lags = _default_lags(x); p = 1)
    if !issorted(lags)
        throw(ArgumentError("Lags must be sorted"))
    end
    any(<(0), lags) && throw(ArgumentError("Lags must not be negative"))
    x = float.(x) # The differences of unsigned integers would wrap around
    l = length(x)
    result = similar(x, length(lags))
    @inbounds for (i, k) in enumerate(lags)
        if k >= l
            result[i] = zero(eltype(result))
        else
            n_pairs = l - k
            x1 = @view x[1:n_pairs]           # x[1:n-k]
            x2 = @view x[(k + 1):(k + n_pairs)]   # x[k+1:n]

            result[i] = norm(x1 .- x2, p) / n_pairs
        end
    end
    return result
end

function madev(x::UnivariateRegular, _lags = _default_lags(x) .* samplingperiod(x); kwargs...)
    offsets = _lags ./ samplingperiod(x)
    issorted(offsets) || throw(ArgumentError("Lags must be sorted"))
    lags = round.(Int, offsets)
    return Timeseries(madev(parent(x), lags; kwargs...), _lags)
end
function madev(x::MultivariateRegular, _lags = _default_lags(x) .* samplingperiod(x); kwargs...)
    offsets = _lags ./ samplingperiod(x)
    issorted(offsets) || throw(ArgumentError("Lags must be sorted"))
    lags = round.(Int, offsets)
    d = dims(x)[2:end]
    m = mapslices(x -> madev(x, lags; kwargs...), parent(x); dims = 1)
    return Timeseries(m, _lags, d...)
end
