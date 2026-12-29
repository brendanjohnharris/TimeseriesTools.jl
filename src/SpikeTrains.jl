using SparseArrays
using Unitful
using Random
export spikefft, sttc, closeneighbours, stoic, pointprocess!, gammarenewal!,
    gammarenewal, fano_factor

_spiketime(t) = t
_spiketime(t::Integer) = signed(widen(t)) # Differences must fit, including across zero
_spiketime(t::Union{Float16, Float32}) = Float64(t)
_spiketime(t::Unitful.Quantity) = _spiketime(ustrip(t)) * unit(t)

# Whether `t` lies after the window of `s`. Adding keeps the ends of floating windows inclusive
_past(t, s, window) = ustrip(t) isa Integer && ustrip(s) isa Integer ? t - s > window : t > s + window

normal(σ) = x -> (1 / (σ * sqrt(2π))) .* exp.(-0.5 .* float.(x) .^ 2 ./ float(σ)^2)
normal(μ, σ) = x -> (1 / (σ * sqrt(2π))) .* exp.(-0.5 .* (x .- μ) .^ 2 ./ (σ^2))
npi(σ) = normal(sqrt(2) * σ) # The integral of the product of two gaussians with separation `x` and equal variance σ²
"""
    TimeseriesTools.convolve(t::UnivariateSpikeTrain; kernel::Function, range = 0.0)
    TimeseriesTools.convolve(t::UnivariateSpikeTrain, p; kernel = normal, kwargs...)

Convolve a spike train with `kernel`, returning a function `f(x)` that evaluates the smoothed
spike density at time `x` (the sum of `kernel` centred on each spike). The second form builds the
kernel from a single parameter `p` (e.g. `TimeseriesTools.convolve(t, σ)` for a Gaussian of width `σ`). A positive
`range` restricts each evaluation to spikes within `range` of `x`, which is faster when the kernel
decays quickly. Only occupied bins contribute.
"""
function convolve(t::UnivariateSpikeTrain; kernel::Function, range = 0.0)
    ts = _spiketime.(_spiketimes(t))
    fs = [(x -> kernel(_spiketime.(x) .- _t)) for _t in ts]
    isempty(fs) && return x -> (eltype(ts) <: Quantity ? zero(kernel(zero(eltype(ts)))) : 0.0)
    return if range > zero(range)
        function f(x)
            inrange = [abs(_spiketime(x) - b) < range for b in ts]
            _x = [g(x) for (i, g) in enumerate(fs) if inrange[i]]
            isempty(_x) && return (eltype(ts) <: Quantity ? zero(kernel(zero(eltype(ts)))) : 0.0)
            return sum(_x)
        end
    else
        function h(x)
            _x = [g(x) for g in fs]
            return sum(_x)
        end
    end
end

function convolve(t::UnivariateSpikeTrain, p; kernel::Function = normal, kwargs...)
    return convolve(t; kernel = kernel(p), kwargs...)
end
"""
    sttc(a, b; Δt = 0.025, τ = 0)

The spike-time tiling coefficient, a measure of correlation between spike trains [1]. The
recording is taken to last from the first to the last spike of either train, plus `Δt` on both sides.

# Arguments
- `a::Vector{<:Real}`: A sorted vector of spike times.
- `b::Vector{<:Real}`: A second sorted vector of spike times .
- `Δt::Real=0.025`: The coincidence window. The default is 25 ms for unitful times.
- `τ`: Shift the second train by this amount before comparing them.

# Returns
- `sttc::Real`: The STTC value.

# References
[1] [Cutts & Eglen 2014](https://doi.org/10.1523%2FJNEUROSCI.2767-14.2014)
"""
function sttc(a, b; Δt = eltype(a) <: Quantity ? 0.025u"s" : 0.025, τ = 0)
    issorted(a) || throw(ArgumentError("first spike train `a` must be sorted"))
    issorted(b) || throw(ArgumentError("second spike train `b` must be sorted"))
    Δt < zero(Δt) && throw(ArgumentError("`Δt` must not be negative"))

    if isempty(a) || isempty(b)
        return 0.0
    end
    a, b = _spiketime.(a), _spiketime.(b)
    iszero(τ) || (b = b .+ _spiketime(τ))
    window = _spiketime(Δt)

    T = max(last(a), last(b)) - min(first(a), first(b)) + 2 * window # Duration of the recording
    iszero(T) && return 1.0 # All spikes coincide, and `Δt = 0`
    Ta = tiledtime(a, window) / T
    Tb = tiledtime(b, window) / T

    i = 1 # Keep track of which spikes are behind us
    Na = 0
    for _a in a
        while _past(_a, b[i], window) && i < length(b)
            i += 1
        end
        if !_past(_a, b[i], window) && !_past(b[i], _a, window)
            Na += 1
        end
    end
    i = 1
    Nb = 0
    for _b in b
        while _past(_b, a[i], window) && i < length(a)
            i += 1
        end
        if !_past(_b, a[i], window) && !_past(a[i], _b, window)
            Nb += 1
        end
    end
    Pa = Na / length(a)
    Pb = Nb / length(b)
    f(P, T) = P * T == 1 ? 1.0 : (P - T) / (1 - P * T) # 0/0 counts as 1, as in Elephant
    return 0.5 * (f(Pa, Tb) + f(Pb, Ta))
end

# Time that lies in at least one of the windows `t .± Δt`
function tiledtime(t, Δt)
    T = 2 * Δt
    for i in 2:length(t)
        T += min(t[i] - t[i - 1], 2 * Δt) # If the window overlaps the previous window, add the remainder. Otherwise, add the full window
    end
    return T
end

_spiketimes(x::UnivariateTimeseries) = times(x)
_spiketimes(x::UnivariateSpikeTrain) = spiketimes(x) # `false` entries are not spikes

function sttc(a::UnivariateTimeseries, b::UnivariateTimeseries; kwargs...)
    return sttc(_spiketimes(a), _spiketimes(b); kwargs...)
end
sttc(; kwargs...) = (x, y) -> sttc(x, y; kwargs...)
function sttc(
        a::AbstractVector{<:AbstractVector},
        b::AbstractVector{<:AbstractVector}; kwargs...
    )
    return map(Iterators.product(a, b)) do (x, y)
        sttc(x, y; kwargs...)
    end
end
function sttc(a::AbstractVector{<:AbstractVector}; τ = 0.0, kwargs...)
    τ == 0.0 || return sttc(a, a; τ, kwargs...) # Not symmetric
    T = typeof(sttc(first(a), first(a); kwargs...))
    C = ones(T, length(a), length(a))
    @inbounds Threads.@threads for i in 1:length(a)
        for j in (i + 1):length(a)
            C[i, j] = sttc(a[i], a[j]; kwargs...)
            C[j, i] = C[i, j]
        end
    end
    return C
end
function sttc(
        a::DimensionalData.AbstractDimVector{<:AbstractVector},
        b::DimensionalData.AbstractDimVector{<:AbstractVector}; kwargs...
    )
    return rebuild(
        a; data = sttc(parent(a), parent(b); kwargs...),
        dims = (dims(a, 1), dims(b, 1))
    )
end
function sttc(a::DimensionalData.AbstractDimVector{<:AbstractVector}; kwargs...)
    return rebuild(a; data = sttc(parent(a); kwargs...), dims = (dims(a, 1), dims(a, 1)))
end

function mapneighbours!(x, y, f!; Δt)
    issorted(x) || throw(ArgumentError("first spike train `x` must be sorted"))
    issorted(y) || throw(ArgumentError("second spike train `y` must be sorted"))

    # Iterate through the train with the smallest number of spikes, looking for neighbours
    c = length(y) > length(x)
    a = c ? x : y
    b = c ? y : x
    lb = length(b)
    window = _spiketime(Δt)

    _j = 1 # Keep track of which spikes are behind us
    for i in eachindex(a)
        t = _spiketime(a[i])
        while _j < lb && _past(t, _spiketime(b[_j]), window)
            _j += 1
        end
        j = _j # Catch up
        while j ≤ lb
            s = _spiketime(b[j])
            (_past(t, s, window) || _past(s, t, window)) && break
            f!(abs(t - s), i, j)
            j += 1
        end
    end
    return
end

"""
    closeneighbours(x, y; Δt)

Constructs a sparse matrix of distances between neighbouring spikes in two sorted vectors of times or univariate spike trains. Empty bins are ignored.

# Arguments
- `x`: A sorted array representing the first spike train.
- `y`: A sorted array representing the second spike train.
- `Δt`: The maximum time difference allowed for two spikes to be considered neighbours.

# Returns
A sparse matrix `D` where `D[i, j]` represents the distance between the `i`-th spike in `x` and the `j`-th spike in `y`, for pairs of spikes within `Δt` of each other.
"""
function closeneighbours(
        x::AbstractVector{T}, y::AbstractVector{S};
        kwargs...
    ) where {T <: Number, S <: Number}
    I = Vector{Int64}()
    J = Vector{Int64}()
    V = promote_type(typeof(_spiketime(zero(T)) - _spiketime(zero(S))), T, S)[]
    function f!(d, i, j)
        push!(V, d)
        push!(I, i)
        return push!(J, j)
    end
    mapneighbours!(x, y, f!; kwargs...)
    lx = length(x)
    ly = length(y)
    return ly > lx ? sparse(I, J, V, lx, ly) : sparse(J, I, V, lx, ly)
end
closeneighbours(x::UnivariateSpikeTrain, y::UnivariateSpikeTrain; kwargs...) = closeneighbours(_spiketimes(x), _spiketimes(y); kwargs...)

"""
    stoic(a, b; kpi = npi, σ = 0.025, Δt = σ * 10, normalize = true, τ = 0)

Compute the spike-train overlap-integral coefficient between two spike trains, after
normalizing both convolutions to unit energy

See the unnamed metric from "Schreiber S, Fellous JM, Whitmer JH, Tiesinga PHE, Sejnowski TJ (2003). A new correlation based measure of spike timing reliability. Neurocomputing 52:925-931."

# Arguments
- `a`: Spike train a.
- `b`: Spike train b.
- `kpi`: Kernel product integral, a function of the distance between two spikes. Default is `npi`, the integral of two gaussians with equal variance at a given distance from each other.
- `σ`: Width parameter of the kernel. For `npi`, this is the width of the unit-mass Gaussian kernels. Default is `0.025`, or 25 ms for unitful times.
- `τ`: Shift the second train by this amount before comparing them.
- `Δt`: Time window for considering spikes as close. Default is `σ * 10`.
- `normalize`: Whether to normalize the convolutions. If `false`, the result is their overlap integral.
"""
function stoic(a, b; kpi = npi, σ = eltype(a) <: Quantity ? 0.025u"s" : 0.025, Δt = 10 * _spiketime(σ), normalize = true, τ = 0)
    iszero(τ) || (b = _spiketime.(b) .+ _spiketime(τ))
    if normalize
        𝐸a = stoic(a, a; kpi, σ, Δt, normalize = false)
        𝐸b = stoic(b, b; kpi, σ, Δt, normalize = false)
    else # Assume normalized
        𝐸a = 1.0
        𝐸b = 1.0
    end
    kernel = kpi(σ)
    𝐶 = [zero(1.0 * kernel(zero(σ)))]
    function f!(d, i, j)
        return 𝐶[1] = 𝐶[1] + kernel(float(d)) # Small integers would overflow in the kernel
    end
    mapneighbours!(a, b, f!; Δt)
    return 𝐶[1] ./ sqrt(𝐸a * 𝐸b)
end

function stoic(a::UnivariateTimeseries, b::UnivariateTimeseries; kwargs...)
    return stoic(_spiketimes(a), _spiketimes(b); kwargs...)
end
stoic(; kwargs...) = (x, y) -> stoic(x, y; kwargs...)

function stoic(
        a::AbstractVector{<:AbstractVector},
        b::AbstractVector{<:AbstractVector}; kwargs...
    )
    return map(Iterators.product(a, b)) do (x, y)
        stoic(x, y; kwargs...)
    end
end
function stoic(a::AbstractVector{<:AbstractVector}; τ = 0.0, normalize = true, kwargs...)
    τ == 0.0 || return stoic(a, a; τ, normalize, kwargs...) # Not symmetric
    T = typeof(stoic(first(a), first(a); normalize, kwargs...))
    C = (normalize ? ones : zeros)(T, length(a), length(a))
    @inbounds Threads.@threads for i in 1:length(a)
        for j in (i + normalize):length(a) # The diagonal is 1 if normalized
            C[i, j] = stoic(a[i], a[j]; normalize, kwargs...)
            C[j, i] = C[i, j]
        end
    end
    return C
end
function stoic(
        a::DimensionalData.AbstractDimVector{<:AbstractVector},
        b::DimensionalData.AbstractDimVector{<:AbstractVector}; kwargs...
    )
    return rebuild(
        a; data = stoic(parent(a), parent(b); kwargs...),
        dims = (dims(a, 1), dims(b, 1))
    )
end
function stoic(a::DimensionalData.AbstractDimVector{<:AbstractVector}; kwargs...)
    return rebuild(a; data = stoic(parent(a); kwargs...), dims = (dims(a, 1), dims(a, 1)))
end

"""
    pointprocess!(spikes, D; rng = Random.default_rng(), t0 = 0.0)

Simulate a point process by sampling inter-spike intervals from a given distribution `D`
(a `Distributions.Distribution`) into `spikes`, starting from `t0`.

Requires `Distributions` to be loaded (provided by `DistributionsExt`).

## Arguments
- `spikes`: An array to store the generated spike times.
- `D`: The distribution from which to sample inter-spike intervals.
- `rng`: (optional) The random number generator to use. Defaults to `Random.default_rng()`.
- `t0`: (optional) The initial time. Defaults to `0.0`.
"""
function pointprocess! end

"""
    gammarenewal!(spikes, α, θ; rng = Random.default_rng(), t0 = randn(rng) * α * θ, kwargs...)

Generate a sequence of gamma-distributed renewal spikes in place.

Requires `Distributions` to be loaded (provided by `DistributionsExt`).

Arguments:
- `spikes::AbstractVector`: The vector to store the generated spikes.
- `α`: The shape parameter of the gamma distribution.
- `θ`: The scale parameter of the gamma distribution.
- `t0`: The initial time of the spike train. Defaults to a random value drawn from a normal
  distribution with mean of 0 and standard deviation equal to the mean inter-spike interval.
- `kwargs...`: Additional keyword arguments to be passed to [`pointprocess!`](@ref).
"""
function gammarenewal! end

"""
    gammarenewal(N, α, θ; t0)

Generate a spike train with inter-spike intervals drawn from a Gamma process.

Requires `Distributions` to be loaded (provided by `DistributionsExt`).

# Arguments
- `N`: Number of spikes to generate, or a [`SpikeTrain`](@ref) with that many spikes.
- `α`: Shape parameter of the gamma distribution (the mean ISI divided by `θ`).
- `θ`: Scale parameter of the gamma distribution (the variance of the ISIs divided by their
  mean).
- `t0`: The initial time of the spike train, prior to the first sampled spike. Defaults to a
  random value drawn from a normal distribution with mean of 0 and standard deviation equal
  to the mean inter-spike interval.

# Returns
- A [`SpikeTrain`](@ref) containing the generated spike times.

See also [`gammarenewal!`](@ref).
"""
function gammarenewal end

"""
    _count(spike_times, τ; bins = minimum(spike_times):τ:maximum(spike_times))

Count spikes within time bins of width `τ`.

# Arguments
- `spike_times`: Vector of spike times.
- `τ`: Bin width for counting spikes.
- `bins`: Time bins to use for counting. Defaults to bins spanning from minimum to maximum spike time with width `τ`.

# Returns
- Vector of spike counts per bin.
"""
function _count(spike_times, τ; bins = minimum(spike_times):τ:maximum(spike_times))
    return fit(Histogram, spike_times, bins).weights
end
function _count(spike_times::AbstractVector{<:Quantity}, τ) # `Histogram` takes no units
    u = unit(first(spike_times))
    c = ustrip(u, 1 * unit(τ))
    w = ustrip(τ) * numerator(c) / Rational(denominator(c)) # `ustrip(u, τ)` turns 9.0 ms into 0.009000000000000001 s
    return _count(ustrip.(u, spike_times), w)
end

"""
    rates(spike_times, τ)

Calculate firing rates from spike times using bins of width `τ`.

# Arguments
- `spike_times`: Vector of spike times.
- `τ`: Bin width for rate calculation.

# Returns
- Vector of firing rates (spikes per unit time) for each bin.
"""
rates(spike_times, τ) = _count(spike_times, τ) ./ τ

"""
    fano_factor(spike_times, τ)

Calculate the Fano factor of spike counts at a single timescale.

The Fano factor is the ratio of variance to mean of spike counts, measuring the
variability of neural activity. A value of 1 indicates Poisson-like variability.

# Arguments
- `spike_times`: Vector of spike times.
- `τ`: Timescale (bin width) at which to compute spike counts.

# Returns
- The Fano factor (variance/mean) of spike counts.
"""
function fano_factor(spike_times::AbstractVector{<:Number}, τ::Number)
    counts = _count(spike_times, τ)
    m = mean(counts)
    return var(counts, mean = m) / m
end

"""
    fano_factor(spike_times, τ_values::AbstractVector = defaultfanobins(spike_times))

Calculate the Fano factor across multiple timescales.

# Arguments
- `spike_times`: Vector of spike times or a SpikeTrain.
- `τ_values`: Vector of timescales at which to compute the Fano factor. Defaults to `defaultfanobins(spike_times)`.

# Returns
- A [`Timeseries`](@ref) object containing Fano factor values at each timescale.
"""
function fano_factor(
        spike_times::AbstractVector{<:Number},
        τ_values::AbstractVector = defaultfanobins(spike_times)
    )
    f = [fano_factor(spike_times, τ) for τ in τ_values]
    return Timeseries(f, τ_values)
end

function fano_factor(spike_times::AbstractVector{<:AbstractVector{<:Number}}, args...)
    return map(spike_times) do s
        fano_factor(s, args...)
    end |> stack
end

function fano_factor(spike_train::SpikeTrain, τ::Number)
    return fano_factor(spiketimes(spike_train), τ)
end

function fano_factor(
        spike_train::SpikeTrain,
        τs::AbstractVector = defaultfanobins(spiketimes(spike_train))
    )
    return fano_factor(spiketimes(spike_train), τs)
end

function defaultfanobins(ts)
    maxwidth = (first ∘ diff ∘ collect ∘ extrema)(ts) / 10
    minwidth = max((mean ∘ diff)(ts), maxwidth / 10000)
    # spacing = minwidth
    return logrange(minwidth, maxwidth, length = 100)
end
function defaultfanobins(ts::AbstractVector{<:Quantity}) # `logrange` takes no units
    u = unit(first(ts))
    return defaultfanobins(ustrip.(u, ts)) * u
end
