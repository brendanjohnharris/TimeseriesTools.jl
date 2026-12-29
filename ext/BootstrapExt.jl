module BootstrapExt
using Bootstrap
using Statistics
using Unitful
import TimeseriesTools: bootstrapaverage, bootstrapmedian, bootstrapmean, nansafe

function bootstrapaverage(
        average, x::AbstractVector; confint = 0.95,
        N = 10000
    )
    x = filter(v -> !ismissing(v) && !isnan(v), x)
    if length(x) < 5
        T = nonmissingtype(eltype(x))
        nan = T !== Union{} && T <: Quantity ? NaN * unit(T) : NaN
        return (; average = nan, confint = (; lower = nan, upper = nan))
    end
    x = collect(skipmissing(x))
    μ = float(average(x))
    if !isfinite(μ) || any(isinf, x) && !all(i -> isfinite(average(x[1:end .!= i])), eachindex(x)) # The interval needs these averages
        nan = NaN * oneunit(μ)
        return (; average = μ, confint = (; lower = nan, upper = nan))
    end
    b = Bootstrap.bootstrap(nansafe(average), x, Bootstrap.BalancedSampling(N))
    μ, σ... = only(Bootstrap.confint(b, Bootstrap.BCaConfInt(confint)))
    return (; average = μ, confint = (; lower = σ[1], upper = σ[2]))
end

function bootstrapaverage(average, X::AbstractArray; dims = 1, kwargs...)
    negdims = filter(!∈(dims), 1:ndims(X)) |> Tuple
    isempty(negdims) && return bootstrapaverage(average, vec(X); kwargs...)
    slices = eachslice(X; dims = negdims)
    T = nonmissingtype(eltype(X))
    μ = similar(slices, T === Union{} ? Float64 : float(T))
    σl = similar(μ)
    σh = similar(μ)
    Threads.@threads for (i, x) in collect(enumerate(slices))
        μ[i], (σl[i], σh[i]) = bootstrapaverage(average, x[:]; kwargs...)
    end
    return (; average = μ, confint = (; lower = σl, upper = σh))
end

bootstrapmedian(args...; kwargs...) = bootstrapaverage(median, args...; kwargs...)
bootstrapmean(args...; kwargs...) = bootstrapaverage(mean, args...; kwargs...)

end
