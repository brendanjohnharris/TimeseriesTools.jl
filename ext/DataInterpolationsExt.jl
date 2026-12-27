module DataInterpolationsExt
using DataInterpolations
import DataInterpolations: AbstractInterpolation
using DimensionalData
import DimensionalData: AbstractDimArray, Dimension
using TimeseriesTools
using Unitful
import TimeseriesTools: interpolate, resample, impute, Stripped, _plain, _stripped

function interpolate(
        x::DimensionalData.AbstractDimVector,
        interp::Union{Type{<:AbstractInterpolation}, Function} = AkimaInterpolation,
        args...; extrapolation = ExtrapolationType.Extension, kwargs...
    )
    DimensionalData.isforward(x) ||
        throw(ArgumentError("`interpolate` only supports forward-ordered data"))
    t = _stripped(ustrip.(only(lookup(x))), lookup(x))
    return interp(ustrip.(parent(x)), t, args...; extrapolation, kwargs...)
end
function (itp::AbstractInterpolation)(x::DimensionalData.Dimension; kwargs...)
    times = hasproperty(itp, :t) ? itp.t : nothing # A type of another package can lack them
    t = only(_plain(times, (lookup(x),)))
    return DimensionalData.dimconstructor((x,))(itp(t), (x,); kwargs...)
end

# `x` with plain times, in the same unit, so that its interpolant has plain times too
function _plaintimes(x)
    d = only(dims(x))
    t = lookup(d)
    return eltype(t) <: Quantity ? rebuild(x; dims = (rebuild(d, rebuild(t; data = ustrip.(t))),)) : x
end

# DataInterpolations only appends times of the type in the curve, also in `push!` to a quadratic one
const Online{U, T} = Union{
    ConstantInterpolation{U, T}, LinearInterpolation{U, T}, QuadraticInterpolation{U, T},
}
function Base.append!(curve::Online{U, <:Stripped}, u::U, t::Vector) where {U}
    return append!(curve, u, Stripped(t, curve.t.points))
end
Base.append!(curve::Online{U, <:Vector}, u::U, t::Stripped) where {U} = append!(curve, u, parent(t))

_matches_missing(v, spec::Type) = v isa spec
_matches_missing(v, spec) = ismissing(spec) ? ismissing(v) :
    (v isa Number && spec isa Number && isnan(spec)) ? (v isa Number && isnan(v)) :
    isequal(v, spec)

function _impute_vec(
        x::DimensionalData.AbstractDimVector, interp, args...; replace, kwargs...
    )
    masked = map(parent(x)) do v
        any(spec -> _matches_missing(v, spec), replace) ? missing : v
    end
    kept = skipmissing(masked)
    u = isempty(kept) ? NoUnits : unit(first(kept))
    stripped = map(v -> ismissing(v) ? missing : ustrip(v), masked)
    itp = interpolate(_plaintimes(rebuild(x; data = stripped)), interp, args...; kwargs...)
    return rebuild(x; data = itp.(ustrip.(lookup(x, 1))) * u)
end

"""
    impute(x, interp = AkimaInterpolation, args...; dims = 1, replace = [NaN, Nothing, Missing], kwargs...)

Fill the flagged entries of a time series by interpolation.

Entries of `x` matching any element of `replace` are set to `missing`. An interpolant
of type `interp` is fit to the remaining samples (`DataInterpolations` drops the
`missing` pairs) and evaluated at every original time point. The returned series has
the same times as `x`. For arrays of more than one dimension, each slice along `dims`
is imputed independently.

`replace` accepts sentinel *values* (matched by `isequal`, with `NaN` matched by
`isnan`) and *types* (matched by `isa`). It defaults to `[NaN, Nothing, Missing]`; e.g.
`replace = [NaN, Nothing, Missing, Complex]` additionally treats every complex-valued entry
as missing. `args...`/`kwargs...` are forwarded to `interpolate`.
"""
function impute(
        x::DimensionalData.AbstractDimArray,
        interp::Union{Type{<:AbstractInterpolation}, Function} = AkimaInterpolation,
        args...; dims = 1, replace = [NaN, Nothing, Missing], kwargs...
    )
    return TimeseriesTools._mapslices_dims(x; dims) do s
        _impute_vec(s, interp, args...; replace, kwargs...)
    end
end

"""
    resample(x, t_new, interp = AkimaInterpolation, args...; dims = 1, kwargs...)

Fit an interpolant to `x` along `dims` and evaluate it at `t_new`.

`x` may be regularly or irregularly sampled and uni- or multivariate. `t_new` can be:
- an `AbstractVector` or `DimensionalData.Dimension` of target sample points, or
- a `Number` (sampling period); the new grid runs from the first sample with step
  `t_new`, up to but not exceeding the last sample.

Points or a period with another unit are converted to the unit of the lookup of `x`.

`interp` is a `DataInterpolations.AbstractInterpolation` type, or a function that takes the
values, the times and keywords, such as `PCHIPInterpolation`. `args...` (e.g. the degree and
knots of a B-spline) and `kwargs...` (e.g. `extrapolation`) are passed on to it.

Hermite splines take the derivatives first, in the units of `x` and its lookup, so wrap them:
`resample(x, t_new, (u, t; kwargs...) -> CubicHermiteSpline(du, u, t; kwargs...))`.
"""
function resample(
        x::DimensionalData.AbstractDimArray, t_new, args...; dims = 1, kwargs...
    )
    d_old = DimensionalData.dims(x, dims)
    target = if t_new isa DimensionalData.Dimension
        rebuild(t_new, TimeseriesTools._inunit(lookup(d_old), parent(lookup(t_new))))
    elseif t_new isa Number
        rebuild(d_old, TimeseriesTools._regular_grid(lookup(d_old), t_new))
    else
        rebuild(d_old, TimeseriesTools._inunit(lookup(d_old), t_new))
    end

    u = unit(eltype(x))
    y = TimeseriesTools._mapslices_dims(x; dims) do s
        itp = interpolate(_plaintimes(s), args...; kwargs...)
        return Base.invokelatest(itp, target) # Hides the type: inferring the rest with it can take 15 s
    end
    return y * u
end

end # module
