import DimensionalData.Dimensions: Lookups
export interpolate, upsample, downsample, resample

# * `interpolate`, `resample` and `downsample` are expanded in `ext/DataInterpolationsExt.jl`
# * and `ext/DSPExt.jl`.

"""
    interpolate(x, args...; kwargs...)

Fit an interpolant to a time series. Method-only function: the implementation is
provided by extensions, and the available signatures depend on which interpolation
backend is loaded.

- `using DataInterpolations` enables a per-axis 1-D method on `AbstractDimVector`,
  parameterised by a `DataInterpolations.AbstractInterpolation` type, or a function of the
  values and times.
- `using DataInterpolationsND` enables a joint N-D method on `AbstractDimArray`,
  parameterised by `DataInterpolationsND.AbstractInterpolationDimension` types (or
  instances), one per axis.

Targets are converted to the units of the lookups of `x`, and throw a `DimensionError` if they
cannot be: `curve(2)` if the times are in seconds, or `curve(2u"s")` if they are plain numbers.

If a lookup of `x` has units, the result is `itp ∘ conversion`. The interpolant itself is the field `outer`,
which takes plain numbers in the lookup units. Functions of the backend need it:
`DataInterpolations.derivative(curve.outer, 2.5)`.

Without either loaded, calling this function throws `MethodError`. See
[`resample`](@ref), [`upsample`](@ref), [`downsample`](@ref), and [`impute`](@ref) for
the higher-level operations built on top.
"""
function interpolate end

"""
    resample(x, target, args...; dims = 1, kwargs...)

Evaluate an interpolant of `x` on `target`, returning a new series with the same
non-interpolated dimensions. Targets are converted to each lookup unit, and throw a
`DimensionError` if they cannot be. A target dimension or
lookup keeps its sampling, bounds, and metadata. Method-only function: provided by extensions.

- `using DataInterpolations`: per-axis resampling along `dims = 1`. `target` may be an
  `AbstractVector` of new sample points, a `DimensionalData.Dimension`, or a `Number`
  (interpreted as a sampling period). Pass an
  `AbstractInterpolation` subtype, or a function, as `args[1]` to select the interpolation method
  (default `AkimaInterpolation`).
- `using DataInterpolationsND`: joint multi-axis resampling. `target` is a tuple of new
  lookups (one per dimension of `x`) or a `Number` (common period along every axis), and
  `args[1]` is a `DataInterpolationsND.AbstractInterpolationDimension` type or tuple.

For *reducing* a regular sampling rate prefer [`downsample`](@ref) (filter-then-decimate);
plain `resample` onto a coarser grid does not anti-alias.
"""
function resample end

"""
    downsample(x::RegularTimeseries, factor::Integer; antialias = true)

Reduce the sampling rate of `x` by an integer `factor`. Method-only function: provided
by `DSPExt` (loaded with `using DSP`).

- `antialias = true` (default): apply an anti-aliasing FIR filter before decimating, so
  content above the new Nyquist is removed rather than aliased back into the kept band.
- `antialias = false`: plain `x[1:factor:end]`, no filter. Use to simulate having
  physically sampled the process at the lower rate.

See also [`upsample`](@ref), [`resample`](@ref).
"""
function downsample end


function upsample(d::DimensionalData.Dimension{<:RegularIndex}, factor::Number)
    return rebuild(d, range(start = minimum(d), stop = maximum(d), step = step(d) / factor))
end
function upsample(d::DimensionalData.Dimension, factor)
    return rebuild(
        d,
        range(
            start = minimum(d), stop = maximum(d),
            step = mean(diff(lookup(d))) / factor
        )
    )
end

"""
    upsample(x::AbstractDimArray, factor, args...; dims = 1, kwargs...)

Increase the sampling density of `x` by `factor` along `dims` by interpolation. A thin
wrapper over [`resample`](@ref): for each dimension in `dims` it builds a denser target
grid (`step / factor`, or `mean(diff) / factor` for irregular lookups) and resamples that
axis onto it. `args...`/`kwargs...` (e.g. the interpolation type) are forwarded to
`resample`.

To *reduce* the sampling rate it is suggested
to use [`downsample`](@ref), which anti-alias filters before decimating.
"""
function upsample(
        x::DimensionalData.AbstractDimArray, factor::Number, args...; dims = 1, kwargs...
    )
    y = x
    for d in Tuple(dims)
        target = upsample(DimensionalData.dims(y, d), factor)
        y = resample(y, target, args...; dims = d, kwargs...)
    end
    return y
end

# A regular grid spanning `t` with step `dt`, from `first(t)` up to (not exceeding) `last(t)`.
# `stop` is a soft bound that `range` snaps to the last whole step. Shared by the
# interpolation extensions for `Number`-period resampling.
_regular_grid(t, dt) = range(start = first(t), step = _inunit(_axisunit(t), dt), stop = last(t))

# The unit of the lookup `t`: `NoUnits` for plain numbers, and `nothing` for times or logarithmic scales
function _axisunit(t)
    T = eltype(t)
    isconcretetype(T) && return T <: Union{Real, Quantity{<:Real}} ? unit(T) : nothing
    return !isempty(t) && all(v -> v isa Union{Real, Quantity{<:Real}}, t) ? unit(first(t)) : nothing
end

# The points or period `x` in the unit `u` of a lookup. Throws a `DimensionError` if they do not match
function _inunit(u, x)
    (isnothing(u) || eltype(x) <: Real && u === NoUnits) && return x
    isconcretetype(eltype(x)) || return map(v -> v isa Number ? uconvert(u, v) : v, x)
    return eltype(x) <: Number ? x .|> u : x # Keep ranges regular
end
_inunit(u, x::DimensionalData.Dimension) = _inunit(u, _points(lookup(x)))
function _inunit(u, x::DimensionalData.Lookup)
    y = _inunit(u, parent(x))
    isconcretetype(eltype(x)) && eltype(y) === eltype(x) && return x # Nothing to convert
    x isa Lookups.AbstractSampled || return rebuild(x; data = y)
    return rebuild(x; data = y, span = _inunit(u, x, y, Lookups.span(x)))
end
_inunit(u, x, y, span) = span
_inunit(u, x, y, span::Lookups.Explicit) = Lookups.Explicit(_inunit(u, Lookups.val(span)))
_inunit(u, x, y, span::Lookups.Irregular) = Lookups.Irregular(map(b -> isnothing(b) ? b : _inunit(u, b), span.bounds))
function _inunit(u, x, y, span::Lookups.Regular)
    y isa AbstractRange && return Lookups.Regular(step(y))
    return Lookups.Regular(_inunit(u, first(x) + step(span)) - first(y))
end
_points(l::DimensionalData.Lookup) = l
_points(l) = isequal(parent(l), l) ? parent(l) : collect(l) # The `parent` of a view holds other points

# Converts the targets of a curve or grid of plain numbers to the units of its lookups
struct ToUnits{T <: Tuple}
    units::T
end
(c::ToUnits)(x) = _target(only(c.units), x)
(c::ToUnits{<:NTuple{N, Any}})(xs::NTuple{N, Any}) where {N} = map(_target, c.units, xs)
(c::ToUnits)(x, y, zs...) = c((x, y, zs...))
# `∘` passes keywords to the inner function; these are for the interpolant
(c::ComposedFunction{<:Any, <:ToUnits})(x...; kwargs...) = c.outer(c.inner(x...); kwargs...)
(c::ComposedFunction{<:Any, <:ToUnits{<:Tuple{Any}}})(out::AbstractArray, x; kwargs...) = c.outer(out, c.inner(x); kwargs...)
Base.show(io::IO, mime::MIME"text/plain", x::ComposedFunction{<:Any, <:ToUnits}) = show(io, mime, x.outer)

_withunits(itp, units) = all(u -> u isa typeof(NoUnits), units) ? itp : itp ∘ ToUnits(units)

# A target dimension in the unit of its lookup, ready for an interpolant of plain numbers
struct Converted{D <: DimensionalData.Dimension}
    dim::D
end
_target(u, x::DimensionalData.Dimension) = Converted(rebuild(x, _inunit(u, x)))
_target(u, x) = isnothing(u) ? ustrip.(x) : ustrip.(u, x)

# Map `f` over the slices of `x` orthogonal to `dims`, restacking into a same-named array.
# Each slice is the 1-D view along `dims`; `f` returns the transformed slice. Used by the
# interpolation extensions to apply a per-axis operation across a multidimensional array.
function _mapslices_dims(f, x::DimensionalData.AbstractDimArray; dims = 1)
    negdims = setdiff(1:ndims(x), DimensionalData.dimnum(x, dims)) |> Tuple
    isempty(negdims) && return f(x)
    y = stack(map(f, eachslice(x; dims = negdims)))
    return permutedims(y, DimensionalData.dimnum.([y], DimensionalData.dims(x)))
end
