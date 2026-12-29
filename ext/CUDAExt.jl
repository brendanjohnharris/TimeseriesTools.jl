module CUDAExt
using CUDA
using TimeseriesTools

CUDA.CuArray(x::AbstractTimeseries) = set(x, CuArray(x.data))

function Base.show(
        io::IO, mime::MIME"text/plain",
        X::ToolsArray{T, N, Tp, F, C} where {T, N, Tp, F, C <: CuArray}
    )
    return show(io, mime, X.data)
end

end # module
