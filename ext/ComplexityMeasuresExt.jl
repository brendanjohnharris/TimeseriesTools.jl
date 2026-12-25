module ComplexityMeasuresExt
using TimeseriesTools
using ComplexityMeasures

function ComplexityMeasures.StateSpaceSets.StateSpaceSet(x::AbstractToolsArray)
    return ComplexityMeasures.StateSpaceSets.StateSpaceSet(parent(x))
end

end # module
