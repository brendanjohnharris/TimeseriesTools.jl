module GeneralizedPhaseExt
using GeneralizedPhase
using TimeseriesTools
using Unitful

import GeneralizedPhase: _generalized_phase, generalized_phase

# GeneralizedPhase takes numbers, and filters from 5 to 40 Hz
_hertz(fs) = ustripall(fs)
_hertz(fs::Unitful.Frequency) = ustrip(u"Hz", fs)

function _generalized_phase(X::RegularTimeseries, lp = 0.0)
    Y = deepcopy(X)
    fs = _hertz(samplingrate(X))
    return set(Y, mapslices(x -> _generalized_phase(ustripall(parent(x)), fs, lp), X; dims = 𝑡))
end

function generalized_phase(X::RegularTimeseries, lp = 0.0)
    Y = deepcopy(X)
    fs = _hertz(samplingrate(X))
    return set(Y, mapslices(x -> generalized_phase(ustripall(parent(x)), fs, lp), X; dims = 𝑡))
end

end
