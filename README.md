# TimeseriesTools

<!-- [![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://brendanjohnharris.github.io/TimeseriesTools.jl/stable/) -->
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://brendanjohnharris.github.io/TimeseriesDocs.jl/dev/)
[![Build Status](https://github.com/brendanjohnharris/TimeseriesTools.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/brendanjohnharris/TimeseriesTools.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/brendanjohnharris/TimeseriesTools.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/brendanjohnharris/TimeseriesTools.jl)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14511321.svg)](https://doi.org/10.5281/zenodo.14511321)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl)

TimeseriesTools.jl is a package for analyzing and visualizing time-series data in Julia.

## Features

- 📈 Practical utilities for working with time series
- 📊 Spectral analysis and visualization
- 🌈 Beautiful plotting using [Makie](https://github.com/MakieOrg/Makie.jl)

![Example Shadow Plot](docs/plots/shadows_dark.png#gh-dark-mode-only)
![Example Shadow Plot](docs/plots/shadows.png#gh-light-mode-only)

> [!Warning]
> Versions 0.8 and 0.9 came with major breaking changes. Please be aware that `TimeSeries(t, x)` should now be written as `Timeseries(x, t)`.
> Most package methods have been distributed across multiple sub-packages, listed below.
> 1. Core package functionality moved to a minimal-dependency package [TimeseriesBase.jl](https://www.github.com/brendanjohnharris/TimeseriesBase.jl)
> 2. Plotting utilities have been moved to [TimeseriesMakie.jl](https://www.github.com/brendanjohnharris/TimeseriesMakie.jl), with recipes updated for the latest breaking Makie version
> 3. `progressmap` functionality has been moved to [MoreMaps.jl](https://www.github.com/brendanjohnharris/MoreMaps.jl)
> 4. Documentation has been moved to [TimeseriesDocs.jl](https://www.github.com/brendanjohnharris/TimeseriesDocs.jl)
> 5. Surrogate methods have been moved to [TimeseriesToolsSurrogates.jl](https://www.github.com/brendanjohnharris/TimeseriesToolsSurrogates.jl)

For [feature extraction and classification](https://brendanjohnharris.github.io/TimeseriesDocs.jl/dev/TimeseriesTools/analysis/features), use [TimeseriesFeatures.jl](https://github.com/brendanjohnharris/TimeseriesFeatures.jl) to define your own features or combine sets from [Catch22.jl](https://github.com/brendanjohnharris/Catch22.jl), [CatchaMouse16.jl](https://github.com/brendanjohnharris/CatchaMouse16.jl), and [PyHCTSA.jl](https://github.com/brendanjohnharris/PyHCTSA.jl).

### Feature spotlight:
- **One type for everything**: values, time points, units, and metadata live in a single `DimensionalData`-backed array.
- **Type dispatch**: regular, irregular, and multivariate series and spectra select the right algorithm automatically.
- **Units end to end**: frequencies, power, and amplitudes stay dimensionally consistent via [Unitful](https://github.com/PainterQubits/Unitful.jl).
- **Spectra**: power and energy spectra, plus wavelet spectrograms.
- **Data wrangling**: `interpolate`, `upsample`, `resample`, `downsample` (anti-aliased), and `impute`.
- **Signal processing**: bandpass/highpass/lowpass filters, Hilbert transform, instantaneous phase/frequency/amplitude.
- **Spike trains**: point-process types, spike spectra, and the spike-time tiling coefficient.
- **Light by default**: heavy analysis loads on demand through package extensions.



## Installation

To install TimeseriesTools.jl, simply run the following command in your Julia REPL:

```julia
] add TimeseriesTools
```

## Usage

Here's a quick example to get you started, which also needs `] add TimeseriesMakie CairoMakie Unitful`:

```julia
using TimeseriesTools, TimeseriesMakie, CairoMakie, Unitful

# Generate some quick brown noise
t = 0.005:0.005:1e5
x = colorednoise(t*u"s")*u"V" # ::AbstractTimeseries
plot(x[1:10000])
S = powerspectrum(x, 0.001)
plotspectrum(S)
```

![Example Time-series Plot](docs/plots/timeseries_dark.png#gh-dark-mode-only)
![Example Spectrum Plot](docs/plots/powerspectrum_dark.png#gh-dark-mode-only)
![Example Time-series Plot](docs/plots/timeseries.png#gh-light-mode-only)
![Example Spectrum Plot](docs/plots/powerspectrum.png#gh-light-mode-only)

Note that an instance of the most basic type of this package, the `AbstractTimeseries`, can be generated with:
```julia
t = 0:0.01:1
x = sin.(t)
Timeseries(x, t)
```
Please see the documentation for further functionality.

## Acknowledgements 🙏

TimeseriesTools.jl builds upon the excellent [DimensionalData.jl](https://github.com/rafaqz/DimensionalData.jl) package for handling dimensions and indexing in time-series data.

Happy analyzing! 🚀
