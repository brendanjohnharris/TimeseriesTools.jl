# Changelog

All notable changes to TimeseriesTools.jl.


## v0.11.0 (2026-12-29)

Breaking:

- `interpolate` and `resample` throw an error if the units of a target do not match the axis of the series: plain numbers on an axis in seconds, seconds on a plain axis, or meters on an axis in seconds. Previously, some of these targets counted in the units of the axis. Units that convert still do, such as ms and s. For plain numbers, use the interpolant itself, `curve.outer`, or add the units: `resample(x, target * u"s")`.
- On an axis in degrees, plain numbers count as radians, as elsewhere in Unitful. Previously, they counted as degrees.
- `curve.outer` throws an error for a dimension with units. Previously, it ignored them.

Fixed:

- An axis whose element type is abstract, with points in different units, is converted to the unit of its first point. Previously, the units were dropped without a conversion.


## v0.10.2 (2026-12-29)

Fixed:

- The default spectrum of a spike train was the periodogram of the whole train since v0.10.0. It missed rhythms between the requested frequencies, and its noise did not decrease with the length of the train. It now averages the periodograms of segments as long as the inverse of the frequency spacing. Trains no longer than that give the same values as before. Recompute spectra made with v0.10.0 or v0.10.1 without a `method`.
- The spectrum of a spike train with a function as its `method` could need far more lags than in v0.9.0 (since v0.10.0): 800,000 rather than 800 for a kernel of width 5 and plain times in ms. The new keyword `σ` takes the width of the kernel. It also sets the width of the default Gaussian.
- `resample` onto a dimension dropped its intervals, bounds, metadata, and categories, and `resample(x, lookup(x, 1))` gave an irregular series if the lookup has units (since v0.10.0).
- `closeneighbours` and `stoic` left out more pairs of spikes exactly `Δt` apart than v0.9.0, owing to rounding (since v0.10.0).
- The bootstrap functions dropped infinite values (since v0.10.0). They now keep them: the median of `[1, 2, 3, 4, 5, 6, Inf, Inf, Inf]` is 5 with an upper limit of `Inf`. If the average is infinite, or becomes infinite without one of the samples, the limits are `NaN` (an error in v0.9.0). `NaN` and `missing` are still dropped.
- The bootstrap averages of an array dropped its metadata, and threw an error for the element type `Any` (since v0.10.0).
- `findpeaks` accepted a window of zero or less (since v0.10.0). It throws a `DomainError` again.
- The interpolant of a series with units took no keywords (`name`, `metadata`) and could not write into an array, `curve(out, times)` (since v0.10.1).


## v0.10.1 (2026-12-28)

Fixed:

- An interpolant ignored the units of a target dimension: for `x` in seconds, `curve = interpolate(x)` gave the values at 2 s and 4 s for `curve(𝑡([2.0, 4.0]u"ms"))`. It now converts the targets, also single times with units, and incompatible units throw a `DimensionError`. For a series with units in its lookups, `interpolate` therefore returns `itp ∘ conversion`: pass `curve.outer` to `plot` and to functions of `DataInterpolations`, such as `derivative`.
- `resample` onto a dimension made from a view, such as `𝑡(view(times, 2:3))`, used the whole array behind the view.
- `phasestitch(a, b)` returned a tuple of `a` and its phase if no phase in `b` matches. It now returns `a` without the trimmed end, as for a vector of series.
- A series stored in a `CuArray` could not be displayed: `show` threw an ambiguity error.
- `fano_factor` threw a `MethodError` for spike times with units. The bin widths then need a unit as well, which can differ from that of the times.
- `generalized_phase` gave a wrong phase for times in minutes, and threw an error for times in ms and for values with units. It now converts the sampling rate to Hz, the unit of its filter. The lower frequency limit `lp` is a number in Hz. It requires GeneralizedPhase 0.1.1, since with 0.1.0 the phase depended on the unit of the values.
- The interpolant of `NaturalNeighbours` threw an `InexactError` for integer targets.


## v0.10.0 (2026-12-25)

Breaking:

- `convolve` is no longer exported: it clashed with `Distributions.convolve`, which `DistributionsExt` users load. Call `TimeseriesTools.convolve`.
- `spikefft` returns the complex Fourier transform of the spike times rather than the periodogram.
- `sttc` divides the time tiled by each train by one recording time, from the first to the last spike of both trains together, plus `Δt` at each end. Before, each train had its own, which gave too low a coefficient for sparse or bursty trains. In 3000 pairs of independent trains of 500 spikes each over 100 s, the median absolute change was 0.00037 and the largest was 0.00284.
- `findpeaks(x; strict = false)` skips `NaN` and `missing` values as if they were not there.

Fixed:

- `sttc` measured the window of the first spike from time 0, which could give a wrong coefficient for a train whose first spike comes before `Δt`, for instance at a negative time.
- `sttc` returned `NaN` if the windows of the spikes cover all of the time, as for two identical bursts (now 1), and counted spikes exactly `Δt` apart for only one of the two trains. It now accepts times with units.
- `sttc`, `stoic`, and with them the default spectrum of a spike train, counted the `false` entries of a binned spike train as spikes.
- `sttc(xs; τ)` and `stoic(xs; τ)` of several trains gave a symmetric matrix with ones on the diagonal, which only holds for `τ = 0`.
- `findpeaks(X, w)` ignored the window `w` for arrays of more than one dimension.
- `findpeaks(x; N)` returned the prominences of all peaks rather than of the `N` most prominent, and threw a `BoundsError` if there were fewer than `N` peaks.
- `findpeaks(x; strict = false)` threw an `InexactError` if a `NaN` interrupts the flank of a peak.
- `findpeaks(x; strict = false)` could miss a peak beside a `NaN`. With `strict = true` the same peak could throw an `InexactError`.
- `findpeaks` threw an `InexactError` for a flat top of three or more equal samples. With `minprom`, it left such flat peaks out.
- For `w > 1`, `findpeaks` could miss a flat top or both of two equal peaks within `w` samples. It now finds the first sample of the flat top and the first of the two peaks.
- Peak prominences could overflow for integer data. They are now floating point numbers.
- `findpeaks` gave reversed widths on a descending axis, for which `maskpeaks` marked no samples.
- `findpeaks` and `maskpeaks` threw for `dims` given as a tuple, such as `(1,)`, or as a dimension type.
- `powerspectrum(x::SpikeTrain, frange; method = :schild)` returned the periodogram squared; it is now proportional to the periodogram.
- `energyspectrum(x, f_min)` and `powerspectrum(x, f_min)` dropped the unit of `f_min`: `0.1u"Hz"` counted as 0.1 per ms if the times are in ms. The unit is now converted, and `0u"Hz"` no longer throws.
- `spikefft` shifted the spike-time vector it was given in place.
- `spikefft` threw for a `SpikeTrain` and a single frequency.
- The default spectrum of a spike train is now exact. Its shape used to depend on the frequency range and spacing. For 200 random spikes over 10 s on `0:0.1:10`, the correlation with the exact spectrum at positive frequencies was 0.2 to 0.4.
- The default spectrum of a spike train gave the values for the frequencies from 0 if the range starts elsewhere. It now accepts any range. A custom overlap function throws an `ArgumentError` for a range that does not start at 0.
- `method = :schild` counted some frequencies twice when the range included both positive and negative frequencies.
- The spectrum of a spike train dropped the last of an odd number of frequencies. With the default method, the frequencies were also too high by a factor of 1 + 1/(2n - 2) for n frequencies, and with `method = :schild` the energy was too high if the frequencies do not start at 0.
- The spectrum of a spike train with units had the wrong unit (with times in s, energy in s⁻² and power in s⁻³), and the default method threw an error. Energy now has the unit of time, and power none.
- `sttc` and `stoic` threw for a shift `τ` given with vectors of spike times.
- `stoic(xs; normalize = false)` of several trains gave ones on the diagonal rather than the energy of each train.
- `stoic` gave wrong values or `NaN` for unsigned and 8-bit integers, and threw for times with units. `closeneighbours` missed pairs of unsigned integers.
- `sttc` returned `NaN` for `Δt = 0` if all spikes coincide (now 1), and a coefficient for a negative `Δt`, which now throws an `ArgumentError`.
- `bandpass`, `highpass` and `lowpass` ignored the prefixes of units: a pass band in kHz for a time axis in seconds counted as Hz. Units are now converted.
- `bandpass`, `highpass` and `lowpass` threw on a descending time axis. `bandpass` also threw for a tuple or interval with a `designmethod`.
- `resample` ignored the unit of its target: `0.001u"s"` counted as 0.001 ms on a time axis in ms. The target is now converted to the unit of the axis.
- `interpolate`, `resample`, `upsample` and `impute` threw for `PCHIPInterpolation`, which is a function rather than a type, and could not use Hermite splines. They now accept any function of the values and times.
- `isoamplitude` was a quarter of a cycle behind its input: it returned the sine of the phase, and now returns the cosine. For the previous values use `sin.(analyticphase(x))`. It also threw for several channels with units.
- `phasestitch` matched the segment after a skipped one to the skipped segment, so that the phase could jump.
- `closeneighbours` compared the values of two spike trains (all `true`) rather than their times.
- `TimeseriesTools.convolve` threw an `AssertionError` for a binned spike train.
- `bootstrapaverage`, `bootstrapmean` and `bootstrapmedian` returned an unnamed tuple for fewer than 5 values, and threw for a matrix of integers.
- The bootstrap functions now skip `missing` and infinite values as well as `NaN`. With fewer than five values left, the estimate and limits keep the unit of the data.
- `madev` used 1, 2, 3, ... time units as its default lags, whatever the sampling period: lags longer than the series gave 0, and lags between samples were rounded. On a unitful time axis, the default lags threw an error. They are now multiples of the sampling period.
- `madev` threw an `InexactError` for integers, gave wrong values for unsigned integers, and read outside the data for negative lags, which now throw an `ArgumentError`.
- `instantaneousfreq` threw a `DimensionError` on a unitful time axis, and an `ArgumentError` for more than one channel.
- `gammarenewal(x::SpikeTrain, α, θ)` threw a `MethodError`; it now returns a train with as many spikes as `x`.
- `gammarenewal` drew the initial time from the global random number generator, even if given an `rng`.
- `ComplexityMeasuresExt` defined an `allprobabilities_and_outcomes` method that called an undefined `decompose`, and so always threw; removed.


## v0.9.0 (2026-09-20)

Breaking:

- Surrogate methods moved to [TimeseriesToolsSurrogates.jl](https://www.github.com/brendanjohnharris/TimeseriesToolsSurrogates.jl); `GammaRenewal`, `NDFT`, `RandomJitter`, `nansubarray` and `phaserand!` are no longer exported, and `TimeseriesSurrogates` is no longer a dependency.
- `Distributions` moved behind a `DistributionsExt` extension; the `InverseFunctions` dependency was dropped.
- Removed `SignalDecompositionExt`.
- Minimum Julia version raised to 1.11.
- `NaturalNeighbours` interpolation now extends `TimeseriesTools.interpolate` rather than `NaturalNeighbours.interpolate`.
- New exported names (`interpolate`, `resample`, `impute`, `stderror`, and the MAPPLE accessors) may conflict with other packages under `using`.
- `fit_mapple(log_f, log_s; w)`: the peak-finder smoothing window is now `window`. `w` is reserved for the residual weights of the refinement, and `fit(MAPPLE, s; w = true)` forwards it there.
- `phasestitch` now includes its first segment. Previously the output began at the second, so results are longer by one segment; see Fixed below.
- `TimeseriesMakie` removed from `[weakdeps]` and `[compat]`. No extension used it, so it only constrained resolution: v0.7-0.8.0 capped `TimeseriesMakie` at 0.2, which made newer versions unresolvable alongside this package. Completes the decoupling begun in v0.8.0.

Added:

- Expanded MAPPLE interface: parameter accessors (`betas`, `breakpoints`, `peakfreqs`, `peaksigmas`, `peakamplitudes`, and Hz-reporting variants), `logweights`, BIC-based component selection, a `fix` keyword for held parameters, and `stderror`/`vcov`/`rsquared` through `OptimExt` (which now also requires `ForwardDiff`).
- Interpolation and resampling interface: `interpolate`, `upsample`, `downsample`, `resample` and `impute`, with joint N-dimensional interpolation through `DataInterpolationsNDExt`.

Fixed:

- `bandpass` under DSP 0.8.
- `phasestitch` dropped its first segment: the loop matched each segment against its predecessor but only ever collected the successor's tail, so the opening segment never reached the output.
- `phasestitch` threw `ArgumentError` ("reducing over an empty collection") when no segment phases matched within `tol`, rather than returning what it had. Reachable with short inputs, and intermittent, since matching depends on the data.
- `convolve` with a positive `range` returned a closure rather than `0.0` where no spike lay within range.
- `waveletspectrogram` on array views. ContinuousWavelets reads the compute device off the outermost array wrapper, so from v1.2.2 it rejects a view, reshape or adjoint against a dense daughter matrix; inputs are now materialised first, preserving the device. Requires ContinuousWavelets v1.2.2.
- `waveletspectrogram` on a `MultivariateTimeseries` now runs as a single batched transform rather than a transform per column, and no longer discards its positional and keyword arguments.
- `waveletspectrogram` on GPU data no longer copies to the host. The bundled `cwt(::CuArray, ...)` method was written against ContinuousWavelets v1.1 internals and errors under v1.2.2; it has been removed in favour of upstream's own GPU support.
- `CUDAExt` no longer requires `ContinuousWavelets` to be loaded, and `ContinuousWaveletsExt` no longer requires `Mmap`.

## v0.8.1 (2026-03-08)

- DimensionalData v0.30 compatibility (method-ambiguity and `ustrip` fixes).
- CI: scheduled and dispatch triggers; runs on all branches.
- Test fixes: seeded Optim test, `Random` added to test deps.

## v0.8.0 (2025-09-02)

- Folded `TimeseriesBase` into the package; removed standalone docs site.
- Stopped re-exporting `TimeseriesMakie` to break a circular dependency.
- Aqua fixes; updated `Normalization` compat.

## v0.7.1 / v0.7.0 (2025-08-24)

- Release line for `TimeseriesMakie` split-out; Makie dependency removed from core.
- Finalized `TimeseriesPlots`/`TimeseriesMakie` compatibility.
- Dropped greedy Unitful exponents.

## v0.6.3 (2025-04-29)

- Multivariate `findpeaks` fix.
- `DataInterpolations` compat; relaxed gamma-renewal test.

## v0.6.2 (2025-01-19)

- `Obs` (Observation) dimension added.
- `spikeraster` plot with rate sorting; multiple spectrum-plot limit fixes.
- `ProgressMap` scheduler options with version guards; Dagger backend behind an extension.

## v0.6.1 (2024-12-10)

- DOI added; dummy `timescale` method; minor fixes.

## v0.6.0 (2024-11-15)

- `DataInterpolations` replaces `Dierckx` for interpolation.
- `ProgressMap` gains multiple backends (default `ProgressLogging`, optional `Dagger` extension).
- Shadow trajectories, generalized phase, and `ustrip` fixes.
- Switched to `LTS` for tests.

## v0.5.x (2024-08 to 2024-11)

- v0.5.4: Coarse-graining fix; `TDim` dimension type (DimensionalData-style).
- v0.5.3: DimensionalData v0.29 bump; removed `SSSet`.
- v0.5.2/v0.5.1: Removed `Requires`-based loading in favour of package extensions; printing/test cleanups.
- v0.5.0: Broad refactor for DimensionalData v0.28 (breaking); test-suite overhaul, IO and `ustripall` fixes; `TimeseriesSurrogates` temporarily moved into deps.

## v0.4.0 (2024-08-20)

- Replaced `DimArray` with a custom `ToolsArray` type; new type system across the package.
- Mean-squared displacement, partition tests, `maskpeaks`.
- Makie v0.21 compat; multidimensional FT surrogates; bandpass over columns.
- `tsv` for saving time series.

## v0.3.0 (2024-01-27)

- Central derivatives for irregular time series.
- Coarse-graining for arrays; generalized phase; unitful interpolation fixes.
- `findpeaks`; dimension matching; alignment.
- Switched interpolation to `Dierckx`.

## v0.2.x (2023-06 to 2023-11)

- v0.2.5/v0.2.4: GPU test updates; spike-train spectra via autocovariance; peak detection on power-spectrum plot; instantaneous frequency.
- v0.2.3: Wavelet transform; CUDA extension for wavelets; spike-train surrogates; analytic phase/amplitude; windowing functions; spike-time tiling coefficient and covariance.
- v0.2.2/v0.2.1: Spike-train types and power spectra; buffer; more flexible `TimeSeries` construction.
- v0.2.0: DSP extension with bandpass methods and phasestitch; preliminary `DateTime` support; traces recipe; unit-power normalization; updated save/load.

## v0.1.0 (2023-04-16)

- Initial release: time-series types, energy/power spectra, Unitful integration, Normalization, plotting recipes, docs and tests.

## Initial commit (2023-04-13)

- Bootstrapped from PkgTemplates.
