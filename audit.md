# Checks and limitations

## Scope of the question

A targeted literature and Physics Commons scan found no earlier statement or solution of this velocity-profile question. See [1] on page 11 for the clean nearest-neighbor normalization and [2] for finite-range fronts and numerical IPR results. The related discrete-time work [3] uses an internal coin. Single-target arrival at a tuned time, quantum walks on finite graphs and dynamic disorder differ from the translation-invariant late-time participation problem here. The literature search may miss work under other terminology.

## Attempts to falsify the argument

* In the oscillatory sum the front phase has a derivative tending to zero. The dyadic proof uses a lower bound proportional to the square root of the distance to the front. It keeps only the two near-front logarithms. Bulk resonances are allowed at the level of the error term. At a degenerate velocity extremum the argument fails. The question explicitly restricts to two simple extremal momenta.
* In the separated case the local weighted norm is bounded by two, the total variation on the positive half-zone. Counting the full Brillouin zone instead would weaken the bound and fail to separate these walks from the explicit trial. The radial estimate uses the even part of the centered factor and the angular Fourier convention.
* Local convergence alone could leave a plateau of nonzero velocity throughout much of the zone. The continuum constraint is therefore an inequality when deriving compactness. A strict pair is recoverable by adding a positive constant to the polynomial factor. At a true optimum strict slack would force an impossible equality of a point measure and an absolutely continuous measure. Saturation is what gives uniform convergence.
* The prescribed trial at c = 3.15 has strict slack. Its finite examples illustrate the scale but do not prove the limiting speed of an optimizer. A restricted cosine-mode search was used to find a trial and did not resolve uniqueness. Some exploratory optimizations failed to converge. They supply no claimed bounds.
* The upper and lower continuum checks were recomputed with high-precision sinc quadrature. The six discrete checks were independently compared with a sampled Fourier transform of the factor, direct quadrature of the slope and Fourier interpolation of the velocity.
* The confidence checks for the certificate reader use 103 invalid inputs. The checker requires matching case labels, correct row sizes, twelve-place decimal endpoints, strict containment and narrow intervals. No assertion about all hopping sequences is machine-verified.

## Wave propagation checks

Direct Fourier evolution used the phase sampled on 8 times the integer part of the time in momentum nodes. The raw logarithmic slope for the walk with relative second velocity harmonic 0.2 differed by about 0.0021 from the large-time prediction. One source of sensitivity is the interference harmonic at zero velocity. For a walk normalized by m = max(sin k + w sin 2k), the phase difference there from the two momenta 0 and π changes at angular frequency 2/m. The second harmonic changes at 4/m. The extra diagnostic averages the values at time shifts jπm/8 for j = 0, 1, 2, 3, so this second harmonic traverses four equally spaced phases. It fits the difference of the averaged values against the difference of the averaged logarithms of the times. The raw results are retained alongside it. No truncation or aliasing error bounds are claimed for this experiment.
