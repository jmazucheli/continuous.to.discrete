# continuous.to.discrete 1.2.0 (2026-12-31)

## Changes that affect results

* `ddiscretized()`, and the functions generated from it by `discretized()`, return zero at non-integer values, with a warning, as `dpois()`. Previous versions rounded these values down and returned the probability of the integer below. As a consequence, `fitdist()`, from the 'fitdistrplus' package, no longer fits a discretized distribution to non-integer data as if they had been rounded down: it stops with an error. `pdiscretized()` still rounds down, since P(Y <= q) = P(Y <= floor(q)).

## New features

* `pdiscretized()`, and the functions generated from it by `discretized()`, have a `log.p` argument, which returns the logarithms of the probabilities. In `pdiscretized()`, it comes before the parameters of the baseline distribution, which should be given by name.
* New function `summary_discretized()`: estimates the mean, P(Y = 0) and P(Y >= k) of a fitted discretized distribution, with standard errors and confidence intervals obtained by the delta method. It accepts an object returned by `fitdist()`, from the 'fitdistrplus' package, or the estimates and their covariance matrix. Means that are not finite are identified.

## Documentation

* New vignette, "Fitting and interpreting discretized distributions", with a complete analysis: `vignette("discretized-distributions", package = "continuous.to.discrete")`.
* The help page of `discretized()` no longer uses `lower` in the 'fitdistrplus' example. In 'fitdistrplus' 1.2-6, if `lower` or `upper` is given, the standard errors returned by `fitdist()` are computed at the starting values and may be wrong; the estimates are not affected. `summary_discretized()` recomputes the covariance matrix at the estimates.
* The help pages describe the values returned in special cases (missing values, limits of the support, very small probabilities), the properties of the discretized distribution and the known limitations, including those of the use with 'fitdistrplus'.
* The discrete variable is denoted by Y, and the continuous one by X, in all help pages.
* The dependence on the parameters is written with a semicolon, as in S(y; theta), instead of a vertical bar, since the parameters are fixed and not conditioning variables.
* Added this file.

# continuous.to.discrete 1.1.0 (2026-12-31)

## Changes that affect results

* `qdiscretized()` returns the smallest integer k such that P(Y <= k) >= p. Version 1.0.0 returned the integer part of the baseline quantile, which could be one unit too large when that quantile was an integer or close to one, including at p = 1 (for example, 10 instead of 9 for the uniform distribution on (0, 10)).
* `qdiscretized()` with `lower.tail = FALSE` treats `p` as P(Y > y). In version 1.0.0, the argument had no effect on the result.
* `qdiscretized()` with `log.p = TRUE` treats `p` as log(p). Version 1.0.0 returned the logarithm of the quantile instead.
* `ddiscretized()` and `pdiscretized()` keep their precision in the left tail, where version 1.0.0 could return zero.
* The functions `p<distname>` and `q<distname>` of the baseline distribution must have a `lower.tail` argument, as the R distribution functions; otherwise, a clear error message is given.

## New features

* New function `discretized()`: generates the d, p, q and r functions of a discretized distribution, with the parameters of the baseline distribution as explicit arguments, for use with packages such as 'fitdistrplus'.

## Other changes

* `ddiscretized()` accepts a vector of length zero.
* The help pages were revised. The examples no longer depend on packages that are not declared, and the misspelled help alias `rddiscretized` was replaced by `rdiscretized`.
* Added tests, which use the 'testthat' package.

# continuous.to.discrete 1.0.0 (2016-12-12)

* First version, with the functions `ddiscretized()`, `pdiscretized()`, `qdiscretized()` and `rdiscretized()`.
