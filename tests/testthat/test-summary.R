mean_of <- function(distname, ...) summary_discretized(c(...), distname = distname)["Mean", "estimate"]

test_that("the mean agrees with known values", {
  expect_equal(mean_of("exp", rate = 0.3), 1 / (exp(0.3) - 1))
  expect_equal(mean_of("exp", rate = 1e-6), 1 / (exp(1e-6) - 1), tolerance = 1e-6)
  expect_equal(mean_of("unif", min = 0, max = 10), 4.5)
  expect_equal(mean_of("norm", mean = 0.5, sd = 2), 0)
  expect_equal(mean_of("norm", mean = -20, sd = 5), -20.5)
})

test_that("heavy tails and means that are not finite are identified", {
  ## Lomax distribution: the mean is zeta(a) - 1; the second version loses the upper tail
  accurate <- function(q, a, lower.tail = TRUE) if(lower.tail) 1 - (1 + pmax(q, 0))^(-a) else (1 + pmax(q, 0))^(-a)
  inaccurate <- function(q, a, lower.tail = TRUE) {p <- 1 - (1 + pmax(q, 0))^(-a); if(lower.tail) p else 1 - p}
  in_workspace(list(paccurate = accurate, pinaccurate = inaccurate), {
    for (d in c("accurate", "inaccurate"))
    {
      expect_equal(mean_of(d, a = 2), pi^2 / 6 - 1, tolerance = 1e-5)
      expect_equal(mean_of(d, a = 1.5), 1.612375348685488, tolerance = 1e-5)
      expect_equal(mean_of(d, a = 1.1), 9.584448464950809, tolerance = 1e-5)
      expect_equal(mean_of(d, a = 1), Inf)
      expect_equal(mean_of(d, a = 0.7), Inf)
    }
  })
  expect_true(is.nan(mean_of("cauchy", location = 0, scale = 1)))
  s <- summary_discretized(c(location = 0, scale = 1), k = 2, distname = "cauchy", vcov = diag(0.01, 2))
  expect_true(all(is.na(s["Mean", ])))
  expect_true(all(is.finite(as.matrix(s[-1, ]))))
})

test_that("probabilities, standard errors and limits are correct", {
  V <- matrix(0.0004, dimnames = list("rate", "rate"))
  s <- summary_discretized(c(rate = 0.3), k = c(0, 4), distname = "exp", vcov = V)
  expect_equal(rownames(s), c("Mean", "P(Y = 0)", "P(Y >= 0)", "P(Y >= 4)"))
  expect_equal(s$estimate, c(1 / (exp(0.3) - 1), 1 - exp(-0.3), 1, exp(-1.2)))
  ## exact derivatives with respect to the rate
  expect_equal(s$se, 0.02 * c(exp(0.3) / (exp(0.3) - 1)^2, exp(-0.3), 0, 4 * exp(-1.2)), tolerance = 1e-5)
  p <- exp(-1.2)
  expect_equal(s$lower[4], plogis(qlogis(p) - qnorm(0.975) * s$se[4] / (p * (1 - p))))
  expect_equal(s$upper[1], s$estimate[1] * exp(qnorm(0.975) * s$se[1] / s$estimate[1]))
  expect_equal(unlist(s[3, ], use.names = FALSE), c(1, 0, 1, 1))
  wide <- summary_discretized(c(rate = 0.3), distname = "exp", vcov = V, level = 0.99)
  expect_true(all(wide$lower < s$lower[1:2] & wide$upper > s$upper[1:2]))
})

test_that("the covariance matrix is matched by name and validated", {
  est <- c(shape = 1.5, scale = 3)
  V <- matrix(c(0.0101, 0.0046, 0.0046, 0.0184), 2, dimnames = list(names(est), names(est)))
  expect_equal(summary_discretized(est, 3, distname = "weibull", vcov = V),
               summary_discretized(est, 3, distname = "weibull", vcov = V[2:1, 2:1]))
  expect_true(all(is.na(summary_discretized(est, distname = "weibull")$se)))
  expect_warning(s <- summary_discretized(est, distname = "weibull", vcov = diag(c(-1, 1))), "not valid")
  expect_true(all(is.na(s$se)))
  expect_error(summary_discretized(est, distname = "weibull", vcov = diag(3)), "one row and one column")
  expect_error(summary_discretized(est), "'distname' must be given")
  expect_error(summary_discretized(c(1, 2), distname = "weibull"), "named numeric vector")
  expect_error(summary_discretized(est, k = 1.5, distname = "weibull"), "integers")
})

test_that("fits from fitdistrplus are summarized with the information at the estimates", {
  skip_if_not_installed("fitdistrplus")
  f <- discretized("weibull")
  set.seed(1)
  x <- f$rdweibull(200, shape = 1.5, scale = 3)
  start <- list(shape = 1, scale = 2)
  in_workspace(f, {
    free    <- fitdistrplus::fitdist(x, "dweibull", start = start, discrete = TRUE)
    bounded <- fitdistrplus::fitdist(x, "dweibull", start = start, lower = c(0, 0), discrete = TRUE)
    s <- summary_discretized(free, k = 3)
    ## same result with bounds, although the matrix stored in the object may differ
    expect_equal(summary_discretized(bounded, k = 3), s, tolerance = 1e-2)
    expect_equal(s, summary_discretized(free$estimate, k = 3, distname = "weibull", vcov = free$vcov), tolerance = 1e-3)
    other <- fitdistrplus::fitdist(x, "dweibull", start = start, lower = c(0, 0), discrete = TRUE, method = "mge", gof = "CvM")
    expect_warning(o <- summary_discretized(other), "maximum likelihood")
    expect_true(all(is.na(o$se)))
  })
  expect_error(summary_discretized(free), "give the baseline distribution")
  expect_equal(summary_discretized(free, k = 3, distname = "weibull"), s)
})
