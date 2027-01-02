## baseline distributions and the points at which the round trip is checked
dists <- list(
  list(k = 0:12,   args = list("weibull", shape = 1.5, scale = 3)),
  list(k = 0:15,   args = list("gamma", shape = 5, rate = 1)),
  list(k = 0:15,   args = list("lnorm", meanlog = 1, sdlog = 0.5)),
  list(k = 0:40,   args = list("exp", rate = 0.3)),
  list(k = -20:20, args = list("norm", mean = 0, sd = 5)),
  list(k = -20:30, args = list("logis", location = 2, scale = 2)),
  list(k = 0:9,    args = list("unif", min = 0, max = 10)))

call_with <- function(f, x, args, ...) do.call(f, c(list(x), args, list(...)))

for (dist in dists)
{
  a    <- dist$args
  k    <- dist$k
  name <- a[[1]]

  test_that(paste0("pmf follows the definition, sums to one and agrees with the cdf: ", name), {
    kk  <- -400:2000
    pmf <- call_with(ddiscretized, kk, a)
    P   <- get(paste0("p", name))
    expect_equal(pmf, call_with(P, kk + 1, a[-1]) - call_with(P, kk, a[-1]), tolerance = 1e-12)
    expect_equal(sum(pmf), 1, tolerance = 1e-12)
    expect_equal(cumsum(pmf), call_with(pdiscretized, kk, a), tolerance = 1e-12)
  })

  test_that(paste0("quantile inverts the cdf in both tails and in the log scale: ", name), {
    p <- call_with(pdiscretized, k, a)
    s <- call_with(pdiscretized, k, a, lower.tail = FALSE)
    expect_equal(call_with(qdiscretized, p, a), k)
    expect_equal(call_with(qdiscretized, s, a, lower.tail = FALSE), k)
    expect_equal(call_with(qdiscretized, log(p), a, log.p = TRUE), k)
    expect_equal(call_with(qdiscretized, log(s), a, lower.tail = FALSE, log.p = TRUE), k)
  })

  test_that(paste0("quantile is the smallest k with P(X <= k) >= p: ", name), {
    p <- seq(0.005, 0.995, by = 0.0101)
    q <- call_with(qdiscretized, p, a)
    expect_true(all(call_with(pdiscretized, q, a) >= p * (1 - 1e-12)))
    expect_true(all(call_with(pdiscretized, q - 1, a) < p))
    expect_equal(call_with(qdiscretized, 1 - p, a, lower.tail = FALSE), q)
  })
}

test_that("the discretized exponential is geometric", {
  p <- c(0, 0.1, 0.5, 0.9, 1)
  expect_equal(ddiscretized(0:30, "exp", rate = 0.3), dgeom(0:30, 1 - exp(-0.3)))
  expect_equal(qdiscretized(p, "exp", rate = 0.3), qgeom(p, 1 - exp(-0.3)))
})

test_that("quantiles at p = 0 and p = 1 are the end points of the support", {
  expect_equal(qdiscretized(c(0, 1), "unif", min = 0, max = 10), c(0, 9))
  expect_equal(qdiscretized(c(1, 0), "unif", min = 0, max = 10, lower.tail = FALSE), c(0, 9))
  expect_equal(qdiscretized(c(0, 1), "unif", min = 0.5, max = 9.5), c(0, 9))
  expect_equal(qdiscretized(c(0, 1), "norm"), c(-Inf, Inf))
  expect_equal(qdiscretized(c(0, 1), "weibull", shape = 1.5, scale = 3), c(0, Inf))
})

test_that("both tails are computed without loss of precision", {
  k <- c(-30, -10, -9, -8)
  expect_equal(ddiscretized(k, "norm") / (pnorm(k + 1) - pnorm(k)), rep(1, 4))
  expect_equal(pdiscretized(k, "norm") / pnorm(k + 1), rep(1, 4))
  expect_true(all(is.finite(ddiscretized(k, "norm", log = TRUE))))

  k <- c(8, 9, 10, 30)
  expect_equal(ddiscretized(k, "norm") / ddiscretized(-k - 1, "norm"), rep(1, 4))
})

test_that("empty, missing, infinite and invalid arguments are handled", {
  expect_identical(ddiscretized(numeric(0), "exp"), numeric(0))
  expect_identical(pdiscretized(numeric(0), "exp"), numeric(0))
  expect_identical(qdiscretized(numeric(0), "exp"), numeric(0))
  expect_true(is.na(ddiscretized(NA_real_, "exp")))
  expect_true(is.na(qdiscretized(NA_real_, "exp")))
  expect_equal(ddiscretized(c(-Inf, Inf), "norm"), c(0, 0))
  expect_true(all(is.nan(suppressWarnings(qdiscretized(c(-0.1, 1.1), "exp")))))
  expect_error(ddiscretized(1, "nonexistent"), "must be defined")
  expect_error(pdiscretized(1, "nonexistent"), "must be defined")
  expect_error(qdiscretized(0.5, "nonexistent"), "must be defined")
})

test_that("non-integer values have probability zero, with a warning", {
  expect_warning(d <- ddiscretized(c(2, 2.5, 3, NA, -0.5), "exp", rate = 0.3), "non-integer")
  expect_equal(d, c(dgeom(2, 1 - exp(-0.3)), 0, dgeom(3, 1 - exp(-0.3)), NA, 0))
  expect_warning(d <- ddiscretized(2.5, "exp", rate = 1:3, log = TRUE), "non-integer")
  expect_equal(d, rep(-Inf, 3))
  expect_warning(d <- discretized("exp")$ddexp(2.5, rate = 0.3), "non-integer")
  expect_equal(d, 0)

  ## rounding error is not a non-integer value
  expect_silent(d <- ddiscretized(c(3 - 1e-12, 3 + 1e-12, (0.1 + 0.2) * 10), "exp", rate = 0.3))
  expect_equal(d, rep(dgeom(3, 1 - exp(-0.3)), 3))
  expect_silent(ddiscretized(c(-Inf, Inf, NA), "norm"))

  ## P(Y <= q) is defined for any q
  expect_silent(p <- pdiscretized(c(2.5, -0.5), "exp", rate = 0.3))
  expect_equal(p, c(pgeom(2, 1 - exp(-0.3)), 0))
})

test_that("NaN is returned, with a warning, where the baseline survival function increases", {
  ## exponential with S(0) = 0 instead of S(0) = 1
  pwrong <- function(q, rate = 1, lower.tail = TRUE) replace(pexp(q, rate, lower.tail), q <= 0, 0)
  qwrong <- function(p, rate = 1, lower.tail = TRUE) qexp(p, rate, lower.tail)
  right <- dgeom(1:5, 1 - exp(-0.3))

  expect_warning(d <- ddiscretized(0:5, "wrong", rate = 0.3), "increases")
  expect_identical(d[1], NaN)
  expect_equal(d[-1], right)
  expect_warning(d <- ddiscretized(0:5, "wrong", log = TRUE, rate = 0.3), "increases")
  expect_identical(d[1], NaN)
  expect_equal(d[-1], log(right))
  dw <- discretized("wrong")
  expect_warning(d <- dw$ddwrong(0, rate = 0.3), "increases")
  expect_identical(d, NaN)

  ## no warning at the other points, nor for rounding error in the tails
  expect_silent(d <- ddiscretized(1:5, "wrong", rate = 0.3))
  p1mF <- function(q, lower.tail = TRUE) if (lower.tail) pnorm(q) else 1 - pnorm(q)
  expect_silent(d <- ddiscretized(-50:50, "1mF"))
  expect_equal(d, ddiscretized(-50:50, "norm"), tolerance = 1e-12)
  for (dist in dists) expect_silent(call_with(ddiscretized, -400:2000, dist$args))
})

test_that("quantiles do not depend on errors of the baseline at p = 0, p = 1 and q = 0", {
  pwrong <- function(q, rate = 1, lower.tail = TRUE) replace(pexp(q, rate, lower.tail), q <= 0, 0)
  qwrong <- function(p, rate = 1, lower.tail = TRUE) replace(qexp(p, rate, lower.tail), p == 0 | p == 1, Inf)
  p <- c(0.01, 0.2, 0.5, 0.9, 0.999)
  for (lower in c(TRUE, FALSE))
  {
    expect_equal(qdiscretized(p, "wrong", lower.tail = lower, rate = 0.3),
                 qgeom(p, 1 - exp(-0.3), lower.tail = lower))
  }
})

test_that("log.p returns the logarithm of the cdf in both tails", {
  k <- -5:15
  for (dist in dists)
  {
    for (lower in c(TRUE, FALSE))
    {
      expect_equal(call_with(pdiscretized, k, dist$args, lower.tail = lower, log.p = TRUE),
                   log(call_with(pdiscretized, k, dist$args, lower.tail = lower)))
    }
  }

  ## finite when the probability is too small for double precision
  expect_equal(pdiscretized(2999, "exp", rate = 1, lower.tail = FALSE, log.p = TRUE), -3000)

  ## baseline without a log.p argument
  in_workspace(list(pnolog = function(q, rate, lower.tail = TRUE) pexp(q, rate, lower.tail)), {
    expect_equal(pdiscretized(0:5, "nolog", rate = 0.3, log.p = TRUE), log(pgeom(0:5, 1 - exp(-0.3))))
  })
})

test_that("vectors of parameters are recycled", {
  expect_equal(ddiscretized(1, "exp", rate = 1:3), dgeom(1, 1 - exp(-(1:3))))
  expect_equal(qdiscretized(0.9, "exp", rate = c(0.1, 1)), qgeom(0.9, 1 - exp(-c(0.1, 1))))
})

test_that("random deviates follow the pmf", {
  set.seed(1)
  y <- rdiscretized(50000, "norm", mean = 0, sd = 2)
  k <- -4:4
  freq <- sapply(k, function(i) mean(y == i))
  expect_true(all(y == floor(y)))
  expect_true(all(abs(freq - ddiscretized(k, "norm", mean = 0, sd = 2)) < 0.01))
  expect_length(rdiscretized(c(3, 8, 2), "exp"), 3)
})
