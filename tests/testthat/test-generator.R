test_that("generated functions have the expected names and arguments", {
  f <- discretized("weibull")
  expect_named(f, c("ddweibull", "pdweibull", "qdweibull", "rdweibull"))
  expect_named(formals(f$ddweibull), c("x", "shape", "scale", "log"))
  expect_named(formals(f$pdweibull), c("q", "shape", "scale", "lower.tail", "log.p"))
  expect_named(formals(f$qdweibull), c("p", "shape", "scale", "lower.tail", "log.p"))
  expect_named(formals(f$rdweibull), c("n", "shape", "scale"))
  expect_named(discretized("norm", name = "discnorm"), c("ddiscnorm", "pdiscnorm", "qdiscnorm", "rdiscnorm"))
})

test_that("generated functions agree with d-, p-, q- and rdiscretized", {
  dists <- list(
    list("weibull", shape = 1.5, scale = 3),
    list("gamma", shape = 5, rate = 2),
    list("gamma", shape = 5, scale = 0.5),
    list("lnorm", meanlog = 1, sdlog = 0.5),
    list("exp", rate = 0.3),
    list("norm", mean = 1, sd = 5),
    list("t", df = 4),
    list("beta", shape1 = 2, shape2 = 3),
    list("unif", min = 0, max = 10))
  k <- -5:15
  p <- c(0, 0.1, 0.5, 0.9, 1)
  for (a in dists)
  {
    f   <- discretized(a[[1]])
    par <- a[-1]
    expect_equal(do.call(f[[1]], c(list(k), par)), do.call(ddiscretized, c(list(k), a)))
    expect_equal(do.call(f[[1]], c(list(k), par, log = TRUE)), do.call(ddiscretized, c(list(k), a, log = TRUE)))
    expect_equal(do.call(f[[2]], c(list(k), par, lower.tail = FALSE)), do.call(pdiscretized, c(list(k), a, lower.tail = FALSE)))
    expect_equal(do.call(f[[2]], c(list(k), par, log.p = TRUE)), do.call(pdiscretized, c(list(k), a, log.p = TRUE)))
    expect_equal(do.call(f[[3]], c(list(p), par)), do.call(qdiscretized, c(list(p), a)))
    expect_equal(do.call(f[[3]], c(list(log(p)), par, log.p = TRUE)), do.call(qdiscretized, c(list(log(p)), a, log.p = TRUE)))
    set.seed(1); y1 <- do.call(f[[4]], c(list(20), par))
    set.seed(1); y2 <- do.call(rdiscretized, c(list(20), a))
    expect_equal(y1, y2)
  }
})

test_that("default values, positional and missing parameters behave as in the baseline", {
  f <- discretized("gamma")
  expect_silent(f$ddgamma(0:3, shape = 2, scale = 3))
  expect_equal(f$ddgamma(0:3, 2, 1 / 3), f$ddgamma(0:3, shape = 2, scale = 3))
  expect_equal(discretized("norm")$ddnorm(0:3), ddiscretized(0:3, "norm"))
  expect_error(f$ddgamma(0:3), "shape")
  g <- function(x, shape, rate, scale) f$ddgamma(x, shape = shape, scale = scale)
  expect_equal(g(0:3, 2, scale = 3), f$ddgamma(0:3, shape = 2, scale = 3))
})

test_that("invalid requests give informative errors", {
  expect_error(discretized("nonexistent"), "must be defined")
  expect_error(discretized("weibull", name = "weibull"), "must differ")
  in_workspace(list(pclash = function(q, p, lower.tail = TRUE) q, qclash = function(p, lower.tail = TRUE) p), {
    expect_error(discretized("clash"), "parameter name not allowed: p")
  })
})

test_that("user-defined functions in the R standard can be used", {
  ## Rayleigh distribution, equal to a Weibull with shape 2 and scale sqrt(2) * sigma
  rayleigh <- list(
    drayleigh = function(x, sigma, log = FALSE) dweibull(x, 2, sqrt(2) * sigma, log = log),
    prayleigh = function(q, sigma, lower.tail = TRUE, log.p = FALSE) pweibull(q, 2, sqrt(2) * sigma, lower.tail, log.p),
    qrayleigh = function(p, sigma, lower.tail = TRUE, log.p = FALSE) qweibull(p, 2, sqrt(2) * sigma, lower.tail, log.p),
    rrayleigh = function(n, sigma) rweibull(n, 2, sqrt(2) * sigma))
  in_workspace(rayleigh, {
    f <- discretized("rayleigh")
    expect_named(formals(f$ddrayleigh), c("x", "sigma", "log"))
    p <- c(0.1, 0.5, 0.9)
    expect_equal(f$ddrayleigh(0:9, sigma = 3), ddiscretized(0:9, "weibull", shape = 2, scale = sqrt(2) * 3))
    expect_equal(f$pdrayleigh(0:9, sigma = 3), pdiscretized(0:9, "weibull", shape = 2, scale = sqrt(2) * 3))
    expect_equal(f$qdrayleigh(p, sigma = 3), qdiscretized(p, "weibull", shape = 2, scale = sqrt(2) * 3))
    set.seed(1); x <- f$rdrayleigh(20, sigma = 3)
    set.seed(1); expect_equal(x, rdiscretized(20, "rayleigh", sigma = 3))
  })
})

test_that("a quantile function that refuses p = 0 and p = 1 can be used", {
  strict <- list(pstrict = pexp, qstrict = function(p, rate = 1, lower.tail = TRUE)
  {
    if(any(p <= 0 | p >= 1)) stop("p must be in (0, 1)")
    qexp(p, rate, lower.tail)
  })
  in_workspace(strict, {
    p <- c(1e-10, 0.1, 0.5, 0.9)
    expect_equal(qdiscretized(p, "strict", rate = 0.3), qdiscretized(p, "exp", rate = 0.3))
    expect_equal(qdiscretized(p, "strict", rate = 0.3, lower.tail = FALSE), qdiscretized(p, "exp", rate = 0.3, lower.tail = FALSE))
  })
})

test_that("functions outside the R standard are refused with a clear message", {
  nonstandard <- list(pnonstd = function(q, rate) pexp(q, rate), qnonstd = function(p, rate) qexp(p, rate))
  in_workspace(nonstandard, {
    expect_error(ddiscretized(1, "nonstd", rate = 1), "'pnonstd' must have a 'lower.tail' argument")
    expect_error(pdiscretized(1, "nonstd", rate = 1), "'pnonstd' must have a 'lower.tail' argument")
    expect_error(qdiscretized(0.5, "nonstd", rate = 1), "'qnonstd' must have a 'lower.tail' argument")
    expect_error(rdiscretized(1, "nonstd", rate = 1), "'qnonstd' must have a 'lower.tail' argument")
    expect_error(discretized("nonstd"), "'pnonstd' must have a 'lower.tail' argument")
  })
  in_workspace(list(ponlycdf = function(q, lower.tail = TRUE) q), {
    expect_error(discretized("onlycdf"), "function 'qonlycdf' must be defined")
  })
})

test_that("generated functions work in fitdistrplus", {
  skip_if_not_installed("fitdistrplus")
  f <- discretized("weibull")
  set.seed(1)
  x <- f$rdweibull(500, shape = 1.5, scale = 3)
  in_workspace(f, {
    fit <- fitdistrplus::fitdist(x, "dweibull", start = list(shape = 1, scale = 2), lower = c(0, 0), discrete = TRUE)
  })
  loglik <- function(par) sum(f$ddweibull(x, par[1], par[2], log = TRUE))
  opt <- optim(c(1, 2), function(par) -loglik(par), method = "L-BFGS-B", lower = c(0.01, 0.01))
  expect_equal(fit$convergence, 0)
  expect_equal(fit$loglik, -opt$value, tolerance = 1e-6)
  expect_equal(unname(fit$estimate), opt$par, tolerance = 1e-2)
})
