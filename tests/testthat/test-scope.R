## one-parameter Lindley distribution, defined only inside the functions below
local_lindley <- quote({
  plindleyloc <- function(q, theta, lower.tail = TRUE)
  {
    q <- pmax(q, 0)
    sf <- (1 + theta * q / (1 + theta)) * exp(-theta * q)
    if(lower.tail) 1 - sf else sf
  }
  qlindleyloc <- function(p, theta, lower.tail = TRUE)
  {
    s <- if(lower.tail) 1 - p else p
    vapply(s, function(si)
    {
      if(is.na(si)) return(NA_real_)
      if(si <= 0) return(Inf)
      if(si >= 1) return(0)
      uniroot(function(x) plindleyloc(x, theta, lower.tail = FALSE) - si, c(0, 1000), tol = 1e-12)$root
    }, numeric(1))
  }
})
sf <- function(y, theta) (1 + theta * y / (1 + theta)) * exp(-theta * y)
pmf <- function(y, theta) sf(y, theta) - sf(y + 1, theta)

test_that("a baseline defined inside a function is found by all functions", {
  f <- function()
  {
    eval(local_lindley)
    k <- 0:10
    list(d = ddiscretized(k, "lindleyloc", theta = 0.4),
         p = pdiscretized(k, "lindleyloc", theta = 0.4),
         logp = pdiscretized(k, "lindleyloc", theta = 0.4, lower.tail = FALSE, log.p = TRUE),
         q = qdiscretized(pdiscretized(k, "lindleyloc", theta = 0.4), "lindleyloc", theta = 0.4),
         r = rdiscretized(20, "lindleyloc", theta = 0.4),
         s = summary_discretized(c(theta = 0.4), k = 3, distname = "lindleyloc", vcov = matrix(1e-4)))
  }
  out <- f()
  expect_equal(out$d, pmf(0:10, 0.4))
  expect_equal(out$p, 1 - sf(1:11, 0.4))
  expect_equal(out$logp, log(sf(1:11, 0.4)))
  expect_equal(out$q, 0:10)
  expect_true(all(out$r >= 0 & out$r == floor(out$r)))
  expect_equal(out$s$estimate, c(sum(sf(1:500, 0.4)), pmf(0, 0.4), sf(3, 0.4)))
  expect_true(all(out$s$se > 0))
  expect_false(exists("plindleyloc", envir = globalenv()))
  expect_error(ddiscretized(0, "lindleyloc", theta = 0.4), "must be defined")
})

test_that("generated functions find the baseline after the function that created them ends", {
  f <- (function() { eval(local_lindley); discretized("lindleyloc") })()
  gc()
  expect_equal(f$ddlindleyloc(0:10, theta = 0.4), pmf(0:10, 0.4))
  expect_equal(f$qdlindleyloc(f$pdlindleyloc(0:10, theta = 0.4), theta = 0.4), 0:10)
  expect_length(f$rdlindleyloc(5, theta = 0.4), 5)

  skip_if_not_installed("fitdistrplus")
  set.seed(1)
  x <- f$rdlindleyloc(200, theta = 0.4)
  in_workspace(f, {
    fit <- fitdistrplus::fitdist(x, "dlindleyloc", start = list(theta = 1), discrete = TRUE,
                                 lower = 0.01, optim.method = "L-BFGS-B")
    s <- summary_discretized(fit, k = 3)
  })
  expect_equal(s["P(Y >= 3)", "estimate"], sf(3, unname(fit$estimate)))
  expect_true(all(is.finite(as.matrix(s))))
})

test_that("the baseline is the one seen where the call is made", {
  ## a local definition masks the one in the workspace, as in any R code
  in_workspace(list(pmasked = pexp, qmasked = qexp), {
    f <- function()
    {
      pmasked <- function(q, rate, lower.tail = TRUE) pexp(q, 2 * rate, lower.tail)
      ddiscretized(0:5, "masked", rate = 1)
    }
    expect_equal(f(), ddiscretized(0:5, "exp", rate = 2))
    expect_equal(ddiscretized(0:5, "masked", rate = 1), ddiscretized(0:5, "exp", rate = 1))
    expect_equal(sapply(0:5, ddiscretized, distname = "masked", rate = 1), ddiscretized(0:5, "exp", rate = 1))

    ## environments that do not lead to the workspace
    e <- new.env(parent = baseenv())
    e$ddiscretized <- ddiscretized
    expect_equal(evalq(ddiscretized(0:5, "masked", rate = 1), e), ddiscretized(0:5, "exp", rate = 1))
  })

  ## variables that are not functions are ignored
  g <- function() { pexp <- 1; ddiscretized(0:5, "exp", rate = 1) }
  expect_equal(g(), ddiscretized(0:5, "exp", rate = 1))
})
