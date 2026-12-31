#' @name discretized
#' @aliases discretized
#'
#' @title Generate the d, p, q and r functions of a discretized distribution
#'
#' @description Creates the probability mass, cumulative distribution, quantile and random generation functions of the discrete analogue of a continuous distribution, obtained by the method of Nakagawa and Osaki (1975). The functions have the parameters of the baseline distribution as explicit arguments, so that they can be used by other packages, such as \pkg{fitdistrplus}.
#'
#' @author Josmar Mazucheli \email{jmazucheli@gmail.com}
#'
#' @references
#'
#' Nakagawa, T., Osaki, S. (1975). The discrete Weibull distribution. \emph{IEEE Transactions on Reliability}, \bold{24}(5), 300--301. \doi{10.1109/TR.1975.5214915}
#'
#' Delignette-Muller, M. L., Dutang, C. (2015). fitdistrplus: an R package for fitting distributions. \emph{Journal of Statistical Software}, \bold{64}(4), 1--34. \doi{10.18637/jss.v064.i04}
#'
#' @param distname character string giving the name of the baseline continuous distribution, without the \code{d}, \code{p}, \code{q} or \code{r} prefix (for example, \code{"weibull"} or \code{"gamma"}).
#' @param name character string giving the name of the discretized distribution. The default adds the letter \code{d} to \code{distname}; for example, \code{"dweibull"} for the discrete Weibull distribution.
#'
#' @return A named list with four functions, whose names are \code{name} preceded by \code{d}, \code{p}, \code{q} and \code{r}. For \code{distname = "weibull"}, they are \code{ddweibull}, \code{pdweibull}, \code{qdweibull} and \code{rdweibull}. After the first argument (\code{x}, \code{q}, \code{p} or \code{n}) and the parameters, the arguments are \code{log} for the first function, and \code{lower.tail} and \code{log.p} for the second and the third.
#'
#' @seealso \code{\link{ddiscretized}}, \code{\link{pdiscretized}}, \code{\link{qdiscretized}}, \code{\link{rdiscretized}}, \code{\link{summary_discretized}}.
#'
#' @details
#' The parameters and their default values are taken from the arguments of \code{p<distname>}. Both \code{p<distname>} and \code{q<distname>} must follow the standard of the R distribution functions: they must be available where \code{discretized} is called, in the workspace or in an attached package, have the vector of quantiles or probabilities as first argument, and have a \code{lower.tail} argument; otherwise, an error is returned. The generated functions call \code{\link{ddiscretized}}, \code{\link{pdiscretized}}, \code{\link{qdiscretized}} and \code{\link{rdiscretized}}, whose help pages describe the values returned in special cases. Only the parameters given by the user are passed on, so that alternative parameters, such as \code{rate} and \code{scale} of the gamma distribution, can be used. An error is returned if a parameter of the baseline has a name that would be confused with other arguments, such as \code{x}, \code{q}, \code{p}, \code{n} or \code{log}.
#'
#' The baseline distribution can be defined inside a function, as long as \code{discretized} is called directly in it. The generated functions keep access to that baseline and can be used after the function ends. If \code{discretized} is given as an argument to functions such as \code{\link{lapply}}, only the workspace and the attached packages are searched; in this case, use \code{lapply(x, function(i) discretized(i))}.
#'
#' The functions are returned in a list and are not assigned to the workspace. To compute values, they can be used directly from the list: for \code{dw <- discretized("weibull")}, \code{dw$ddweibull(0:5, shape = 1.5, scale = 3)} gives values of the probability mass function.
#'
#' Packages that find distributions by name, such as \pkg{fitdistrplus}, do not search the list. The recommended way to make the functions available to them is to place these functions in the workspace with \code{list2env(dw, envir = globalenv())}, once per session for each distribution; see \code{\link{list2env}}. Use \code{globalenv()} rather than \code{environment()}: inside a function, the latter is the local environment, where these packages do not search. The use of \code{\link{attach}} is not recommended, since each call adds another copy of the functions to the search path and they are not listed by \code{ls()}.
#'
#' The functions of the baseline distribution are not masked, since \code{name} must differ from \code{distname}. Other packages may have functions with the same names as the generated ones; in this case, use \code{name} to choose other names.
#'
#' @section Use with fitdistrplus:
#' Call \code{fitdist} with \code{discrete = TRUE} and with the starting values in \code{start}. The following points were observed in version 1.2-6 of \pkg{fitdistrplus}:
#' \itemize{
#' \item If \code{lower} or \code{upper} is given, the Hessian matrix is evaluated at the starting values. The estimates are not affected, but the standard errors, including those shown by \code{summary}, may be wrong. \code{\link{summary_discretized}} recomputes them at the estimates.
#' \item \code{method = "qme"} is not recommended: the quantiles are integers, the objective function is piecewise constant, and the starting values may be returned as estimates.
#' \item The data must be integers; check them before the fit, for example with \code{all(x == round(x))}. If any value is not an integer, the likelihood is zero for all parameter values, but \code{fitdist} does not stop: it returns the starting values as estimates, without standard errors and with \code{convergence} equal to zero. The warnings about non-integer values are the sign of this problem.
#' \item In \code{fitdistcens}, an observation right-censored at \eqn{k}, that is, \eqn{Y \geq k}{Y >= k}, must be given with \code{left = k - 1} and \code{right = NA}, since its contribution to the likelihood is the probability that \eqn{Y} exceeds \code{left}.
#' }
#'
#' @examples
#'
#' ## functions of the discrete Weibull distribution
#'
#' dw <- discretized('weibull')
#' names(dw)
#' args(dw$ddweibull)
#' dw$ddweibull(0:5, shape = 1.5, scale = 3)
#'
#' ## make the functions available by name in the workspace
#'
#' list2env(dw, envir = globalenv())
#'
#' set.seed(1)
#' x <- rdweibull(200, shape = 1.5, scale = 3)
#'
#' ## maximum likelihood estimation with the fitdistrplus package
#'
#' if (requireNamespace('fitdistrplus', quietly = TRUE))
#' {
#'   fit <- fitdistrplus::fitdist(x, 'dweibull', start = list(shape = 1, scale = 2),
#'                                discrete = TRUE)
#'   print(summary(fit))
#'
#'   ## mean and probabilities of the fitted distribution
#'   print(summary_discretized(fit, k = 3))
#' }
#'
#' @rdname discretized
#' @export
discretized <- function(distname, name = paste("d", distname, sep = ""))
{
  pdistname <- paste("p", distname, sep = "")
  ## where the function is called: the generated functions search the baseline from there
  baseline_env <- parent.frame()
  penv <- check_baseline(pdistname, baseline_env)
  check_baseline(paste("q", distname, sep = ""), baseline_env)
  if (name == distname) stop("'name' must differ from 'distname'")

  ## parameters of the baseline distribution, with their default values
  par <- formals(get(pdistname, envir = penv, mode = "function"))[-1]
  par <- par[!(names(par) %in% c("lower.tail", "log.p", "..."))]

  ## these names would be confused with arguments of the package functions
  reserved <- names(par) %in% c("x", "q", "p", "n", "log", substring("distname", 1, 1:8))
  if (any(reserved)) stop("parameter name not allowed: ", paste(names(par)[reserved], collapse = ", "))

  ## only the parameters given by the user are passed on: 'rate' and 'scale', for
  ## example, are alternative parameters of the gamma distribution
  given <- function(env)
  {
    is_given <- vapply(names(par), function(i) !eval(call("missing", as.name(i)), env), logical(1))
    mget(names(par)[is_given], envir = env)
  }

  dfun <- function(x, log = FALSE)
  {
    do.call(ddiscretized, c(list(x = x, distname = distname, log = log), given(environment())), envir = baseline_env)
  }
  pfun <- function(q, lower.tail = TRUE, log.p = FALSE)
  {
    do.call(pdiscretized, c(list(q = q, distname = distname, lower.tail = lower.tail, log.p = log.p), given(environment())), envir = baseline_env)
  }
  qfun <- function(p, lower.tail = TRUE, log.p = FALSE)
  {
    do.call(qdiscretized, c(list(p = p, distname = distname, lower.tail = lower.tail, log.p = log.p), given(environment())), envir = baseline_env)
  }
  rfun <- function(n)
  {
    do.call(rdiscretized, c(list(n = n, distname = distname), given(environment())), envir = baseline_env)
  }

  ## explicit arguments: the first one, the parameters and the logical ones
  formals(dfun) <- c(formals(dfun)[1], par, formals(dfun)[-1])
  formals(pfun) <- c(formals(pfun)[1], par, formals(pfun)[-1])
  formals(qfun) <- c(formals(qfun)[1], par, formals(qfun)[-1])
  formals(rfun) <- c(formals(rfun)[1], par)

  out <- list(dfun, pfun, qfun, rfun)
  names(out) <- paste(c("d", "p", "q", "r"), name, sep = "")
  return(out)
}

## the baseline functions must follow the standard of the R distribution functions.
## Returns the environment where the search for the function succeeds
check_baseline <- function(fname, env)
{
  ## some environments, such as those created from baseenv(), do not lead to the workspace
  if (!exists(fname, envir = env, mode = "function")) env <- globalenv()
  if (!exists(fname, envir = env, mode = "function")) stop("function '", fname, "' must be defined", call. = FALSE)
  if (!("lower.tail" %in% names(formals(get(fname, envir = env, mode = "function")))))
  {
    stop("function '", fname, "' must have a 'lower.tail' argument, as the R distribution functions", call. = FALSE)
  }
  return(env)
}
