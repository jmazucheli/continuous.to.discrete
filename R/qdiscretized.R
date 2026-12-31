#' @name qdiscretized
#' @aliases qdiscretized
#'
#' @title Quantile function of a discretized distribution
#'
#' @description Evaluates the quantile function of the discrete analogue of a continuous distribution, obtained by the method of Nakagawa and Osaki (1975).
#'
#' @author Josmar Mazucheli \email{jmazucheli@gmail.com}
#'
#' @references
#'
#' Nakagawa, T., Osaki, S. (1975). The discrete Weibull distribution. \emph{IEEE Transactions on Reliability}, \bold{24}(5), 300--301. \doi{10.1109/TR.1975.5214915}
#'
#' @param p vector of probabilities.
#' @param distname character string giving the name of the baseline continuous distribution, without the \code{d}, \code{p}, \code{q} or \code{r} prefix (for example, \code{"weibull"}, the default, for the discrete Weibull and \code{"gamma"} for the discrete gamma distribution).
#' @param lower.tail logical; if \code{TRUE} (default), probabilities are \eqn{P(Y \leq y)}{P(Y <= y)}; otherwise, \eqn{P(Y > y)}.
#' @param log.p logical; if \code{TRUE}, probabilities \code{p} are given as \code{log(p)}. The quantiles are always on the scale of \eqn{Y}.
#' @param ... parameters of the baseline continuous distribution, passed to its R functions. They should be given by name. Vectors of parameters are recycled as in the baseline functions.
#'
#' @return A numeric vector of quantiles. Missing values in \code{p} give \code{NA}. Probabilities outside \eqn{[0, 1]} and invalid parameters give \code{NaN}, usually with a warning; some packages return an error instead.
#'
#' @seealso \code{\link{ddiscretized}}, \code{\link{pdiscretized}}, \code{\link{rdiscretized}}, \code{\link[stats]{Weibull}}.
#'
#' @details
#' Let \eqn{Y = \lfloor X \rfloor}{Y = floor(X)}, where \eqn{X} has the baseline distribution, with cumulative distribution function \eqn{F(\cdot;\boldsymbol{\theta})}{F(.; \theta)} and quantile function \eqn{Q(\cdot;\boldsymbol{\theta})}{Q(.; \theta)}. The quantile of \eqn{Y} is the smallest integer \eqn{k} such that \eqn{P(Y \leq k) = F(k+1;\boldsymbol{\theta}) \geq p}{P(Y <= k) = F(k + 1; \theta) >= p}, that is,
#' \deqn{k = \lceil Q(p;\boldsymbol{\theta}) \rceil - 1,}{k = ceiling(Q(p; \theta)) - 1,}
#' where \eqn{\lceil\cdot\rceil}{ceiling} denotes the ceiling function. It is not the integer part of \eqn{Q(p;\boldsymbol{\theta})}{Q(p; \theta)} when the latter is an integer.
#'
#' For \eqn{p = 0} and \eqn{p = 1}, the limits of the support are returned, which can be infinite; for example, 0 and 9 for the uniform distribution on \eqn{(0, 10)}. With \code{log.p = TRUE}, \code{p} is replaced by \code{exp(p)}, so that values below about \eqn{-745} are treated as \eqn{p = 0}.
#'
#' The function \code{q<distname>} must exist and have a \code{lower.tail} argument; otherwise, an error is returned. It is searched for as R does with any function: first where the call is made, which can be the inside of another function, and then in the workspace and in the attached packages. If \code{p<distname>} also exists, it is used to correct rounding errors in the quantile. The baseline distribution must be continuous. This is not checked: for a discrete baseline, such as \code{"pois"}, the results are not those of its discrete analogue.
#'
#' This function only returns values of the quantile function. To obtain the quantile function itself, with the parameters of the baseline distribution as arguments, as required by packages such as \pkg{fitdistrplus}, use \code{\link{discretized}}.
#'
#' @examples
#'
#' ## discrete Weibull distribution
#'
#' p <- c(0.1, 0.25, 0.5, 0.75, 0.9)
#' qdiscretized(p, 'weibull', shape = 1.5, scale = 1.5)
#' qdiscretized(1 - p, 'weibull', shape = 1.5, scale = 1.5, lower.tail = FALSE)
#'
#' ## the quantile function inverts the cumulative distribution function
#'
#' qdiscretized(pdiscretized(0:5, 'gamma', shape = 5, rate = 1), 'gamma', shape = 5, rate = 1)
#'
#' ## checking: the discrete exponential is a geometric distribution
#'
#' qdiscretized(p, 'exp', rate = 0.3)
#' qgeom(p, prob = 1 - exp(-0.3))
#'
#' @rdname qdiscretized
#' @export
qdiscretized <-  function(p, distname = 'weibull', lower.tail = TRUE, log.p = FALSE, ...)
{
  qdistname <- paste("q", distname, sep = "")
  env <- check_baseline(qdistname, parent.frame())

  qcontinuous <-   function(p, distname, ...) {do.call(qdistname, list(p, ...), envir = env)}
  if(log.p) p <- exp(p)

  ## smallest integer k such that P(Y <= k) = F(k + 1) >= p
  qtf <- ceiling(qcontinuous(p, distname, lower.tail = lower.tail, ...)) - 1

  ## the baseline quantile may miss an integer by rounding error: check against the cdf
  if (exists(paste("p", distname, sep = ""), envir = env, mode = "function"))
  {
    fuzz <- 64 * .Machine$double.eps
    reached <- function(k)
    {
      prob <- suppressWarnings(do.call(pdiscretized, list(k, distname, lower.tail = lower.tail, ...), envir = env))
      if(lower.tail) prob >= p * (1 - fuzz) else prob <= p * (1 + fuzz)
    }
    down <- which(is.finite(qtf) & reached(qtf - 1))
    qtf[down] <- qtf[down] - 1
    up <- which(is.finite(qtf) & !reached(qtf))
    qtf[up] <- qtf[up] + 1
  }

  ## no quantile lies below the first support point; some packages do not accept p = 0 or p = 1
  lower <- tryCatch(floor(suppressWarnings(qcontinuous(if(lower.tail) 0 else 1, distname, lower.tail = lower.tail, ...))),
                    error = function(e) -Inf)
  return(pmax(qtf, lower))
}
