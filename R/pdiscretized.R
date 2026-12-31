#' @name pdiscretized
#' @aliases pdiscretized
#'
#' @title Cumulative distribution function of a discretized distribution
#'
#' @description Evaluates the cumulative distribution function (cdf) of the discrete analogue of a continuous distribution, obtained by the method of Nakagawa and Osaki (1975).
#'
#' @author Josmar Mazucheli \email{jmazucheli@gmail.com}
#'
#' @references
#'
#' Nakagawa, T., Osaki, S. (1975). The discrete Weibull distribution. \emph{IEEE Transactions on Reliability}, \bold{24}(5), 300--301. \doi{10.1109/TR.1975.5214915}
#'
#' Gómez-Déniz, E., Calderín-Ojeda, E. (2011). The discrete Lindley distribution: properties and applications. \emph{Journal of Statistical Computation and Simulation}, \bold{81}(11), 1405--1416.
#'
#' @param q vector of values at which the cdf is evaluated. Non-integer values are rounded down.
#' @param distname character string giving the name of the baseline continuous distribution, without the \code{d}, \code{p}, \code{q} or \code{r} prefix (for example, \code{"weibull"}, the default, for the discrete Weibull and \code{"gamma"} for the discrete gamma distribution).
#' @param lower.tail logical; if \code{TRUE} (default), probabilities are \eqn{P(Y \leq q)}{P(Y <= q)}; otherwise, \eqn{P(Y > q)}.
#' @param log.p logical; if \code{TRUE}, the logarithms of the probabilities are returned.
#' @param ... parameters of the baseline continuous distribution, passed to its R functions. They should be given by name. Vectors of parameters are recycled as in the baseline functions.
#'
#' @return A numeric vector with the values of the cdf or, if \code{lower.tail = FALSE}, of its complement. If \code{log.p = TRUE}, their logarithms are returned. Missing values in \code{q} give \code{NA}, and invalid parameters give \code{NaN}, usually with a warning.
#'
#' @seealso \code{\link{ddiscretized}}, \code{\link{qdiscretized}}, \code{\link{rdiscretized}}, \code{\link[stats]{Weibull}}.
#'
#' @details
#' Let \eqn{Y = \lfloor X \rfloor}{Y = floor(X)}, where \eqn{X} has the baseline distribution, with cdf \eqn{F(\cdot;\boldsymbol{\theta})}{F(.; \theta)} and survival function \eqn{S = 1 - F}. For any integer \eqn{k}, \eqn{P(Y \leq k) = F(k+1;\boldsymbol{\theta})}{P(Y <= k) = F(k + 1; \theta)} and \eqn{P(Y > k) = S(k+1;\boldsymbol{\theta})}{P(Y > k) = S(k + 1; \theta)}. Each tail is computed directly from the baseline function, which preserves the precision of small probabilities.
#'
#' With \code{log.p = TRUE}, the logarithm is computed by \code{p<distname>} if this function has a \code{log.p} argument, as the R distribution functions, so that it is finite even when the probability is too small to be represented in double precision. Otherwise, the logarithm of the probability is taken, which is \code{-Inf} in this case.
#'
#' With \code{lower.tail = FALSE}, the probability is that of \eqn{Y > q}, as in the R distribution functions; \eqn{P(Y \geq k)}{P(Y >= k)} is obtained with \code{q = k - 1}.
#'
#' The function \code{p<distname>} must exist and have a \code{lower.tail} argument; otherwise, an error is returned. It is searched for as R does with any function: first where the call is made, which can be the inside of another function, and then in the workspace and in the attached packages. The baseline distribution must be continuous. This is not checked: for a discrete baseline, such as \code{"pois"}, the results are not those of its discrete analogue.
#'
#' This function only returns values of the cumulative distribution function. To obtain the cumulative distribution function itself, with the parameters of the baseline distribution as arguments, as required by packages such as \pkg{fitdistrplus}, use \code{\link{discretized}}.
#'
#' @examples
#'
#' ## discrete Weibull distribution
#'
#' x <- 0:5
#' pdiscretized(x, 'weibull', shape = 1.5, scale = 1.5)
#'
#' ## checking against the closed form of Nakagawa and Osaki (1975)
#' q <- exp(-1 / 1.5 ^ 1.5)
#' 1 - q ^ ((x + 1) ^ 1.5)
#'
#' ## discrete normal distribution, supported on all integers
#'
#' pdiscretized(-3:3, 'norm', mean = 0, sd = 2)
#' pdiscretized(-3:3, 'norm', mean = 0, sd = 2, lower.tail = FALSE)
#'
#' ## logarithm of a probability smaller than the smallest positive number
#'
#' pdiscretized(100, 'norm', mean = 0, sd = 2, lower.tail = FALSE, log.p = TRUE)
#'
#' ## a user-defined baseline: one-parameter discrete Lindley distribution
#'
#' plindley <- function(q, theta, lower.tail = TRUE)
#' {
#'   q <- pmax(q, 0)
#'   sf <- (1 + theta * q / (1 + theta)) * exp(-theta * q)
#'   if(lower.tail) 1 - sf else sf
#' }
#' pdiscretized(x, 'lindley', theta = 0.2)
#'
#' @rdname pdiscretized
#' @export
pdiscretized <-  function(q, distname = 'weibull', lower.tail = TRUE, log.p = FALSE, ...)
{
  if(!isTRUE(all(q == floor(q))))
  {
    q <- floor(q)
  }

  pdistname <- paste("p", distname, sep = "")
  env <- check_baseline(pdistname, parent.frame())

  pcontinuous <- function(q, distname, ...) {do.call(pdistname, list(q, ...), envir = env)}

  if(log.p && "log.p" %in% names(formals(get(pdistname, envir = env, mode = "function"))))
  {
    return(pcontinuous(q + 1, pdistname, lower.tail = lower.tail, log.p = TRUE, ...))
  }
  cdf <- pcontinuous(q + 1, pdistname, lower.tail = lower.tail, ...)
  if(log.p) return(log(cdf)) else return(cdf)
}
