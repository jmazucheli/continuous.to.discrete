#' @importFrom stats runif
#'
#' @name ddiscretized
#' @aliases ddiscretized
#'
#' @title Probability mass function of a discretized distribution
#'
#' @description Evaluates the probability mass function (pmf) of the discrete analogue of a continuous distribution, obtained by the method of Nakagawa and Osaki (1975).
#'
#' @author Josmar Mazucheli \email{jmazucheli@gmail.com}
#'
#' @references
#'
#' Nakagawa, T., Osaki, S. (1975). The discrete Weibull distribution. \emph{IEEE Transactions on Reliability}, \bold{24}(5), 300--301. \doi{10.1109/TR.1975.5214915}
#'
#' Chakraborty, S. (2015). Generating discrete analogues of continuous probability distributions: a survey of methods and constructions. \emph{Journal of Statistical Distributions and Applications}, \bold{2}, 6. \doi{10.1186/s40488-015-0028-6}
#'
#' @param x vector of integers at which the pmf is evaluated. Non-integer values are rounded down.
#' @param distname character string giving the name of the baseline continuous distribution, without the \code{d}, \code{p}, \code{q} or \code{r} prefix (for example, \code{"weibull"}, the default, for the discrete Weibull and \code{"gamma"} for the discrete gamma distribution).
#' @param log logical; if \code{TRUE}, the logarithm of the pmf is returned.
#' @param ... parameters of the baseline continuous distribution, passed to its R functions. They should be given by name. Vectors of parameters are recycled as in the baseline functions.
#'
#' @return A numeric vector with the values of the pmf or, if \code{log = TRUE}, their logarithms. The pmf is zero outside the support. Missing values in \code{x} give \code{NA}, and invalid parameters give \code{NaN}, usually with a warning.
#'
#' @seealso \code{\link{pdiscretized}}, \code{\link{qdiscretized}}, \code{\link{rdiscretized}}, \code{\link[stats]{Weibull}}.
#'
#' @details
#' Let \eqn{Y = \lfloor X \rfloor}{Y = floor(X)}, where \eqn{X} has the baseline distribution, with survival function \eqn{S(\cdot\mid\boldsymbol{\theta})}{S(.|\theta)}. The pmf of \eqn{Y} is
#' \deqn{P(Y = k) = S(k\mid\boldsymbol{\theta}) - S(k+1\mid\boldsymbol{\theta}),}{P(Y = k) = S(k|\theta) - S(k + 1|\theta),}
#' where \eqn{k = 0, 1, \ldots}{k = 0, 1, ...} for a baseline distribution on the positive real line and \eqn{k = 0, \pm 1, \pm 2, \ldots}{k = 0, +/-1, +/-2, ...} for one on the whole real line. In the left tail, the equivalent form \eqn{F(k+1\mid\boldsymbol{\theta}) - F(k\mid\boldsymbol{\theta})}{F(k + 1|\theta) - F(k|\theta)}, where \eqn{F = 1 - S}, is used to avoid loss of precision. If the pmf is smaller than the smallest positive number represented in double precision, zero is returned, or \code{-Inf} if \code{log = TRUE}.
#'
#' The function \code{p<distname>} must exist and have a \code{lower.tail} argument; otherwise, an error is returned. The baseline distribution must be continuous. This is not checked: for a discrete baseline, such as \code{"pois"}, the results are not those of its discrete analogue.
#'
#' This function only returns values of the probability mass function. To obtain the probability mass function itself, with the parameters of the baseline distribution as arguments, as required by packages such as \pkg{fitdistrplus}, use \code{\link{discretized}}.
#'
#' @examples
#'
#' ## discrete Weibull distribution
#'
#' x <- 0:5
#' ddiscretized(x, 'weibull', shape = 1.5, scale = 1.5)
#'
#' ## checking against the closed form of Nakagawa and Osaki (1975)
#' q <- exp(-1 / 1.5 ^ 1.5)
#' q ^ (x ^ 1.5) - q ^ ((x + 1) ^ 1.5)
#'
#' ## discrete gamma distribution
#'
#' ddiscretized(x, 'gamma', shape = 5, rate = 1)
#'
#' ## discrete normal distribution, supported on all integers
#'
#' ddiscretized(-3:3, 'norm', mean = 0, sd = 2)
#'
#' @rdname ddiscretized
#' @export
ddiscretized <- function(x, distname = 'weibull', log = FALSE, ...)
{
  if(!isTRUE(all(x == floor(x))))
  {
    x <- floor(x)
  }

  pdistname <- paste("p", distname, sep = "")
  check_baseline(pdistname)

  pcontinuous <- function(q, distname, ...) {do.call(pdistname, list(q, ...))}

  ## P(Y = x) = S(x) - S(x + 1); in the left tail, F(x + 1) - F(x) avoids cancellation
  sf0 <- pcontinuous(q = x, distname, lower.tail = FALSE, ...)
  pmf <- sf0 - pcontinuous(q = x + 1, distname, lower.tail = FALSE, ...)
  cdf1 <- suppressWarnings(pcontinuous(q = x + 1, distname, lower.tail = TRUE, ...))
  left <- which(cdf1 < sf0)
  if(length(left) > 0)
  {
    pmf[left] <- (cdf1 - suppressWarnings(pcontinuous(q = x, distname, lower.tail = TRUE, ...)))[left]
  }
  if(log) return(log(pmf)) else return(pmf)
}
