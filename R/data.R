#' @name cran_names
#' @aliases cran_names
#' @docType data
#' @keywords datasets
#'
#' @title Names of the packages available on CRAN
#'
#' @description Names of the 26226 source packages available on CRAN on 2026-12-31. The number of characters of the names is an example of a count with a minimum value: the shortest name has two characters.
#'
#' @usage cran_names
#'
#' @format A character vector of length 26226, in alphabetical order with the capital letters first.
#'
#' @details
#' The list of packages changes every day. It was collected once, on 2026-12-31, from the mirror \url{https://cloud.r-project.org}, with
#' \preformatted{pkgs <- available.packages(repos = "https://cloud.r-project.org",
#'                            type = "source", filters = "duplicates")
#' cran_names <- sort(rownames(pkgs), method = "radix")}
#' The argument \code{filters = "duplicates"} keeps the packages that do not match the version of R or the operating system in use, which are dropped by default. The packages that are part of R itself, such as \pkg{stats}, are not in the list.
#'
#' @source Comprehensive R Archive Network (CRAN), \url{https://cran.r-project.org}.
#'
#' @seealso \code{\link{discretized}}.
#'
#' @examples
#'
#' ## number of characters beyond the minimum of two
#'
#' z <- nchar(cran_names) - 2
#' c(n = length(z), mean = mean(z), variance = var(z))
#'
#' ## observed and expected frequencies, for a discretized gamma distribution
#' ## with the maximum likelihood estimates of its parameters
#'
#' dg <- discretized('gamma')
#' expected <- length(z) * dg$ddgamma(0:15, shape = 3.4373, rate = 0.5197)
#' cbind(z = 0:15, observed = tabulate(z + 1, 16), expected = round(expected, 1))
NULL

#' @name cysts
#' @aliases cysts
#' @docType data
#' @keywords datasets
#'
#' @title Numbers of cysts in kidneys exposed to steroids
#'
#' @description Counts of cysts in kidneys exposed to steroids, with many zeros and a variance larger than the mean.
#'
#' @usage cysts
#'
#' @format An integer vector of length 110.
#'
#' @details
#' The data were obtained from the table of frequencies given by El-Morshedy, Eliwa and Tyagi (2022), who attribute them to Chan et al. (2010). The original order of the observations was not published, and the values are in increasing order.
#'
#' @source
#' Chan, S.-K., Riley, P. R., Price, K. L., McElduff, F., Winyard, P. J., Welham, S. J. M., Woolf, A. S., Long, D. A. (2010). Corticosteroid-induced kidney dysmorphogenesis is associated with deregulated expression of known cystogenic molecules, as well as Indian hedgehog. \emph{American Journal of Physiology - Renal Physiology}, \bold{298}(2), F346--F356. \doi{10.1152/ajprenal.00574.2009}
#'
#' @references
#' El-Morshedy, M., Eliwa, M. S., Tyagi, A. (2022). A discrete analogue of odd Weibull-G family of distributions: properties, classical and Bayesian estimation with applications to count data. \emph{Journal of Applied Statistics}, \bold{49}(11), 2928--2952. \doi{10.1080/02664763.2021.1928018}
#'
#' @seealso \code{\link{discretized}}, \code{\link{summary_discretized}}.
#'
#' @examples
#'
#' table(cysts)
#'
#' ## fit of a discretized gamma distribution
#'
#' list2env(discretized('gamma'), envir = globalenv())
#'
#' if (requireNamespace('fitdistrplus', quietly = TRUE))
#' {
#'   fit <- fitdistrplus::fitdist(cysts, 'dgamma', start = list(shape = 1, rate = 1),
#'                                discrete = TRUE)
#'   print(summary(fit))
#'   print(summary_discretized(fit, k = 5))
#' }
NULL

#' @name goals
#' @aliases goals
#' @docType data
#' @keywords datasets
#'
#' @title Goal differences in the English Premier League, season 2006-07
#'
#' @description Goal difference, that is, goals scored minus goals conceded, of each of the 20 teams at the end of the 2006-07 season. It is an example of a discrete variable with negative values.
#'
#' @usage goals
#'
#' @format An integer vector of length 20, in the order of the final classification: Manchester United, Chelsea, Liverpool, Arsenal, Tottenham Hotspur, Everton, Bolton Wanderers, Reading, Portsmouth, Blackburn Rovers, Aston Villa, Middlesbrough, Newcastle United, Manchester City, West Ham United, Fulham, Wigan Athletic, Sheffield United, Charlton Athletic and Watford.
#'
#' @details
#' Each goal scored by a team is conceded by another, and the sum of the values is therefore zero. For this reason, the observations are not independent, and inferences that assume independence are only approximate.
#'
#' The data were obtained from Chakraborty et al. (2021), who attribute them to Karlis and Ntzoufras (2009).
#'
#' @source
#' Karlis, D., Ntzoufras, I. (2009). Bayesian modelling of football outcomes: using the Skellam's distribution for the goal difference. \emph{IMA Journal of Management Mathematics}, \bold{20}(2), 133--145.
#'
#' @references
#' Chakraborty, S., Chakravarty, D., Mazucheli, J., Bertoli, W. (2021). A discrete analog of Gumbel distribution: properties, parameter estimation and applications. \emph{Journal of Applied Statistics}, \bold{48}(4), 712--737. \doi{10.1080/02664763.2020.1744538}
#'
#' @seealso \code{\link{discretized}}.
#'
#' @examples
#'
#' sum(goals)
#'
#' ## Gumbel distribution, defined by the user
#'
#' pgumbel <- function(q, mu = 0, sigma = 1, lower.tail = TRUE)
#' {
#'   z <- exp(-(q - mu) / sigma)
#'   if (lower.tail) exp(-z) else -expm1(-z)
#' }
#' qgumbel <- function(p, mu = 0, sigma = 1, lower.tail = TRUE)
#' {
#'   if (lower.tail) mu - sigma * log(-log(p)) else mu - sigma * log(-log1p(-p))
#' }
#' dg <- discretized('gumbel')
#'
#' ## observed and fitted proportions of teams with a positive goal difference,
#' ## with the maximum likelihood estimates of the parameters
#'
#' mean(goals > 0)
#' dg$pdgumbel(0, mu = -10.10, sigma = 17.59, lower.tail = FALSE)
NULL

#' @name strikes
#' @aliases strikes
#' @docType data
#' @keywords datasets
#'
#' @title Outbreaks of strikes in the coal mining industry of the United Kingdom, 1948-1959
#'
#' @description Numbers of outbreaks of strikes in periods of four weeks. It is an example of underdispersion: the variance is smaller than the mean.
#'
#' @usage strikes
#'
#' @format An integer vector of length 156, one value for each period.
#'
#' @details
#' The data were obtained from the table of frequencies given by Alzaatreh, Lee and Famoye (2012), who attribute them to Consul (1989) and, originally, to Kendall (1961). The last class of that table is \dQuote{4 or more}, with a single observation, which is recorded here as 4. The order in time is not given in that table, and the values are in increasing order.
#'
#' @source
#' Alzaatreh, A., Lee, C., Famoye, F. (2012). On the discrete analogues of continuous distributions. \emph{Statistical Methodology}, \bold{9}(6), 589--603. \doi{10.1016/j.stamet.2012.03.003}
#'
#' @seealso \code{\link{discretized}}.
#'
#' @examples
#'
#' c(mean = mean(strikes), variance = var(strikes))
#'
#' ## generalized exponential distribution, defined by the user
#'
#' pgexp <- function(q, shape, rate, lower.tail = TRUE)
#' {
#'   logF <- shape * log1p(-exp(-rate * pmax(q, 0)))
#'   if (lower.tail) exp(logF) else -expm1(logF)
#' }
#' qgexp <- function(p, shape, rate, lower.tail = TRUE)
#' {
#'   logF <- if (lower.tail) log(p) else log1p(-p)
#'   -log(-expm1(logF / shape)) / rate
#' }
#' dge <- discretized('gexp')
#'
#' ## observed and expected frequencies, with the maximum likelihood estimates
#' ## of the parameters, and expected frequencies of the Poisson distribution
#'
#' n <- length(strikes)
#' cbind(y = 0:4, observed = tabulate(strikes + 1, 5),
#'       gexp = round(n * dge$ddgexp(0:4, shape = 4.80, rate = 1.493), 1),
#'       poisson = round(n * dpois(0:4, mean(strikes)), 1))
NULL
