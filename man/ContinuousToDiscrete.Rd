\name{continuous.to.discrete-package}
\alias{continuous.to.discrete-package}
\docType{package}
\title{
Overview of the continuous.to.discrete package
}
\description{
Given a continuous distribution whose \eqn{d}, \eqn{p}, \eqn{q} and \eqn{r} functions follow the standard of R, this package provides the \eqn{d}, \eqn{p}, \eqn{q} and \eqn{r} functions of its discrete analogue. The support of the discrete analogue is the set of non-negative integers when the baseline distribution is defined on the positive real line, and the set of all integers when it is defined on the whole real line.

Continuous random variables can be discretized by different methods; see Chakraborty (2015) for a survey. This package implements the method used by Nakagawa and Osaki (1975) to obtain the discrete Weibull distribution. For a continuous random variable \eqn{X} with survival function \eqn{S_X(x;\boldsymbol{\theta}) = P(X \geq x)}{S(x; \theta) = P(X >= x)}, the random variable \eqn{Y = \lfloor X \rfloor}{Y = floor(X)} has probability mass function
\deqn{P(Y = y) = S_X(y;\boldsymbol{\theta}) - S_X(y+1;\boldsymbol{\theta}),}{P(Y = y) = S(y; \theta) - S(y + 1; \theta),}
where \eqn{y} is an integer, \eqn{\boldsymbol{\theta}}{\theta} is the parameter vector of the baseline distribution and \eqn{\lfloor\cdot\rfloor}{floor} denotes the floor function. The survival function is preserved at the integers, that is, \eqn{P(Y \geq y) = S_X(y;\boldsymbol{\theta})}{P(Y >= y) = S(y; \theta)}.

Distributions discretized by this method in the literature include the Rayleigh (Roy, 2004), Burr XII and Pareto (Krishna and Pundir, 2009), inverse Weibull (Aghababaei Jazi et al., 2010), one-parameter Lindley (Gómez-Déniz and Calderín-Ojeda, 2011; Bakouch et al., 2014), gamma (Chakraborty and Chakravarty, 2012), generalized exponential of the second type (Nekoukhou et al., 2013) and inverse Rayleigh (Hussain and Ahmad, 2014) distributions.
}

\details{

The baseline distribution must have functions that follow the standard of the \eqn{d}, \eqn{p}, \eqn{q} and \eqn{r} functions of R, available in the \pkg{stats} package, in an attached package, in the workspace or, if a function of this package is called inside another function, in the latter. Only \code{p<distname>} and \code{q<distname>} are called, and both must have a \code{lower.tail} argument. Distributions without these functions are not supported. The baseline must be continuous, which is not checked.

The following functions only return values associated with the discretized distribution, whose baseline is given by its name:

\code{\link{ddiscretized}}: values of the probability mass function.

\code{\link{pdiscretized}}: values of the cumulative distribution function.

\code{\link{qdiscretized}}: values of the quantile function.

\code{\link{rdiscretized}}: random deviates.

The following function returns the \eqn{d}, \eqn{p}, \eqn{q} and \eqn{r} functions themselves, with the parameters of the baseline distribution as explicit arguments, as required by packages such as \pkg{fitdistrplus}:

\code{\link{discretized}}: generates the four functions of a discretized distribution.

The following function helps to interpret a fitted distribution, whose parameters are those of the continuous baseline:

\code{\link{summary_discretized}}: mean, \eqn{P(Y = 0)} and \eqn{P(Y \geq y)}{P(Y >= y)}, with standard errors and confidence intervals.

The data sets \code{\link{cysts}}, \code{\link{goals}}, \code{\link{strikes}} and \code{\link{cran_names}} are used in the examples of their help pages.

A complete analysis is shown in \code{vignette("discretized-distributions", package = "continuous.to.discrete")}. The changes in each version are listed by \code{news(package = "continuous.to.discrete")}.
}

\section{Properties}{
Let \eqn{F_X}{F}, \eqn{Q_X}{Q} and \eqn{S_X}{S} be the cumulative distribution, quantile and survival functions of \eqn{X}. For any integer \eqn{y} and \eqn{0 < p < 1}, the functions of \eqn{Y} are
\deqn{P(Y \leq y) = F_X(y+1;\boldsymbol{\theta}), \quad Q_Y(p) = \lceil Q_X(p;\boldsymbol{\theta}) \rceil - 1,}{P(Y <= y) = F(y + 1; \theta),  Q_Y(p) = ceiling(Q(p; \theta)) - 1,}
\deqn{E(Y) = \sum_{y=1}^{\infty} S_X(y;\boldsymbol{\theta}) - \sum_{y=-\infty}^{0} F_X(y;\boldsymbol{\theta}).}{E(Y) = sum_{y >= 1} S(y; \theta) - sum_{y <= 0} F(y; \theta).}

The mean is not preserved: \eqn{E(X) - 1 < E(Y) \leq E(X)}{E(X) - 1 < E(Y) <= E(X)} when \eqn{E(X)} is finite. The parameters keep their meaning for \eqn{X}, but not necessarily for \eqn{Y}.
}

\section{Limitations}{
\itemize{
\item Probabilities smaller than the smallest positive number in double precision are returned as zero, and their logarithms as \code{-Inf}; see \code{\link{ddiscretized}}.
\item The confidence intervals of \code{\link{summary_discretized}} are asymptotic and conditional on the fitted distribution. Fits to censored data are not accepted directly.
\item Some options of \pkg{fitdistrplus} require care with discretized distributions; see \code{\link{discretized}}.
}
}

\author{
Josmar Mazucheli \email{jmazucheli@gmail.com}
}

\references{

Aghababaei Jazi, M., Lai, C.-D., Alamatsaz, M. H. (2010). A discrete inverse Weibull distribution and estimation of its parameters. \emph{Statistical Methodology}, \bold{7}(2), 121--132.

Bakouch, H. S., Aghababaei Jazi, M., Nadarajah, S. (2014). A new discrete distribution. \emph{Statistics}, \bold{48}(1), 200--240. \doi{10.1080/02331888.2012.716677}

Bracquemond, C., Gaudoin, O. (2003). A survey on discrete lifetime distributions. \emph{International Journal of Reliability, Quality and Safety Engineering}, \bold{10}, 69--98.

Chakraborty, S. (2015). Generating discrete analogues of continuous probability distributions: a survey of methods and constructions. \emph{Journal of Statistical Distributions and Applications}, \bold{2}, 6. \doi{10.1186/s40488-015-0028-6}

Chakraborty, S., Chakravarty, D. (2012). Discrete gamma distributions: properties and parameter estimations. \emph{Communications in Statistics - Theory and Methods}, \bold{41}(18), 3301--3324.

Gómez-Déniz, E., Calderín-Ojeda, E. (2011). The discrete Lindley distribution: properties and applications. \emph{Journal of Statistical Computation and Simulation}, \bold{81}(11), 1405--1416.

Hussain, T., Ahmad, M. (2014). Discrete inverse Rayleigh distribution. \emph{Pakistan Journal of Statistics}, \bold{30}(2), 203--222.

Kemp, A. W. (2004). Classes of discrete lifetime distributions. \emph{Communications in Statistics - Theory and Methods}, \bold{33}(12), 3069--3093.

Krishna, H., Pundir, P. S. (2009). Discrete Burr and discrete Pareto distributions. \emph{Statistical Methodology}, \bold{6}(2), 177--188.

Nakagawa, T., Osaki, S. (1975). The discrete Weibull distribution. \emph{IEEE Transactions on Reliability}, \bold{24}(5), 300--301. \doi{10.1109/TR.1975.5214915}

Nekoukhou, V., Alamatsaz, M. H., Bidram, H. (2012). A discrete analog of the generalized exponential distribution. \emph{Communications in Statistics - Theory and Methods}, \bold{41}(12), 2000--2013.

Nekoukhou, V., Alamatsaz, M. H., Bidram, H. (2013). Discrete generalized exponential distribution of a second type. \emph{Statistics}, \bold{47}(4), 876--887. \doi{10.1080/02331888.2011.633707}

Roy, D. (2004). Discrete Rayleigh distribution. \emph{IEEE Transactions on Reliability}, \bold{53}(2), 255--260.
}
