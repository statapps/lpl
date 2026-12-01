\name{binomCI}
\alias{binomCI}

\title{
Confidence intervals for a binomial proportion
}
\description{
Confidence intervals for a proportion R/N, using the arcsine (variance-stabilizing) transformation or the normal (Wald) approximation.
}
\usage{
binomCI(N, R, alpha = 0.05, type = c("arcSin", "normal"))
}
\arguments{
  \item{N}{Number of subjects (may be a vector)}
  \item{R}{Number of responses (events), 0 <= R <= N (may be a vector)}
  \item{alpha}{Two-sided significance level; the confidence level is 1 - alpha. Default is 0.05}
  \item{type}{Type of interval: "arcSin" (default) for the arcsine interval, or "normal" for the normal (Wald) interval}
}
\details{
\code{type = "arcSin"} computes \eqn{\sin^2(a \pm z_{1-\alpha/2}/(2\sqrt{N}))} with \eqn{a = \arcsin(\sqrt{p})}, keeping the angles within \eqn{[0, \pi/2]}. When R = N, \eqn{a} is computed from (R - 0.5)/N and the upper limit is 1.

\code{type = "normal"} computes \eqn{p \pm z_{1-\alpha/2}\sqrt{p(1-p)/N}}, truncated to [0, 1]. When R = N, the variance is computed from (R - 1)/N.
}
\value{
A matrix with one row per (N, R) pair and columns
  \item{p}{Estimated proportion R/N}
  \item{p1}{Lower confidence limit}
  \item{p2}{Upper confidence limit}
}
\author{
Bingshu E. Chen (bingshu.chen@queensu.ca)
}
\examples{
binomCI(N = c(20, 20, 20), R = c(0, 5, 20))
binomCI(N = c(20, 20, 20), R = c(0, 5, 20), type = "normal")
}
\keyword{Confidence interval}
