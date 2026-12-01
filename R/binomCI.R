binomCI = function(N, R, alpha = 0.05, type = c("arcSin", "normal")) {
  type = match.arg(type)
  z = qnorm(1-alpha/2)
  p = R/N
  if (type == "arcSin") {
    # arcsine (variance-stabilizing) interval
    px = ifelse(R==N, (R-0.5)/N, p)
    a = asin(sqrt(px))
    b = z/(2*sqrt(N))
    # keep the angles in [0, pi/2]; outside it sin()^2 folds back and gives
    # a lower bound above the estimate (e.g. R = 0) or an upper bound below it
    p1 = sin(pmax(a-b, 0))^2
    p2 = sin(pmin(a+b, pi/2))^2
    p2 = ifelse(R==N, 1, p2)
  } else {
    # normal (Wald) interval, truncated to [0, 1]
    px = ifelse(R==N, (R-1)/N, p)
    b = z*sqrt(px*(1-px)/N)
    p1 = pmax(p - b, 0)
    p2 = pmin(p + b, 1)
  }
  return(cbind(p, p1, p2))
}
