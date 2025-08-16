KS.mean.twosides <- function(N) {
  # KS mean as a function of set size N
  S <- 0
  for (k in 0:100) {
    if (k == 0)
      next
    S <- S + 4 * (-1)^(k) * (0.25 * exp(-2 * k * k * N) - sqrt(2 * pi) *
                               pracma:::erf(sqrt(2 * N) * k)/(16 * k * sqrt(N)))
  }
  return(2*S)
}
KS.mean.oneside <- function(N) {
  S <- sqrt(pi/2) * pracma:::erf(sqrt(2 * N))/(2 * sqrt(N))-exp(-2 * N)
  return(S)
}
