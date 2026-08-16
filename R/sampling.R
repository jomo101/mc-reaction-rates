## Monte Carlo sampling of experimental inputs, following
## Longland et al. (2010), Nucl. Phys. A 841, 1.
##
## Resonance energies are sampled as Gaussians (they are additive quantities
## with symmetric errors); resonance strengths are sampled as lognormals
## (they are positive-definite and multiplicative).

#' Sample resonance energies from Gaussian distributions.
#'
#' @param n   number of Monte Carlo samples
#' @param E   vector of resonance energies (MeV)
#' @param dE  vector of 1-sigma uncertainties (MeV)
#' @return    n x length(E) matrix, one column per resonance
sample_energies <- function(n, E, dE) {
  stopifnot(length(E) == length(dE))
  vapply(seq_along(E), function(i) rnorm(n, mean = E[i], sd = dE[i]),
         numeric(n))
}

#' Sample resonance strengths from lognormal distributions.
#'
#' The lognormal parameters are matched to the quoted mean and variance:
#'   mu    = log(wg) - 0.5*log(1 + (dwg/wg)^2)
#'   sigma = sqrt(log(1 + (dwg/wg)^2))
#'
#' The original scripts contained two algebraically identical forms of `mu`
#' (`log(wg^2/sqrt(dwg^2+wg^2))` in MCRates.R, the form above in Siprates.R).
#' They agree exactly; only one is kept here.
#'
#' @param n    number of Monte Carlo samples
#' @param wg   vector of resonance strengths (MeV)
#' @param dwg  vector of 1-sigma uncertainties (MeV)
#' @return     n x length(wg) matrix, one column per resonance
sample_strengths <- function(n, wg, dwg) {
  stopifnot(length(wg) == length(dwg))
  logmu  <- log(wg) - 0.5 * log(1 + (dwg^2 / wg^2))
  logsig <- sqrt(log(1 + (dwg^2 / wg^2)))
  vapply(seq_along(wg), function(i) rlnorm(n, logmu[i], logsig[i]),
         numeric(n))
}

#' Summarise a Monte Carlo rate sample as median and 16th/84th percentiles.
#'
#' @param samples  numeric vector of rate realisations
#' @return         named vector: low, median, high
rate_quantiles <- function(samples) {
  q <- quantile(samples, probs = c(0.16, 0.50, 0.84), names = FALSE)
  c(low = q[1], median = q[2], high = q[3])
}
