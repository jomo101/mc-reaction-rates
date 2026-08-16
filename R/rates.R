## Thermonuclear reaction rates.
##
## Three estimators, all returning N_A<sigma v> in cm^3 mol^-1 s^-1:
##   rate_narrow_resonance()    Monte Carlo sum over narrow resonances
##   rate_nonresonant_numeric() direct numerical integration of S(E)
##   rate_nonresonant_analytic() saddle-point (Gamow) approximation
##
## In the original scripts `mu`, `z0` and `z1` were global variables read
## implicitly from the calling environment. They are explicit arguments here.
## That is not cosmetic: in `nin.R`, a later assignment `mu = 10` (intended for
## an unrelated Gaussian demo) silently overwrote the reduced mass before
## `nonres()` was called, corrupting its result. Explicit arguments make that
## class of error impossible.

#' Narrow-resonance reaction rate by Monte Carlo (Iliadis eq. 3.114).
#'
#' @param E,dE    resonance energies and uncertainties (MeV)
#' @param wg,dwg  resonance strengths and uncertainties (MeV)
#' @param n       number of Monte Carlo samples
#' @param T9      temperature (GK), scalar
#' @param mu      reduced mass (u)
#' @return        vector of n rate realisations
rate_narrow_resonance <- function(E, dE, wg, dwg, n, T9, mu) {
  stopifnot(length(T9) == 1L)
  energies  <- sample_energies(n, E, dE)
  strengths <- sample_strengths(n, wg, dwg)
  pre <- PRE_RESONANT / ((mu * T9)^(3 / 2))
  pre * rowSums(strengths * exp(-energies / (K_BOLTZ * T9)))
}

#' Non-resonant rate by direct numerical integration (Iliadis eq. 3.117).
#'
#' @param sfactor  function of E (MeV) returning S(E) in MeV b
#' @param T9       temperature (GK), scalar
#' @param mu       reduced mass (u)
#' @param z0,z1    charges of target and projectile
#' @param cutoff   upper integration limit (MeV)
#' @param k_boltz,sommerfeld  physical constants; override with the *_LEGACY
#'   values to reproduce pre-refactor results bit-for-bit (see constants.R)
#' @return         scalar rate
rate_nonresonant_numeric <- function(sfactor, T9, mu, z0, z1, cutoff = 1,
                                     k_boltz    = K_BOLTZ,
                                     sommerfeld = SOMMERFELD) {
  stopifnot(length(T9) == 1L)
  integrand <- function(E) {
    (PRE_NONRESONANT / T9^(3 / 2)) * sqrt(1 / mu) * sfactor(E) *
      exp(-sommerfeld * z0 * z1 * sqrt(mu / E)) *
      exp(-E / (k_boltz * T9))
  }
  integrate(integrand, lower = 0, upper = cutoff, abs.tol = 0L)$value
}

#' Non-resonant rate in the saddle-point (Gamow) approximation.
#'
#' Uses the first-order effective S-factor, S_eff = S(0)*(1 + 5/(12*tau)),
#' with the Fowler (1975) high-temperature cutoff.
#'
#' @param s0     S-factor at zero energy (MeV b)
#' @param T9     temperature (GK), may be a vector
#' @param mu     reduced mass (u)
#' @param z0,z1  charges of target and projectile
#' @return       rate, same length as T9
rate_nonresonant_analytic <- function(s0, T9, mu, z0, z1) {
  tau <- TAU_COEF * (((z0^2) * (z1^2) * mu * (1 / T9))^(1 / 3))
  seff <- s0 * (1 + (5 / (12 * tau)))

  ## Fowler (1975) cutoff
  T9C0    <- CUTOFF_COEF * (((z0^2) * (z1^2) * mu)^(-0.5))
  fcutoff <- exp(-(T9 / T9C0)^2)

  ## NOTE: the original wrote this prefactor as `(4.399E08)/z0*z1`, which R
  ## evaluates as (4.399e8/z0)*z1 rather than 4.399e8/(z0*z1). The two agree
  ## whenever z1 == 1, which covers every case in this repository, so archived
  ## results are unaffected. The correct grouping is used here.
  (PRE_ANALYTIC / (z0 * z1)) * (1 / mu) * exp(-tau) * tau^2 * seff * fcutoff
}

#' Cubic S-factor polynomial.
#'
#' @param E      energy (MeV)
#' @param coefs  vector of polynomial coefficients, lowest order first
#' @return       S(E) in the same units as `coefs`
sfactor_poly <- function(E, coefs) {
  vapply(E, function(e) sum(coefs * e^(seq_along(coefs) - 1)), numeric(1))
}
