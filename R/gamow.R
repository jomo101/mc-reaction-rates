## Gamow peak location and width (Iliadis eqs. 3.77, 3.78).

#' Location of the Gamow peak.
#'
#' @param T9     temperature (GK)
#' @param mu     reduced mass (u)
#' @param z0,z1  charges of target and projectile
#' @return       peak energy in MeV
gamow_peak <- function(T9, mu, z0, z1) {
  GAMOW_PEAK_COEF * ((z0^2) * (z1^2) * mu * (T9^2))^(1 / 3)
}

#' 1/e width of the Gamow peak.
#'
#' @param T9     temperature (GK)
#' @param mu     reduced mass (u)
#' @param z0,z1  charges of target and projectile
#' @return       width in MeV
gamow_width <- function(T9, mu, z0, z1) {
  GAMOW_WIDTH_COEF * ((z0^2) * (z1^2) * mu * (T9^5))^(1 / 6)
}

#' Standard temperature grid used throughout this repository (GK).
temperature_grid <- function() {
  c(0.010, 0.011, 0.012, 0.013, 0.014, 0.015, 0.016, 0.018, 0.020, 0.025,
    0.030, 0.040, 0.050, 0.060, 0.070, 0.080, 0.090, 0.100, 0.110, 0.120,
    0.130, 0.140, 0.150, 0.160, 0.180, 0.200, 0.250, 0.300, 0.350, 0.400,
    0.450, 0.500, 0.600, 0.700, 0.800, 0.900, 1.00, 1.25, 1.50, 1.75,
    2.00, 2.50, 3.00, 3.50, 4.00, 5.00, 6.00, 7.00, 8.00, 9.00, 10.00)
}
