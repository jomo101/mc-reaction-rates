## Physical constants and unit conversions.
##
## The numeric prefactors below are the standard forms from Iliadis,
## "Nuclear Physics of Stars" (2nd ed.). They are reproduced here exactly as
## used in the original scripts so that archived results remain reproducible.

## k_B expressed so that E[MeV] / (K_BOLTZ * T9) is dimensionless.
## Equivalently 1 / 0.086173324 = 11.605, the form used inline in the
## original scripts.
K_BOLTZ <- 0.086173324           # MeV per GK

## Narrow-resonance rate prefactor, Iliadis eq. 3.114:
##   N_A<sigma v> = PRE_RESONANT / (mu*T9)^(3/2) * sum_i wg_i exp(-E_i/kT)
PRE_RESONANT <- 1.5399e11        # cm^3 mol^-1 s^-1

## Non-resonant (numerical integration) prefactor, Iliadis eq. 3.117.
PRE_NONRESONANT <- 3.7318e10

## Non-resonant analytic (saddle-point / Gamow) prefactor, Iliadis eq. 3.90.
PRE_ANALYTIC <- 4.399e8

## Sommerfeld parameter coefficient: 2*pi*eta = SOMMERFELD * Z0*Z1*sqrt(mu/E)
SOMMERFELD <- 0.98951013

## Legacy constants.
##
## The original scripts were internally inconsistent: LongLandReport.R,
## Siprates.R and nin.R hard-coded the rounded values `11.605` and `0.989510`
## inline, while DPG_numRates_poly.R used the precise 0.086173324. Since
## 1/0.086173324 = 11.604519, the rounding shifts non-resonant rates by up to
## 0.34% at the lowest temperatures.
##
## The precise values above are the defaults. These legacy values are retained
## so that tests/ can demonstrate that the refactored code is algorithmically
## identical to the original, isolating the constant change from any code change.
K_BOLTZ_LEGACY  <- 1 / 11.605
SOMMERFELD_LEGACY <- 0.989510

## Gamow peak / width coefficients (Iliadis eqs. 3.77, 3.78), MeV.
GAMOW_PEAK_COEF  <- 0.1220
GAMOW_WIDTH_COEF <- 0.2368

## tau coefficient for the analytic rate (Iliadis eq. 3.88).
TAU_COEF <- 4.2487

## Fowler (1975) upper-temperature cutoff coefficient.
CUTOFF_COEF <- 19.92

## Reduced mass in atomic mass units.
reduced_mass <- function(m_target, m_projectile) {
  (m_target * m_projectile) / (m_target + m_projectile)
}
