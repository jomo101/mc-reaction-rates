## 29Si(p,g)30P thermonuclear reaction rate.
##
## Resonant contribution: Monte Carlo over 31 measured resonances, sampling
## energies as Gaussians and strengths as lognormals (Longland et al. 2010).
## Non-resonant contribution: numerical integration of a constant S-factor
## with a lognormal systematic uncertainty.
##
## Run from the repository root:  Rscript analysis/01_si29_rates.R

for (f in list.files("R", full.names = TRUE)) source(f)

set.seed(20210816)   # the original set no seed; fixed here for reproducibility

## ---------------------------------------------------------------- inputs ---
m_target     <- 28.96882      # 29Si, u
m_projectile <- 1.007276      # p, u
z0 <- 14
z1 <- 1
mu <- reduced_mass(m_target, m_projectile)

n_samples <- 100000
S0        <- 107.2 * 0.001    # MeV b
frac_err  <- 0.40             # 40% systematic on the direct-capture S-factor
cutoff    <- 0.1              # MeV

res <- read.table("data/si29pg_resonances.dat", header = TRUE)
names(res) <- c("Ecm_keV", "dEcm_keV", "wg_eV", "dwg_eV")
E   <- res$Ecm_keV  * 1e-3    # -> MeV
dE  <- res$dEcm_keV * 1e-3
wg  <- res$wg_eV    * 1e-6
dwg <- res$dwg_eV   * 1e-6

T9 <- temperature_grid()
cat(sprintf("29Si(p,g)30P: %d resonances, %d samples, %d temperatures\n",
            nrow(res), n_samples, length(T9)))

## ------------------------------------------------- resonant contribution ---
resonant <- t(vapply(T9, function(t)
  rate_quantiles(rate_narrow_resonance(E, dE, wg, dwg, n_samples, t, mu)),
  numeric(3)))

## --------------------------------------------- non-resonant contribution ---
## A constant S-factor integrated numerically, then scaled by a lognormal
## systematic of factor (1 + frac_err).
dc_central <- vapply(T9, function(t)
  rate_nonresonant_numeric(function(E) rep(S0, length(E)),
                           t, mu, z0, z1, cutoff), numeric(1))
scatter <- rlnorm(n_samples, log(1.0), log(1 + frac_err))
nonresonant <- t(vapply(dc_central, function(r) rate_quantiles(r * scatter),
                        numeric(3)))

## ----------------------------------------------------------------- total ---
out <- data.frame(
  T9          = T9,
  res_low     = resonant[, "low"],
  res_med     = resonant[, "median"],
  res_high    = resonant[, "high"],
  dc_low      = nonresonant[, "low"],
  dc_med      = nonresonant[, "median"],
  dc_high     = nonresonant[, "high"],
  total_med   = resonant[, "median"] + nonresonant[, "median"],
  E0_keV      = gamow_peak(T9, mu, z0, z1)  * 1e3,
  dE0_keV     = gamow_width(T9, mu, z0, z1) * 1e3
)

dir.create("results", showWarnings = FALSE)
write.table(format(out, digits = 6), "results/si29pg_rates.dat",
            row.names = FALSE, quote = FALSE)
cat("wrote results/si29pg_rates.dat\n")
print(utils::head(out[, c("T9", "res_med", "dc_med", "total_med")], 4))
