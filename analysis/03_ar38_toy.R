## 38Ar(p,g)39K -- method validation on a synthetic case.
##
## Four artificial resonances with negligible uncertainties, so the Monte Carlo
## result must collapse onto the deterministic sum. This is the test that
## established the machinery was correct before it was applied to 29Si.
##
## Run from the repository root:  Rscript analysis/03_ar38_toy.R

for (f in list.files("R", full.names = TRUE)) source(f)

set.seed(20210816)

m_target     <- 38
m_projectile <- 1
z0 <- 18
z1 <- 1
mu <- reduced_mass(m_target, m_projectile)

n_samples <- 100000
E   <- c(0.1,   0.2,   0.3,   0.4)      # MeV
wg  <- c(1e-12, 1e-9,  1e-7,  1e-6)     # MeV
dE  <- rep(1e-20, 4)                    # effectively zero
dwg <- rep(1e-20, 4)

T9 <- temperature_grid()

## Monte Carlo
mc <- t(vapply(T9, function(t)
  rate_quantiles(rate_narrow_resonance(E, dE, wg, dwg, n_samples, t, mu)),
  numeric(3)))

## Deterministic sum over the same resonances
exact <- vapply(T9, function(t)
  (PRE_RESONANT / ((mu * t)^(3 / 2))) * sum(wg * exp(-E / (K_BOLTZ * t))),
  numeric(1))

rel <- abs(mc[, "median"] - exact) / exact
cat("38Ar(p,g)39K toy case: Monte Carlo vs deterministic sum\n")
cat(sprintf("  max relative deviation over %d temperatures: %.2e\n",
            length(T9), max(rel)))
cat(sprintf("  -> %s\n", if (max(rel) < 1e-6) "PASS" else "FAIL"))

out <- data.frame(T9 = T9, mc_median = mc[, "median"], exact = exact,
                  rel_diff = rel)
dir.create("results", showWarnings = FALSE)
write.table(format(out, digits = 6), "results/ar38pg_toy_validation.dat",
            row.names = FALSE, quote = FALSE)
cat("wrote results/ar38pg_toy_validation.dat\n")
