## Why resonance strengths are sampled as lognormals, not Gaussians.
##
## For a positive-definite quantity with a sizeable relative uncertainty, a
## Gaussian puts non-negligible probability below zero -- unphysical for a
## resonance strength. The lognormal does not, and is the choice argued for in
## Longland et al. (2010).
##
## Uses base graphics only, so it runs on a stock R install.
##
## Run from the repository root:  Rscript analysis/04_sampling_distributions.R

for (f in list.files("R", full.names = TRUE)) source(f)

set.seed(20210816)
n <- 100000

dir.create("figures", showWarnings = FALSE)
pdf("figures/gaussian_vs_lognormal.pdf", width = 10, height = 5)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))

for (sigma in c(10, 20)) {
  mean_val <- 50
  gaussian  <- rnorm(n, mean_val, sigma)
  logmu     <- log(mean_val) - 0.5 * log(1 + (sigma / mean_val)^2)
  logsig    <- sqrt(log(1 + (sigma / mean_val)^2))
  lognormal <- rlnorm(n, logmu, logsig)

  dg <- density(gaussian)
  dl <- density(lognormal)
  plot(dl, col = "blue", lwd = 2, xlim = c(-20, 100),
       ylim = c(0, max(dg$y, dl$y) * 1.05),
       main = bquote(E[x] == .(mean_val) ~ ", " ~ sqrt(V[x]) == .(sigma)),
       xlab = "x", ylab = "f(x)")
  lines(dg, col = "red", lwd = 2, lty = 2)
  abline(v = 0, col = "grey40", lty = 3)
  legend("topright", c("Log-normal", "Gaussian"), col = c("blue", "red"),
         lwd = 2, lty = c(1, 2), bty = "n")

  frac <- mean(gaussian < 0)
  cat(sprintf("sigma = %2d: Gaussian puts %.2f%% of its mass below zero; ",
              sigma, 100 * frac))
  cat(sprintf("lognormal puts %.2f%%\n", 100 * mean(lognormal < 0)))
}

invisible(dev.off())
cat("wrote figures/gaussian_vs_lognormal.pdf\n")
