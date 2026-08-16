## Regression test: the refactored functions in R/ must reproduce the archived
## result in results/archive/si29pg_analytic_vs_numeric.out, which was produced by the
## original LongLandReport.R.
##
## Only the deterministic estimators are testable this way. The Monte Carlo
## estimators are stochastic and the original scripts set no seed, so their
## archived output cannot be reproduced exactly (see README, "Reproducibility").
##
## Run:  Rscript tests/test_reproduces_archive.R

for (f in list.files("R", full.names = TRUE)) source(f)

## --- 29Si(p,g)30P, exactly as configured in the original LongLandReport.R ---
m_target     <- 28.968815
m_projectile <- 1.007276
z0 <- 14
z1 <- 1
mu <- reduced_mass(m_target, m_projectile)
S0 <- 107.2 * 0.001          # MeV b
T9 <- c(0.001, 0.010, 0.100, 1.000)

## The original integrated a constant S-factor (its `S` vector had length 1).
sfac_const <- function(E) rep(S0, length(E))

## With the legacy constants the refactored code must match the archive
## exactly; this isolates "did the refactor change the algorithm?" from
## "did we update a physical constant?".
got_num_legacy <- vapply(T9, function(t)
  rate_nonresonant_numeric(sfac_const, t, mu, z0, z1, cutoff = 1,
                           k_boltz = K_BOLTZ_LEGACY,
                           sommerfeld = SOMMERFELD_LEGACY), numeric(1))

## With the precise constants the rates shift slightly; that shift is expected
## and is a correction, not a regression.
got_num <- vapply(T9, function(t)
  rate_nonresonant_numeric(sfac_const, t, mu, z0, z1, cutoff = 1), numeric(1))

got_ana <- rate_nonresonant_analytic(S0, T9, mu, z0, z1)

## --- archived values, parsed from the .out file ---
lines <- readLines("results/archive/si29pg_analytic_vs_numeric.out")
start <- grep("^\\s+T9\\s+NON_NUM\\s+NON_ANA", lines)[1]
arch  <- read.table(text = paste(lines[(start + 1):(start + 4)], collapse = "\n"))
exp_num <- arch[[3]]
exp_ana <- arch[[4]]

report <- function(label, got, expected, tol) {
  rel  <- abs(got - expected) / expected
  pass <- all(rel < tol)
  cat(sprintf("\n%s  (tolerance %.0e)\n", label, tol))
  cat(sprintf("  %8s %14s %14s %10s\n", "T9", "archived", "computed", "rel.diff"))
  for (i in seq_along(got))
    cat(sprintf("  %8g %14.6e %14.6e %10.2e\n",
                T9[i], expected[i], got[i], rel[i]))
  cat(sprintf("  -> %s\n", if (pass) "PASS" else "FAIL"))
  pass
}

ok1 <- report("Non-resonant, numerical [legacy constants]",
              got_num_legacy, exp_num, 1e-6)
ok2 <- report("Non-resonant, analytic (Gamow)", got_ana, exp_ana, 1e-6)

## The precise-constant result must differ from the archive by no more than the
## known constant rounding (1/0.086173324 vs 11.605 => <= 0.34%), and must not
## be identical to it either -- if it were, the constant is not being applied.
shift <- max(abs(got_num - exp_num) / exp_num)
ok3 <- shift > 1e-5 && shift < 5e-3
cat(sprintf("\nConstant update: precise vs legacy shifts rates by %.2f%% (max)\n",
            100 * shift))
cat(sprintf("  -> %s (expected 0.001%%-0.5%%, from 11.605 vs 11.604519)\n",
            if (ok3) "PASS" else "FAIL"))

cat("\n")
if (ok1 && ok2 && ok3) {
  cat("Refactor is algorithmically identical to the original.\n")
  cat("Remaining difference is the documented constant correction.\n")
} else {
  cat("REGRESSION: refactored code does not match the archive.\n")
  quit(status = 1)
}
