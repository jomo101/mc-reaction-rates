# mc-reaction-rates

Monte Carlo uncertainty propagation for thermonuclear reaction rates in R,
following the method of Longland et al. (2010).

Reaction rates are computed by sampling the experimental inputs rather than
propagating errors in quadrature: resonance energies are drawn from Gaussians,
resonance strengths from lognormals — the latter because a strength is
positive-definite, and a Gaussian with a realistic uncertainty places
non-negligible probability below zero. Rate uncertainties are then read off as
percentiles of the resulting rate distribution.

## Reactions

| Reaction | Role | Script |
|---|---|---|
| ²⁹Si(p,γ)³⁰P | Full calculation — 31 measured resonances plus direct capture | `analysis/01_si29_rates.R` |
| ²⁹Si(p,γ)³⁰P | Numerical vs. analytic (Gamow) cross-check | `analysis/02_analytic_check.R` |
| ³⁸Ar(p,γ)³⁹K | Method validation on a synthetic case | `analysis/03_ar38_toy.R` |
| — | Why lognormal and not Gaussian | `analysis/04_sampling_distributions.R` |

## Layout

```
R/          reusable functions — constants, sampling, rate estimators
analysis/   numbered scripts that produce results; run from the repo root
data/       inputs, read-only (data/reference/ holds published comparisons)
results/    generated tables
figures/    generated plots
tests/      regression test against archived output
```

## Running

Requires only a base R install — no external packages.

```bash
Rscript analysis/01_si29_rates.R
```

To check the library still reproduces the archived results:

```bash
Rscript tests/test_reproduces_archive.R
```

## Estimators

`R/rates.R` provides three, all returning N_A⟨σv⟩ in cm³ mol⁻¹ s⁻¹:

- **`rate_narrow_resonance()`** — Monte Carlo sum over narrow resonances
  (Iliadis eq. 3.114). Returns the full sample, not a summary, so any
  percentile can be taken.
- **`rate_nonresonant_numeric()`** — direct numerical integration of S(E)
  over the Gamow window (eq. 3.117).
- **`rate_nonresonant_analytic()`** — saddle-point approximation with the
  Fowler (1975) cutoff (eq. 3.90).

The analytic form agrees with numerical integration to ~1.4% below T9 = 0.1,
degrading to 27% at T9 = 1 where the saddle-point expansion breaks down.

## Validation

`analysis/03_ar38_toy.R` runs four resonances with negligible uncertainties, so
the Monte Carlo must collapse onto the deterministic sum. It agrees to
1×10⁻¹⁵. `analysis/02_analytic_check.R` reproduces Iliadis's published
²⁹Si(p,γ)³⁰P non-resonant rates to better than 5×10⁻⁴.

## Reproducibility

Two changes were made when this code was assembled from the original 2021
scripts. Both are deliberate, and `tests/` demonstrates that neither altered
the algorithm.

**Seeding.** The original scripts called `set.seed()` nowhere, so no Monte
Carlo result could be reproduced run-to-run. Every stochastic script here sets
a seed.

**Constants.** The originals were internally inconsistent, hard-coding the
rounded `11.605` and `0.989510` inline in some places while using the precise
`0.086173324` in others. Since 1/0.086173324 = 11.604519, that rounding shifts
non-resonant rates by up to 0.34% at the lowest temperatures. The precise
values are used throughout; `K_BOLTZ_LEGACY` and `SOMMERFELD_LEGACY` are
retained so the test can reproduce the archived output bit-for-bit and isolate
the constant change from any code change.

`results/archive/` preserves the original scripts' own output, including three
figures this repository does not regenerate. `results/` and `figures/` hold
output produced by the scripts here.

The original 2021 scripts themselves are not included — the code in `R/` and
`analysis/` supersedes them, and `tests/` demonstrates the equivalence. Also
omitted: a standalone error-propagation demo unrelated to reaction rates, and
the Longland et al. PDF, which is not redistributable.

## Notes on the original code

Recorded here because they affected results, not as a style critique:

- `mu` (reduced mass) was a global read implicitly by the rate functions. In
  one script a later `mu = 10`, intended for an unrelated demonstration,
  silently overwrote it before the rate functions were called. `mu`, `z0` and
  `z1` are explicit arguments here, which makes that class of error impossible.
- `thermo()` was defined twice in two different scripts; the first definition
  used the temperature *vector* where a scalar was intended, and was silently
  shadowed by a corrected second definition later in the same file.
- The analytic prefactor was written `4.399e8/z0*z1`, which R evaluates as
  `(4.399e8/z0)*z1` rather than `4.399e8/(z0*z1)`. The two agree whenever
  z1 = 1, which covers every case here, so no archived result is affected.

## Reference

Longland, R., Iliadis, C., Champagne, A. E., Newton, J. R., Ugalde, C.,
Coc, A., & Fitzgerald, R. (2010). *Charged-particle thermonuclear reaction
rates: I. Monte Carlo method and statistical distributions.*
Nuclear Physics A, 841(1–4), 1–30.

Rate formulae follow Iliadis, C., *Nuclear Physics of Stars* (2nd ed., Wiley).
