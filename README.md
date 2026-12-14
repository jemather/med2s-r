# <img src="https://raw.githubusercontent.com/jemather/med2s/main/docs/med2s.svg" alt="" width="36" height="36"> med2s for R

[![R-CMD-check](https://github.com/jemather/med2s-r/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/jemather/med2s-r/actions/workflows/R-CMD-check.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![Docs](https://img.shields.io/badge/docs-jemather.github.io%2Fmed2s-1b4332.svg)](https://jemather.github.io/med2s/r/)

**Mediation (natural direct and indirect effects) in staggered-adoption
difference-in-differences.** The R counterpart of the Stata package
[med2s](https://github.com/jemather/med2s), built on the two-stage DiD first
stage of Gardner (2021).

## Install

```r
remotes::install_github("jemather/med2s-r")
```

R 4.1 or later. With fixest installed (suggested), first stages use fixest;
otherwise an exact dense reference engine for small panels.

## Use

```r
library(med2s)
d <- read.csv(system.file("extdata", "med2s_example.csv", package = "med2s"))

med2s_diag(d, "y", "m", "d", "unit", "year", cluster_var = "state")
fit <- med2s(d, yname = "y", mname = "m", treatment = "d",
             idname = "unit", tname = "year", cluster_var = "state")
ci <- med2s_ci(d, yname = "y", mname = "m", treatment = "d", idname = "unit",
               tname = "year", cluster_var = "state", n_bootstraps = 1000,
               seed = 20261130)
med2s_sens(ci)
med2s_report(list(ci), labels = "m")
```

Cluster at the level where treatment is assigned. The example is simulated
with known effects (a = 1, b = 0.8, NIE = 0.8, NDE = 0.5, Total = 1.3); the
same file ships with the Stata and Python packages.

Weights (1.1.0): `weights = "pop"` names a column of nonnegative weights,
constant within each unit (Stata's `[pweight]`/`[aweight]`). Total, a, NIE and
NDE are then weighted averages over treated rows; `med2s_ci` passes the weights
to every replicate. `med2s_diag` takes the same argument.

## Agreement with Stata

`tests/testthat` compares every value `med2s`, `med2s_diag`, `med2s_sens` and
`med2s_report` return with Stata med2s 1.0.0 on five reference panels and on
Stata's own bootstrap draws (relative tolerance 1e-8, 1e-10 for the
sensitivity grids). On the bundled example R matches Stata to 2e-11. With
weights, against Stata 1.1.0 on the same panels and on a replay of Stata's
weighted bootstrap resamples, the largest difference is 4e-11.

## Documentation and citation

Method, workflow, diagnostics and reporting guidance:
[jemather.github.io/med2s](https://jemather.github.io/med2s/). Please cite as
described in [CITATION.cff](CITATION.cff). MIT License.
