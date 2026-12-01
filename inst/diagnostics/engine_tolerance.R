# Measure how closely the fixest engine can be made to agree with the
# reference engine, and what it costs.
#
#   Rscript inst/diagnostics/engine_tolerance.R
#   # or, from the package root:  source("inst/diagnostics/engine_tolerance.R")
#
# Why this exists. Residuals on identified rows are invariant to the choice of
# least-squares solution (SPEC 3.7(1)), so any gap between the two engines is
# numerical, not structural. The usable threshold is therefore a property of
# the solvers, not of the estimator, and it should be measured rather than
# assumed -- the project norm that behaviour claims need measurement, not
# arithmetic extrapolation.
#
# Set ENGINE_TOL in tests/testthat/test-firststage.R from the `max_du` column:
# roughly one order of magnitude above the value at the chosen tol, so the
# test has headroom without going blind to a real regression.

if (!requireNamespace("fixest", quietly = TRUE)) {
  stop("fixest is required for this diagnostic")
}
if (requireNamespace("devtools", quietly = TRUE) && file.exists("DESCRIPTION")) {
  devtools::load_all(quiet = TRUE)
} else {
  for (f in list.files("R", full.names = TRUE)) source(f)
}

panel <- function(N, Tn, seed = 1, covars = FALSE) {
  set.seed(seed)
  adopt <- rep_len(c(round(Tn / 2), round(3 * Tn / 4), Inf), N)
  d <- expand.grid(unit = seq_len(N), tix = seq_len(Tn))
  d$treat <- d$tix >= adopt[d$unit]
  d$y <- stats::rnorm(N)[d$unit] + stats::rnorm(Tn)[d$tix] +
    1.3 * d$treat + stats::rnorm(nrow(d), sd = 0.5)
  if (covars) {
    d$w <- stats::rnorm(nrow(d))
    d$y <- d$y + 2 * d$w
  }
  d
}

sweep_one <- function(d, tols, covars = FALSE) {
  cv <- if (covars) d["w"] else NULL
  ref <- med2s_firststage(d$y, d$unit, d$tix, !d$treat, covars = cv,
                          engine = "internal")
  do.call(rbind, lapply(tols, function(tl) {
    t0 <- Sys.time()
    b <- med2s_firststage(d$y, d$unit, d$tix, !d$treat, covars = cv,
                          engine = "fixest", tol = tl, warn_orth = FALSE)
    el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    data.frame(tol = tl,
               max_du = max(abs(ref$u - b$u), na.rm = TRUE),
               orth_fixest = b$orth,
               orth_internal = ref$orth,
               secs = round(el, 3))
  }))
}

# fixest refuses fixef.tol <= 1e4 * .Machine$double.eps (~2.22e-12), so the
# grid stops just above that floor. Anything lower is clamped, not honoured.
tols <- c(1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 3e-12)

cat("\n== no covariates, 12 x 10 (the test panel) ==\n")
print(sweep_one(panel(12, 10, seed = 31), tols), row.names = FALSE)

cat("\n== with a covariate, 12 x 10 ==\n")
print(sweep_one(panel(12, 10, seed = 41, covars = TRUE), tols, covars = TRUE),
      row.names = FALSE)

cat("\n== larger: 500 x 20 ==\n")
print(sweep_one(panel(500, 20, seed = 7), tols), row.names = FALSE)

cat("\n== larger, with a covariate: 500 x 20 ==\n")
print(sweep_one(panel(500, 20, seed = 8, covars = TRUE), tols, covars = TRUE),
      row.names = FALSE)

cat("\nmax_du is the largest per-row residual difference between engines.\n",
    "orth_* is SPEC 3.7(2): the largest within-level residual mean on the\n",
    "fit sample, zero in exact arithmetic. If orth_fixest stops falling as\n",
    "tol tightens, the solver has hit its floor and no tighter tol will help.\n",
    sep = "")
