# These tests check exact arithmetic and solution invariance, so they name the
# reference engine explicitly rather than inheriting whatever "auto" resolves
# to on the machine running them.
fs_ref <- function(...) med2s_firststage(..., engine = "internal")

make_panel <- function(N = 8, Tn = 8, adopt = NULL, tau = 0, seed = 1) {
  set.seed(seed)
  if (is.null(adopt)) adopt <- c(rep(5, N %/% 3), rep(7, N %/% 3),
                                 rep(Inf, N - 2 * (N %/% 3)))
  d <- expand.grid(unit = seq_len(N), tix = seq_len(Tn))
  d$alpha <- rnorm(N)[d$unit]
  d$gamma <- rnorm(Tn)[d$tix]
  d$treat <- d$tix >= adopt[d$unit]
  d$y <- d$alpha + d$gamma + tau * d$treat
  d
}

test_that("untreated residuals are orthogonal to the absorbed structure", {
  d <- make_panel(tau = 1.5)
  fs <- fs_ref(d$y, d$unit, d$tix, in_fit = !d$treat)
  u <- fs$u
  f <- fs$sample$keep_fit

  # SPEC 3.7 (2): residuals sum to zero within every level of every factor
  expect_lt(abs(mean(u[f])), 1e-10)
  expect_lt(max(abs(tapply(u[f], d$unit[f], sum))), 1e-9)
  expect_lt(max(abs(tapply(u[f], d$tix[f],  sum))), 1e-9)

  # the same quantity, reported by the fit itself as a convergence read-out
  expect_lt(fs$orth, 1e-10)
})

test_that("the convergence read-out is reported and tiny for both engines", {
  d <- make_panel(N = 20, Tn = 12, tau = 1.0, seed = 51)
  set.seed(52); d$y <- d$y + stats::rnorm(nrow(d), sd = 0.7)

  a <- med2s_firststage(d$y, d$unit, d$tix, !d$treat, engine = "internal")
  expect_lt(a$orth, 1e-10)

  skip_if_not_installed("fixest")
  b <- med2s_firststage(d$y, d$unit, d$tix, !d$treat, engine = "fixest")
  # tol defaults to 1e-10, four orders tighter than fixest's own 1e-6
  expect_lt(b$orth, 1e-9)
})

test_that("a noiseless two-way DGP recovers the treatment effect exactly", {
  tau <- 1.5
  d <- make_panel(tau = tau)
  fs <- fs_ref(d$y, d$unit, d$tix, in_fit = !d$treat)

  # with no noise, every untreated residual is 0 and every treated one is tau
  expect_lt(max(abs(fs$u[!d$treat])), 1e-9)
  expect_lt(max(abs(fs$u[d$treat] - tau)), 1e-9)
})

test_that("residuals are invariant to the least-squares solution chosen", {
  # SPEC 3.7 (1). Relabelling the factor levels changes which level
  # model.matrix drops, i.e. the normalisation, but must not move a residual.
  d <- make_panel(tau = 0.8, seed = 4)
  a <- fs_ref(d$y, d$unit, d$tix, in_fit = !d$treat)

  set.seed(99)
  pu <- sample(max(d$unit)); pt <- sample(max(d$tix))
  b <- fs_ref(d$y, pu[d$unit], pt[d$tix], in_fit = !d$treat)

  ok <- !is.na(a$u) & !is.na(b$u)
  expect_true(all(ok))
  expect_lt(max(abs(a$u - b$u)), 1e-9)
})

test_that("scale equivariance holds", {
  # SPEC 3.7 (3)
  d <- make_panel(tau = 1.2, seed = 7)
  a <- fs_ref(d$y, d$unit, d$tix, in_fit = !d$treat)
  b <- fs_ref(3.5 * d$y, d$unit, d$tix, in_fit = !d$treat)
  expect_lt(max(abs(3.5 * a$u - b$u), na.rm = TRUE), 1e-9)
})

test_that("unidentified rows get NA, not a number", {
  # unit 1 is always treated: absent from the fit graph entirely
  d <- make_panel(N = 6, Tn = 6, adopt = c(1, 4, 4, 5, Inf, Inf), tau = 1)
  fs <- fs_ref(d$y, d$unit, d$tix, in_fit = !d$treat, keep_singletons = TRUE)

  expect_true(all(is.na(fs$u[d$unit == 1L])))
  expect_false(any(is.na(fs$u[d$unit != 1L])))
  expect_equal(fs$n_identified, sum(d$unit != 1L))

  # and the rows that survive still recover tau exactly
  keep <- d$unit != 1L & d$treat
  expect_lt(max(abs(fs$u[keep] - 1)), 1e-9)
})

test_that("singleton peeling propagates into the residuals", {
  d <- make_panel(N = 6, Tn = 4, adopt = c(3, 3, 4, 4, Inf, Inf), tau = 1)
  # unit 3 adopts at t=4, so it is untreated at t=1,2,3; drop two of those to
  # leave it with exactly one untreated row. Units 5-6 are never treated, so
  # no period becomes a singleton and the cascade stops after unit 3.
  d <- d[!(d$unit == 3L & d$tix %in% c(2L, 3L)), ]

  drop <- fs_ref(d$y, d$unit, d$tix, !d$treat, keep_singletons = FALSE)
  keep <- fs_ref(d$y, d$unit, d$tix, !d$treat, keep_singletons = TRUE)

  expect_true(all(is.na(drop$u[d$unit == 3L])))
  expect_false(any(is.na(keep$u[d$unit == 3L])))
  expect_lt(drop$n_fit, keep$n_fit)
})

test_that("first-stage covariates are absorbed", {
  d <- make_panel(tau = 1.0, seed = 11)
  set.seed(12)
  d$w <- rnorm(nrow(d))
  d$y <- d$y + 2 * d$w          # known covariate slope

  fs <- fs_ref(d$y, d$unit, d$tix, in_fit = !d$treat, covars = d["w"])
  # covariate is fully absorbed, so treated residuals are still exactly tau
  expect_lt(max(abs(fs$u[d$treat] - 1.0)), 1e-9)
  expect_lt(max(abs(fs$u[!d$treat])), 1e-9)
})

test_that("an unbalanced panel is handled", {
  d <- make_panel(N = 10, Tn = 8, tau = 0.7, seed = 21)
  set.seed(22)
  d <- d[sample(nrow(d), floor(0.85 * nrow(d))), ]   # drop 15% of rows
  fs <- fs_ref(d$y, d$unit, d$tix, in_fit = !d$treat)
  tr <- d$treat & !is.na(fs$u)
  expect_gt(sum(tr), 0)
  expect_lt(max(abs(fs$u[tr] - 0.7)), 1e-9)
})

# Residuals on identified rows are invariant to the least-squares solution
# (SPEC 3.7(1)), so any engine gap is numerical, not structural. The threshold
# therefore belongs to the SOLVERS, not to the estimand.
#
# MEASURED (inst/diagnostics/engine_tolerance.R, 2026-09-23), max|du| by tol:
#
#     tol     12x10      12x10+cov   500x20    500x20+cov
#     1e-6    7.4e-09    4.2e-08     3.1e-08   9.7e-09
#     1e-8    6.8e-12    4.6e-10     2.6e-10   2.1e-11
#     1e-10   6.8e-12    1.8e-11     3.0e-12   1.1e-12   <- the default
#     1e-11   1.8e-13    3.1e-14     1.1e-12   1.1e-12
#
# Worst case at the default is 1.8e-11 on this 12x10 panel, so 1e-9 leaves
# ~50x headroom. Tightening costs nothing measurable (all cells 0.004-0.02s).
#
# The constant is PANEL-SPECIFIC. On the 500x20 cells the gap stops falling at
# ~1.1e-12 because the REFERENCE engine becomes the limiting side: its own
# orthogonality defect grows ~1.6e-15 per design column (N+T), reaching 2e-12
# at 1,200 units, while fixest at a tight tol sits at ~2e-14. Above a few
# hundred units fixest is the more accurate engine, so a bigger test panel
# needs a bigger ENGINE_TOL, not a smaller one.
ENGINE_TOL <- 1e-9

report_gap <- function(a, b) {
  g <- max(abs(a$u - b$u), na.rm = TRUE)
  expect_lt(g, ENGINE_TOL,
            label = sprintf("max|du| = %.3g (orth: internal %.3g, fixest %.3g)",
                            g, a$orth, b$orth))
}

test_that("the fixest engine agrees with the reference engine", {
  skip_if_not_installed("fixest")
  d <- make_panel(N = 12, Tn = 10, tau = 1.3, seed = 31)
  set.seed(32)
  d$y <- d$y + rnorm(nrow(d), sd = 0.5)             # real noise, not a clean DGP

  a <- med2s_firststage(d$y, d$unit, d$tix, !d$treat, engine = "internal")
  b <- med2s_firststage(d$y, d$unit, d$tix, !d$treat, engine = "fixest")

  expect_identical(is.na(a$u), is.na(b$u))
  report_gap(a, b)
})

test_that("the fixest engine agrees with covariates too", {
  skip_if_not_installed("fixest")
  d <- make_panel(N = 12, Tn = 10, tau = 1.3, seed = 41)
  set.seed(42)
  d$w <- rnorm(nrow(d))
  d$y <- d$y + 2 * d$w + rnorm(nrow(d), sd = 0.5)

  a <- med2s_firststage(d$y, d$unit, d$tix, !d$treat, covars = d["w"],
                        engine = "internal")
  b <- med2s_firststage(d$y, d$unit, d$tix, !d$treat, covars = d["w"],
                        engine = "fixest")
  report_gap(a, b)
})

test_that("every tol default comes from one place and clears fixest's floor", {
  # Three signatures once carried the number literally and drifted apart: a
  # partial file update left med2s() asking for 1e-12 while the first stage
  # had moved to 1e-10, so every fit warned. They now all defer to
  # med2s_tol_default(); this fails if anyone writes a literal back in.
  floor_tol <- 1e4 * .Machine$double.eps
  expect_gt(med2s_tol_default(), floor_tol)

  # resolve internals whether the package is loaded or merely sourced
  grab <- function(nm) tryCatch(getFromNamespace(nm, "med2s"),
                                error = function(e) get(nm))
  defaults <- list(
    firststage = formals(med2s_firststage)$tol,
    estimator  = formals(med2s)$tol,
    fixest     = formals(grab("fe_predict_fixest"))$tol,
    placebo    = formals(grab("med2s_placebo"))$tol
  )
  for (nm in names(defaults)) {
    expect_identical(defaults[[nm]], quote(med2s_tol_default()),
                     info = paste(nm, "should defer to med2s_tol_default()"))
  }
})

test_that("a tolerance below fixest's floor is clamped, not passed through", {
  skip_if_not_installed("fixest")
  d <- make_panel(N = 12, Tn = 10, tau = 1.0, seed = 71)
  set.seed(72); d$y <- d$y + stats::rnorm(nrow(d), sd = 0.5)

  # fixest refuses fixef.tol <= 1e4 * .Machine$double.eps (~2.22e-12) with an
  # error from inside dreamerr. Ask for something tighter and we should get a
  # warning and a usable fit, not that error.
  expect_warning(fs <- med2s_firststage(d$y, d$unit, d$tix, !d$treat,
                                        engine = "fixest", tol = 1e-15),
                 "precision floor")
  expect_gt(sum(is.finite(fs$u)), 0)
  expect_lt(fs$orth, 1e-9)

  # and the default must sit above the floor, so it never trips this
  expect_no_warning(med2s_firststage(d$y, d$unit, d$tix, !d$treat,
                                     engine = "fixest"))
})

test_that("a loose tolerance is caught by the orthogonality check", {
  skip_if_not_installed("fixest")
  d <- make_panel(N = 30, Tn = 15, tau = 1.0, seed = 61)
  set.seed(62); d$y <- d$y + stats::rnorm(nrow(d), sd = 1)

  # a deliberately terrible tolerance must trip the warning rather than
  # return a quietly wrong residual
  expect_warning(
    med2s_firststage(d$y, d$unit, d$tix, !d$treat, engine = "fixest",
                     tol = 1e-2),
    "not orthogonal")
})
