fit_default <- function(d, ...) {
  med2s(d, yname = "Y", mname = "M", treatment = "treat",
        idname = "unit", tname = "time", ...)
}

# A panel with enough pre-periods that the placebo window does not strip a
# cohort down to a singleton. See test-placebo-composition below for what
# happens when it does.
sim_wide <- function(seed = 1, ...) {
  med2s_simdgp(n_units = 150, n_periods = 16, cohorts = c(8, 11, Inf),
               seed = seed, ...)
}

test_that("the decomposition identities hold exactly", {
  d <- sim_wide(2)
  f <- fit_default(d)
  expect_equal(f$nie, f$a * f$b_dev)
  expect_equal(f$nde, f$total - f$nie)
  expect_equal(f$total, f$nie + f$nde)
})

test_that("the a-path's untreated term is zero, as the FE algebra requires", {
  # SPEC 3.7 (2): mean(u | fit sample) == 0, so a == mean(uM | treated).
  # Computing a as the difference (as Stata does) makes this a live check on
  # first-stage convergence rather than an assumption.
  d <- sim_wide(3)
  f <- fit_default(d, engine = "internal")
  smp <- f$sample
  unit <- as.integer(factor(d$unit)); time <- as.integer(factor(d$time))
  uM <- med2s_firststage(d$M, unit, time, !d$treat, sample = smp,
                         engine = "internal")$u
  expect_lt(abs(mean(uM[f$est & !d$treat])), 1e-10)
  expect_equal(f$a, mean(uM[f$est & d$treat]), tolerance = 1e-8)
})

# Recovery is a statement about the estimator's centre, not about one draw.
# Across panels the Monte Carlo SD of the NIE here is ~0.10, so a single seed
# lands 0.1 off routinely. These tests average over panels and set tolerances
# at roughly 3 SE of the mean.
recover <- function(seeds, ...) {
  r <- vapply(seeds, function(s) {
    f <- fit_default(sim_wide(s, ...))
    c(a = f$a, b_unadj = f$b_dev_unadj, b_adj = f$b_dev,
      nie = f$nie, nde = f$nde, total = f$total, sshare = f$sshare)
  }, numeric(7))
  rowMeans(r)
}

test_that("a known mechanism is recovered", {
  # truth: a = 0.5, b_S = 0.8, delta = 1 => NIE 0.40, NDE 1.00, Total 1.40
  m <- recover(1:12, a = 0.5, b = 0.8, delta = 1.0, b_noise = 0,
               sd_shift = 1, sd_eta = 1, sd_eps = 0.5)
  expect_equal(unname(m["a"]),     0.5, tolerance = 0.08)
  expect_equal(unname(m["b_adj"]), 0.8, tolerance = 0.15)
  expect_equal(unname(m["nie"]),   0.4, tolerance = 0.10)
  expect_equal(unname(m["nde"]),   1.0, tolerance = 0.10)
  expect_equal(unname(m["total"]), 1.4, tolerance = 0.06)
})

test_that("the unadjusted b-path is attenuated by exactly the variance mix", {
  # b_raw -> (b_S varS + b_N var_eta) / (varS + var_eta).
  # With b_N = 0, varS = var_eta = 1: b_raw -> b_S/2, and the adjustment
  # should undo it. This is the whole reason adjust("placebo") exists.
  m <- recover(1:12, b = 0.8, b_noise = 0, sd_shift = 1, sd_eta = 1,
               sd_eps = 0.5)
  expect_equal(unname(m["b_unadj"]), 0.4, tolerance = 0.05)   # attenuated
  expect_equal(unname(m["b_adj"]),   0.8, tolerance = 0.15)   # corrected
  expect_gt(unname(m["b_adj"]), unname(m["b_unadj"]))
  expect_equal(unname(m["sshare"]),  0.5, tolerance = 0.08)
})

test_that("when the two slopes agree the adjustment leaves the b-path alone", {
  # b_N == b_S: the placebo moments carry the same slope, so
  # (cov1 - cov0)/(v1 - v0) should land on the same value as the raw slope.
  m <- recover(1:10, b = 0.8, b_noise = 0.8, sd_shift = 1, sd_eta = 1,
               sd_eps = 0.5)
  expect_equal(unname(m["b_adj"]), unname(m["b_unadj"]), tolerance = 0.10)
  expect_equal(unname(m["b_adj"]), 0.8, tolerance = 0.12)
})

test_that("adjust = 'none' reports the raw slope as the headline", {
  d <- sim_wide(14)
  f <- fit_default(d, adjust = "none")
  expect_equal(f$b_dev, f$b_dev_unadj)
  expect_true(is.na(f$sshare))
  expect_equal(f$nie, f$a * f$b_dev_unadj)
})

test_that("scaling the outcome scales the effects and leaves the a-path alone", {
  d <- sim_wide(15)
  f0 <- fit_default(d)
  d2 <- d; d2$Y <- 3.5 * d2$Y
  f1 <- fit_default(d2)

  expect_equal(f1$a, f0$a, tolerance = 1e-8)
  for (s in c("total", "b_dev", "b_dev_unadj", "nie", "nde")) {
    expect_equal(f1[[s]], 3.5 * f0[[s]], tolerance = 1e-6,
                 info = paste("scaling", s))
  }
  expect_equal(f1$sshare, f0$sshare, tolerance = 1e-8)
})

test_that("scaling the mediator leaves the NIE unchanged", {
  d <- sim_wide(16)
  f0 <- fit_default(d)
  d2 <- d; d2$M <- 2.5 * d2$M
  f1 <- fit_default(d2)

  expect_equal(f1$a,     2.5 * f0$a,     tolerance = 1e-6)
  expect_equal(f1$b_dev, f0$b_dev / 2.5, tolerance = 1e-6)
  expect_equal(f1$nie,   f0$nie,         tolerance = 1e-6)
  expect_equal(f1$nde,   f0$nde,         tolerance = 1e-6)
})

test_that("the placebo pass can strip a whole cohort, and it shows", {
  # adjgap 1 + adjk 3 reaches back 4 periods. A cohort adopting at t = 5 has
  # only 4 pre-periods, so holding out the window leaves each of its units a
  # single untreated row -- a singleton, peeled, taking the unit's pseudo rows
  # with it (SPEC 3.5). The placebo moments then rest on the late cohort only.
  d <- med2s_simdgp(n_units = 120, n_periods = 12, cohorts = c(5, 7, Inf),
                    seed = 3)
  unit <- as.integer(factor(d$unit)); time <- as.integer(factor(d$time))
  dp <- pseudo_treat(d$treat, unit, time, rep(TRUE, nrow(d)), gap = 1, k = 3)
  flagged <- sum(dp & !d$treat)

  f <- fit_default(d)
  expect_equal(flagged, 240)      # the window flags both cohorts
  expect_equal(f$pl_n,   120)     # but only the late cohort survives

  # widening the pre-period window keeps both cohorts
  d2 <- med2s_simdgp(n_units = 120, n_periods = 16, cohorts = c(8, 11, Inf),
                     seed = 3)
  expect_equal(fit_default(d2)$pl_n, 240)
})

test_that("a low signal share is flagged", {
  # b_noise == b_S and a tiny shift: the placebo moments account for almost
  # all the treated-row variance, so the adjustment is not identified.
  d <- sim_wide(17, b = 0.8, b_noise = 0.8, sd_shift = 0.05, sd_eta = 1.5)
  f <- fit_default(d)
  expect_lt(f$sshare, 0.3)
  expect_true(f$lowsignal)
})

test_that("incomplete rows are dropped jointly, before the fit sample", {
  d <- sim_wide(18)
  d$M[c(5, 77, 250)] <- NA
  d$Y[c(900)] <- NA
  f <- fit_default(d)
  expect_equal(f$n_dropped_incomplete, 4L)
  expect_equal(f$n, nrow(d) - 4L)
})

test_that("bad input is refused rather than guessed at", {
  d <- sim_wide(19)
  expect_error(fit_default(d[!d$treat, ]), "no treated rows")
  expect_error(fit_default(d[d$treat, ]),  "no untreated rows")
  expect_error(med2s(d, yname = "nope", mname = "M", treatment = "treat",
                     idname = "unit", tname = "time"), "not found")

  # non-absorbing treatment: an untreated row after the unit's first treated one
  d2 <- d
  i <- which(d2$unit == 1 & d2$treat)[2]
  d2$treat[i] <- FALSE
  expect_error(fit_default(d2), "absorbing")
})

test_that("first-stage covariates pass through the pipeline", {
  d <- sim_wide(20)
  set.seed(5); d$w <- stats::rnorm(nrow(d))
  d$Y <- d$Y + 1.5 * d$w
  f <- fit_default(d, covars = "w")
  expect_false(is.na(f$nie))
  expect_equal(f$nde, f$total - f$nie)
})

test_that("the two engines agree end to end", {
  skip_if_not_installed("fixest")
  d <- sim_wide(21)
  a <- fit_default(d, engine = "internal")
  b <- fit_default(d, engine = "fixest")
  for (s in c("total", "a", "b_dev", "b_dev_unadj", "nie", "nde", "sshare")) {
    expect_equal(a[[s]], b[[s]], tolerance = 1e-7, info = s)
  }
  expect_equal(a$pl_n, b$pl_n)
})

test_that("anticipation(p) removes the right rows, from everything", {
  d <- sim_wide(30)
  f0 <- fit_default(d, anticipation = 0)
  f2 <- fit_default(d, anticipation = 2)

  # cohorts adopt at 8 and 11; p = 2 removes t in {6,7} and {9,10}
  tr_units <- unique(d$unit[is.finite(d$adopt)])
  expect_equal(f2$antic_n, sum(!d$treat & is.finite(d$adopt) &
                               d$adopt - d$time >= 1 & d$adopt - d$time <= 2))
  expect_equal(f2$n, f0$n - f2$antic_n)      # gone from the sample entirely
  expect_lt(f2$n_fit, f0$n_fit)              # and from the first-stage fit
  expect_equal(f0$antic_n, 0L)
})

test_that("anticipation shifts the placebo window instead of overlapping it", {
  # Stata counts the placebo gap from the END of the anticipation window
  # (gap + p), so pseudo-treated rows never sit on rows anticipation removed.
  d <- med2s_simdgp(n_units = 120, n_periods = 20, cohorts = c(12, 15, Inf),
                    seed = 31)
  f0 <- fit_default(d, anticipation = 0)
  f2 <- fit_default(d, anticipation = 2)

  # same window width, so the same number of placebo rows, just further back
  expect_equal(f2$pl_n, f0$pl_n)
  expect_false(is.na(f2$nie))
})

test_that("anticipation refuses non-absorbing treatment", {
  d <- sim_wide(32)
  i <- which(d$unit == 1 & d$treat)[2]
  d$treat[i] <- FALSE
  expect_error(fit_default(d, anticipation = 2), "absorbing")
})

test_that("version() controls the levels comparison", {
  d <- sim_wide(33)
  dev  <- fit_default(d)                      # default
  both <- fit_default(d, version = "both")

  expect_equal(dev$spec$version, "dev")
  expect_true(is.na(dev$b_lev))               # not computed
  expect_true(is.na(dev$lev_nie))
  expect_false(is.na(both$b_lev))
  expect_equal(both$lev_nie, both$a * both$b_lev)

  # the headline is untouched either way
  expect_equal(dev$nie, both$nie)
  expect_equal(dev$b_dev, both$b_dev)
})
