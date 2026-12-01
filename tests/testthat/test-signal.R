# The signal test: is d = v1 - v0 distinguishable from zero?
# Mirrors Stata package 4.1.1 (`_med2s_sigse`, med2s.ado) and the design in
# claude/signal_flag_design.md.

sim <- function(seed = 1, n_units = 100, n_clusters = 40, ...) {
  med2s_simdgp(n_units = n_units, n_periods = 14, cohorts = c(7, 10, Inf),
               n_clusters = n_clusters, seed = seed, sd_eps = 0.5, ...)
}
fit <- function(d, ...) {
  med2s(d, yname = "Y", mname = "M", treatment = "treat",
        idname = "unit", tname = "time", cluster_var = "cluster", ...)
}

test_that("the influence SE matches a direct recomputation", {
  # Stata's T1: hand-check d, se and G against an independent loop.
  set.seed(4)
  n <- 240L
  unit <- rep(1:40, each = 6)
  clus <- ((unit - 1L) %/% 4L) + 1L        # 10 clusters of 4 units
  rows1 <- rep(c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE), 40)
  rows0 <- !rows1
  r1 <- ifelse(rows1, rnorm(n), NA_real_)
  r0 <- ifelse(rows0, rnorm(n, sd = 0.7), NA_real_)
  df1 <- sum(rows1) - 40
  df0 <- sum(rows0) - 40

  got <- med2s_sigse(r1, r0, rows1, rows0, df1, df0, clus)

  e1 <- r1[rows1]^2; e0 <- r0[rows0]^2
  m1 <- mean(e1);    m0 <- mean(e0)
  expect_equal(got$d, sum(e1) / df1 - sum(e0) / df0)

  zi <- numeric(n)
  zi[rows1] <- (r1[rows1]^2 - m1) / df1
  zi[rows0] <- -(r0[rows0]^2 - m0) / df0
  zg <- tapply(zi, clus, sum)
  G <- length(zg)
  expect_equal(got$G, G)
  expect_equal(got$se, sqrt(G / (G - 1) * sum(zg^2)))

  # the influences must sum to zero -- this is what centring at the plain
  # mean of r^2 buys, and why v1/v0 would be wrong
  expect_lt(abs(sum(zi)), 1e-12)
})

test_that("centring at v1/v0 instead of the plain mean would be wrong", {
  # Guards the one implementation detail signal_flag_design.md calls out.
  # Within demeaning costs one parameter per unit, so sum(r^2 - v) = -q*v != 0.
  set.seed(11)
  unit <- rep(1:20, each = 5); n <- length(unit)
  r <- rnorm(n)
  q <- 20L; df <- n - q
  v <- sum(r^2) / df           # the df-corrected moment
  m <- mean(r^2)               # the plain mean

  expect_lt(abs(sum((r^2 - m) / df)), 1e-12)          # centred correctly
  expect_gt(abs(sum((r^2 - v) / df)), 0.1)            # centred at v: offset
  expect_equal(sum(r^2 - v), -q * v, tolerance = 1e-8)
})

test_that("sig_d is exactly the moment difference", {
  f <- fit(sim(2))
  expect_equal(f$sig_d, f$mom_v1 - f$mom_v0, tolerance = 1e-10)
  expect_equal(f$sig_F, f$sig_t^2, tolerance = 1e-10)
  expect_equal(f$sig_t, f$sig_d / f$sig_se, tolerance = 1e-10)
})

test_that("t_d is ~N(0,1) under a pure step shift, and the flag fires", {
  # Stata's T2 pass band: |mean| < 0.2, sd in 0.85-1.15, flag rate >= 0.93.
  # sd_shift = 0 makes the shift constant within unit, so within demeaning
  # removes it and the treated moments equal the placebo ones: d = 0.
  z <- vapply(1:200, function(s) {
    f <- fit(sim(s, sd_shift = 0))
    c(t = f$sig_t, flag = as.numeric(f$lowsignal))
  }, numeric(2))

  expect_lt(abs(mean(z["t", ], na.rm = TRUE)), 0.2)
  expect_gt(stats::sd(z["t", ], na.rm = TRUE), 0.85)
  expect_lt(stats::sd(z["t", ], na.rm = TRUE), 1.15)
  expect_gte(mean(z["flag", ]), 0.93)
})

test_that("the flag relaxes as the signal grows", {
  rate <- function(sd_shift, n_units) {
    mean(vapply(1:40, function(s) {
      as.numeric(fit(sim(s, n_units = n_units, sd_shift = sd_shift))$lowsignal)
    }, numeric(1)))
  }
  expect_gt(rate(0, 100), 0.9)          # null: nearly always flagged
  expect_lt(rate(1, 100), 0.1)          # clear signal: rarely
  # and power rises with N at a fixed signal
  expect_lte(rate(0.5, 200), rate(0.5, 100))
})

test_that("sigcrit('off') disables the t-rule, minsignal defaults to off", {
  d <- sim(3, sd_shift = 0)             # a panel the t-rule flags
  on  <- fit(d)
  off <- fit(d, sigcrit = "off")

  expect_true(on$lowsignal)
  expect_false(off$lowsignal)           # nothing left to fire: minsignal is 0
  expect_true(is.na(off$spec$sigcrit))
  expect_equal(on$spec$minsignal, 0)    # the retired rule is off by default

  # sig_* are still reported when the rule is off
  expect_false(is.na(off$sig_t))
  expect_equal(on$sig_t, off$sig_t)
})

test_that("minsignal reproduces the retired rule when asked", {
  d <- sim(5)
  f <- fit(d)
  expect_false(f$lowsignal)             # identified by the t-test

  # the old rule, applied to a share below the old threshold
  strict <- fit(d, sigcrit = "off", minsignal = 0.99)
  expect_true(strict$lowsignal)
  expect_match(strict$lowsignal_why, "signal share below")

  lenient <- fit(d, sigcrit = "off", minsignal = 0.01)
  expect_false(lenient$lowsignal)
})

test_that("the flag labels, it never gates", {
  # The flag must not change the estimate or the sample. Conditioning on it
  # biases what passes (Stata M1: -13% at 200 units), so the reported interval
  # stays unconditional.
  d <- sim(6, sd_shift = 0)
  on  <- fit(d)
  off <- fit(d, sigcrit = "off")

  expect_true(on$lowsignal)
  expect_false(off$lowsignal)
  expect_identical(on$nie, off$nie)         # identical, NA or not
  expect_identical(on$b_dev, off$b_dev)
  expect_identical(on$n, off$n)             # no rows dropped either way
  expect_identical(on$ntreat, off$ntreat)
})

test_that("b_adj is undefined when d <= 0, matching Stata", {
  # Stata computes b_adj only `if (Tv > Pv)`. Below that the denominator is
  # zero or negative and the ratio would flip sign, so it is left missing --
  # NOT clamped, and not a consequence of the flag.
  d <- sim(6, sd_shift = 0)
  f <- fit(d, sigcrit = "off")              # flag off, so this is not gating
  if (f$mom_v1 <= f$mom_v0) {
    expect_true(is.na(f$b_dev))
    expect_true(is.na(f$nie))
  } else {
    expect_false(is.na(f$b_dev))
  }
  # the unadjusted slope is always available
  expect_false(is.na(f$b_dev_unadj))
  expect_false(is.na(f$total))
  expect_false(is.na(f$a))
})

test_that("the bootstrap reports a one-sided bound on d", {
  b <- med2s_ci(sim(8), yname = "Y", mname = "M", treatment = "treat",
                idname = "unit", tname = "time", cluster_var = "cluster",
                n_bootstraps = 40, seed = 3)
  expect_true(is.finite(b$d_lo1s))
  expect_true(is.logical(b$boot_lowsignal))
  expect_true(is.finite(b$se_ratio))
  # a real signal: the lower bound should clear zero
  expect_gt(b$d_lo1s, 0)
  expect_false(b$boot_lowsignal)
})
