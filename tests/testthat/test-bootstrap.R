# Small panels here: the bootstrap re-runs the whole pipeline per replication,
# so these tests trade precision for speed. Coverage is checked separately and
# loosely -- a real coverage study belongs in a simulation, not a test suite.
sim_cl <- function(seed = 1, n_units = 60, n_clusters = 20, ...) {
  med2s_simdgp(n_units = n_units, n_periods = 14, cohorts = c(7, 10, Inf),
               n_clusters = n_clusters, seed = seed, ...)
}

boot <- function(d, B = 40, seed = 7, ...) {
  med2s_ci(d, yname = "Y", mname = "M", treatment = "treat",
           idname = "unit", tname = "time", cluster_var = "cluster",
           n_bootstraps = B, seed = seed, ...)
}

test_that("the bootstrap runs and returns usable intervals", {
  d <- sim_cl(1)
  b <- boot(d)

  expect_s3_class(b, "med2s_ci")
  expect_gt(b$nvalid, 30)
  s <- b$summary
  expect_true(all(is.finite(s[c("total", "a", "nie", "nde"), "se"])))
  expect_true(all(s[c("total", "a", "nie", "nde"), "lo"] <
                  s[c("total", "a", "nie", "nde"), "hi"]))
})

test_that("percentiles follow Stata's _pctile when B * 2.5% is a whole number", {
  # B = 40: the 2.5th percentile is the mean of the 1st and 2nd sorted draws
  # (_pctile's rule at an integer position). Before 2026-12-16, (1 - level)/2 =
  # 0.025000000000000022 put B*alpha just above 1 and took the 2nd draw alone.
  b <- boot(sim_cl(1), B = 40)
  for (s in c("total", "a", "nie")) {
    v <- sort(b$draws[, s]); v <- v[is.finite(v)]
    if (length(v) == 40L) {
      expect_equal(b$summary[s, "lo"], (v[1] + v[2]) / 2, tolerance = 1e-14)
      expect_equal(b$summary[s, "hi"], (v[39] + v[40]) / 2, tolerance = 1e-14)
    }
  }
})

test_that("the point estimate in the CI object is the unbootstrapped fit", {
  d <- sim_cl(2)
  b <- boot(d)
  f <- med2s(d, yname = "Y", mname = "M", treatment = "treat",
             idname = "unit", tname = "time", cluster_var = "cluster")
  expect_equal(b$summary["nie", "est"], f$nie)
  expect_equal(b$summary["total", "est"], f$total)
  expect_equal(b$point$nie, f$nie)
})

test_that("a seed makes the bootstrap reproducible, and a different one moves it", {
  d <- sim_cl(3)
  a1 <- boot(d, seed = 11)
  a2 <- boot(d, seed = 11)
  a3 <- boot(d, seed = 12)
  expect_equal(a1$summary$se, a2$summary$se)
  expect_false(isTRUE(all.equal(a1$summary["nie", "se"],
                                a3$summary["nie", "se"])))
})

test_that("shared resample indices reproduce an SE exactly", {
  # SPEC 3.8: with a shared index matrix the two implementations' bootstrap
  # SEs are directly comparable, which tests the resampling logic rather than
  # only the shape of its output distribution.
  d <- sim_cl(4)
  idx <- med2s_boot_indices(n_clusters = 20, B = 30, seed = 99)

  a <- med2s_ci(d, yname = "Y", mname = "M", treatment = "treat",
                idname = "unit", tname = "time", cluster_var = "cluster",
                indices = idx)
  b <- med2s_ci(d, yname = "Y", mname = "M", treatment = "treat",
                idname = "unit", tname = "time", cluster_var = "cluster",
                indices = idx, seed = 12345)   # seed must be ignored

  expect_equal(a$summary$se, b$summary$se)
  expect_equal(a$draws, b$draws)
  expect_equal(a$B, 30L)
})

test_that("index files round-trip", {
  f <- tempfile(fileext = ".csv")
  idx <- med2s_boot_indices(n_clusters = 12, B = 15, seed = 3, file = f)
  back <- as.matrix(utils::read.csv(f, header = FALSE))
  expect_equal(dim(back), c(15L, 12L))
  expect_equal(unname(back[1, ]), idx[[1]])
  expect_true(all(back >= 1 & back <= 12))
  unlink(f)
})

test_that("duplicating a panel under distinct unit ids leaves estimates alone", {
  # This is the semantics the bootstrap relabel relies on: a cluster drawn
  # twice contributes two independent sets of unit fixed effects. Duplicating
  # the whole panel that way must double the row count and move no estimate.
  d <- sim_cl(5)
  a <- med2s(d, yname = "Y", mname = "M", treatment = "treat",
             idname = "unit", tname = "time", cluster_var = "cluster")

  d1 <- d; d1$unit <- paste0("1.", d1$unit); d1$cluster <- paste0("1.", d1$cluster)
  d2 <- d; d2$unit <- paste0("2.", d2$unit); d2$cluster <- paste0("2.", d2$cluster)
  dd <- rbind(d1, d2)
  b <- med2s(dd, yname = "Y", mname = "M", treatment = "treat",
             idname = "unit", tname = "time", cluster_var = "cluster")

  expect_equal(b$n, 2L * a$n)
  expect_equal(b$ntreat, 2L * a$ntreat)
  for (s in c("total", "a", "b_dev", "b_dev_unadj", "nie", "nde")) {
    expect_equal(b[[s]], a[[s]], tolerance = 1e-8, info = s)
  }
})

test_that("a degenerate resample fails rather than returning a number", {
  # Every cluster here holds a single adoption cohort, so drawing one cluster
  # repeatedly leaves no never-treated units: the late periods are fully
  # treated and no treated row is identified. That must be recorded as an
  # invalid replication, not quietly estimated.
  d <- sim_cl(5, n_units = 40, n_clusters = 10)
  b <- med2s_ci(d, yname = "Y", mname = "M", treatment = "treat",
                idname = "unit", tname = "time", cluster_var = "cluster",
                indices = list(rep(1L, 10)))
  expect_equal(b$nvalid, 0L)
  expect_true(all(is.na(b$draws[, colnames(b$draws) != "rc"])))
  expect_equal(unname(b$draws[, "rc"]), 1)
  expect_equal(b$nfail, 1L)
})

test_that("percentile intervals bracket the truth at a plausible rate", {
  # 12 panels, small B. This is a smoke test on the interval's location, not a
  # coverage study: with B = 40 and 20 clusters the interval is noisy.
  truth <- 0.4
  hits <- vapply(1:12, function(s) {
    b <- boot(sim_cl(s, a = 0.5, b = 0.8, delta = 1.0, sd_shift = 1,
                     sd_eta = 1, sd_eps = 0.5), B = 40, seed = 100 + s)
    lo <- b$summary["nie", "lo"]; hi <- b$summary["nie", "hi"]
    isTRUE(lo <= truth && truth <= hi)
  }, logical(1))
  expect_gte(sum(hits), 8L)
})

test_that("replications that fail are counted, not silently dropped", {
  d <- sim_cl(6)
  b <- boot(d, B = 20)
  expect_lte(b$nvalid, b$B)
  expect_equal(b$summary["total", "nvalid"], b$nvalid)
  expect_equal(b$nvalid, b$B - b$nfail)
})

test_that("per-rep status: rc, nundef and nfail on the example", {
  d <- utils::read.csv(system.file("extdata", "med2s_example.csv", package = "med2s"))
  ci <- med2s_ci(d, yname = "y", mname = "m", treatment = "d", idname = "unit",
                 tname = "year", cluster_var = "state", n_bootstraps = 30, seed = 5)
  rc <- ci$draws[, "rc"]
  expect_equal(ci$nfail, 0L)
  expect_true(all(rc == 0))
  expect_equal(ci$nundef, sum(rc == 0 & is.na(ci$draws[, "b_dev"])))
  expect_equal(ci$nvalid, 30L)
  f <- tempfile(fileext = ".csv")
  med2s_save_draws(ci, f)
  back <- utils::read.csv(f)
  expect_true(all(c("lowsignal", "rc") %in% names(back)))
  expect_identical(match(c("mom_v0", "lowsignal", "rc", "rep"), names(back)),
                   match("mom_v0", names(back)) + 0:3)
  unlink(f)
})

test_that("replications where med2s fails are recorded as failures", {
  # 40 clusters of 5 units x 12 years, only 2 clusters treated: a resample
  # that draws neither has no treated rows, so med2s fails in it.
  set.seed(77)
  adopt <- c(7, 8, rep(NA, 38))
  d <- expand.grid(year = 1:12, k = 1:5, st = 1:40)
  d$unit <- d$st * 10 + d$k
  d$d <- as.integer(!is.na(adopt[d$st]) & d$year >= adopt[d$st])
  d$m <- d$d * (1 + stats::rnorm(nrow(d))) + stats::rnorm(nrow(d))
  d$y <- 0.8 * d$m + 0.5 * d$d + stats::rnorm(nrow(d))
  ci <- med2s_ci(d, yname = "y", mname = "m", treatment = "d", idname = "unit",
                 tname = "year", cluster_var = "st", n_bootstraps = 60, seed = 4242)
  dr <- ci$draws
  failed <- dr[, "rc"] != 0
  expect_gt(ci$nfail, 0L)
  expect_equal(ci$nfail, sum(failed))
  expect_true(all(is.na(dr[failed, colnames(dr) != "rc"])))
  expect_equal(ci$nvalid, ci$B - ci$nfail)
  expect_equal(sum(ci$fail_messages), ci$nfail)
  expect_equal(ci$nundef, sum(!failed & is.na(dr[, "b_dev"])))
  out <- capture.output(print(ci))
  expect_true(any(grepl("rep\\(s\\) failed and were dropped", out)))
  expect_true(all(nchar(out) <= 78L))
})
