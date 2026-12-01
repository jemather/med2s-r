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
  expect_true(all(is.na(b$draws)))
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
  expect_equal(b$summary["nie", "nvalid"], b$nvalid)
})
