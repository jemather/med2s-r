test_that("the export harness writes a usable comparison set", {
  d <- med2s_simdgp(n_units = 60, n_periods = 14, cohorts = c(7, 10, Inf),
                    n_clusters = 20, seed = 1)
  dir <- tempfile("cmp")
  r <- med2s_export(d, yname = "Y", mname = "M", treatment = "treat",
                    idname = "unit", tname = "time", cluster_var = "cluster",
                    dir = dir, B = 10)

  panel <- utils::read.csv(r$files$panel)
  rows  <- utils::read.csv(r$files$rows)
  scal  <- utils::read.csv(r$files$scalars)

  # the exported panel IS the estimation sample, row for row
  expect_equal(nrow(panel), r$fit$n)
  expect_equal(nrow(rows), r$fit$n)
  expect_equal(sum(rows$keep_fit), r$fit$n_fit)
  expect_equal(sum(rows$in_est & rows$treat), r$fit$ntreat)

  # scalars round-trip
  get <- function(nm) scal$value[scal$name == nm]
  expect_equal(get("nie"), r$fit$nie)
  expect_equal(get("sig_t"), r$fit$sig_t)
  expect_equal(get("nde"), get("total") - get("nie"))

  # the exclusion breakdown is there, which is what the row-set diff needs
  for (nm in c("dropped_singleton", "dropped_unit_absent",
               "dropped_time_absent", "dropped_disconnected")) {
    expect_length(get(nm), 1L)
  }

  idx <- as.matrix(utils::read.csv(r$files$boot, header = FALSE))
  expect_equal(dim(idx), c(10L, 20L))
  unlink(dir, recursive = TRUE)
})

test_that("export reflects anticipation's row removal", {
  d <- med2s_simdgp(n_units = 60, n_periods = 16, cohorts = c(9, 12, Inf),
                    n_clusters = 20, seed = 2)
  dir <- tempfile("cmp")
  r <- med2s_export(d, yname = "Y", mname = "M", treatment = "treat",
                    idname = "unit", tname = "time", cluster_var = "cluster",
                    anticipation = 2, dir = dir)
  panel <- utils::read.csv(r$files$panel)
  expect_gt(r$fit$antic_n, 0)
  expect_equal(nrow(panel), nrow(d) - r$fit$antic_n)
  unlink(dir, recursive = TRUE)
})

test_that("the exported panel is Stata-readable: no logical columns", {
  # write.csv turns a logical into TRUE/FALSE, which Stata imports as a
  # string and med2s then refuses ("treatment must be coded 0/1"). The
  # treatment column is logical in med2s_simdgp output, so this is the
  # default path, not an edge case.
  d <- med2s_simdgp(n_units = 40, n_periods = 12, cohorts = c(6, 9, Inf),
                    n_clusters = 12, seed = 1)
  expect_true(is.logical(d$treat))          # the input really is logical

  dir <- tempfile("cmp")
  r <- med2s_export(d, yname = "Y", mname = "M", treatment = "treat",
                    idname = "unit", tname = "time", cluster_var = "cluster",
                    dir = dir)

  txt <- readLines(r$files$panel)
  expect_false(any(grepl("TRUE|FALSE", txt)))

  back <- utils::read.csv(r$files$panel)
  expect_false(any(vapply(back, is.logical, logical(1))))
  expect_false(any(vapply(back, is.character, logical(1))))
  expect_setequal(unique(back$treat), c(0L, 1L))
  unlink(dir, recursive = TRUE)
})
