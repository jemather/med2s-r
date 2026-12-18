# The printed output (1.1.1 compact display): each print method runs, shows
# its key labels and fits 78 columns. Values are tested elsewhere.
ex <- function() utils::read.csv(system.file("extdata", "med2s_example.csv", package = "med2s"))
eargs <- list(yname = "y", mname = "m", treatment = "d", idname = "unit",
              tname = "year", cluster_var = "state")
fits78 <- function(out) expect_true(all(nchar(out) <= 78L), info = paste(out, collapse = "\n"))

test_that("med2s, med2s_ci, med2s_sens and med2s_report print compact tables", {
  d <- ex()
  out <- capture.output(print(do.call(med2s, c(list(d), eargs))))
  for (lab in c("Number of obs", "Treated rows", "Clusters", "Total", "NIE", "NDE",
                "a-path", "b-path", "Placebo-adjusted b (gap 1, k 3)")) {
    expect_true(any(grepl(lab, out, fixed = TRUE)), info = lab)
  }
  fits78(out)

  out <- capture.output(print(do.call(med2s, c(list(d), eargs, list(adjust = "none", version = "both")))))
  expect_true(any(grepl("Unadjusted b", out)))
  expect_true(any(grepl("NIE levels", out)))
  fits78(out)

  ci <- do.call(med2s_ci, c(list(d), eargs, list(n_bootstraps = 20, seed = 3)))
  out <- capture.output(print(ci))
  for (lab in c("Mediation, cluster bootstrap", "Replications", "Valid reps", "Boot SE",
                "[95% percentile CI]", "signal d", "Total", "bootstrap bound for d")) {
    expect_true(any(grepl(lab, out, fixed = TRUE)), info = lab)
  }
  expect_false(any(grepl("undefined|failed", out)))
  fits78(out)

  out <- capture.output(print(med2s_sens(ci)))
  for (lab in c("Sensitivity to treatment-induced confounding", "b_S", "Breakdown share")) {
    expect_true(any(grepl(lab, out, fixed = TRUE)), info = lab)
  }
  fits78(out)

  out <- capture.output(print(med2s_report(list(ci), labels = "m")))
  for (lab in c("Mediation results", "Mediator", "Total", "Breakdown")) {
    expect_true(any(grepl(lab, out, fixed = TRUE)), info = lab)
  }
  fits78(out)

  # progress: one mark per 10 reps
  out <- capture.output(do.call(med2s_ci, c(list(d), eargs, list(n_bootstraps = 20, seed = 3,
                                                                  progress = TRUE))))
  expect_true(any(out == ".."))
})

test_that("a weak-signal panel prints the undefined-reps note", {
  set.seed(123)
  adopt <- c(14 + floor(stats::runif(12) * 12), rep(NA, 39))
  d <- expand.grid(qtr = 201:228, loc_id = 1:51)
  d$D <- as.integer(!is.na(adopt[d$loc_id]) & (d$qtr - 200) >= adopt[d$loc_id])
  d$m <- 0.3 * d$D * stats::rnorm(nrow(d), 1, 1) + stats::rnorm(nrow(d)) + 0.1 * d$loc_id / 51
  d$y <- -0.5 * d$m + 0.2 * d$D + stats::rnorm(nrow(d))
  ci <- med2s_ci(d, yname = "y", mname = "m", treatment = "D", idname = "loc_id",
                 tname = "qtr", cluster_var = "loc_id", anticipation = 1,
                 n_bootstraps = 60, seed = 20261214)
  expect_gt(ci$nundef, 0L)
  expect_equal(ci$nfail, 0L)
  out <- capture.output(print(ci))
  expect_true(any(grepl(sprintf("undefined (d <= 0) in %d of 60 reps; CIs use the other %d.",
                                ci$nundef, 60L - ci$nundef), out, fixed = TRUE)))
  expect_true(any(grepl("not identified at the point estimate", out, fixed = TRUE)))
  expect_equal(ci$summary["nie", "nvalid"], 60 - ci$nundef)
  fits78(out)
  out <- capture.output(print(med2s_report(list(ci))))
  expect_true(any(grepl("not ident.", out, fixed = TRUE)))
  fits78(out)
})

test_that("med2s_diag prints one table per test", {
  r <- do.call(med2s_diag, c(list(ex()), eargs))
  out <- capture.output(print(r))
  for (lab in c("med2s diagnostics", "Units", "Anticipation:", "Placebo grid", "treated",
                "Unit trends", "Joint growth", "Clusters:")) {
    expect_true(any(grepl(lab, out, fixed = TRUE)), info = lab)
  }
  expect_equal(sum(grepl("*", out, fixed = TRUE)), 2L)
  fits78(out)
})
