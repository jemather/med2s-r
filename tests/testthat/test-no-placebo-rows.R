# 1.1.0 (2026-12-27): every treated unit has 4 pre-periods, so under the default window
# (gap 1, k 3) the placebo refit keeps no rows (pl_n 0). As Stata med2s 1.1.0:
# no warning, missing placebo readouts, and a note that names the case.
test_that("no placebo rows left: silent, NA readouts, clear note", {
  set.seed(1)
  N <- 60; T <- 9
  d <- data.frame(unit = rep(seq_len(N), each = T), time = rep(seq_len(T), N))
  d$D <- as.integer(d$unit <= 30 & d$time >= 5)
  d$M <- rnorm(N)[d$unit] + .1 * d$time + d$D + rnorm(N * T)
  d$Y <- .2 * d$time + .5 * d$M + d$D + rnorm(N * T)
  r <- expect_silent(med2s(d, "Y", "M", "D", "unit", "time"))
  expect_equal(r$pl_n, 0)
  expect_true(is.na(r$pl_total) && is.na(r$b_dev) && is.na(r$sig_t))
  out <- paste(capture.output(print(r)), collapse = "\n")
  expect_match(out, "no placebo rows left", fixed = TRUE)
  expect_false(grepl("<= 0", out, fixed = TRUE))
})
