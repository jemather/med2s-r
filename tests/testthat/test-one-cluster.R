# One treated cluster (1.1.0, 2026-12-27): every quantity against Stata
# med2s 1.1.0. A bootstrap draw that picks a single treated cluster is med2s
# on a panel with one treated cluster: here the example panel cut to state 1
# (treated) and the never-treated states 31-40. With G = 1 the clustered SE
# of the placebo slope is 0, as in Stata and Python (R gave NA before 2026-12-27); sig_se
# is missing and the estimate is flagged. Reference values:
# fixtures/stata_g1.csv (python/tests/stata/stata_g1_reference.do in med2s-py).

test_that("one treated cluster matches Stata 1.1.0", {
  d <- utils::read.csv(system.file("extdata", "med2s_example.csv", package = "med2s"))
  d <- d[d$state == 1 | d$state >= 31, ]
  expect_equal(nrow(d), 660L)
  st <- utils::read.csv(test_path("fixtures", "stata_g1.csv"), na.strings = ".",
                        strip.white = TRUE)
  rname <- c(dev_nie = "nie", dev_nde = "nde", dev_nie_unadj = "nie_unadj")
  specs <- list(`1` = list(), `2` = list(adjust = "none", version = "both"))
  for (s in names(specs)) {
    r <- do.call(med2s, c(list(data = d, yname = "y", mname = "m", treatment = "d",
                               idname = "unit", tname = "year", cluster_var = "state",
                               warn_grid = FALSE), specs[[s]]))
    ref <- st[st$spec == as.integer(s), ]
    expect_gt(nrow(ref), 40L)
    ncmp <- 0L
    for (i in seq_len(nrow(ref))) {
      k <- ref$name[i]
      v <- r[[if (k %in% names(rname)) rname[[k]] else k]]
      if (is.logical(v) && length(v) == 1L) v <- as.numeric(v)
      if (!is.numeric(v) || length(v) != 1L) next
      sv <- ref$value[i]
      if (is.na(sv)) {
        expect_true(is.na(v), info = paste(s, k))
      } else {
        expect_lt(abs(v - sv) / max(1, abs(sv)), 1e-8, label = paste(s, k))
      }
      ncmp <- ncmp + 1L
    }
    expect_gt(ncmp, 30L)
    if (s == "1") {
      expect_identical(r$b_pl_se, 0)
      expect_true(is.na(r$sig_se))
      expect_true(isTRUE(as.logical(r$lowsignal)))
    }
  }
})
