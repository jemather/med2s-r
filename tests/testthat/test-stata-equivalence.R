# Every quantity R returns, against Stata med2s 1.0.0 on 5 panels x 11 option
# sets. Reference values: fixtures/stata_r.csv, written by the Stata package
# (python/tests/stata/stata_reference.do in med2s-py regenerates them).
# Panel 5 is disconnected; every panel has singletons in the placebo refit.

specs <- list(
  `1`  = list(cluster_var = "unit"),
  `2`  = list(cluster_var = "state"),
  `3`  = list(adjust = "none", version = "both", cluster_var = "state"),
  `4`  = list(anticipation = 1L, adjk = 2L, cluster_var = "state"),
  `5`  = list(x = "xc", cluster_var = "state"),
  `6`  = list(covars = "xc", cluster_var = "state"),
  `7`  = list(),
  `8`  = list(sigcrit = "off", minsignal = 0.3, cluster_var = "state"),
  `10` = list(cluster_var = "cl_str"),
  `11` = list(x = "xc", adjust = "none", version = "both", cluster_var = "state"),
  `12` = list(x = "xc")
)
# R names that differ from Stata's r() names
rname <- c(dev_nie = "nie", dev_nde = "nde", dev_nie_unadj = "nie_unadj")
# Stata without cluster() gives the OLS SE of the placebo slope; R always
# clusters (by unit unless cluster_var is given)
skip_bplse <- c("7", "12")

fx <- function(f) test_path("fixtures", f)

test_that("every returned quantity matches Stata 1.0.0", {
  st <- utils::read.csv(fx("stata_r.csv"), na.strings = ".", strip.white = TRUE)
  ncmp <- 0L
  for (p in 1:5) {
    df <- utils::read.csv(fx(sprintf("p%d.csv", p)))
    for (s in names(specs)) {
      args <- c(list(data = df, yname = "Y", mname = "M", treatment = "D",
                     idname = "unit", tname = "time", warn_grid = FALSE),
                specs[[s]])
      r <- do.call(med2s, args)
      ref <- st[st$panel == p & st$spec == as.integer(s), ]
      for (i in seq_len(nrow(ref))) {
        k <- ref$name[i]
        if (k == "b_pl_se" && s %in% skip_bplse) next
        v <- r[[if (k %in% names(rname)) rname[[k]] else k]]
        if (is.logical(v) && length(v) == 1L) v <- as.numeric(v)
        if (!is.numeric(v) || length(v) != 1L) next
        sv <- ref$value[i]
        if (is.na(sv)) {
          expect_true(is.na(v), info = paste(p, s, k))
        } else {
          expect_lt(abs(v - sv) / max(1, abs(sv)), 1e-8)
        }
        ncmp <- ncmp + 1L
      }
    }
  }
  expect_gt(ncmp, 1500L)
})

test_that("the shared example gives Stata's numbers", {
  d <- utils::read.csv(system.file("extdata", "med2s_example.csv", package = "med2s"))
  r <- med2s(d, "y", "m", "d", "unit", "year", cluster_var = "state")
  # Stata 1.0.0: med2s, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state)
  expect_equal(r$total, 1.40067711191771, tolerance = 1e-9)
  expect_equal(r$b_dev, 0.760322237183739, tolerance = 1e-9)
  expect_equal(r$nie,   0.827942226304314, tolerance = 1e-9)
  expect_equal(r$pl_n, 360)
  expect_equal(r$pl_sing_n, 30)
  expect_equal(r$pl_sing_lost, 90)
  k <- med2s(d, "y", "m", "d", "unit", "year", cluster_var = "state",
             keep_singletons = TRUE)
  expect_equal(k$b_dev, 0.712070293333927, tolerance = 1e-9)
  expect_equal(k$pl_n, 450)
})
