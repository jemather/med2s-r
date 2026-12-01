# med2s_diag against Stata med2s 1.0.0: every returned scalar and the placebo
# grid, on 5 panels x 7 option sets (fixtures/stata_diag*.csv).

dspecs <- list(
  list(cluster_var = "state"), list(cluster_var = "unit"),
  list(cluster_var = "state", anticipation = 1L),
  list(cluster_var = "state", covars = "xc"),
  list(cluster_var = "state", x = "xc"),
  list(cluster_var = "state", keep_singletons = TRUE),
  list(cluster_var = "cl_str", antk = 3L, gap = c(0, 2), k = c(2, 3))
)

test_that("med2s_diag matches Stata 1.0.0", {
  st <- utils::read.csv(test_path("fixtures", "stata_diag.csv"), na.strings = ".", strip.white = TRUE)
  pl <- utils::read.csv(test_path("fixtures", "stata_diag_placebo.csv"), na.strings = ".", strip.white = TRUE)
  close <- function(v, sv) if (is.na(sv)) is.na(v) else isTRUE(abs(v - sv) <= 1e-8 * max(1, abs(sv)))
  n <- 0L
  for (p in 1:5) {
    df <- utils::read.csv(test_path("fixtures", sprintf("p%d.csv", p)))
    for (s in seq_along(dspecs)) {
      r <- do.call(med2s_diag, c(list(data = df, yname = "Y", mname = "M", treatment = "D",
                                      idname = "unit", tname = "time"), dspecs[[s]]))
      ref <- st[st$panel == p & st$spec == s, ]
      for (i in seq_len(nrow(ref))) {
        k <- ref$name[i]
        v <- r[[k]]
        expect_true(!is.null(v), info = paste(p, s, k))
        expect_true(close(as.numeric(v), ref$value[i]), info = sprintf("p%d s%d %s: Stata %.12g R %.12g", p, s, k, ref$value[i], as.numeric(v)))
        n <- n + 1L
      }
      refp <- pl[pl$panel == p & pl$spec == s, ]
      P <- as.matrix(r$placebo)
      for (i in seq_len(nrow(refp))) {
        expect_true(close(P[refp$row[i], refp$col[i]], refp$value[i]),
                    info = sprintf("p%d s%d placebo[%d,%d]", p, s, refp$row[i], refp$col[i]))
        n <- n + 1L
      }
    }
  }
  expect_gt(n, 1500L)
})
