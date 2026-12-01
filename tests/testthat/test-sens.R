# med2s_sens and med2s_report against Stata med2s 1.0.0, on Stata's own
# bootstrap draws (exported by Stata to the shared CSV layout: fixtures/draws_*.csv).

sopts <- list(list(), list(pi = c(0, 0.3)), list(share = c(0, 0.25, 0.5, 1), level = 0.80),
              list(force = TRUE))
close <- function(v, sv) if (is.na(sv)) is.na(v) else isTRUE(abs(v - sv) <= 1e-10 * max(1, abs(sv)))

test_that("med2s_sens matches Stata on Stata's draws", {
  st <- utils::read.csv(test_path("fixtures", "stata_sens.csv"), na.strings = ".", strip.white = TRUE)
  for (f in c("draws_p1", "draws_p2", "draws_p4", "draws_ex")) {
    for (s in seq_along(sopts)) {
      ref <- st[st$file == f & st$spec == s, ]
      path <- test_path("fixtures", paste0(f, ".csv"))
      if (any(ref$mat == "rc")) {
        expect_error(do.call(med2s_sens, c(list(path), sopts[[s]])), "undefined")
        next
      }
      r <- do.call(med2s_sens, c(list(path), sopts[[s]]))
      for (i in seq_len(nrow(ref))) {
        v <- switch(ref$mat[i],
                    sens = r$table[ref$row[i], ref$col[i]],
                    breakdown = r$breakdown[ref$row[i], ref$col[i]],
                    r[[ref$mat[i]]])
        expect_true(close(as.numeric(v), ref$value[i]),
                    info = sprintf("%s s%d %s[%d,%d]", f, s, ref$mat[i], ref$row[i], ref$col[i]))
      }
    }
  }
})

test_that("med2s_report matches Stata, and marks unidentified mediators", {
  st <- utils::read.csv(test_path("fixtures", "stata_sens.csv"), na.strings = ".", strip.white = TRUE)
  files <- as.list(test_path("fixtures", paste0("draws_", c("p1", "p2", "p4", "ex"), ".csv")))
  T <- med2s_report(files, labels = c("p1", "p2", "p4", "ex"), level = 0.90)
  ref <- st[st$file == "report" & st$spec == 1, ]
  for (i in seq_len(nrow(ref))) {
    expect_true(close(T[ref$row[i], ref$col[i]], ref$value[i]), info = sprintf("[%d,%d]", ref$row[i], ref$col[i]))
  }
  expect_equal(T$identified, c(0, 1, 0, 1))
})

test_that("R's own draws round-trip through the shared CSV layout", {
  d <- utils::read.csv(system.file("extdata", "med2s_example.csv", package = "med2s"))
  ci <- med2s_ci(d, yname = "y", mname = "m", treatment = "d", idname = "unit",
                 tname = "year", cluster_var = "state", n_bootstraps = 30, seed = 2)
  a <- med2s_sens(ci)
  f <- tempfile(fileext = ".csv")
  med2s_save_draws(ci, f)
  b <- med2s_sens(f)
  expect_identical(a$table, b$table)
  expect_identical(a$breakdown_share, b$breakdown_share)
  # the saved file reloads to exactly the same doubles
  dr <- med2s_draws(ci); back <- utils::read.csv(f)
  for (nm in names(dr)[vapply(dr, is.double, TRUE)]) expect_identical(as.double(back[[nm]]), dr[[nm]])
})
