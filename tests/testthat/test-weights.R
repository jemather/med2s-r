# Weights (1.1.0): every quantity against Stata med2s 1.1.0 with [pw=wt],
# wt = 1 + 0.75 * (unit mod 4) (fixtures/stata_w.csv, written by
# python/tests/stata/stata_weights_reference.do), a replay of Stata's own
# weighted bootstrap draws, and the isolation tests.

wspecs <- list(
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
wrname <- c(dev_nie = "nie", dev_nde = "nde", dev_nie_unadj = "nie_unadj")
wfx <- function(f) test_path("fixtures", f)
add_wt <- function(df) { df$wt <- 1 + 0.75 * (df$unit %% 4); df }
fit <- function(df, ...) {
  med2s(df, yname = "Y", mname = "M", treatment = "D", idname = "unit",
        tname = "time", warn_grid = FALSE, ...)
}

test_that("every returned quantity matches Stata 1.1.0 with weights", {
  st <- utils::read.csv(wfx("stata_w.csv"), na.strings = ".", strip.white = TRUE)
  ncmp <- 0L
  for (p in 1:5) {
    df <- add_wt(utils::read.csv(wfx(sprintf("p%d.csv", p))))
    for (s in names(wspecs)) {
      r <- do.call(fit, c(list(df = df, weights = "wt"), wspecs[[s]]))
      ref <- st[st$panel == p & st$spec == as.integer(s), ]
      for (i in seq_len(nrow(ref))) {
        k <- ref$name[i]
        # Stata without cluster() gives the OLS SE of the placebo slope
        if (k == "b_pl_se" && s %in% c("7", "12")) next
        v <- r[[if (k %in% names(wrname)) wrname[[k]] else k]]
        if (is.logical(v) && length(v) == 1L) v <- as.numeric(v)
        if (!is.numeric(v) || length(v) != 1L) next
        sv <- ref$value[i]
        if (is.na(sv)) {
          expect_true(is.na(v), info = paste(p, s, k))
        } else {
          expect_lt(abs(v - sv) / max(1, abs(sv)), 1e-8, label = paste(p, s, k))
        }
        ncmp <- ncmp + 1L
      }
    }
  }
  expect_gt(ncmp, 1500L)
})

test_that("Stata's weighted bootstrap draws, replayed, give Stata's estimates", {
  dr <- utils::read.csv(wfx("bs_w_draws.csv"))
  st <- utils::read.csv(wfx("bs_w_stats.csv"), na.strings = ".", strip.white = TRUE)
  idx <- lapply(split(dr, dr$rep), function(g) g$state[order(g$k)])
  df <- add_wt(utils::read.csv(wfx("p4.csv")))
  ci <- med2s_ci(df, yname = "Y", mname = "M", treatment = "D", idname = "unit",
                 tname = "time", cluster_var = "state", weights = "wt",
                 warn_grid = FALSE, indices = idx)
  rn <- c(dev_nie = "nie", dev_nde = "nde")
  n <- 0L
  for (i in seq_len(nrow(st))) {
    k <- st$name[i]
    if (k == "lowsignal") next
    col <- if (k %in% names(rn)) rn[[k]] else k
    v <- ci$draws[st$rep[i], col]
    if (is.na(st$value[i])) {
      expect_true(is.na(v), label = paste(st$rep[i], k))
    } else {
      expect_lt(abs(v - st$value[i]) / max(1, abs(st$value[i])), 1e-8,
                label = paste(st$rep[i], k))
    }
    n <- n + 1L
  }
  expect_equal(n, 225L)
})

close_all <- function(r1, r2, keys, tol) {
  for (k in keys) {
    if (is.na(r1[[k]])) expect_true(is.na(r2[[k]]), label = k)
    else expect_lt(abs(r1[[k]] - r2[[k]]) / max(1, abs(r1[[k]])), tol, label = k)
  }
}
wkeys <- c("total", "a", "a_raw", "b_dev", "b_dev_unadj", "nie", "nde", "mom_c1",
           "mom_v1", "mom_c0", "mom_v0", "sshare", "sig_d", "b_pl", "pl_total",
           "pl_a", "pl_adopt_idx", "real_adopt_idx", "pl_npre", "real_npre")

test_that("equal weights reproduce the unweighted fit; rescaling changes nothing", {
  df <- utils::read.csv(wfx("p2.csv"))
  df$one <- 1
  df$c <- 2.5
  r0 <- fit(df, cluster_var = "state", engine = "internal")
  r1 <- fit(df, cluster_var = "state", engine = "internal", weights = "one")
  rc <- fit(df, cluster_var = "state", engine = "internal", weights = "c")
  close_all(r0, r1, c(wkeys, "sig_se", "sig_t", "b_pl_se"), 1e-10)
  close_all(r1, rc, c(wkeys, "sig_se", "sig_t", "b_pl_se"), 1e-10)
})

test_that("integer weights equal copying each unit w times", {
  df <- utils::read.csv(wfx("p1.csv"))
  df$w <- 1 + df$unit %% 3
  rw <- fit(df, cluster_var = "unit", engine = "internal", weights = "w")
  rp <- df[rep(seq_len(nrow(df)), df$w), ]
  rp$copy <- stats::ave(rp$time, rp$unit, rp$time, FUN = seq_along)
  rp$unit2 <- as.integer(factor(paste(rp$unit, rp$copy)))
  rc <- med2s(rp, yname = "Y", mname = "M", treatment = "D", idname = "unit2",
              tname = "time", cluster_var = "unit2", warn_grid = FALSE,
              engine = "internal")
  close_all(rw, rc, wkeys, 1e-8)
})

test_that("weight-0 units are left out; bad weights are refused", {
  df <- utils::read.csv(wfx("p2.csv"))
  df$w <- ifelse(df$state <= 2, 0, 1 + df$unit %% 3)
  r0 <- fit(df, cluster_var = "state", weights = "w")
  r1 <- fit(df[df$state > 2, ], cluster_var = "state", weights = "w")
  close_all(r0, r1, c(wkeys, "sig_se"), 1e-10)
  df$wv <- 1 + (df$time > 5)
  expect_error(fit(df, cluster_var = "state", weights = "wv"), "constant within each unit")
  df$wn <- ifelse(df$unit == df$unit[1], -1, 1)
  expect_error(fit(df, cluster_var = "state", weights = "wn"), "nonnegative")
  expect_error(med2s_diag(df, "Y", "M", "D", "unit", "time", cluster_var = "state",
                          weights = "wv"), "constant within each unit")
})

test_that("weights reach every bootstrap replicate and the draws file", {
  df <- add_wt(utils::read.csv(wfx("p2.csv")))
  df$one <- 1
  run <- function(...) {
    med2s_ci(df, yname = "Y", mname = "M", treatment = "D", idname = "unit",
             tname = "time", cluster_var = "state", warn_grid = FALSE,
             n_bootstraps = 12, seed = 3, ...)
  }
  u <- run()
  o <- run(weights = "one")
  w <- run(weights = "wt")
  for (s in c("total", "a", "b_dev", "nie")) {
    expect_lt(max(abs(o$draws[, s] - u$draws[, s])), 1e-9)
  }
  expect_true(all(abs(w$draws[, "b_dev"] - u$draws[, "b_dev"]) > 1e-10))
  f <- tempfile(fileext = ".csv")
  med2s_save_draws(w, f)
  expect_equal(utils::read.csv(f)$meta_weights[1], "wt")
  expect_equal(med2s_sens(f)$weights, "wt")
})

# ---------------------------------------------------------------- med2s_diag

wdspecs <- list(
  list(cluster_var = "state"), list(cluster_var = "unit"),
  list(cluster_var = "state", anticipation = 1L),
  list(cluster_var = "state", covars = "xc"),
  list(cluster_var = "state", x = "xc"),
  list(cluster_var = "state", keep_singletons = TRUE),
  list(cluster_var = "cl_str", antk = 3L, gap = c(0, 2), k = c(2, 3))
)

test_that("weighted med2s_diag matches Stata 1.1.0", {
  st <- utils::read.csv(wfx("stata_w_diag.csv"), na.strings = ".", strip.white = TRUE)
  pl <- utils::read.csv(wfx("stata_w_diag_placebo.csv"), na.strings = ".", strip.white = TRUE)
  close <- function(v, sv) if (is.na(sv)) is.na(v) else isTRUE(abs(v - sv) <= 1e-8 * max(1, abs(sv)))
  n <- 0L
  for (p in 1:5) {
    df <- add_wt(utils::read.csv(wfx(sprintf("p%d.csv", p))))
    for (s in seq_along(wdspecs)) {
      r <- do.call(med2s_diag, c(list(data = df, yname = "Y", mname = "M", treatment = "D",
                                      idname = "unit", tname = "time", weights = "wt"),
                                 wdspecs[[s]]))
      ref <- st[st$panel == p & st$spec == s, ]
      for (i in seq_len(nrow(ref))) {
        k <- ref$name[i]
        v <- as.numeric(r[[k]])
        expect_true(close(v, ref$value[i]),
                    info = sprintf("p%d s%d %s: Stata %.12g R %.12g", p, s, k, ref$value[i], v))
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

test_that("weighted med2s_diag equals units copied within their cluster, SEs included", {
  df <- utils::read.csv(wfx("p2.csv"))
  df$w <- 1 + df$unit %% 3
  rw <- med2s_diag(df, "Y", "M", "D", "unit", "time", cluster_var = "state",
                   weights = "w", engine = "internal")
  rp <- df[rep(seq_len(nrow(df)), df$w), ]
  rp$copy <- stats::ave(rp$time, rp$unit, rp$time, FUN = seq_along)
  rp$unit2 <- as.integer(factor(paste(rp$unit, rp$copy)))
  rc <- med2s_diag(rp, "Y", "M", "D", "unit2", "time", cluster_var = "state",
                   engine = "internal")
  for (k in c("ant_total", "ant_total_se", "ant_a", "ant_a_se", "trend_slope", "trend_corr",
              "growth_ne", "growth_a_slope", "growth_a_se", "growth_nde_slope", "growth_nde_se",
              "growth_b_se", "growth_nde_bcov", "cl_G", "cl_G_eff")) {
    expect_lt(abs(rw[[k]] - rc[[k]]) / max(1, abs(rc[[k]])), 1e-8, label = k)
  }
  cols <- setdiff(names(rw$placebo), "N")
  Pw <- as.matrix(rw$placebo[, cols]); Pc <- as.matrix(rc$placebo[, cols])
  expect_identical(is.na(Pw), is.na(Pc))
  expect_lt(max(abs(Pw - Pc), na.rm = TRUE), 1e-8)
  expect_lt(rw$growth_bdiff, 1e-10)
  expect_lt(rw$growth_esdiff, 1e-10)
})
