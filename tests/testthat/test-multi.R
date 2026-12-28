# Several mediators (1.1.0, 2026-12-28, branch multimed): med2s with mname of
# length 2 or 3 against the Python prototype med2s_multi (med2s-py branch
# multimed), whose values tests/stata/make_multi_fixtures.py writes into
# fixtures/multimed/ (copied here). Stata's port matches the same values.

fxm <- function(f) test_path("fixtures", "multimed", f)

# Python spec i (mm_specs.csv) as med2s arguments
mm_specs <- list(
  `0`  = list(cluster_var = "unit"),
  `1`  = list(cluster_var = "state"),
  `2`  = list(adjust = "none", cluster_var = "state"),
  `3`  = list(anticipation = 1L, adjk = 2L, cluster_var = "state"),
  `4`  = list(x = "xc", cluster_var = "state"),
  `5`  = list(covars = "xc", cluster_var = "state"),
  `6`  = list(),
  `7`  = list(cluster_var = "cl_str"),
  `8`  = list(x = "xc", adjust = "none", cluster_var = "state"),
  `9`  = list(sigcrit = "off", cluster_var = "state"),
  `10` = list(adjgap = 0L, adjk = 4L, cluster_var = "state")
)
mm_meds <- function(p) if (p == "mm3") c("M1", "M2", "M3") else c("M1", "M2")

# one fit's value under a Python name (NULL if R has no counterpart)
mm_get <- function(r, nm) {
  vec <- c(a = "a", b = "b_dev", nie_k = "nie_k", b_unadj = "b_dev_unadj",
           b_unadj_se = "b_dev_unadj_se", nie_unadj_k = "nie_unadj_k",
           sig_s = "sig_s", sig_se = "sig_se", sig_t = "sig_t",
           lowsignal = "lowsignal_k", sshare = "sshare")
  if (grepl("^(c1|c0)_[0-9]$", nm)) {
    v <- r[[substr(nm, 1, 2)]]
    return(if (is.null(v)) NA_real_ else unname(v[as.integer(substr(nm, 4, 4))]))
  }
  if (grepl("^(S1|S0)_[0-9][0-9]$", nm)) {
    v <- r[[substr(nm, 1, 2)]]
    if (is.null(v)) return(NA_real_)
    return(v[as.integer(substr(nm, 4, 4)), as.integer(substr(nm, 5, 5))])
  }
  m <- regmatches(nm, regexec("^([a-z_]+?)([0-9])$", nm))[[1]]
  if (length(m) == 3L && m[2] %in% names(vec)) {
    return(unname(as.numeric(r[[vec[[m[2]]]]][as.integer(m[3])])))
  }
  if (nm %in% c("anticipation", "adjgap", "adjk", "sigcrit")) return(NULL)
  v <- r[[nm]]
  if (is.null(v)) return(NULL)
  as.numeric(v)
}

mm_close <- function(x, y, tol) {
  if (is.na(y)) return(is.na(x))
  !is.na(x) && abs(x - y) / max(1, abs(y)) <= tol
}

test_that("several mediators: every value equals Python's med2s_multi", {
  ref <- utils::read.csv(fxm("mm_r.csv"), stringsAsFactors = FALSE)
  noise <- c("sig_lam", "sig_lam_se", "sig_lam_t")
  ncmp <- 0L
  bad <- character(0)
  worst <- 0
  for (p in c("mm2", "mm3", "mmcol")) {
    df <- utils::read.csv(fxm(paste0(p, ".csv")))
    specs <- if (p == "mmcol") c("1", "2") else names(mm_specs)
    for (s in specs) for (wtd in 0:1) {
      args <- c(list(data = df, yname = "Y", mname = mm_meds(p), treatment = "D",
                     idname = "unit", tname = "time", warn_grid = FALSE,
                     weights = if (wtd == 1) "wt" else NULL), mm_specs[[s]])
      r <- do.call(med2s, args)
      expect_s3_class(r, "med2s_multi")
      rr <- ref[ref$panel == p & ref$spec == as.integer(s) & ref$weighted == wtd, ]
      for (i in seq_len(nrow(rr))) {
        nm <- rr$name[i]
        # the collinear pair's eigenvalue and per-mediator flags are rounding noise
        if (p == "mmcol" && (nm %in% noise || grepl("^sig_(s|se|t)[0-9]$", nm))) next
        # Python's spec 6 has no cluster (OLS SE); R clusters by unit by default
        if (s == "6" && grepl("^b_unadj_se", nm)) next
        v <- mm_get(r, nm)
        if (is.null(v)) next
        ncmp <- ncmp + 1L
        if (!mm_close(v, rr$value[i], 1e-8)) {
          bad <- c(bad, sprintf("%s/%s/%d %s: R %.12g vs %.12g", p, s, wtd, nm, v, rr$value[i]))
        } else if (!is.na(v)) {
          worst <- max(worst, abs(v - rr$value[i]) / max(1, abs(rr$value[i])))
        }
      }
    }
  }
  expect_equal(bad, character(0))
  expect_gt(ncmp, 2400L)
  message(sprintf("several mediators: %d values, max rel diff %.2e", ncmp, worst))
})

test_that("several mediators: Python's fixed cluster draws replay", {
  dr <- utils::read.csv(fxm("mm_bs_draws.csv"), stringsAsFactors = FALSE)
  st <- utils::read.csv(fxm("mm_bs_stats.csv"), stringsAsFactors = FALSE)
  nmap <- function(n) {
    if (grepl("^nie[0-9]$", n)) return(paste0("nie_k", substr(n, 4, 4)))
    if (grepl("^lowsignal[0-9]$", n)) return(n)
    n
  }
  bad <- character(0)
  ncmp <- 0L
  for (p in c("mm2", "mm3")) {
    df <- utils::read.csv(fxm(paste0(p, ".csv")))
    for (rep in 1:25) {
      dd <- dr[dr$panel == p & dr$rep == rep, ]
      parts <- lapply(seq_len(nrow(dd)), function(i) {
        x <- df[df$state == dd$state[i], ]
        x$unit <- paste0(dd$k[i], ".", x$unit)
        x$bcl <- dd$k[i]
        x
      })
      db <- do.call(rbind, parts)
      r <- med2s(db, "Y", mm_meds(p), "D", "unit", "time", cluster_var = "bcl",
                 warn_grid = FALSE)
      ss <- st[st$panel == p & st$rep == rep, ]
      for (i in seq_len(nrow(ss))) {
        n <- nmap(ss$name[i])
        v <- if (n == "lowsignal" || n == "pd") as.numeric(r[[n]]) else mm_get(r, n)
        if (is.null(v)) next
        ncmp <- ncmp + 1L
        if (!mm_close(v, ss$value[i], 1e-8)) bad <- c(bad, paste(p, rep, n, v, ss$value[i]))
      }
    }
  }
  expect_equal(bad, character(0))
  expect_gt(ncmp, 1400L)
})

test_that("one mediator through the joint code equals med2s", {
  df <- utils::read.csv(fxm("mm2.csv"))
  for (s in c("0", "1", "3", "4", "5", "9")) for (wtd in 0:1) {
    sp <- mm_specs[[s]]
    g <- function(nm, def) if (is.null(sp[[nm]])) def else sp[[nm]]
    wv <- if (wtd == 1) "wt" else NULL
    sc <- g("sigcrit", 1.645)
    one <- med2s(df, "Y", "M1", "D", "unit", "time", cluster_var = g("cluster_var", "unit"),
                 covars = sp$covars, x = sp$x, weights = wv, adjk = g("adjk", 3L),
                 anticipation = g("anticipation", 0L), sigcrit = sc, warn_grid = FALSE)
    # K = 1 through the joint code (med2s() sends only K > 1 there)
    jm <- med2s_multi_fit(df, "Y", "M1", "D", "unit", "time",
                          cluster_var = g("cluster_var", "unit"), covars = sp$covars,
                          covars_m = sp$covars, x = sp$x, weights = wv, bpath = "within",
                          adjust = "placebo", adjgap = 1L, adjk = g("adjk", 3L),
                          sigcrit = if (identical(sc, "off")) NA_real_ else sc,
                          minsignal = 0, anticipation = g("anticipation", 0L),
                          version = "dev", keep_singletons = FALSE,
                          engine = med2s_engine("auto"), tol = med2s_tol_default(),
                          warn_grid = FALSE, call = NULL)
    expect_equal(jm$total, one$total, tolerance = 1e-10)
    expect_equal(unname(jm$a), one$a, tolerance = 1e-10)
    expect_equal(unname(jm$b_dev), one$b_dev, tolerance = 1e-10)
    expect_equal(jm$nie, one$nie, tolerance = 1e-10)
    expect_equal(jm$sig_lam_t, one$sig_t, tolerance = 1e-10)
    expect_equal(unname(jm$sig_t), one$sig_t, tolerance = 1e-10)
    expect_equal(unname(jm$sshare), one$sshare, tolerance = 1e-10)
    expect_identical(isTRUE(jm$lowsignal), isTRUE(one$lowsignal))
    expect_equal(jm$pl_n, one$pl_n)
  }
})

test_that("several mediators: refusals", {
  df <- utils::read.csv(fxm("mm2.csv"))
  f <- function(...) med2s(df, "Y", treatment = "D", idname = "unit", tname = "time",
                           warn_grid = FALSE, ...)
  expect_error(f(mname = c("M1", "M2"), version = "levels"), "one mediator only")
  expect_error(f(mname = c("M1", "M2"), minsignal = 0.3), "one mediator only")
  expect_error(f(mname = c("M1", "M1")), "distinct")
  expect_error(f(mname = c("M1", "Y")), "distinct")
  df[paste0("Z", 3:10)] <- 0
  expect_error(f(mname = c("M1", "M2", paste0("Z", 3:10))), "at most 9")
})

test_that("several mediators: the display prints", {
  df <- utils::read.csv(fxm("mm2.csv"))
  r <- med2s(df, "Y", c("M1", "M2"), "D", "unit", "time", cluster_var = "state",
             warn_grid = FALSE)
  out <- utils::capture.output(print(r))
  expect_true(any(grepl("2 mediators", out)))
  expect_true(any(grepl("Joint t = 7.44", out)))
  expect_true(all(nchar(out) <= 78L))
})

# Stata's med2s_ci runs (python tests/stata/stata_multi_bootstrap_draws.do):
# mm = mm3, 25 reps; mm2w = mm2 weighted, 40 reps
mm_runs <- list(mm = list(panel = "mm3", w = NULL), mm2w = list(panel = "mm2", w = "wt"))
mm_stata_ci <- function(run) {
  rr <- mm_runs[[run]]
  df <- utils::read.csv(fxm(paste0(rr$panel, ".csv")))
  dr <- utils::read.csv(fxm(paste0(run, "_stata_bs_draws.csv")))
  # states are 1..15, so the index into the sorted cluster levels is the label
  idx <- lapply(split(dr, dr$rep), function(g) g$state[order(g$k)])
  med2s_ci(df, yname = "Y", mname = mm_meds(rr$panel), treatment = "D", idname = "unit",
           tname = "time", cluster_var = "state", weights = rr$w, warn_grid = FALSE,
           indices = idx)
}

test_that("several mediators: med2s_ci replays Stata's draws", {
  for (run in names(mm_runs)) {
    ci <- mm_stata_ci(run)
    expect_s3_class(ci, "med2s_ci_multi")
    st <- utils::read.csv(fxm(paste0(run, "_stata_bs_stats.csv")), stringsAsFactors = FALSE)
    bad <- character(0)
    for (i in seq_len(nrow(st))) {
      if (st$name[i] == "rc") next
      v <- ci$draws[st$rep[i], st$name[i]]
      if (!mm_close(v, st$value[i], 1e-8)) bad <- c(bad, paste(run, st$rep[i], st$name[i]))
    }
    expect_equal(bad, character(0))
    sc <- utils::read.csv(fxm(paste0(run, "_stata_bs_ci.csv")), stringsAsFactors = FALSE)
    for (i in seq_len(nrow(sc))) {
      s <- sc$name[i]
      expect_true(mm_close(ci$summary[s, "lo"], sc$lo[i], 1e-8), info = paste(run, s, "lo"))
      expect_true(mm_close(ci$summary[s, "hi"], sc$hi[i], 1e-8), info = paste(run, s, "hi"))
      expect_true(mm_close(ci$summary[s, "se"], sc$bse[i], 1e-8), info = paste(run, s, "se"))
      expect_equal(ci$summary[s, "nvalid"], sc$nv[i], info = paste(run, s, "nv"))
    }
    expect_equal(ci$nfail, 0)
    out <- utils::capture.output(print(ci))
    expect_true(all(nchar(out) <= 78L))
    d <- med2s_draws(ci)
    expect_equal(attr(d, "K"), length(mm_meds(mm_runs[[run]]$panel)))
    expect_true(all(c("pe_S1_11", "pe_sig_t_1", "pe_sshare_2", "rep") %in% names(d)))
  }
})
