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

mm_dspecs <- list(
  `0` = list(cluster_var = "state"),
  `1` = list(cluster_var = "unit"),
  `2` = list(cluster_var = "state", anticipation = 1L),
  `3` = list(cluster_var = "state", covars = "xc"),
  `4` = list(cluster_var = "state", x = "xc"),
  `5` = list(cluster_var = "state", keep_singletons = TRUE),
  `6` = list(cluster_var = "cl_str", antk = 3L, gap = c(0L, 2L), k = c(2L, 3L))
)

# a med2s_diag_multi value under a Python name
mm_dget <- function(r, nm) {
  pat <- list(
    c("^ant_a([0-9])$", "ant_a"), c("^ant_a([0-9])_se$", "ant_a_se"),
    c("^ant_a([0-9])_z$", "ant_a_z"), c("^ant_a([0-9])_p$", "ant_a_p"),
    c("^ant_flag([0-9])$", "ant_flag_k"), c("^trend_flag([0-9])$", "trend_flag_k"),
    c("^trend_ref([0-9])$", "trend_ref_k"), c("^trend_G([0-9])$", "trend_G_k"),
    c("^trend_corr([0-9])$", "trend_corr"), c("^trend_slope([0-9])$", "trend_slope"),
    c("^growth_flag([0-9])$", "growth_flag_k"), c("^growth_dir([0-9])$", "growth_dir"),
    c("^growth_b([0-9])_se$", "growth_b_se"), c("^growth_nde_bcov([0-9])$", "growth_nde_bcov"))
  for (p in pat) {
    if (grepl(p[1], nm)) return(unname(as.numeric(r[[p[2]]][as.integer(sub(p[1], "\\1", nm))])))
  }
  m <- regmatches(nm, regexec("^trend_m([0-9])_(share|f|p|t|q|dfr)$", nm))[[1]]
  if (length(m)) return(unname(as.numeric(r[[paste0("trend_m_", m[3])]][as.integer(m[2])])))
  m <- regmatches(nm, regexec("^growth_a([0-9])_(slope|rate|mean|se|z|p)$", nm))[[1]]
  if (length(m)) return(unname(as.numeric(r[[paste0("growth_a_", m[3])]][as.integer(m[2])])))
  v <- r[[nm]]
  if (is.null(v)) return(NULL)
  as.numeric(v)
}

test_that("several mediators: med2s_diag equals Python's med2s_multi_diag", {
  ref <- utils::read.csv(fxm("mm_diag.csv"), stringsAsFactors = FALSE)
  pref <- utils::read.csv(fxm("mm_diag_placebo.csv"), stringsAsFactors = FALSE)
  bad <- character(0)
  ncmp <- 0L
  worst <- 0
  for (p in c("mm2", "mm3", "mmcol", "mmg")) {
    df <- utils::read.csv(fxm(paste0(p, ".csv")))
    specs <- if (p %in% c("mmcol", "mmg")) "0" else names(mm_dspecs)
    for (s in specs) for (wtd in 0:1) {
      r <- do.call(med2s_diag, c(list(data = df, yname = "Y", mname = mm_meds(p),
                                      treatment = "D", idname = "unit", tname = "time",
                                      weights = if (wtd == 1) "wt" else NULL), mm_dspecs[[s]]))
      expect_s3_class(r, "med2s_diag_multi")
      rr <- ref[ref$panel == p & ref$spec == as.integer(s) & ref$weighted == wtd, ]
      for (i in seq_len(nrow(rr))) {
        v <- mm_dget(r, rr$name[i])
        if (is.null(v)) { bad <- c(bad, paste("missing in R:", rr$name[i])); next }
        ncmp <- ncmp + 1L
        if (!mm_close(v, rr$value[i], 1e-7)) {
          bad <- c(bad, sprintf("%s/%s/%d %s: R %.10g vs %.10g", p, s, wtd, rr$name[i], v, rr$value[i]))
        } else if (!is.na(v)) {
          worst <- max(worst, abs(v - rr$value[i]) / max(1, abs(rr$value[i])))
        }
      }
      pp <- pref[pref$panel == p & pref$spec == as.integer(s) & pref$weighted == wtd, ]
      for (i in seq_len(nrow(pp))) {
        col <- pp$col[i]
        if (p == "mmcol" && col == "t_lam") next
        rc <- if (grepl("^b[0-9]$", col)) paste0("b_", substr(col, 2, 2)) else col
        v <- r$placebo[[rc]][pp$row[i]]
        ncmp <- ncmp + 1L
        if (!mm_close(v, pp$value[i], 1e-7)) bad <- c(bad, paste(p, s, wtd, "placebo", pp$row[i], col))
      }
    }
  }
  expect_equal(unique(bad), character(0))
  expect_gt(ncmp, 3500L)
  message(sprintf("several mediators, diag: %d values, max rel diff %.2e", ncmp, worst))
  df <- utils::read.csv(fxm("mmg.csv"))
  r <- med2s_diag(df, "Y", c("M1", "M2"), "D", "unit", "time", cluster_var = "state")
  expect_equal(unname(r$growth_flag_k), c(0, 1))
  expect_equal(unname(r$trend_flag_k), c(0L, 1L))
  out <- utils::capture.output(print(r))
  expect_true(all(nchar(out) <= 78L))
})

test_that("several mediators: med2s_sens and med2s_report equal Python on Stata's draws", {
  cis <- lapply(names(mm_runs), mm_stata_ci)
  names(cis) <- names(mm_runs)
  tab <- utils::read.csv(fxm("mm_sens_table.csv"), stringsAsFactors = FALSE)
  sr <- utils::read.csv(fxm("mm_sens_r.csv"), stringsAsFactors = FALSE)
  pyc <- function(col) {
    m <- regmatches(col, regexec("^(b|nie)([0-9])(_lo|_hi)?$", col))[[1]]
    if (length(m)) return(paste0(m[2], "_", m[3], m[4]))
    m <- regmatches(col, regexec("^ci([0-9])_has0$", col))[[1]]
    if (length(m)) return(paste0("ci_has0_", m[2]))
    col
  }
  bad <- character(0)
  for (run in names(cis)) {
    sn <- med2s_sens(cis[[run]])
    expect_s3_class(sn, "med2s_sens_multi")
    tt <- tab[tab$run == run, ]
    for (i in seq_len(nrow(tt))) {
      v <- sn$table[[pyc(tt$col[i])]][tt$row[i]]
      if (!mm_close(v, tt$value[i], 1e-8)) bad <- c(bad, paste(run, tt$row[i], tt$col[i], v, tt$value[i]))
    }
    rr <- sr[sr$run == run, ]
    for (i in seq_len(nrow(rr))) {
      nm <- rr$name[i]
      v <- if (grepl("^b[0-9]_pe$", nm)) sn$b_pe[as.integer(substr(nm, 2, 2))]
           else if (grepl("^a[0-9]_pe$", nm)) sn$a_pe[as.integer(substr(nm, 2, 2))]
           else if (grepl("^breakdown_share[0-9]$", nm)) sn$breakdown_share_k[as.integer(sub("breakdown_share", "", nm))]
           else sn[[nm]]
      if (!mm_close(unname(as.numeric(v)), rr$value[i], 1e-8)) bad <- c(bad, paste(run, nm, v, rr$value[i]))
    }
    expect_true(all(nchar(utils::capture.output(print(sn))) <= 78L))
    expect_error(med2s_sens(cis[[run]], pi = 0.2), "one mediator only")
  }
  rep <- med2s_report(unname(cis))
  expect_s3_class(rep, "med2s_report_multi")
  pr <- utils::read.csv(fxm("mm_report.csv"), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(pr))) {
    v <- rep[[pr$col[i]]][pr$row[i]]
    if (!mm_close(as.numeric(v), pr$value[i], 1e-8)) bad <- c(bad, paste("report", pr$row[i], pr$col[i], v, pr$value[i]))
  }
  expect_equal(bad, character(0))
  expect_true(all(nchar(utils::capture.output(print(rep))) <= 78L))
  # draws saved to CSV read back the same
  f <- tempfile(fileext = ".csv")
  med2s_save_draws(cis$mm, f)
  expect_equal(med2s_sens(f)$breakdown_share_k, med2s_sens(cis$mm)$breakdown_share_k)
  # one and several mediators cannot share a table
  df <- utils::read.csv(fxm("mm2.csv"))
  one <- med2s_ci(df, "Y", "M1", "D", "unit", "time", cluster_var = "state",
                  n_bootstraps = 5L, seed = 1L, warn_grid = FALSE)
  expect_error(med2s_report(list(cis$mm, one)), "cannot share")
  expect_error(med2s_report(list(cis$mm), pi = 0.2), "one mediator only")
})

# ---- review fixes (2026-12-28) ----

test_that("several mediators: an x column constant within unit is omitted, as areg", {
  df <- utils::read.csv(fxm("mm2.csv"))
  df$xti <- ave(df$xc, df$unit, FUN = function(v) v[1])
  f <- function(x) med2s(df, "Y", c("M1", "M2"), "D", "unit", "time", cluster_var = "state",
                         x = x, adjust = "none", warn_grid = FALSE)
  a <- f("xti")
  b <- f(NULL)
  expect_true(all(is.finite(a$b_dev_unadj)) && is.finite(a$nie))
  expect_equal(unname(a$b_dev_unadj), unname(b$b_dev_unadj), tolerance = 1e-12)
  # Stata 18 areg on this panel (stata-multimed test R1, 2026-12-28)
  expect_equal(unname(a$b_dev_unadj[1]), 0.498039650011779689, tolerance = 1e-10)
  expect_equal(unname(a$b_dev_unadj_se), c(0.0344428406151829972, 0.0397479012084318018),
               tolerance = 1e-10)
})

test_that("several mediators: report and sens take a bare med2s_ci object; runs print apart", {
  ci <- mm_stata_ci("mm")
  r1 <- med2s_report(ci)
  r2 <- med2s_report(list(ci))
  expect_s3_class(r1, "med2s_report_multi")
  expect_equal(as.data.frame(r1), as.data.frame(r2))
  expect_match(utils::capture.output(print(med2s_sens(ci))), "med2s_ci object", all = FALSE)
  # the same mediators unweighted, then weighted: two blocks, the weighted one starred
  df <- utils::read.csv(fxm("mm2.csv"))
  g <- function(w) med2s_ci(df, "Y", c("M1", "M2"), "D", "unit", "time", cluster_var = "state",
                            weights = w, n_bootstraps = 20L, seed = 3L, warn_grid = FALSE)
  out <- utils::capture.output(print(med2s_report(list(g(NULL), g("wt")))))
  joint <- grep("^M1 \\+ M2", out, value = TRUE)
  expect_equal(length(joint), 2L)
  expect_false(grepl("\\*", joint[1]))
  expect_true(grepl("\\*", joint[2]))
  expect_true(any(out == "* weighted run."))
})

test_that("several mediators: a custom draws label names the model; rows keep the names", {
  ci <- mm_stata_ci("mm")
  d <- med2s_draws(ci, mediator = "three channels")
  rp <- med2s_report(d)
  expect_equal(unique(rp$model), "three channels")
  expect_equal(rp$row[-1], c("M1", "M2", "M3"))
  f <- tempfile(fileext = ".csv")
  med2s_save_draws(ci, f, mediator = "three channels")
  expect_equal(med2s_sens(f)$breakdown$what, c("joint", "M1", "M2", "M3"))
})

test_that("several mediators: crossing 0 past the breakdown is not nonmonotone", {
  # on Stata's draws each NIE_k CI goes above 0 -> contains 0 -> below 0
  for (run in names(mm_runs)) {
    expect_true(all(med2s_sens(mm_stata_ci(run))$breakdown$nonmonotone == 0))
  }
})
