#' Diagnostics for med2s
#'
#' The R counterpart of Stata's `med2s_diag` (package 1.0.0): the anticipation
#' check, the placebo-window grid, the unit-trend and joint-growth tests, and cluster
#' counts. Cheap: no bootstrap. Every returned scalar keeps its Stata `r()`
#' name. Pass the same `cluster_var`, `anticipation`, covariates and
#' `keep_singletons` as the estimate.
#'
#' The anticipation ATTs and the joint-growth slopes carry the did2s (Gardner/Butts)
#' first-stage-corrected cluster SE. Its correction term for cluster g,
#' \eqn{\sum_{i \in g} Z_i \hat\varepsilon_{1i}} with
#' \eqn{Z = X (X_0'X_0)^- X'X_2}, is computed as
#' \eqn{\sum_i \hat y^{(g)}_i X_{2i}}, where \eqn{\hat y^{(g)}} are the fitted
#' values of a first stage whose outcome is the stage-1 residual on cluster
#' g's fit rows and zero elsewhere. The identity is exact; it lets the
#' package's own first-stage engines do the solving.
#'
#' With `weights` (Stata 1.1.0) every first stage is weighted, the identity
#' above uses the weighted fit and both score terms carry the row weight; the
#' anticipation ATTs and the event-time profiles are weighted means. The
#' unit-trend statistic still counts each unit once (it tests whether units
#' have their own trends); its slope and correlation are weighted. Effective G
#' uses weight shares.
#'
#' @inheritParams med2s
#' @param tests any of `"anticipation"`, `"placebo"`, `"trend"`,
#'   `"clusters"`; default all four.
#' @param gap,k placebo grid: `adjgap` values by `adjk` values.
#' @param antk periods before adoption (or before the anticipation window)
#'   used by the anticipation check.
#' @param minsupp the joint-growth test keeps event times where at least this share of the
#'   event-time-0 units is still observed.
#' @return an object of class `med2s_diag`: a list of scalars, plus `placebo`
#'   (a data frame) when the grid ran.
#' @export
med2s_diag <- function(data, yname, mname, treatment, idname, tname,
                       cluster_var = idname,
                       tests = c("anticipation", "placebo", "trend", "clusters"),
                       covars = NULL, covars_m = covars, x = NULL,
                       anticipation = 0L, adjgap = 1L, adjk = 3L,
                       gap = 0:3, k = 3L, antk = 2L, minsupp = 0.5,
                       sigcrit = 1.645, keep_singletons = FALSE,
                       engine = c("auto", "internal", "fixest"),
                       tol = med2s_tol_default(), weights = NULL) {
  engine <- med2s_engine(engine)
  bad <- setdiff(tests, c("anticipation", "placebo", "trend", "clusters"))
  if (length(bad)) stop("unknown test(s): ", paste(bad, collapse = ", "))

  # 1.1.0 (2026-12-28, branch multimed): two or more mediators (R/multidiag.R)
  if (length(mname) > 1L) {
    return(med2s_diag_multi(data, yname, mname, treatment, idname, tname, cluster_var,
                            tests, covars, covars_m, x, anticipation, adjgap, adjk,
                            gap, k, antk, minsupp, sigcrit, keep_singletons, engine,
                            tol, weights))
  }

  # sample before anticipation(): complete on everything (Stata touse0)
  need <- c(yname, mname, treatment, idname, tname, x, covars, covars_m, cluster_var, weights)
  miss <- setdiff(need, names(data))
  if (length(miss)) stop("column(s) not found: ", paste(miss, collapse = ", "))
  cc <- stats::complete.cases(data[, need, drop = FALSE])
  if (is.character(data[[cluster_var]])) cc <- cc & nzchar(data[[cluster_var]])
  d0 <- data[cc, , drop = FALSE]
  w0 <- NULL
  if (!is.null(weights)) {
    cw <- check_weights(d0, weights, idname)
    d0 <- cw$d
    w0 <- cw$w
  }
  tr0 <- as.logical(d0[[treatment]])

  # after anticipation(): what the first stages see (Stata touse)
  unit0 <- as.integer(factor(d0[[idname]]))
  time0 <- as.integer(factor(d0[[tname]]))
  drop_a <- antic_rows(tr0, unit0, time0, rep(TRUE, nrow(d0)), as.integer(anticipation))
  d <- d0[!drop_a, , drop = FALSE]
  w <- if (is.null(w0)) NULL else w0[!drop_a]
  y <- as.numeric(d[[yname]]); m <- as.numeric(d[[mname]])
  tr <- as.logical(d[[treatment]])
  unit <- as.integer(factor(d[[idname]]))
  time <- as.integer(factor(d[[tname]]))
  tval <- as.numeric(d[[tname]])
  cl <- as.integer(factor(d[[cluster_var]]))
  cvY <- if (is.null(covars))   NULL else d[, covars,   drop = FALSE]
  cvM <- if (is.null(covars_m)) NULL else d[, covars_m, drop = FALSE]
  xs  <- if (is.null(x))        NULL else d[, x,        drop = FALSE]
  fs_args <- list(keep_singletons = keep_singletons, engine = engine, tol = tol, w = w)

  out <- list(anticipation = as.integer(anticipation), antic_n = sum(drop_a),
              N = nrow(d), n_clusters = length(unique(cl)),
              n_units = length(unique(unit)))
  mopts <- list(yname = yname, mname = mname, treatment = treatment,
                idname = idname, tname = tname, cluster_var = cluster_var,
                covars = covars, covars_m = covars_m, x = x,
                anticipation = anticipation, sigcrit = sigcrit,
                keep_singletons = keep_singletons, engine = engine, tol = tol,
                warn_grid = FALSE, weights = weights)

  # ---- anticipation: pre-adoption ATTs at gap 0, corrected cluster SE ----
  if ("anticipation" %in% tests) {
    dp <- pseudo_treat(tr, unit, time, rep(TRUE, length(tr)),
                       gap = as.integer(anticipation), k = as.integer(antk))
    ant_n <- sum(dp & !tr)
    if (ant_n == 0L) stop("anticipation check: no pre-adoption rows at gap 0, k ", antk)
    sub <- !tr
    for (v in c("total", "a")) {
      yy <- if (v == "total") y else m
      cv <- if (v == "total") cvY else cvM
      fa <- fs_args
      if (!is.null(w)) fa$w <- w[sub]
      a <- diag_att(yy[sub], unit[sub], time[sub], dp[sub], cl[sub],
                    if (is.null(cv)) NULL else cv[sub, , drop = FALSE], fa)
      z <- a$b / a$se
      out[[paste0("ant_", v)]]      <- a$b
      out[[paste0("ant_", v, "_se")]] <- a$se
      out[[paste0("ant_", v, "_z")]]  <- z
      out[[paste0("ant_", v, "_p")]]  <- 2 * stats::pnorm(-abs(z))
    }
    out$ant_flag <- as.integer(out$ant_total_p < 0.025 || out$ant_a_p < 0.025)
    out$ant_n <- ant_n
    out$ant_k <- as.integer(antk)
  }

  # ---- placebo grid ----
  if ("placebo" %in% tests) {
    rows <- list()
    b_unadj <- NA_real_
    for (g in gap) for (kk in k) {
      r <- tryCatch(do.call(med2s, c(list(data = d0, adjust = "placebo",
                                          adjgap = as.integer(g), adjk = as.integer(kk)), mopts)),
                    error = function(e) NULL)
      rows[[length(rows) + 1L]] <- if (is.null(r)) {
        c(g, kk, 0, rep(NA_real_, 8))
      } else {
        if (is.na(b_unadj)) b_unadj <- r$b_dev_unadj
        c(g, kk, r$pl_n, r$b_pl, r$b_pl_se, r$sshare, r$sig_t, r$b_dev, r$nie,
          r$pl_adopt_idx, r$pl_npre)
      }
    }
    pg <- as.data.frame(do.call(rbind, rows))
    names(pg) <- c("gap", "k", "N", "b_pl", "b_pl_se", "signal", "t_d", "b_adj",
                   "nie", "adopt_idx", "npre")
    if (all(pg$N == 0)) stop("placebo grid: every (gap, k) window failed")
    out$placebo <- pg
    out$placebo_b_unadj <- b_unadj
    out$adjgap <- as.integer(adjgap); out$adjk <- as.integer(adjk)
  }

  # ---- trend: the unit-trend and joint-growth tests ----
  if ("trend" %in% tests) {
    smp <- med2s_sample(unit, time, in_fit = !tr, keep_singletons = keep_singletons)
    fsY <- med2s_firststage(y, unit, time, !tr, covars = cvY, engine = engine,
                            tol = tol, sample = smp, w = w)
    fsM <- med2s_firststage(m, unit, time, !tr, covars = cvM, engine = engine,
                            tol = tol, sample = smp, w = w)
    uY <- fsY$u; uM <- fsM$u
    est <- !is.na(uY) & !is.na(uM)
    trrows <- est & tr; urows <- est & !tr
    out <- c(out, diag_trend(uY, uM, tval, unit, cl, urows, w = w))
    out$trend_flag <- as.integer(isTRUE(out$trend_m_p < 0.05))
    b_adj <- do.call(med2s, c(list(data = d0, adjust = "placebo", adjgap = adjgap,
                                   adjk = adjk), mopts))$b_dev
    out <- c(out, diag_growth(y, m, uY, uM, tr, unit, time, cl, est, trrows, urows,
                          b_adj, minsupp, cvY, cvM, xs, adjgap, adjk,
                          anticipation, smp, fs_args))
  }

  # ---- clusters ----
  if ("clusters" %in% tests) {
    if (is.null(w)) {
      ns <- tabulate(cl)
      ns <- ns[ns > 0]
      n <- length(cl)
      hhi <- sum((ns / n)^2)
    } else {
      # weighted: shares of the total weight
      ns <- as.vector(rowsum(w, cl))
      hhi <- sum((ns / sum(ns))^2)
    }
    cmin <- tapply(cl, unit, min); cmax <- tapply(cl, unit, max)
    out$cl_G <- length(ns)
    out$cl_G_treated <- length(unique(cl[tr]))
    out$cl_units <- length(unique(unit))
    out$cl_hhi <- hhi
    out$cl_G_eff <- 1 / hhi
    out$cl_nested <- as.integer(all(cmin == cmax))
  }
  out$tests <- tests
  out$weights <- weights
  out$yname <- yname; out$mname <- mname; out$treatment <- treatment
  class(out) <- "med2s_diag"
  out
}


#' Fitted values of several outcomes on the same first-stage design
#'
#' Fits each column of `Y` on the absorbed unit and period effects (plus
#' `covars`) using `fit_rows`, and predicts onto every row. Used for the
#' first-stage-corrected SEs of [med2s_diag()].
#' @keywords internal
fe_predict_multi <- function(Y, unit, time, fit_rows, covars = NULL,
                             engine = "internal", tol = med2s_tol_default(), w = NULL) {
  Y <- as.matrix(Y)
  if (engine == "internal") {
    dd <- data.frame(.u = factor(unit), .t = factor(time))
    if (!is.null(covars)) dd <- cbind(dd, as.data.frame(covars))
    mm <- stats::model.matrix(~ ., data = dd)
    fit <- if (is.null(w)) {
      stats::lm.fit(mm[fit_rows, , drop = FALSE], Y[fit_rows, , drop = FALSE])
    } else {
      stats::lm.wfit(mm[fit_rows, , drop = FALSE], Y[fit_rows, , drop = FALSE], w[fit_rows])
    }
    B <- as.matrix(fit$coefficients)
    B[is.na(B)] <- 0
    return(mm %*% B)
  }
  vapply(seq_len(ncol(Y)), function(j)
    fe_predict_fixest(Y[, j], unit, time, fit_rows, covars, tol = tol, w = w),
    numeric(nrow(Y)))
}


#' Corrected cluster scores of a second stage on first-stage residuals
#'
#' Row score \eqn{X_{2i} u_{2i}} summed by cluster, minus the first-stage
#' correction (see [med2s_diag()]). `rows` are the second-stage rows, `fit`
#' the first-stage fit rows, `e1` the stage-1 residual (used on `fit` only).
#' @return G x K matrix of cluster sums, rows ordered by sorted cluster id.
#' @keywords internal
diag_scores <- function(X2, u2, e1, rows, fit, cl, unit, time, covars, fs_args) {
  X2 <- as.matrix(X2)
  gs <- sort(unique(cl[rows | fit]))
  Yg <- vapply(gs, function(g) ifelse(fit & cl == g, e1, 0), numeric(length(cl)))
  Yg <- matrix(Yg, nrow = length(cl))
  ww <- fs_args$w
  yhat <- fe_predict_multi(Yg, unit, time, fit, covars,
                           engine = fs_args$engine, tol = fs_args$tol, w = ww)
  A <- matrix(0, length(gs), ncol(X2))
  r <- which(rows)
  # weighted (1.1.0): both terms carry the row weight, and yhat is the
  # weighted first-stage fit (Stata _med2s_hdfe_S with s.w)
  wr <- if (is.null(ww)) 1 else ww[r]
  own <- rowsum(X2[r, , drop = FALSE] * (wr * u2[r]), factor(cl[r], levels = gs), reorder = TRUE)
  A[match(rownames(own), as.character(gs)), ] <- own
  corr <- t(yhat[r, , drop = FALSE] * wr) %*% X2[r, , drop = FALSE]
  A - corr
}


#' Placebo ATT with the corrected cluster SE (Stata `_med2s_patt`)
#' @keywords internal
diag_att <- function(y, unit, time, dp, cl, covars, fs_args) {
  u_s <- as.integer(factor(unit)); t_s <- as.integer(factor(time))
  smp <- med2s_sample(u_s, t_s, in_fit = !dp, keep_singletons = fs_args$keep_singletons)
  w <- fs_args$w
  fs <- med2s_firststage(y, u_s, t_s, !dp, covars = covars, engine = fs_args$engine,
                         tol = fs_args$tol, sample = smp, w = w)
  u <- fs$u
  fit <- smp$keep_fit & !is.na(u)
  rows <- dp & !is.na(u)
  if (is.null(w)) {
    b <- mean(u[rows])
    den <- sum(rows)
  } else {
    den <- sum(w[rows])
    b <- sum(w[rows] * u[rows]) / den
  }
  u2 <- ifelse(rows, u - b, NA_real_)
  e1 <- ifelse(fit, u, 0)
  A <- diag_scores(as.numeric(rows), ifelse(rows, u2, 0), e1, rows, fit, cl,
                   u_s, t_s, covars, fs_args)
  list(b = b, se = sqrt(sum(A^2)) / den)
}


#' Unit-trend test: unit-specific trends in untreated first-stage residuals
#' @keywords internal
diag_trend <- function(uY, uM, tval, unit, cl, urows, w = NULL) {
  out <- list(trend_m_share = NA_real_, trend_y_share = NA_real_, trend_m_f = NA_real_,
              trend_y_f = NA_real_, trend_m_p = NA_real_, trend_y_p = NA_real_,
              trend_m_q = NA_real_, trend_m_dfr = NA_real_, trend_corr = NA_real_,
              trend_slope = NA_real_, trend_nunits = NA_real_, trend_ref = 0,
              trend_G = NA_real_, trend_m_t = NA_real_, trend_y_t = NA_real_)
  u <- unit[urows]
  f <- factor(u)
  tt <- tval[urows]
  dt <- tt - stats::ave(tt, f)
  sxx <- tapply(dt^2, f, sum)
  tag <- sxx > 0
  ucl <- tapply(cl[urows], f, function(z) z[1])
  nur <- sum(urows)
  slopes <- list()
  for (lv in c("m", "y")) {
    r <- if (lv == "m") uM[urows] else uY[urows]
    dr <- r - stats::ave(r, f)
    sxy <- tapply(dt * dr, f, sum)
    sl <- ifelse(tag, sxy / ifelse(tag, sxx, 1), NA_real_)
    sse <- ifelse(tag, sl^2 * sxx, NA_real_)
    ESS <- sum(sse, na.rm = TRUE)
    q <- sum(tag)
    TSS <- sum(dr^2)
    slopes[[lv]] <- sl[tag]
    if (TSS > 0 && q > 0) {
      out[[paste0("trend_", lv, "_share")]] <- ESS / TSS
      dfr <- nur - 2 * q
      if (dfr > 0 && TSS > ESS) {
        Fs <- (ESS / q) / ((TSS - ESS) / dfr)
        out[[paste0("trend_", lv, "_f")]] <- Fs
        out[[paste0("trend_", lv, "_p")]] <- stats::pf(Fs, q, dfr, lower.tail = FALSE)
        if (lv == "m") { out$trend_m_q <- q; out$trend_m_dfr <- dfr }
        s2 <- (TSS - ESS) / dfr
        z <- sse[tag] / s2 - 1
        cg <- tapply(z, ucl[tag], sum)
        G <- length(cg)
        if (G > 1 && G < q) {
          V <- G / (G - 1) * sum((cg - mean(cg))^2)
          if (V > 0) {
            tst <- sum(cg) / sqrt(V)
            out[[paste0("trend_", lv, "_t")]] <- tst
            out[[paste0("trend_", lv, "_p")]] <- stats::pt(tst, G - 1, lower.tail = FALSE)
            out$trend_ref <- 1
            out$trend_G <- G
          }
        }
      }
    }
  }
  out$trend_nunits <- sum(tag)
  if (out$trend_nunits > 2) {
    if (is.null(w)) {
      out$trend_corr <- stats::cor(slopes$m, slopes$y)
      smc <- slopes$m - mean(slopes$m)
      out$trend_slope <- sum(smc * (slopes$y - mean(slopes$y))) / sum(smc^2)
    } else {
      # weighted by the unit weights (Stata correlate/regress [aw]); the
      # statistic above still counts each unit once
      wu <- tapply(w[urows], f, function(z) z[1])[tag]
      smc <- slopes$m - sum(wu * slopes$m) / sum(wu)
      syc <- slopes$y - sum(wu * slopes$y) / sum(wu)
      sxy <- sum(wu * smc * syc)
      out$trend_corr <- sxy / sqrt(sum(wu * smc^2) * sum(wu * syc^2))
      out$trend_slope <- sxy / sum(wu * smc^2)
    }
  }
  out
}


#' Joint-growth test: event-time growth of the a-path and of the direct effect, with the
#' corrected cluster SEs and the delta-method term for b
#' @keywords internal
diag_growth <- function(y, m, uY, uM, tr, unit, time, cl, est, trrows, urows, b_adj,
                    minsupp, cvY, cvM, xs, adjgap, adjk, anticipation, smp, fs_args) {
  nm <- c("growth_ne", "growth_a_slope", "growth_nde_slope", "growth_a_rate", "growth_nde_rate",
          "growth_a_mean", "growth_nde_mean", "growth_a_se", "growth_a_z", "growth_a_p", "growth_nde_se",
          "growth_nde_z", "growth_nde_p", "growth_flag", "growth_dir", "growth_G", "growth_esdiff",
          "growth_nde_se_fixed", "growth_b_se", "growth_nde_bcov", "growth_bdiff")
  out <- stats::setNames(as.list(rep(NA_real_, length(nm))), nm)
  reldif <- function(a, b) abs(a - b) / (abs(b) + 1)
  slope <- function(xx, yy) { xc <- xx - mean(xx); sum(xc * (yy - mean(yy))) / sum(xc^2) }

  aix <- rep(NA_real_, max(unit))
  ag <- tapply(time[tr], unit[tr], min)
  aix[as.integer(names(ag))] <- ag
  et <- time - aix[unit]
  w <- fs_args$w
  wmean <- function(v, rows) if (is.null(w)) mean(v[rows]) else sum(w[rows] * v[rows]) / sum(w[rows])
  uMbar0 <- wmean(uM, urows); uYbar0 <- wmean(uY, urows)
  base <- trrows & !is.na(et) & et >= 0
  ne_tab <- table(et[base])
  n0 <- if ("0" %in% names(ne_tab)) as.numeric(ne_tab[["0"]]) else NA_real_
  etk <- rep(NA_real_, length(y))
  if (is.finite(n0) && n0 > 0 && is.finite(b_adj)) {
    ok_lev <- as.numeric(names(ne_tab)[ne_tab >= minsupp * n0])
    keep <- base & et %in% ok_lev
    levs <- sort(unique(et[keep]))
    a_e <- vapply(levs, function(e) wmean(uM, keep & et == e), numeric(1))
    t_e <- vapply(levs, function(e) wmean(uY, keep & et == e), numeric(1))
    out$growth_ne <- length(levs)
    etk[keep] <- et[keep]
    if (length(levs) >= 3) {
      aa <- a_e - uMbar0
      nde <- (t_e - uYbar0) - b_adj * aa
      out$growth_a_mean <- mean(aa); out$growth_nde_mean <- mean(nde)
      out$growth_a_slope <- slope(levs, aa); out$growth_nde_slope <- slope(levs, nde)
      if (abs(out$growth_a_mean) > 1e-8) out$growth_a_rate <- out$growth_a_slope / abs(out$growth_a_mean)
      if (abs(out$growth_nde_mean) > 1e-8) out$growth_nde_rate <- out$growth_nde_slope / abs(out$growth_nde_mean)
    }
  }
  if (!(is.finite(out$growth_ne) && out$growth_ne >= 3 && is.finite(b_adj))) return(out)

  # influence of the adjusted b on itself (Stata _med2s_bpsi)
  psib <- rep(0, length(y))
  dp <- pseudo_treat(tr, unit, time, rep(TRUE, length(tr)),
                     gap = as.integer(adjgap + anticipation), k = as.integer(adjk))
  sub <- !tr
  u_s <- as.integer(factor(unit[sub])); t_s <- as.integer(factor(time[sub]))
  w_s <- if (is.null(w)) NULL else w[sub]
  smp_p <- med2s_sample(u_s, t_s, in_fit = !dp[sub], keep_singletons = fs_args$keep_singletons)
  fYp <- med2s_firststage(y[sub], u_s, t_s, !dp[sub],
                          covars = if (is.null(cvY)) NULL else cvY[sub, , drop = FALSE],
                          engine = fs_args$engine, tol = fs_args$tol, sample = smp_p, w = w_s)
  fMp <- med2s_firststage(m[sub], u_s, t_s, !dp[sub],
                          covars = if (is.null(cvM)) NULL else cvM[sub, , drop = FALSE],
                          engine = fs_args$engine, tol = fs_args$tol, sample = smp_p, w = w_s)
  pl_s <- !is.na(fYp$u) & !is.na(fMp$u) & dp[sub]
  m1 <- within_moments(uY, uM, unit, trrows, xs, w = w)
  m0 <- within_moments(fYp$u, fMp$u, u_s, pl_s,
                       if (is.null(xs)) NULL else xs[sub, , drop = FALSE], w = w_s)
  r1 <- m1$rows; r0 <- m0$rows
  w1 <- if (is.null(w)) rep(1, sum(r1)) else w[r1]
  w0 <- if (is.null(w)) rep(1, sum(r0)) else w_s[r0]
  pxy1 <- (m1$ry * m1$rm)[r1]; pxx1 <- (m1$rm^2)[r1]
  pxy0 <- (m0$ry * m0$rm)[r0]; pxx0 <- (m0$rm^2)[r0]
  df1 <- m1$df; df0 <- m0$df
  v1 <- sum(w1 * pxx1) / df1; v0 <- sum(w0 * pxx0) / df0; dd <- v1 - v0
  b_rep <- NA_real_
  if (df1 > 0 && df0 > 0 && is.finite(dd) && dd > 0) {
    b_rep <- (sum(w1 * pxy1) / df1 - sum(w0 * pxy0) / df0) / dd
    z1 <- pxy1 - b_rep * pxx1; z0 <- pxy0 - b_rep * pxx0
    if (is.null(w)) {
      psib[which(r1)] <- (z1 - mean(z1)) / (df1 * dd)
      psib[which(sub)[which(r0)]] <- -(z0 - mean(z0)) / (df0 * dd)
    } else {
      psib[which(r1)] <- w1 * (z1 - sum(w1 * z1) / sum(w1)) / (df1 * dd)
      psib[which(sub)[which(r0)]] <- -w0 * (z0 - sum(w0 * z0) / sum(w0)) / (df0 * dd)
    }
  }
  out$growth_bdiff <- reldif(b_rep, b_adj)

  # event-study scores on the estimation rows (Stata _med2s_growthes)
  lev <- sort(unique(etk[est & !is.na(etk)]))
  K <- length(lev)
  if (K < 3) return(out)
  X2 <- vapply(lev, function(L) as.numeric(est & !is.na(etk) & etk == L), numeric(length(y)))
  X2 <- matrix(X2, nrow = length(y))
  r <- which(est)
  wr <- if (is.null(w)) rep(1, length(r)) else w[r]
  X2w <- X2[r, , drop = FALSE] * wr
  bread <- solve(crossprod(X2[r, , drop = FALSE], X2w))
  by <- bread %*% crossprod(X2w, uY[r])
  bm <- bread %*% crossprod(X2w, uM[r])
  u2y <- ifelse(est, uY - as.vector(X2 %*% by), 0)
  u2m <- ifelse(est, uM - as.vector(X2 %*% bm), 0)
  fit <- est & !tr
  AY <- diag_scores(X2, u2y, ifelse(fit, uY, 0), est, fit, cl, unit, time, cvY, fs_args)
  AM <- diag_scores(X2, u2m, ifelse(fit, uM, 0), est, fit, cl, unit, time, cvM, fs_args)
  gs <- sort(unique(cl[est]))
  pb <- as.vector(tapply(psib[r], factor(cl[r], levels = gs), sum))
  pb[is.na(pb)] <- 0
  w <- lev - mean(lev); w <- w / sum(w^2)
  bw <- as.vector(bread %*% w)
  sa <- sum(w * bm); sn <- sum(w * (by - b_adj * bm))
  gnf <- as.vector((AY - b_adj * AM) %*% bw)
  ga <- as.vector(AM %*% bw)
  gn <- gnf - sa * pb
  out$growth_a_se <- sqrt(sum(ga^2)); out$growth_nde_se <- sqrt(sum(gn^2))
  out$growth_G <- length(gs)
  out$growth_nde_se_fixed <- sqrt(sum(gnf^2)); out$growth_b_se <- sqrt(sum(pb^2))
  out$growth_nde_bcov <- sum(gnf * pb)
  if (out$growth_a_se > 0 && out$growth_nde_se > 0) {
    out$growth_a_z <- sa / out$growth_a_se; out$growth_nde_z <- sn / out$growth_nde_se
    out$growth_a_p <- 2 * stats::pnorm(-abs(out$growth_a_z))
    out$growth_nde_p <- 2 * stats::pnorm(-abs(out$growth_nde_z))
    out$growth_flag <- as.integer(out$growth_a_p < 0.05 && out$growth_nde_p < 0.05)
    out$growth_dir <- sign(sa * sn)
  }
  out$growth_esdiff <- max(reldif(sa, out$growth_a_slope), reldif(sn, out$growth_nde_slope))
  out
}


#' @export
print.med2s_diag <- function(x, ...) {
  say()
  say(hdr_line("med2s diagnostics", "Number of obs", fmt_n(x$N)))
  say(hdr_line(paste0("Outcome:   ", x$yname), "Clusters", fmt_n(x$n_clusters)))
  say(hdr_line(paste0("Mediator:  ", x$mname), "Units", fmt_n(x$n_units)))
  if (!is.null(x$weights)) {
    say(hdr_line(paste0("Treatment: ", x$treatment), "Weights", x$weights))
  } else {
    say("Treatment: ", x$treatment)
  }
  f2 <- function(v) fmt_f(v, 2L)
  f3 <- function(v) fmt_f(v, 3L)

  if ("anticipation" %in% x$tests) {
    say()
    say("Anticipation: ATT in the ", x$ant_k, " period(s) before ",
        if (x$anticipation > 0) "the anticipation window" else "adoption",
        " (", x$ant_n, " rows)")
    say(hl_top())
    say(at_cols(list(14L, "|"), list(23L, "ATT"), list(30L, "Std err"), list(46L, "z"),
                list(54L, "P>|z|")))
    say(hl_mid())
    fm <- list(fmt_g, fmt_g, f2, f3)
    say(trow("Y", list(x$ant_total, x$ant_total_se, x$ant_total_z, x$ant_total_p), fm))
    say(trow("M", list(x$ant_a, x$ant_a_se, x$ant_a_z, x$ant_a_p), fm))
    say(hl_top())
    if (isTRUE(x$ant_flag == 1)) {
      say("Pre-adoption shift (p < .025): raise anticipation.")
    } else {
      say("No shift detected (flag: p < .025); low power: set anticipation generously.")
    }
  }

  if (!is.null(x$placebo)) {
    P <- x$placebo
    say()
    say("Placebo grid: b should be stable across windows")
    say(hl_top())
    say(formatC("gap", width = 5L), formatC("k", width = 5L), "   |",
        formatC("N", width = 11L), formatC("b_pl", width = 11L), formatC("t_d", width = 11L),
        formatC("b_adj", width = 11L), formatC("NIE", width = 11L))
    say(hl_mid())
    say(formatC("treated", width = 12L), " |", strrep(" ", 11L), "  ",
        fmt_g(x$placebo_b_unadj))
    for (i in seq_len(nrow(P))) {
      star <- if (!is.null(x$adjgap) && P$gap[i] == x$adjgap && P$k[i] == x$adjk) "*" else ""
      say(sprintf("%5.0f%5.0f", P$gap[i], P$k[i]), formatC(star, width = -2L, flag = "-"),
          " |", fmt_n(P$N[i], 11L), "  ", fmt_g(P$b_pl[i]), "  ", f2(P$t_d[i]),
          "  ", fmt_g(P$b_adj[i]), "  ", fmt_g(P$nie[i]))
    }
    say(hl_top())
    say("* headline window. b_pl: slope on placebo rows (treated: unadjusted b).")
  }

  if ("trend" %in% x$tests) {
    tref <- if (isTRUE(x$trend_ref == 1)) {
      paste0("t(", x$trend_G - 1, "), clustered")
    } else {
      paste0("F(", x$trend_m_q, ", ", x$trend_m_dfr, ")")
    }
    say()
    say("Unit trends in untreated residuals (", tref, ")")
    say(hl_top())
    say(at_cols(list(14L, "|"), list(25L, "F"), list(35L, "t"), list(42L, "P-value")))
    say(hl_mid())
    fm <- list(f2, f2, f3)
    say(trow("M", list(x$trend_m_f, x$trend_m_t, x$trend_m_p), fm))
    say(trow("Y", list(x$trend_y_f, x$trend_y_t, x$trend_y_p), fm))
    say(hl_top())
    if (isTRUE(x$trend_flag == 1)) {
      note("Unit trends in M (p < .05): b biased toward ",
           formatC(x$trend_slope, format = "g", digits = 3),
           " (Y-on-M trend slope). Report as a limitation.")
    } else {
      say("No unit trends in M (flag: p < .05).")
    }

    say()
    say("Joint growth over ", if (is.na(x$growth_ne)) "." else x$growth_ne, " event times")
    say(hl_top())
    say(at_cols(list(14L, "|"), list(21L, "Slope"), list(30L, "Std err"), list(42L, "P>|z|")))
    say(hl_mid())
    fm <- list(fmt_g, fmt_g, f3)
    say(trow("a-path", list(x$growth_a_slope, x$growth_a_se, x$growth_a_p), fm))
    say(trow("direct", list(x$growth_nde_slope, x$growth_nde_se, x$growth_nde_p), fm))
    say(hl_top())
    if (isTRUE(x$growth_flag == 1)) {
      say("Joint growth (both p < .05): b biased ",
          if (x$growth_dir > 0) "upward" else "downward", ". Report as a limitation.")
    } else if (isTRUE(x$growth_flag == 0)) {
      say("No joint growth (flag: both p < .05).")
    } else {
      say("Not computed: fewer than 3 event times, or b undefined.")
    }
  }

  if ("clusters" %in% x$tests) {
    say()
    say("Clusters: ", x$cl_G, " (", x$cl_G_treated, " with treated rows); effective ",
        sprintf("%.1f", x$cl_G_eff), ".")
    if (isTRUE(x$cl_nested == 0)) {
      say("Units are not nested in clusters: some unit is in more than one.")
    }
  }
  invisible(x)
}
