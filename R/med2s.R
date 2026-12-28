#' Mediation in staggered-adoption difference-in-differences
#'
#' Estimates natural direct and indirect effects by residualising both the
#' outcome and the mediator against the panel's fixed-effect structure on
#' untreated rows (the Gardner two-stage first stage), then decomposing the
#' treated-row outcome deviation through the mediator.
#'
#' Argument names follow `did2s::did2s` where the two packages do the same
#' thing. Three deliberate departures:
#'
#' * `idname` and `tname` are required. did2s never needs to know which
#'   absorbed factor is time; med2s does, because the placebo window is
#'   defined in event time and the headline b-path demeans within unit.
#' * There is no `second_stage`. The mediation decomposition replaces it, and
#'   `mname` takes its place.
#' * The return value is an S3 `med2s` object, not a `fixest` object: the
#'   result is a decomposition, not a regression.
#'
#' Inference is **not** available from this function. The plug-in standard
#' errors that a naive reading would produce are invalid; use [med2s_ci()],
#' which cluster-bootstraps the whole pipeline.
#'
#' @param data a data frame.
#' @param yname,mname,treatment column names: outcome, mediator, and the 0/1
#'   or logical treatment indicator. `mname` may name two to nine mediators
#'   (1.1.0, branch multimed): the joint decomposition, an object of class
#'   `med2s_multi` (see [med2s_multi_fit()]).
#' @param idname,tname column names of the unit and period identifiers.
#' @param cluster_var column name to cluster on; defaults to `idname`. Used
#'   only by [med2s_ci()].
#' @param covars,covars_m optional character vectors of first-stage covariate
#'   columns, for the outcome and the mediator respectively. `covars_m`
#'   defaults to `covars`. They enter the first stages only (Stata `covars()`).
#' @param x optional character vector of covariates for the a-path and b-path
#'   regressions (Stata `x()`): partialled out of the within moments and
#'   controlled for in the a-path contrast.
#' @param bpath b-path specification. Only `"within"` (unit-demeaned, on
#'   treated rows) is implemented.
#' @param adjust `"placebo"` (default) applies the placebo-moment correction;
#'   `"none"` reports the unadjusted treated-row slope as the headline.
#' @param adjgap,adjk placebo window: `adjgap+1 ... adjgap+adjk` periods
#'   before adoption.
#' @param sigcrit critical value for the signal test `t_d = d/se(d)`, a
#'   one-sided 5% test of \eqn{H_0: d \le 0}. Default 1.645. Pass `"off"` or
#'   `NA` to disable the t-rule.
#' @param minsignal legacy floor on the signal share. **Default 0 (off).** The
#'   fixed-threshold rule was retired: its cutoff was tuned to accuracy at 400
#'   units, so it is too lax below that and too strict above ~1,000. Set above
#'   0 only to reproduce pre-4.0 behaviour; it is then OR-ed into `lowsignal`.
#' @param anticipation integer `p`: drop untreated rows within `p` observed
#'   periods before adoption, from both first stages and the estimation
#'   sample. Default 0, but the Stata guidance is to set it generously. The
#'   placebo gap is counted from the end of this window.
#' @param version `"dev"` (default) reports the deviation decomposition only;
#'   `"levels"` or `"both"` also computes the levels b-path as an unadjusted
#'   comparison.
#' @param weights optional column name of nonnegative weights, constant
#'   within each unit (Stata 1.1.0 `[pweight]`/`[aweight]`, which give the
#'   same results). Every first stage is weighted least squares; Total, a,
#'   NIE and NDE become weighted averages over treated rows. Units with
#'   weight 0 are left out.
#' @param keep_singletons see [med2s_sample()].
#' @param engine first-stage solver: `"auto"` (default) uses `fixest` when
#'   installed, else the reference engine. See [med2s_engine()].
#' @param tol first-stage convergence tolerance; see [med2s_firststage()]
#'   and [med2s_tol_default()].
#' @param warn_grid emit the irregular-period-grid warning (SPEC 3.6.4).
#' @return an object of class `med2s`.
#' @export
med2s <- function(data, yname, mname, treatment, idname, tname,
                  cluster_var = idname,
                  covars = NULL, covars_m = covars, x = NULL,
                  weights = NULL,
                  bpath = c("within"),
                  adjust = c("placebo", "none"),
                  adjgap = 1L, adjk = 3L,
                  sigcrit = 1.645, minsignal = 0,
                  anticipation = 0L,
                  version = c("dev", "levels", "both"),
                  keep_singletons = FALSE,
                  engine = c("auto", "internal", "fixest"),
                  tol = med2s_tol_default(), warn_grid = TRUE) {
  bpath   <- match.arg(bpath)
  adjust  <- match.arg(adjust)
  engine  <- med2s_engine(engine)
  version <- match.arg(version)

  # sigcrit("off") disables the t-rule, as in Stata's _med2s_parsesig
  if (is.character(sigcrit)) {
    if (!identical(tolower(sigcrit), "off")) {
      stop('sigcrit must be numeric or "off"')
    }
    sigcrit <- NA_real_
  }
  anticipation <- as.integer(anticipation)
  if (anticipation < 0L) stop("anticipation must be >= 0")

  # 1.1.0 (2026-12-28, branch multimed): two or more mediators go to the joint
  # estimator (R/multi.R); with one, nothing below changes
  if (length(mname) > 1L) {
    return(med2s_multi_fit(data, yname, mname, treatment, idname, tname,
                           cluster_var, covars, covars_m, x, weights, bpath,
                           adjust, adjgap, adjk, sigcrit, minsignal,
                           anticipation, version, keep_singletons, engine,
                           tol, warn_grid, match.call()))
  }

  need <- c(yname, mname, treatment, idname, tname, covars, covars_m, x, weights)
  miss <- setdiff(need, names(data))
  if (length(miss)) stop("column(s) not found: ", paste(miss, collapse = ", "))

  # ---- complete cases on everything the two first stages need, jointly ----
  cc <- stats::complete.cases(data[, need, drop = FALSE])
  d <- data[cc, , drop = FALSE]
  if (!nrow(d)) stop("no complete cases")

  # ---- weights (Stata 1.1.0): nonnegative, constant within unit ----
  w <- NULL
  if (!is.null(weights)) {
    cw <- check_weights(d, weights, idname)
    d <- cw$d
    w <- cw$w
  }

  y <- as.numeric(d[[yname]])
  m <- as.numeric(d[[mname]])
  tr <- as.logical(d[[treatment]])
  if (anyNA(tr)) stop("treatment contains NA after complete-casing")
  unit <- as.integer(factor(d[[idname]]))
  tval <- d[[tname]]
  time <- as.integer(factor(tval))

  if (!any(tr)) stop("no treated rows")
  if (all(tr))  stop("no untreated rows")

  # ---- anticipation(p): remove the rows from EVERYTHING, then recode ----
  # Matching Stata: _med2s_antic sets touse = 0, so the dropped rows are gone
  # from both first stages and the estimation sample, and every later ordinal
  # period index is taken over what remains.
  n_antic <- 0L
  if (anticipation > 0L) {
    drop_a <- antic_rows(tr, unit, time, rep(TRUE, length(tr)), anticipation)
    n_antic <- sum(drop_a)
    if (all(drop_a)) stop("anticipation() removed every row")
    d <- d[!drop_a, , drop = FALSE]
    y <- y[!drop_a]; m <- m[!drop_a]; tr <- tr[!drop_a]
    if (!is.null(w)) w <- w[!drop_a]
    tval <- tval[!drop_a]
    unit <- as.integer(factor(unit[!drop_a]))
    time <- as.integer(factor(time[!drop_a]))
    if (!any(tr)) stop("no treated rows after anticipation()")
    if (all(tr))  stop("no untreated rows after anticipation()")
  }

  if (warn_grid) check_period_grid(as.numeric(tval))

  cvY <- if (is.null(covars))   NULL else d[, covars,   drop = FALSE]
  cvM <- if (is.null(covars_m)) NULL else d[, covars_m, drop = FALSE]
  xs  <- if (is.null(x))        NULL else d[, x,        drop = FALSE]

  # ---- main pass: fit on untreated rows (SPEC 3.2) ----
  smp <- med2s_sample(unit, time, in_fit = !tr, keep_singletons = keep_singletons)
  fsY <- med2s_firststage(y, unit, time, !tr, covars = cvY, engine = engine,
                          tol = tol, sample = smp, w = w)
  fsM <- med2s_firststage(m, unit, time, !tr, covars = cvM, engine = engine,
                          tol = tol, sample = smp, w = w)
  uY <- fsY$u
  uM <- fsM$u

  est <- !is.na(uY) & !is.na(uM)
  if (!any(est & tr)) stop("no identified treated rows")

  core <- med2s_core(uY, uM, m, tr, unit, est, xs, version = version, w = w)

  # ---- placebo-moment adjustment (SPEC 3.6) ----
  pl <- NULL
  if (adjust == "placebo") {
    pl <- med2s_placebo(y, m, tr, unit, time, est, cvY, cvM, xs = xs,
                        adjgap = adjgap, adjk = adjk,
                        anticipation = anticipation,
                        sigcrit = sigcrit, minsignal = minsignal,
                        clvar = if (cluster_var %in% names(d))
                          d[[cluster_var]] else unit,
                        keep_singletons = keep_singletons, engine = engine,
                        tol = tol, uY = uY, uM = uM, w = w)
    b <- pl$b_adj
  } else {
    b <- core$b_dev_unadj
  }

  nie <- core$a * b
  nde <- core$total - nie

  out <- list(
    total = core$total,
    a = core$a, a_raw = core$a_raw, composition = core$composition,
    b_dev = b, b_dev_unadj = core$b_dev_unadj, b_lev = core$b_lev,
    nie = nie, nde = nde,
    nie_unadj = core$a * core$b_dev_unadj,
    lev_nie = core$a * core$b_lev,
    lev_nde = core$total - core$a * core$b_lev,
    sshare = if (is.null(pl)) NA_real_ else pl$sshare,
    lowsignal = if (is.null(pl)) NA else pl$lowsignal,
    lowsignal_why = if (is.null(pl)) NA_character_ else pl$why,
    sig_d  = if (is.null(pl)) NA_real_ else pl$sig_d,
    sig_se = if (is.null(pl)) NA_real_ else pl$sig_se,
    sig_t  = if (is.null(pl)) NA_real_ else pl$sig_t,
    sig_F  = if (is.null(pl)) NA_real_ else pl$sig_F,
    sig_G  = if (is.null(pl)) NA_real_ else pl$sig_G,
    b_pl    = if (is.null(pl)) NA_real_ else pl$b_pl,
    b_pl_se = if (is.null(pl)) NA_real_ else pl$b_pl_se,
    mom_c1 = if (is.null(pl)) NA_real_ else pl$mom_c1,
    mom_v1 = if (is.null(pl)) NA_real_ else pl$mom_v1,
    mom_c0 = if (is.null(pl)) NA_real_ else pl$mom_c0,
    mom_v0 = if (is.null(pl)) NA_real_ else pl$mom_v0,
    pl_n   = if (is.null(pl)) NA_integer_ else pl$pl_n,
    pl_total       = if (is.null(pl)) NA_real_ else pl$pl_total,
    pl_a           = if (is.null(pl)) NA_real_ else pl$pl_a,
    pl_adopt_idx   = if (is.null(pl)) NA_real_ else pl$pl_adopt_idx,
    real_adopt_idx = if (is.null(pl)) NA_real_ else pl$real_adopt_idx,
    pl_npre        = if (is.null(pl)) NA_real_ else pl$pl_npre,
    real_npre      = if (is.null(pl)) NA_real_ else pl$real_npre,
    unid_n    = unname(smp$dropped["disconnected"]),
    sing_n    = unname(smp$dropped["singleton"]),
    sing_lost = unname(smp$lost_to_singletons),
    pl_unid_n    = if (is.null(pl)) NA_integer_ else pl$unid_n,
    pl_sing_n    = if (is.null(pl)) NA_integer_ else pl$sing_n,
    pl_sing_lost = if (is.null(pl)) NA_integer_ else pl$sing_lost,
    n = nrow(d), n_dropped_incomplete = sum(!cc), antic_n = n_antic,
    orth = max(fsY$orth, fsM$orth, na.rm = TRUE),
    n_fit = fsY$n_fit, ntreat = sum(est & tr),
    N = sum(est),
    n_clusters = if (cluster_var %in% names(d))
      length(unique(d[[cluster_var]][est])) else NA_integer_,
    sample = smp, est = est,
    call = match.call(),
    spec = list(bpath = bpath, adjust = adjust, adjgap = adjgap, adjk = adjk,
                sigcrit = sigcrit, minsignal = minsignal,
                anticipation = anticipation, version = version,
                keep_singletons = keep_singletons,
                engine = engine, tol = tol, yname = yname, mname = mname,
                treatment = treatment, idname = idname, tname = tname,
                cluster_var = cluster_var, covars = covars, covars_m = covars_m,
                x = x, weights = weights)
  )
  class(out) <- "med2s"
  out
}


#' Weight rules shared by med2s and med2s_diag (Stata `_med2s_wcheck`)
#'
#' Negative weights are an error; weights must be constant within each unit;
#' rows with weight 0 leave the sample.
#' @return list with the kept rows `d` and their weights `w`.
#' @keywords internal
check_weights <- function(d, weights, idname) {
  w <- as.numeric(d[[weights]])
  if (any(w < 0)) stop("weights must be nonnegative")
  rng <- tapply(w, as.character(d[[idname]]), function(v) max(v) - min(v))
  nvary <- sum(as.character(d[[idname]]) %in% names(rng)[rng != 0])
  if (nvary > 0) {
    stop("weights must be constant within each unit (", idname, "): ", nvary,
         " row(s) belong to units whose weight varies. Use a fixed weight ",
         "per unit, such as its pre-period or base-year value.")
  }
  d <- d[w > 0, , drop = FALSE]
  w <- w[w > 0]
  if (!nrow(d)) stop("no observations with positive weight")
  list(d = d, w = w)
}


#' Mediation combination on residualised data
#'
#' The R counterpart of Stata's `_med2s_core`, restricted to `bpath("within")`.
#' @keywords internal
med2s_core <- function(uY, uM, mlev, tr, unit, est, covars = NULL,
                       version = "dev", w = NULL) {
  # `covars` here are the second-stage controls (Stata x()), not the
  # first-stage covariates
  t1 <- est & tr
  t0 <- est & !tr
  wmean <- function(v, rows) {
    if (is.null(w)) mean(v[rows]) else sum(w[rows] * v[rows]) / sum(w[rows])
  }

  total <- wmean(uY, t1)

  if (is.null(covars)) {
    a <- wmean(uM, t1) - wmean(uM, t0)
    a_raw <- wmean(mlev, t1) - wmean(mlev, t0)
  } else {
    cv <- as.data.frame(covars)[est, , drop = FALSE]
    we <- if (is.null(w)) NULL else w[est]
    a     <- stats::coef(stats::lm(uM[est]   ~ tr[est] + ., data = cv, weights = we))[2]
    a_raw <- stats::coef(stats::lm(mlev[est] ~ tr[est] + ., data = cv, weights = we))[2]
  }

  wm <- within_moments(uY, uM, unit, t1, covars, w = w)

  # levels b-path (comparison only): OLS of uY on M in levels, treated rows.
  # Stata's version() defaults to dev and skips this.
  b_lev <- if (version == "dev") NA_real_ else tryCatch({
    if (is.null(covars) && is.null(w)) {
      yy <- uY[t1]; mm <- mlev[t1]
      sxx <- sum((mm - mean(mm))^2)
      if (sxx > 0) sum((yy - mean(yy)) * (mm - mean(mm))) / sxx else NA_real_
    } else if (is.null(covars)) {
      unname(stats::coef(stats::lm(uY[t1] ~ mlev[t1], weights = w[t1]))[2])
    } else {
      cv <- as.data.frame(covars)[t1, , drop = FALSE]
      wt1 <- if (is.null(w)) NULL else w[t1]
      unname(stats::coef(stats::lm(uY[t1] ~ mlev[t1] + ., data = cv, weights = wt1))[2])
    }
  }, error = function(e) NA_real_)

  list(total = unname(total), a = unname(a), a_raw = unname(a_raw),
       composition = unname(a_raw - a),
       b_dev_unadj = wm$slope, b_lev = b_lev,
       mom_c1 = wm$cov, mom_v1 = wm$var)
}


#' Placebo-moment adjustment
#'
#' Implements SPEC 3.6. The treated moments come from the MAIN pass residuals
#' and the placebo moments from the PLACEBO pass residuals (SPEC 3.6.2) --
#' the placebo first stage is run on untreated rows only, so its residuals do
#' not exist on treated rows and could not supply the treated moments.
#'
#' No common-unit restriction is imposed (SPEC 3.6.5).
#' @keywords internal
med2s_placebo <- function(y, m, tr, unit, time, est, cvY, cvM, xs = NULL,
                          adjgap, adjk, minsignal, keep_singletons, engine,
                          anticipation = 0L, sigcrit = 1.645, clvar = unit,
                          tol = med2s_tol_default(), uY, uM, w = NULL) {
  rows <- rep(TRUE, length(y))
  # The gap counts from the END of the anticipation window, so pseudo-treated
  # rows never overlap the rows anticipation() removed (Stata: gap+p).
  dp <- pseudo_treat(tr, unit, time, rows,
                     gap = adjgap + anticipation, k = adjk)
  if (!any(dp & !tr)) {
    stop("adjust = \"placebo\": no pseudo-treated rows ",
         "(check adjgap/adjk against the available pre-periods)")
  }

  # The placebo first stages see UNTREATED ROWS ONLY, holding out the
  # pseudo-treat rows. Subset first so the identification rule is evaluated
  # on the untreated-row graph, exactly as in Stata.
  sub <- !tr
  u_s <- as.integer(factor(unit[sub]))
  t_s <- as.integer(factor(time[sub]))
  dp_s <- dp[sub]
  w_s <- if (is.null(w)) NULL else w[sub]
  wmean <- function(v, ww, rows) {
    if (is.null(ww)) mean(v[rows]) else sum(ww[rows] * v[rows]) / sum(ww[rows])
  }

  cvY_s <- if (is.null(cvY)) NULL else cvY[sub, , drop = FALSE]
  cvM_s <- if (is.null(cvM)) NULL else cvM[sub, , drop = FALSE]
  xs_s  <- if (is.null(xs))  NULL else xs[sub, , drop = FALSE]

  smp_p <- med2s_sample(u_s, t_s, in_fit = !dp_s,
                        keep_singletons = keep_singletons)
  fsYp <- med2s_firststage(y[sub], u_s, t_s, !dp_s, covars = cvY_s,
                           engine = engine, tol = tol, sample = smp_p, w = w_s)
  fsMp <- med2s_firststage(m[sub], u_s, t_s, !dp_s, covars = cvM_s,
                           engine = engine, tol = tol, sample = smp_p, w = w_s)

  estp_s <- !is.na(fsYp$u) & !is.na(fsMp$u)
  plrows_s <- estp_s & dp_s

  # placebo readouts (Stata med2s): pre-period residual means, and placebo vs
  # treated composition (adoption index, untreated rows per unit)
  rd <- list(pl_total = NA_real_, pl_a = NA_real_, pl_adopt_idx = NA_real_,
             real_adopt_idx = NA_real_, pl_npre = NA_real_, real_npre = NA_real_)
  if (any(plrows_s)) {
    rd$pl_total <- wmean(fsYp$u, w_s, plrows_s)
    rd$pl_a <- wmean(fsMp$u, w_s, plrows_s) - wmean(fsMp$u, w_s, estp_s & !dp_s)
    tix <- as.integer(factor(time))
    aix <- rep(NA_real_, max(unit))
    ag <- tapply(tix[tr], unit[tr], min)
    aix[as.integer(names(ag))] <- ag
    aix_r <- aix[unit]
    npreR <- tabulate(unit[est & !tr], nbins = max(unit))[unit]
    estp_full <- rep(FALSE, length(y)); estp_full[sub] <- estp_s & !dp_s
    npreP <- tabulate(unit[estp_full], nbins = max(unit))[unit]
    plrows_full <- rep(FALSE, length(y)); plrows_full[sub] <- plrows_s
    rd$real_adopt_idx <- wmean(aix_r, w, est & tr)
    rd$pl_adopt_idx   <- wmean(aix_r, w, plrows_full)
    rd$real_npre      <- wmean(npreR, w, est & tr)
    rd$pl_npre        <- wmean(npreP, w, plrows_full)
  }

  # treated moments: MAIN pass residuals on identified treated rows
  m1 <- within_moments(uY, uM, unit, est & tr, xs, w = w)
  # placebo moments: PLACEBO pass residuals on identified pseudo-treat rows
  m0 <- within_moments(fsYp$u, fsMp$u, u_s, plrows_s, xs_s, w = w_s)

  # cluster-robust SE of the placebo slope (Stata: reg ry rm, nocons
  # vce(cluster); with k = 1 the small-sample factor is G/(G-1))
  b_pl_se <- NA_real_
  if (!is.na(m0$slope)) {
    rr <- m0$rows
    e  <- m0$ry[rr] - m0$slope * m0$rm[rr]
    # aweights: scores w e x and sum(w x^2); the normalisation cancels
    wr <- if (is.null(w_s)) rep.int(1, sum(rr)) else w_s[rr]
    sg <- rowsum(wr * m0$rm[rr] * e, as.character(clvar[sub][rr]), reorder = FALSE)
    G0 <- nrow(sg)
    sxx <- sum(wr * m0$rm[rr]^2)
    # one cluster (1.1.0, 2026-12-27): the scores sum to zero, so the SE is 0, as in
    # Stata and Python (was NA)
    b_pl_se <- if (G0 > 1) sqrt(G0 / (G0 - 1) * sum(sg^2)) / sxx else 0
  }

  b_adj <- NA_real_
  sshare <- NA_real_
  if (!is.na(m1$var) && !is.na(m0$var)) {
    if (m1$var > 0) sshare <- 1 - m0$var / m1$var
    if (m1$var > m0$var) b_adj <- (m1$cov - m0$cov) / (m1$var - m0$var)
  }

  # ---- signal test: is d = v1 - v0 distinguishable from zero? ----
  # The partialled mediator residuals live on different row spaces (the
  # placebo ones are indexed within the untreated subset), so lift m0's back
  # to full length before handing both to the influence SE.
  r0_full <- rep(NA_real_, length(y))
  r0_full[sub] <- m0$rm
  rows0_full <- rep(FALSE, length(y))
  rows0_full[sub] <- m0$rows

  sg <- list(d = NA_real_, se = NA_real_, G = NA_real_)
  if (!is.na(m1$var) && !is.na(m0$var)) {
    sg <- med2s_sigse(r1 = m1$rm, r0 = r0_full,
                      rows1 = m1$rows, rows0 = rows0_full,
                      df1 = m1$df, df0 = m0$df, clvar = clvar, w = w)
  }
  sig_t <- if (!is.na(sg$se) && sg$se > 0) sg$d / sg$se else NA_real_
  sig_F <- if (!is.na(sig_t)) sig_t^2 else NA_real_

  # Flag rule, matching Stata 4.1.1 exactly:
  #   lo_t = t_d missing or below sigcrit   (skipped when sigcrit is off)
  #   lo_s = minsignal > 0 and share below it
  #   lowsignal = lo_t | lo_s | share missing
  lo_t <- if (is.na(sigcrit)) FALSE else (is.na(sig_t) || sig_t < sigcrit)
  lo_s <- isTRUE(minsignal > 0 && !is.na(sshare) && sshare < minsignal)
  lowsignal <- lo_t || lo_s || is.na(sshare)

  why <- character(0)
  if (lo_t) why <- c(why, sprintf("t_d below %.3f", sigcrit))
  if (lo_s) why <- c(why, sprintf("signal share below %g", minsignal))
  if (is.na(sshare)) why <- c(why, "moments undefined")

  list(b_adj = b_adj, sshare = sshare, lowsignal = lowsignal,
       why = if (length(why)) paste(why, collapse = "; ") else NA_character_,
       mom_c1 = m1$cov, mom_v1 = m1$var,
       mom_c0 = m0$cov, mom_v0 = m0$var,
       b_pl = m0$slope, b_pl_se = b_pl_se,
       sig_d = sg$d, sig_se = sg$se, sig_t = sig_t, sig_F = sig_F,
       sig_G = sg$G,
       pl_n = m0$n, pl_nunit = m0$nunit, tr_nunit = m1$nunit,
       pl_total = rd$pl_total, pl_a = rd$pl_a, pl_adopt_idx = rd$pl_adopt_idx,
       real_adopt_idx = rd$real_adopt_idx, pl_npre = rd$pl_npre, real_npre = rd$real_npre,
       unid_n = unname(smp_p$dropped["disconnected"]),
       sing_n = unname(smp_p$dropped["singleton"]),
       sing_lost = unname(smp_p$lost_to_singletons))
}


#' @export
print.med2s <- function(x, ...) {
  sp <- x$spec
  placebo <- sp$adjust == "placebo"
  say()
  say(hdr_line("Mediation, two-stage DiD", "Number of obs", fmt_n(x$N)))
  say(hdr_line(paste0("Outcome:   ", sp$yname), "Treated rows", fmt_n(x$ntreat)))
  if (!is.na(x$n_clusters)) {
    say(hdr_line(paste0("Mediator:  ", sp$mname), "Clusters", fmt_n(x$n_clusters)))
  } else {
    say("Mediator:  ", sp$mname)
  }
  if (!is.null(sp$weights)) {
    say(hdr_line(paste0("Treatment: ", sp$treatment), "Weights", sp$weights))
  } else {
    say("Treatment: ", sp$treatment)
  }
  say(hl_top())
  say(at_cols(list(14L, "|"), list(15L, formatC("Estimate", width = 11L))))
  say(hl_mid())
  say(trow("Total", list(x$total)))
  say(trow("NIE", list(x$nie)))
  say(trow("NDE", list(x$nde)))
  say(trow("a-path", list(x$a)))
  say(trow("b-path", list(x$b_dev)))
  if (sp$version %in% c("levels", "both")) {
    say(hl_mid())
    say(trow("NIE levels", list(x$lev_nie)))
    say(trow("NDE levels", list(x$lev_nde)))
    say(trow("b levels", list(x$b_lev)))
  }
  say(hl_top())
  if (placebo) {
    say("Placebo-adjusted b (gap ", sp$adjgap, ", k ", sp$adjk, "). t_d = ",
        txt_f(x$sig_t), ". Inference: med2s_ci.")
    sigc <- sp$sigcrit
    lo_t <- !is.na(sigc) && (is.na(x$sig_t) || x$sig_t < sigc)
    lo_s <- isTRUE(sp$minsignal > 0 && !is.na(x$sshare) && x$sshare < sp$minsignal)
    if (is.na(x$b_dev)) {
      # 1.1.0 (2026-12-27): name the no-placebo-rows case (d is missing then), as Stata
      say(if (isTRUE(x$pl_n == 0)) "b-path undefined (no placebo rows left): NIE and NDE are not identified."
          else "b-path undefined (d = v1 - v0 <= 0): NIE and NDE are not identified.")
    } else if (isTRUE(x$lowsignal)) {
      why <- character(0)
      if (lo_t) why <- c(why, paste0("t_d = ", txt_f(x$sig_t), " < ", format(sigc)))
      if (lo_s) why <- c(why, paste0("signal share < ", format(sp$minsignal)))
      note("b-path, NIE, NDE not identified (", paste(why, collapse = "; "), ").")
    } else if (!is.na(x$sig_G) && x$sig_G < 100 && !is.na(sigc)) {
      say("Fewer than 100 clusters: t_d is liberal; check med2s_ci's bound for d.")
    }
    if (!is.na(x$pl_sing_n) && x$pl_sing_n > 0) {
      say("Placebo refit: ", x$pl_sing_n, " singleton row(s) dropped, ",
          x$pl_sing_lost, " placebo row(s) lost.")
    }
  } else {
    say("Unadjusted b. Inference: med2s_ci.")
    say("adjust = \"none\": b-path biased toward the mediator's ordinary variation.")
  }
  if (x$sing_n > 0) {
    say("Singletons: ", x$sing_n, " row(s) dropped, ", x$sing_lost,
        " treated row(s) lost.")
  }
  nu <- x$unid_n + (if (is.na(x$pl_unid_n)) 0 else x$pl_unid_n)
  if (nu > 0) {
    note("Not identified: ", nu, " treated/placebo row(s) dropped; see ?med2s.")
  }
  invisible(x)
}
