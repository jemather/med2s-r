# 1.1.0 (2026-12-28, review): an x column that areg would omit no longer makes
#   the unadjusted b missing (only collinear mediators do); bootstrap intervals
#   need 2+ valid draws, as Stata; sigcrit = "off" notes no longer say "t < NA".
# Several mediators (1.1.0, 2026-12-28, branch multimed). med2s() hands the fit
# here when `mname` names two or more columns; with one, med2s() runs its own
# code, unchanged. Ported from med2s-py's med2s_multi (prototype) and tested
# against its values (tests/testthat/test-multi.R); Stata's _med2s_multi does
# the same.
#
#   first stages  one per variable (Y, M1..MK), on untreated rows, as med2s
#   total         mean of uY over treated rows
#   a_k           mean(uMk | D=1) - mean(uMk | D=0)  (each a total effect)
#   b             (S1 - S0)^-1 (c1 - c0): S = K x K within-unit covariance
#                 matrix of the uM, c = their within covariances with uY, on
#                 treated rows (1) and placebo rows (0, refitted first stages).
#                 Defined only when S1 - S0 is positive definite
#                 (lambda_min > 1e-10 lambda_max and > 0).
#   effects       NIE_k = a_k b_k, NIE = sum, NDE = total - NIE
# Flags (labels only): joint t = lambda_min(S1 - S0)/se; per mediator
# t_k = s_k/se_k, s_k = 1/[(S1 - S0)^-1]_kk. Both SEs from the row influence
# of the moments, clustered as the signal test's se(d).


#' Within-unit moment matrices for several mediators
#'
#' [within_moments()] for a matrix of mediators: unit means out (weighted if
#' `w`), then `covars` partialled out. `c = R'W ry/df`, `S = R'W R/df`, with
#' `df` as in [within_moments()].
#' @return list with `c`, `S`, `df`, `R` and `ry` (on the rows used), `w`
#'   (their weights, 1s when unweighted), `rows`, `n`; `ok` is FALSE when
#'   there are no rows or `df <= 0`.
#' @keywords internal
within_mmoments <- function(uy, UM, unit, rows, covars = NULL, w = NULL) {
  UM <- as.matrix(UM)
  K <- ncol(UM)
  rows <- rows & !is.na(uy) & stats::complete.cases(UM)
  if (!is.null(covars)) rows <- rows & stats::complete.cases(covars)
  n <- sum(rows)
  out <- list(ok = FALSE, c = rep(NA_real_, K), S = matrix(NA_real_, K, K),
              df = NA_real_, rows = rows, n = n)
  if (n == 0L) return(out)
  nx <- if (is.null(covars)) 0L else ncol(as.data.frame(covars))
  u <- unit[rows]
  nunit <- length(unique(u))
  wr <- if (is.null(w)) NULL else w[rows]
  Z <- cbind(uy[rows], UM[rows, , drop = FALSE])
  if (is.null(covars)) {
    Z <- Z - apply(Z, 2L, ave_by, g = u, w = wr)
  } else {
    cv <- as.matrix(as.data.frame(covars)[rows, , drop = FALSE])
    mm <- cbind(stats::model.matrix(~ factor(u)), cv)
    Z <- if (is.null(wr)) stats::lm.fit(mm, Z)$residuals
         else stats::lm.wfit(mm, Z, wr)$residuals
    Z <- as.matrix(Z)
  }
  ry <- Z[, 1L]
  R <- Z[, -1L, drop = FALSE]
  dfr <- n - nunit - nx
  ww <- if (is.null(wr)) rep.int(1, n) else wr
  dfw <- dfr
  if (!is.null(wr)) {
    W <- sum(wr)
    unit_w <- rowsum(wr, u, reorder = FALSE) / rowsum(rep.int(1, n), u, reorder = FALSE)
    dfw <- W - sum(unit_w) - nx * W / n
  }
  out$R <- R
  out$ry <- ry
  out$w <- ww
  if (!(dfr > 0 && dfw > 0)) return(out)
  out$ok <- TRUE
  out$df <- dfw
  out$c <- as.vector(crossprod(R, ww * ry)) / dfw
  out$S <- crossprod(R, R * ww) / dfw
  out
}


#' Clustered SE of u'(S1 - S0)u (several mediators)
#'
#' The row influence of the moments, as [med2s_sigse()]: `w (q - m)/df` on
#' treated rows minus the same on placebo rows, `q = (r'u)^2`, `m` the
#' (weighted) mean of `q`; summed within clusters,
#' `se = sqrt(G/(G-1) sum z_g^2)`.
#' @return list with `se` and `G`.
#' @keywords internal
quad_se <- function(m1, m0, u, cl1, cl0) {
  q1 <- as.vector(m1$R %*% u)^2
  q0 <- as.vector(m0$R %*% u)^2
  z <- c(m1$w * (q1 - sum(m1$w * q1) / sum(m1$w)) / m1$df,
         -m0$w * (q0 - sum(m0$w * q0) / sum(m0$w)) / m0$df)
  zg <- rowsum(z, as.character(c(cl1, cl0)), reorder = FALSE)
  G <- nrow(zg)
  list(se = if (G > 1) sqrt(G / (G - 1) * sum(zg^2)) else NA_real_, G = G)
}


#' Columns kept by areg's omission rule
#'
#' A column is kept if it adds rank to the columns kept before it, relative
#' to `scale` (each column's norm before the within-unit demeaning, so a
#' column the unit effect absorbs, ~1e-16 after it, is omitted; tolerance
#' 1e-9, as med2s-py). `NULL` if one of the first `K` (the mediators) adds
#' none.
#' @keywords internal
rank_cols <- function(X, K, scale, tol = 1e-9) {
  keep <- integer(0)
  Q <- matrix(0, nrow(X), 0)
  for (j in seq_len(ncol(X))) {
    x <- X[, j]
    nx <- scale[j]
    r <- x
    if (ncol(Q)) {
      r <- x - Q %*% crossprod(Q, x)
      r <- r - Q %*% crossprod(Q, r)
    }
    nr <- sqrt(sum(r^2))
    if (nx > 0 && nr > tol * nx) {
      keep <- c(keep, j)
      Q <- cbind(Q, r / nr)
    } else if (j <= K) {
      return(NULL)
    }
  }
  keep
}


#' Stata reg/areg coefficients and SEs (no constant added)
#'
#' `absorbed` = number of absorbed levels, which Stata counts in N - K.
#' Cluster: `V = G/(G-1) (N-1)/(N-K)` sandwich; otherwise `s^2 (X'X)^-1`.
#' Weights are aweights, normalised to sum to N.
#' @keywords internal
ols_areg <- function(y, X, cl = NULL, absorbed = 0L, w = NULL) {
  n <- nrow(X)
  k <- ncol(X)
  wn <- if (is.null(w)) rep.int(1, n) else w * (n / sum(w))
  XtX_inv <- solve(crossprod(X, X * wn))
  beta <- as.vector(XtX_inv %*% crossprod(X, wn * y))
  e <- as.vector(y - X %*% beta)
  KK <- k + absorbed
  if (n - KK <= 0) return(list(b = beta, se = rep(NA_real_, k)))
  if (is.null(cl)) {
    V <- XtX_inv * sum(wn * e^2) / (n - KK)
  } else {
    Sg <- rowsum(X * (wn * e), as.character(cl), reorder = FALSE)
    G <- nrow(Sg)
    V <- XtX_inv %*% crossprod(Sg) %*% XtX_inv *
      (if (G > 1) G / (G - 1) else 0) * ((n - 1) / (n - KK))
  }
  list(b = beta, se = sqrt(pmax(diag(V), 0)))
}


#' med2s with two or more mediators
#'
#' Called by [med2s()] when `mname` has length 2 or more (at most 9). Same
#' arguments; `version` must be `"dev"` and `minsignal` 0.
#' @return an object of class `med2s_multi`: joint values under med2s's names
#'   (`total`, `nie`, `nde`, `nie_unadj`, `nde_unadj`, `lowsignal` = the joint
#'   flag, `N`, `ntreat`, `pl_n`, `sig_G`, the counts), new joint values
#'   (`K`, `pd`, `sig_lam`, `sig_lam_se`, `sig_lam_t`, the matrices `S1`,
#'   `S0` and vectors `c1`, `c0`), and per-mediator vectors named by mediator
#'   (`a`, `b_dev`, `nie_k`, `b_dev_unadj`, `b_dev_unadj_se`, `nie_unadj_k`,
#'   `sig_s`, `sig_se`, `sig_t`, `lowsignal_k`, `sshare`).
#' @keywords internal
med2s_multi_fit <- function(data, yname, mname, treatment, idname, tname,
                            cluster_var, covars, covars_m, x, weights, bpath,
                            adjust, adjgap, adjk, sigcrit, minsignal,
                            anticipation, version, keep_singletons, engine,
                            tol, warn_grid, call) {
  K <- length(mname)
  if (K > 9L || anyDuplicated(mname) || yname %in% mname) {
    stop("mname: at most 9 distinct mediators, none of them the outcome")
  }
  if (version != "dev") stop("version = \"", version, "\" is available with one mediator only")
  if (minsignal != 0) stop("minsignal is available with one mediator only")

  need <- c(yname, mname, treatment, idname, tname, covars, covars_m, x, weights)
  miss <- setdiff(need, names(data))
  if (length(miss)) stop("column(s) not found: ", paste(miss, collapse = ", "))
  cc <- stats::complete.cases(data[, need, drop = FALSE])
  d <- data[cc, , drop = FALSE]
  if (!nrow(d)) stop("no complete cases")
  w <- NULL
  if (!is.null(weights)) {
    cw <- check_weights(d, weights, idname)
    d <- cw$d
    w <- cw$w
  }
  y <- as.numeric(d[[yname]])
  M <- vapply(mname, function(v) as.numeric(d[[v]]), numeric(nrow(d)))
  if (!is.matrix(M)) M <- matrix(M, nrow = nrow(d), dimnames = list(NULL, mname))
  tr <- as.logical(d[[treatment]])
  if (anyNA(tr)) stop("treatment contains NA after complete-casing")
  unit <- as.integer(factor(d[[idname]]))
  tval <- d[[tname]]
  time <- as.integer(factor(tval))
  if (!any(tr)) stop("no treated rows")
  if (all(tr))  stop("no untreated rows")

  n_antic <- 0L
  if (anticipation > 0L) {
    drop_a <- antic_rows(tr, unit, time, rep(TRUE, length(tr)), anticipation)
    n_antic <- sum(drop_a)
    if (all(drop_a)) stop("anticipation() removed every row")
    d <- d[!drop_a, , drop = FALSE]
    y <- y[!drop_a]; M <- M[!drop_a, , drop = FALSE]; tr <- tr[!drop_a]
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
  clvar <- if (cluster_var %in% names(d)) d[[cluster_var]] else unit

  # ---- first stages: Y and each mediator, one sample ----
  smp <- med2s_sample(unit, time, in_fit = !tr, keep_singletons = keep_singletons)
  fsY <- med2s_firststage(y, unit, time, !tr, covars = cvY, engine = engine,
                          tol = tol, sample = smp, w = w)
  uY <- fsY$u
  UM <- M
  for (k in seq_len(K)) {
    UM[, k] <- med2s_firststage(M[, k], unit, time, !tr, covars = cvM,
                                engine = engine, tol = tol, sample = smp, w = w)$u
  }
  est <- !is.na(uY) & stats::complete.cases(UM)
  t1 <- est & tr
  t0 <- est & !tr
  if (!any(t1)) stop("no identified treated rows")
  wmean <- function(v, rows) {
    if (is.null(w)) mean(v[rows]) else sum(w[rows] * v[rows]) / sum(w[rows])
  }
  total <- wmean(uY, t1)

  # ---- a-paths ----
  if (is.null(xs)) {
    a <- vapply(seq_len(K), function(k) wmean(UM[, k], t1) - wmean(UM[, k], t0), 0)
  } else {
    cv <- as.data.frame(xs)[est, , drop = FALSE]
    we <- if (is.null(w)) NULL else w[est]
    a <- vapply(seq_len(K), function(k) {
      unname(stats::coef(stats::lm(UM[est, k] ~ tr[est] + ., data = cv, weights = we))[2])
    }, 0)
  }
  names(a) <- mname

  # ---- unadjusted joint within b-path: areg uY on uM1..uMK (x) | unit ----
  ut <- unit[t1]
  wt1 <- if (is.null(w)) NULL else w[t1]
  Xw <- cbind(UM[t1, , drop = FALSE], if (is.null(xs)) NULL else as.matrix(xs[t1, , drop = FALSE]))
  Xraw <- as.matrix(Xw)
  ry <- uY[t1] - ave_by(uY[t1], ut, wt1)
  Xw <- Xw - apply(Xw, 2L, ave_by, g = ut, w = wt1)
  Xw <- as.matrix(Xw)
  b_unadj <- rep(NA_real_, K)
  b_unadj_se <- rep(NA_real_, K)
  # a rank-deficient design (e.g. M2 = 2 M1 + c) does not identify the
  # per-mediator slopes: they are missing (as Stata and Python). An x column
  # that adds no rank (constant within unit, so absorbed, or collinear with
  # earlier columns) is left out, as areg omits it (2026-12-28 review).
  keep <- if (nrow(Xw) > 0) rank_cols(Xw, K, sqrt(colSums(Xraw^2))) else NULL
  if (!is.null(keep)) {
    Xw <- Xw[, keep, drop = FALSE]
    fit <- ols_areg(ry, Xw, cl = if (cluster_var %in% names(d)) clvar[t1] else NULL,
                    absorbed = length(unique(ut)), w = wt1)
    b_unadj <- fit$b[seq_len(K)]
    b_unadj_se <- fit$se[seq_len(K)]
  }
  names(b_unadj) <- names(b_unadj_se) <- mname

  nanK <- stats::setNames(rep(NA_real_, K), mname)
  out <- list(total = total, a = a, b_dev = b_unadj, b_dev_unadj = b_unadj,
              b_dev_unadj_se = b_unadj_se, sig_lam = NA_real_, sig_lam_se = NA_real_,
              sig_lam_t = NA_real_, sig_G = NA_real_, lowsignal = NA, pd = NA,
              sig_s = nanK, sig_se = nanK, sig_t = nanK,
              lowsignal_k = stats::setNames(rep(NA, K), mname), sshare = nanK,
              S1 = NULL, S0 = NULL, c1 = NULL, c0 = NULL, pl_n = NA_integer_,
              pl_unid_n = NA_integer_, pl_sing_n = NA_integer_, pl_sing_lost = NA_integer_)

  if (adjust == "placebo") {
    dp <- pseudo_treat(tr, unit, time, rep(TRUE, length(y)),
                       gap = adjgap + anticipation, k = adjk)
    if (!any(dp & !tr)) {
      stop("adjust = \"placebo\": no pseudo-treated rows ",
           "(check adjgap/adjk against the available pre-periods)")
    }
    sub <- !tr
    u_s <- as.integer(factor(unit[sub]))
    t_s <- as.integer(factor(time[sub]))
    dp_s <- dp[sub]
    w_s <- if (is.null(w)) NULL else w[sub]
    cvY_s <- if (is.null(cvY)) NULL else cvY[sub, , drop = FALSE]
    cvM_s <- if (is.null(cvM)) NULL else cvM[sub, , drop = FALSE]
    xs_s  <- if (is.null(xs))  NULL else xs[sub, , drop = FALSE]
    smp_p <- med2s_sample(u_s, t_s, in_fit = !dp_s, keep_singletons = keep_singletons)
    uYp <- med2s_firststage(y[sub], u_s, t_s, !dp_s, covars = cvY_s, engine = engine,
                            tol = tol, sample = smp_p, w = w_s)$u
    UMp <- M[sub, , drop = FALSE]
    for (k in seq_len(K)) {
      UMp[, k] <- med2s_firststage(M[sub, k], u_s, t_s, !dp_s, covars = cvM_s,
                                   engine = engine, tol = tol, sample = smp_p, w = w_s)$u
    }
    plrows_s <- !is.na(uYp) & stats::complete.cases(UMp) & dp_s
    out$pl_n <- sum(plrows_s)
    out$pl_unid_n <- unname(smp_p$dropped["disconnected"])
    out$pl_sing_n <- unname(smp_p$dropped["singleton"])
    out$pl_sing_lost <- unname(smp_p$lost_to_singletons)

    m1 <- within_mmoments(uY, UM, unit, t1, xs, w)
    m0 <- within_mmoments(uYp, UMp, u_s, plrows_s, xs_s, w_s)
    b <- nanK
    if (m1$ok && m0$ok) {
      Dm <- m1$S - m0$S
      dimnames(m1$S) <- dimnames(m0$S) <- list(mname, mname)
      out$S1 <- m1$S; out$S0 <- m0$S
      out$c1 <- stats::setNames(m1$c, mname); out$c0 <- stats::setNames(m0$c, mname)
      d1 <- diag(m1$S)
      out$sshare <- stats::setNames(ifelse(d1 > 0, 1 - diag(m0$S) / d1, NA_real_), mname)
      eg <- eigen((Dm + t(Dm)) / 2, symmetric = TRUE)
      lam <- eg$values[K]
      out$sig_lam <- lam
      out$pd <- (lam > 1e-10 * max(eg$values[1L], 0) && lam > 0)
      if (out$pd) b <- stats::setNames(as.vector(solve(Dm, m1$c - m0$c)), mname)
      cl1 <- clvar[m1$rows]
      cl0 <- clvar[sub][m0$rows]
      qs <- quad_se(m1, m0, eg$vectors[, K], cl1, cl0)
      out$sig_lam_se <- qs$se
      out$sig_G <- qs$G
      if (!is.na(qs$se) && qs$se > 0) out$sig_lam_t <- lam / qs$se
      Dinv <- tryCatch(solve(Dm), error = function(e) NULL)
      if (!is.null(Dinv)) {
        for (k in seq_len(K)) {
          s_k <- 1 / Dinv[k, k]
          se_k <- s_k^2 * quad_se(m1, m0, Dinv[, k], cl1, cl0)$se
          out$sig_s[k] <- s_k
          out$sig_se[k] <- se_k
          if (!is.na(se_k) && se_k > 0) out$sig_t[k] <- s_k / se_k
        }
      }
    }
    if (!is.na(sigcrit)) {
      # no b without a positive-definite S1 - S0, whatever t says
      ok <- isTRUE(out$pd)
      out$lowsignal <- !(ok && !is.na(out$sig_lam_t) && out$sig_lam_t >= sigcrit)
      out$lowsignal_k <- stats::setNames(
        vapply(out$sig_t, function(t) !(ok && !is.na(t) && t >= sigcrit), TRUE), mname)
    } else {
      out$lowsignal <- any(is.na(out$sshare))
      out$lowsignal_k <- stats::setNames(is.na(out$sshare), mname)
    }
    out$b_dev <- b
  }
  out$nie_k <- out$a * out$b_dev
  out$nie <- sum(out$nie_k)
  out$nde <- total - out$nie
  out$nie_unadj_k <- out$a * b_unadj
  out$nie_unadj <- sum(out$nie_unadj_k)
  out$nde_unadj <- total - out$nie_unadj
  out <- c(out, list(
    K = K, mediators = mname,
    unid_n = unname(smp$dropped["disconnected"]),
    sing_n = unname(smp$dropped["singleton"]),
    sing_lost = unname(smp$lost_to_singletons),
    n = nrow(d), n_dropped_incomplete = sum(!cc), antic_n = n_antic,
    ntreat = sum(t1), N = sum(est),
    n_clusters = if (cluster_var %in% names(d)) length(unique(d[[cluster_var]][est])) else NA_integer_,
    est = est, call = call,
    spec = list(bpath = bpath, adjust = adjust, adjgap = adjgap, adjk = adjk,
                sigcrit = sigcrit, minsignal = minsignal, anticipation = anticipation,
                version = version, keep_singletons = keep_singletons, engine = engine,
                tol = tol, yname = yname, mname = mname, treatment = treatment,
                idname = idname, tname = tname, cluster_var = cluster_var,
                covars = covars, covars_m = covars_m, x = x, weights = weights)))
  class(out) <- "med2s_multi"
  out
}


#' @export
print.med2s_multi <- function(x, ...) {
  sp <- x$spec
  placebo <- sp$adjust == "placebo"
  say()
  say(hdr_line(paste0("Mediation, two-stage DiD, ", x$K, " mediators"), "Number of obs", fmt_n(x$N)))
  say(hdr_line(paste0("Outcome:   ", sp$yname), "Treated rows", fmt_n(x$ntreat)))
  say("Mediators: ", paste(sp$mname, collapse = " "))
  if (!is.na(x$n_clusters)) {
    say(hdr_line(paste0("Treatment: ", sp$treatment), "Clusters", fmt_n(x$n_clusters)))
  } else {
    say("Treatment: ", sp$treatment)
  }
  if (!is.null(sp$weights)) say(hdr_line("", "Weights", sp$weights))
  say(hl_top())
  say(at_cols(list(14L, "|"), list(15L, formatC("Estimate", width = 11L))))
  say(hl_mid())
  say(trow("Total", list(x$total)))
  say(trow("NIE", list(x$nie)))
  say(trow("NDE", list(x$nde)))
  say(hl_mid())
  say(formatC("Mediator", width = 12L), " |", formatC("a-path", width = 11L),
      formatC("b-path", width = 11L), formatC("NIE", width = 11L),
      if (placebo) formatC("t", width = 11L) else "")
  say(hl_mid())
  for (k in seq_len(x$K)) {
    lab <- substr(sp$mname[k], 1L, 12L)
    if (placebo) {
      say(trow(lab, list(x$a[k], x$b_dev[k], x$nie_k[k], x$sig_t[k]),
               fmt = list(fmt_g, fmt_g, fmt_g, function(v) fmt_f(v, 2L))))
    } else {
      say(trow(lab, list(x$a[k], x$b_dev[k], x$nie_k[k])))
    }
  }
  say(hl_top())
  if (placebo) {
    say("Joint placebo-adjusted b (gap ", sp$adjgap, ", k ", sp$adjk, "). Joint t = ",
        txt_f(x$sig_lam_t), ". Inference: med2s_ci.")
    sigc <- sp$sigcrit
    if (isTRUE(x$pl_n == 0)) {
      note("b-path undefined (no placebo rows left): NIE and NDE are not identified.")
    } else if (!isTRUE(x$pd)) {
      note("b-path undefined (S1 - S0 not positive definite): NIE and NDE are not identified.")
    } else if (isTRUE(x$lowsignal)) {
      note(if (!is.na(sigc)) paste0("Joint NIE not identified (joint t < ", format(sigc), ").")
           else "Joint NIE not identified (a signal share is undefined).")
    } else {
      lowk <- sp$mname[x$lowsignal_k %in% TRUE]
      if (length(lowk)) {
        note("Not identified separately (",
             if (!is.na(sigc)) paste0("t < ", format(sigc)) else "signal share undefined",
             "): ", paste(lowk, collapse = " "), ". The joint NIE is.")
      }
      if (!is.na(x$sig_G) && x$sig_G < 100 && !is.na(sigc)) {
        say("Fewer than 100 clusters: the t flags are liberal.")
      }
    }
    if (!is.na(x$pl_sing_n) && x$pl_sing_n > 0) {
      say("Placebo refit: ", x$pl_sing_n, " singleton row(s) dropped, ",
          x$pl_sing_lost, " placebo row(s) lost.")
    }
  } else {
    say("Unadjusted joint b. Inference: med2s_ci.")
    say("adjust = \"none\": b-path biased toward the mediators' ordinary variation.")
  }
  if (x$sing_n > 0) {
    say("Singletons: ", x$sing_n, " row(s) dropped, ", x$sing_lost, " treated row(s) lost.")
  }
  nu <- x$unid_n + (if (is.na(x$pl_unid_n)) 0 else x$pl_unid_n)
  if (nu > 0) note("Not identified: ", nu, " treated/placebo row(s) dropped; see ?med2s.")
  invisible(x)
}


# ---------------------------------------------------------------- bootstrap

# a fit's values in the draws layout (Stata's med2s_ci, saving() names)
multi_draw_row <- function(fit, K) {
  v <- c(total = fit$total, dev_nie = fit$nie, dev_nde = fit$nde,
         lowsignal = as.numeric(fit$lowsignal), pd = as.numeric(fit$pd))
  for (k in seq_len(K)) {
    v[paste0("a_", k)] <- fit$a[k]
    v[paste0("b_dev_", k)] <- fit$b_dev[k]
    v[paste0("dev_nie_", k)] <- fit$nie_k[k]
    v[paste0("lowsignal_", k)] <- as.numeric(fit$lowsignal_k[k])
  }
  for (j in seq_len(K)) {
    v[paste0("c1_", j)] <- if (is.null(fit$c1)) NA_real_ else fit$c1[j]
    v[paste0("c0_", j)] <- if (is.null(fit$c0)) NA_real_ else fit$c0[j]
    for (l in j:K) {
      v[paste0("S1_", j, l)] <- if (is.null(fit$S1)) NA_real_ else fit$S1[j, l]
      v[paste0("S0_", j, l)] <- if (is.null(fit$S0)) NA_real_ else fit$S0[j, l]
    }
  }
  v
}


#' Cluster bootstrap with two or more mediators
#'
#' Called by [med2s_ci()] when the point estimate is a `med2s_multi` fit.
#' The same resampler (each resampled copy of a unit its own fixed-effect
#' level, the cluster id the draw index). A replicate whose S1 - S0 is not
#' positive definite has no b: counted in `nundef` and left out of the b and
#' NIE intervals.
#' @return an object of class `med2s_ci_multi`: `point`, `summary` (rows
#'   `total`, `dev_nie`, `dev_nde`, `a_k`, `b_dev_k`, `dev_nie_k`), `draws`
#'   (Stata's draws names, plus `rc`), `B`, `level`, `nvalid`, `nfail`,
#'   `nundef`, `n_clusters`, `fail_messages`.
#' @keywords internal
med2s_ci_multi <- function(data, pe, n_bootstraps, level, seed, indices,
                           return_draws, progress) {
  sp <- pe$spec
  K <- pe$K
  cl <- sp$cluster_var
  if (!cl %in% names(data)) stop("cluster_var not found: ", cl)
  need <- c(sp$yname, sp$mname, sp$treatment, sp$idname, sp$tname,
            sp$covars, sp$covars_m, sp$x, sp$weights, cl)
  d <- data[stats::complete.cases(data[, need, drop = FALSE]), , drop = FALSE]
  gkey <- as.integer(factor(d[[cl]]))
  G <- max(gkey)
  rows_by_g <- split(seq_len(nrow(d)), gkey)
  if (is.null(indices)) {
    if (!is.null(seed)) set.seed(seed)
    indices <- replicate(n_bootstraps, sample.int(G, G, replace = TRUE), simplify = FALSE)
  }
  B <- length(indices)
  cols <- names(multi_draw_row(pe, K))
  draws <- matrix(NA_real_, nrow = B, ncol = length(cols) + 1L,
                  dimnames = list(NULL, c(cols, "rc")))
  fail_msg <- rep(NA_character_, B)
  dots <- 10L
  if (progress) {
    cat("\nBootstrap replications (", B, "; one dot per ", dots,
        ", x = a failed rep)\n", sep = "")
  }
  bad <- FALSE
  nmark <- 0L
  for (b in seq_len(B)) {
    idx <- indices[[b]]
    take <- unlist(rows_by_g[idx], use.names = FALSE)
    rep_id <- rep.int(seq_along(idx), lengths(rows_by_g[idx]))
    db <- d[take, , drop = FALSE]
    db[[sp$idname]] <- paste0(rep_id, ".", db[[sp$idname]])
    db[[cl]] <- rep_id
    fit <- tryCatch(
      med2s(db, yname = sp$yname, mname = sp$mname, treatment = sp$treatment,
            idname = sp$idname, tname = sp$tname, cluster_var = cl,
            covars = sp$covars, covars_m = sp$covars_m, x = sp$x,
            weights = sp$weights, bpath = sp$bpath, adjust = sp$adjust,
            adjgap = sp$adjgap, adjk = sp$adjk, sigcrit = sp$sigcrit,
            minsignal = sp$minsignal, anticipation = sp$anticipation,
            version = sp$version, keep_singletons = sp$keep_singletons,
            engine = sp$engine, tol = sp$tol, warn_grid = FALSE),
      error = function(e) e)
    if (inherits(fit, "error")) {
      draws[b, "rc"] <- 1
      fail_msg[b] <- conditionMessage(fit)
      bad <- TRUE
    } else {
      draws[b, cols] <- multi_draw_row(fit, K)
      draws[b, "rc"] <- 0
    }
    if (progress && (b %% dots == 0L || b == B)) {
      cat(if (bad) "x" else ".")
      bad <- FALSE
      nmark <- nmark + 1L
      if (nmark %% 50L == 0L && b < B) cat(formatC(b, width = 7L), "\n", sep = "")
    }
  }
  if (progress) cat("\n")
  plo <- (100 - round(100 * level, 8)) / 2
  phi <- 100 - plo
  stats_ci <- c("total", "dev_nie", "dev_nde",
                as.vector(outer(c("a_", "b_dev_", "dev_nie_"), seq_len(K), paste0)))
  pt <- multi_draw_row(pe, K)
  summ <- t(vapply(stats_ci, function(s) {
    v <- draws[, s]
    v <- v[is.finite(v)]
    if (!length(v)) return(c(est = unname(pt[s]), se = NA_real_, lo = NA_real_,
                             hi = NA_real_, nvalid = 0))
    many <- length(v) > 1                 # as Stata: an interval needs 2+ draws
    c(est = unname(pt[s]), se = if (many) stats::sd(v) else NA_real_,
      lo = if (many) stata_pctile(v, plo) else NA_real_,
      hi = if (many) stata_pctile(v, phi) else NA_real_, nvalid = length(v))
  }, numeric(5)))
  rc <- draws[, "rc"]
  fails <- sort(table(fail_msg[rc != 0]), decreasing = TRUE)
  out <- list(point = pe, summary = as.data.frame(summ),
              draws = if (return_draws) draws else NULL, n_clusters = G, B = B,
              level = level, nvalid = sum(is.finite(draws[, "total"])),
              nfail = sum(rc != 0),
              nundef = if (sp$adjust == "placebo") sum(rc == 0 & draws[, "pd"] %in% c(0, NA)) else 0L,
              fail_messages = stats::setNames(as.integer(fails), names(fails)))
  class(out) <- "med2s_ci_multi"
  out
}


#' @export
print.med2s_ci_multi <- function(x, ...) {
  pe <- x$point
  sp <- pe$spec
  S <- x$summary
  say()
  say(hdr_line(paste0("Mediation, cluster bootstrap, ", pe$K, " mediators"), "Number of obs", fmt_n(pe$N)))
  say(hdr_line(paste0("Outcome:   ", sp$yname), "Clusters", fmt_n(x$n_clusters)))
  say(hdr_line(paste0("Mediators: ", paste(sp$mname, collapse = " ")), "Replications", fmt_n(x$B)))
  if (!is.null(sp$weights)) {
    say(hdr_line(paste0("Treatment: ", sp$treatment), "Weights", sp$weights))
  } else {
    say("Treatment: ", sp$treatment)
  }
  say(hl_top())
  cih <- paste0("[", format(100 * x$level), "% percentile CI]")
  say(at_cols(list(14L, "|"), list(18L, "Estimate"), list(30L, "Boot SE"),
              list(37L + (22L - nchar(cih)) %/% 2L, cih), list(60L, "Valid reps")))
  say(hl_mid())
  row <- function(lab, s) {
    say(trow(lab, list(S[s, "est"], S[s, "se"], S[s, "lo"], S[s, "hi"]), n = S[s, "nvalid"]))
  }
  row("Total", "total"); row("NIE", "dev_nie"); row("NDE", "dev_nde")
  for (k in seq_len(pe$K)) {
    say(hl_mid())
    say(formatC(substr(sp$mname[k], 1L, 12L), width = -12L, flag = "-"), " |")
    row("a-path", paste0("a_", k)); row("b-path", paste0("b_dev_", k))
    row("NIE", paste0("dev_nie_", k))
  }
  say(hl_top())
  if (sp$adjust == "placebo") {
    say("Joint placebo-adjusted b (gap ", sp$adjgap, ", k ", sp$adjk, "). Joint t = ",
        txt_f(pe$sig_lam_t), ".")
    sigc <- sp$sigcrit
    if (!isTRUE(pe$pd)) {
      note("b-path undefined at the point estimate: NIE and NDE are not identified.")
    } else if (isTRUE(pe$lowsignal)) {
      note(if (!is.na(sigc)) paste0("Joint NIE not identified at the point estimate (joint t < ", format(sigc), ").")
           else "Joint NIE not identified at the point estimate (a signal share is undefined).")
    } else {
      lowk <- sp$mname[pe$lowsignal_k %in% TRUE]
      if (length(lowk)) {
        note("Not identified separately (",
             if (!is.na(sigc)) paste0("t < ", format(sigc)) else "signal share undefined",
             "): ", paste(lowk, collapse = " "), ". The joint NIE is.")
      }
    }
    if (x$nundef > 0) {
      say("b and NIE undefined (S1 - S0 not positive definite) in ", x$nundef, " of ",
          x$B, " reps; their CIs use the other ", x$B - x$nundef - x$nfail, ".")
    }
  } else {
    say("adjust = \"none\": b-path biased toward the mediators' ordinary variation.")
  }
  if (x$nfail > 0) {
    fm <- x$fail_messages
    say(x$nfail, " rep(s) failed and were dropped:",
        paste0(" ", names(fm), " x", fm, collapse = ";"), ".")
  }
  invisible(x)
}


# med2s_draws() for a med2s_ci_multi object: the draws in Stata's layout plus
# rep and the pe_* point values (with pe_sig_lam*, pe_sig_t_k, pe_sshare_k)
multi_draws <- function(ci, mediator = NULL) {
  if (is.null(ci$draws)) stop("med2s_ci was run with return_draws = FALSE")
  pe <- ci$point
  sp <- pe$spec
  K <- pe$K
  out <- as.data.frame(ci$draws)
  out$rep <- seq_len(nrow(out))
  pt <- multi_draw_row(pe, K)
  for (nm in names(pt)) out[[paste0("pe_", nm)]] <- unname(pt[nm])
  for (s in c("sig_lam", "sig_lam_se", "sig_lam_t", "sig_G")) {
    out[[paste0("pe_", s)]] <- as.numeric(pe[[s]])
  }
  for (k in seq_len(K)) {
    out[[paste0("pe_sig_t_", k)]] <- unname(pe$sig_t[k])
    out[[paste0("pe_sshare_", k)]] <- unname(pe$sshare[k])
  }
  attr(out, "level") <- 100 * ci$level
  attr(out, "mediator") <- if (is.null(mediator)) paste(sp$mname, collapse = " ") else mediator
  # the names themselves, apart from a custom label (2026-12-28 review)
  attr(out, "mediators") <- paste(sp$mname, collapse = " ")
  attr(out, "K") <- K
  attr(out, "adjust") <- sp$adjust
  if (!is.null(sp$weights)) attr(out, "weights") <- sp$weights
  out
}
