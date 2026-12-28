# med2s_diag with two or more mediators (1.1.0, 2026-12-28, branch multimed).
# med2s_diag() hands the call here when `mname` names two or more columns.
# Ported from med2s-py's med2s_multi_diag (prototype; design note section
# 18.2); Stata's _med2s_diag_multi does the same.
#   anticipation  ATT of Y once (ant_total*) and of each M_k (ant_a, ant_a_se,
#                 ant_a_z, ant_a_p: vectors named by mediator); ant_flag_y,
#                 ant_flag_k (p < .025), ant_flag = any
#   placebo       the joint adjusted b vector, NIE and joint t per window:
#                 data frame gap k N t_lam nie b_1 .. b_K
#   trend         unit-trend test per mediator (trend_m_* vectors), Y's once
#                 (trend_y_*); trend_flag_k (p < .05), trend_flag = any.
#                 Joint growth per mediator: a_k's event-time slope against
#                 the slope of the JOINT NDE, total - sum_j b_j a_j, whose SE
#                 carries the joint b's sampling error through its influence
#                 psi_b = (S1 - S0)^-1 [w (r (r_y - r'b) - m)] / df on treated
#                 rows, minus the same on placebo rows. growth_flag_k when both
#                 p < .05; growth_flag = any.
#   clusters      as for one mediator


#' med2s_diag with two or more mediators
#'
#' Called by [med2s_diag()] when `mname` has length 2 or more. Same
#' arguments.
#' @return an object of class `med2s_diag_multi`: scalars for Y and the joint
#'   values, vectors named by mediator for the per-mediator values, and
#'   `placebo` (a data frame).
#' @keywords internal
med2s_diag_multi <- function(data, yname, mname, treatment, idname, tname, cluster_var,
                             tests, covars, covars_m, x, anticipation, adjgap, adjk,
                             gap, k, antk, minsupp, sigcrit, keep_singletons, engine,
                             tol, weights) {
  K <- length(mname)
  if (K > 9L || anyDuplicated(mname) || yname %in% mname) {
    stop("mname: at most 9 distinct mediators, none of them the outcome")
  }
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
  unit0 <- as.integer(factor(d0[[idname]]))
  time0 <- as.integer(factor(d0[[tname]]))
  drop_a <- antic_rows(tr0, unit0, time0, rep(TRUE, nrow(d0)), as.integer(anticipation))
  d <- d0[!drop_a, , drop = FALSE]
  w <- if (is.null(w0)) NULL else w0[!drop_a]
  y <- as.numeric(d[[yname]])
  M <- vapply(mname, function(v) as.numeric(d[[v]]), numeric(nrow(d)))
  M <- matrix(M, nrow = nrow(d), dimnames = list(NULL, mname))
  tr <- as.logical(d[[treatment]])
  unit <- as.integer(factor(d[[idname]]))
  time <- as.integer(factor(d[[tname]]))
  tval <- as.numeric(d[[tname]])
  cl <- as.integer(factor(d[[cluster_var]]))
  cvY <- if (is.null(covars))   NULL else d[, covars,   drop = FALSE]
  cvM <- if (is.null(covars_m)) NULL else d[, covars_m, drop = FALSE]
  xs  <- if (is.null(x))        NULL else d[, x,        drop = FALSE]
  fs_args <- list(keep_singletons = keep_singletons, engine = engine, tol = tol, w = w)
  nm0 <- function(v = NA_real_) stats::setNames(rep(v, K), mname)

  out <- list(anticipation = as.integer(anticipation), antic_n = sum(drop_a),
              N = nrow(d), n_clusters = length(unique(cl)),
              n_units = length(unique(unit)), K = K)
  mopts <- list(yname = yname, mname = mname, treatment = treatment,
                idname = idname, tname = tname, cluster_var = cluster_var,
                covars = covars, covars_m = covars_m, x = x,
                anticipation = anticipation, sigcrit = sigcrit,
                keep_singletons = keep_singletons, engine = engine, tol = tol,
                warn_grid = FALSE, weights = weights)

  # ---- anticipation: Y once, each mediator ----
  if ("anticipation" %in% tests) {
    dp <- pseudo_treat(tr, unit, time, rep(TRUE, length(tr)),
                       gap = as.integer(anticipation), k = as.integer(antk))
    ant_n <- sum(dp & !tr)
    if (ant_n == 0L) stop("anticipation check: no pre-adoption rows at gap 0, k ", antk)
    sub <- !tr
    fa <- fs_args
    if (!is.null(w)) fa$w <- w[sub]
    att <- function(yy, cv) {
      a <- diag_att(yy[sub], unit[sub], time[sub], dp[sub], cl[sub],
                    if (is.null(cv)) NULL else cv[sub, , drop = FALSE], fa)
      z <- a$b / a$se
      c(b = a$b, se = a$se, z = z, p = 2 * stats::pnorm(-abs(z)))
    }
    ay <- att(y, cvY)
    out$ant_total <- unname(ay["b"]); out$ant_total_se <- unname(ay["se"])
    out$ant_total_z <- unname(ay["z"]); out$ant_total_p <- unname(ay["p"])
    am <- vapply(seq_len(K), function(j) att(M[, j], cvM), numeric(4))
    out$ant_a    <- stats::setNames(am["b", ], mname)
    out$ant_a_se <- stats::setNames(am["se", ], mname)
    out$ant_a_z  <- stats::setNames(am["z", ], mname)
    out$ant_a_p  <- stats::setNames(am["p", ], mname)
    out$ant_flag_y <- as.integer(out$ant_total_p < 0.025)
    out$ant_flag_k <- stats::setNames(as.integer(out$ant_a_p < 0.025), mname)
    out$ant_flag <- as.integer(out$ant_flag_y == 1 || any(out$ant_flag_k == 1))
    out$ant_n <- ant_n
    out$ant_k <- as.integer(antk)
  }

  # ---- placebo grid of the joint b ----
  if ("placebo" %in% tests) {
    rows <- list()
    for (g in gap) for (kk in k) {
      r <- tryCatch(do.call(med2s, c(list(data = d0, adjust = "placebo",
                                          adjgap = as.integer(g), adjk = as.integer(kk)), mopts)),
                    error = function(e) NULL)
      rows[[length(rows) + 1L]] <- if (is.null(r)) c(g, kk, 0, NA, NA, rep(NA_real_, K))
                                   else c(g, kk, r$pl_n, r$sig_lam_t, r$nie, unname(r$b_dev))
    }
    pg <- as.data.frame(do.call(rbind, rows))
    names(pg) <- c("gap", "k", "N", "t_lam", "nie", paste0("b_", seq_len(K)))
    if (all(pg$N == 0)) stop("placebo grid: every (gap, k) window failed")
    out$placebo <- pg
    out$adjgap <- as.integer(adjgap); out$adjk <- as.integer(adjk)
  }

  # ---- unit trends per mediator; joint growth against the joint NDE ----
  if ("trend" %in% tests) {
    smp <- med2s_sample(unit, time, in_fit = !tr, keep_singletons = keep_singletons)
    uY <- med2s_firststage(y, unit, time, !tr, covars = cvY, engine = engine,
                           tol = tol, sample = smp, w = w)$u
    UM <- M
    for (j in seq_len(K)) {
      UM[, j] <- med2s_firststage(M[, j], unit, time, !tr, covars = cvM, engine = engine,
                                  tol = tol, sample = smp, w = w)$u
    }
    est <- !is.na(uY) & stats::complete.cases(UM)
    trrows <- est & tr; urows <- est & !tr
    vecs <- c("trend_m_share", "trend_m_f", "trend_m_p", "trend_m_t", "trend_m_q",
              "trend_m_dfr", "trend_corr", "trend_slope", "trend_ref_k", "trend_G_k")
    for (v in vecs) out[[v]] <- nm0()
    for (j in seq_len(K)) {
      tt <- diag_trend(uY, UM[, j], tval, unit, cl, urows, w = w)
      if (j == 1L) {
        for (s in c("trend_y_share", "trend_y_f", "trend_y_p", "trend_y_t",
                    "trend_nunits", "trend_ref", "trend_G")) out[[s]] <- tt[[s]]
      }
      for (s in c("trend_m_share", "trend_m_f", "trend_m_p", "trend_m_t", "trend_m_q",
                  "trend_m_dfr", "trend_corr", "trend_slope")) out[[s]][j] <- tt[[s]]
      out$trend_ref_k[j] <- tt$trend_ref
      out$trend_G_k[j] <- tt$trend_G
    }
    out$trend_flag_k <- stats::setNames(as.integer(!is.na(out$trend_m_p) & out$trend_m_p < 0.05), mname)
    out$trend_flag <- as.integer(any(out$trend_flag_k == 1))
    b <- unname(do.call(med2s, c(list(data = d0, adjust = "placebo", adjgap = adjgap,
                                      adjk = adjk), mopts))$b_dev)
    out <- c(out, diag_growth_multi(y, M, uY, UM, tr, unit, time, cl, est, trrows, urows,
                                    b, minsupp, cvY, cvM, xs, adjgap, adjk, anticipation,
                                    fs_args, mname))
  }

  if ("clusters" %in% tests) {
    if (is.null(w)) {
      ns <- tabulate(cl)
      ns <- ns[ns > 0]
      hhi <- sum((ns / length(cl))^2)
    } else {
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
  class(out) <- "med2s_diag_multi"
  out
}


#' Joint-growth test per mediator against the joint NDE
#' @keywords internal
diag_growth_multi <- function(y, M, uY, UM, tr, unit, time, cl, est, trrows, urows, b,
                              minsupp, cvY, cvM, xs, adjgap, adjk, anticipation,
                              fs_args, mname) {
  K <- ncol(UM)
  nanK <- stats::setNames(rep(NA_real_, K), mname)
  out <- list(growth_ne = NA_real_, growth_nde_slope = NA_real_, growth_nde_rate = NA_real_,
              growth_nde_mean = NA_real_, growth_nde_se = NA_real_, growth_nde_z = NA_real_,
              growth_nde_p = NA_real_, growth_nde_se_fixed = NA_real_, growth_G = NA_real_,
              growth_esdiff = NA_real_, growth_bdiff = NA_real_, growth_flag = NA_real_,
              growth_a_slope = nanK, growth_a_rate = nanK, growth_a_mean = nanK,
              growth_a_se = nanK, growth_a_z = nanK, growth_a_p = nanK,
              growth_flag_k = nanK, growth_dir = nanK, growth_b_se = nanK,
              growth_nde_bcov = nanK)
  reldif <- function(a, bb) abs(a - bb) / (abs(bb) + 1)
  slope <- function(xx, yy) { xc <- xx - mean(xx); sum(xc * (yy - mean(yy))) / sum(xc^2) }
  aix <- rep(NA_real_, max(unit))
  ag <- tapply(time[tr], unit[tr], min)
  aix[as.integer(names(ag))] <- ag
  et <- time - aix[unit]
  w <- fs_args$w
  wmean <- function(v, rows) if (is.null(w)) mean(v[rows]) else sum(w[rows] * v[rows]) / sum(w[rows])
  uMbar0 <- vapply(seq_len(K), function(j) wmean(UM[, j], urows), 0)
  uYbar0 <- wmean(uY, urows)
  base <- trrows & !is.na(et) & et >= 0
  ne_tab <- table(et[base])
  n0 <- if ("0" %in% names(ne_tab)) as.numeric(ne_tab[["0"]]) else NA_real_
  if (!(is.finite(n0) && n0 > 0 && all(is.finite(b)))) return(out)
  ok_lev <- as.numeric(names(ne_tab)[ne_tab >= minsupp * n0])
  keep <- base & et %in% ok_lev
  levs <- sort(unique(et[keep]))
  out$growth_ne <- length(levs)
  if (length(levs) < 3) return(out)
  etk <- rep(NA_real_, length(y))
  etk[keep] <- et[keep]
  t_e <- vapply(levs, function(e) wmean(uY, keep & et == e), 0)
  aa <- vapply(seq_len(K), function(j)
    vapply(levs, function(e) wmean(UM[, j], keep & et == e), 0) - uMbar0[j],
    numeric(length(levs)))
  aa <- matrix(aa, nrow = length(levs))
  nde <- (t_e - uYbar0) - as.vector(aa %*% b)
  out$growth_nde_mean <- mean(nde)
  out$growth_nde_slope <- slope(levs, nde)
  if (abs(out$growth_nde_mean) > 1e-8) out$growth_nde_rate <- out$growth_nde_slope / abs(out$growth_nde_mean)
  for (j in seq_len(K)) {
    out$growth_a_mean[j] <- mean(aa[, j])
    out$growth_a_slope[j] <- slope(levs, aa[, j])
    if (abs(out$growth_a_mean[j]) > 1e-8) out$growth_a_rate[j] <- out$growth_a_slope[j] / abs(out$growth_a_mean[j])
  }

  # influence of the joint adjusted b
  psib <- matrix(0, length(y), K)
  dp <- pseudo_treat(tr, unit, time, rep(TRUE, length(tr)),
                     gap = as.integer(adjgap + anticipation), k = as.integer(adjk))
  sub <- !tr
  u_s <- as.integer(factor(unit[sub])); t_s <- as.integer(factor(time[sub]))
  w_s <- if (is.null(w)) NULL else w[sub]
  smp_p <- med2s_sample(u_s, t_s, in_fit = !dp[sub], keep_singletons = fs_args$keep_singletons)
  uYp <- med2s_firststage(y[sub], u_s, t_s, !dp[sub],
                          covars = if (is.null(cvY)) NULL else cvY[sub, , drop = FALSE],
                          engine = fs_args$engine, tol = fs_args$tol, sample = smp_p, w = w_s)$u
  UMp <- M[sub, , drop = FALSE]
  for (j in seq_len(K)) {
    UMp[, j] <- med2s_firststage(M[sub, j], u_s, t_s, !dp[sub],
                                 covars = if (is.null(cvM)) NULL else cvM[sub, , drop = FALSE],
                                 engine = fs_args$engine, tol = fs_args$tol, sample = smp_p,
                                 w = w_s)$u
  }
  pl_s <- !is.na(uYp) & stats::complete.cases(UMp) & dp[sub]
  m1 <- within_mmoments(uY, UM, unit, trrows, xs, w)
  m0 <- within_mmoments(uYp, UMp, u_s, pl_s, if (is.null(xs)) NULL else xs[sub, , drop = FALSE], w_s)
  b_rep <- rep(NA_real_, K)
  if (m1$ok && m0$ok) {
    Dm <- m1$S - m0$S
    if (min(eigen((Dm + t(Dm)) / 2, symmetric = TRUE, only.values = TRUE)$values) > 0) {
      b_rep <- as.vector(solve(Dm, m1$c - m0$c))
      Dinv <- solve(Dm)
      cen <- function(mm) {
        z <- mm$R * as.vector(mm$ry - mm$R %*% b_rep)
        mm$w * sweep(z, 2L, colSums(mm$w * z) / sum(mm$w))
      }
      psib[which(m1$rows), ] <- (cen(m1) %*% Dinv) / m1$df
      psib[which(sub)[which(m0$rows)], ] <- -(cen(m0) %*% Dinv) / m0$df
    }
  }
  out$growth_bdiff <- max(reldif(b_rep, b))

  # event-study scores on the estimation rows (one per variable)
  lev <- sort(unique(etk[est & !is.na(etk)]))
  if (length(lev) < 3) return(out)
  X2 <- vapply(lev, function(L) as.numeric(est & !is.na(etk) & etk == L), numeric(length(y)))
  X2 <- matrix(X2, nrow = length(y))
  r <- which(est)
  wr <- if (is.null(w)) rep(1, length(r)) else w[r]
  X2w <- X2[r, , drop = FALSE] * wr
  bread <- solve(crossprod(X2[r, , drop = FALSE], X2w))
  fit <- est & !tr
  by <- bread %*% crossprod(X2w, uY[r])
  u2y <- ifelse(est, uY - as.vector(X2 %*% by), 0)
  AY <- diag_scores(X2, u2y, ifelse(fit, uY, 0), est, fit, cl, unit, time, cvY, fs_args)
  gs <- sort(unique(cl[est]))
  wv <- lev - mean(lev); wv <- wv / sum(wv^2)
  bw <- as.vector(bread %*% wv)
  sn <- sum(wv * by)
  AN <- AY
  sa <- rep(NA_real_, K)
  PB <- matrix(0, length(gs), K)
  for (j in seq_len(K)) {
    bm <- bread %*% crossprod(X2w, UM[r, j])
    u2m <- ifelse(est, UM[, j] - as.vector(X2 %*% bm), 0)
    AM <- diag_scores(X2, u2m, ifelse(fit, UM[, j], 0), est, fit, cl, unit, time, cvM, fs_args)
    AN <- AN - b[j] * AM
    sa[j] <- sum(wv * bm)
    sn <- sn - b[j] * sa[j]
    pb <- as.vector(tapply(psib[r, j], factor(cl[r], levels = gs), sum))
    pb[is.na(pb)] <- 0
    PB[, j] <- pb
    ga <- as.vector(AM %*% bw)
    out$growth_a_se[j] <- sqrt(sum(ga^2))
    out$growth_b_se[j] <- sqrt(sum(pb^2))
  }
  gnf <- as.vector(AN %*% bw)
  gn <- gnf - as.vector(PB %*% sa)
  out$growth_nde_se <- sqrt(sum(gn^2))
  out$growth_nde_se_fixed <- sqrt(sum(gnf^2))
  out$growth_G <- length(gs)
  for (j in seq_len(K)) out$growth_nde_bcov[j] <- sum(gnf * PB[, j])
  if (out$growth_nde_se > 0) {
    out$growth_nde_z <- sn / out$growth_nde_se
    out$growth_nde_p <- 2 * stats::pnorm(-abs(out$growth_nde_z))
  }
  esd <- reldif(sn, out$growth_nde_slope)
  flags <- integer(0)
  for (j in seq_len(K)) {
    if (out$growth_a_se[j] > 0 && out$growth_nde_se > 0) {
      out$growth_a_z[j] <- sa[j] / out$growth_a_se[j]
      out$growth_a_p[j] <- 2 * stats::pnorm(-abs(out$growth_a_z[j]))
      out$growth_flag_k[j] <- as.integer(out$growth_a_p[j] < 0.05 && out$growth_nde_p < 0.05)
      out$growth_dir[j] <- sign(sa[j] * sn)
      flags <- c(flags, out$growth_flag_k[j])
    }
    esd <- c(esd, reldif(sa[j], out$growth_a_slope[j]))
  }
  if (length(flags)) out$growth_flag <- as.integer(any(flags == 1))
  out$growth_esdiff <- max(esd)
  out
}


#' @export
print.med2s_diag_multi <- function(x, ...) {
  K <- x$K
  mn <- x$mname
  lab <- function(j) substr(mn[j], 1L, 12L)
  say()
  say(hdr_line(paste0("med2s diagnostics, ", K, " mediators"), "Number of obs", fmt_n(x$N)))
  say(hdr_line(paste0("Outcome:   ", x$yname), "Clusters", fmt_n(x$n_clusters)))
  say(hdr_line(paste0("Mediators: ", paste(mn, collapse = " ")), "Units", fmt_n(x$n_units)))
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
    for (j in seq_len(K)) {
      say(trow(lab(j), list(x$ant_a[j], x$ant_a_se[j], x$ant_a_z[j], x$ant_a_p[j]), fm))
    }
    say(hl_top())
    if (isTRUE(x$ant_flag == 1)) say("Pre-adoption shift (p < .025): raise anticipation.")
    else say("No shift detected (flag: p < .025); low power: set anticipation generously.")
  }
  if (!is.null(x$placebo)) {
    P <- x$placebo
    nb <- min(K, 3L)
    say()
    say("Placebo grid: the joint b should be stable across windows")
    say(hl_top())
    say(formatC("gap", width = 5L), formatC("k", width = 5L), "   |",
        formatC("N", width = 11L), formatC("joint t", width = 11L), formatC("NIE", width = 11L),
        paste0(formatC(paste("b", substr(mn[seq_len(nb)], 1L, 8L)), width = 11L), collapse = ""))
    say(hl_mid())
    for (i in seq_len(nrow(P))) {
      star <- if (!is.null(x$adjgap) && P$gap[i] == x$adjgap && P$k[i] == x$adjk) "*" else ""
      bs <- paste0("  ", vapply(seq_len(nb), function(j) fmt_g(P[[paste0("b_", j)]][i]), ""),
                   collapse = "")
      say(sprintf("%5.0f%5.0f", P$gap[i], P$k[i]), formatC(star, width = -2L, flag = "-"),
          " |", fmt_n(P$N[i], 11L), "  ", f2(P$t_lam[i]), "  ", fmt_g(P$nie[i]), bs)
    }
    say(hl_top())
    say(if (K > 3) paste0("* headline window. b of mediators 4-", K, ": the placebo data frame.")
        else "* headline window.")
  }
  if ("trend" %in% x$tests) {
    say()
    say("Unit trends in untreated residuals (", if (isTRUE(x$trend_ref == 1)) "t, clustered" else "F", ")")
    say(hl_top())
    say(at_cols(list(14L, "|"), list(25L, "F"), list(35L, "t"), list(42L, "P-value")))
    say(hl_mid())
    fm <- list(f2, f2, f3)
    for (j in seq_len(K)) say(trow(lab(j), list(x$trend_m_f[j], x$trend_m_t[j], x$trend_m_p[j]), fm))
    say(trow("Y", list(x$trend_y_f, x$trend_y_t, x$trend_y_p), fm))
    say(hl_top())
    if (isTRUE(x$trend_flag == 1)) {
      note("Unit trends (p < .05) in: ", paste(mn[x$trend_flag_k == 1], collapse = " "),
           ". Report as a limitation.")
    } else {
      say("No unit trends in the mediators (flag: p < .05).")
    }
    say()
    say("Joint growth over ", if (is.na(x$growth_ne)) "." else x$growth_ne,
        " event times, against the joint NDE")
    say(hl_top())
    say(at_cols(list(14L, "|"), list(21L, "Slope"), list(30L, "Std err"), list(42L, "P>|z|")))
    say(hl_mid())
    fm <- list(fmt_g, fmt_g, f3)
    for (j in seq_len(K)) {
      say(trow(paste("a", substr(mn[j], 1L, 10L)),
               list(x$growth_a_slope[j], x$growth_a_se[j], x$growth_a_p[j]), fm))
    }
    say(trow("direct", list(x$growth_nde_slope, x$growth_nde_se, x$growth_nde_p), fm))
    say(hl_top())
    if (isTRUE(x$growth_flag == 1)) {
      say("Joint growth (both p < .05) with: ", paste(mn[x$growth_flag_k %in% 1], collapse = " "),
          ". Report as a limitation.")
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
    if (isTRUE(x$cl_nested == 0)) say("Units are not nested in clusters: some unit is in more than one.")
  }
  invisible(x)
}
