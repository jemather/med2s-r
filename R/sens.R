#' Bootstrap draws in the shared (Stata) layout
#'
#' One row per replicate with the columns of Stata's `med2s_ci, saving()`
#' file (`total`, `a`, `dev_nie`, `dev_nde`, `mom_c1`, ...), a `rep` counter,
#' and constant `pe_*` columns holding the point estimates. The same layout is
#' read and written by the Python package, so draws can be passed between the
#' three implementations.
#'
#' @param ci a `med2s_ci` object (with `return_draws = TRUE`).
#' @param mediator label stored with the draws; defaults to the mediator name.
#' @return a data frame, with attributes `level` (in percent), `mediator`
#'   and `adjust`.
#' @export
med2s_draws <- function(ci, mediator = NULL) {
  if (is.null(ci$draws)) stop("med2s_ci was run with return_draws = FALSE")
  pe <- ci$point
  sp <- pe$spec
  map <- c(total = "total", a = "a", b_dev = "b_dev", dev_nde = "nde", dev_nie = "nie")
  if (sp$adjust == "placebo") {
    map <- c(map, b_dev_unadj = "b_dev_unadj", dev_nie_unadj = "nie_unadj", sshare = "sshare")
  }
  if (sp$version %in% c("levels", "both")) {
    map <- c(map, b_lev = "b_lev", lev_nde = "lev_nde", lev_nie = "lev_nie")
  }
  moms <- if (sp$adjust == "placebo") c("mom_c1", "mom_v1", "mom_c0", "mom_v0") else character()
  dr <- as.data.frame(ci$draws)
  out <- data.frame(lapply(map, function(r) dr[[r]]), check.names = FALSE)
  for (mm in moms) out[[mm]] <- dr[[mm]]
  out$rep <- seq_len(nrow(out))
  for (nm in names(map)) out[[paste0("pe_", nm)]] <- as.numeric(pe[[map[[nm]]]])
  for (mm in moms) out[[paste0("pe_", mm)]] <- as.numeric(pe[[mm]])
  if (sp$adjust == "placebo") {
    out$pe_lowsignal <- as.numeric(isTRUE(pe$lowsignal))
    for (s in c("sig_d", "sig_se", "sig_t", "sig_G")) out[[paste0("pe_", s)]] <- as.numeric(pe[[s]])
  }
  attr(out, "level") <- 100 * ci$level
  attr(out, "mediator") <- if (is.null(mediator)) sp$mname else mediator
  attr(out, "adjust") <- sp$adjust
  if (!is.null(sp$weights)) attr(out, "weights") <- sp$weights
  out
}


#' Save bootstrap draws to CSV in the shared layout
#'
#' Writes [med2s_draws()] with the level, mediator and adjustment in
#' `meta_level`, `meta_mediator` and `meta_adjust` columns. Python's
#' `Med2sCI.save_draws()` writes the same format.
#' @param ci a `med2s_ci` object.
#' @param file path of the CSV to write.
#' @param mediator optional label.
#' @export
med2s_save_draws <- function(ci, file, mediator = NULL) {
  d <- med2s_draws(ci, mediator)
  d$meta_level <- attr(d, "level")
  d$meta_mediator <- attr(d, "mediator")
  d$meta_adjust <- attr(d, "adjust")
  if (!is.null(attr(d, "weights"))) d$meta_weights <- attr(d, "weights")
  # 17 significant digits, so the file reloads to exactly the same doubles
  # (write.csv's default of 15 does not)
  for (nm in names(d)) {
    if (is.double(d[[nm]])) d[[nm]] <- ifelse(is.na(d[[nm]]), NA, sprintf("%.17g", d[[nm]]))
  }
  utils::write.csv(d, file, row.names = FALSE, na = "NA")
  invisible(file)
}


# draws table and metadata from a med2s_ci object, a data frame or a CSV path
load_draws <- function(draws) {
  if (inherits(draws, "med2s_ci")) draws <- med2s_draws(draws)
  if (is.character(draws)) {
    d <- utils::read.csv(draws, stringsAsFactors = FALSE)
    for (k in c("level", "mediator", "adjust", "weights")) {
      mk <- paste0("meta_", k)
      if (mk %in% names(d)) attr(d, k) <- d[[mk]][1]
    }
    draws <- d
  }
  if (!is.data.frame(draws)) stop("draws must be a med2s_ci object, a data frame or a path")
  draws
}

# Stata's _pctile (default definition) = R's quantile type 2
stata_pctile <- function(v, p) {
  v <- v[is.finite(v)]
  if (!length(v)) return(NA_real_)
  unname(stats::quantile(v, p / 100, type = 2))
}

sens_eval <- function(d, s, p, dc, dv, lo, hi) {
  den <- d$mom_v1 - d$mom_v0 - p * dv
  bS <- (d$mom_c1 - d$mom_c0 - s * dc) / den
  ok <- is.finite(d$mom_c1) & is.finite(d$mom_v1) & is.finite(d$mom_c0) &
    is.finite(d$mom_v0) & is.finite(d$a) & is.finite(d$total) &
    d$mom_v1 > 0 & den > 0
  ok[is.na(ok)] <- FALSE
  bS[!ok] <- NA_real_
  nie <- d$a * bS
  nde <- d$total - nie
  nv <- sum(is.finite(nie))
  out <- list(nv = nv, nie_lo = NA_real_, nie_hi = NA_real_, nde_lo = NA_real_,
              nde_hi = NA_real_, inc0 = NA_real_)
  if (nv > 1) {
    out$nie_lo <- stata_pctile(nie, lo); out$nie_hi <- stata_pctile(nie, hi)
    out$nde_lo <- stata_pctile(nde, lo); out$nde_hi <- stata_pctile(nde, hi)
    out$inc0 <- as.numeric(out$nie_lo <= 0 && out$nie_hi >= 0)
  }
  out
}


#' Sensitivity to treatment-induced mediator-outcome confounding
#'
#' The R counterpart of Stata's `med2s_sens`. Works from bootstrap draws; nothing
#' is refit. `share` is the part of the treatment-induced M-Y covariance
#' attributed to confounding created by treatment; `pi` is that confounder's
#' share of the treatment-induced mediator variance (0, the default, is exact
#' if the mediator is causal and conservative if it is partly a proxy). The
#' breakdown share is the smallest share at which the NIE interval includes 0.
#'
#' @param draws a `med2s_ci` object, a data frame in the [med2s_draws()]
#'   layout, or the path of a CSV in that layout (written by
#'   [med2s_save_draws()], by the Python package, or exported from a Stata
#'   draws file).
#' @param share,pi numeric grids.
#' @param level confidence level as a proportion; defaults to the level the
#'   draws were made at, else 0.95.
#' @param tolerance bisection tolerance for the breakdown share.
#' @param nobreakdown skip the breakdown share.
#' @param force compute the breakdown share even when the point estimate is
#'   flagged low-signal.
#' @return an object of class `med2s_sens`: `table` (the grid), `breakdown`,
#'   `breakdown_share` and the point-estimate scalars.
#' @export
med2s_sens <- function(draws, share = seq(0, 1, by = 0.1), pi = 0, level = NULL,
                       tolerance = 0.0005, nobreakdown = FALSE, force = FALSE) {
  d <- load_draws(draws)
  need <- c("a", "total", "mom_c1", "mom_v1", "mom_c0", "mom_v0", "pe_a", "pe_total",
            "pe_mom_c1", "pe_mom_v1", "pe_mom_c0", "pe_mom_v0")
  miss <- setdiff(need, names(d))
  if (length(miss)) stop("med2s_sens: draws have no column(s) ", paste(miss, collapse = ", "),
                         " (need med2s_ci draws with adjust = \"placebo\")")
  adj <- attr(d, "adjust")
  if (!is.null(adj) && adj != "placebo") stop("med2s_sens: draws were not made with adjust = \"placebo\"")
  if (any(pi < 0 | pi >= 1)) stop("pi must be in [0, 1)")
  lev <- if (!is.null(level)) 100 * level else if (!is.null(attr(d, "level"))) as.numeric(attr(d, "level")) else 95
  lo <- (100 - lev) / 2; hi <- 100 - lo
  dc <- d$pe_mom_c1[1] - d$pe_mom_c0[1]
  dv <- d$pe_mom_v1[1] - d$pe_mom_v0[1]
  if (!is.finite(dc) || !is.finite(dv) || !(dv > 0)) {
    stop("med2s_sens: the point-estimate adjusted b-path is undefined (v1 <= v0)")
  }
  bpe <- dc / dv; ape <- d$pe_a[1]; tpe <- d$pe_total[1]
  sshare <- 1 - d$pe_mom_v0[1] / d$pe_mom_v1[1]
  lowsig <- as.integer("pe_lowsignal" %in% names(d) && isTRUE(d$pe_lowsignal[1] == 1))

  rows <- list()
  for (p in pi) for (s in share) {
    e <- sens_eval(d, s, p, dc, dv, lo, hi)
    b_pt <- bpe * (1 - s) / (1 - p)
    nie_pt <- ape * b_pt
    rows[[length(rows) + 1L]] <- c(s, p, b_pt, nie_pt, e$nie_lo, e$nie_hi, tpe - nie_pt,
                                   e$nde_lo, e$nde_hi, e$nv, e$inc0)
  }
  SM <- as.data.frame(do.call(rbind, rows))
  names(SM) <- c("share", "pi", "b_S", "nie", "nie_lo", "nie_hi", "nde", "nde_lo",
                 "nde_hi", "nvalid", "ci_has0")

  out <- list(table = SM, breakdown = NULL, breakdown_share = NA_real_,
              b_pe = bpe, a_pe = ape, nie_pe = ape * bpe, total_pe = tpe, dc_pe = dc,
              dv_pe = dv, sshare_pe = sshare, level = lev, lowsignal = lowsig,
              weights = attr(d, "weights"))
  dobd <- !nobreakdown && (!lowsig || force)
  if (!nobreakdown && !dobd) {
    out$breakdown <- data.frame(pi = pi, share = NA_real_, nonmonotone = 0)
  }
  if (dobd) {
    bds <- lapply(pi, function(p) {
      bd <- NA_real_
      e0 <- sens_eval(d, 0, p, dc, dv, lo, hi)
      if (is.finite(e0$inc0)) {
        if (e0$inc0 == 1) {
          bd <- 0
        } else if (isTRUE(sens_eval(d, 1, p, dc, dv, lo, hi)$inc0 == 1)) {
          a0 <- 0; a1 <- 1
          while (a1 - a0 > tolerance) {
            mid <- (a0 + a1) / 2
            if (isTRUE(sens_eval(d, mid, p, dc, dv, lo, hi)$inc0 == 1)) a1 <- mid else a0 <- mid
          }
          bd <- a1
        }
      }
      nonmono <- 0
      if (is.finite(bd)) {
        g <- SM[abs(SM$pi - p) < 1e-12 & !is.na(SM$ci_has0), ]
        if (any(g$share >= 0 & g$share < bd - tolerance & g$ci_has0 == 1)) nonmono <- 1
        if (any(g$share > bd + tolerance & g$ci_has0 == 0)) nonmono <- 1
      }
      c(p, bd, nonmono)
    })
    out$breakdown <- as.data.frame(do.call(rbind, bds))
    names(out$breakdown) <- c("pi", "share", "nonmonotone")
    out$breakdown_share <- out$breakdown$share[1]
  }
  class(out) <- "med2s_sens"
  out
}


#' Results table across mediators
#'
#' The R counterpart of Stata's `med2s_report`: total, NIE and NDE with
#' percentile intervals, t_d, the signal share and the breakdown share, one
#' row per mediator. A mediator flagged low-signal is reported as not
#' identified unless `force = TRUE`.
#'
#' @param draws_list a list of draws (each anything [med2s_sens()] accepts).
#' @param labels optional mediator labels.
#' @param pi the pi at which the breakdown share is computed.
#' @param level confidence level as a proportion; defaults to the draws' level.
#' @param export optional path: write the table as CSV.
#' @param force report flagged mediators too.
#' @return a data frame.
#' @export
med2s_report <- function(draws_list, labels = NULL, pi = 0, level = NULL,
                         export = NULL, force = FALSE) {
  if (inherits(draws_list, "med2s_ci") || is.data.frame(draws_list) || is.character(draws_list) && length(draws_list) == 1) {
    draws_list <- list(draws_list)
  }
  if (!is.null(labels) && length(labels) != length(draws_list)) {
    stop(length(labels), " labels for ", length(draws_list), " draws")
  }
  rows <- list(); labs <- character(); lev1 <- NULL
  for (i in seq_along(draws_list)) {
    d <- load_draws(draws_list[[i]])
    need <- c("total", "dev_nie", "dev_nde", "pe_total", "pe_dev_nie", "pe_dev_nde", "pe_mom_c1")
    miss <- setdiff(need, names(d))
    if (length(miss)) stop("med2s_report: draws ", i, " have no column(s) ", paste(miss, collapse = ", "))
    lab <- if (!is.null(labels)) labels[i] else if (!is.null(attr(d, "mediator"))) attr(d, "mediator") else paste("mediator", i)
    lv <- if (!is.null(level)) 100 * level else if (!is.null(attr(d, "level"))) as.numeric(attr(d, "level")) else 95
    if (is.null(lev1)) lev1 <- lv else if (lv != lev1) stop("draws use different CI levels; set level")
    plo <- (100 - lv) / 2; phi <- 100 - plo
    ls <- "pe_lowsignal" %in% names(d) && isTRUE(d$pe_lowsignal[1] == 1)
    ssh <- if ("pe_sshare" %in% names(d)) d$pe_sshare[1] else NA_real_
    tdv <- if ("pe_sig_t" %in% names(d)) d$pe_sig_t[1] else NA_real_
    ident <- as.integer(!ls && is.finite(d$pe_dev_nie[1]))
    q3 <- function(q) {
      v <- d[[q]]
      ok <- sum(is.finite(v)) > 1
      c(d[[paste0("pe_", q)]][1], if (ok) stata_pctile(v, plo) else NA_real_,
        if (ok) stata_pctile(v, phi) else NA_real_)
    }
    tot <- q3("total"); nie <- q3("dev_nie"); nde <- q3("dev_nde")
    bd <- NA_real_
    if (ident == 1 || force) {
      bd <- med2s_sens(d, share = 0, pi = pi, level = lv / 100, force = force)$breakdown_share
    }
    if (ident == 0 && !force) { nie <- rep(NA_real_, 3); nde <- rep(NA_real_, 3) }
    rows[[i]] <- c(tot, nie, nde, ssh, bd, ident, tdv)
    labs[i] <- lab
  }
  T <- as.data.frame(do.call(rbind, rows))
  names(T) <- c("total", "total_lo", "total_hi", "nie", "nie_lo", "nie_hi", "nde",
                "nde_lo", "nde_hi", "sshare", "breakdown", "identified", "t_d")
  rownames(T) <- make.unique(labs)
  attr(T, "level") <- lev1; attr(T, "pi") <- pi
  if (!is.null(export)) {
    fmt <- function(a, b, c) sprintf("%.3f [%.3f, %.3f]", a, b, c)
    ex <- data.frame(mediator = labs,
                     total_ci = fmt(T$total, T$total_lo, T$total_hi),
                     nie_ci = ifelse(T$identified == 1 | force, fmt(T$nie, T$nie_lo, T$nie_hi), "not identified"),
                     nde_ci = ifelse(T$identified == 1 | force, fmt(T$nde, T$nde_lo, T$nde_hi), "--"),
                     t_d = T$t_d, signal = T$sshare, breakdown = T$breakdown)
    ex <- cbind(ex, T[, c("total", "total_lo", "total_hi", "nie", "nie_lo", "nie_hi",
                          "nde", "nde_lo", "nde_hi", "identified")])
    utils::write.csv(ex, export, row.names = FALSE)
  }
  T
}


#' @export
print.med2s_sens <- function(x, ...) {
  cat("med2s_sens: sensitivity to treatment-induced M-Y confounding\n")
  cat(sprintf("  point estimate: a %.4f  b_adj %.4f  NIE %.4f  total %.4f  signal %.3f\n",
              x$a_pe, x$b_pe, x$nie_pe, x$total_pe, x$sshare_pe))
  if (!is.null(x$weights)) cat("  weights: ", x$weights, "\n", sep = "")
  if (x$lowsignal == 1) cat("  NOT IDENTIFIED: the low-signal flag fired at the point estimate.\n")
  print(x$table, digits = 4, row.names = FALSE)
  if (!is.null(x$breakdown)) {
    for (i in seq_len(nrow(x$breakdown))) {
      cat(sprintf("  breakdown share (pi %.2f): %.4f%s\n", x$breakdown$pi[i], x$breakdown$share[i],
                  if (x$breakdown$nonmonotone[i] == 1) "  (not monotone on the grid)" else ""))
    }
  }
  invisible(x)
}
