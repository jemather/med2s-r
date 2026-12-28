# med2s_sens and med2s_report with two or more mediators (1.1.0, 2026-12-28,
# branch multimed). Review fixes 2026-12-28: the report printout groups by run,
# not by model name; custom draws labels kept; the per-mediator breakdown's
# nonmonotone computed (1 when the CI excludes 0 again on the point
# estimate's side; as med2s-py r3); point-estimate check uses the
# estimator's positive-definite rule. Ported from med2s-py's med2s_multi_sens and
# med2s_multi_report (prototype; design note section 18.1, Ted's decisions
# 2026-12-27: a covariance share per mediator, pi = 0 only); Stata's
# _med2s_msens and _med2s_mreport do the same.
#
#   b(share) = (S1 - S0)^-1 (c1 - c0 - kappa),  kappa_k = share_k (c1 - c0)_k,pe
# kappa is held fixed across the draws. A draw has a b only when S1 - S0 is
# positive definite (lambda_min > 1e-10 lambda_max, > 0) and every v1_k > 0.


# per-draw (S1 - S0)^-1 and c1 - c0 from the draws in the shared layout
msens_prep <- function(d, K) {
  B <- nrow(d)
  S1 <- S0 <- array(NA_real_, c(B, K, K))
  for (j in seq_len(K)) for (l in j:K) {
    S1[, j, l] <- S1[, l, j] <- d[[paste0("S1_", j, l)]]
    S0[, j, l] <- S0[, l, j] <- d[[paste0("S0_", j, l)]]
  }
  dc <- sapply(seq_len(K), function(j) d[[paste0("c1_", j)]] - d[[paste0("c0_", j)]])
  dc <- matrix(dc, nrow = B)
  A <- matrix(sapply(seq_len(K), function(j) d[[paste0("a_", j)]]), nrow = B)
  Dinv <- array(NA_real_, c(B, K, K))
  for (i in seq_len(B)) {
    s1 <- matrix(S1[i, , ], K, K); s0 <- matrix(S0[i, , ], K, K)
    if (anyNA(s1) || anyNA(s0) || anyNA(dc[i, ]) || anyNA(A[i, ]) || !is.finite(d$total[i])) next
    if (any(diag(s1) <= 0)) next
    Dm <- s1 - s0
    L <- eigen((Dm + t(Dm)) / 2, symmetric = TRUE, only.values = TRUE)$values
    if (!(min(L) > 0 && min(L) > 1e-10 * max(max(L), 0))) next
    Dinv[i, , ] <- solve(Dm)
  }
  list(Dinv = Dinv, dc = dc, A = A, total = d$total, K = K)
}

# percentile CIs of NIE, NDE and each NIE_k at one confounding vector kappa
msens_eval <- function(pr, kappa, lo, hi) {
  K <- pr$K
  rhs <- sweep(pr$dc, 2L, kappa)
  b <- matrix(0, nrow(rhs), K)
  for (l in seq_len(K)) b <- b + pr$Dinv[, , l, drop = FALSE][, , 1] * rhs[, l]
  b <- matrix(b, ncol = K)
  niek <- pr$A * b
  nie <- rowSums(niek)
  nde <- pr$total - nie
  nv <- sum(is.finite(nie))
  out <- list(nv = nv, nie_lo = NA_real_, nie_hi = NA_real_, nde_lo = NA_real_,
              nde_hi = NA_real_, inc0 = NA_real_, lo_k = rep(NA_real_, K),
              hi_k = rep(NA_real_, K), inc0_k = rep(NA_real_, K))
  if (nv > 1) {
    out$nie_lo <- stata_pctile(nie, lo); out$nie_hi <- stata_pctile(nie, hi)
    out$nde_lo <- stata_pctile(nde, lo); out$nde_hi <- stata_pctile(nde, hi)
    out$inc0 <- as.numeric(out$nie_lo <= 0 && out$nie_hi >= 0)
    for (j in seq_len(K)) {
      out$lo_k[j] <- stata_pctile(niek[, j], lo)
      out$hi_k[j] <- stata_pctile(niek[, j], hi)
      out$inc0_k[j] <- as.numeric(out$lo_k[j] <= 0 && out$hi_k[j] >= 0)
    }
  }
  out
}


# mediator names of K > 1 draws: the `mediators` attribute (2026-12-28), else
# the `mediator` label split on spaces (older draws, Stata's char), else M1..MK
draws_meds <- function(d, K) {
  for (a in c("mediators", "mediator")) {
    v <- attr(d, a)
    if (!is.null(v)) {
      m <- strsplit(as.character(v), " ")[[1]]
      if (length(m) == K) return(m)
    }
  }
  paste0("M", seq_len(K))
}


#' med2s_sens with two or more mediators
#'
#' Called by [med2s_sens()] for draws with two or more mediators (pi = 0
#' only). See R/multisens.R for the model.
#' @return an object of class `med2s_sens_multi`: `table` (along a common
#'   share: `share`, `nie`, `nie_lo`, `nie_hi`, `nde`, `nde_lo`, `nde_hi`,
#'   `nvalid`, `ci_has0`, then per mediator k `b_k`, `nie_k`, `nie_k_lo`,
#'   `nie_k_hi`, `ci_has0_k`), `breakdown` (joint row, then a row per
#'   mediator: its share alone, the others 0), `breakdown_share`,
#'   `breakdown_share_k`, `b_pe`, `a_pe`, `nie_pe`, `total_pe`, `level`,
#'   `lowsignal`.
#' @keywords internal
med2s_sens_multi <- function(d, share, pi, level, tolerance, nobreakdown, force, src) {
  if (any(pi != 0)) stop("med2s_sens: pi is available with one mediator only (several mediators: pi = 0)")
  K <- as.integer(attr(d, "K"))
  meds <- draws_meds(d, K)
  need <- c("total", "pe_total", unlist(lapply(seq_len(K), function(j)
    c(paste0(c("a_", "c1_", "c0_", "pe_a_", "pe_c1_", "pe_c0_"), j),
      unlist(lapply(j:K, function(l) paste0(c("S1_", "S0_", "pe_S1_", "pe_S0_"), j, l)))))))
  miss <- setdiff(need, names(d))
  if (length(miss)) stop("med2s_sens: draws have no column(s) ", paste(miss, collapse = ", "))
  adj <- attr(d, "adjust")
  if (!is.null(adj) && adj != "placebo") stop("med2s_sens: draws were not made with adjust = \"placebo\"")
  lev <- if (!is.null(level)) 100 * level else if (!is.null(attr(d, "level"))) as.numeric(attr(d, "level")) else 95
  lo <- (100 - lev) / 2; hi <- 100 - lo
  dV <- matrix(NA_real_, K, K)
  for (j in seq_len(K)) for (l in j:K) {
    dV[j, l] <- dV[l, j] <- d[[paste0("pe_S1_", j, l)]][1] - d[[paste0("pe_S0_", j, l)]][1]
  }
  dcpe <- vapply(seq_len(K), function(j) d[[paste0("pe_c1_", j)]][1] - d[[paste0("pe_c0_", j)]][1], 0)
  ape <- vapply(seq_len(K), function(j) d[[paste0("pe_a_", j)]][1], 0)
  tpe <- d$pe_total[1]
  # the estimator's positive-definite rule, with its 1e-10 floor (2026-12-28)
  lamv <- if (anyNA(dV)) NA else eigen((dV + t(dV)) / 2, symmetric = TRUE, only.values = TRUE)$values
  if (anyNA(lamv) || !(min(lamv) > 0 && min(lamv) > 1e-10 * max(max(lamv), 0))) {
    stop("med2s_sens: the point-estimate b is undefined (S1 - S0 not positive definite)")
  }
  bpe <- as.vector(solve(dV, dcpe))
  lowsig <- as.integer("pe_lowsignal" %in% names(d) && isTRUE(d$pe_lowsignal[1] == 1))
  pr <- msens_prep(d, K)
  at <- function(s) msens_eval(pr, s * dcpe, lo, hi)

  rows <- list()
  for (s in share) {
    e <- at(rep(s, K))
    bpt <- as.vector(solve(dV, dcpe * (1 - s)))
    nk <- ape * bpt
    rk <- unlist(lapply(seq_len(K), function(j) c(bpt[j], nk[j], e$lo_k[j], e$hi_k[j], e$inc0_k[j])))
    rows[[length(rows) + 1L]] <- c(s, sum(nk), e$nie_lo, e$nie_hi, tpe - sum(nk), e$nde_lo,
                                   e$nde_hi, e$nv, e$inc0, rk)
  }
  SM <- as.data.frame(do.call(rbind, rows))
  names(SM) <- c("share", "nie", "nie_lo", "nie_hi", "nde", "nde_lo", "nde_hi", "nvalid",
                 "ci_has0", unlist(lapply(seq_len(K), function(j)
                   paste0(c("b_", "nie_", "nie_", "nie_", "ci_has0_"), j, c("", "", "_lo", "_hi", "")))))

  out <- list(table = SM, breakdown = NULL, breakdown_share = NA_real_,
              breakdown_share_k = stats::setNames(rep(NA_real_, K), meds),
              b_pe = stats::setNames(bpe, meds), a_pe = stats::setNames(ape, meds),
              nie_pe = sum(ape * bpe), total_pe = tpe, level = lev, lowsignal = lowsig,
              t_pe = if ("pe_sig_lam_t" %in% names(d)) d$pe_sig_lam_t[1] else NA_real_,
              reps = nrow(d), source = src, force = force, K = K, mediators = meds,
              weights = attr(d, "weights"), notes = character(0))
  if (!nobreakdown && (!lowsig || force)) {
    bisect <- function(f, a0, a1) {
      while (a1 - a0 > tolerance) {
        mid <- (a0 + a1) / 2
        if (isTRUE(f(mid) == 1)) a1 <- mid else a0 <- mid
      }
      a1
    }
    # joint: a common share, bisection on [0, 1] (as one mediator)
    fj <- function(s) at(rep(s, K))$inc0
    e0 <- fj(0)
    bd <- NA_real_; note <- ""
    if (!is.finite(e0)) note <- "undefined (too few valid draws)"
    else if (e0 == 1) { bd <- 0; note <- "the unadjusted-for-confounding CI already includes 0" }
    else if (!isTRUE(fj(1) == 1)) note <- "CI excludes 0 even at share 1 (check the draws)"
    else bd <- bisect(fj, 0, 1)
    nonmono <- 0
    if (is.finite(bd)) {
      g <- SM[!is.na(SM$ci_has0), ]
      if (any(g$share >= 0 & g$share < bd - tolerance & g$ci_has0 == 1)) nonmono <- 1
      if (any(g$share > bd + tolerance & g$ci_has0 == 0)) nonmono <- 1
    }
    BD <- data.frame(what = "joint", share = bd, nonmonotone = nonmono, note = note)
    # per mediator: its share alone, scan [0, 1] by .01, bisect the first bracket
    for (j in seq_len(K)) {
      fk <- function(s) { kap <- rep(0, K); kap[j] <- s; msens_eval(pr, kap * dcpe, lo, hi)$inc0_k[j] }
      # the whole grid; nonmonotone: above the first bracket the CI excludes 0
      # again on the point estimate's side (on the other side the estimate has
      # crossed 0: not flagged); missing values only matter before the first
      # bracket (as med2s-py r3)
      sign0 <- sign(ape[j] * bpe[j])
      ev <- lapply(0:100, function(gg) {
        kap <- rep(0, K); kap[j] <- gg / 100
        e <- msens_eval(pr, kap * dcpe, lo, hi)
        c(e$inc0_k[j], if (isTRUE(e$lo_k[j] > 0)) 1 else if (isTRUE(e$hi_k[j] < 0)) -1 else 0)
      })
      vals <- vapply(ev, `[`, 0, 1)
      sides <- vapply(ev, `[`, 0, 2)
      hit <- which(vals == 1)
      first <- if (length(hit)) hit[1] else 102L
      bdk <- NA_real_; nmk <- 0
      if (!all(is.finite(vals[seq_len(first - 1L)]))) {
        nk <- "undefined (too few valid draws)"
      } else if (!length(hit)) {
        nk <- "CI excludes 0 for every share in [0, 1]"
      } else {
        nmk <- as.integer(sign0 != 0 && any(sides[-seq_len(first)] == sign0))
        if (first == 1L) { bdk <- 0; nk <- "the unadjusted-for-confounding CI already includes 0" }
        else { bdk <- bisect(fk, (first - 2L) / 100, (first - 1L) / 100); nk <- "" }
      }
      BD <- rbind(BD, data.frame(what = meds[j], share = bdk, nonmonotone = nmk, note = nk))
      out$breakdown_share_k[j] <- bdk
    }
    out$breakdown <- BD
    out$breakdown_share <- bd
  }
  class(out) <- "med2s_sens_multi"
  out
}


#' @export
print.med2s_sens_multi <- function(x, ...) {
  say()
  say(hdr_line("Sensitivity to treatment-induced confounding", "Replications", fmt_n(x$reps)))
  say(hdr_line(paste0("Mediators: ", paste(x$mediators, collapse = " ")),
               if (!is.null(x$weights)) "Weights" else NULL, x$weights))
  say(hdr_line(paste0("Draws:     ", trunc_line(x$source, 36L)), "pi", formatC(0, width = 10L)))
  if (x$lowsignal == 1) {
    why <- if (is.finite(x$t_pe)) paste0("joint t = ", txt_f(x$t_pe)) else "flagged low-signal"
    note("Not identified at the point estimate (", why, "): grid for reference only",
         if (isTRUE(x$force)) "; breakdown forced." else "; no breakdown.")
  }
  T <- x$table
  cih <- paste0("[", format(x$level), "% CI]")
  g8 <- function(v) fmt_g(v, 8L)
  say(hl_top())
  say(formatC("share", width = 6L), strrep(" ", 5L), " |", formatC("NIE", width = 9L),
      formatC(cih, width = 18L), formatC("NDE", width = 9L), formatC(cih, width = 18L))
  say(hl_mid(12L))
  for (i in seq_len(nrow(T))) {
    say(sprintf("%6.2f", T$share[i]), strrep(" ", 5L), " | ",
        paste(g8(T$nie[i]), g8(T$nie_lo[i]), g8(T$nie_hi[i]), g8(T$nde[i]),
              g8(T$nde_lo[i]), g8(T$nde_hi[i])))
  }
  say(hl_top())
  if (min(T$nvalid) < x$reps) {
    say("CIs use the reps where b is defined (fewest: ", min(T$nvalid), " of ", x$reps, ").")
  }
  if (!is.null(x$breakdown)) {
    for (i in seq_len(nrow(x$breakdown))) {
      b <- x$breakdown[i, ]
      lab <- if (i == 1L) "joint NIE (common share)"
             else paste0("NIE of ", b$what, " (its share; others 0)")
      note("Breakdown share, ", lab, ": ", fmt_f(b$share, 4L, 6L),
           if (nzchar(b$note)) paste0(" (", b$note, ")"))
      if (b$nonmonotone == 1) say("Warning: CI inclusion of 0 is not monotone in share; breakdown not unique.")
    }
  }
  invisible(x)
}


#' med2s_report with two or more mediators
#'
#' Called by [med2s_report()] when every draws set has two or more mediators
#' (pi = 0 only). Per model a joint row (total, NIE and NDE with percentile
#' CIs, the joint t, the joint breakdown share) and a row per mediator (NIE_k
#' with CI, t_k, signal share, its own breakdown share).
#' @return a data frame of class `med2s_report_multi`: columns `model`, `row`,
#'   `total` .. `nde_hi`, `t`, `sshare`, `breakdown`, `identified`.
#' @keywords internal
med2s_report_multi <- function(dl, labels, level, export, force) {
  rows <- list(); lev1 <- NULL; wts <- character()
  for (i in seq_along(dl)) {
    d <- dl[[i]]
    K <- as.integer(attr(d, "K"))
    meds <- draws_meds(d, K)
    lab <- attr(d, "mediator")
    custom <- !is.null(lab) && !is.null(attr(d, "mediators")) && !identical(lab, attr(d, "mediators"))
    model <- if (!is.null(labels)) labels[i] else if (custom) lab else paste(meds, collapse = " + ")
    lv <- if (!is.null(level)) 100 * level else if (!is.null(attr(d, "level"))) as.numeric(attr(d, "level")) else 95
    if (is.null(lev1)) lev1 <- lv else if (lv != lev1) stop("draws use different CI levels; set level")
    plo <- (100 - lv) / 2; phi <- 100 - plo
    iv <- function(col) {
      v <- d[[col]]
      if (is.null(v) || sum(is.finite(v)) <= 1) return(c(NA_real_, NA_real_))
      c(stata_pctile(v, plo), stata_pctile(v, phi))
    }
    pe <- function(col) if (paste0("pe_", col) %in% names(d)) d[[paste0("pe_", col)]][1] else NA_real_
    show <- (!isTRUE(pe("lowsignal") == 1) && is.finite(pe("dev_nie"))) || force
    sens <- NULL
    if (show) {
      sens <- tryCatch(med2s_sens_multi(d, share = 0, pi = 0, level = lv / 100,
                                        tolerance = 0.0005, nobreakdown = FALSE,
                                        force = force, src = ""),
                       error = function(e) NULL)
    }
    ti <- iv("total"); ni <- iv("dev_nie"); di <- iv("dev_nde")
    na2 <- c(NA_real_, NA_real_)
    rows[[length(rows) + 1L]] <- data.frame(
      model = model, row = "(joint)", total = pe("total"), total_lo = ti[1], total_hi = ti[2],
      nie = if (show) pe("dev_nie") else NA_real_, nie_lo = if (show) ni[1] else NA_real_,
      nie_hi = if (show) ni[2] else NA_real_, nde = if (show) pe("dev_nde") else NA_real_,
      nde_lo = if (show) di[1] else NA_real_, nde_hi = if (show) di[2] else NA_real_,
      t = pe("sig_lam_t"), sshare = NA_real_,
      breakdown = if (!is.null(sens) && show) sens$breakdown_share else NA_real_,
      identified = as.integer(show), stringsAsFactors = FALSE)
    for (j in seq_len(K)) {
      ik <- if (force) show else (show && !isTRUE(pe(paste0("lowsignal_", j)) == 1))
      ki <- if (ik) iv(paste0("dev_nie_", j)) else na2
      rows[[length(rows) + 1L]] <- data.frame(
        model = model, row = meds[j], total = NA_real_, total_lo = NA_real_, total_hi = NA_real_,
        nie = if (ik) pe(paste0("dev_nie_", j)) else NA_real_, nie_lo = ki[1], nie_hi = ki[2],
        nde = NA_real_, nde_lo = NA_real_, nde_hi = NA_real_, t = pe(paste0("sig_t_", j)),
        sshare = pe(paste0("sshare_", j)),
        breakdown = if (!is.null(sens) && ik) unname(sens$breakdown_share_k[j]) else NA_real_,
        identified = as.integer(ik), stringsAsFactors = FALSE)
    }
    wts[i] <- if (is.null(attr(d, "weights")) || is.na(attr(d, "weights"))) "" else as.character(attr(d, "weights"))
  }
  T <- do.call(rbind, rows)
  rownames(T) <- NULL
  attr(T, "level") <- lev1; attr(T, "weights") <- wts; attr(T, "force") <- force
  if (!is.null(export)) utils::write.csv(T, export, row.names = FALSE)
  class(T) <- c("med2s_report_multi", "data.frame")
  T
}


#' @export
print.med2s_report_multi <- function(x, ...) {
  lev <- attr(x, "level")
  wts <- attr(x, "weights")
  num <- function(v) {
    if (!is.finite(v)) return(".")
    if (abs(v) >= 100) formatC(round(v), format = "d", big.mark = ",") else sprintf("%.3f", v)
  }
  ci <- function(a, b) if (is.finite(a)) paste0("[", num(a), ",", num(b), "]") else ""
  hl <- function(ch) paste0(strrep("-", 16L), ch, strrep("-", 61L))
  say()
  say("Mediation results, several mediators (", format(lev), "% percentile CIs; breakdown at pi = 0)")
  say(hl("+"))
  say(formatC("Model/mediator", width = -15L, flag = "-"), " |", formatC("Total", width = 15L),
      formatC("NIE", width = 15L), formatC("NDE", width = 15L), formatC("t", width = 6L),
      formatC("Breakdown", width = 10L))
  say(hl("+"))
  # blocks start at each joint row (two runs on the same mediators have the
  # same model name; grouping by name merged them: 2026-12-28 review)
  blk <- cumsum(x$row == "(joint)")
  anyw <- FALSE
  for (mi in unique(blk)) {
    if (mi > 1) say(hl("+"))
    sub <- x[blk == mi, ]
    for (i in seq_len(nrow(sub))) {
      t <- sub[i, ]
      joint <- t$row == "(joint)"
      if (t$identified == 1) {
        e <- c(if (joint) num(t$total) else "", num(t$nie), if (joint) num(t$nde) else "")
        cc <- c(if (joint) ci(t$total_lo, t$total_hi) else "", ci(t$nie_lo, t$nie_hi),
                if (joint) ci(t$nde_lo, t$nde_hi) else "")
        bd <- if (is.finite(t$breakdown)) sprintf("%.2f", t$breakdown) else "."
      } else {
        e <- c(if (joint) num(t$total) else "", "not ident.", if (joint) "--" else "")
        cc <- c(if (joint) ci(t$total_lo, t$total_hi) else "", if (joint) "" else "drop, re-est.", "")
        bd <- "--"
      }
      star <- if (joint && nzchar(wts[mi])) "*" else ""
      if (nzchar(star)) anyw <- TRUE
      nm <- if (joint) paste0(substr(t$model, 1L, 14L), star) else paste0("  ", substr(t$row, 1L, 12L))
      say(formatC(nm, width = -15L, flag = "-"), " |", formatC(e[1], width = 15L),
          formatC(e[2], width = 15L), formatC(e[3], width = 15L),
          formatC(txt_f(t$t), width = 6L), formatC(bd, width = 10L))
      say(strrep(" ", 15L), " |", formatC(cc[1], width = 15L), formatC(cc[2], width = 15L),
          formatC(cc[3], width = 15L))
    }
  }
  say(paste0(strrep("-", 16L), "-", strrep("-", 61L)))
  if (anyw) say("* weighted run.")
  invisible(x)
}
