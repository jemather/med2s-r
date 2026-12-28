#' Cluster bootstrap for med2s
#'
#' Resamples clusters with replacement and re-runs the entire pipeline -- both
#' first stages, the placebo pass, the decomposition -- on every replication.
#' Percentile confidence intervals.
#'
#' Each resampled copy of a cluster is relabelled so that duplicated units
#' become distinct fixed-effect levels, and the cluster identifier is replaced
#' by the draw index. Without that, a cluster drawn twice would collapse into
#' one fixed effect and the resampling would understate variability. This
#' mirrors Stata's `_med2s_bsrelabel`.
#'
#' Plug-in standard errors are invalid for this estimator, so this is not an
#' optional refinement: it is the inference.
#'
#' @param data,... passed to [med2s()]; `...` takes the same arguments.
#' @param n_bootstraps number of replications. 1000 is the project default.
#' @param level confidence level.
#' @param seed optional integer seed.
#' @param indices optional `n_bootstraps`-column list of cluster-index vectors,
#'   for reproducing another implementation's draws exactly (see
#'   `med2s_boot_indices()`). When supplied, `n_bootstraps` and `seed` are
#'   ignored.
#' @param return_draws keep the per-replication estimates.
#' @param progress print a dot every 10 replications, or `x` when `med2s`
#'   failed in any replication of that batch.
#' @return an object of class `med2s_ci`: `point` (the [med2s()] fit),
#'   `summary` (estimate, bootstrap SE, percentile interval and the number of
#'   replications with that statistic, `nvalid`, per statistic), `draws` (one
#'   row per replication, with its `lowsignal` flag under `adjust =
#'   "placebo"` and `rc`: 0 = the replication ran, 1 = `med2s` raised an
#'   error in it, and all its statistics are missing), the bootstrap
#'   distribution of the signal d = v1 - v0 (`d_bse`, `d_lo`, `d_hi`, `d_nv`
#'   and the one-sided bound `d_lo1s`, with `boot_lowsignal` when it is
#'   <= 0), `B`, `nvalid` (replications with a Total), `nfail` (replications
#'   with `rc` != 0), `nundef` (replications that ran but whose resampled
#'   d <= 0, so b, NIE and NDE are undefined; 0 under `adjust = "none"`) and
#'   `fail_messages` (the failed replications' error messages, with counts).
#'   An undefined replication is not a failure. The b, NIE and NDE
#'   percentiles use only the replications in which b is defined. With two
#'   or more mediators (`mname` of length 2+) the result is a
#'   `med2s_ci_multi` object instead: `point`, `summary` (rows `total`,
#'   `dev_nie`, `dev_nde`, `a_k`, `b_dev_k`, `dev_nie_k`), `draws`, `B`,
#'   `level`, `nvalid`, `nfail`, `nundef` (S1 - S0 not positive definite),
#'   `n_clusters`, `fail_messages`; it has no `d_*` values.
#' @export
med2s_ci <- function(data, ..., n_bootstraps = 1000L, level = 0.95,
                     seed = NULL, indices = NULL, return_draws = TRUE,
                     progress = FALSE) {
  pe <- med2s(data, ...)
  # 1.1.0 (2026-12-28, branch multimed): two or more mediators (R/multi.R)
  if (inherits(pe, "med2s_multi")) {
    return(med2s_ci_multi(data, pe, n_bootstraps, level, seed, indices,
                          return_draws, progress))
  }
  sp <- pe$spec
  cl <- sp$cluster_var
  if (!cl %in% names(data)) stop("cluster_var not found: ", cl)

  # cluster -> row map, on the complete-case sample med2s actually used
  need <- c(sp$yname, sp$mname, sp$treatment, sp$idname, sp$tname,
            sp$covars, sp$covars_m, sp$x, sp$weights, cl)
  d <- data[stats::complete.cases(data[, need, drop = FALSE]), , drop = FALSE]
  gkey <- as.integer(factor(d[[cl]]))
  G <- max(gkey)
  rows_by_g <- split(seq_len(nrow(d)), gkey)

  if (is.null(indices)) {
    if (!is.null(seed)) set.seed(seed)
    indices <- replicate(n_bootstraps, sample.int(G, G, replace = TRUE),
                         simplify = FALSE)
  }
  B <- length(indices)

  stats_kept <- c("total", "a", "b_dev", "b_dev_unadj", "b_lev",
                  "nie", "nde", "nie_unadj", "lev_nie", "lev_nde",
                  "sshare", "mom_c1", "mom_v1", "mom_c0", "mom_v0",
                  "sig_d", "sig_t")
  placebo <- sp$adjust == "placebo"
  # rc: 0 = the replication ran (b may still be undefined, if the resampled
  # d = v1 - v0 <= 0); 1 = med2s raised an error in it (Stata stores the
  # return code). lowsignal is the replication's own flag (placebo only).
  extra <- c(if (placebo) "lowsignal", "rc")
  draws <- matrix(NA_real_, nrow = B, ncol = length(stats_kept) + length(extra),
                  dimnames = list(NULL, c(stats_kept, extra)))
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
    # distinct FE level per resampled copy; cluster becomes the draw index
    db[[sp$idname]] <- paste0(rep_id, ".", db[[sp$idname]])
    db[[cl]] <- rep_id

    fit <- tryCatch(
      med2s(db, yname = sp$yname, mname = sp$mname, treatment = sp$treatment,
            idname = sp$idname, tname = sp$tname, cluster_var = cl,
            covars = sp$covars, covars_m = sp$covars_m, x = sp$x,
            weights = sp$weights, bpath = sp$bpath, adjust = sp$adjust,
            adjgap = sp$adjgap, adjk = sp$adjk,
            sigcrit = sp$sigcrit, minsignal = sp$minsignal,
            anticipation = sp$anticipation, version = sp$version,
            keep_singletons = sp$keep_singletons, engine = sp$engine,
            tol = sp$tol, warn_grid = FALSE),
      error = function(e) e)

    if (inherits(fit, "error")) {
      draws[b, "rc"] <- 1
      fail_msg[b] <- conditionMessage(fit)
      bad <- TRUE
    } else {
      draws[b, "rc"] <- 0
      for (s in stats_kept) {
        v <- fit[[s]]
        if (length(v) == 1L && is.numeric(v)) draws[b, s] <- v
      }
      if (placebo) draws[b, "lowsignal"] <- as.numeric(isTRUE(fit$lowsignal))
    }
    if (progress && (b %% dots == 0L || b == B)) {
      cat(if (bad) "x" else ".")
      bad <- FALSE
      nmark <- nmark + 1L
      if (nmark %% 50L == 0L && b < B) cat(formatC(b, width = 7L), "\n", sep = "")
    }
  }
  if (progress) cat("\n")

  # Percentiles in percent, as Stata's _pctile takes them: (1 - level)/2 as a
  # proportion is 0.025000000000000022, which makes B*alpha land just above
  # an integer and picks one draw where _pctile averages two (fixed in 1.1.0, 2026-12-16).
  plo <- (100 - round(100 * level, 8)) / 2
  phi <- 100 - plo
  summ <- t(vapply(stats_kept, function(s) {
    v <- draws[, s]
    v <- v[is.finite(v)]
    if (!length(v)) return(c(est = NA_real_, se = NA_real_, lo = NA_real_,
                             hi = NA_real_, nvalid = 0))
    c(est = as.numeric(pe[[s]]), se = stats::sd(v),
      lo = stata_pctile(v, plo),
      hi = stata_pctile(v, phi),
      nvalid = length(v))
  }, numeric(5)))

  # The bootstrap distribution of d = v1 - v0. Its one-sided bound is the
  # authoritative signal check when clusters are few, where the analytic SE
  # is known to run low (M7: ~10.5% low at ~34 clusters).
  dv <- draws[, "sig_d"]; dv <- dv[is.finite(dv)]
  crit <- if (is.na(pe$spec$sigcrit)) 1.645 else pe$spec$sigcrit
  d_lo1s <- if (length(dv)) stata_pctile(dv, 100 * stats::pnorm(-crit))
            else NA_real_
  boot_lowsignal <- if (is.na(d_lo1s)) NA else (d_lo1s <= 0)
  se_ratio <- if (length(dv) > 1 && !is.na(pe$sig_se) && pe$sig_se > 0)
    pe$sig_se / stats::sd(dv) else NA_real_
  d_nv <- length(dv)
  d_bse <- if (d_nv > 1) stats::sd(dv) else NA_real_
  d_lo <- if (d_nv > 1) stata_pctile(dv, plo) else NA_real_
  d_hi <- if (d_nv > 1) stata_pctile(dv, phi) else NA_real_

  rc <- draws[, "rc"]
  nfail <- sum(rc != 0)
  nundef <- if (placebo) sum(rc == 0 & !is.finite(draws[, "b_dev"])) else 0L
  fails <- table(fail_msg[rc != 0])
  fails <- sort(fails, decreasing = TRUE)

  out <- list(point = pe, summary = as.data.frame(summ),
              draws = if (return_draws) draws else NULL,
              d_lo1s = d_lo1s, boot_lowsignal = boot_lowsignal,
              se_ratio = se_ratio, d_bse = d_bse, d_lo = d_lo, d_hi = d_hi,
              d_nv = d_nv, n_clusters = G,
              B = B, level = level, nvalid = sum(is.finite(draws[, "total"])),
              nfail = nfail, nundef = nundef,
              fail_messages = stats::setNames(as.integer(fails), names(fails)))
  class(out) <- "med2s_ci"
  out
}


#' Generate cluster-resample indices for cross-implementation comparison
#'
#' Writes the resample index matrix so that another implementation can consume
#' the *same* draws. With shared indices the two bootstrap SEs are exactly
#' comparable, which tests the resampling logic rather than only the shape of
#' its output distribution (SPEC 3.8).
#'
#' @param n_clusters number of clusters.
#' @param B number of replications.
#' @param seed integer seed.
#' @param file optional path; writes a headerless CSV, one replication per row.
#' @return a list of integer vectors, invisibly if `file` is given.
#' @export
med2s_boot_indices <- function(n_clusters, B = 1000L, seed = 1L, file = NULL) {
  set.seed(seed)
  idx <- replicate(B, sample.int(n_clusters, n_clusters, replace = TRUE),
                   simplify = FALSE)
  if (!is.null(file)) {
    utils::write.table(do.call(rbind, idx), file, sep = ",",
                       row.names = FALSE, col.names = FALSE)
    return(invisible(idx))
  }
  idx
}


#' @export
print.med2s_ci <- function(x, ...) {
  pe <- x$point
  sp <- pe$spec
  placebo <- sp$adjust == "placebo"
  S <- x$summary
  say()
  say(hdr_line("Mediation, cluster bootstrap", "Number of obs", fmt_n(pe$N)))
  say(hdr_line(paste0("Outcome:   ", sp$yname), "Clusters", fmt_n(x$n_clusters)))
  say(hdr_line(paste0("Mediator:  ", sp$mname), "Replications", fmt_n(x$B)))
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
    say(trow(lab, list(pe[[s]], S[s, "se"], S[s, "lo"], S[s, "hi"]),
             n = S[s, "nvalid"]))
  }
  row("Total", "total"); row("NIE", "nie"); row("NDE", "nde")
  row("a-path", "a"); row("b-path", "b_dev")
  if (sp$version %in% c("levels", "both")) {
    say(hl_mid())
    row("b levels", "b_lev"); row("NIE levels", "lev_nie"); row("NDE levels", "lev_nde")
  }
  if (placebo) {
    say(hl_mid())
    say(trow("signal d", list(pe$sig_d, x$d_bse, x$d_lo, x$d_hi), n = x$d_nv))
  }
  say(hl_top())
  if (placebo) {
    sigc <- sp$sigcrit
    if (!is.na(sigc)) {
      note("Placebo-adjusted b (gap ", sp$adjgap, ", k ", sp$adjk, "). t_d = ",
          txt_f(pe$sig_t), "; ", formatC(100 * stats::pnorm(-sigc), format = "f", digits = 0),
          "% bootstrap bound for d = ",
          if (is.na(x$d_lo1s)) "." else formatC(x$d_lo1s, format = "g", digits = 3), ".")
    } else {
      say("Placebo-adjusted b (gap ", sp$adjgap, ", k ", sp$adjk, "). t_d = ",
          txt_f(pe$sig_t), ".")
    }
    if (isTRUE(pe$lowsignal)) {
      say("b-path not identified at the point estimate (t_d < ",
          if (is.na(sigc)) "." else format(sigc), " or d <= 0).")
    } else if (isTRUE(x$boot_lowsignal) && !is.na(pe$sig_G) && pe$sig_G < 100) {
      note("Bootstrap bound for d <= 0 with < 100 clusters: b-path not identified.")
    }
    if (x$nundef > 0) {
      say("b, NIE, NDE undefined (d <= 0) in ", x$nundef, " of ", x$B,
          " reps; CIs use the other ", x$B - x$nundef - x$nfail, ".")
    }
  } else {
    say("adjust = \"none\": b-path biased toward the mediator's ordinary variation.")
  }
  if (x$nfail > 0) {
    head <- paste0(x$nfail, " rep(s) failed and were dropped:")
    fm <- x$fail_messages
    one <- paste0(head, paste0(" ", names(fm), " x", fm, collapse = ";"), ".")
    if (nchar(one) <= 78L) {
      say(one)
    } else {
      say(head)
      for (i in seq_along(fm)) {
        cnt <- paste0(" x", fm[[i]])
        say("  ", trunc_line(names(fm)[i], 76L - nchar(cnt)), cnt)
      }
    }
  }
  invisible(x)
}
