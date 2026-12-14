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
#' @param progress print a dot every 25 replications.
#' @return an object of class `med2s_ci`.
#' @export
med2s_ci <- function(data, ..., n_bootstraps = 1000L, level = 0.95,
                     seed = NULL, indices = NULL, return_draws = TRUE,
                     progress = FALSE) {
  pe <- med2s(data, ...)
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
  draws <- matrix(NA_real_, nrow = B, ncol = length(stats_kept),
                  dimnames = list(NULL, stats_kept))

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
      error = function(e) NULL)

    if (!is.null(fit)) {
      for (s in stats_kept) {
        v <- fit[[s]]
        if (length(v) == 1L && is.numeric(v)) draws[b, s] <- v
      }
    }
    if (progress && b %% 25L == 0L) cat(".")
  }
  if (progress) cat("\n")

  alpha <- (1 - level) / 2
  summ <- t(vapply(stats_kept, function(s) {
    v <- draws[, s]
    v <- v[is.finite(v)]
    if (!length(v)) return(c(est = NA_real_, se = NA_real_, lo = NA_real_,
                             hi = NA_real_, nvalid = 0))
    c(est = as.numeric(pe[[s]]), se = stats::sd(v),
      lo = unname(stats::quantile(v, alpha, type = 2)),
      hi = unname(stats::quantile(v, 1 - alpha, type = 2)),
      nvalid = length(v))
  }, numeric(5)))

  # One-sided bootstrap bound on d: the authoritative signal check when
  # clusters are few, where the analytic SE is known to run low (M7: ~10.5%
  # low at ~34 clusters).
  dv <- draws[, "sig_d"]; dv <- dv[is.finite(dv)]
  crit <- if (is.na(pe$spec$sigcrit)) 1.645 else pe$spec$sigcrit
  d_lo1s <- if (length(dv)) unname(stats::quantile(dv, stats::pnorm(-crit), type = 2))
            else NA_real_
  boot_lowsignal <- if (is.na(d_lo1s)) NA else (d_lo1s <= 0)
  se_ratio <- if (length(dv) > 1 && !is.na(pe$sig_se) && pe$sig_se > 0)
    pe$sig_se / stats::sd(dv) else NA_real_

  out <- list(point = pe, summary = as.data.frame(summ),
              draws = if (return_draws) draws else NULL,
              d_lo1s = d_lo1s, boot_lowsignal = boot_lowsignal,
              se_ratio = se_ratio,
              B = B, level = level, nvalid = sum(is.finite(draws[, "nie"])))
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
  print(x$point)
  cat("\nCluster bootstrap: ", x$B, " reps, ", x$nvalid, " valid",
      "   ", format(100 * x$level), "% percentile CIs\n\n", sep = "")
  s <- x$summary[c("total", "a", "b_dev", "nie", "nde"), ]
  out <- data.frame(
    estimate = formatC(s$est, format = "f", digits = 4),
    se       = formatC(s$se,  format = "f", digits = 4),
    ci_lo    = formatC(s$lo,  format = "f", digits = 4),
    ci_hi    = formatC(s$hi,  format = "f", digits = 4),
    row.names = c("Total", "a-path", "b-path", "NIE", "NDE")
  )
  print(out)
  cat("\n  signal d: bootstrap one-sided lower bound ",
      formatC(x$d_lo1s, format = "f", digits = 4),
      if (isTRUE(x$boot_lowsignal)) "  <= 0: LOW SIGNAL" else "  > 0: identified",
      "\n", sep = "")
  if (!is.na(x$se_ratio)) {
    cat("  analytic/bootstrap se(d) ratio ",
        formatC(x$se_ratio, format = "f", digits = 3),
        "   (< 1 means the analytic flag is liberal)\n", sep = "")
  }
  invisible(x)
}
