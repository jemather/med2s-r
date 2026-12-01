#' Export a panel and R's results for cross-implementation comparison
#'
#' Writes everything the Stata side needs to run the same estimator on the
#' same rows and be compared row by row (SPEC 3.8). Four files under `dir`:
#'
#' \describe{
#'   \item{`panel.csv`}{the complete-case panel med2s actually used}
#'   \item{`r_rows.csv`}{per-row: the fit sample, identified flag, treated and
#'     placebo moment membership, and both first-stage residuals}
#'   \item{`r_scalars.csv`}{every returned scalar, one per row: `name,value`}
#'   \item{`boot_idx.csv`}{cluster-resample indices, when `B > 0`}
#' }
#'
#' **Compare the row sets before the estimates.** A sample difference
#' otherwise presents as an estimate difference and costs a day. `r_rows.csv`
#' exists so the Stata side can diff `keep_fit` and `identified` directly
#' rather than inferring them from an N.
#'
#' The companion `inst/stata/compare_med2s.do` reads these files.
#'
#' @param data,... passed to [med2s()].
#' @param dir directory to write into; created if absent.
#' @param B bootstrap replications to generate indices for; 0 to skip.
#' @param seed seed for the resample indices.
#' @return invisibly, a list with the fit and the file paths.
#' @export
med2s_export <- function(data, ..., dir = "med2s_compare", B = 0L, seed = 1L) {
  fit <- med2s(data, ...)
  sp <- fit$spec
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)

  need <- c(sp$yname, sp$mname, sp$treatment, sp$idname, sp$tname,
            sp$covars, sp$covars_m, sp$x,
            if (sp$cluster_var %in% names(data)) sp$cluster_var)
  d <- data[stats::complete.cases(data[, need, drop = FALSE]), need,
            drop = FALSE]

  # med2s may have dropped anticipation rows; re-derive so the exported panel
  # is exactly the estimation sample.
  if (sp$anticipation > 0L) {
    unit <- as.integer(factor(d[[sp$idname]]))
    time <- as.integer(factor(d[[sp$tname]]))
    tr <- as.logical(d[[sp$treatment]])
    drop_a <- antic_rows(tr, unit, time, rep(TRUE, nrow(d)), sp$anticipation)
    d <- d[!drop_a, , drop = FALSE]
  }
  stopifnot(nrow(d) == fit$n)

  # Stata needs a numeric 0/1 treatment: write.csv turns a logical into the
  # strings TRUE/FALSE, which import delimited reads as a string variable and
  # med2s then refuses ("treatment must be coded 0/1"). Coerce here rather
  # than leaving a trap in the .do file.
  d[[sp$treatment]] <- as.integer(as.logical(d[[sp$treatment]]))
  # likewise anything else logical that happens to be along for the ride
  lg <- vapply(d, is.logical, logical(1))
  if (any(lg)) d[lg] <- lapply(d[lg], as.integer)

  smp <- fit$sample
  rows <- data.frame(
    row        = seq_len(nrow(d)),
    unit       = d[[sp$idname]],
    time       = d[[sp$tname]],
    treat      = as.integer(as.logical(d[[sp$treatment]])),
    keep_fit   = as.integer(smp$keep_fit),
    identified = as.integer(smp$identified),
    in_est     = as.integer(fit$est)
  )

  scal <- c("total", "a", "a_raw", "composition", "b_dev", "b_dev_unadj",
            "b_lev", "nie", "nde", "nie_unadj", "lev_nie", "lev_nde",
            "sshare", "b_pl", "mom_c1", "mom_v1", "mom_c0", "mom_v0",
            "sig_d", "sig_se", "sig_t", "sig_F", "sig_G",
            "pl_n", "n", "n_fit", "ntreat", "antic_n", "orth")
  vals <- vapply(scal, function(s) {
    v <- fit[[s]]
    if (is.null(v) || length(v) != 1L) NA_real_ else as.numeric(v)
  }, numeric(1))
  vals <- c(vals,
            lowsignal = as.numeric(isTRUE(fit$lowsignal)),
            dropped_singleton    = as.numeric(smp$dropped[["singleton"]]),
            dropped_unit_absent  = as.numeric(smp$dropped[["unit_absent"]]),
            dropped_time_absent  = as.numeric(smp$dropped[["time_absent"]]),
            dropped_disconnected = as.numeric(smp$dropped[["disconnected"]]))

  fp <- list(panel   = file.path(dir, "panel.csv"),
             rows    = file.path(dir, "r_rows.csv"),
             scalars = file.path(dir, "r_scalars.csv"))
  utils::write.csv(d, fp$panel, row.names = FALSE, na = "")
  utils::write.csv(rows, fp$rows, row.names = FALSE, na = "")
  utils::write.csv(data.frame(name = names(vals), value = unname(vals)),
                   fp$scalars, row.names = FALSE, na = "")

  if (B > 0L) {
    G <- length(unique(d[[sp$cluster_var]]))
    fp$boot <- file.path(dir, "boot_idx.csv")
    med2s_boot_indices(G, B = B, seed = seed, file = fp$boot)
  }

  msg <- c(
    sprintf("panel   : %s  (%d rows)", fp$panel, nrow(d)),
    sprintf("rows    : %s", fp$rows),
    sprintf("scalars : %s  (%d)", fp$scalars, length(vals)),
    if (!is.null(fp$boot)) sprintf("boot    : %s  (B = %d)", fp$boot, B))
  cat(paste(msg, collapse = "\n"), "\n", sep = "")
  cat("\nStata side: inst/stata/compare_med2s.do\n")
  invisible(list(fit = fit, files = fp))
}
