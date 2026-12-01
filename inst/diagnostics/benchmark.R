# Timing: both engines, point estimate and bootstrap, across panel sizes.
#
#   Rscript inst/diagnostics/benchmark.R           # default grid
#   Rscript inst/diagnostics/benchmark.R 3000      # add a 3,000-unit cell
#
# Reports seconds per point fit and per bootstrap replication. The bootstrap
# figure is what matters for planning: med2s_ci re-runs the whole pipeline per
# replication, so total time is roughly B x that number.
#
# For the Stata comparison, time `med2s` and `med2s_ci, reps()` on the SAME
# exported panel (see export_for_stata.R) rather than comparing against
# figures from a different panel or machine.

if (requireNamespace("devtools", quietly = TRUE) && file.exists("DESCRIPTION")) {
  devtools::load_all(quiet = TRUE)
} else {
  for (f in list.files("R", full.names = TRUE)) source(f)
}

args <- commandArgs(trailingOnly = TRUE)
extra <- suppressWarnings(as.integer(args))
extra <- extra[!is.na(extra)]

grid <- c(100, 300, 1000, extra)

# THREADS. fixest uses OpenMP; Stata/MP uses cores. Comparing R at 8 threads
# against Stata at 1 measures the thread count, not the implementation, so
# this reports both: nthreads = 1 for the like-for-like comparison, and the
# machine default for what a user actually experiences. Ask Stata for its
# count with `display c(processors)` and quote both numbers.
thread_settings <- if (requireNamespace("fixest", quietly = TRUE)) c(1L, 0L) else 0L
engines <- c("internal", if (requireNamespace("fixest", quietly = TRUE)) "fixest")

cat("engines available:", paste(engines, collapse = ", "), "\n")
cat("R", R.version.string, "\n")
if ("fixest" %in% engines) {
  cat("fixest", as.character(utils::packageVersion("fixest")), "\n")
  # fixest threads: report it, since it makes timings incomparable otherwise
  cat("fixest threads:", tryCatch(fixest::getFixest_nthreads(),
                                  error = function(e) NA), "\n")
}
cat("\n")

time_one <- function(n_units, engine, B = 20, nthreads = NA) {
  if (!is.na(nthreads) && engine == "fixest") {
    fixest::setFixest_nthreads(if (nthreads == 0L) 0 else nthreads)
  }
  d <- med2s_simdgp(n_units = n_units, n_periods = 16,
                    cohorts = c(8, 11, Inf),
                    n_clusters = max(20, n_units %/% 5), seed = 1)
  args <- list(d, yname = "Y", mname = "M", treatment = "treat",
               idname = "unit", tname = "time", cluster_var = "cluster",
               engine = engine)

  t0 <- Sys.time()
  fit <- do.call(med2s, args)
  pt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  t0 <- Sys.time()
  do.call(med2s_ci, c(args, list(n_bootstraps = B, seed = 1)))
  bs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  thr <- if (engine == "fixest")
    tryCatch(fixest::getFixest_nthreads(), error = function(e) NA) else 1L
  data.frame(units = n_units, rows = nrow(d), engine = engine, threads = thr,
             point_s = round(pt, 3),
             per_rep_s = round(bs / B, 3),
             proj_B1000_min = round(bs / B * 1000 / 60, 1))
}

res <- do.call(rbind, lapply(grid, function(n) {
  do.call(rbind, lapply(engines, function(e) {
    thr <- if (e == "fixest") thread_settings else NA
    do.call(rbind, lapply(thr, function(tt) {
      tryCatch(time_one(n, e, nthreads = tt),
               error = function(err) {
                 cat("  (", n, e, "failed:", conditionMessage(err), ")\n")
                 NULL
               })
    }))
  }))
}))
print(res, row.names = FALSE)

cat("\nproj_B1000_min is an ARITHMETIC PROJECTION from a 20-rep timing,\n",
    "not a measurement. Measure the real thing before quoting it.\n", sep = "")
cat("\nQuote the threads column with any speed claim. Stata reports its own\n",
    "count as c(processors); compare the 1-thread R rows against a 1-processor\n",
    "Stata run for the like-for-like number.\n", sep = "")
cat("\nThe internal engine is dense, O(rows x (N + T)) in memory. It is the\n",
    "reference oracle; expect it to lose badly above a few thousand units,\n",
    "and to run out of memory eventually. Use fixest for production.\n", sep = "")
