#' Default first-stage convergence tolerance
#'
#' One definition, referenced as the default by every function that takes a
#' `tol`. Writing the number in several signatures let them drift apart once
#' already; a function makes that impossible.
#'
#' The value is four orders tighter than `fixest`'s own `fixef.tol` default of
#' 1e-6, and above its hard floor of `1e4 * .Machine$double.eps` (~2.22e-12).
#'
#' @return numeric scalar.
#' @export
med2s_tol_default <- function() 1e-10


#' Resolve the first-stage engine
#'
#' `"auto"` picks `fixest` when it is installed and the reference engine
#' otherwise. It is the default for user-facing calls: the reference engine is
#' dense and O(rows x (N + T)), which costs ~25s per fit at 1,000 units where
#' `fixest` takes a fraction of a second.
#'
#' Tests that assert exact arithmetic name `"internal"` explicitly, so that
#' what they check does not depend on which packages happen to be installed.
#'
#' @param engine `"auto"`, `"internal"` or `"fixest"`.
#' @return `"internal"` or `"fixest"`.
#' @export
med2s_engine <- function(engine = c("auto", "internal", "fixest")) {
  engine <- match.arg(engine)
  if (engine != "auto") return(engine)
  if (requireNamespace("fixest", quietly = TRUE)) "fixest" else "internal"
}


#' First-stage residualisation for one variable
#'
#' Implements SPEC_med2s.md 3.2. Fits `x` on the absorbed fixed-effect
#' structure using the fit sample only, then forms residuals on every row:
#' \eqn{u_{it} = x_{it} - \hat{x}_{it}}. On treated rows the residual is the
#' deviation from the counterfactual-absent-treatment trajectory.
#'
#' Residuals are set to `NA` on rows that are not identified in the sense of
#' SPEC 3.3, because on those rows the fitted value depends on an arbitrary
#' normalisation.
#'
#' @section Engines:
#' `"internal"` builds the dummy design explicitly and solves by pivoted QR
#' (`lm.fit`). It depends on nothing outside base R and is direct rather than
#' iterative, which makes it a good reference on small panels.
#'
#' It is **not** exact in floating point, and this matters more than it
#' sounds. Its orthogonality defect (SPEC 3.7(2), reported as `orth`) grows
#' roughly linearly in the design's column count, about 1.6e-15 per column:
#' 7e-15 at 12 units, 7e-13 at 500, 2e-12 at 1,200. `fixest` at a tight `tol`
#' sits near 2e-14 regardless. **Above a few hundred units `fixest` is the
#' more accurate engine as well as the faster one**, and a cross-engine
#' disagreement there is more likely to be the reference engine's error than
#' `fixest`'s. It is also dense, O(n x (N + T)) in memory, and costs ~25s per
#' fit at 1,000 units.
#'
#' `"fixest"` uses alternating projections via `fixest::feols` and is the
#' path for anything real. The two engines must agree to `tol` on identified
#' rows; that agreement is itself a test, but its achievable floor is set by
#' whichever side is less accurate on the panel at hand -- which is the
#' reference engine once the panel is large.
#'
#' Neither engine's own sample-handling conventions are relied on. Row
#' selection is done here, by SPEC 3.3 and 3.5, before either solver is
#' called. In particular `fixest`'s `predict()` returns `NA` for unseen
#' fixed-effect levels, which coincides with exclusion in simple cases but
#' does not catch the cross-component case of SPEC 3.3.1.
#'
#' @param x numeric vector of length n; the variable to residualise.
#' @param unit,time integer-coded factors of length n.
#' @param in_fit logical of length n; candidate rows for the fit, before
#'   singleton peeling. For the main pass this is the untreated rows; for
#'   the placebo pass it additionally holds out the pseudo-treat rows.
#' @param covars optional data frame or matrix of first-stage covariates,
#'   with n rows.
#' @param keep_singletons logical; see [med2s_sample()].
#' @param engine `"auto"` (default; see [med2s_engine()]), `"internal"` or
#'   `"fixest"`.
#' @param tol convergence tolerance for iterative engines, passed to
#'   `fixest`'s `fixef.tol`. Ignored by `"internal"`, which is direct.
#'   The default is four orders tighter than `fixest`'s own (1e-6), because
#'   that default is set for speed and becomes the binding constraint on how
#'   closely the two engines can be made to agree. `fixest` refuses anything
#'   at or below `1e4 * .Machine$double.eps` (about 2.22e-12); a smaller
#'   value is raised to just above that floor, with a warning.
#' @param warn_orth warn when the first-stage residuals are not orthogonal to
#'   the absorbed structure to within `1e-7`. This is SPEC 3.7(2) used as a
#'   live convergence check: residuals must sum to zero within every level of
#'   every absorbed factor, so a large value means the solver stopped early.
#' @param sample optionally a precomputed [med2s_sample()] result, to avoid
#'   recomputing it for the outcome and the mediator separately.
#' @param w optional positive weights (length n): the fit is weighted least
#'   squares (Stata 1.1.0 `[pweight]`/`[aweight]`), and the orthogonality
#'   read-out uses weighted within-level means.
#' @return list of class `med2s_firststage`:
#'   \item{u}{numeric, the residual; `NA` on unidentified rows}
#'   \item{sample}{the [med2s_sample()] result used}
#'   \item{engine}{which engine ran}
#'   \item{orth}{max absolute within-level residual mean on the fit sample:
#'     zero in exact arithmetic, so it reads off achieved convergence}
#'   \item{n_fit,n_identified}{row counts}
#' @export
med2s_firststage <- function(x, unit, time, in_fit, covars = NULL,
                             keep_singletons = FALSE,
                             engine = c("auto", "internal", "fixest"),
                             tol = med2s_tol_default(), warn_orth = TRUE,
                             sample = NULL, w = NULL) {
  engine <- med2s_engine(engine)
  n <- length(x)
  stopifnot(length(unit) == n, length(time) == n, length(in_fit) == n)

  if (is.null(sample)) {
    sample <- med2s_sample(unit, time, in_fit, keep_singletons = keep_singletons)
  }

  # A row with a missing value cannot contribute to the fit. Callers are
  # expected to have complete-cased already (SPEC: complete cases on Y, M,
  # treatment and all first-stage covariates jointly, before U is built);
  # this is a backstop, not the policy.
  ok <- !is.na(x)
  if (!is.null(covars)) ok <- ok & stats::complete.cases(covars)
  fit_rows <- sample$keep_fit & ok
  if (!any(fit_rows)) stop("first stage: fit sample is empty")

  xhat <- switch(
    engine,
    internal = fe_predict_internal(x, unit, time, fit_rows, covars, w = w),
    fixest   = fe_predict_fixest(x, unit, time, fit_rows, covars, tol = tol, w = w)
  )

  u <- x - xhat

  # SPEC 3.7(2): in exact arithmetic the fit-sample residuals sum to zero
  # within every level of every absorbed factor. Whatever this returns above
  # zero is solver error, and it caps how closely two engines can agree.
  orth <- orth_defect(u, unit, time, fit_rows, w = w)
  if (warn_orth && is.finite(orth) && orth > 1e-7) {
    warning("first stage (", engine, "): residuals are not orthogonal to the ",
            "absorbed structure (max within-level mean ", format(orth, digits = 3),
            "). The solver stopped early; tighten `tol`.", call. = FALSE)
  }

  u[!sample$identified | !ok] <- NA_real_

  structure(
    list(u = u, sample = sample, engine = engine, orth = orth,
         n_fit = sum(fit_rows), n_identified = sum(!is.na(u))),
    class = "med2s_firststage"
  )
}


#' Largest within-level residual mean on the fit sample
#'
#' Zero in exact arithmetic (SPEC 3.7(2)); used as a convergence read-out.
#' @keywords internal
orth_defect <- function(u, unit, time, fit_rows, w = NULL) {
  r <- u[fit_rows]
  if (!length(r) || anyNA(r)) return(NA_real_)
  wr <- if (is.null(w)) rep.int(1, length(r)) else w[fit_rows]
  d <- abs(sum(wr * r) / sum(wr))
  for (g in list(unit[fit_rows], time[fit_rows])) {
    s <- rowsum(wr * r, g, reorder = FALSE)
    n <- rowsum(wr, g, reorder = FALSE)
    d <- max(d, max(abs(s / n)))
  }
  d
}


#' Fitted values from a dummy-variable fixed-effect fit (reference engine)
#'
#' Fits on `fit_rows` and predicts onto every row. The design carries the
#' full level set of both factors, so a level absent from the fit sample
#' yields an aliased (NA) coefficient; those are set to zero, which picks one
#' valid least-squares solution. Rows depending on such a level are not
#' identified and their residuals are discarded by the caller, so the choice
#' never reaches a returned estimate.
#'
#' @keywords internal
fe_predict_internal <- function(x, unit, time, fit_rows, covars = NULL, w = NULL) {
  d <- data.frame(.u = factor(unit), .t = factor(time))
  if (!is.null(covars)) d <- cbind(d, as.data.frame(covars))

  mm <- stats::model.matrix(~ ., data = d)

  if (length(mm) > 5e7) {
    warning("internal engine: dense design has ", format(length(mm), big.mark = ","),
            " cells; engine = \"fixest\" is the path for panels this size.",
            call. = FALSE)
  }

  fit <- if (is.null(w)) {
    stats::lm.fit(mm[fit_rows, , drop = FALSE], x[fit_rows])
  } else {
    stats::lm.wfit(mm[fit_rows, , drop = FALSE], x[fit_rows], w[fit_rows])
  }
  b <- fit$coefficients
  b[is.na(b)] <- 0
  as.vector(mm %*% b)
}


#' Fitted values via fixest (production engine)
#'
#' `fixef.tol` is set from `tol` rather than left at fixest's default of 1e-6,
#' which is chosen for speed. At the default, per-row residuals agree with the
#' reference engine only to around 1e-7 -- fine for estimates, too loose for a
#' row-level cross-implementation check. `collin.tol` is left alone: collinear
#' columns are this package's business, handled in [med2s_sample()].
#'
#' fixest rejects `fixef.tol` at or below `1e4 * .Machine$double.eps`, so a
#' tighter request is raised to just above that floor rather than passed
#' through to an error from deep inside the solver.
#'
#' @keywords internal
fe_predict_fixest <- function(x, unit, time, fit_rows, covars = NULL,
                              tol = med2s_tol_default(), w = NULL) {
  floor_tol <- 1e4 * .Machine$double.eps          # fixest's hard floor
  if (tol <= floor_tol) {
    warning("fixest requires fixef.tol > ", format(floor_tol, digits = 5),
            "; raising tol from ", format(tol, digits = 3), ". This is the ",
            "solver's precision floor, so no tighter value is available.",
            call. = FALSE)
    tol <- floor_tol * 1.5
  }
  if (!requireNamespace("fixest", quietly = TRUE)) {
    stop("engine = \"fixest\" requires the fixest package")
  }
  d <- data.frame(.y = x, .u = factor(unit), .t = factor(time))
  rhs <- "0"
  if (!is.null(covars)) {
    cv <- as.data.frame(covars)
    names(cv) <- make.names(names(cv), unique = TRUE)
    d <- cbind(d, cv)
    rhs <- paste(names(cv), collapse = " + ")
  }
  f <- stats::as.formula(paste0(".y ~ ", rhs, " | .u + .t"))

  # fixef.rm = "none": row selection is this package's job, done already.
  fit <- if (is.null(w)) {
    fixest::feols(f, data = d[fit_rows, , drop = FALSE],
                  fixef.rm = "none", fixef.tol = tol,
                  warn = FALSE, notes = FALSE)
  } else {
    fixest::feols(f, data = d[fit_rows, , drop = FALSE], weights = w[fit_rows],
                  fixef.rm = "none", fixef.tol = tol,
                  warn = FALSE, notes = FALSE)
  }
  as.vector(stats::predict(fit, newdata = d))
}


#' @export
print.med2s_firststage <- function(x, ...) {
  cat("med2s first stage (engine: ", x$engine, ")\n", sep = "")
  cat("  fit rows       : ", x$n_fit, "\n", sep = "")
  cat("  identified rows: ", x$n_identified, "\n", sep = "")
  d <- x$sample$dropped
  if (any(d > 0)) {
    cat("  excluded       : ",
        paste(sprintf("%s=%d", names(d)[d > 0], d[d > 0]), collapse = ", "),
        "\n", sep = "")
  }
  invisible(x)
}
