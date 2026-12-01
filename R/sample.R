#' Iteratively drop singleton fixed-effect levels
#'
#' Implements SPEC_med2s.md 3.5. Peels, to a fixed point, every row whose
#' unit level or period level has exactly one remaining row in the fit
#' sample. Removal cascades: dropping a unit can orphan a period and vice
#' versa.
#'
#' The fixed point does not depend on peeling order. Counts can only fall as
#' rows are removed, so a level that is a singleton stays a singleton (or
#' becomes empty) no matter what is peeled next. The sweep below therefore
#' drops across both factors simultaneously without affecting the result.
#'
#' @param factors list of integer-coded factors, each of length n, values in
#'   1..nlevels.
#' @param keep logical vector of length n; the starting fit sample.
#' @return logical vector of length n, the fixed point.
#' @export
singleton_fixpoint <- function(factors, keep) {
  stopifnot(is.logical(keep), length(factors) >= 1L)
  n <- length(keep)
  nb <- vapply(factors, max, integer(1L))
  repeat {
    drop <- logical(n)
    for (k in seq_along(factors)) {
      f <- factors[[k]]
      tab <- tabulate(f[keep], nbins = nb[k])
      drop <- drop | (keep & tab[f] == 1L)
    }
    if (!any(drop)) break
    keep <- keep & !drop
    if (!any(keep)) break
  }
  keep
}


#' Connected components of the unit-by-period incidence graph
#'
#' Implements the two-way specialisation in SPEC_med2s.md 3.3.1. Builds the
#' bipartite graph whose vertices are units and periods, with an edge per
#' row of the fit sample, and labels its connected components by union-find.
#'
#' @param unit,time integer-coded factors of length n.
#' @param in_fit logical vector of length n; which rows form the graph.
#' @return list with `unit_comp` (length max(unit)) and `time_comp` (length
#'   max(time)); `NA_integer_` for a level absent from the fit sample.
#' @export
fe_components <- function(unit, time, in_fit) {
  nu <- max(unit)
  np <- max(time)
  parent <- seq_len(nu + np)

  find <- function(i) {
    while (parent[i] != i) {
      parent[i] <<- parent[parent[i]]   # path halving
      i <- parent[i]
    }
    i
  }

  # one edge per distinct (unit, period) pair present in the fit sample
  u <- unit[in_fit]
  p <- time[in_fit] + nu
  keep <- !duplicated.default(u + (p - nu) * (nu + 1))
  u <- u[keep]
  p <- p[keep]

  for (e in seq_along(u)) {
    a <- find(u[e])
    b <- find(p[e])
    if (a != b) parent[b] <- a
  }

  roots <- vapply(seq_len(nu + np), find, integer(1L))

  present_u <- tabulate(unit[in_fit], nbins = nu) > 0L
  present_p <- tabulate(time[in_fit], nbins = np) > 0L

  unit_comp <- ifelse(present_u, roots[seq_len(nu)], NA_integer_)
  time_comp <- ifelse(present_p, roots[nu + seq_len(np)], NA_integer_)

  list(unit_comp = unit_comp, time_comp = time_comp)
}


#' Fit sample and identified rows for one first-stage pass
#'
#' Implements SPEC_med2s.md 3.2, 3.3 and 3.5 for a single pass. The main
#' pass calls this with `in_fit = complete & !treated`; the placebo pass
#' calls it with the pseudo-treat rows held out.
#'
#' @param unit,time integer-coded factors of length n.
#' @param in_fit logical; candidate rows for the first-stage fit, before
#'   singleton peeling.
#' @param keep_singletons logical; `FALSE` (default) peels singleton levels
#'   to a fixed point, following reghdfe.
#' @return list of class `med2s_sample`:
#'   \item{keep_fit}{logical, the rows actually fit on (U-min)}
#'   \item{identified}{logical, every row whose fitted value is invariant to
#'     the choice of least-squares solution}
#'   \item{unit_comp,time_comp}{component labels, NA if absent}
#'   \item{dropped}{integer counts by reason}
#'   \item{lost_to_singletons}{evaluation rows whose counterfactual was lost
#'     only because the singleton peel removed their unit's or period's last
#'     untreated rows}
#' @export
med2s_sample <- function(unit, time, in_fit, keep_singletons = FALSE) {
  stopifnot(length(unit) == length(time), length(unit) == length(in_fit))
  unit <- as.integer(unit)
  time <- as.integer(time)

  keep_fit <- if (keep_singletons) {
    in_fit
  } else {
    singleton_fixpoint(list(unit, time), in_fit)
  }

  cmp <- fe_components(unit, time, keep_fit)
  uc <- cmp$unit_comp[unit]
  tc <- cmp$time_comp[time]

  identified <- !is.na(uc) & !is.na(tc) & uc == tc

  # evaluation rows whose unit or period had untreated support before the
  # singleton peel but not after it: the counterfactuals the peel cost
  # (Stata's r(sing_lost))
  lost <- 0L
  if (!keep_singletons) {
    pu0 <- tabulate(unit[in_fit], nbins = max(unit)) > 0L
    pt0 <- tabulate(time[in_fit], nbins = max(time)) > 0L
    pu1 <- tabulate(unit[keep_fit], nbins = max(unit)) > 0L
    pt1 <- tabulate(time[keep_fit], nbins = max(time)) > 0L
    lost <- sum(!in_fit & pu0[unit] & pt0[time] & !(pu1[unit] & pt1[time]))
  }

  eval_rows <- !in_fit
  dropped <- c(
    singleton    = sum(in_fit & !keep_fit),
    unit_absent  = sum(eval_rows & is.na(uc)),
    time_absent  = sum(eval_rows & !is.na(uc) & is.na(tc)),
    disconnected = sum(eval_rows & !is.na(uc) & !is.na(tc) & uc != tc)
  )

  structure(
    list(keep_fit = keep_fit, identified = identified,
         unit_comp = cmp$unit_comp, time_comp = cmp$time_comp,
         dropped = dropped, lost_to_singletons = lost),
    class = "med2s_sample"
  )
}


#' Warn on an irregular period grid
#'
#' Implements SPEC_med2s.md 3.6.4. The placebo window is measured in
#' observed periods, so a period missing from the whole estimation sample
#' shifts every unit's window one period further back. Warning only; it
#' changes no estimate.
#'
#' @param time numeric period values for rows in the estimation sample.
#' @param warn logical; emit the warning (default `TRUE`).
#' @return invisibly, `TRUE` if the grid is regular.
#' @export
check_period_grid <- function(time, warn = TRUE) {
  tv <- sort(unique(time[!is.na(time)]))
  if (length(tv) < 3L) return(invisible(TRUE))
  d <- unique(diff(tv))
  ok <- length(d) == 1L
  if (!ok && warn) {
    warning(
      "irregular period grid in the estimation sample (spacings: ",
      paste(sort(d), collapse = ", "),
      "). The placebo window is measured in observed periods, so any period ",
      "missing panel-wide shifts every unit's window. This is intended for ",
      "panels that are irregular by design; check that no period was emptied ",
      "by complete-casing.",
      call. = FALSE
    )
  }
  invisible(ok)
}
