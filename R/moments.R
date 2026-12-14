#' Within-unit second moments on one row set
#'
#' The R counterpart of Stata's `_med2s_pmom` with `spec(within)`. Residualises
#' `uy` and `um` within unit over the supplied rows, then returns the
#' cross-moment, the mediator's second moment, and the OLS slope.
#'
#' Degrees of freedom follow the Stata implementation exactly: `q` counts the
#' units contributing at least one row to *this* row set, plus the number of
#' covariate columns. Each moment sample therefore carries its own `n` and `q`
#' (SPEC 3.6.3). A unit contributing a single row demeans to zero and adds
#' nothing to either sum while still consuming one degree of freedom.
#'
#' @param uy,um numeric vectors (full length).
#' @param unit integer-coded unit factor (full length).
#' @param rows logical; the moment sample.
#' @param covars optional covariate matrix/data frame, partialled out within
#'   unit before the moments are formed.
#' `rm` is the partialled mediator residual on the rows used, `NA` elsewhere.
#' It is Stata's `genrm()`, and the signal test consumes it.
#'
#' @param w optional weights (full length; Stata 1.1.0). Unit means become
#'   weighted means, the sums carry the weight, and `df` is
#'   `sum(w) - sum over units of the unit's mean weight - nx * mean(w)`,
#'   which is `n - q` unweighted.
#' @return list with `slope`, `cov`, `var`, `n`, `q`, `df`, `nunit`, `rm`,
#'   `ry` (the partialled outcome residual), `rows`.
#' @keywords internal
within_moments <- function(uy, um, unit, rows, covars = NULL, w = NULL) {
  rows <- rows & !is.na(uy) & !is.na(um)
  if (!is.null(covars)) rows <- rows & stats::complete.cases(covars)

  n <- sum(rows)
  nx <- if (is.null(covars)) 0L else ncol(as.data.frame(covars))
  u <- unit[rows]
  nunit <- length(unique(u))
  q <- nunit + nx

  out <- list(slope = NA_real_, cov = NA_real_, var = NA_real_,
              n = n, q = q, df = n - q, nunit = nunit,
              rm = rep(NA_real_, length(uy)), rows = rows)
  if (n == 0L) return(out)

  y <- uy[rows]
  m <- um[rows]
  wr <- if (is.null(w)) NULL else w[rows]

  if (is.null(covars)) {
    # demean within unit
    ry <- y - ave_by(y, u, wr)
    rm <- m - ave_by(m, u, wr)
  } else {
    # absorb unit FE and the covariates from both sides
    cv <- as.matrix(as.data.frame(covars)[rows, , drop = FALSE])
    mm <- cbind(stats::model.matrix(~ factor(u)), cv)
    if (is.null(wr)) {
      ry <- stats::lm.fit(mm, y)$residuals
      rm <- stats::lm.fit(mm, m)$residuals
    } else {
      # lm.wfit's residuals are on the original scale
      ry <- stats::lm.wfit(mm, y, wr)$residuals
      rm <- stats::lm.wfit(mm, m, wr)$residuals
    }
  }

  out$rm[rows] <- rm
  out$ry <- rep(NA_real_, length(uy))
  out$ry[rows] <- ry

  dfr <- n - q
  if (is.null(wr)) {
    sxy <- sum(ry * rm)
    sxx <- sum(rm^2)
    dfw <- dfr
  } else {
    sxy <- sum(wr * ry * rm)
    sxx <- sum(wr * rm^2)
    W <- sum(wr)
    unit_w <- rowsum(wr, u, reorder = FALSE) / rowsum(rep.int(1, n), u, reorder = FALSE)
    dfw <- W - sum(unit_w) - nx * W / n
    out$df <- dfw
    out$w <- rep(NA_real_, length(uy))
    out$w[rows] <- wr
  }

  if (dfr > 0 && dfw > 0 && sxx > 0) {
    out$slope <- sxy / sxx
    out$cov   <- sxy / dfw
    out$var   <- sxx / dfw
  }
  out
}


#' Group means, expanded back to the original length
#' @keywords internal
ave_by <- function(x, g, w = NULL) {
  if (is.null(w)) {
    s <- rowsum(x, g, reorder = FALSE)
    n <- rowsum(rep.int(1, length(x)), g, reorder = FALSE)
  } else {
    s <- rowsum(w * x, g, reorder = FALSE)
    n <- rowsum(w, g, reorder = FALSE)
  }
  (s / n)[match(g, as.integer(rownames(s)))]
}


#' Pseudo-treatment indicator for the placebo pass
#'
#' Implements SPEC 3.6. Flags the untreated rows that fall `gap+1 ... gap+k`
#' observed periods before their unit's first treated period. Period indexing
#' is ordinal over the distinct periods present in `rows` (SPEC 3.6.4).
#'
#' Errors if treatment is not absorbing, matching Stata's `_med2s_pseudotreat`.
#'
#' @param treated logical; the real treatment indicator.
#' @param unit,time integer-coded factors.
#' @param rows logical; the estimation sample.
#' @param gap,k integers; window offset and width.
#' @return logical vector: real treated rows OR pseudo-treat rows.
#' @keywords internal
pseudo_treat <- function(treated, unit, time, rows, gap = 1L, k = 3L) {
  if (gap < 0L || k < 1L) stop("gap must be >= 0 and k >= 1")

  tix <- rep(NA_integer_, length(time))
  tix[rows] <- as.integer(factor(time[rows]))

  first_tr <- rep(NA_integer_, max(unit))
  tr_rows <- rows & treated
  if (any(tr_rows)) {
    agg <- tapply(tix[tr_rows], unit[tr_rows], min)
    first_tr[as.integer(names(agg))] <- as.integer(agg)
  }
  aix <- first_tr[unit]

  bad <- rows & !treated & !is.na(aix) & tix > aix
  if (any(bad)) {
    stop("placebo requires absorbing treatment: ", sum(bad),
         " untreated row(s) occur after their unit's first treated period")
  }

  dp <- treated
  win <- rows & !treated & !is.na(aix) & (aix - tix) >= (gap + 1L) &
    (aix - tix) <= (gap + k)
  dp[win] <- TRUE
  dp
}


#' Cluster-robust SE of d = v1 - v0, for the signal test
#'
#' The R counterpart of Stata's `_med2s_sigse` (package 4.0/4.1.1). `d` is the
#' within-unit mediator variance the treatment adds: the treated-row moment
#' minus its placebo counterpart. It plays the role of a first stage in IV, and
#' `t_d = d / se(d)` asks whether it is distinguishable from zero.
#'
#' Influence of each row on `d`:
#' \deqn{\text{treated: } (r_1^2 - m_1)/df_1 \qquad \text{placebo: } -(r_0^2 - m_0)/df_0}
#'
#' **The centring matters.** `m1` and `m0` are the plain means of \eqn{r^2},
#' NOT `v1` and `v0`. Within demeaning estimates one parameter per unit, so
#' \eqn{\sum_i (r_i^2 - v_1) = -q_1 v_1 \neq 0}; centring at `v1` would add a
#' systematic offset to every cluster sum and inflate `se(d)`. With `m1` the
#' influences sum to zero, which is the correct influence function of
#' \eqn{v_1 = n_1 m_1 / (n_1 - q_1)}.
#'
#' First-stage estimation error is ignored. Stata's M6/M7 found the SE ~2.5%
#' low at ~136 clusters and ~10.5% low at ~34, reaching parity from ~700, so
#' below ~100 clusters the analytic flag is liberal and the bootstrap bound on
#' `d` is the one to read.
#'
#' @param r1,r0 partialled mediator residuals (full length; `NA` off-sample).
#' @param rows1,rows0 logical; treated and placebo moment samples.
#' @param df1,df0 degrees of freedom from the two [within_moments()] calls.
#' @param clvar cluster identifier (full length). Stata uses `cluster()` when
#'   given and the unit id otherwise.
#' @param w optional weights (full length; Stata 1.1.0): `d` uses weighted
#'   sums, each row's influence is `w (r^2 - m)/df` with `m` the weighted mean
#'   of `r^2`.
#' @return list with `d`, `se`, `G`.
#' @keywords internal
med2s_sigse <- function(r1, r0, rows1, rows0, df1, df0, clvar, w = NULL) {
  out <- list(d = NA_real_, se = NA_real_, G = NA_real_)

  e1 <- ifelse(rows1 & !is.na(r1), r1^2, NA_real_)
  e0 <- ifelse(rows0 & !is.na(r0), r0^2, NA_real_)
  k1 <- !is.na(e1)
  k0 <- !is.na(e0)
  n1 <- sum(k1); n0 <- sum(k0)

  if (n1 == 0L || n0 == 0L || !is.finite(df1) || !is.finite(df0) ||
      df1 <= 0 || df0 <= 0) {
    return(out)
  }

  w1 <- if (is.null(w)) rep.int(1, n1) else w[k1]
  w0 <- if (is.null(w)) rep.int(1, n0) else w[k0]
  if (is.null(w)) {
    m1 <- mean(e1[k1]); m0 <- mean(e0[k0])
    out$d <- sum(e1[k1]) / df1 - sum(e0[k0]) / df0
  } else {
    s1 <- sum(w1 * e1[k1]); s0 <- sum(w0 * e0[k0])
    m1 <- s1 / sum(w1); m0 <- s0 / sum(w0)
    out$d <- s1 / df1 - s0 / df0
  }

  # rows1 and rows0 are disjoint by construction (treated vs pseudo-treated)
  zi <- rep(NA_real_, length(r1))
  zi[k1] <- w1 * (e1[k1] - m1) / df1
  zi[k0] <- -w0 * (e0[k0] - m0) / df0

  keep <- !is.na(zi)
  g <- as.character(clvar)[keep]
  zg <- rowsum(zi[keep], g, reorder = FALSE)
  G <- nrow(zg)
  out$G <- G
  if (G > 1) out$se <- sqrt(G / (G - 1) * sum(zg^2))
  out
}


#' Rows dropped by anticipation(p)
#'
#' The R counterpart of Stata's `_med2s_antic`. Flags untreated rows within `p`
#' observed periods before their unit's first treated period. Those rows leave
#' the sample entirely -- both first stages and the estimation sample -- so
#' that unmodelled anticipation does not contaminate the counterfactual.
#'
#' The placebo window's gap is then counted from the end of this window
#' (`adjgap + p`), so pseudo-treated rows never overlap the rows dropped here.
#'
#' Same ordinal-index caveat as SPEC 3.6.4: a period absent from the whole
#' sample shifts the window.
#'
#' @param treated logical; the treatment indicator.
#' @param unit,time integer-coded factors.
#' @param rows logical; the current sample.
#' @param p integer; periods before adoption to exclude.
#' @return logical vector: `TRUE` for rows to drop.
#' @keywords internal
antic_rows <- function(treated, unit, time, rows, p) {
  if (p < 0L) stop("anticipation must be >= 0")
  if (p == 0L) return(rep(FALSE, length(treated)))

  tix <- rep(NA_integer_, length(time))
  tix[rows] <- as.integer(factor(time[rows]))

  first_tr <- rep(NA_integer_, max(unit))
  tr_rows <- rows & treated
  if (any(tr_rows)) {
    agg <- tapply(tix[tr_rows], unit[tr_rows], min)
    first_tr[as.integer(names(agg))] <- as.integer(agg)
  }
  aix <- first_tr[unit]

  bad <- rows & !treated & !is.na(aix) & tix > aix
  if (any(bad)) {
    stop("anticipation() requires absorbing treatment: ", sum(bad),
         " untreated row(s) occur after their unit's first treated period")
  }

  rows & !treated & !is.na(aix) & (aix - tix) >= 1L & (aix - tix) <= p
}
