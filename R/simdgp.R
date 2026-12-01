#' Simulate a staggered panel with a known mediation mechanism
#'
#' The R counterpart of `med2s_simdgp.do`, reduced to what the validation
#' tests need. The mediator is shifted by treatment; the outcome responds to
#' the mediator's *deviation from its own counterfactual trajectory* and to a
#' direct effect.
#'
#' Writing \eqn{S_{it}} for the treatment-induced shift and \eqn{\eta_{it}}
#' for the mediator's ordinary variation,
#'
#' \deqn{M_{it} = \alpha^M_i + \gamma^M_t + S_{it} D_{it} + \eta_{it}}
#' \deqn{Y_{it} = \alpha^Y_i + \gamma^Y_t + b_S S_{it} D_{it} + b_N \eta_{it} + \delta D_{it} + \varepsilon_{it}}
#'
#' with \eqn{S_{it} = a + s_{it}}, \eqn{s_{it} \sim N(0, \texttt{sd\_shift})}.
#' The true indirect effect is \eqn{a \cdot b_S}, the direct effect is
#' \eqn{\delta}, and the total is \eqn{a b_S + \delta}.
#'
#' **`sd_shift` must be nonzero for the b-path to be estimable.** The
#' headline b-path is a within-unit slope on treated rows, so a shift that is
#' constant within unit contributes no variance to it: with `sd_shift = 0`,
#' the within slope identifies `b_noise` alone, whatever `b` is. This is the
#' same reason the Stata DGP needed a window-localised mediator-outcome
#' covariance rather than only a mean shift.
#'
#' The gap between `b` and `b_noise` is what the placebo-moment adjustment
#' corrects. The raw treated-row slope estimates the variance-weighted mix
#' \eqn{(b_S \mathrm{var} S + b_N \mathrm{var} \eta)/(\mathrm{var} S + \mathrm{var} \eta)};
#' placebo rows identify the \eqn{\eta} side, and the adjusted slope recovers
#' \eqn{b_S}.
#'
#' @param n_units,n_periods panel dimensions.
#' @param cohorts adoption periods to assign in rotation; `Inf` for a
#'   never-treated cohort.
#' @param a mean treatment-induced shift in the mediator (the a-path).
#' @param b slope of the outcome on the treatment-induced shift (\eqn{b_S},
#'   the estimand the b-path targets).
#' @param delta direct effect of treatment on the outcome.
#' @param b_noise slope of the outcome on the mediator's ordinary variation
#'   (\eqn{b_N}). Nonzero and different from `b` is what biases the
#'   unadjusted b-path.
#' @param sd_shift dispersion of the treatment-induced shift across
#'   (unit, period). Must be > 0 for the within b-path to be identified.
#' @param sd_eta,sd_eps mediator and outcome noise.
#' @param n_clusters optional number of clusters; units are assigned to
#'   clusters in blocks and adoption is constant within cluster.
#' @param seed RNG seed.
#' @return a data frame with `unit`, `time`, `cluster`, `adopt`, `treat`,
#'   `M`, `Y`, and the true components.
#' @export
med2s_simdgp <- function(n_units = 60, n_periods = 10,
                         cohorts = c(5, 7, Inf),
                         a = 0.5, b = 0.8, delta = 1.0, b_noise = 0,
                         sd_shift = 1, sd_eta = 1, sd_eps = 1,
                         n_clusters = NULL, seed = 1) {
  set.seed(seed)

  if (is.null(n_clusters)) {
    adopt_u <- rep_len(cohorts, n_units)
    clus_u  <- seq_len(n_units)
  } else {
    clus_u <- rep_len(seq_len(n_clusters), n_units)
    adopt_c <- rep_len(cohorts, n_clusters)
    adopt_u <- adopt_c[clus_u]
  }

  d <- expand.grid(time = seq_len(n_periods), unit = seq_len(n_units))
  d <- d[order(d$unit, d$time), c("unit", "time")]
  rownames(d) <- NULL

  d$cluster <- clus_u[d$unit]
  d$adopt   <- adopt_u[d$unit]
  d$treat   <- d$time >= d$adopt

  aM <- stats::rnorm(n_units);   gM <- stats::rnorm(n_periods)
  aY <- stats::rnorm(n_units);   gY <- stats::rnorm(n_periods)

  eta <- stats::rnorm(nrow(d), sd = sd_eta)
  eps <- stats::rnorm(nrow(d), sd = sd_eps)

  # S varies over (unit, period) so that it carries within-unit variance on
  # treated rows; centred on `a`, so the a-path is still `a`.
  S <- a + stats::rnorm(nrow(d), sd = sd_shift)
  shift <- S * d$treat

  d$M <- aM[d$unit] + gM[d$time] + shift + eta

  # Y responds to the treatment-induced shift with slope b, and to the
  # mediator's ordinary variation with slope b_noise.
  d$Y <- aY[d$unit] + gY[d$time] + b * shift + b_noise * eta +
    delta * d$treat + eps

  d$S <- S
  d$eta <- eta

  attr(d, "truth") <- list(a = a, b = b, delta = delta, b_noise = b_noise,
                           sd_shift = sd_shift, sd_eta = sd_eta,
                           nie = a * b, nde = delta, total = a * b + delta)
  d
}
