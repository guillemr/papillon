#' Collective and point anomalies against a known baseline (CAPA model) with papillon pruning
#'
#' aglais detects anomalies in data that follow a baseline distribution with a known parameter
#' \eqn{\mu_0}, except in *collective anomalies*, segments of at least `min_seg_len` observations with their
#' own parameter, and *point anomalies*, single observations with their own parameter. This is the CAPA
#' model of Fisch, Eckley and Fearnhead (2022). With \eqn{F(0) = 0}, the optimal cost satisfies
#' \deqn{F(t) = \min\{F(t-1) + \gamma(y_t, \mu_0),\ F(t-1) + C(y_t) + \beta',\ \min_{\tau \le t - \ell} F(\tau) + C(y_{(\tau+1):t}) + \beta\}}{F(t) = min{ F(t-1) + loss at the baseline, F(t-1) + C(y_t) + penalty_point, min over tau <= t - min_seg_len of F(tau) + C(y_(tau+1):t) + penalty }}
#' where \eqn{C} is the segment cost of [papillon()], \eqn{\beta} = `penalty` and \eqn{\beta'} =
#' `penalty_point`. The minimisation is exact; papillon pruning applies to the collective anomalies.
#'
#' With the Gaussian loss on data standardised so that the baseline is \eqn{N(0, 1)}, this is the
#' objective of `anomaly::capa(type = "mean")` without a maximum segment length. CAPA's default penalties
#' are `penalty = 4 * log(n)` and `penalty_point = 3 * log(n)`, with `min_seg_len = 10`.
#'
#' @inheritParams papillon
#' @param penalty Penalty \eqn{\beta} per collective anomaly, a positive number.
#' @param penalty_point Penalty \eqn{\beta'} per point anomaly; `Inf` (the default) allows no point anomaly.
#' @param baseline Parameter \eqn{\mu_0} of the baseline distribution (default 0, for the Gaussian loss).
#' @param min_seg_len Minimum number of observations in a collective anomaly (default 1).
#'
#' @return An object of class `"aglais"`, a list with
#' \describe{
#'   \item{`collective`}{a data frame with one row per collective anomaly, `y[start:end]`, and its
#'     estimated parameter `mean`.}
#'   \item{`point`}{the positions of the point anomalies.}
#'   \item{`cost`}{the minimum \eqn{F(n)} of the penalised cost.}
#'   \item{`n_candidates`}{the number of candidate starts of a collective anomaly still stored at the end.}
#' }
#' and the arguments `n`, `penalty`, `penalty_point`, `baseline`, `loss`, `method`, `min_seg_len` and
#' `dispersion` (with the negative binomial loss, the dispersion used, given or estimated; `NULL` with the
#' other losses).
#'
#' @references Fisch, A. T. M., Eckley, I. A. and Fearnhead, P. (2022). A linear time method for the
#'   detection of collective and point anomalies. *Statistical Analysis and Data Mining*, 15(4), 494--508.
#'
#'   Romano, G., Liehrmann, A., Fearnhead, P. and Rigaill, G. (2026). Papillon: pruning dynamic
#'   programming for univariate changepoint detection by comparing means. \doi{10.48550/arXiv.2612.34762}
#'
#' @examples
#' set.seed(1)
#' y <- rnorm(1000)
#' y[301:350] <- y[301:350] + 2   # a collective anomaly
#' y[700] <- 8                    # a point anomaly
#' n <- length(y)
#' aglais(y, penalty = 4 * log(n), penalty_point = 3 * log(n), min_seg_len = 10)
#' @export
aglais <- function(y, penalty, penalty_point = Inf, baseline = 0,
                   loss = c("gauss", "poisson", "bernoulli", "gamma", "negbin"),
                   method = c("papillon", "pelt", "op"), min_seg_len = 1, shape = 1, dispersion = NULL,
                   weights = NULL) {
  loss <- match.arg(loss)
  method <- match.arg(method)
  y <- check_data(y, loss)
  n <- length(y)
  weights <- check_weights(weights, n)
  penalty <- check_penalty(penalty)
  if (!is_scalar_number(penalty_point) || penalty_point <= 0)
    stop("'penalty_point' must be a single positive number, or Inf")
  min_seg_len <- check_min_seg_len(min_seg_len, n)
  if (!is_scalar_number(baseline) || !is.finite(baseline)) stop("'baseline' must be a single number")
  ok <- switch(loss, gauss = TRUE, poisson = , gamma = , negbin = baseline > 0,
               bernoulli = baseline > 0 && baseline < 1)
  if (!ok) stop(sprintf("'baseline' is not a valid parameter of the %s loss", loss))
  sup1 <- loss_parameter(loss, y, shape, dispersion)

  r <- .Call(C_aglais, y, weights, penalty, as.double(penalty_point), as.double(baseline),
             .method_code[[method]], .loss_code[[loss]], sup1, min_seg_len)
  structure(list(collective = data.frame(start = r[[1]], end = r[[2]], mean = r[[3]]), point = r[[4]],
                 cost = r[[5]], n_candidates = r[[6]], n = n, penalty = penalty,
                 penalty_point = as.double(penalty_point), baseline = as.double(baseline), loss = loss,
                 method = method, min_seg_len = min_seg_len, dispersion = if (loss == "negbin") sup1 else NULL),
            class = "aglais")
}

#' @export
print.aglais <- function(x, digits = getOption("digits") - 3L, ...) {
  cat(sprintf("aglais: %s loss, method %s, n = %d, baseline = %s, penalty = %s, penalty_point = %s%s\n",
              x$loss, x$method, x$n, format(x$baseline, digits = digits), format(x$penalty, digits = digits),
              format(x$penalty_point, digits = digits),
              if (!is.null(x$dispersion)) sprintf(", dispersion = %s", format(x$dispersion, digits = digits)) else ""))
  k <- nrow(x$collective)
  cat(sprintf("%d collective anomal%s\n", k, if (k == 1) "y" else "ies"))
  if (k) print(utils::head(x$collective, 10), digits = digits, row.names = FALSE)
  if (k > 10) cat("...\n")
  p <- length(x$point)
  cat(sprintf("%d point anomal%s%s\n", p, if (p == 1) "y" else "ies",
              if (p) paste(":", paste(c(utils::head(x$point, 10), if (p > 10) "..."), collapse = " ")) else ""))
  cat(sprintf("cost: %s, candidates kept: %d\n", format(x$cost, digits = digits), x$n_candidates))
  invisible(x)
}
