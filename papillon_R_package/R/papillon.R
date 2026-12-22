#' Optimal changepoint detection with papillon pruning
#'
#' Finds the segmentation of `y` that minimises the penalised cost
#' \deqn{F(n) = \sum_{k=1}^{K+1} \sum_{t=\tau_{k-1}+1}^{\tau_k} w_t\,\gamma(y_t, \mu_k) + \beta K}{F(n) = sum over segments of the segment cost + penalty * K}
#' over the number of changes \eqn{K}, the changepoints \eqn{0 < \tau_1 < \dots < \tau_K < n} and the
#' segment parameters \eqn{\mu_k}. The minimisation is exact: dynamic programming (optimal partitioning),
#' with the papillon pruning rule, which discards a candidate changepoint when the means of the segments
#' around it show it cannot start the last segment of an optimal segmentation. PELT pruning and no pruning
#' (OP) are available for comparison; the three methods return the same segmentation.
#'
#' @section Losses:
#' The loss \eqn{\gamma(y, \mu)} of an observation \eqn{y} in a segment with parameter \eqn{\mu} (the
#' negative log-likelihood, up to terms that depend on \eqn{y} only):
#' \tabular{lll}{
#'   `loss` \tab model, parameter \eqn{\mu} \tab \eqn{\gamma(y, \mu)} \cr
#'   `"gauss"` \tab change in mean, unit variance \tab \eqn{(y - \mu)^2} \cr
#'   `"poisson"` \tab change in rate, \eqn{y \ge 0} \tab \eqn{\mu - y \log \mu} \cr
#'   `"bernoulli"` \tab change in probability, \eqn{0 \le y \le 1} \tab \eqn{-y \log \mu - (1 - y) \log(1 - \mu)} \cr
#'   `"gamma"` \tab change in mean (scale) with known `shape` \eqn{k}, \eqn{y > 0} \tab \eqn{k (y / \mu + \log \mu)} \cr
#'   `"negbin"` \tab change in mean with known `dispersion` \eqn{\phi}, \eqn{y \ge 0} \tab \eqn{(y + \phi) \log(\mu + \phi) - y \log \mu - \phi \log \phi}
#' }
#' The Gaussian loss assumes unit noise variance: divide `y` by an estimate of the noise standard
#' deviation first, for example `mad(diff(y)) / sqrt(2)`. A common choice of penalty is
#' `2 * log(length(y))` for the Gaussian loss and `log(length(y))` for the others (BIC).
#'
#' @section Extensions:
#' * `min_seg_len`: every segment has at least `min_seg_len` observations.
#' * `decay`: Gaussian loss with a mean that decays geometrically within each segment,
#'   \eqn{\mu_t = \rho\, \mu_{t-1}} with \eqn{\rho} = `decay`, as in \eqn{\ell_0} spike inference on calcium
#'   imaging data (Jewell et al., 2020). Not available with `min_seg_len > 1`.
#' * `weights`: observation \eqn{t} counts \eqn{w_t} times, for example run-length encoded data.
#' * `prior_mean`, `prior_weight`: a prior on the segment parameters (see Prior).
#' * [aglais()]: collective and point anomalies against a known baseline (the CAPA model).
#'
#' @section Prior:
#' With `prior_weight` \eqn{= n_0 > 0}, every segment receives \eqn{n_0} pseudo-observations equal to
#' `prior_mean` \eqn{= \mu_0}, a conjugate prior that shrinks each segment estimate towards \eqn{\mu_0}: the
#' estimate of a segment becomes \eqn{(\sum_t w_t y_t + n_0 \mu_0) / (\sum_t w_t + n_0)}. The cost of each
#' segment then gains the term
#' \deqn{n_0 \{\gamma(\mu_0, \mu_k) - \gamma(\mu_0, \tilde\mu_0)\},}{n0 * (gamma(mu0, mu_k) - gamma(mu0, mu0~)),}
#' where \eqn{\tilde\mu_0} is \eqn{\mu_0} brought into the range of `y` (\eqn{\tilde\mu_0 = \mu_0} for the
#' Gaussian loss, and for the other losses when \eqn{\mu_0} is in the range of `y`, as the segment parameters
#' are). For the Gaussian loss this term is \eqn{n_0 (\mu_k - \mu_0)^2}. The term is never negative and vanishes
#' at \eqn{\mu_k = \tilde\mu_0}, so `penalty` keeps its meaning: a change costs at least `penalty`, as without a
#' prior, and the same penalty can be used with or without a prior. The prior is not available with `decay`,
#' and has no effect on the exactness of the three methods.
#'
#' @param y Numeric vector of observations.
#' @param penalty Penalty \eqn{\beta} per change, a positive number.
#' @param loss Loss function: `"gauss"` (default), `"poisson"`, `"bernoulli"`, `"gamma"` or `"negbin"`
#'   (see Losses).
#' @param method Pruning: `"papillon"` (default), `"pelt"` or `"op"` (no pruning).
#' @param min_seg_len Minimum number of observations in a segment (default 1, no constraint).
#' @param decay Decay \eqn{\rho \in (0, 1]} of the mean within a segment (Gaussian loss only). The default,
#'   1, is no decay.
#' @param shape Shape of the gamma loss (default 1: the exponential distribution).
#' @param dispersion Dispersion (size) \eqn{\phi} of the negative binomial loss. By default it is estimated
#'   as in the packages gfpop and dust: `y` is cut into windows of 100 observations (an incomplete last
#'   window is dropped), and \eqn{\phi} is the average over the windows of \eqn{m^2 / (v - m)}, with \eqn{m}
#'   and \eqn{v} the mean and variance of the window. A window that is not over-dispersed (\eqn{v \le m})
#'   makes a negative or infinite contribution: when the estimate is not a positive number, an error asks
#'   for `dispersion`. The value used is returned as `dispersion`.
#' @param weights Optional positive weights, one per observation.
#' @param keep_candidates If `TRUE`, also return the number of candidate changepoints evaluated at each step
#'   (default `FALSE`). Available for `method = "papillon"` without `min_seg_len` or `decay`. The default
#'   runs the same algorithm without the counting.
#' @param prior_mean Prior mean \eqn{\mu_0} of the segment parameters, in the support of the loss. Needed
#'   when `prior_weight > 0` (see Prior).
#' @param prior_weight Weight \eqn{n_0 \ge 0} of the prior, a number of pseudo-observations (in the unit of
#'   `weights`). The default, 0, is no prior.
#'
#' @return An object of class `"papillon"`, a list with
#' \describe{
#'   \item{`changepoints`}{the changepoints \eqn{\tau_1 < \dots < \tau_K}: segment \eqn{k} is
#'     `y[(tau[k-1] + 1):tau[k]]`, i.e. each changepoint is the last observation of a segment (and the
#'     number of observations before the change).}
#'   \item{`means`}{the estimated parameter \eqn{\mu_k} of each of the \eqn{K + 1} segments (with `decay`:
#'     its value at the start of the segment; with a prior: the shrunk estimate).}
#'   \item{`cost`}{the minimum \eqn{F(n)} of the penalised cost (with a prior, including the prior terms).}
#'   \item{`n_candidates`}{the number of candidate changepoints still stored at the end, a measure of
#'     pruning (`"op"` keeps all \eqn{n + 1}).}
#'   \item{`candidates`}{with `keep_candidates = TRUE`, an integer vector of length \eqn{n}: element
#'     \eqn{t} is the number of candidate changepoints whose cost is evaluated to compute \eqn{F(t)}, i.e.
#'     the size of the search space after pruning; `NULL` otherwise.}
#' }
#' and the arguments `n`, `penalty`, `loss`, `method`, `min_seg_len`, `decay`, `prior_mean` (`NULL` without
#' a prior), `prior_weight` and `dispersion` (with the negative binomial loss, the dispersion used, given or
#' estimated; `NULL` with the other losses).
#'
#' @references Romano, G., Liehrmann, A., Fearnhead, P. and Rigaill, G. (2026). Papillon: pruning dynamic
#'   programming for univariate changepoint detection by comparing means. \doi{10.48550/arXiv.2612.34762}
#'
#'   Jewell, S. W., Hocking, T. D., Fearnhead, P. and Witten, D. M. (2020). Fast nonconvex deconvolution of
#'   calcium imaging data. *Biostatistics*, 21(4), 709--726.
#'
#' @seealso [aglais()] for anomalies.
#'
#' @examples
#' set.seed(1)
#' y <- c(rnorm(500, 0), rnorm(500, 2), rnorm(500, -1))
#' fit <- papillon(y, penalty = 2 * log(length(y)))
#' fit
#' fit$changepoints
#'
#' # counts, and a minimum segment length
#' x <- rpois(1000, rep(c(2, 6), each = 500))
#' papillon(x, penalty = log(1000), loss = "poisson", min_seg_len = 10)$changepoints
#'
#' # PELT and OP return the same segmentation
#' identical(papillon(y, 15, method = "pelt")$changepoints, papillon(y, 15)$changepoints)
#'
#' # candidates evaluated per step: a handful, against t for no pruning
#' mean(papillon(y, 15, keep_candidates = TRUE)$candidates)
#'
#' # a prior: 20 pseudo-observations at 0 in every segment, with the same penalty
#' papillon(y, 2 * log(length(y)), prior_mean = 0, prior_weight = 20)
#' @export
papillon <- function(y, penalty, loss = c("gauss", "poisson", "bernoulli", "gamma", "negbin"),
                     method = c("papillon", "pelt", "op"), min_seg_len = 1, decay = 1, shape = 1,
                     dispersion = NULL, weights = NULL, keep_candidates = FALSE, prior_mean = NULL,
                     prior_weight = 0) {
  loss <- match.arg(loss)
  method <- match.arg(method)
  y <- check_data(y, loss)
  n <- length(y)
  weights <- check_weights(weights, n)
  penalty <- check_penalty(penalty)
  min_seg_len <- check_min_seg_len(min_seg_len, n)
  if (!is_scalar_number(decay) || !(decay > 0 && decay <= 1)) stop("'decay' must be a single number in (0, 1]")
  if (decay < 1 && loss != "gauss") stop("'decay' is only available for the gauss loss")
  if (decay < 1 && min_seg_len > 1) stop("'decay' is not available with 'min_seg_len' > 1")
  if (!(isTRUE(keep_candidates) || isFALSE(keep_candidates))) stop("'keep_candidates' must be TRUE or FALSE")
  if (keep_candidates && (method != "papillon" || min_seg_len > 1 || decay < 1))
    stop("'keep_candidates' is available for method \"papillon\" without 'min_seg_len' or 'decay'")
  prior <- check_prior(prior_mean, prior_weight, loss, decay)
  sup1 <- loss_parameter(loss, y, shape, dispersion)

  r <- .Call(C_papillon, y, weights, penalty, .method_code[[method]], .loss_code[[loss]], sup1, min_seg_len,
             as.double(decay), prior$mean, prior$weight, keep_candidates)
  structure(list(changepoints = r[[1]], means = r[[2]], cost = r[[3]], n_candidates = r[[4]],
                 candidates = r[[5]], n = n, penalty = penalty, loss = loss, method = method,
                 min_seg_len = min_seg_len, decay = as.double(decay),
                 prior_mean = if (prior$weight > 0) prior$mean else NULL, prior_weight = prior$weight,
                 dispersion = if (loss == "negbin") sup1 else NULL),
            class = "papillon")
}

#' @export
print.papillon <- function(x, digits = getOption("digits") - 3L, ...) {
  k <- length(x$changepoints)
  cat(sprintf("papillon: %s loss, method %s, n = %d, penalty = %s%s%s%s%s\n", x$loss, x$method, x$n,
              format(x$penalty, digits = digits),
              if (!is.null(x$dispersion)) sprintf(", dispersion = %s", format(x$dispersion, digits = digits)) else "",
              if (x$min_seg_len > 1) sprintf(", min_seg_len = %d", x$min_seg_len) else "",
              if (x$decay < 1) sprintf(", decay = %s", format(x$decay, digits = digits)) else "",
              if (isTRUE(x$prior_weight > 0))
                sprintf(", prior mean %s, weight %s", format(x$prior_mean, digits = digits),
                        format(x$prior_weight, digits = digits)) else ""))
  show <- function(v) paste(c(format(utils::head(v, 10), digits = digits, trim = TRUE), if (length(v) > 10) "..."),
                            collapse = " ")
  cat(sprintf("%d changepoint%s%s\n", k, if (k == 1) "" else "s", if (k) paste(":", show(x$changepoints)) else ""))
  cat(sprintf("segment %s: %s\n", if (x$decay < 1) "starting values" else "means", show(x$means)))
  cat(sprintf("cost: %s, candidates kept: %d\n", format(x$cost, digits = digits), x$n_candidates))
  invisible(x)
}
