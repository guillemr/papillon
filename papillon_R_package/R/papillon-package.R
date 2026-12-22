#' papillon: Pruned Dynamic Programming for Changepoint Detection by Comparing Means
#'
#' Exact penalised changepoint detection for univariate data: optimal partitioning with the papillon
#' pruning rule, for the Gaussian, Poisson, Bernoulli, gamma and negative binomial losses, with a minimum
#' segment length, a mean that decays within segments, weights, and the CAPA model of collective and point
#' anomalies.
#'
#' The main functions are [papillon()] and [aglais()].
#'
#' @references Romano, G., Liehrmann, A., Fearnhead, P. and Rigaill, G. (2026). Papillon: pruning dynamic
#'   programming for univariate changepoint detection by comparing means. \doi{10.48550/arXiv.2612.34762}
#'
#' @keywords internal
#' @useDynLib papillon, .registration = TRUE, .fixes = ""
"_PACKAGE"
