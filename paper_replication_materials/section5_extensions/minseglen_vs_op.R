# ------------------------------------------------------------------
# minseglen_vs_op.R: the check of Section 5.1 of the paper ("A minimum segment length"): on about 20,000
# random Gaussian and Poisson configurations, papillon with a minimum segment length returns the same
# segmentation as Optimal Partitioning (OP) with the same constraint.
#
# Each configuration draws, independently:
#   loss      Gaussian (change in mean, unit variance) or Poisson, with probability 1/2 each
#   n         uniform on 10..300
#   segments  1 to 10 true segments, at uniform random positions, with means uniform on (-3, 3)
#             (Gaussian) or rates uniform on (0.2, 8) (Poisson)
#   min_l     uniform on 1..min(20, n)
#   penalty   k log(n), k uniform on (0.1, 10)
# and runs OP, PELT and papillon with the minimum segment length (papillon::papillon with method "op", "pelt"
# and "papillon"). A configuration passes when the three return the same changepoints and the same optimal cost
# (to all.equal's tolerance), and every segment has at least min_l points.
#
#   Rscript minseglen_vs_op.R [n_config]      (default 20000, about 15 seconds on a laptop)
# Needs the R package papillon (../../papillon_R_package).
# ------------------------------------------------------------------

library(papillon)

args <- commandArgs(trailingOnly = TRUE)
n_config <- if (length(args)) as.integer(args[1]) else 20000L

one_config <- function() {
  loss <- sample(c("gauss", "poisson"), 1)
  n <- sample(10:300, 1)
  K <- sample(1:10, 1)
  ends <- sort(unique(c(sample(seq_len(n - 1), min(K - 1, n - 1)), n)))
  len <- diff(c(0, ends))
  if (loss == "gauss") {
    y <- rep(runif(length(len), -3, 3), times = len) + rnorm(n)
  } else {
    y <- rpois(n, rep(runif(length(len), 0.2, 8), times = len))
  }
  min_l <- sample(seq_len(min(20, n)), 1)
  penalty <- runif(1, 0.1, 10) * log(n)
  fit <- lapply(c(op = "op", pelt = "pelt", papillon = "papillon"), function(algo)
    papillon(y, penalty, loss = loss, method = algo, min_seg_len = min_l))
  same <- function(f) identical(f$changepoints, fit$op$changepoints) && isTRUE(all.equal(f$cost, fit$op$cost))
  seg_len <- diff(c(0, fit$papillon$changepoints, n))
  data.frame(loss = loss, n = n, min_l = min_l, penalty = penalty, ncp = length(fit$op$changepoints),
             binds = any(diff(c(0, papillon(y, penalty, loss = loss, method = "op")$changepoints, n)) < min_l),
             papillon_eq_op = same(fit$papillon), pelt_eq_op = same(fit$pelt),
             length_ok = all(seg_len >= min_l))
}

set.seed(51)
res <- do.call(rbind, lapply(seq_len(n_config), function(i) one_config()))

cat(sprintf("%d configurations (%d Gaussian, %d Poisson); the constraint binds in %d of them\n",
            nrow(res), sum(res$loss == "gauss"), sum(res$loss == "poisson"), sum(res$binds)))
cat(sprintf("papillon = OP (changepoints and cost): %d of %d\n", sum(res$papillon_eq_op), nrow(res)))
cat(sprintf("PELT     = OP (changepoints and cost): %d of %d\n", sum(res$pelt_eq_op), nrow(res)))
cat(sprintf("every segment of papillon has >= min_l points: %d of %d\n", sum(res$length_ok), nrow(res)))
bad <- res[!(res$papillon_eq_op & res$pelt_eq_op & res$length_ok), ]
if (nrow(bad)) {
  cat("\nConfigurations failing a check:\n")
  print(bad, row.names = FALSE)
  quit(status = 1)
}
cat("All checks passed.\n")
