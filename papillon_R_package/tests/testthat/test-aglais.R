anomalous <- function(seed, n = 600) {
  set.seed(seed)
  y <- rnorm(n)
  y[101:150] <- y[101:150] + 2
  y[400:430] <- y[400:430] - 1.5
  y[300] <- 7
  y
}

test_that("op, pelt and papillon return the same anomalies", {
  for (seed in 1:5) {
    y <- anomalous(seed)
    for (m in c(1, 5)) {
      fits <- lapply(c(op = "op", pelt = "pelt", papillon = "papillon"), function(meth)
        aglais(y, penalty = 4 * log(600), penalty_point = 3 * log(600), min_seg_len = m, method = meth))
      for (meth in c("pelt", "papillon")) {
        expect_identical(fits[[meth]]$collective, fits$op$collective)
        expect_identical(fits[[meth]]$point, fits$op$point)
        expect_equal(fits[[meth]]$cost, fits$op$cost, tolerance = 1e-10)
      }
    }
  }
  x <- rpois(500, 3); x[200:260] <- rpois(61, 8)
  f <- lapply(c("op", "papillon"), function(meth)
    aglais(x, penalty = 4 * log(500), penalty_point = 3 * log(500), baseline = 3, loss = "poisson", method = meth))
  expect_identical(f[[1]]$collective, f[[2]]$collective)
})

test_that("aglais finds the planted anomalies, and its cost is the penalised cost", {
  y <- anomalous(1)
  n <- length(y)
  fit <- aglais(y, penalty = 4 * log(n), penalty_point = 3 * log(n), min_seg_len = 10)
  expect_equal(nrow(fit$collective), 2)
  expect_true(abs(fit$collective$start[1] - 101) <= 3 && abs(fit$collective$end[1] - 150) <= 3)
  expect_true(300 %in% fit$point)
  mu <- rep(0, n)
  for (i in seq_len(nrow(fit$collective))) {
    idx <- fit$collective$start[i]:fit$collective$end[i]
    expect_equal(fit$collective$mean[i], mean(y[idx]))
    mu[idx] <- mean(y[idx])
  }
  mu[fit$point] <- y[fit$point]
  expect_equal(fit$cost, sum((y - mu)^2) + 4 * log(n) * nrow(fit$collective) + 3 * log(n) * length(fit$point))
  expect_length(aglais(y, penalty = 4 * log(n), min_seg_len = 10)$point, 0)   # penalty_point = Inf
  expect_output(print(fit), "collective")
})

test_that("invalid arguments are rejected", {
  expect_error(aglais(rpois(50, 2), 5, loss = "poisson"), "baseline")
  expect_error(aglais(rnorm(50), 5, penalty_point = -1), "penalty_point")
})
