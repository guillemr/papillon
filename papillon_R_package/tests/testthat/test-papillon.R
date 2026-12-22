simulate <- function(loss, n, seed) {
  set.seed(seed)
  len <- diff(c(0, sort(sample(seq_len(n - 1), 3)), n))
  switch(loss,
         gauss = rep(c(0, 3, -2, 1), times = len) + rnorm(n),
         poisson = rpois(n, rep(c(2, 6, 1, 4), times = len)),
         bernoulli = rbinom(n, 1, rep(c(0.1, 0.6, 0.3, 0.8), times = len)),
         gamma = rgamma(n, shape = 2, scale = rep(c(1, 4, 0.5, 2), times = len)),
         negbin = rnbinom(n, size = 3, mu = rep(c(2, 10, 0.5, 5), times = len)))
}
fit_all <- function(y, ...) lapply(c(op = "op", pelt = "pelt", papillon = "papillon"),
                                   function(m) papillon(y, ..., method = m))
expect_same_fit <- function(fits) {
  for (m in c("pelt", "papillon")) {
    expect_identical(fits[[m]]$changepoints, fits$op$changepoints)
    expect_equal(fits[[m]]$cost, fits$op$cost, tolerance = 1e-10)
    expect_equal(fits[[m]]$means, fits$op$means, tolerance = 1e-10)
  }
}

test_that("op, pelt and papillon return the same segmentation for every loss", {
  for (loss in c("gauss", "poisson", "bernoulli", "gamma", "negbin")) {
    for (seed in 1:5) {
      y <- simulate(loss, 300, seed)
      for (k in c(0.5, 2, 8)) {
        fits <- fit_all(y, penalty = k * log(300), loss = loss, shape = 2, dispersion = 3)
        expect_same_fit(fits)
        expect_equal(fits$op$n_candidates, 301L)
        expect_lte(fits$papillon$n_candidates, fits$pelt$n_candidates)
      }
    }
  }
})

test_that("a minimum segment length is respected and exact", {
  for (loss in c("gauss", "poisson")) {
    for (seed in 1:5) {
      y <- simulate(loss, 200, seed)
      for (m in c(2, 5, 20)) {
        fits <- fit_all(y, penalty = 0.5 * log(200), loss = loss, min_seg_len = m)
        expect_same_fit(fits)
        expect_true(all(diff(c(0, fits$papillon$changepoints, 200)) >= m))
      }
    }
  }
  y <- simulate("gauss", 200, 1)
  expect_identical(papillon(y, 10, min_seg_len = 1)$changepoints, papillon(y, 10)$changepoints)
})

test_that("the decay model is exact", {
  set.seed(3)
  n <- 500
  spikes <- rpois(n, 0.02)
  y <- as.numeric(stats::filter(spikes, 0.95, method = "recursive")) + rnorm(n, 0, 0.2)
  fits <- fit_all(y, penalty = 2, decay = 0.95)
  expect_same_fit(fits)
  expect_identical(papillon(y, 2, decay = 1)$changepoints, papillon(y, 2)$changepoints)
})

test_that("cost is the penalised cost of the paper and means are the segment estimates", {
  y <- simulate("gauss", 400, 7)
  fit <- papillon(y, penalty = 10)
  seg <- rep(seq_along(fit$means), times = diff(c(0, fit$changepoints, 400)))
  expect_equal(fit$means, as.numeric(tapply(y, seg, mean)))
  expect_equal(fit$cost, sum((y - fit$means[seg])^2) + 10 * length(fit$changepoints))

  x <- simulate("poisson", 400, 7)
  fit <- papillon(x, penalty = 5, loss = "poisson")
  seg <- rep(seq_along(fit$means), times = diff(c(0, fit$changepoints, 400)))
  mu <- fit$means[seg]
  expect_equal(fit$cost, sum(mu - x * log(mu)) + 5 * length(fit$changepoints))
})

test_that("weights act as repeated observations", {
  y <- simulate("gauss", 300, 2)
  expect_identical(papillon(y, 12, weights = rep(1, 300))$changepoints, papillon(y, 12)$changepoints)
  # doubling every weight doubles every segment cost: the same as halving the penalty
  f2 <- papillon(y, 12, weights = rep(2, 300))
  f1 <- papillon(y, 6)
  expect_identical(f2$changepoints, f1$changepoints)
  expect_equal(f2$cost, 2 * f1$cost)
  w <- sample(1:4, 300, replace = TRUE)
  expect_same_fit(fit_all(y, penalty = 12, weights = w))
})

test_that("integer data and the defaults work", {
  x <- simulate("poisson", 300, 4)
  expect_type(x, "integer")
  expect_s3_class(papillon(x, log(300), loss = "poisson"), "papillon")
  nb <- simulate("negbin", 3000, 4)
  f <- papillon(nb, log(3000), loss = "negbin")
  expect_equal(f$dispersion, negbin_dispersion(nb))
  expect_identical(f$changepoints, papillon(nb, log(3000), loss = "negbin", dispersion = f$dispersion)$changepoints)
  expect_equal(papillon(nb, log(3000), loss = "negbin", dispersion = 2.5)$dispersion, 2.5)
  expect_equal(aglais(nb, 3 * log(3000), baseline = mean(nb), loss = "negbin")$dispersion, f$dispersion)
  expect_null(papillon(x, log(300), loss = "poisson")$dispersion)
  expect_null(aglais(x, 3 * log(300), baseline = 4, loss = "poisson")$dispersion)
  expect_output(print(f), "dispersion = ")
  expect_output(print(papillon(simulate("gauss", 100, 1), 10)), "changepoints")
})

test_that("invalid arguments are rejected", {
  y <- rnorm(50)
  expect_error(papillon(y), "penalty")
  expect_error(papillon(y, -1), "penalty")
  expect_error(papillon(c(y, NA), 1), "missing")
  expect_error(papillon(c(y, Inf), 1), "infinite")
  expect_error(papillon(y, 1, loss = "poisson"), "y >= 0")
  expect_error(papillon(abs(y) + 1, 1, loss = "bernoulli"), "0 <= y <= 1")
  expect_error(papillon(y, 1, min_seg_len = 0), "min_seg_len")
  expect_error(papillon(y, 1, min_seg_len = 51), "min_seg_len")
  expect_error(papillon(y, 1, decay = 1.5), "decay")
  expect_error(papillon(abs(y) + 1, 1, loss = "gamma", decay = 0.9), "gauss")
  expect_error(papillon(y, 1, decay = 0.9, min_seg_len = 3), "min_seg_len")
  expect_error(papillon(y, 1, weights = rep(-1, 50)), "weights")
  expect_error(papillon(rbinom(500, 10, 0.5), 1, loss = "negbin"), "dispersion")   # under-dispersed: negative estimate
})

test_that("negbin_dispersion is the window estimate of gfpop and dust", {
  set.seed(5)
  y <- rnbinom(1050, size = 3, mu = 5)
  m <- matrix(y[1:1000], nrow = 100)
  mu <- colMeans(m); v <- apply(m, 2, var)
  expect_equal(negbin_dispersion(y), mean(mu^2 / (v - mu)))
  expect_true(is.nan(negbin_dispersion(1:10)))
})

test_that("keep_candidates returns the per-step counts and changes nothing else", {
  y <- simulate("gauss", 2000, 3)
  f0 <- papillon(y, 20)
  f1 <- papillon(y, 20, keep_candidates = TRUE)
  expect_null(f0$candidates)
  expect_identical(f1$changepoints, f0$changepoints)
  expect_identical(f1$cost, f0$cost)
  expect_length(f1$candidates, 2000)
  expect_identical(f1$candidates[1], 1L)             # F(1): only tau = 0
  expect_true(all(f1$candidates >= 1 & f1$candidates <= seq_len(2000)))
  expect_lt(mean(f1$candidates), 50)
  expect_error(papillon(y, 20, method = "pelt", keep_candidates = TRUE), "keep_candidates")
  expect_error(papillon(y, 20, min_seg_len = 5, keep_candidates = TRUE), "keep_candidates")
})

# ---- prior ----

# optimal partitioning in plain R, with the segment cost of papillon() with a prior: n0 pseudo-observations at mu0,
# and the term n0 (gamma(mu0, mu) - gamma(mu0, mu0~)), mu0~ = mu0 in the box of the segment estimates
brute_force_prior <- function(y, penalty, loss, mu0, n0) {
  n <- length(y)
  box <- if (loss == "gauss") c(-Inf, Inf) else range(y)
  clamp <- function(m) min(max(m, box[1]), box[2])
  gam <- switch(loss,
                gauss = function(y, mu) (y - mu)^2,
                poisson = function(y, mu) mu - ifelse(y == 0, 0, y * log(mu)))
  seg_cost <- function(x) {
    mu <- clamp((sum(x) + n0 * mu0) / (length(x) + n0))
    sum(gam(x, mu)) + n0 * (gam(mu0, mu) - gam(mu0, clamp(mu0)))
  }
  F <- c(-penalty, rep(Inf, n)); last <- integer(n)
  for (t in seq_len(n)) for (s in 0:(t - 1)) {
    v <- F[s + 1] + seg_cost(y[(s + 1):t]) + penalty
    if (v < F[t + 1]) { F[t + 1] <- v; last[t] <- s }
  }
  cp <- integer(0); t <- n
  while (last[t] > 0) { cp <- c(last[t], cp); t <- last[t] }
  list(changepoints = cp, cost = F[n + 1])
}

test_that("a prior of weight 0 is no prior", {
  y <- simulate("gauss", 300, 1)
  expect_identical(papillon(y, 10, prior_mean = 5, prior_weight = 0), papillon(y, 10))
  x <- simulate("poisson", 300, 1)
  expect_identical(papillon(x, 5, loss = "poisson", min_seg_len = 4, prior_weight = 0),
                   papillon(x, 5, loss = "poisson", min_seg_len = 4))
})

test_that("op, pelt and papillon return the same segmentation with a prior", {
  mu0 <- c(gauss = -1, poisson = 3, bernoulli = 0.5, gamma = 2, negbin = 4)
  far <- c(gauss = 25, poisson = 100, bernoulli = 1, gamma = 1e3, negbin = 100)
  for (loss in names(mu0)) {
    for (seed in 1:3) {
      y <- simulate(loss, 300, seed)
      for (k in c(0.5, 2, 8)) for (m0 in c(mu0[[loss]], far[[loss]])) for (n0 in c(0.5, 10)) {
        expect_same_fit(fit_all(y, penalty = k * log(300), loss = loss, shape = 2, dispersion = 3,
                                prior_mean = m0, prior_weight = n0))
      }
    }
  }
  for (loss in c("gauss", "poisson")) {
    y <- simulate(loss, 200, 4)
    expect_same_fit(fit_all(y, penalty = log(200), loss = loss, min_seg_len = 5, prior_mean = mu0[[loss]],
                            prior_weight = 5))
    expect_same_fit(fit_all(y, penalty = log(200), loss = loss, weights = rep(1:2, 100), prior_mean = 30,
                            prior_weight = 2))
  }
})

test_that("with a prior, cost and means are those of the prior model, on the scale of the penalty", {
  y <- simulate("gauss", 60, 2)
  for (pr in list(c(0, 3), c(2, 1), c(-20, 0.5))) {
    fit <- papillon(y, 8, prior_mean = pr[1], prior_weight = pr[2])
    bf <- brute_force_prior(y, 8, "gauss", pr[1], pr[2])
    expect_identical(fit$changepoints, bf$changepoints)
    expect_equal(fit$cost, bf$cost)
    seg <- rep(seq_along(fit$means), times = diff(c(0, fit$changepoints, 60)))
    expect_equal(fit$means, as.numeric((tapply(y, seg, sum) + pr[2] * pr[1]) / (tabulate(seg) + pr[2])))
    expect_equal(fit$cost, sum((y - fit$means[seg])^2) + pr[2] * sum((fit$means - pr[1])^2) +
                   8 * length(fit$changepoints))
  }
  x <- simulate("poisson", 60, 2)
  for (pr in list(c(3, 2), c(50, 1))) {   # 50 is above max(x): the prior term vanishes at max(x)
    fit <- papillon(x, 4, loss = "poisson", prior_mean = pr[1], prior_weight = pr[2])
    expect_equal(fit$cost, brute_force_prior(x, 4, "poisson", pr[1], pr[2])$cost)
  }
})

test_that("with a prior, the geometric rule stays on", {
  # prior_weight * prior_mean^2 = 500 is far above the penalty: without the correction of the penalty, the
  # effective penalty would be negative and the C code would switch the geometric rule off
  y <- simulate("gauss", 3000, 5)
  fit <- papillon(y, 2 * log(3000), prior_mean = 10, prior_weight = 5, keep_candidates = TRUE)
  expect_lt(mean(fit$candidates), 50)
  expect_output(print(fit), "prior mean 10, weight 5")
})

test_that("invalid priors are rejected", {
  y <- rnorm(50)
  expect_error(papillon(y, 1, prior_weight = -1), "prior_weight")
  expect_error(papillon(y, 1, prior_weight = 2), "prior_mean")
  expect_error(papillon(y, 1, prior_mean = NA, prior_weight = 2), "prior_mean")
  expect_error(papillon(abs(y), 1, loss = "poisson", prior_mean = -1, prior_weight = 2), "prior_mean >= 0")
  expect_error(papillon(rbinom(50, 1, 0.5), 1, loss = "bernoulli", prior_mean = 2, prior_weight = 2), "prior_mean <= 1")
  expect_error(papillon(abs(y) + 1, 1, loss = "gamma", prior_mean = 0, prior_weight = 2), "prior_mean > 0")
  expect_error(papillon(y, 1, decay = 0.9, prior_mean = 0, prior_weight = 2), "decay")
})
