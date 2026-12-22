# Argument checks and codes shared by papillon() and aglais(). The codes are those of papillon_api.h.

.losses <- c("gauss", "poisson", "bernoulli", "gamma", "negbin")
.loss_code <- c(gauss = 1L, poisson = 3L, bernoulli = 4L, gamma = 5L, negbin = 6L)
.methods <- c("papillon", "pelt", "op")
.method_code <- c(op = 0L, pelt = 1L, papillon = 2L)

is_scalar_number <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x)

# y as a double vector, checked against the support of the loss
check_data <- function(y, loss) {
  if (!is.numeric(y)) stop("'y' must be a numeric vector")
  if (length(y) < 1L) stop("'y' must have at least one observation")
  if (length(y) >= .Machine$integer.max) stop("'y' is too long")
  if (anyNA(y)) stop("'y' must not contain missing values")
  r <- range(y)
  if (!all(is.finite(r))) stop("'y' must not contain infinite values")
  bad <- switch(loss,
                gauss = FALSE,
                poisson = r[1] < 0,
                bernoulli = r[1] < 0 || r[2] > 1,
                gamma = r[1] <= 0,
                negbin = r[1] < 0)
  if (bad) stop(switch(loss,
                       poisson = "the poisson loss needs y >= 0",
                       bernoulli = "the bernoulli loss needs 0 <= y <= 1",
                       gamma = "the gamma loss needs y > 0",
                       negbin = "the negbin loss needs y >= 0"))
  if (!is.double(y)) y <- as.double(y)
  y
}

check_weights <- function(weights, n) {
  if (is.null(weights)) return(NULL)
  if (!is.numeric(weights) || length(weights) != n) stop("'weights' must be a numeric vector of the length of 'y'")
  if (anyNA(weights) || !all(is.finite(range(weights))) || min(weights) <= 0)
    stop("'weights' must be positive and finite")
  as.double(weights)
}

check_penalty <- function(penalty) {
  if (!is_scalar_number(penalty) || !is.finite(penalty) || penalty <= 0)
    stop("'penalty' must be a single positive number")
  as.double(penalty)
}

check_min_seg_len <- function(min_seg_len, n) {
  if (!is_scalar_number(min_seg_len) || min_seg_len < 1 || min_seg_len != round(min_seg_len))
    stop("'min_seg_len' must be a single integer >= 1")
  if (min_seg_len > n) stop("'min_seg_len' is larger than the number of observations")
  as.integer(min_seg_len)
}

# the prior of papillon(): list(mean, weight), with mean = 0 (not read by the C code) when weight = 0
check_prior <- function(prior_mean, prior_weight, loss, decay) {
  if (!is_scalar_number(prior_weight) || !is.finite(prior_weight) || prior_weight < 0)
    stop("'prior_weight' must be a single non-negative number")
  if (prior_weight == 0) return(list(mean = 0, weight = 0))
  if (is.null(prior_mean)) stop("'prior_mean' must be given when 'prior_weight' > 0")
  if (!is_scalar_number(prior_mean) || !is.finite(prior_mean)) stop("'prior_mean' must be a single finite number")
  bad <- switch(loss,
                gauss = FALSE,
                poisson = prior_mean < 0,
                bernoulli = prior_mean < 0 || prior_mean > 1,
                gamma = prior_mean <= 0,
                negbin = prior_mean < 0)
  if (bad) stop(switch(loss,
                       poisson = "the poisson loss needs prior_mean >= 0",
                       bernoulli = "the bernoulli loss needs 0 <= prior_mean <= 1",
                       gamma = "the gamma loss needs prior_mean > 0",
                       negbin = "the negbin loss needs prior_mean >= 0"))
  if (decay < 1) stop("the prior is not available with 'decay'")
  list(mean = as.double(prior_mean), weight = as.double(prior_weight))
}

# dispersion of the negative binomial loss when 'dispersion' is not given, as in gfpop and dust: the average
# over windows of 'window' observations (an incomplete last window is dropped) of m^2 / (v - m), with m and v
# the mean and variance of the window. Can be negative or infinite (windows with v <= m); NaN when y has
# fewer than 'window' observations. Internal: the value used is returned in the fit as 'dispersion'.
negbin_dispersion <- function(y, window = 100) {
  .Call(C_negbin_dispersion, as.double(y), as.integer(window))
}

# shape (gamma) or dispersion (negbin), passed to the C code as sup1; 0 otherwise
loss_parameter <- function(loss, y, shape, dispersion) {
  if (loss == "gamma") {
    if (!is_scalar_number(shape) || !is.finite(shape) || shape <= 0) stop("'shape' must be a single positive number")
    return(as.double(shape))
  }
  if (loss == "negbin") {
    if (is.null(dispersion)) {
      dispersion <- negbin_dispersion(y)
      if (!is.finite(dispersion) || dispersion <= 0)
        stop(sprintf("the estimated dispersion is %g, not a positive number: give 'dispersion'", dispersion))
    }
    if (!is_scalar_number(dispersion) || !is.finite(dispersion) || dispersion <= 0)
      stop("'dispersion' must be a single positive number")
    return(as.double(dispersion))
  }
  0
}
