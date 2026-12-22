# papillon (R) <img src="man/figures/logo.svg" align="right" height="150" alt="papillon logo" />

This package implements a changepoint and anomaly detection algorithm for univariate data, for a range of
losses: Gaussian (change in mean), Poisson, Bernoulli, gamma (change in scale) and negative binomial.

Technically, it solves Optimal Partitioning (OP) by dynamic programming, with a new exact pruning rule, the
**papillon** pruning ([Romano et al., 2026](https://arxiv.org/abs/2612.34762)). This rule discards a
candidate changepoint by comparing the means of the segments around it. In this way, it returns the same segmentation as well-known algorithms such as PELT and FPOP, in a time that grows roughly linearly with the length of the data, and it is simpler to extend to a new loss than functional (FPOP) or duality pruning (DUST). It also implements the CAPA model of collective and point anomalies, in the function `aglais()`.

The same C code is available from Python in the package `papillon-cpt` (folder `papillon_python_package`
of the GitHub repository), with the same functions and arguments.

## Installation

```r
# from the source package
install.packages("papillon_0.1.0.tar.gz", repos = NULL, type = "source")
# or from GitHub
remotes::install_github("guillemr/papillon", subdir = "papillon_R_package")
```

A C compiler is needed to install from source.

## Quick start

```r
library(papillon)
set.seed(1)
y <- c(rnorm(500, 0), rnorm(500, 2), rnorm(500, -1))
fit <- papillon(y, penalty = 2 * log(length(y)))
fit
#> papillon: gauss loss, method papillon, n = 1500, penalty = 14.63
#> 2 changepoints: 500 1000
#> segment means: 0.02264 1.95406 -1.00299
#> cost: 1607, candidates kept: 16
fit$changepoints   # last observation of each segment but the last
#> [1]  500 1000
```

## The model

`papillon()` finds the changepoints `0 < tau_1 < ... < tau_K < n` and segment parameters `mu_k` that
minimise the penalised cost

    F(n) = sum over segments k of  sum_{t in segment k} w_t * loss(y_t, mu_k)  +  penalty * K

The minimisation is exact. The `method` argument chooses the pruning: `"papillon"` (default), `"pelt"`,
or `"op"` (none). All three return the same segmentation; they differ only in speed.

| `loss` | model, parameter `mu` | `loss(y, mu)` |
|---|---|---|
| `"gauss"` | change in mean, unit variance | `(y - mu)^2` |
| `"poisson"` | change in rate, `y >= 0` | `mu - y log(mu)` |
| `"bernoulli"` | change in probability, `0 <= y <= 1` | `-y log(mu) - (1 - y) log(1 - mu)` |
| `"gamma"` | change in mean (scale), known `shape` k, `y > 0` | `k (y / mu + log(mu))` |
| `"negbin"` | change in mean, known `dispersion` phi, `y >= 0` | `(y + phi) log(mu + phi) - y log(mu) - phi log(phi)` |

The Gaussian loss assumes unit noise variance: divide `y` by an estimate of the noise standard deviation
first, for example `mad(diff(y)) / sqrt(2)`. A common choice of penalty is `2 * log(n)` for the Gaussian
loss and `log(n)` for the others (BIC). When `dispersion` is not given, it is estimated as in gfpop and
dust: the average, over windows of 100 observations, of `m^2 / (v - m)`, with `m` and `v` the mean and
variance of the window. The fit returns the value used as `dispersion`.

### Options

| Argument | Effect |
|---|---|
| `min_seg_len` | every segment has at least this many observations |
| `decay` | Gaussian loss with a mean that decays within each segment, `mu_t = decay * mu_(t-1)` (l0 spike inference on calcium imaging data) |
| `weights` | observation `t` counts `weights[t]` times (for example run-length encoded data) |
| `shape`, `dispersion` | the known parameter of the gamma and negative binomial losses |

### Output

| Element | Content |
|---|---|
| `changepoints` | the changepoints: segment `k` is `y[(tau[k-1] + 1):tau[k]]`, so each changepoint is the last observation of a segment, and the number of observations before the change |
| `means` | the estimated parameter of each segment (with `decay`: its value at the start of the segment) |
| `cost` | the minimum `F(n)` of the penalised cost |
| `n_candidates` | candidate changepoints still stored at the end, a measure of pruning (`"op"` keeps `n + 1`) |
| `candidates` | with `keep_candidates = TRUE`: the number of candidates evaluated at each step `t`, i.e. the size of the search space after pruning (papillon pruning, without `min_seg_len` or `decay`) |
| `dispersion` | with the negative binomial loss: the dispersion used, given or estimated |

## Anomaly detection (CAPA): `aglais()`

`aglais()` fits the CAPA model of collective and point anomalies (Fisch, Eckley and Fearnhead, 2022):
the data follow a baseline with known parameter `baseline`, except in collective anomalies (segments of at
least `min_seg_len` observations with their own parameter, penalty `penalty` each) and point anomalies
(single observations, penalty `penalty_point` each). It is exact, with papillon pruning.

```r
set.seed(2)
z <- rnorm(1000)
z[301:350] <- z[301:350] + 2
z[700] <- 8
aglais(z, penalty = 4 * log(1000), penalty_point = 3 * log(1000), min_seg_len = 10)
#> aglais: gauss loss, method papillon, n = 1000, baseline = 0, penalty = 27.63, penalty_point = 20.72
#> 1 collective anomaly
#>  start end  mean
#>    301 356 2.156
#> 1 point anomaly: 700
#> cost: 1075, candidates kept: 9
```

`collective` is a data frame with one row per anomaly, `y[start:end]`, and its estimated parameter;
`point` holds the positions of the point anomalies.

## Reference

Romano, G., Liehrmann, A., Fearnhead, P. and Rigaill, G. (2026). *Papillon: pruning dynamic programming for
univariate changepoint detection by comparing means.* [arXiv:2612.34762](https://arxiv.org/abs/2612.34762).

```bibtex
@article{romano2026papillon,
  title   = {Papillon: pruning dynamic programming for univariate changepoint detection by comparing means},
  author  = {Romano, Gaetano and Liehrmann, Arnaud and Fearnhead, Paul and Rigaill, Guillem},
  journal = {arXiv preprint arXiv:2612.34762},
  year    = {2026},
  doi     = {10.48550/arXiv.2612.34762}
}
```

## License

GPL (>= 3)
