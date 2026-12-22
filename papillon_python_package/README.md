# papillon-cpt (Python) <img src="https://raw.githubusercontent.com/guillemr/papillon/main/papillon_R_package/man/figures/logo.svg" align="right" height="150" alt="papillon logo" />

This package implements a changepoint and anomaly detection algorithm for univariate data, for a range of
losses: Gaussian (change in mean), Poisson, Bernoulli, gamma (change in scale) and negative binomial.

Technically, it solves Optimal Partitioning (OP) by dynamic programming, with a new exact pruning rule, the
**papillon** pruning ([Romano et al., 2026](https://arxiv.org/abs/2612.34762)). This rule discards a candidate changepoint by comparing the means of the segments around it. In this way, it returns the same segmentation as well-known algorithms such as PELT and FPOP, in a time that grows roughly linearly with the length of the data, and it is simpler to extend to a new loss than functional (FPOP) or duality pruning (DUST). It also implements the CAPA model of collective and point anomalies, in the function `aglais()`.

The same C code is available from R in the package `papillon` (folder `papillon_R_package` of the GitHub
repository), with the same functions and arguments.

## Installation

```bash
pip install papillon-cpt
# or from GitHub
pip install "git+https://github.com/guillemr/papillon.git#subdirectory=papillon_python_package"
```

A C compiler is needed to install from source. The only dependency is numpy.

## Quick start

```python
import numpy as np
from papillon_cpt import papillon

rng = np.random.default_rng(1)
y = np.concatenate([rng.normal(0, 1, 500), rng.normal(2, 1, 500), rng.normal(-1, 1, 500)])
fit = papillon(y, penalty=2 * np.log(len(y)))
print(fit)
# papillon: gauss loss, method papillon, n = 1500, penalty = 14.63
# 2 changepoints: 501 1000
# segment means: -0.03441 1.93 -1.027
# cost: 1551.08, candidates kept: 15
fit.changepoints                # first observation of each new segment
# array([ 501, 1000])
np.split(y, fit.changepoints)   # the segments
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
first, for example the median absolute deviation of `np.diff(y)`, times 1.4826, divided by `sqrt(2)`. A
common choice of penalty is `2 * log(n)` for the Gaussian loss and `log(n)` for the others (BIC). When
`dispersion` is not given, it is estimated as in gfpop and dust: the average, over windows of 100
observations, of `m^2 / (v - m)`, with `m` and `v` the mean and variance of the window. The result holds the
value used as `dispersion`.

### Options

| Argument | Effect |
|---|---|
| `min_seg_len` | every segment has at least this many observations |
| `decay` | Gaussian loss with a mean that decays within each segment, `mu_t = decay * mu_(t-1)` (l0 spike inference on calcium imaging data) |
| `weights` | observation `t` counts `weights[t]` times (for example run-length encoded data) |
| `shape`, `dispersion` | the known parameter of the gamma and negative binomial losses |

### Output

| Attribute | Content |
|---|---|
| `changepoints` | the changepoints: segment `k` is `y[tau[k-1]:tau[k]]`, so each changepoint is the index of the first observation of a new segment, and the number of observations before the change |
| `means` | the estimated parameter of each segment (with `decay`: its value at the start of the segment) |
| `cost` | the minimum `F(n)` of the penalised cost |
| `n_candidates` | candidate changepoints still stored at the end, a measure of pruning (`"op"` keeps `n + 1`) |
| `candidates` | with `keep_candidates=True`: the number of candidates evaluated at each step `t`, i.e. the size of the search space after pruning (papillon pruning, without `min_seg_len` or `decay`) |
| `dispersion` | with the negative binomial loss: the dispersion used, given or estimated |

The changepoints are the same numbers in R and Python: the number of observations before each change.

## Anomaly detection (CAPA): `aglais()`

`aglais()` fits the CAPA model of collective and point anomalies (Fisch, Eckley and Fearnhead, 2022):
the data follow a baseline with known parameter `baseline`, except in collective anomalies (segments of at
least `min_seg_len` observations with their own parameter, penalty `penalty` each) and point anomalies
(single observations, penalty `penalty_point` each). It is exact, with papillon pruning.

```python
from papillon_cpt import aglais

rng = np.random.default_rng(2)
z = rng.normal(size=1000)
z[300:350] += 3
z[700] = 8
fit = aglais(z, penalty=4 * np.log(1000), penalty_point=3 * np.log(1000), min_seg_len=10)
print(fit)
# aglais: gauss loss, method papillon, n = 1000, baseline = 0, penalty = 27.63, penalty_point = 20.72
# 1 collective anomaly
#   [300, 350)  mean 3.092
# 1 point anomaly: 700
# cost: 1073.86, candidates kept: 13
```

`collective` has one row `(start, end)` per anomaly, `y[start:end]`, and `collective_means` their
estimated parameters; `point` holds the positions of the point anomalies.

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

GPL-3.0-or-later
