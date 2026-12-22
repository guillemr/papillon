# papillon <img src="papillon_R_package/man/figures/logo.svg" align="right" height="150" alt="papillon logo" />

This repo implements a changepoint and anomaly detection algorithm for a range of losses and cost functions. 
Technically, it solves Optimal Partitioning (OP) by dynamic programming, with a new exact pruning rule, the **papillon** pruning
([Romano et al., 2026](https://arxiv.org/abs/2612.34762)). This rule discards a candidate changepoint by comparing the means of
the segments around it. In this way, it returns the same segmentation as well-known algorithms such as PELT and FPOP, in a time that grows
roughly linearly with the length of the data, and it is simpler to extend to a new loss than functional or duality pruning (DUST).
It also implements the CAPA model of collective and point anomalies (`aglais`).

Losses currently included: Gaussian (change in mean), Poisson, Bernoulli, gamma (change in scale) and negative binomial. Additional features include a minimum segment length, observation weights, and a mean that decays within segments.

## Contents

| Folder | Content |
|---|---|
| [`papillon_R_package`](papillon_R_package) | the R package **papillon**, see its [README](papillon_R_package/README.md) |
| [`papillon_python_package`](papillon_python_package) | the Python package **papillon-cpt**, see its [README](papillon_python_package/README.md) |
| [`paper_replication_materials`](paper_replication_materials) | scripts and saved results reproducing the paper's simulations and applications (the data are downloaded by the scripts), see its [README](paper_replication_materials/README.md) |

Both packages run the same C code, with the same functions and arguments.

## Installation

### R

```r
remotes::install_github("guillemr/papillon", subdir = "papillon_R_package")
```

### Python

```bash
pip install "git+https://github.com/guillemr/papillon.git#subdirectory=papillon_python_package"
```

## Example (R)

```r
library(papillon)
set.seed(1)
y <- c(rnorm(500, 0), rnorm(500, 2), rnorm(500, -1))
fit <- papillon(y, penalty = 2 * log(length(y)))
fit$changepoints
#> [1]  500 1000
```

## Example (Python)

```python
import numpy as np
from papillon_cpt import papillon

rng = np.random.default_rng(1)
y = np.concatenate([rng.normal(0, 1, 500), rng.normal(2, 1, 500), rng.normal(-1, 1, 500)])
fit = papillon(y, penalty=2 * np.log(len(y)))
fit.changepoints
# array([ 501, 1000])
```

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
