"""papillon_cpt: pruned dynamic programming for changepoint detection by comparing means.

Exact penalised changepoint detection for univariate data: optimal partitioning with the papillon pruning
rule, for the Gaussian, Poisson, Bernoulli, gamma and negative binomial losses, with a minimum segment
length, a mean that decays within segments, weights, and the CAPA model of collective and point anomalies.

Main functions: :func:`papillon` and :func:`aglais`. The same C code is available from R in the package
papillon.

Reference: Romano, G., Liehrmann, A., Fearnhead, P. and Rigaill, G. (2026). Papillon: pruning dynamic
programming for univariate changepoint detection by comparing means. https://arxiv.org/abs/2612.34762
"""

from ._api import AglaisResult, PapillonResult, aglais, papillon

__version__ = "0.1.0"
__all__ = ["papillon", "aglais", "PapillonResult", "AglaisResult", "__version__"]
