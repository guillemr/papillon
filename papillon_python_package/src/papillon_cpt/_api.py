"""Python interface of papillon: argument checks, and results as numpy arrays.

The computations are in the C extension _core (the C code shared with the R package papillon).
"""

from dataclasses import dataclass, field
from typing import Optional

import numpy as np

from . import _core

LOSSES = ("gauss", "poisson", "bernoulli", "gamma", "negbin")
METHODS = ("papillon", "pelt", "op")
_LOSS_CODE = {"gauss": 1, "poisson": 3, "bernoulli": 4, "gamma": 5, "negbin": 6}
_METHOD_CODE = {"op": 0, "pelt": 1, "papillon": 2}


# ---- argument checks (same rules and messages as the R package) ----

def _is_number(x) -> bool:
    return isinstance(x, (int, float, np.integer, np.floating)) and not isinstance(x, bool) and not np.isnan(x)


def _check_choice(value, choices, name):
    if value not in choices:
        raise ValueError(f"'{name}' must be one of {', '.join(repr(c) for c in choices)}")
    return value


def _check_data(y, loss):
    y = np.asarray(y)
    if y.ndim != 1 or not (np.issubdtype(y.dtype, np.number) or y.dtype == bool):
        raise ValueError("'y' must be a one-dimensional numeric array")
    if y.size < 1:
        raise ValueError("'y' must have at least one observation")
    y = np.ascontiguousarray(y, dtype=np.float64)
    if np.isnan(y).any():
        raise ValueError("'y' must not contain missing values")
    lo, hi = y.min(), y.max()
    if not (np.isfinite(lo) and np.isfinite(hi)):
        raise ValueError("'y' must not contain infinite values")
    if loss == "poisson" and lo < 0:
        raise ValueError("the poisson loss needs y >= 0")
    if loss == "bernoulli" and (lo < 0 or hi > 1):
        raise ValueError("the bernoulli loss needs 0 <= y <= 1")
    if loss == "gamma" and lo <= 0:
        raise ValueError("the gamma loss needs y > 0")
    if loss == "negbin" and lo < 0:
        raise ValueError("the negbin loss needs y >= 0")
    return y


def _check_weights(weights, n):
    if weights is None:
        return None
    w = np.asarray(weights)
    if w.ndim != 1 or w.size != n or not np.issubdtype(w.dtype, np.number):
        raise ValueError("'weights' must be a numeric array of the length of 'y'")
    w = np.ascontiguousarray(w, dtype=np.float64)
    if not np.all(np.isfinite(w)) or w.min() <= 0:
        raise ValueError("'weights' must be positive and finite")
    return w


def _check_penalty(penalty):
    if not _is_number(penalty) or not np.isfinite(penalty) or penalty <= 0:
        raise ValueError("'penalty' must be a single positive number")
    return float(penalty)


def _check_min_seg_len(min_seg_len, n):
    if not _is_number(min_seg_len) or min_seg_len < 1 or min_seg_len != int(min_seg_len):
        raise ValueError("'min_seg_len' must be a single integer >= 1")
    if min_seg_len > n:
        raise ValueError("'min_seg_len' is larger than the number of observations")
    return int(min_seg_len)


def _loss_parameter(loss, y, shape, dispersion):
    if loss == "gamma":
        if not _is_number(shape) or not np.isfinite(shape) or shape <= 0:
            raise ValueError("'shape' must be a single positive number")
        return float(shape)
    if loss == "negbin":
        if dispersion is None:
            dispersion = _negbin_dispersion(y)
            if not np.isfinite(dispersion) or dispersion <= 0:
                raise ValueError(f"the estimated dispersion is {dispersion:g}, not a positive number: "
                                 "give 'dispersion'")
        if not _is_number(dispersion) or not np.isfinite(dispersion) or dispersion <= 0:
            raise ValueError("'dispersion' must be a single positive number")
        return float(dispersion)
    return 0.0


def _check_prior(prior_mean, prior_weight, loss, decay):
    """(mean, weight); mean = 0.0 (not read by the C code) when weight = 0."""
    if not _is_number(prior_weight) or not np.isfinite(prior_weight) or prior_weight < 0:
        raise ValueError("'prior_weight' must be a single non-negative number")
    if prior_weight == 0:
        return 0.0, 0.0
    if prior_mean is None:
        raise ValueError("'prior_mean' must be given when 'prior_weight' > 0")
    if not _is_number(prior_mean) or not np.isfinite(prior_mean):
        raise ValueError("'prior_mean' must be a single finite number")
    if loss == "poisson" and prior_mean < 0:
        raise ValueError("the poisson loss needs prior_mean >= 0")
    if loss == "bernoulli" and not (0 <= prior_mean <= 1):
        raise ValueError("the bernoulli loss needs 0 <= prior_mean <= 1")
    if loss == "gamma" and prior_mean <= 0:
        raise ValueError("the gamma loss needs prior_mean > 0")
    if loss == "negbin" and prior_mean < 0:
        raise ValueError("the negbin loss needs prior_mean >= 0")
    if decay < 1:
        raise ValueError("the prior is not available with 'decay'")
    return float(prior_mean), float(prior_weight)


def _show(v, digits=4):
    s = " ".join(f"{x:.{digits}g}" if isinstance(x, (float, np.floating)) else str(x) for x in v[:10])
    return s + (" ..." if len(v) > 10 else "")


# ---- results ----

@dataclass(frozen=True)
class PapillonResult:
    """Result of :func:`papillon`.

    Attributes
    ----------
    changepoints : numpy.ndarray of int
        The changepoints tau_1 < ... < tau_K: segment k is ``y[tau[k-1]:tau[k]]`` (with tau_0 = 0 and
        tau_{K+1} = n), so each changepoint is the index of the first observation of a new segment, and the
        number of observations before the change. ``numpy.split(y, changepoints)`` gives the segments.
    means : numpy.ndarray of float
        The estimated parameter mu_k of each of the K + 1 segments (with ``decay``: its value at the start of
        the segment; with a prior: the shrunk estimate).
    cost : float
        The minimum F(n) of the penalised cost (with a prior, including the prior terms).
    n_candidates : int
        The number of candidate changepoints still stored at the end, a measure of pruning (``"op"`` keeps
        all n + 1).
    candidates : numpy.ndarray of int or None
        With ``keep_candidates=True``, an array of length n: element t - 1 is the number of candidate
        changepoints whose cost is evaluated to compute F(t), i.e. the size of the search space after pruning;
        None otherwise.
    n, penalty, loss, method, min_seg_len, decay, prior_mean, prior_weight
        The arguments (``prior_mean`` is None without a prior).
    dispersion : float or None
        With the negative binomial loss, the dispersion used, given or estimated; None otherwise.
    """

    changepoints: np.ndarray = field(repr=False)
    means: np.ndarray = field(repr=False)
    cost: float
    n_candidates: int
    candidates: Optional[np.ndarray] = field(repr=False)
    n: int
    penalty: float
    loss: str
    method: str
    min_seg_len: int
    decay: float
    prior_mean: Optional[float]
    prior_weight: float
    dispersion: Optional[float]

    def __str__(self):
        k = len(self.changepoints)
        extra = (f", dispersion = {self.dispersion:.4g}" if self.dispersion is not None else "") + \
                (f", min_seg_len = {self.min_seg_len}" if self.min_seg_len > 1 else "") + \
                (f", decay = {self.decay:.4g}" if self.decay < 1 else "") + \
                (f", prior mean {self.prior_mean:.4g}, weight {self.prior_weight:.4g}" if self.prior_weight > 0 else "")
        lines = [f"papillon: {self.loss} loss, method {self.method}, n = {self.n}, penalty = {self.penalty:.4g}{extra}",
                 f"{k} changepoint{'' if k == 1 else 's'}" + (f": {_show(self.changepoints)}" if k else ""),
                 f"segment {'starting values' if self.decay < 1 else 'means'}: {_show(self.means)}",
                 f"cost: {self.cost:.6g}, candidates kept: {self.n_candidates}"]
        return "\n".join(lines)


@dataclass(frozen=True)
class AglaisResult:
    """Result of :func:`aglais`.

    Attributes
    ----------
    collective : numpy.ndarray of int, shape (k, 2)
        One row (start, end) per collective anomaly: the anomaly is ``y[start:end]``.
    collective_means : numpy.ndarray of float
        The estimated parameter of each collective anomaly.
    point : numpy.ndarray of int
        The positions of the point anomalies.
    cost : float
        The minimum F(n) of the penalised cost.
    n_candidates : int
        The number of candidate starts of a collective anomaly still stored at the end.
    n, penalty, penalty_point, baseline, loss, method, min_seg_len
        The arguments.
    dispersion : float or None
        With the negative binomial loss, the dispersion used, given or estimated; None otherwise.
    """

    collective: np.ndarray = field(repr=False)
    collective_means: np.ndarray = field(repr=False)
    point: np.ndarray = field(repr=False)
    cost: float
    n_candidates: int
    n: int
    penalty: float
    penalty_point: float
    baseline: float
    loss: str
    method: str
    min_seg_len: int
    dispersion: Optional[float]

    def __str__(self):
        k, p = len(self.collective), len(self.point)
        disp = f", dispersion = {self.dispersion:.4g}" if self.dispersion is not None else ""
        lines = [f"aglais: {self.loss} loss, method {self.method}, n = {self.n}, baseline = {self.baseline:.4g}, "
                 f"penalty = {self.penalty:.4g}, penalty_point = {self.penalty_point:.4g}{disp}",
                 f"{k} collective anomal{'y' if k == 1 else 'ies'}"]
        lines += [f"  [{s}, {e})  mean {m:.4g}" for (s, e), m in zip(self.collective[:10], self.collective_means[:10])]
        if k > 10:
            lines.append("  ...")
        lines.append(f"{p} point anomal{'y' if p == 1 else 'ies'}" + (f": {_show(self.point)}" if p else ""))
        lines.append(f"cost: {self.cost:.6g}, candidates kept: {self.n_candidates}")
        return "\n".join(lines)


# ---- public functions ----

def papillon(y, penalty, loss="gauss", method="papillon", min_seg_len=1, decay=1.0, shape=1.0,
             dispersion: Optional[float] = None, weights=None, keep_candidates=False,
             prior_mean: Optional[float] = None, prior_weight=0.0) -> PapillonResult:
    """Optimal changepoint detection with papillon pruning.

    Finds the segmentation of ``y`` that minimises the penalised cost

        F(n) = sum over segments k of  sum_{t in segment k} w_t * loss(y_t, mu_k)  +  penalty * K

    over the number of changes K, the changepoints 0 < tau_1 < ... < tau_K < n and the segment parameters
    mu_k. The minimisation is exact: dynamic programming (optimal partitioning), with the papillon pruning
    rule, which discards a candidate changepoint when the means of the segments around it show it cannot
    start the last segment of an optimal segmentation. PELT pruning and no pruning (OP) are available for
    comparison; the three methods return the same segmentation.

    Losses, loss(y, mu) (the negative log-likelihood, up to terms that depend on y only):

    ============  ================================================  ==============================================
    ``loss``      model, parameter mu                               loss(y, mu)
    ============  ================================================  ==============================================
    "gauss"       change in mean, unit variance                     (y - mu)^2
    "poisson"     change in rate, y >= 0                            mu - y log(mu)
    "bernoulli"   change in probability, 0 <= y <= 1                -y log(mu) - (1 - y) log(1 - mu)
    "gamma"       change in mean (scale), known shape k, y > 0      k (y / mu + log(mu))
    "negbin"      change in mean, known dispersion phi, y >= 0      (y + phi) log(mu + phi) - y log(mu) - phi log(phi)
    ============  ================================================  ==============================================

    The Gaussian loss assumes unit noise variance: divide ``y`` by an estimate of the noise standard
    deviation first, for example the median absolute deviation of ``numpy.diff(y)``, times 1.4826, divided
    by sqrt(2). A common choice of penalty is ``2 * log(len(y))`` for the Gaussian loss and ``log(len(y))``
    for the others (BIC).

    Prior: with ``prior_weight`` n0 > 0, every segment receives n0 pseudo-observations equal to ``prior_mean``
    mu0, a conjugate prior that shrinks each segment estimate towards mu0: the estimate of a segment becomes
    (sum w_t y_t + n0 mu0) / (sum w_t + n0). The cost of each segment then gains the term

        n0 * (loss(mu0, mu_k) - loss(mu0, mu0~)),

    where mu0~ is mu0 brought into the range of ``y`` (mu0~ = mu0 for the Gaussian loss, and for the other
    losses when mu0 is in the range of ``y``, as the segment parameters are). For the Gaussian loss this term is
    n0 (mu_k - mu0)^2. The term is never negative and vanishes at mu_k = mu0~, so ``penalty`` keeps its
    meaning: a change costs at least ``penalty``, as without a prior, and the same penalty can be used with or
    without a prior. The prior is not available with ``decay``, and has no effect on the exactness of the
    three methods.

    Parameters
    ----------
    y : array_like
        One-dimensional array of observations.
    penalty : float
        Penalty per change, a positive number.
    loss : {"gauss", "poisson", "bernoulli", "gamma", "negbin"}
        Loss function (see above). Default "gauss".
    method : {"papillon", "pelt", "op"}
        Pruning: "papillon" (default), "pelt" or "op" (no pruning).
    min_seg_len : int
        Minimum number of observations in a segment (default 1, no constraint).
    decay : float
        Decay rho in (0, 1] of the mean within a segment, mu_t = rho * mu_{t-1} (Gaussian loss only), as in
        l0 spike inference on calcium imaging data (Jewell et al., 2020). The default, 1, is no decay. Not
        available with ``min_seg_len > 1``.
    shape : float
        Shape of the gamma loss (default 1: the exponential distribution).
    dispersion : float, optional
        Dispersion (size) phi of the negative binomial loss. By default it is estimated as in the packages
        gfpop and dust: ``y`` is cut into windows of 100 observations (an incomplete last window is dropped),
        and phi is the average over the windows of m^2 / (v - m), with m and v the mean and variance of the
        window. A window that is not over-dispersed (v <= m) makes a negative or infinite contribution: when
        the estimate is not a positive number, an error asks for ``dispersion``. The value used is returned
        as ``dispersion``.
    weights : array_like, optional
        Positive weights, one per observation: observation t counts ``weights[t]`` times (for example
        run-length encoded data).
    keep_candidates : bool
        If True, also return the number of candidate changepoints evaluated at each step (default False).
        Available for ``method="papillon"`` without ``min_seg_len`` or ``decay``. The default runs the same
        algorithm without the counting.
    prior_mean : float, optional
        Prior mean mu0 of the segment parameters, in the support of the loss. Needed when ``prior_weight > 0``
        (see Prior above).
    prior_weight : float
        Weight n0 >= 0 of the prior, a number of pseudo-observations (in the unit of ``weights``). The
        default, 0, is no prior.

    Returns
    -------
    PapillonResult
        With ``changepoints``, ``means``, ``cost``, ``n_candidates``, ``candidates`` and ``dispersion`` (see
        :class:`PapillonResult`).

    References
    ----------
    Romano, G., Liehrmann, A., Fearnhead, P. and Rigaill, G. (2026). Papillon: pruning dynamic programming
    for univariate changepoint detection by comparing means. https://doi.org/10.48550/arXiv.2612.34762

    Jewell, S. W., Hocking, T. D., Fearnhead, P. and Witten, D. M. (2020). Fast nonconvex deconvolution of
    calcium imaging data. Biostatistics, 21(4), 709-726.

    Examples
    --------
    >>> import numpy as np
    >>> from papillon_cpt import papillon
    >>> rng = np.random.default_rng(1)
    >>> y = np.concatenate([rng.normal(0, 1, 500), rng.normal(2, 1, 500), rng.normal(-1, 1, 500)])
    >>> fit = papillon(y, penalty=2 * np.log(len(y)))
    >>> fit.changepoints
    array([ 501, 1000])
    """
    loss = _check_choice(loss, LOSSES, "loss")
    method = _check_choice(method, METHODS, "method")
    y = _check_data(y, loss)
    n = y.size
    weights = _check_weights(weights, n)
    penalty = _check_penalty(penalty)
    min_seg_len = _check_min_seg_len(min_seg_len, n)
    if not _is_number(decay) or not (0 < decay <= 1):
        raise ValueError("'decay' must be a single number in (0, 1]")
    if decay < 1 and loss != "gauss":
        raise ValueError("'decay' is only available for the gauss loss")
    if decay < 1 and min_seg_len > 1:
        raise ValueError("'decay' is not available with 'min_seg_len' > 1")
    if not isinstance(keep_candidates, (bool, np.bool_)):
        raise ValueError("'keep_candidates' must be True or False")
    if keep_candidates and (method != "papillon" or min_seg_len > 1 or decay < 1):
        raise ValueError("'keep_candidates' is available for method \"papillon\" without 'min_seg_len' or 'decay'")
    prior_mean, prior_weight = _check_prior(prior_mean, prior_weight, loss, decay)
    sup1 = _loss_parameter(loss, y, shape, dispersion)

    cp, means, cost, nc, cand = _core.papillon(y, weights, penalty, _METHOD_CODE[method], _LOSS_CODE[loss], sup1,
                                               min_seg_len, float(decay), prior_mean, prior_weight,
                                               bool(keep_candidates))
    return PapillonResult(changepoints=np.frombuffer(cp, dtype=np.intc).astype(np.int64),
                          means=np.frombuffer(means, dtype=np.float64).copy(), cost=cost, n_candidates=nc,
                          candidates=None if cand is None else np.frombuffer(cand, dtype=np.intc).astype(np.int64),
                          n=n, penalty=penalty, loss=loss, method=method, min_seg_len=min_seg_len,
                          decay=float(decay), prior_mean=prior_mean if prior_weight > 0 else None,
                          prior_weight=prior_weight, dispersion=sup1 if loss == "negbin" else None)


def aglais(y, penalty, penalty_point=np.inf, baseline=0.0, loss="gauss", method="papillon", min_seg_len=1,
           shape=1.0, dispersion: Optional[float] = None, weights=None) -> AglaisResult:
    """Collective and point anomalies against a known baseline (CAPA model) with papillon pruning.

    aglais detects anomalies in data that follow a baseline distribution with a known parameter mu_0, except
    in collective anomalies, segments of at least ``min_seg_len`` observations with their own parameter, and
    point anomalies, single observations with their own parameter. This is the CAPA model of Fisch, Eckley
    and Fearnhead (2022). With F(0) = 0, the optimal cost satisfies

        F(t) = min{ F(t-1) + loss(y_t, mu_0),
                    F(t-1) + C(y_t) + penalty_point,
                    min over tau <= t - min_seg_len of F(tau) + C(y_(tau+1):t) + penalty }

    where C is the segment cost of :func:`papillon`. The minimisation is exact; papillon pruning applies to
    the collective anomalies.

    With the Gaussian loss on data standardised so that the baseline is N(0, 1), this is the objective of
    the R function ``anomaly::capa(type = "mean")`` without a maximum segment length. CAPA's default
    penalties are ``penalty = 4 * log(n)`` and ``penalty_point = 3 * log(n)``, with ``min_seg_len = 10``.

    Parameters
    ----------
    y : array_like
        One-dimensional array of observations.
    penalty : float
        Penalty per collective anomaly, a positive number.
    penalty_point : float
        Penalty per point anomaly; ``numpy.inf`` (the default) allows no point anomaly.
    baseline : float
        Parameter mu_0 of the baseline distribution (default 0, for the Gaussian loss).
    loss, method, shape, dispersion, weights
        As in :func:`papillon`.
    min_seg_len : int
        Minimum number of observations in a collective anomaly (default 1).

    Returns
    -------
    AglaisResult
        With ``collective`` (one row (start, end) per anomaly, ``y[start:end]``), ``collective_means``,
        ``point``, ``cost`` and ``n_candidates`` (see :class:`AglaisResult`).

    References
    ----------
    Fisch, A. T. M., Eckley, I. A. and Fearnhead, P. (2022). A linear time method for the detection of
    collective and point anomalies. Statistical Analysis and Data Mining, 15(4), 494-508.

    Romano, G., Liehrmann, A., Fearnhead, P. and Rigaill, G. (2026). Papillon: pruning dynamic programming
    for univariate changepoint detection by comparing means. https://doi.org/10.48550/arXiv.2612.34762

    Examples
    --------
    >>> import numpy as np
    >>> from papillon_cpt import aglais
    >>> rng = np.random.default_rng(2)
    >>> y = rng.normal(size=1000)
    >>> y[300:350] += 3
    >>> y[700] = 8
    >>> fit = aglais(y, penalty=4 * np.log(1000), penalty_point=3 * np.log(1000), min_seg_len=10)
    >>> fit.collective, fit.point
    (array([[300, 350]]), array([700]))
    """
    loss = _check_choice(loss, LOSSES, "loss")
    method = _check_choice(method, METHODS, "method")
    y = _check_data(y, loss)
    n = y.size
    weights = _check_weights(weights, n)
    penalty = _check_penalty(penalty)
    if not _is_number(penalty_point) or penalty_point <= 0:
        raise ValueError("'penalty_point' must be a single positive number, or inf")
    min_seg_len = _check_min_seg_len(min_seg_len, n)
    if not _is_number(baseline) or not np.isfinite(baseline):
        raise ValueError("'baseline' must be a single number")
    ok = True if loss == "gauss" else (0 < baseline < 1 if loss == "bernoulli" else baseline > 0)
    if not ok:
        raise ValueError(f"'baseline' is not a valid parameter of the {loss} loss")
    sup1 = _loss_parameter(loss, y, shape, dispersion)

    start, end, means, point, cost, nc = _core.aglais(y, weights, penalty, float(penalty_point), float(baseline),
                                                      _METHOD_CODE[method], _LOSS_CODE[loss], sup1, min_seg_len)
    start = np.frombuffer(start, dtype=np.intc).astype(np.int64)
    end = np.frombuffer(end, dtype=np.intc).astype(np.int64)
    return AglaisResult(collective=np.column_stack([start, end]).reshape(-1, 2),
                        collective_means=np.frombuffer(means, dtype=np.float64).copy(),
                        point=np.frombuffer(point, dtype=np.intc).astype(np.int64), cost=cost, n_candidates=nc,
                        n=n, penalty=penalty, penalty_point=float(penalty_point), baseline=float(baseline),
                        loss=loss, method=method, min_seg_len=min_seg_len,
                        dispersion=sup1 if loss == "negbin" else None)


def _negbin_dispersion(y, window=100) -> float:
    """Dispersion of the negative binomial loss when ``dispersion`` is not given, as in gfpop and dust.

    The average over windows of ``window`` observations (an incomplete last window is dropped) of
    m^2 / (v - m), with m and v the mean and variance of the window. Can be negative or infinite (windows with
    v <= m); nan when ``y`` has fewer than ``window`` observations. Internal: the value used is returned in
    the result as ``dispersion``.
    """
    return _core.negbin_dispersion(np.ascontiguousarray(y, dtype=np.float64), int(window))
