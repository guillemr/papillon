import numpy as np
import pytest

from papillon_cpt import aglais


def anomalous(seed, n=600):
    y = np.random.default_rng(seed).normal(size=n)
    y[100:150] += 2
    y[399:430] -= 1.5
    y[299] = 7
    return y


def test_methods_agree():
    for seed in range(5):
        y = anomalous(seed)
        for m in [1, 5]:
            fits = {meth: aglais(y, 4 * np.log(600), 3 * np.log(600), min_seg_len=m, method=meth)
                    for meth in ["op", "pelt", "papillon"]}
            for meth in ["pelt", "papillon"]:
                np.testing.assert_array_equal(fits[meth].collective, fits["op"].collective)
                np.testing.assert_array_equal(fits[meth].point, fits["op"].point)
                assert fits[meth].cost == pytest.approx(fits["op"].cost, rel=1e-10)
    rng = np.random.default_rng(1)
    x = rng.poisson(3, 500)
    x[199:260] = rng.poisson(8, 61)
    f = [aglais(x, 4 * np.log(500), 3 * np.log(500), baseline=3, loss="poisson", method=meth) for meth in ["op", "papillon"]]
    np.testing.assert_array_equal(f[0].collective, f[1].collective)


def test_planted_anomalies_and_cost():
    y = anomalous(1)
    n = len(y)
    fit = aglais(y, 4 * np.log(n), 3 * np.log(n), min_seg_len=10)
    assert fit.collective.shape == (2, 2)
    assert abs(fit.collective[0, 0] - 100) <= 3 and abs(fit.collective[0, 1] - 150) <= 3
    assert 299 in fit.point
    mu = np.zeros(n)
    for (s, e), m in zip(fit.collective, fit.collective_means):
        assert m == pytest.approx(y[s:e].mean())
        mu[s:e] = y[s:e].mean()
    mu[fit.point] = y[fit.point]
    expected = np.sum((y - mu) ** 2) + 4 * np.log(n) * len(fit.collective) + 3 * np.log(n) * len(fit.point)
    assert fit.cost == pytest.approx(expected)
    assert len(aglais(y, 4 * np.log(n), min_seg_len=10).point) == 0   # penalty_point = inf
    assert "collective" in str(fit)


def test_invalid_arguments():
    with pytest.raises(ValueError, match="baseline"):
        aglais(np.random.default_rng(0).poisson(2, 50), 5, loss="poisson")
    with pytest.raises(ValueError, match="penalty_point"):
        aglais(np.zeros(50), 5, penalty_point=-1)
