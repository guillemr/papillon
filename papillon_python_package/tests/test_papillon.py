import numpy as np
import pytest

from papillon_cpt import aglais, papillon
from papillon_cpt._api import _negbin_dispersion

LOSSES = ["gauss", "poisson", "bernoulli", "gamma", "negbin"]


def simulate(loss, n, seed):
    rng = np.random.default_rng(seed)
    cuts = np.sort(rng.choice(np.arange(1, n), 3, replace=False))
    length = np.diff(np.concatenate([[0], cuts, [n]]))
    rep = lambda v: np.repeat(v, length)
    if loss == "gauss":
        return rep([0, 3, -2, 1]) + rng.normal(size=n)
    if loss == "poisson":
        return rng.poisson(rep([2, 6, 1, 4]))
    if loss == "bernoulli":
        return rng.binomial(1, rep([0.1, 0.6, 0.3, 0.8]))
    if loss == "gamma":
        return rng.gamma(2, rep([1, 4, 0.5, 2]))
    return rng.negative_binomial(3, 3 / (3 + rep([2, 10, 0.5, 5])))


def fit_all(y, **kw):
    return {m: papillon(y, method=m, **kw) for m in ["op", "pelt", "papillon"]}


def assert_same_fit(fits):
    for m in ["pelt", "papillon"]:
        np.testing.assert_array_equal(fits[m].changepoints, fits["op"].changepoints)
        assert fits[m].cost == pytest.approx(fits["op"].cost, rel=1e-10)
        np.testing.assert_allclose(fits[m].means, fits["op"].means, rtol=1e-10)


@pytest.mark.parametrize("loss", LOSSES)
def test_methods_agree_for_every_loss(loss):
    for seed in range(5):
        y = simulate(loss, 300, seed)
        for k in [0.5, 2, 8]:
            fits = fit_all(y, penalty=k * np.log(300), loss=loss, shape=2, dispersion=3)
            assert_same_fit(fits)
            assert fits["op"].n_candidates == 301
            assert fits["papillon"].n_candidates <= fits["pelt"].n_candidates


@pytest.mark.parametrize("loss", ["gauss", "poisson"])
def test_min_seg_len(loss):
    for seed in range(5):
        y = simulate(loss, 200, seed)
        for m in [2, 5, 20]:
            fits = fit_all(y, penalty=0.5 * np.log(200), loss=loss, min_seg_len=m)
            assert_same_fit(fits)
            assert np.diff(np.concatenate([[0], fits["papillon"].changepoints, [200]])).min() >= m
    y = simulate("gauss", 200, 1)
    np.testing.assert_array_equal(papillon(y, 10, min_seg_len=1).changepoints, papillon(y, 10).changepoints)


def test_decay():
    rng = np.random.default_rng(3)
    n = 500
    spikes = rng.poisson(0.02, n)
    c = np.zeros(n)
    for t in range(n):
        c[t] = (0.95 * c[t - 1] if t else 0) + spikes[t]
    y = c + rng.normal(0, 0.2, n)
    assert_same_fit(fit_all(y, penalty=2, decay=0.95))
    np.testing.assert_array_equal(papillon(y, 2, decay=1).changepoints, papillon(y, 2).changepoints)


def test_cost_and_means():
    y = simulate("gauss", 400, 7)
    fit = papillon(y, penalty=10)
    segments = np.split(y, fit.changepoints)
    np.testing.assert_allclose(fit.means, [s.mean() for s in segments])
    mu = np.repeat(fit.means, [len(s) for s in segments])
    assert fit.cost == pytest.approx(np.sum((y - mu) ** 2) + 10 * len(fit.changepoints))

    x = simulate("poisson", 400, 7)
    fit = papillon(x, penalty=5, loss="poisson")
    mu = np.repeat(fit.means, [len(s) for s in np.split(x, fit.changepoints)])
    assert fit.cost == pytest.approx(np.sum(mu - x * np.log(mu)) + 5 * len(fit.changepoints))


def test_weights():
    y = simulate("gauss", 300, 2)
    np.testing.assert_array_equal(papillon(y, 12, weights=np.ones(300)).changepoints, papillon(y, 12).changepoints)
    f2, f1 = papillon(y, 12, weights=np.full(300, 2.0)), papillon(y, 6)
    np.testing.assert_array_equal(f2.changepoints, f1.changepoints)
    assert f2.cost == pytest.approx(2 * f1.cost)
    w = np.random.default_rng(0).integers(1, 5, 300)
    assert_same_fit(fit_all(y, penalty=12, weights=w))


def test_defaults_and_printing():
    x = simulate("poisson", 300, 4)
    assert isinstance(papillon(list(x), np.log(300), loss="poisson").cost, float)
    nb = simulate("negbin", 3000, 4)
    f = papillon(nb, np.log(3000), loss="negbin")
    assert f.dispersion == pytest.approx(_negbin_dispersion(nb))
    np.testing.assert_array_equal(f.changepoints,
                                  papillon(nb, np.log(3000), loss="negbin", dispersion=f.dispersion).changepoints)
    assert papillon(nb, np.log(3000), loss="negbin", dispersion=2.5).dispersion == 2.5
    assert aglais(nb, 3 * np.log(3000), baseline=nb.mean(), loss="negbin").dispersion == pytest.approx(f.dispersion)
    assert papillon(x, np.log(300), loss="poisson").dispersion is None
    assert aglais(x, 3 * np.log(300), baseline=4.0, loss="poisson").dispersion is None
    assert "dispersion = " in str(f)
    assert "changepoints" in str(papillon(simulate("gauss", 100, 1), 10))


@pytest.mark.parametrize("kwargs, message", [
    (dict(penalty=-1), "penalty"),
    (dict(penalty=1, loss="poisson"), "y >= 0"),
    (dict(penalty=1, min_seg_len=0), "min_seg_len"),
    (dict(penalty=1, min_seg_len=51), "min_seg_len"),
    (dict(penalty=1, decay=1.5), "decay"),
    (dict(penalty=1, decay=0.9, min_seg_len=3), "min_seg_len"),
    (dict(penalty=1, weights=-np.ones(50)), "weights"),
    (dict(penalty=1, loss="huber"), "loss"),
    (dict(penalty=1, method="fpop"), "method"),
])
def test_invalid_arguments(kwargs, message):
    y = np.random.default_rng(0).normal(size=50)
    with pytest.raises(ValueError, match=message):
        papillon(y, **kwargs)


def test_invalid_data():
    with pytest.raises(ValueError, match="missing"):
        papillon([1.0, np.nan], 1)
    with pytest.raises(ValueError, match="infinite"):
        papillon([1.0, np.inf], 1)
    with pytest.raises(ValueError, match="0 <= y <= 1"):
        papillon([0.5, 2.0], 1, loss="bernoulli")
    with pytest.raises(ValueError, match="gauss"):
        papillon([1.0, 2.0], 1, loss="gamma", decay=0.9)
    with pytest.raises(ValueError, match="dispersion"):
        papillon(np.random.default_rng(0).binomial(10, 0.5, 500), 1, loss="negbin")


def test_negbin_dispersion():
    y = np.random.default_rng(5).negative_binomial(3, 3 / 8, 1050)
    m = y[:1000].reshape(10, 100)
    mu, v = m.mean(axis=1), m.var(axis=1, ddof=1)
    assert _negbin_dispersion(y) == pytest.approx(np.mean(mu ** 2 / (v - mu)))
    assert np.isnan(_negbin_dispersion(np.arange(10)))


def test_keep_candidates():
    y = simulate("gauss", 2000, 3)
    f0, f1 = papillon(y, 20), papillon(y, 20, keep_candidates=True)
    assert f0.candidates is None
    np.testing.assert_array_equal(f1.changepoints, f0.changepoints)
    assert f1.cost == f0.cost
    assert len(f1.candidates) == 2000 and f1.candidates[0] == 1
    assert np.all((f1.candidates >= 1) & (f1.candidates <= np.arange(1, 2001)))
    assert f1.candidates.mean() < 50
    with pytest.raises(ValueError, match="keep_candidates"):
        papillon(y, 20, method="pelt", keep_candidates=True)
    with pytest.raises(ValueError, match="keep_candidates"):
        papillon(y, 20, min_seg_len=5, keep_candidates=True)


# ---- prior ----

def test_prior_of_weight_zero_is_no_prior():
    y = simulate("gauss", 300, 1)
    f0, f1 = papillon(y, 10), papillon(y, 10, prior_mean=5.0, prior_weight=0)
    np.testing.assert_array_equal(f1.changepoints, f0.changepoints)
    np.testing.assert_array_equal(f1.means, f0.means)
    assert f1.cost == f0.cost and f1.prior_mean is None


@pytest.mark.parametrize("loss, mu0, far", [("gauss", -1.0, 25.0), ("poisson", 3.0, 100.0), ("bernoulli", 0.5, 1.0),
                                            ("gamma", 2.0, 1e3), ("negbin", 4.0, 100.0)])
def test_methods_agree_with_a_prior(loss, mu0, far):
    for seed in range(1, 4):
        y = simulate(loss, 300, seed)
        for k in [0.5, 2, 8]:
            for m0 in [mu0, far]:
                for n0 in [0.5, 10]:
                    assert_same_fit(fit_all(y, penalty=k * np.log(300), loss=loss, shape=2, dispersion=3,
                                            prior_mean=m0, prior_weight=n0))
    if loss in ("gauss", "poisson"):
        y = simulate(loss, 200, 4)
        assert_same_fit(fit_all(y, penalty=np.log(200), loss=loss, min_seg_len=5, prior_mean=mu0, prior_weight=5))
        assert_same_fit(fit_all(y, penalty=np.log(200), loss=loss, weights=np.tile([1.0, 2.0], 100), prior_mean=30,
                                prior_weight=2))


def test_cost_and_means_with_a_prior():
    y = simulate("gauss", 400, 7)
    for mu0, n0 in [(0.0, 3.0), (2.0, 1.0), (-20.0, 0.5)]:
        fit = papillon(y, penalty=8, prior_mean=mu0, prior_weight=n0)
        segments = np.split(y, fit.changepoints)
        np.testing.assert_allclose(fit.means, [(s.sum() + n0 * mu0) / (len(s) + n0) for s in segments])
        mu = np.repeat(fit.means, [len(s) for s in segments])
        assert fit.cost == pytest.approx(np.sum((y - mu) ** 2) + n0 * np.sum((fit.means - mu0) ** 2)
                                         + 8 * len(fit.changepoints))


def test_geometric_rule_stays_on_with_a_prior():
    # prior_weight * prior_mean^2 = 500 is far above the penalty: without the correction of the penalty the C code
    # would switch the geometric rule off (and put a change at every observation)
    y = simulate("gauss", 3000, 5)
    fit = papillon(y, 2 * np.log(3000), prior_mean=10, prior_weight=5, keep_candidates=True)
    assert fit.candidates.mean() < 50
    assert len(fit.changepoints) < 10
    assert "prior mean 10, weight 5" in str(fit)


@pytest.mark.parametrize("y, kwargs, message", [
    ("gauss", dict(prior_weight=-1), "prior_weight"),
    ("gauss", dict(prior_weight=2), "prior_mean"),
    ("gauss", dict(prior_mean=np.nan, prior_weight=2), "prior_mean"),
    ("count", dict(loss="poisson", prior_mean=-1, prior_weight=2), "prior_mean >= 0"),
    ("binary", dict(loss="bernoulli", prior_mean=2, prior_weight=2), "prior_mean <= 1"),
    ("count", dict(loss="gamma", prior_mean=0, prior_weight=2), "prior_mean > 0"),
    ("gauss", dict(decay=0.9, prior_mean=0, prior_weight=2), "decay"),
])
def test_invalid_priors(y, kwargs, message):
    rng = np.random.default_rng(0)
    data = {"gauss": rng.normal(size=50), "count": rng.poisson(3, 50) + 1.0, "binary": rng.binomial(1, 0.5, 50)}[y]
    with pytest.raises(ValueError, match=message):
        papillon(data, 1, **kwargs)
