# papillon 0.1.0

* First release: `papillon()` (optimal partitioning with papillon, PELT or no pruning; Gaussian, Poisson,
  Bernoulli, gamma and negative binomial losses; minimum segment length, decay, weights; per-step candidate
  counts with `keep_candidates`) and `aglais()`
  (collective and point anomalies). With the negative binomial loss, both return the dispersion they used,
  given or estimated, as `dispersion`.
* `papillon()` takes a conjugate prior on the segment parameters, `prior_mean` and `prior_weight` (pseudo-observations
  in every segment). The penalty is corrected internally so that it keeps its meaning with a prior.
