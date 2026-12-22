# Section 6.2: Spike inference on calcium imaging data (Figures 5 and 6)

`compare_calcium_jewell.R` replicates the calcium imaging application of Jewell et al. (2020) with two
solvers of the same unconstrained l0 problem: functional pruning (`FastLZeroSpikeInference`) and
papillon with exponential decay (Section 5.2).

**Run from this folder** (`paper_replication_materials/section6_2_calcium`), pinned to one core so that
the timings are stable:

```sh
taskset -c 0 Rscript compare_calcium_jewell.R
```

It runs in a few minutes, and recomputes everything (nothing is cached).

## Requirements

- The R package `papillon` (see `../README.md`).
- `FastLZeroSpikeInference` (GitHub): `remotes::install_github("jewellsean/FastLZeroSpikeInference")`.

## Data

Dataset 7 of the spikefinder challenge (Berens et al., 2018), GCaMP6f recordings of Chen et al. (2013). The
script uses cell 13, first 200 s at 100 Hz.

The data are not included, as the terms of their original source, CRCNS.org, do not permit redistribution
(see `../README.md`). **The script downloads them on its first run** (35 MB archive, from the challenge's
storage) and keeps the two files it needs:

```
data/spikefinder.train/7.train.calcium.csv
data/spikefinder.train/7.train.spikes.csv
```

To download them by hand instead, for example on a machine where R has no internet access, run from this
folder:

```sh
mkdir -p data
curl -o data/spikefinder.train.zip https://s3.amazonaws.com/neuro.datasets/challenges/spikefinder/spikefinder.train.zip
unzip data/spikefinder.train.zip 'spikefinder.train/7.train.*' -d data
rm data/spikefinder.train.zip
```

## Outputs

| Output | In the paper |
|---|---|
| `fig/calcium_window.pdf` | Figure 5: the two reconstructions between 168 and 172 s, with lambda giving the true number of spikes (162) |
| `fig/calcium_timing.pdf` | Figure 6: computation time against n on simulated traces, one panel per spike rate |
| `fig/calcium_train_test.pdf` | not in the paper (spike-train distances on the training set, as in Figure 5 of Jewell et al.) |
| printed | identical spikes at each of the 60 values of lambda, the time of the training path (0.15 s against 2.23 s), and the speed-ups (6.6 to 11 times) and candidate counts of the timing study |

The paper's timings were measured on a single thread of an Intel i7-1370P laptop.
