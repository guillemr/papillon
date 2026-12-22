# Section 6.3: Exoplanet detection in Kepler light curves (Figure 7)

`kepler_aglais.R` redoes the Kepler application of CAPA (Fisch, Eckley and Fearnhead, 2022) with aglais,
papillon's version of CAPA (Section 5.3): each light curve is folded at every trial period from 1 to 200
days in steps of 0.01, binned, and scanned for collective and point anomalies with CAPA (R package
`anomaly`), with aglais, and with the same code as aglais using PELT pruning only. It checks that the
methods return the same anomalies, and times them.

**Run from this folder** (`paper_replication_materials/section6_3_kepler`).

## Redraw the figures and tables from the saved results (about a minute)

The scans and the timing study are cached in `results/` (`scan_<star>.rds`, `timing.rds`), so a plain
run only redraws the figures and prints the tables. It needs the R package `papillon` (see `../README.md`),
but not `anomaly`. The cached scans were computed in October 2026 with the development version of
papillon's code; the package returns the same anomalies on every series checked.

```sh
Rscript kepler_aglais.R
```

It downloads the light curves on first use (see Data below).

## Outputs

| Output | In the paper |
|---|---|
| `fig/kepler_timing.pdf` | Figure 7: time per folded series against its number of bins, and cumulative time of the scan |
| printed | the run times of the full scan (5.0 minutes with papillon, 5.1 hours with CAPA), the speed-ups above 8,000 bins (126 times against PELT pruning, 147 times against CAPA), the 47 series where CAPA misses an anomaly starting at the first bin, and the top-20 modes against the known planets |
| `fig/kepler_folded.pdf`, `fig/kepler_scan.pdf`, `fig/kepler_stars.pdf` | not in the paper (the folded curve and the scans, as in Figures 6, 7 and 16 of Fisch et al.) |

## Rerun the scans (about 12 CPU-hours, nearly all of it CAPA)

Delete a cache file in `results/` to redo its part. Requires the R package `anomaly` (the paper used
version 4.3.3):

```sh
Rscript server/install_packages.R      # anomaly and papillon, into ../Rlib
```

On one core:

```sh
R_LIBS=$PWD/../Rlib taskset -c 0 Rscript kepler_aglais.R
```

On a 32-core machine, `server/run_kepler.sh` runs the scans of the 7 stars in 4 interleaved chunks of periods each, one process per core (cores 0 to 27), then runs
`kepler_aglais.R` alone on core 0, which merges the chunks, runs the timing study (Kepler-1132, 120
periods, every method timed in a shuffled order, fastest of 3) and draws the figures:

```sh
screen -dmS papillon_kepler sh server/run_kepler.sh
```

Logs go to `logs/`, and `logs/done` is written at the end. Scans and the timing study save a checkpoint
as they go, so an interrupted run resumes where it stopped. A single chunk can be run with
`Rscript kepler_aglais.R scan <star> <chunk> <nchunks>`.

## Data

`data/Lightcurves.RData`: the whitened Kepler light curves of seven stars with confirmed planets, which
the R package `anomaly` distributed up to version 4.0.2. The script downloads `anomaly_4.0.2.tar.gz` from
the CRAN archive on first use and extracts the file. See `../README.md` for the terms.
