# Section 4: Simulations (Figure 3)

`losses_large_n.R` times papillon against DUST, FPOP, gfpop and PELT for four losses, and
`plot_losses_large_n.R` draws Figure 3 (`fig/losses_large_n.pdf`) and prints the numbers quoted in Section 4.

**Run every command from this folder** (`paper_replication_materials/section4_simulations`). The scripts
write `results/`, `fig/` and `logs/` here, and the install scripts put the R packages in `../Rlib`.

## What is where

| File | What it does | Writes |
|---|---|---|
| `losses_large_n.R` | The timing study. Losses: Gaussian, Poisson, Bernoulli, Gamma. n = 10^4 .. 10^6 (half decades, 100 signals per n), 10^7 and 10^8 (20 signals each). Penalty k log(n), k ~ U(0.2, 10). Methods: papillon (R package `papillon`), DUST, PELT (`papillon(method = "pelt")`), FPOP (Gaussian loss), gfpop (Poisson and Gamma losses, n <= 10^6). On every signal it checks that the methods return the same segmentation and the same F(n), except gfpop, which only has to be no better (see below). | `results/losses_large_n_<loss>.rds` (or `$OUT`) |
| `plot_losses_large_n.R` | Draws Figure 3 from the saved results, and prints the slopes, mean runtimes, candidates per step and gfpop / papillon runtime ratios quoted in the text. | `fig/losses_large_n.pdf` (Figure 3), `fig/losses_large_n_gauss.pdf` (not in the paper), `results/losses_large_n.rds` (the merged results) |
| `server/run_losses_large_n.sh` | Runs `losses_large_n.R` as four parallel processes, one loss per core, then `plot_losses_large_n.R`. | per-loss `.rds`, logs in `logs/` |
| `server/install_packages_O2.sh`, `server/Makevars.O2` | Installs papillon and the compared packages into `../Rlib`, compiled with plain `-g -O2`. | `../Rlib`, `logs/install_packages_O2.log` |
| `server/install_fpop_patched.sh`, `server/fpop_2019.08.26.tar.gz` | Installs the old `fpop` package (for FPOP's candidate counts), with a fix for a heap overflow. | `../Rlib` |

`results/` holds the per-loss results of the run behind Figure 3 and their merge (`losses_large_n.rds`). That run
used papillon 0.1.0 (`../../papillon_R_package`), on the server described below, on 11 December 2026.

## Redraw Figure 3 and the numbers of Section 4 from the saved results (seconds)

```sh
Rscript plot_losses_large_n.R
```

Only base R is needed for this.

## Rerun the study

The full run takes about 3.5 hours on an Intel Xeon (Skylake, 2.1 GHz) virtual machine with 125 GB of RAM,
Ubuntu 24.04 and R 4.6.1, with each loss pinned to its own core. A process needs 10 to 15 GB of RAM at
n = 10^8.

### Requirements

- The R package `papillon` (`../../papillon_R_package`), `fpopw` 1.1 and `gfpop` 1.1.2 (CRAN), and `dust`
  0.2.3 (GitHub `vrunge/dust`, commit `5f72b5a`). The script stops if the dust version is wrong.
- The old `fpop` package, patched (version 2019.08.26.1), for FPOP's candidate counts.
- Every method compiled alike, with plain `-g -O2` (Ubuntu's R adds hardening flags by default). The two
  install scripts build every package that way, into `../Rlib`:

```sh
sh server/install_packages_O2.sh     # papillon, Rcpp, fpopw, gfpop, dust; must report 0 compile lines with hardening flags
sh server/install_fpop_patched.sh    # fpop 2019.08.26.1
```

### 1. Smoke test (about 1 minute)

Every method and check, on n = 1000 and 3000 with 3 signals each, written to a temporary file:

```sh
mkdir -p logs
R_LIBS=$PWD/../Rlib R_MAKEVARS_USER=$PWD/server/Makevars.O2 SMOKE=1 Rscript losses_large_n.R > logs/smoke.log 2>&1; echo exit $?
grep -n "CFLAGS =\|failing a check\|Error" logs/smoke.log
```

A good run exits with 0, prints `packages built with CFLAGS = -g -O2` and `Signals failing a check: 0`.

### 2. Full run (about 3.5 hours on 4 cores)

```sh
screen -dmS papillon_large_n sh server/run_losses_large_n.sh          # all four losses
screen -dmS papillon_large_n sh server/run_losses_large_n.sh poisson  # only some losses; the plot reads the others' files
```

The script starts one process per loss, pinned to cores 2, 6, 10 and 14 (edit the `case` block to change
them), each with a 40 GB memory cap and a cap of one hour per method call. Progress is in
`logs/losses_large_n_<loss>.log`, one line per signal, and a checkpoint is written after each (loss, n): an
interrupted run resumes where it stopped. At the end, `logs/losses_large_n.done` holds every exit code
(`gauss=0 poisson=0 bern=0 gamma=0 plot=0` for a successful run), and `plot_losses_large_n.R` draws
Figure 3.

PELT is quadratic on these signals. It is run until its median time at some n exceeds 5 seconds, which
happens after n = 10^5. gfpop is run up to n = 10^6 (`GFPOP_MAX_N`): it needs about 10 GB of RAM at
n = 10^7, and far more on some Poisson signals.

In the saved run every check passes, with no call dropped. gfpop returns papillon's segmentation on all
500 Gamma signals but on only 448 of the 500 Poisson signals: on the other 52 its F(n) is higher, by 1 to
260, often because of spurious changes in the first few observations. The log counts these as "gfpop strictly
worse", not as failures. Because gfpop runs at the same time on the Poisson and Gamma cores, PELT on the
Gaussian loss takes 7.3 s on average at n = 10^5 in this run, against 6.2 s on the idle server.

## Environment variables of `losses_large_n.R`

| Variable | Effect |
|---|---|
| `LOSSES=gauss,poisson` | Runs only these losses. The seeds do not depend on it, so the signals stay the same. |
| `METHODS=papillon,dust` | Runs only these methods (papillon always runs: every check compares with it). |
| `OUT=<file.rds>` | Results file (default `results/losses_large_n.rds`). |
| `SMOKE=1` | Quick check on a tiny grid (step 1). |
| `TIME_CAP=<seconds>` | Cap per method call (default 3600). |
| `N_MIN`, `N_MAX` | Run part of the n grid only (same signals). |
| `GFPOP_MAX_N` | Largest n at which gfpop runs (default 10^6). |
