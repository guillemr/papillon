# Section 6.1: ChIP-seq peak detection (CROCS on the McGill benchmark), Figure 4

> **Saved results.** The per-profile results behind Figure 4 (`results/`, one small rds per profile and
> method, about 33 MB in all) are not part of this folder: Figure 4 can only be redrawn by re-running the
> campaign below (about 47 CPU-hours, nearly all of it PELT), or by adding a copy of `results/`.

For every coverage profile of the McGill ChIP-seq benchmark (chip-seq-chunk-db, Hocking et al.,
2017), compute all the optimal models with 1 to 9 peaks with three solvers, and record the run time
and the size of the profile.

- **model**: negative binomial loss on the raw counts at a dispersion `phi`, no constraint on the
  sequence of changes (CROCS' `std` graph). Peaks are read off the fitted means with CROCS'
  `maxjump` rule, so a given number of peaks can come with several numbers of changes — and some
  peak counts are simply unreachable on some profiles.
- **search**: CROCS (Liehrmann, Rigaill and Hocking, 2021), ported to base R in `1_run_all.R`.
- **solvers**: `papillon` and `pelt` (R package `papillon`, `loss = "negbin"`, weights = run lengths), and `gfpop`
  (`type = "negbin"`), **patched** — see below.
- **scale**: 2 752 profiles × 3 methods = 8 256 jobs, one rds each. The paper's figure uses 2 730
  of them: the 22 missing profiles are the largest of the benchmark and had not finished.

| file | what it does |
|---|---|
| `0_download_cov.R` | downloads the 129 `counts.RData` (229 MB) into `data/`, writes `data/cov_files.tsv` |
| `1_run_all.R` | the campaign: one rds per profile and method into `results/<method>/` |
| `2_check_peaks.R` | counts, from the rds alone, the profiles whose changepoints differ from `pelt`'s at some peak count; prints only |
| `3_plot_runtime.R` | `fig/runtime_chipseq_benchmark.pdf`: runtime against profile length, and relative to papillon |
| `gfpop-master/` | gfpop 1.1.1 with a `phi` argument added (version 1.1.1.9000) |

## Requirements on a new machine

- R (built against 4.6.1 here) and the R package `papillon` (see `../README.md`).
- **Rcpp** (1.1.2 here), needed to compile the patched gfpop.
- **ggplot2** (4.0.3 here), for step 3 only.
- Disk: 229 MB for `data/`, about 4 KB per rds, plus ~4 MB for `Rlib/`.
- Memory: about **300 MB per process** at the peak (the largest chunk holds 4.1 M rows, and the
  per-base expansion used for `phi` adds 35 MB), so roughly 9 GB for 30 processes.

## Setup, once per machine

Everything below assumes this folder (`paper_replication_materials/section6_1_chipseq`) as the working directory.

**1. Build the patched gfpop into this folder's own library.** The compiled code does not travel:
`Rlib/` must be rebuilt on every machine, whatever was copied over.

```bash
mkdir -p Rlib && R CMD INSTALL --library=Rlib gfpop-master
```

Released gfpop estimates the negative binomial dispersion itself and divides the data by it, with no
way to pass another value. On these profiles that estimate is **negative** (−10.4 on the run-length
counts, NaN on the per-base counts), because a single under-dispersed window drags the mean below
zero, and gfpop then returns one change whatever the penalty. The patch adds a `phi` argument to
`gfpop()` and `gfpopTransfer()`; without `phi` the released behaviour is unchanged.

If this step is skipped, `1_run_all.R` detects the missing argument and **skips the gfpop arm** with
a message rather than filling the results with degenerate models.

**2. Download the data** (229 MB, first run only; a rerun fetches nothing).

```bash
Rscript 0_download_cov.R
```

## Check it works, on one small chunk

Before committing 30 cores for hours, run the smallest chunk of the benchmark: row 119 of
`cov_files.tsv`, `H3K4me3_XJ_immune` chunk 2, 13 kB, 27 profiles of 87 to 344 runs. Under a minute
for the three methods, including the one-off build of the C core.

```bash
Rscript 1_run_all.R all 119 129
```

Append a `1` to stop after a single profile (`... all 119 129 1`). One line is printed per job:

```
McGill0005   papillon   n=     90      0.2s  112 calls  78 models  peaks: 1,2,3,4,5,6,7,8,9
```

Then check what came out:

```bash
Rscript -e 'R <- "results"; f <- basename(Sys.glob(file.path(R, "papillon", "*.rds"))); bad <- flags <- 0; for (x in f) { r <- lapply(c("papillon","pelt","gfpop"), function(m) { p <- file.path(R, m, x); if (file.exists(p)) readRDS(p) }); names(r) <- c("papillon","pelt","gfpop"); cols <- setdiff(names(r$papillon$models), "time_s"); if (!is.null(r$pelt) && !isTRUE(all.equal(r$papillon$models[cols], r$pelt$models[cols], tolerance = 0))) bad <- bad + 1; flags <- flags + sum(vapply(r[!vapply(r, is.null, TRUE)], function(z) !isTRUE(z$status$loss_monotone), TRUE)) }; cat(sprintf("%d profiles, %d rds\npapillon != pelt : %d  (must be 0)\nloss not monotone: %d jobs\n", length(f), length(Sys.glob(file.path(R, "*", "*.rds"))), bad, flags))'
```

What it should say on that chunk: **81 rds**, **`papillon != pelt : 0`**, and a handful of
`loss not monotone` — 5 of 81 here, all of them gfpop. The first is the real test: papillon and PELT
are two prunings of the same exact dynamic programme, so they must return the same `lambda`,
`changepoints`, `peaks` and `loss` on every profile, to the bit. Anything else is a bug.

If the gfpop rds are missing entirely, step 1 of the setup was skipped — the run prints why.

## Run the campaign on 30 threads

```bash
mkdir -p logs && seq 1 129 | xargs -P 30 -I{} sh -c 'Rscript 1_run_all.R all {} 129 > logs/crocs_{}.log 2>&1'
```

Run it inside `tmux` so it survives the end of the ssh session.

**Why 129 shards and not 30.** `1_run_all.R <method> <shard> <nshard>` selects *chunks*, not
profiles. With `nshard = 30` each process is handed four or five chunks and keeps them to the end,
so whoever draws the big ones finishes hours after the others — and 74 % of the cost sits in the
11 % of profiles above 35 000 runs. With `nshard = 129` each task is a single chunk and `xargs -P 30`
acts as a work queue: a core that frees up takes the next chunk.

Nothing needs to be cleaned up before a rerun. A profile whose rds exists is skipped, which is both
the resume mechanism and what makes parallel shards safe.

## Monitoring

```bash
watch -n 60 'ls results/*/*.rds | wc -l; grep -lE "CAPPED|LOSS NOT MONOTONE" logs/*.log | wc -l'
```

The target is **8 256** files. `CAPPED` means a search hit its solver-call ceiling; `LOSS NOT
MONOTONE` means a solver returned a loss that rises when changes are added, which an exact solver
cannot do — on the 33 profiles measured so far it fired for gfpop on 5 of them and never for
papillon or PELT.

## Who is suboptimal

```bash
Rscript 2_check_peaks.R
```

## The figure

```bash
Rscript 3_plot_runtime.R
```

Reads whatever is in `results/`, so it can be run while the campaign is still filling up.