# ------------------------------------------------------------------
# kepler_aglais.R
#
# The application of CAPA (Fisch, Eckley and Fearnhead, 2022, "A linear time
# method for the detection of collective and point anomalies", Section 6 and
# Supplement 9.6), redone with aglais: detecting exoplanets in Kepler light
# curves with the transit method.
#
# Data: the whitened Kepler light curves of seven stars with confirmed planets
# that the R package anomaly shipped up to version 4.0.2 (Lightcurves; dropped
# from later versions). Downloaded once from the CRAN archive into
# data/Lightcurves.RData.
#
# Pipeline, as in the paper and anomaly's period_average():
#   1. fold the light curve at a trial period P (times modulo P) and average it
#      in bins of about one Kepler cadence (29.4 min). A planet of period P
#      piles its transits into the same few bins: a collective anomaly with a
#      lower mean. Periods P / j also do (one fold in j holds a transit);
#   2. standardise the binned series robustly, (x - median) / mad, as
#      anomaly's capa.uv() did (transform = robustscale);
#   3. detect collective and point anomalies with CAPA's default penalties,
#      beta = 4 log n and beta_tilde = 3 log n, minimum length 10;
#   4. record the strength of the strongest collective anomaly,
#      max_k Delta_mu,k with Delta_mu,k = |mean_k| / sqrt(sd_k), the sample
#      mean and standard deviation of anomaly k (the typical distribution is
#      N(0, 1) after step 2), for P from 1 to 200 days by 0.01 (19,901 periods).
#
# The model: the paper's analysis used the change in mean model (confirmed by the
# authors, Oct 2026), anomaly::capa(type = "mean"); aglais fits that model exactly.
# capa.uv's default, a change in mean and variance (type = "meanvar"), is scanned
# too, as an extra comparison only (it is not in the figures). aglais fits a change in mean
# with known variance, the model of anomaly::capa(type = "mean"), which is what
# a transit (a dip in brightness) calls for. Every star is also scanned with
# both CAPA models at every period: CAPA "mean" must return exactly aglais'
# anomalies, and CAPA "meanvar" is the alternative model; both give the run time
# of CAPA on the whole study.
#
# Outputs
#   fig/kepler_folded.pdf   Kepler-1132 folded at 62.8, 62.9 and 63.0 days (paper's Figure 6)
#   fig/kepler_scan.pdf     strongest change in mean vs period, Kepler-1132 (Figure 7)
#   fig/kepler_stars.pdf    the same for the seven stars (Figure 16)
#   fig/kepler_timing.pdf   run times: time per period against n, and the cumulative time of the scan
#   printed                 the top-20 modes against the known planets (Figure 17),
#                           exactness checks and run times
# Run times come from a separate timing study (Kepler-1132, 120 periods across the range of n, every
# detector timed in a shuffled order, fastest of 3) and from the scans themselves (one run per period).
# Scans and the timing study are cached in results/scan_<star>.rds and results/timing.rds: a rerun
# only redoes the tables and figures (delete a cache file to redo its part). A scan in progress is saved
# every 250 periods (results/scan_<star>_partial.rds) and an interrupted run resumes from there; so
# does the timing study (results/timing_partial.rds).
#
# Running. The scans take about 12 CPU-hours, nearly all of it CAPA's. They can be split over cores:
#   Rscript kepler_aglais.R scan <star> <chunk> <nchunks>
# scans periods chunk, chunk + nchunks, ... of one star into results/scan_<star>_chunk<c>of<k>.rds
# (interleaved, so that every chunk gets long and short periods) and stops; a later plain run merges the
# chunks of a star once they are all there. server/run_kepler.sh does this on 28 cores, then the plain run
# (timing study, tables, figures). Run times are per call, so splitting the scans does not change them.
#   taskset -c 0 Rscript kepler_aglais.R     # everything, on one core
# Run from this folder (paper_replication_materials/section6_3_kepler).
#
# Requires the R package anomaly (CRAN) for the scans and the timing study only: once their caches exist,
# the tables and figures are redrawn without it.
# ------------------------------------------------------------------

need_anomaly <- function()
  if (!requireNamespace("anomaly", quietly = TRUE)) stop("Package 'anomaly' is required: install.packages(\"anomaly\")")
library(papillon)   # aglais()

kepler_dir <- "results"   # cached scans and timing study
dir.create(kepler_dir, showWarnings = FALSE)
lc_file <- file.path("data", "Lightcurves.RData")
if (!file.exists(lc_file)) {
  dir.create("data", recursive = TRUE, showWarnings = FALSE)
  tgz <- tempfile(fileext = ".tar.gz")
  download.file("https://cran.r-project.org/src/contrib/Archive/anomaly/anomaly_4.0.2.tar.gz", tgz, quiet = TRUE)
  untar(tgz, files = "anomaly/data/Lightcurves.RData", exdir = tempdir())
  file.copy(file.path(tempdir(), "anomaly", "data", "Lightcurves.RData"), lc_file)
}
load(lc_file)   # Lightcurves: list of data.frame(Day, Brightness), named by KIC number

# Known planets and periods in days: the paper's Figure 17 (with the NASA Exoplanet Archive's letters for
# Kepler-356, which the paper swaps) and, for Kepler-24, which the paper leaves out, the two-decimal periods of
# anomaly's documentation. in_paper: the paper's answer to "period (or an integer fraction of it) in the top
# 20 modes".
stars <- data.frame(kic  = c("Kepler10965588", "Kepler1871056", "Kepler2307415", "Kepler3102384",
                             "Kepler3231341", "Kepler3447722", "Kepler4139816"),
                    name = c("Kepler-1132", "Kepler-264", "Kepler-356", "Kepler-454",
                             "Kepler-24", "Kepler-275", "Kepler-235"))
planets <- data.frame(
  star     = c("Kepler-1132", "Kepler-264", "Kepler-264", "Kepler-356", "Kepler-356", "Kepler-454", "Kepler-454",
               "Kepler-24", "Kepler-24", "Kepler-24", "Kepler-24", "Kepler-275", "Kepler-275", "Kepler-275",
               "Kepler-235", "Kepler-235", "Kepler-235", "Kepler-235"),
  planet   = c("b", "b", "c", "b", "c", "b", "c", "d", "b", "c", "e", "b", "c", "d", "b", "c", "d", "e"),
  period   = c(62.892, 40.806, 140.101261, 4.6127, 13.1216, 10.5738, 523.90, 4.24, 8.145, 12.33, 19.00,
               10.3007, 16.0881, 35.6761, 3.340, 7.824, 20.0605, 46.1836),
  in_paper = c("Yes (Fig. 7)", "Yes", "No", "No", "Yes", "Yes", "No", "-", "-", "-", "-", "No", "Yes", "Yes",
               "Yes", "No", "Yes", "Yes"))

periods <- round(seq(1, 200, by = 0.01), 2)
scan_methods <- c("aglais", "capa_mean", "capa_meanvar")   # every star, every period
top_k <- 20

# ---- preprocessing ------------------------------------------------------------------------------
# Fold at `period` and average in bins of width period / round(period / cadence), cadence the median time
# step, as anomaly's period_average(); bins are kept in phase order and empty bins dropped.
period_average <- function(day, brightness, period) {
  nbins <- round(period / median(diff(day)))
  step <- period / nbins
  idx <- ceiling((day %% period) / step)
  s <- rowsum(cbind(brightness, 1), idx)
  list(x = s[, 1] / s[, 2], phase = (as.numeric(rownames(s)) - 0.5) * step)
}
robust_scale <- function(x) (x - median(x)) / mad(x)

# ---- detection ----------------------------------------------------------------------------------
# Each returns the collective anomalies (start, end) and the point anomalies of the standardised series x.
detect <- list(
  aglais = function(x) {
    n <- length(x)
    r <- aglais(x, penalty = 4 * log(n), penalty_point = 3 * log(n), min_seg_len = 10)
    list(collective = r$collective, point = r$point)
  },
  capa_mean = function(x) capa_anomalies(x, "mean"),
  capa_meanvar = function(x) capa_anomalies(x, "meanvar")
)
capa_anomalies <- function(x, type) {
  n <- length(x)
  r <- anomaly::capa(x, beta = 4 * log(n), beta_tilde = 3 * log(n), type = type, min_seg_len = 10)
  ca <- anomaly::collective_anomalies(r)
  list(collective = data.frame(start = as.integer(ca$start), end = as.integer(ca$end)),
       point = as.integer(anomaly::point_anomalies(r)$location))
}
signature <- function(an) {
  paste(paste0(an$collective$start, "-", an$collective$end, collapse = ","), paste(an$point, collapse = ","), sep = "|")
}
# strongest collective anomaly: Delta_mu = |mean| / sqrt(sd); also its mean (a transit has mean < 0)
strongest <- function(x, coll) {
  if (nrow(coll) == 0) return(c(strength = 0, mean = 0))
  st <- mapply(function(s, e) { z <- x[s:e]; c(abs(mean(z)) / sqrt(sd(z)), mean(z)) }, coll$start, coll$end)
  k <- which.max(st[1, ])
  c(strength = st[1, k], mean = st[2, k])
}

# ---- scan -----------------------------------------------------------------------------------------
# For each period periods[idx]: n, and per method its strength, mean of the strongest anomaly, signature and
# elapsed time; the order of the methods is shuffled per period. The rows done so far are saved to `partial`
# every `checkpoint` periods, and a scan restarts from there.
elapsed <- function(expr) { t0 <- Sys.time(); force(expr); as.numeric(difftime(Sys.time(), t0, units = "secs")) }
checkpoint <- 250
scan_star <- function(lc, methods, partial, idx = seq_along(periods)) {
  need_anomaly()
  np <- length(idx)
  if (file.exists(partial)) {
    out <- readRDS(partial)
    cat(sprintf("    resuming after %d / %d periods\n", sum(!is.na(out$n)), np))
  } else {
    out <- data.frame(period = periods[idx], n = NA_integer_, time_binning = NA_real_)
    for (m in methods) {
      out[[paste0("strength_", m)]] <- NA_real_
      out[[paste0("mean_", m)]] <- NA_real_
      out[[paste0("sig_", m)]] <- NA_character_
      out[[paste0("time_", m)]] <- NA_real_
    }
  }
  for (i in which(is.na(out$n))) {
    tb <- elapsed(pa <- period_average(lc$Day, lc$Brightness, out$period[i]))
    x <- robust_scale(pa$x)
    out$n[i] <- length(x); out$time_binning[i] <- tb
    for (m in sample(methods)) {
      t <- elapsed(an <- detect[[m]](x))
      st <- strongest(x, an$collective)
      out[i, paste0(c("strength_", "mean_", "sig_", "time_"), m)] <- list(st[["strength"]], st[["mean"]], signature(an), t)
    }
    if (i %% checkpoint == 0) saveRDS(out, partial)
    if (i %% 2000 == 0) cat(sprintf("    %d / %d periods\n", i, np))
  }
  out
}

throttle_file <- "/sys/devices/system/cpu/cpu0/thermal_throttle/package_throttle_count"
throttle <- function() if (file.exists(throttle_file)) as.numeric(readLines(throttle_file)) else NA
throttle0 <- throttle()

# One chunk of one star (Rscript kepler_aglais.R scan <star> <chunk> <nchunks>), then stop; nothing to do
# once the chunk, or the merged scan of the star (the chunks are deleted after the merge), is there
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[1] == "scan") {
  k <- match(args[2], stars$name); chunk <- as.integer(args[3]); nchunks <- as.integer(args[4])
  if (is.na(k) || is.na(chunk) || is.na(nchunks) || chunk < 1 || chunk > nchunks) stop("usage: scan <star> <chunk> <nchunks>")
  f <- file.path(kepler_dir, sprintf("scan_%s_chunk%dof%d.rds", stars$name[k], chunk, nchunks))
  if (!file.exists(f) && !file.exists(file.path(kepler_dir, paste0("scan_", stars$name[k], ".rds")))) {
    cat(sprintf("scanning %s, chunk %d of %d\n", stars$name[k], chunk, nchunks))
    set.seed(1000 * k + chunk)
    partial <- sub("\\.rds$", "_partial.rds", f)
    saveRDS(scan_star(Lightcurves[[stars$kic[k]]], scan_methods, partial,
                      which((seq_along(periods) - 1) %% nchunks == chunk - 1)), f)
    unlink(partial)
  }
  quit(save = "no")
}

scans <- list()
for (k in seq_len(nrow(stars))) {
  cache <- file.path(kepler_dir, paste0("scan_", stars$name[k], ".rds"))
  # merge the chunks of a star scanned in parallel, once they are all there
  chunks <- Sys.glob(file.path(kepler_dir, sprintf("scan_%s_chunk*of*.rds", stars$name[k])))
  chunks <- chunks[!grepl("_partial", chunks)]
  if (!file.exists(cache) && length(chunks) &&
      length(chunks) == as.integer(sub(".*of([0-9]+)\\.rds$", "\\1", chunks[1]))) {
    merged <- do.call(rbind, lapply(chunks, readRDS))
    merged <- merged[order(merged$period), ]; rownames(merged) <- NULL
    stopifnot(identical(merged$period, periods))
    saveRDS(merged, cache)
    unlink(chunks)
  }
  if (file.exists(cache)) {
    scans[[stars$name[k]]] <- readRDS(cache)
    next
  }
  cat(sprintf("scanning %s (%s): %s\n", stars$name[k], stars$kic[k], paste(scan_methods, collapse = ", ")))
  set.seed(k)
  partial <- sub("\\.rds$", "_partial.rds", cache)
  scans[[stars$name[k]]] <- scan_star(Lightcurves[[stars$kic[k]]], scan_methods, partial)
  saveRDS(scans[[stars$name[k]]], cache)
  unlink(partial)
}
cat(sprintf("thermal throttle events during the scans: %s\n\n", format(throttle() - throttle0)))

# ---- exactness: aglais = CAPA "mean" -----------------------------------------------------------------
# anomaly::capa never reports an anomaly ending at t = 1 (its back-tracking stops at cursor > 1): where
# aglais has a point anomaly at bin 1, CAPA reports the rest. Checked on the full scans (Oct 2026): these are
# the only differences, and there aglais' answer has the lower penalised cost and equals OP's.
drop_t1 <- function(sig) sub("\\|1(,|$)", "|", sig)
cat("aglais against anomaly::capa(type = \"mean\"), same collective and point anomalies:\n")
for (s in names(scans)) {
  q <- scans[[s]]
  ok <- !is.na(q$sig_capa_mean)
  diff_raw <- q$sig_aglais[ok] != q$sig_capa_mean[ok]
  diff_t1 <- drop_t1(q$sig_aglais[ok]) != q$sig_capa_mean[ok]
  cat(sprintf("  %-12s %5d periods: %s\n", s, sum(ok),
              if (!any(diff_raw)) "all identical"
              else if (!any(diff_t1)) sprintf("identical but for %d periods with a point anomaly at bin 1, which CAPA does not report", sum(diff_raw))
              else sprintf("%d MISMATCHES (e.g. P = %s)", sum(diff_t1), paste(head(q$period[ok][diff_t1], 5), collapse = ", "))))
}

# ---- run times ----------------------------------------------------------------------------------------
slope <- function(n, t) { ok <- is.finite(t) & t > 0; unname(coef(lm(log(t[ok]) ~ log(n[ok])))[2]) }
r <- scans[["Kepler-1132"]]
# (a) Timing study, Kepler-1132: `n_timing` periods spread over the range of n, each binned series timed with
# aglais (papillon pruning), aglais with PELT pruning (the same C code and objective: the pruning alone), CAPA
# "mean" and CAPA "meanvar", and the binning itself. Every (period, method) pair is timed in a random order
# over the whole study, so that the laptop's throttled spells hit all sizes and methods alike; a call is
# timed 3 times in batches of at least 0.2 s and the fastest kept (calls over 2 s once). Cached in
# results/timing.rds.
n_timing <- 120
timing_cache <- file.path(kepler_dir, "timing.rds")
time_call <- function(f) {
  t <- elapsed(res <- f())
  if (t < 2) {
    k <- ceiling(0.2 / max(t, 1e-5))
    for (b in 1:2) t <- min(t, elapsed(for (i in seq_len(k)) f()) / k)
  }
  t
}
timing_methods <- c("binning", "aglais", "aglais_pelt", "capa_mean", "capa_meanvar")
if (file.exists(timing_cache)) {
  timing <- readRDS(timing_cache)
} else {
  need_anomaly()
  cat("timing study, Kepler-1132\n")
  lc <- Lightcurves[["Kepler10965588"]]
  set.seed(99)
  tp <- unique(round(exp(seq(log(1), log(200), length.out = n_timing)), 2))
  series <- lapply(tp, function(P) robust_scale(period_average(lc$Day, lc$Brightness, P)$x))
  timing_partial <- file.path(kepler_dir, "timing_partial.rds")
  if (file.exists(timing_partial)) {
    jobs <- readRDS(timing_partial)
  } else {
    jobs <- expand.grid(i = seq_along(tp), method = timing_methods, stringsAsFactors = FALSE)
    jobs <- jobs[sample(nrow(jobs)), ]
    jobs$time <- NA_real_
  }
  th0 <- throttle()
  for (j in which(is.na(jobs$time))) {
    x <- series[[jobs$i[j]]]; n <- length(x); P <- tp[jobs$i[j]]
    jobs$time[j] <- time_call(switch(jobs$method[j],
      binning = function() period_average(lc$Day, lc$Brightness, P),
      aglais = function() detect$aglais(x),
      aglais_pelt = function() aglais(x, penalty = 4 * log(n), penalty_point = 3 * log(n), min_seg_len = 10, method = "pelt"),
      capa_mean = function() detect$capa_mean(x),
      capa_meanvar = function() detect$capa_meanvar(x)))
    Sys.sleep(0.1)
    if (j %% 50 == 0) saveRDS(jobs, timing_partial)
  }
  timing <- reshape(jobs, idvar = "i", timevar = "method", direction = "wide")
  names(timing) <- sub("^time\\.", "time_", names(timing))
  timing$period <- tp[timing$i]; timing$n <- vapply(series, length, 1L)[timing$i]
  timing <- timing[order(timing$n), ]
  attr(timing, "throttle") <- throttle() - th0
  saveRDS(timing, timing_cache)
  unlink(timing_partial)
}
lab_t <- c(binning = "folding and binning", aglais = "aglais (papillon)", aglais_pelt = "aglais, PELT pruning",
           capa_mean = "CAPA, type \"mean\"", capa_meanvar = "CAPA, type \"meanvar\"")
cat(sprintf("\nTiming study, Kepler-1132: %d periods, n = %d to %d bins (thermal throttle events: %s)\n",
            nrow(timing), min(timing$n), max(timing$n), format(attr(timing, "throttle"))))
cat(sprintf("  %-32s %12s %12s %12s %8s\n", "time per period (ms)", "n < 1000", "n ~ 5000", "n > 8000", "slope"))
nb <- list(timing$n < 1000, timing$n > 4000 & timing$n < 6000, timing$n > 8000)
for (m in timing_methods) {
  t <- timing[[paste0("time_", m)]]
  cat(sprintf("  %-32s %12.3f %12.3f %12.3f %8.2f\n", lab_t[[m]], 1000 * median(t[nb[[1]]]), 1000 * median(t[nb[[2]]]),
              1000 * median(t[nb[[3]]]), slope(timing$n, t)))
}
for (m in c("aglais_pelt", "capa_mean", "capa_meanvar")) {
  ratio <- timing[[paste0("time_", m)]] / timing$time_aglais
  cat(sprintf("  %-32s x%.0f (n < 1000), x%.0f (n ~ 5000), x%.0f (n > 8000)\n", paste0(lab_t[[m]], " / aglais:"),
              median(ratio[nb[[1]]]), median(ratio[nb[[2]]]), median(ratio[nb[[3]]])))
}

# (b) The scans themselves: one run per period and method, timed inside the scan
cat("\nScans of the 19,901 periods, total time of the single runs (s):\n")
cat(sprintf("  %-12s %10s %10s %12s %14s %10s %10s\n", "", "binning", "aglais", "CAPA mean", "CAPA meanvar",
            "mean / ag", "meanvar / ag"))
tot <- do.call(rbind, lapply(stars$name, function(s) {
  q <- scans[[s]]
  data.frame(star = s, binning = sum(q$time_binning), aglais = sum(q$time_aglais), capa_mean = sum(q$time_capa_mean),
             capa_meanvar = sum(q$time_capa_meanvar))
}))
tot <- rbind(tot, data.frame(star = "all seven", t(colSums(tot[, -1]))))
for (i in seq_len(nrow(tot))) {
  cat(sprintf("  %-12s %10.1f %10.1f %12.0f %14.0f %10.0f %10.0f\n", tot$star[i], tot$binning[i], tot$aglais[i],
              tot$capa_mean[i], tot$capa_meanvar[i], tot$capa_mean[i] / tot$aglais[i], tot$capa_meanvar[i] / tot$aglais[i]))
}
cat(sprintf("  all seven stars: aglais %.1f min (binning %.1f min more), CAPA mean %.1f h, CAPA meanvar %.1f h\n",
            tot$aglais[8] / 60, tot$binning[8] / 60, tot$capa_mean[8] / 3600, tot$capa_meanvar[8] / 3600))

# ---- modes ----------------------------------------------------------------------------------------------
# Local maxima of the strength curve, highest first; a maximum within `sep` days of a higher one is the same
# peak and is skipped.
top_modes <- function(period, s, k = top_k, sep = 0.05) {
  m <- length(s)
  is_max <- s > 0 & c(TRUE, s[-1] > s[-m]) & c(s[-m] >= s[-1], TRUE)
  idx <- which(is_max)
  idx <- idx[order(-s[idx])]
  keep <- integer(0)
  for (i in idx) {
    if (length(keep) == k) break
    if (all(abs(period[i] - period[keep]) > sep)) keep <- c(keep, i)
  }
  data.frame(period = period[keep], strength = s[keep])
}
# Planet of the star whose period P has |mode - P / j| <= tol for some j in 1..jmax, else NA
explain_mode <- function(p, pl, jmax = 10, tol = 0.015) {
  for (j in seq_len(jmax)) {
    hit <- which(abs(p - pl$period / j) <= tol)
    if (length(hit)) return(sprintf("%s%s", pl$planet[hit[1]], if (j == 1) "" else paste0("/", j)))
  }
  NA_character_
}

cat(sprintf("\nTop %d modes of the strongest change in mean, per star (paper's Figure 17), with aglais (change in\n", top_k))
cat("mean, = CAPA mean, the paper's model) and with CAPA meanvar. A planet is found if its period P or P/j (j <= 10) is within\n")
cat("0.015 days of a top mode.\n")
planet_rank <- function(planet, md) {
  ranks <- which(!is.na(md$explained) & sub("/.*", "", md$explained) == planet)
  if (length(ranks)) sprintf("%d (%s)", ranks[1], md$explained[ranks[1]]) else "-"
}
modes <- list(); modes_mv <- list(); fig17 <- data.frame()
for (s in stars$name) {
  q <- scans[[s]]
  pl <- planets[planets$star == s, ]
  for (m in c("aglais", "capa_meanvar")) {
    md <- top_modes(q$period, q[[paste0("strength_", m)]])
    md$explained <- vapply(md$period, explain_mode, "", pl = pl)
    if (m == "aglais") modes[[s]] <- md else modes_mv[[s]] <- md
    cat(sprintf("  %-12s %-8s %s\n", s, if (m == "aglais") "aglais" else "meanvar", paste(sprintf("%.2f%s", md$period,
        ifelse(is.na(md$explained), "*", paste0("[", md$explained, "]"))), collapse = " ")))
  }
  fig17 <- rbind(fig17, data.frame(planet = paste0(s, " ", pl$planet), period = pl$period,
                                   aglais = unname(vapply(pl$planet, planet_rank, "", md = modes[[s]])),
                                   capa_meanvar = unname(vapply(pl$planet, planet_rank, "", md = modes_mv[[s]])),
                                   paper = pl$in_paper))
}
cat("  (* = not an integer fraction of a known planet's period)\n\n")
cat(sprintf("Rank of the first top-%d mode at P / j of each planet ('-': none), and the paper's answer:\n", top_k))
print(fig17, row.names = FALSE)
cat(sprintf("Unexplained top-%d modes over the seven stars: aglais %d, CAPA meanvar %d\n", top_k,
            sum(vapply(modes, function(m) sum(is.na(m$explained)), 0)), sum(vapply(modes_mv, function(m) sum(is.na(m$explained)), 0))))

md_mv <- modes_mv[["Kepler-1132"]]
cat(sprintf("\nKepler-1132: highest mode %.2f days with aglais (change in mean), %.2f days with CAPA meanvar (the paper: 62.89)\n",
            modes[["Kepler-1132"]]$period[1], md_mv$period[1]))
cat(sprintf("  strongest anomaly at the highest aglais mode: mean %.2f (a dip)\n",
            r$mean_aglais[which(r$period == modes[["Kepler-1132"]]$period[1])]))

# ---- figures ---------------------------------------------------------------------------------------------
col_aglais <- "#2a78d6"; col_capa <- "#eb6834"; ink <- "#0b0b0b"; ink2 <- "#52514e"; rule <- "#b5b3ad"
par_base <- list(fg = ink2, col.axis = ink2, col.lab = ink, col.main = ink, las = 1, mgp = c(2.2, 0.6, 0), tcl = -0.3)

# Figure 6: Kepler-1132 folded at three periods, with aglais' anomalies; bottom row: around the transit
lc <- Lightcurves[["Kepler10965588"]]
folds <- lapply(c(62.8, 62.9, 63.0), function(P) {
  pa <- period_average(lc$Day, lc$Brightness, P)
  x <- robust_scale(pa$x)
  list(P = P, phase = pa$phase, x = x, an = detect$aglais(x))
})
tr <- folds[[2]]$an$collective   # the transit found at 62.9 days
zoom <- c(folds[[2]]$phase[tr$start[1]] - 1.5, folds[[2]]$phase[tr$end[1]] + 1.5)
ylim <- range(unlist(lapply(folds, `[[`, "x")))
pdf(file.path("fig", "kepler_folded.pdf"), width = 10, height = 6)
op <- do.call(par, c(par_base, list(mfrow = c(2, 3), mar = c(3.5, 3.5, 2, 0.5))))
for (row in 1:2) for (f in folds) {
  xlim <- if (row == 1) range(f$phase) else zoom
  plot(f$phase, f$x, pch = 16, cex = if (row == 1) 0.25 else 0.5, col = ink2, xlim = xlim, ylim = ylim,
       xlab = "phase (days)", ylab = "binned brightness (robust z)", bty = "l", font.main = 1, cex.main = 1,
       main = sprintf("folded at %.1f days%s", f$P, if (row == 2) ", around the transit" else ""))
  for (k in seq_len(nrow(f$an$collective))) {
    s <- f$an$collective$start[k]; e <- f$an$collective$end[k]
    rect(f$phase[s], ylim[1] - 1, f$phase[e], ylim[2] + 1, col = adjustcolor(col_aglais, 0.18), border = NA)
    segments(f$phase[s], mean(f$x[s:e]), f$phase[e], mean(f$x[s:e]), col = col_aglais, lwd = 2)
  }
  points(f$phase[f$an$point], f$x[f$an$point], col = col_capa, pch = 1, cex = 0.9, lwd = 1.5)
  if (row == 1 && f$P == 62.8) legend("bottomleft", c("collective anomaly (its mean)", "point anomaly"),
                                      col = c(col_aglais, col_capa), lwd = c(2, NA), pch = c(NA, 1), bty = "n",
                                      cex = 0.85, text.col = ink2)
}
par(op); invisible(dev.off())

# Figure 7: strongest change in mean vs period, Kepler-1132, aglais (= CAPA mean, the paper's model)
pdf(file.path("fig", "kepler_scan.pdf"), width = 9, height = 2.9)
op <- do.call(par, c(par_base, list(mfrow = c(1, 1), mar = c(3.3, 3.8, 1.8, 0.5))))
for (m in "aglais") {
  s <- r[[paste0("strength_", m)]]
  plot(r$period, s, type = "h", col = if (m == "aglais") col_aglais else col_capa, lwd = 0.6, bty = "l",
       xlab = "period (days)", ylab = expression(max[k] ~ Delta[mu*","*k]), font.main = 1, cex.main = 0.95,
       main = "aglais: change in mean (= CAPA type \"mean\")")
  abline(v = 62.892 / (1:3), col = rule, lty = 2)
  top <- if (m == "aglais") modes[["Kepler-1132"]]$period[1] else md_mv$period[1]
  text(top, max(s), sprintf("%.2f", top), pos = 2, cex = 0.8, col = ink, xpd = NA)
}
par(op); invisible(dev.off())

# Figure 16: the seven stars, aglais
pdf(file.path("fig", "kepler_stars.pdf"), width = 10, height = 9)
op <- do.call(par, c(par_base, list(mfrow = c(4, 2), mar = c(3.2, 3.8, 2.4, 0.5))))
for (st in stars$name) {
  q <- scans[[st]]
  plot(q$period, q$strength_aglais, type = "h", col = col_aglais, lwd = 0.5, bty = "l", xlab = "period (days)",
       ylim = c(0, max(q$strength_aglais, 0.1)), ylab = expression(max[k] ~ Delta[mu*","*k]))
  title(st, line = 1.2, font.main = 1, cex.main = 0.95)
  pl <- planets[planets$star == st & planets$period <= 200, ]
  abline(v = pl$period, col = rule, lty = 2)
  mtext(pl$planet, side = 3, at = pl$period, line = -0.3, cex = 0.8 * par("cex"), col = ink)   # axis() would drop close labels
  md <- modes[[st]]
  points(md$period, md$strength, pch = ifelse(is.na(md$explained), 4, 16), cex = 0.6,
         col = ifelse(is.na(md$explained), col_capa, ink))
}
plot.new()
legend("center", c("strongest change in mean (aglais)", "known planet period", "top-20 mode: P / j of a planet",
                    "top-20 mode: not P / j of a planet"), col = c(col_aglais, rule, ink, col_capa), lty = c(1, 2, NA, NA),
       pch = c(NA, NA, 16, 4), bty = "n", text.col = ink2)
par(op); invisible(dev.off())
# Run times: time per period against n (timing study), and the cumulative time of the Kepler-1132 scan
log_axis <- function(side) {
  lim <- if (side %in% c(1, 3)) par("usr")[1:2] else par("usr")[3:4]
  k <- seq(ceiling(lim[1]), floor(lim[2]))
  axis(side, at = 10^k, labels = parse(text = paste0("10^", k)))
}
col_t <- c(binning = ink2, aglais = col_aglais, aglais_pelt = "#1baf7a", capa_mean = col_capa, capa_meanvar = "#4a3aa7")
pch_t <- c(binning = 4, aglais = 16, aglais_pelt = 15, capa_mean = 17, capa_meanvar = 2)
fig_methods <- setdiff(timing_methods, c("binning", "capa_meanvar"))   # detection only: binning is preprocessing
pdf(file.path("fig", "kepler_timing.pdf"), width = 10, height = 4.2)
op <- do.call(par, c(par_base, list(mfrow = c(1, 2), mar = c(3.5, 4.2, 2.2, 0.5))))
yl <- range(unlist(timing[, paste0("time_", fig_methods)]))
plot(NA, xlim = range(timing$n), ylim = yl * c(1, 20), log = "xy", xaxt = "n", yaxt = "n", bty = "l",
     xlab = "n (bins of the folded light curve)", ylab = "time per period (s)")
title("time per period, Kepler-1132", line = 1, font.main = 1, cex.main = 0.95, col.main = ink)
log_axis(1); log_axis(2)
for (m in fig_methods) {
  t <- timing[[paste0("time_", m)]]
  points(timing$n, t, pch = pch_t[[m]], cex = 0.45, col = adjustcolor(col_t[[m]], 0.6))
  fit <- lowess(log(timing$n), log(t), f = 0.3)
  lines(exp(fit$x), exp(fit$y), col = col_t[[m]], lwd = 2, lty = if (m == "binning") 2 else 1)
}
# no fitted slopes in the legend: for small n the time is mostly a fixed per-call overhead (aglais is flat
# up to about 1000 bins), so a slope fitted over the whole range says little about the growth in n
legend("topleft", lab_t[fig_methods], col = col_t[fig_methods], pch = pch_t[fig_methods], lwd = 2, lty = 1, bty = "n",
       cex = 0.75, text.col = ink2)
scan_m <- c("aglais", "capa_mean")
cum <- sapply(scan_m, function(m) cumsum(r[[paste0("time_", m)]]))
plot(NA, xlim = range(r$period), ylim = c(min(cum[cum > 0]), max(cum) * 20), log = "y", yaxt = "n", bty = "l",
     xlab = "period scanned up to (days)", ylab = "cumulative time (s)")
title("the 19,901-period scan, Kepler-1132", line = 1, font.main = 1, cex.main = 0.95, col.main = ink)
log_axis(2)
for (m in scan_m) lines(r$period, cum[, m], col = col_t[[m]], lwd = 2, lty = if (m == "binning") 2 else 1)
legend("topleft", sprintf("%s: %s", lab_t[scan_m], vapply(cum[nrow(cum), ], function(t)
         if (t < 120) sprintf("%.0f s", t) else sprintf("%.0f min", t / 60), "")),
       col = col_t[scan_m], lwd = 2, lty = 1, bty = "n", cex = 0.75, text.col = ink2)
par(op); invisible(dev.off())
cat("\nfigures: fig/kepler_folded.pdf, fig/kepler_scan.pdf, fig/kepler_stars.pdf, fig/kepler_timing.pdf\n")
