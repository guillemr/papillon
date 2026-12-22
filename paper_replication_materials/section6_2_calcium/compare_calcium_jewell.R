# ------------------------------------------------------------------
# Replication of the calcium imaging application of Jewell, Hocking,
# Fearnhead and Witten (2020), "Fast nonconvex deconvolution of calcium
# imaging data", Biostatistics 21(4), with two methods only:
#
#   theirs  FastLZeroSpikeInference::estimate_spikes (functional pruning)
#   ours    papillon with decay (papillon::papillon(..., decay = gam))
#
# Both solve their L0 problem (3), without the positivity constraint:
#   minimise 0.5 sum_t (y_t - c_t)^2 + lambda #{t >= 2 : c_t != gam c_{t-1}},
# i.e. papillon's gaussian loss with decay gam and penalty 2 lambda; a spike
# at t is a new segment starting at t. Their package floors the calcium,
# c_t = max(gam c_{t-1}, EPS) with EPS = 1e-4, so its solutions can differ
# from the pure decay model when a fitted segment decays below EPS (in
# practice: when lambda is small and hundreds of spikes are estimated).
# Set constraint_theirs <- TRUE to use their constrained problem (2)
# (positive spikes only) for their curves instead; papillon cannot solve
# (2), which constrains consecutive segments.
#
# Data: spikefinder challenge, dataset 7 (GCaMP6f, V1, Chen et al. 2013),
# cell 13, first 200 s at 100 Hz: training set 0-100 s (75 true spikes),
# test set 100-200 s. gam = 1 - 0.01 / 0.7 (their "fast indicator"
# value, 0.986). The data are downloaded on first use (35 MB); they are not
# included because their source, CRCNS.org, does not permit redistribution.
#
#   fig/calcium_train_test.pdf  their Figure 5: spike-train measures on the
#       training set against the number of estimated spikes (one point per
#       lambda), and the test-set spikes for the lambda selected by each
#       measure. The paper does not report the parameters of the van Rossum
#       and Victor-Purpura distances; tau_vr and q_vp below are our choice.
#   fig/calcium_window.pdf      their Figure 7 (left panel, problem (3)):
#       168-172 s, with lambda set so that the number of estimated spikes on
#       the full 200 s equals the number of true spikes (162).
#   fig/calcium_timing.pdf      their Figure 4: computation time for problem
#       (3) with lambda = 1 on traces simulated from their AR(1) model,
#       gam = 0.998, sd = 0.15, Poisson(theta) spikes, theta in
#       {0.001, 0.01, 0.1}, n = 10^3 .. 10^6.
#
# Requires FastLZeroSpikeInference (GitHub):
#   remotes::install_github("jewellsean/FastLZeroSpikeInference")
#
# Run from this folder (paper_replication_materials/section6_2_calcium), pinned to one core:
#   taskset -c 0 Rscript compare_calcium_jewell.R
# ------------------------------------------------------------------

if (!requireNamespace("FastLZeroSpikeInference", quietly = TRUE)) {
  stop("Package 'FastLZeroSpikeInference' is required (see the header of this script)")
}

library(papillon)
dir.create("fig", showWarnings = FALSE)

constraint_theirs <- FALSE   # TRUE: their curves solve problem (2) instead of (3)
tau_vr <- 0.1                # van Rossum time constant (s)
q_vp <- 10                   # Victor-Purpura cost of moving a spike, per second
fs <- 100                    # sampling rate (Hz)
gam <- 1 - (1 / fs) / 0.7    # fast indicator, as in the paper

col_theirs <- "#D55E00"
col_ours <- "#0072B2"

# ---- data -------------------------------------------------------------------
data_dir <- file.path("data", "spikefinder.train")
if (!file.exists(file.path(data_dir, "7.train.calcium.csv"))) {
  zip <- tempfile(fileext = ".zip")
  options(timeout = max(600, getOption("timeout")))   # R's default, 60 s, is short for 35 MB
  download.file("https://s3.amazonaws.com/neuro.datasets/challenges/spikefinder/spikefinder.train.zip",
                zip, mode = "wb")
  unzip(zip, files = file.path("spikefinder.train", c("7.train.calcium.csv", "7.train.spikes.csv")),
        exdir = "data")
}
fluo <- read.csv(file.path(data_dir, "7.train.calcium.csv"))[[13]][1:(200 * fs)]
true_counts <- read.csv(file.path(data_dir, "7.train.spikes.csv"))[[13]][1:(200 * fs)]
train <- 1:(100 * fs)
test <- (100 * fs + 1):(200 * fs)

# ---- the two methods: spike indices (a spike at t starts a segment at t) -----
fit_theirs <- function(y, lambda) {
  FastLZeroSpikeInference::estimate_spikes(y, gam = gam, lambda = lambda, constraint = constraint_theirs)$spikes
}
fit_ours <- function(y, lambda) {
  papillon(y, penalty = 2 * lambda, decay = gam)$changepoints + 1
}
methods <- list(theirs = fit_theirs, ours = fit_ours)
labels <- c(theirs = sprintf("FastLZeroSpikeInference%s", if (constraint_theirs) " (constrained)" else ""),
            ours = "papillon (decay)")

# Calcium under the pure decay model (least squares in each segment); for
# theirs, the package's own estimate
calcium_ours <- function(y, spikes) {
  b <- c(0, spikes - 1, length(y))
  unlist(lapply(seq_len(length(b) - 1), function(k) {
    w <- gam^(0:(b[k + 1] - b[k] - 1))
    sum(y[(b[k] + 1):b[k + 1]] * w) / sum(w^2) * w
  }))
}
calcium_theirs <- function(y, lambda) {
  f <- FastLZeroSpikeInference::estimate_spikes(y, gam = gam, lambda = lambda, constraint = constraint_theirs,
                                                estimate_calcium = TRUE)
  f$estimated_calcium
}

# ---- spike-train measures (times in seconds) --------------------------------
spike_times <- function(counts) rep(which(counts > 0), counts[counts > 0]) / fs

# van Rossum (2001) distance, closed form of Houghton and Kreuz (2012)
van_rossum <- function(t1, t2, tau = tau_vr) {
  k <- function(a, b) if (length(a) && length(b)) sum(exp(-abs(outer(a, b, "-")) / tau)) else 0
  sqrt(max(0, (k(t1, t1) + k(t2, t2) - 2 * k(t1, t2)) / 2))
}

# Victor and Purpura (1996) distance: 1 per spike inserted or deleted, q |dt| per spike moved
victor_purpura <- function(t1, t2, q = q_vp) {
  n1 <- length(t1); n2 <- length(t2)
  if (n1 == 0 || n2 == 0) return(n1 + n2)
  prev <- 0:n2
  for (i in seq_len(n1)) {
    v <- pmin(prev[-1] + 1, prev[-(n2 + 1)] + q * abs(t1[i] - t2))
    w <- c(i, v)                              # then the insertions along the row
    prev <- cummin(w - (0:n2)) + (0:n2)
  }
  prev[n2 + 1]
}

# correlation of the spike counts downsampled to 25 Hz (Theis et al., 2016)
corr_25hz <- function(est_idx, counts) {
  bins <- (seq_along(counts) - 1) %/% (fs / 25)
  est <- tabulate(est_idx, nbins = length(counts))
  e <- tapply(est, bins, sum); tr <- tapply(counts, bins, sum)
  if (sd(e) == 0) return(0)
  cor(e, tr)
}

measures <- function(est_idx, counts) {
  t_est <- est_idx / fs; t_true <- spike_times(counts)
  c(vr = van_rossum(t_est, t_true), vp = victor_purpura(t_est, t_true), cor = corr_25hz(est_idx, counts))
}

elapsed <- function(expr) {
  t0 <- Sys.time()
  force(expr)
  as.numeric(difftime(Sys.time(), t0, units = "secs"))
}

# ==========================================================================
# Part 1 -- their Figure 5: select lambda on the training set, apply to the test set
# ==========================================================================
lambdas <- 10^seq(-1, 1.7, length.out = 60)
path <- list()
fit_time <- c(theirs = 0, ours = 0)
for (m in names(methods)) {
  rows <- lapply(lambdas, function(lambda) {
    fit_time[[m]] <<- fit_time[[m]] + elapsed(sp <- methods[[m]](fluo[train], lambda))
    c(lambda = lambda, n_spikes = length(sp), measures(sp, true_counts[train]))
  })
  path[[m]] <- as.data.frame(do.call(rbind, rows))
}
same_path <- mapply(function(l) identical(as.integer(fit_theirs(fluo[train], l)), as.integer(fit_ours(fluo[train], l))),
                    lambdas)
cat(sprintf("Training set (%d true spikes): %d lambda values in [%.2g, %.2g]\n", sum(true_counts[train]),
            length(lambdas), min(lambdas), max(lambdas)))
cat(sprintf("  identical spikes for theirs and ours: %d of %d lambda values\n", sum(same_path), length(lambdas)))
if (!all(same_path)) {
  cat(sprintf("  (they differ for lambda <= %.3g, where theirs floors the calcium at EPS)\n", max(lambdas[!same_path])))
}
cat(sprintf("  time to solve the whole lambda path: theirs %.2f s, ours %.2f s\n", fit_time[["theirs"]], fit_time[["ours"]]))

# tuning parameter selected by each measure, then test-set fit
criteria <- list(vr = list(label = "van Rossum", best = which.min, ylab = "Error in spike detection (van Rossum)"),
                 vp = list(label = "Victor-Purpura", best = which.min, ylab = "Error in spike detection (Victor-Purpura)"),
                 cor = list(label = "correlation", best = which.max, ylab = "Accuracy in spike detection (correlation)"))
selected <- list()
for (crit in names(criteria)) {
  for (m in names(methods)) {
    lambda <- path[[m]]$lambda[criteria[[crit]]$best(path[[m]][[crit]])]
    sp <- methods[[m]](fluo[test], lambda)
    selected[[crit]][[m]] <- list(lambda = lambda, spikes = sp, test = measures(sp, true_counts[test]))
  }
}
cat(sprintf("\nTest set (%d true spikes), lambda selected on the training set:\n", sum(true_counts[test])))
for (crit in names(criteria)) {
  for (m in names(methods)) {
    s <- selected[[crit]][[m]]
    cat(sprintf("  %-15s %-26s lambda = %6.3f: %3d spikes | van Rossum %6.2f  Victor-Purpura %6.1f  correlation %.3f\n",
                criteria[[crit]]$label, labels[[m]], s$lambda, length(s$spikes), s$test[["vr"]], s$test[["vp"]], s$test[["cor"]]))
  }
}

pdf("fig/calcium_train_test.pdf", width = 11, height = 9)
layout(matrix(1:6, 3, 2, byrow = TRUE), widths = c(1, 1.6))
par(mar = c(4, 4.5, 2, 1))
t_test <- (seq_along(test) - 1) / fs
top <- max(fluo[test])
for (crit in names(criteria)) {
  # left: training-set measure against the number of estimated spikes
  rng <- range(c(path$theirs[[crit]], path$ours[[crit]]))
  plot(path$theirs$n_spikes, path$theirs[[crit]], type = "l", lwd = 2, col = col_theirs, ylim = rng,
       xlab = "Number of estimated spikes (training set)", ylab = criteria[[crit]]$ylab, cex.lab = 0.9)
  points(path$ours$n_spikes, path$ours[[crit]], pch = 1, col = col_ours)
  abline(v = sum(true_counts[train]), lty = 2, col = "grey40")
  for (m in names(methods)) {
    s <- selected[[crit]][[m]]
    i <- match(s$lambda, path[[m]]$lambda)
    points(path[[m]]$n_spikes[i], path[[m]][[crit]][i], pch = if (m == "theirs") 4 else 19,
           col = if (m == "theirs") col_theirs else col_ours, cex = 1.5)
  }
  if (crit == "vr") legend("topleft", legend = c(labels, "true number of spikes"), col = c(col_theirs, col_ours, "grey40"),
                           lty = c(1, NA, 2), pch = c(NA, 1, NA), lwd = c(2, 1, 1), bty = "n", cex = 0.8)
  # right: test set, fluorescence and spikes for the selected lambda
  plot(t_test, fluo[test], type = "l", col = "grey60", ylim = c(-3.2, top), xlab = "Time (s, test set)",
       ylab = "Fluorescence", yaxt = "n", main = paste("lambda selected by", criteria[[crit]]$label), cex.main = 0.95)
  axis(2, at = pretty(c(0, top)))
  rows_y <- c(true = -0.8, theirs = -1.8, ours = -2.8)
  segments(spike_times(true_counts[test]), rows_y[["true"]] - 0.4, spike_times(true_counts[test]), rows_y[["true"]] + 0.4)
  for (m in names(methods)) {
    ts <- (selected[[crit]][[m]]$spikes - 1) / fs
    segments(ts, rows_y[[m]] - 0.4, ts, rows_y[[m]] + 0.4, col = if (m == "theirs") col_theirs else col_ours)
  }
  mtext(c("true", "theirs", "ours"), side = 2, at = rows_y, las = 1, line = 0.3, cex = 0.6,
        col = c("black", col_theirs, col_ours))
}
dev.off()

# ==========================================================================
# Part 2 -- their Figure 7 (left): lambda giving the true number of spikes
# on the full 200 s, window 168-172 s
# ==========================================================================
n_true <- sum(true_counts)
tune_lambda <- function(fit, k) {   # a lambda in the interval giving k spikes (count decreases with lambda)
  lo <- 1e-2; hi <- 1e2
  for (i in 1:60) { mid <- sqrt(lo * hi); if (length(fit(fluo, mid)) > k) lo <- mid else hi <- mid }
  hi
}
window <- (168 * fs):(172 * fs)
pdf("fig/calcium_window.pdf", width = 11, height = 4)
par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1))
for (m in names(methods)) {
  lambda <- tune_lambda(methods[[m]], n_true)
  sp <- methods[[m]](fluo, lambda)
  cal <- if (m == "theirs") calcium_theirs(fluo, lambda) else calcium_ours(fluo, sp)
  jump <- cal[sp] - gam * cal[sp - 1]
  neg <- sp[jump < 0]
  cat(sprintf("\n%-26s lambda = %.4f: %d spikes on the full 200 s (%d true); negative spikes in 168-172 s at: %s s\n",
              labels[[m]], lambda, length(sp), n_true, paste(neg[neg %in% window] / fs, collapse = ", ")))
  col <- if (m == "theirs") col_theirs else col_ours
  plot(window / fs, fluo[window], pch = 20, cex = 0.4, col = "grey55", ylim = c(-1.6, max(fluo[window])),
       xlab = "Time (s)", ylab = "Fluorescence", main = sprintf("%s, lambda = %.3f", labels[[m]], lambda), cex.main = 0.9)
  lines(window / fs, cal[window], col = col, lwd = 1.5)
  ts_true <- spike_times(true_counts)
  ts_true <- ts_true[ts_true >= 168 & ts_true <= 172]
  segments(ts_true, -1.5, ts_true, -1.1)
  w_sp <- sp[sp %in% window]
  segments(w_sp / fs, -1.0, w_sp / fs, -0.6, col = ifelse(w_sp %in% neg, "red", col), lwd = 1.5)
  for (s in neg[neg %in% window]) rect(s / fs - 0.06, -1.05, s / fs + 0.06, -0.55, border = "red")
  legend("topright", legend = c("estimated calcium and spikes", "negative spike", "true spikes"),
         col = c(col, "red", "black"), lty = 1, bty = "n", cex = 0.75)
}
dev.off()

# ==========================================================================
# Part 3 -- their Figure 4: computation time on simulated traces, lambda = 1
# ==========================================================================
# their AR(1) model (FastLZeroSpikeInference::simulate_ar1), vectorised:
# c_1 = s_1, c_t = gam c_{t-1} + s_t, s_t ~ Poisson(theta), y_t = c_t + N(0, sd^2)
simulate_ar1_fast <- function(n, gam, theta, sd) {
  cc <- as.numeric(stats::filter(rpois(n, theta), gam, method = "recursive"))
  cc + rnorm(n, 0, sd)
}
gam_sim <- 0.998
sd_sim <- 0.15
lambda_sim <- 1
thetas <- c(0.001, 0.01, 0.1)
n_values <- round(10^seq(3, 6, by = 0.5))
n_rep <- c(50, 50, 50, 20, 10, 5, 3)   # one entry per n_values

timing <- data.frame()
set.seed(2020)
for (theta in thetas) {
  for (j in seq_along(n_values)) {
    n <- n_values[j]
    for (r in seq_len(n_rep[j])) {
      y <- simulate_ar1_fast(n, gam_sim, theta, sd_sim)
      t_theirs <- elapsed(sp_t <- FastLZeroSpikeInference::estimate_spikes(y, gam = gam_sim, lambda = lambda_sim,
                                                                          constraint = constraint_theirs)$spikes)
      t_ours <- elapsed(sp_o <- papillon(y, penalty = 2 * lambda_sim, decay = gam_sim))
      timing <- rbind(timing, data.frame(theta = theta, n = n, rep = r, time_theirs = t_theirs, time_ours = t_ours,
                                         same = identical(as.integer(sp_t), as.integer(sp_o$changepoints + 1)),
                                         n_spikes = length(sp_o$changepoints), candidates_ours = sp_o$n_candidates))
    }
  }
  cat(sprintf("theta = %g done\n", theta))
}
agg <- aggregate(timing[, c("time_theirs", "time_ours", "same", "candidates_ours")],
                 by = list(theta = timing$theta, n = timing$n), FUN = median)
agg$same <- aggregate(timing$same, by = list(timing$theta, timing$n), FUN = mean)$x
agg$speedup <- agg$time_theirs / agg$time_ours
cat("\nMedian computation time (s), speed-up, and fraction of runs with identical spikes:\n")
print(agg[order(agg$theta, agg$n), ], row.names = FALSE, digits = 3)

slope <- function(n, t) unname(coef(lm(log(t) ~ log(n)))[2])
pdf("fig/calcium_timing.pdf", width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(4, 4.5, 2.5, 1))
ylim <- range(c(timing$time_theirs, timing$time_ours))
for (theta in thetas) {
  sub <- timing[timing$theta == theta, ]
  a <- agg[agg$theta == theta, ]
  plot(sub$n, sub$time_theirs, log = "xy", col = adjustcolor(col_theirs, 0.3), pch = 20, cex = 0.6, ylim = ylim,
       xlab = "Length of series (n)", ylab = "Computation time (s)", main = paste("theta =", theta))
  points(sub$n, sub$time_ours, col = adjustcolor(col_ours, 0.3), pch = 20, cex = 0.6)
  lines(a$n, a$time_theirs, col = col_theirs, lwd = 2)
  lines(a$n, a$time_ours, col = col_ours, lwd = 2)
  legend("topleft", legend = sprintf("%s (slope %.2f)", labels, c(slope(a$n, a$time_theirs), slope(a$n, a$time_ours))),
         col = c(col_theirs, col_ours), lwd = 2, bty = "n", cex = 0.8)
}
dev.off()
cat("\nFigures saved: fig/calcium_train_test.pdf, fig/calcium_window.pdf, fig/calcium_timing.pdf\n")
