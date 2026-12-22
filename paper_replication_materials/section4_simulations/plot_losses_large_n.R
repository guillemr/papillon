# ------------------------------------------------------------------
# plot_losses_large_n.R: Figure 3 of the paper, from the results of losses_large_n.R, one column per loss
# (Gaussian, Poisson, Bernoulli, Gamma), two rows:
#   row 1  mean runtime against n (log-log): papillon, DUST, PELT, FPOP (Gaussian only);
#          the legend gives the empirical slopes (exponent of n, fitted on the means)
#   row 2  number of candidates per step: mean over t of the candidates whose cost is computed for
#          F(t), averaged over the signals: papillon, DUST, FPOP (Gaussian only). PELT is left out:
#          it keeps O(n) candidates here (thousands), which would flatten the other curves.
# Means leave out the calls dropped by the time cap (listed below). Also prints the numbers quoted in
# Section 4: slopes, ratios of mean runtimes, candidates per step, and gfpop's runtime against papillon's.
#
#   Rscript plot_losses_large_n.R [results.rds ...]      (from paper_replication_materials/section4_simulations)
# default: results/losses_large_n_{gauss,poisson,bern,gamma}.rds (parallel runs, merged into
# results/losses_large_n.rds), else results/losses_large_n.rds (one run).
# Figures: fig/losses_large_n.pdf (Figure 3), and fig/losses_large_n_gauss.pdf (the Gaussian column alone)
# ------------------------------------------------------------------

all_losses <- c("gauss", "poisson", "bern", "gamma")
sim_dir <- "results"
merged_rds <- Sys.getenv("MERGED_OUT", file.path(sim_dir, "losses_large_n.rds"))   # MERGED_OUT: where a merge of several files goes
files <- commandArgs(trailingOnly = TRUE)
files <- files[grepl("\\.rds$", files)]
if (!length(files)) {
  files <- file.path(sim_dir, paste0("losses_large_n_", all_losses, ".rds"))
  if (!all(file.exists(files))) files <- merged_rds
}
missing <- files[!file.exists(files)]
if (length(missing)) stop("missing results: ", paste(missing, collapse = ", "))

parts   <- lapply(files, readRDS)
results <- do.call(rbind, lapply(parts, `[[`, "results"))
cflags  <- unique(sapply(parts, `[[`, "cflags"))
if (length(cflags) != 1) stop("the runs used different CFLAGS: ", paste(cflags, collapse = " | "))
if (!setequal(unique(results$loss), all_losses)) stop("losses found: ", paste(unique(results$loss), collapse = ", "))
if (anyDuplicated(results[, c("loss", "n", "rep")])) stop("a (loss, n, rep) appears twice")
results <- results[order(match(results$loss, all_losses), results$n, results$rep), ]

column <- function(name) if (is.null(results[[name]])) rep(NA, nrow(results)) else results[[name]]

cat(sprintf("%d signals (%s), papillon CFLAGS = %s, cap per call %s s\n", nrow(results),
            paste(sprintf("%s %d", all_losses, table(results$loss)[all_losses]), collapse = ", "), cflags,
            paste(unique(sapply(parts, `[[`, "time_cap")), collapse = "/")))
status_cols <- grep("^status_", names(results), value = TRUE)
dropped <- results[apply(results[, status_cols], 1, function(s) any(!s %in% c("ok", "none"))), ]
cat("calls dropped (over the time cap, or the child died):", nrow(dropped), "\n")
if (nrow(dropped)) print(dropped[, c("loss", "n", "rep", "k", status_cols)], row.names = FALSE)
bad <- (results$match_dust_cost %in% FALSE) | (results$match_fpop %in% FALSE) | (results$match_pelt %in% FALSE) |
  (results$match_counts %in% FALSE) | (results$fpop_above_papillon > 0 & !is.na(results$fpop_above_papillon)) |
  (column("match_gfpop") %in% FALSE & !(column("gfpop_worse") %in% TRUE))
cat("signals failing a check:", sum(bad), "\n")
if (any(bad)) print(results[bad, ], row.names = FALSE)
cat("DUST ties (same F(t), other changepoints):", sum(!results$match_dust & results$match_dust_cost, na.rm = TRUE), "\n")

# ---- means by (loss, n) ----
time_col <- c(papillon = "time_papillon", dust = "time_dust", pelt = "time_pelt", fpop = "time_fpop")
cand_col <- c(papillon = "mean_papillon", dust = "mean_dust", fpop = "mean_fpop")
mean_na <- function(x) if (all(is.na(x))) NA else mean(x, na.rm = TRUE)
mean_by <- function(cols) {
  a <- aggregate(results[, cols], by = list(loss = results$loss, n = results$n), FUN = mean_na)
  names(a)[-(1:2)] <- names(cols)
  a[order(a$loss, a$n), ]
}
tm <- mean_by(time_col)
cm <- mean_by(cand_col)
# Candidates per step = those whose cost is computed for F(t), as papillon's nbCand and fpop_analysis's
# nbCandidate count them. DUST's nb[t] counts the candidates left after pruning at t, without t itself,
# i.e. those evaluated for F(t + 1) minus one (with method "OP", which prunes nothing, nb[t] = t). So DUST's
# mean is shifted by one: mean over t of the evaluated candidates = mean(nb) + 1 - nb[n] / n, and the last
# term is below 0.01 here. The results keep DUST's raw nb; the means below (and the merged file) add the 1.
cm$dust <- cm$dust + 1
nrun <- aggregate(rep ~ loss + n, data = results, FUN = length)
names(nrun)[3] <- "signals"

if (length(files) > 1)
  saveRDS(list(results = results, means_time = tm, means_candidates = cm, cflags = cflags,
               merged_from = files,
               sessionInfo = lapply(parts, `[[`, "sessionInfo")), merged_rds)

# ---- style (as plot_losses_summary.R) ----
ink <- "#0b0b0b"; ink2 <- "#52514e"; grid_col <- "#e4e3df"
col_m <- c(fpop = "#eda100", papillon = "#2a78d6", dust = "#6250d6", pelt = "#eb6834")
pch_m <- c(fpop = 4, papillon = 16, dust = 17, pelt = 15)
title_l <- c(gauss = "Gaussian (change in mean)", poisson = "Poisson", bern = "Bernoulli",
             gamma = "Gamma, shape 2 (change in scale)")
lab_m <- c(papillon = "papillon", dust = "DUST", pelt = "PELT", fpop = "FPOP")
pow10_axis <- function(side, lim) {   # lim in log10 units
  k <- seq(ceiling(lim[1]), floor(lim[2]))
  axis(side, at = 10^k, labels = parse(text = paste0("10^", k)))
}
series <- function(x, y, m) {
  ok <- !is.na(y)
  lines(x[ok], y[ok], col = col_m[[m]], lwd = 1.5)
  points(x[ok], y[ok], col = col_m[[m]], pch = pch_m[[m]], cex = 0.9, lwd = 1.2)
}
slope <- function(n, t) { ok <- !is.na(t); if (sum(ok) < 2) NA else unname(coef(lm(log(t[ok]) ~ log(n[ok])))[2]) }
present <- function(a, cols) cols[!sapply(cols, function(m) all(is.na(a[[m]])))]

xlim   <- range(tm$n) * c(0.6, 1.6)
lims <- function(losses) {   # axis limits of the panels of these losses, with headroom for the legends
  list(t = range(unlist(tm[tm$loss %in% losses, names(time_col)]), na.rm = TRUE) * c(0.6, 8),
       c = c(0, max(unlist(cm[cm$loss %in% losses, names(cand_col)]), na.rm = TRUE) * 1.3))
}
# the two panels of a loss: mean runtime, then candidates per step
draw_loss <- function(loss, lim, ylab = TRUE, main = title_l[[loss]], xlab_t = "") {
  a <- tm[tm$loss == loss, ]; ca <- cm[cm$loss == loss, ]

  # mean runtime
  ms <- present(a, names(time_col))
  plot(NA, xlim = xlim, ylim = lim$t, log = "xy", xaxt = "n", yaxt = "n", bty = "l", xlab = "",
       ylab = if (ylab) "mean runtime (s)" else "", main = main, font.main = 1, cex.main = 1, col.main = ink)
  title(xlab = xlab_t, line = 2.1)   # the default line (mgp[1]) falls outside the bottom margin
  pow10_axis(1, log10(xlim)); pow10_axis(2, log10(lim$t))
  abline(h = 10^seq(-4, 4), col = grid_col, lwd = 0.6)
  for (m in ms) series(a$n, a[[m]], m)
  legend("topleft", sprintf("%s (slope %.2f)", lab_m[ms], sapply(ms, function(m) slope(a$n, a[[m]]))),
         col = col_m[ms], pch = pch_m[ms], lwd = 1.5, pt.cex = 0.9, bty = "n", cex = 0.75, text.col = ink2)

  # candidates per step
  mc <- present(ca, names(cand_col))
  plot(NA, xlim = xlim, ylim = lim$c, log = "x", xaxt = "n", bty = "l", xlab = "",
       ylab = if (ylab) "candidates per step (mean over t)" else "")
  title(xlab = "n", line = 2.1)
  pow10_axis(1, log10(xlim)); abline(h = pretty(lim$c), col = grid_col, lwd = 0.6)
  for (m in mc) series(ca$n, ca[[m]], m)
  legend("topleft", lab_m[mc], col = col_m[mc], pch = pch_m[mc], lwd = 1.5, pt.cex = 0.9, bty = "n",
         cex = 0.75, text.col = ink2)
}
style <- list(fg = ink2, col.axis = ink2, col.lab = ink, las = 1, mgp = c(3.1, 0.6, 0), tcl = -0.3,
              cex.axis = 0.85, cex.lab = 0.95)
dir.create("fig", showWarnings = FALSE)

# the simulation section's figure: one column per loss, runtime on top
pdf(file.path("fig", "losses_large_n.pdf"), width = 11, height = 5.6)
op <- par(c(list(mfcol = c(2, 4), mar = c(3.3, 4.6, 1.6, 0.6), oma = c(0, 0, 0.4, 0)), style))
for (loss in all_losses) draw_loss(loss, lims(all_losses), ylab = loss == all_losses[1])
par(op); invisible(dev.off())

# the introduction's figure: the Gaussian column alone, its two panels side by side
pdf(file.path("fig", "losses_large_n_gauss.pdf"), width = 8, height = 3.2)
op <- par(c(list(mfrow = c(1, 2), mar = c(3.3, 4.6, 0.6, 0.8), oma = c(0, 0, 0, 0)), style))
draw_loss("gauss", lims("gauss"), main = "", xlab_t = "n")
par(op); invisible(dev.off())

cat("\nMeans by loss and n: runtime (s) and candidates per step\n")
out <- merge(merge(nrun, tm, by = c("loss", "n")), cm, by = c("loss", "n"), suffixes = c("", "_cand"))
print(out[order(match(out$loss, all_losses), out$n), ], row.names = FALSE, digits = 3)
cat("\nRatio of mean runtimes, papillon / DUST:\n")
print(data.frame(loss = tm$loss, n = tm$n, papillon_dust = round(tm$papillon / tm$dust, 3),
                 papillon_fpop = round(tm$papillon / tm$fpop, 3))[order(match(tm$loss, all_losses), tm$n), ],
      row.names = FALSE)
cat("\nEmpirical slopes (fitted on the means):\n")
print(round(t(sapply(all_losses, function(l) sapply(names(time_col), function(m) slope(tm$n[tm$loss == l], tm[tm$loss == l, m])))), 2))
if (any(!is.na(column("time_gfpop")))) {
  g <- aggregate(cbind(papillon = results$time_papillon, gfpop = column("time_gfpop")),
                 by = list(loss = results$loss, n = results$n), FUN = mean_na)
  g <- g[!is.na(g$gfpop), ]
  g$gfpop_over_papillon <- round(g$gfpop / g$papillon, 2)
  cat("\ngfpop (not in the figure): mean runtimes (s) and gfpop / papillon\n")
  print(g[order(g$loss, g$n), ], row.names = FALSE, digits = 3)
  cat(sprintf("gfpop strictly worse than papillon (not optimal) on %d signals\n", sum(column("gfpop_worse"), na.rm = TRUE)))
}
cat("fig/losses_large_n.pdf and fig/losses_large_n_gauss.pdf written\n")
