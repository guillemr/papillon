# ------------------------------------------------------------------
# 3_plot_runtime.R
#
# Step 3 of the ChIP-seq reproducibility pipeline: run time against the size
# of the profile, for the three solvers, from the rds that 1_run_all.R wrote.
# Reads whatever is in results/, so it can be run while the campaign is still
# filling up.
#
# WHAT IS PLOTTED, on log10 axes, against the length of the profile in runs,
# one colour per method: the runtime of one CROCS run, and that runtime
# divided by papillon's on the same profile. The second panel is the
# comparison that is free of the profile's own difficulty. The fitted
# exponents are printed, not drawn.
#
# The time used is time$solvers, the sum of the per-call timings, not
# time$total: the latter also holds the dispersion estimate and this script's
# own bookkeeping, which say nothing about the solvers.
#
# READ THE SLOPES WITH CARE (they are printed, not drawn). The profiles differ
# in size AND in how many changes they hold, and the cost of a dynamic
# programme depends on both. A slope fitted across profiles therefore mixes
# the two, and is not the exponent one would measure on a single profile
# subsampled to several lengths. A proper scaling study needs a design where
# only n moves. The number of solver calls, also printed, is about the same
# for the three methods, so what the figure shows is the cost per call.
#
#   Rscript 3_plot_runtime.R
# Writes fig/runtime_chipseq_benchmark.pdf and prints the table it is drawn from.
# ------------------------------------------------------------------

if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required")

self <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
base_dir <- if (length(self)) dirname(normalizePath(self)) else getwd()
res_dir  <- file.path(base_dir, "results")
fig_dir  <- file.path(base_dir, "fig")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# the palette of the other figures of the project
col_m <- c(papillon = "#2a78d6", pelt = "#eb6834", gfpop = "#eda100")
lab_m <- c(papillon = "papillon", pelt = "PELT", gfpop = "gfpop")
ink <- "#0b0b0b"; ink2 <- "#52514e"

# ---- one row per rds --------------------------------------------------------
files <- Sys.glob(file.path(res_dir, "*", "*.rds"))
if (!length(files)) stop("no result in ", res_dir, ": run 1_run_all.R first")
d <- do.call(rbind, lapply(files, function(f) {
  r <- readRDS(f)
  data.frame(method = r$job$method, mark = r$job$mark, dataset = r$job$dataset,
             sample = r$job$sample.id, chunk = r$job$chunk,
             n_runs = r$size$n_runs, span = r$size$span_bases, phi = r$phi,
             calls = r$status$calls, skipped = r$status$skipped,
             monotone = if (is.null(r$models)) NA else r$status$loss_monotone,
             models = if (is.null(r$models)) 0L else nrow(r$models),
             t_solvers = r$time$solvers, t_total = r$time$total,
             stringsAsFactors = FALSE)
}))
d$profile <- paste(d$dataset, d$chunk, d$sample, sep = "_")

cat(sprintf("%d jobs, %d profiles, %d methods\n", nrow(d), length(unique(d$profile)),
            length(unique(d$method))))
if (any(!is.na(d$skipped))) {
  cat(sprintf("%d jobs skipped (no usable dispersion), left out of the figure\n", sum(!is.na(d$skipped))))
  d <- d[is.na(d$skipped), ]
}
cat(sprintf("profile sizes: %d to %d runs (median %d)\n\n", min(d$n_runs), max(d$n_runs),
            as.integer(median(d$n_runs))))

# time relative to papillon on the same profile
ref <- setNames(d$t_solvers[d$method == "papillon"], d$profile[d$method == "papillon"])
d$ratio <- d$t_solvers / ref[d$profile]

cat("per method:\n")
print(do.call(rbind, lapply(split(d, d$method), function(g) data.frame(
  method = g$method[1], n = nrow(g), t_solvers_tot = round(sum(g$t_solvers), 2),
  t_per_call_median = signif(median(g$t_solvers / g$calls), 3),
  calls_median = median(g$calls), ratio_median = round(median(g$ratio), 2),
  ratio_max = round(max(g$ratio), 1), not_monotone = sum(!g$monotone)))), row.names = FALSE)

# the total is dominated by the few large profiles, so it says something the
# per-profile median does not: the ratio on the totals is not the median ratio
tot <- vapply(split(d$t_solvers, d$method), sum, 0)
cat("\ntotal runtime over all profiles (sum of the per-call solver times):\n")
for (m in names(tot)[order(tot)]) {
  cat(sprintf("  %-9s %9.0f s   %6.2f h   x %.1f of papillon   (%d profiles)\n",
              m, tot[m], tot[m] / 3600, tot[m] / tot["papillon"], sum(d$method == m)))
}
cat(sprintf("  %-9s %9.0f s   %6.2f h   the three methods together\n", "all", sum(tot), sum(tot) / 3600))

# ---- the exponent of n, per method ------------------------------------------
d$method <- factor(d$method, levels = names(col_m))
fit <- do.call(rbind, lapply(split(d, d$method, drop = TRUE), function(g) {
  if (nrow(g) < 3 || length(unique(g$n_runs)) < 3) return(NULL)
  s <- summary(lm(log(t_solvers) ~ log(n_runs), data = g))$coefficients
  data.frame(method = g$method[1], slope = round(s[2, 1], 2), se = round(s[2, 2], 2))
}))
cat("\nexponent of n in the total solver time (lm on the logs; see the header):\n")
print(fit, row.names = FALSE)

# ---- the figure -------------------------------------------------------------
# two panels: the runtime itself, and the runtime divided by papillon's on the
# same profile, which takes the difficulty of the profile out of the comparison
panels <- c(abs = "runtime (s)", rel = "runtime relative to papillon")
# whole numbers rather than 1e-02 / 1e+02 on the seconds panel
plain <- function(x) ifelse(is.na(x), NA_character_,
                            format(x, scientific = FALSE, trim = TRUE, drop0trailing = TRUE))
one <- function(p, v) data.frame(d[c("method", "n_runs")], panel = unname(p), value = v,
                                 row.names = NULL)
long <- rbind(one(panels["abs"], d$t_solvers), one(panels["rel"], d$ratio))
long <- long[long$value > 0 & !(long$panel == panels["rel"] & long$method == "papillon"), ]
long$panel <- factor(long$panel, levels = panels)

p <- ggplot2::ggplot(long, ggplot2::aes(n_runs, value, colour = method)) +
  ggplot2::geom_point(size = 1.7, alpha = 0.3) +   # the small profiles overplot heavily
  ggplot2::facet_wrap(~ panel, scales = "free_y", nrow = 1) +
  ggplot2::scale_x_log10() +
  ggplot2::scale_y_log10(labels = plain, breaks = 10^(-9:9)) +   # every decade, not every other
  ggplot2::scale_colour_manual(values = col_m, labels = lab_m, name = NULL) +
  ggplot2::labs(x = "profile length", y = NULL) +
  ggplot2::theme_bw(base_size = 13) +   # the figure is included at \textwidth and scaled down
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                 panel.grid.major = ggplot2::element_line(linewidth = 0.25),
                 strip.background = ggplot2::element_blank(),
                 strip.text = ggplot2::element_text(hjust = 0, colour = ink),
                 axis.text = ggplot2::element_text(colour = ink2),
                 axis.title = ggplot2::element_text(colour = ink),
                 legend.position = "bottom",
                 legend.key.height = ggplot2::unit(0.4, "cm"))

out <- file.path(fig_dir, "runtime_chipseq_benchmark.pdf")
ggplot2::ggsave(out, p, width = 7, height = 3.6)
cat(sprintf("\n%s\n", out))
