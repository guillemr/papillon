# ------------------------------------------------------------------
# 1_run_all.R
#
# Step 1 of the ChIP-seq reproducibility pipeline: for every coverage profile
# downloaded by 0_download_cov.R, compute all the optimal models with 1 to K
# peaks (K = 9 by default) with three solvers, and save each job as its own
# rds with its run time and the size of the profile.
#
# THE SEARCH is CROCS (Liehrmann, Rigaill and Hocking, 2021;
# github.com/aLiehrmann/CROCS), ported to base R here because `dequer` (used
# by its CROPS) is not installed and this project has no package dependency
# beyond the solvers:
#   sequential_search()  secant steps between the lambda = 0 model (most
#                        changes) and the lambda = Inf one (a single segment)
#                        until a target number of peaks is reached
#   crops()              Haynes et al.'s CROPS: recursively split lambda
#                        intervals until every optimal model between the two
#                        bounds has been found
#   CROCS()              widen the peak range by one on each side, find the
#                        two lambda with sequential_search(), run crops()
#   number_of_peaks(), peaks_maxjump()
#                        CROCS' numberOfPeaks and its "maxjump" rule: a peak
#                        is a run of non-decreasing changes followed by a run
#                        of non-increasing ones, and the rule keeps the
#                        largest jump of each run. Only "maxjump" is ported.
#
# THE MODEL is the negative binomial loss on the raw counts at a dispersion
# phi, with no constraint on the sequence of changes (CROCS' "std" graph).
# Peaks are therefore read off the fitted means by the rule above, not
# imposed by an up/down graph, so a given number of peaks can come with
# several numbers of changes.
#
# THE THREE SOLVERS, all on papillon's penalty scale (one penalty per
# segment, loss = the unpenalised negative binomial cost of the fit):
#   papillon   papillon::papillon(loss = "negbin", dispersion = phi, weights = run lengths)
#   pelt       the same, with method = "pelt"
#   gfpop      gfpop::gfpop(type = "negbin", phi = phi) on the "std" graph,
#              at penalty lambda / phi, its cost multiplied back by phi
#              (cost_papillon(a, b, phi) = phi * cost_gfpop(a, b / phi))
#
# gfpop IS PATCHED HERE. Released gfpop estimates the dispersion itself, as
# the mean over windows of 100 points of mean^2 / (variance - mean), and
# divides the data by it with no way to pass another value. On these profiles
# that estimate is NEGATIVE (-10.4 on the run-length counts, -0.7 after CROCS'
# own division, NaN on the per-base counts), because a single under-dispersed
# window drags the mean below zero, and gfpop then returns one change whatever
# the penalty. gfpop-master/ is gfpop 1.1.1 with a `phi` argument added to
# gfpop() and gfpopTransfer() (version 1.1.1.9000), installed into this
# folder's own Rlib/ so that the gfpop installed system-wide is untouched:
#   R CMD INSTALL --library=Rlib gfpop-master      (from paper_replication_materials/section6_1_chipseq)
# A gfpop without that argument would give degenerate models, so the arm is
# skipped, loudly, rather than run against one.
#
# WITH the dispersion given, gfpop and papillon minimise the same criterion,
# and at few changes they return the same segmentation and the same cost to
# 1e-13. At many changes they do not: on McGill0025 of H3K4me3_TDH_immune/14
# (75 378 runs) gfpop's cost is higher than papillon's by 74, 20 and 280 at
# lambda = 1, 10 and 100, and at lambda near 0 it collapses outright (see
# LAMBDA_MIN). The zero replacement is not the cause (papillon run
# on the replaced data gives the same cost to 1e-4), and papillon, pelt and op
# agree with one another, so gfpop is simply not optimal here -- as it already
# is not for the poisson loss (compare_papillon_fpop.R) nor on the anomaly
# graph (compare_aglais.R). Nothing is corrected for it: the per-model loss is
# saved for every method, so 2_check_peaks.R can join on the number of changes
# and measure the gap. status$loss_monotone flags a run whose losses are not
# ordered, which an exact solver cannot produce.
#
# Usage, from anywhere:
#   Rscript 1_run_all.R                       every method, every chunk
#   Rscript 1_run_all.R papillon              one method
#   Rscript 1_run_all.R all 3 32              chunks 3, 35, 67, ... of 129
#   Rscript 1_run_all.R all 119 129 1         one profile: a smoke test
# The last argument stops the run after that many profiles. The shard selects
# chunks, not profiles, because a chunk file is loaded once for all its samples.
# Results go to results/<method>/<profile>.rds (in this folder), one
# per job, and an existing file is never recomputed: that is both the resume
# and what makes parallel shards safe (see README.md for a run on many cores).
# ------------------------------------------------------------------

K_PEAKS      <- 9      # models with 1 to K_PEAKS peaks are the target
MAX_CALLS_SS <- 200L   # solver calls allowed in one sequential_search
MAX_CALLS_CR <- 1000L  # solver calls allowed in one crops
# The "most changes" end of the search, where CROCS uses lambda = 0. gfpop
# collapses there: on McGill0004 of H3K4me3_XJ_immune/2 it returns 2 changes at
# lambda = 0 and 7 at 1e-12, against papillon's 182, and only matches papillon
# from lambda = 1e-8 on. papillon and pelt return the same model at 0, 1e-8 and
# 1e-4, so a small positive floor costs them nothing and keeps gfpop honest.
LAMBDA_MIN   <- 1e-6

# this script's own folder
self <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
base_dir <- if (length(self)) dirname(normalizePath(self)) else getwd()
data_dir <- file.path(base_dir, "data")
res_dir  <- file.path(base_dir, "results")
# the patched gfpop sits in this folder's own library, so the one installed
# system-wide is left alone (rebuild it with the R CMD INSTALL line above)
lib_dir  <- file.path(base_dir, "Rlib")
if (dir.exists(lib_dir)) .libPaths(c(lib_dir, .libPaths()))
if (!requireNamespace("gfpop", quietly = TRUE)) {
  stop("Package 'gfpop' is required (see the header of this script)")
}
library(papillon)

elapsed <- function(expr) { t0 <- Sys.time(); force(expr); as.numeric(difftime(Sys.time(), t0, units = "secs")) }

# the dispersion used in the project's negative binomial benchmark -- the median over the over-dispersed
# windows only. gfpop's and dust's plain mean over every window comes out
# negative or NaN on these profiles.
phi_overdispersed <- function(yx, window = 100) {
  k <- length(yx) %/% window
  if (k < 1) return(NA_real_)
  m <- matrix(yx[seq_len(k * window)], nrow = window)
  mu <- colMeans(m); v <- colSums((m - rep(mu, each = window))^2) / (window - 1)
  ok <- v > mu
  if (!any(ok)) return(NA_real_)
  median(mu[ok]^2 / (v[ok] - mu[ok]))
}

# ---- CROCS: peaks from the fitted means -------------------------------------
# theta holds one value per segment, changepoints the ends of all but the last.

number_of_peaks <- function(theta) {
  if (length(theta) <= 2) return(0L)
  st <- sign(diff(theta))
  st <- st[st != 0]
  if (length(st) <= 1) return(0L)
  sum(st[-length(st)] == 1 & st[-1] == -1)
}

# CROCS' "maxjump": in each run of up changes keep the largest, in the run of
# down changes that follows keep the steepest.
peaks_maxjump <- function(changepoints, theta) {
  trend <- sign(diff(theta))
  keep  <- trend != 0
  cp    <- changepoints[keep]
  th    <- theta[c(keep, TRUE)]
  trend <- trend[keep]
  if (length(trend) <= 1) return(list(start = NA, end = NA))
  r  <- rle(trend)
  nv <- length(r$values)
  targets <- which(r$values[-nv] == 1 & r$values[-1] == -1)
  if (!length(targets)) return(list(start = NA, end = NA))
  offset <- function(x) if (x > 1) sum(r$lengths[seq_len(x - 1)]) else 0
  pick <- function(off, run, best) {
    vapply(seq_along(off), function(i) {
      v <- th[(off[i] + 1):(off[i] + 1 + r$lengths[run[i]])]
      off[i] + best(diff(v))
    }, 0)
  }
  list(start = cp[pick(vapply(targets, offset, 0), targets, which.max)],
       end   = cp[pick(vapply(targets + 1L, offset, 0), targets + 1L, which.min)])
}

# ---- CROCS: the search ------------------------------------------------------
# `solver` is a closure of the profile: solver(lambda) returns a model list
# with lambda, changepoints (a count), peaks, loss (unpenalised) and the fit.

# A lambda giving `target` peaks, between the lambda = 0 and lambda = Inf models.
sequential_search <- function(solver, target) {
  upper <- solver(LAMBDA_MIN)   # most changes (CROCS uses 0; see LAMBDA_MIN)
  lower <- solver(Inf)          # a single segment
  calls <- 2L; capped <- FALSE
  if (lower$changepoints == upper$changepoints) {   # nothing to search: flat profile
    lower$calls <- calls; lower$capped <- capped
    return(lower)
  }
  while (target != lower$peaks && target != upper$peaks) {
    if (calls >= MAX_CALLS_SS) { capped <- TRUE; break }
    lam <- (upper$loss - lower$loss) / (lower$changepoints - upper$changepoints)
    if (!is.finite(lam)) break
    if (lam > lower$lambda || lam < upper$lambda) lam <- (lower$lambda + upper$lambda) / 2
    if (!is.finite(lam)) break   # the midpoint of [x, Inf]: the original spends a call to learn this
    cand <- solver(lam); calls <- calls + 1L
    if (cand$changepoints == lower$changepoints) {
      if (cand$loss < lower$loss) lower <- cand else break
    } else if (cand$changepoints == upper$changepoints) {
      if (cand$loss < upper$loss) upper <- cand else break
    } else if (cand$peaks == target) {
      lower <- cand
    } else if (cand$peaks > target) {
      upper <- cand
    } else {
      lower <- cand
    }
  }
  lower$calls <- calls; lower$capped <- capped
  lower
}

# Every optimal model between two penalties (CROPS). The queue is FIFO, as
# dequer's is; the order of the splits changes nothing to the set returned.
crops <- function(solver, lower_lambda, upper_lambda) {
  models <- list(solver(lower_lambda), solver(upper_lambda))
  calls <- 2L; capped <- FALSE
  q <- list(c(1L, 2L)); head <- 1L
  while (head <= length(q)) {
    d <- q[[head]]; head <- head + 1L
    m1 <- models[[d[1]]]; m2 <- models[[d[2]]]
    if (m1$changepoints <= m2$changepoints + 1) next
    if (calls >= MAX_CALLS_CR) { capped <- TRUE; break }
    lam <- (m2$loss - m1$loss) / (m1$changepoints - m2$changepoints)
    if (!is.finite(lam) || lam < m1$lambda || lam > m2$lambda) lam <- (m1$lambda + m2$lambda) / 2
    if (!is.finite(lam)) next
    cand <- solver(lam); calls <- calls + 1L
    if (cand$changepoints < m1$changepoints && cand$changepoints > m2$changepoints) {
      models[[length(models) + 1L]] <- cand
      j <- length(models)
      q[[length(q) + 1L]] <- c(d[1], j)
      q[[length(q) + 1L]] <- c(j, d[2])
    } else if (cand$changepoints == m1$changepoints && cand$loss < m1$loss) {
      models[[d[1]]] <- cand; q[[length(q) + 1L]] <- d
    } else if (cand$changepoints == m2$changepoints && cand$loss < m2$loss) {
      models[[d[2]]] <- cand; q[[length(q) + 1L]] <- d
    }
  }
  list(models = models, calls = calls, capped = capped)
}

crocs_models <- function(solver, lower_bound_peak, upper_bound_peak) {
  if (lower_bound_peak > 0) lower_bound_peak <- lower_bound_peak - 1
  upper_bound_peak <- upper_bound_peak + 1
  lo <- sequential_search(solver, upper_bound_peak)   # more peaks, smaller lambda
  hi <- sequential_search(solver, lower_bound_peak)
  r  <- crops(solver, lo$lambda, hi$lambda)
  r$calls  <- r$calls + lo$calls + hi$calls
  r$capped <- r$capped || lo$capped || hi$capped
  r
}

# ---- the solvers ------------------------------------------------------------
# All return CROCS' model list on papillon's scale: lambda is the penalty per
# segment and loss the unpenalised negative binomial cost at dispersion phi.

# Weighted mean of each segment, from prefix sums built once per profile. A
# segment at a time with mapply costs more than the solver call itself (0.13 s
# against 0.07 s at 26,000 changes), and the prefix sums are what the C core
# uses for the same quantities (papillon_generic_c.c:114-121).
seg_theta <- function(cp, n, cwy, cw) {
  e <- c(cp, n); s <- c(0, cp)
  (cwy[e + 1] - cwy[s + 1]) / (cw[e + 1] - cw[s + 1])
}

one_segment_loss <- function(y, w, phi) {   # the negbin cost of the whole profile
  A <- sum(w); B <- sum(w * y); m <- B / A
  if (B == 0) return(0)
  phi * A * log1p(m / phi) + B * log1p(phi / m)
}

# The search itself only reads lambda, changepoints and loss. The fit is kept
# only for the models that were asked for: crops() can hold a thousand models,
# and the segmentation of the lambda = 0 one alone is as long as the profile.
finish_model <- function(cp, theta, lambda, phi, loss, time_s, keep, extra = list()) {
  pk <- peaks_maxjump(cp, theta)
  np <- if (is.na(pk$start[1])) 0L else length(pk$start)
  m <- list(peaks = np, peaks_rle = number_of_peaks(theta), changepoints = length(cp),
            lambda = lambda, phi = phi, loss = loss, time_s = time_s)
  if (keep(np)) m <- c(m, list(start = pk$start, end = pk$end, changepoints_vec = cp,
                               theta = theta), extra)
  m
}

# papillon / pelt. papillon() takes a finite penalty only, so the single-segment
# model is computed in closed form; it agrees with the solver's to 1e-14 at a very
# large penalty.
solver_papillon <- function(y, w, phi, algo, keep) {
  b <- w * y; n <- length(y)
  cwy <- c(0, cumsum(b)); cw <- c(0, cumsum(w))
  function(lambda) {
    if (!is.finite(lambda)) {
      return(finish_model(integer(0), cwy[n + 1] / cw[n + 1], lambda, phi,
                          one_segment_loss(y, w, phi), 0, keep))
    }
    t <- elapsed(r <- papillon(y, penalty = lambda, loss = "negbin", method = algo, dispersion = phi, weights = w))
    cp <- r$changepoints
    # r$cost = F(n), one penalty per change: the unpenalised loss is F(n) - lambda K
    finish_model(cp, seg_theta(cp, n, cwy, cw), lambda, phi, r$cost - length(cp) * lambda, t, keep)
  }
}

graph_std <- function(lambda) {
  gfpop::graph(gfpop::Edge(state1 = "S1", state2 = "S1", type = "std", penalty = lambda),
               gfpop::Edge(state1 = "S1", state2 = "S1", type = "null", penalty = 0))
}

# gfpop, at penalty lambda / phi, with its cost brought back to papillon's
# scale. globalCost carries no penalty, so it is the unpenalised loss CROPS
# needs; theta comes back as the probability 1 / (1 + mean of y / phi), turned
# into the mean here so that the peak rule sees the same quantity as papillon's
# (CROCS feeds the rule 1 - theta, a monotone but non-linear function of the
# mean, which can move which change "maxjump" picks; both are stored).
solver_gfpop <- function(y, w, phi, keep) {
  function(lambda) {
    t <- elapsed(r <- gfpop::gfpop(data = y + 0, mygraph = graph_std(lambda / phi), weights = w,
                                   type = "negbin", phi = phi))
    cp <- utils::head(r$changepoints, -1)
    th <- phi * (1 - r$parameters) / r$parameters
    finish_model(cp, th, lambda, phi, phi * r$globalCost, t, keep,
                 list(theta_crocs = 1 - r$parameters, states = r$states))
  }
}

gfpop_takes_phi <- "phi" %in% names(formals(gfpop::gfpop))

# ---- CROCS on one profile ---------------------------------------------------
# y = coverage of each run, w = its length in bases. Returns every model CROCS
# finds, the run time and the size of the profile.
CROCS <- function(y, w, method, K = K_PEAKS, phi = NULL, t_phi = 0) {
  stopifnot(length(y) == length(w), method %in% c("papillon", "pelt", "gfpop"))
  size <- list(n_runs = length(y), span_bases = sum(w), max_coverage = max(y), total_reads = sum(w * y))
  if (is.null(phi)) t_phi <- elapsed(phi <- phi_overdispersed(rep(y, w)))

  if (!is.finite(phi) || phi <= 0 || length(y) < 2 || max(y) == 0) {
    return(list(size = size, phi = phi, models = NULL,
                status = list(skipped = "no usable dispersion or degenerate profile",
                              capped = FALSE, calls = 0L),
                time = list(total = t_phi, phi = t_phi, solvers = 0)))
  }

  keep <- function(np) np >= 1 && np <= K      # which models keep their fit
  solver <- if (method == "gfpop") solver_gfpop(y, w, phi, keep) else solver_papillon(y, w, phi, method, keep)
  t_tot <- elapsed(r <- crocs_models(solver, 1, K))

  ord <- order(vapply(r$models, function(m) m$changepoints, 0L))
  ms  <- r$models[ord]
  models <- data.frame(
    lambda       = vapply(ms, function(m) m$lambda, 0),
    changepoints = vapply(ms, function(m) m$changepoints, 0L),
    peaks        = vapply(ms, function(m) as.integer(m$peaks), 0L),
    peaks_rle    = vapply(ms, function(m) as.integer(m$peaks_rle), 0L),
    loss         = vapply(ms, function(m) m$loss, 0),
    time_s       = vapply(ms, function(m) m$time_s, 0)
  )
  # the two peak counts come from independent code paths (the maxjump rule and
  # numberOfPeaks) and must agree: a mismatch is a bug, not a result
  stopifnot(identical(models$peaks, models$peaks_rle))
  # the loss can only fall as changes are added. A solver that is not optimal
  # can break that, so it is recorded rather than asserted (see the header).
  monotone <- all(diff(models$loss) <= 1e-9 * pmax(1, abs(models$loss[-1])))
  wanted <- which(models$peaks >= 1 & models$peaks <= K)   # the models whose fit was kept
  segmentations <- lapply(ms[wanted], function(m)
    m[intersect(names(m), c("changepoints_vec", "theta", "theta_crocs", "start", "end", "states"))])
  names(segmentations) <- sprintf("peaks%d_cp%d", models$peaks[wanted], models$changepoints[wanted])

  list(size = size, phi = phi, models = models, segmentations = segmentations,
       status = list(skipped = NA_character_, capped = r$capped, calls = r$calls,
                     loss_monotone = monotone),
       time = list(total = t_tot + t_phi, phi = t_phi, solvers = sum(models$time_s)))
}

# ---- the campaign -----------------------------------------------------------
args    <- commandArgs(trailingOnly = TRUE)
methods <- if (length(args) >= 1 && args[1] != "all") args[1] else c("papillon", "pelt", "gfpop")
shard   <- if (length(args) >= 2) as.integer(args[2]) else 1L
nshard  <- if (length(args) >= 3) as.integer(args[3]) else 1L
max_prof <- if (length(args) >= 4) as.integer(args[4]) else Inf   # stop after this many profiles
stopifnot(all(methods %in% c("papillon", "pelt", "gfpop")), shard >= 1, shard <= nshard, max_prof >= 1)

if ("gfpop" %in% methods && !gfpop_takes_phi) {
  cat("gfpop: the installed version takes no dispersion argument, so its negative binomial\n",
      "       loss is unusable on these profiles (see the header). Skipping the gfpop arm.\n", sep = "")
  methods <- setdiff(methods, "gfpop")
}
if (!length(methods)) stop("no method left to run")

files <- read.table(file.path(data_dir, "cov_files.tsv"), header = TRUE, sep = "\t",
                    stringsAsFactors = FALSE)
files <- files[seq(shard, nrow(files), by = nshard), ]
for (m in methods) dir.create(file.path(res_dir, m), recursive = TRUE, showWarnings = FALSE)
cat(sprintf("%d chunks (shard %d of %d), methods: %s, K = %d\n\n",
            nrow(files), shard, nshard, paste(methods, collapse = ", "), K_PEAKS))

n_prof <- 0L
for (i in seq_len(nrow(files))) {
  if (n_prof >= max_prof) break
  row <- files[i, ]
  env <- new.env()
  t_load <- elapsed(load(file.path(data_dir, row$local_file), envir = env))
  cts <- env$counts
  by_sample <- split(seq_len(nrow(cts)), cts$sample.id, drop = TRUE)
  cat(sprintf("[%3d/%3d] %s: %d samples, loaded in %.1fs\n", i, nrow(files), row$dataset,
              length(by_sample), t_load))

  for (s in names(by_sample)) {
    if (n_prof >= max_prof) break
    out <- vapply(methods, function(m)
      file.path(res_dir, m, sprintf("%s_chunk%d_%s.rds", row$dataset, row$chunk, s)), "")
    if (all(file.exists(out))) next
    n_prof <- n_prof + 1L

    d <- cts[by_sample[[s]], ]
    d <- d[order(d$chromStart), ]
    w <- as.double(d$chromEnd - d$chromStart)
    y <- as.double(d$coverage)
    t_phi <- elapsed(phi <- phi_overdispersed(rep(y, w)))   # the same dispersion for every method

    for (m in methods) {
      if (file.exists(out[[m]])) next
      r <- CROCS(y, w, m, K = K_PEAKS, phi = phi, t_phi = t_phi)
      r$job <- list(method = m, dataset = row$dataset, mark = row$mark, chunk = row$chunk,
                    sample.id = s, local_file = row$local_file, n_samples_in_chunk = length(by_sample))
      r$params <- list(K = K_PEAKS, lower_bound_peak = 1L, upper_bound_peak = K_PEAKS,
                       type_cost = 6L, graph = "std", rule = "maxjump",
                       lambda_scale = "papillon: one penalty per segment")
      saveRDS(r, out[[m]])
      if (is.na(r$status$skipped)) {
        pk <- sort(unique(r$models$peaks[r$models$peaks >= 1 & r$models$peaks <= K_PEAKS]))
        cat(sprintf("    %-12s %-10s n=%7d  %7.1fs  %3d calls  %2d models  peaks: %s%s%s\n",
                    s, m, r$size$n_runs, r$time$total, r$status$calls, nrow(r$models),
                    if (length(pk)) paste(pk, collapse = ",") else "-",
                    if (r$status$capped) "  CAPPED" else "",
                    if (!r$status$loss_monotone) "  LOSS NOT MONOTONE" else ""))
      } else {
        cat(sprintf("    %-12s %-10s n=%7d  skipped: %s\n", s, m, r$size$n_runs, r$status$skipped))
      }
    }
  }
}
cat("\ndone\n")
