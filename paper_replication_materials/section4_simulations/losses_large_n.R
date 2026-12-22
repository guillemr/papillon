# ------------------------------------------------------------------
# losses_large_n.R: the simulation study of Section 4 (Figure 3). Runtime and pruning of papillon (R package
# papillon), DUST, PELT, FPOP (Gaussian loss) and gfpop (Poisson and Gamma losses, n <= 10^6) for four losses,
# n = 10^4 .. 10^8:
#
#   gauss    change in mean, unit variance: means 0, 3, -2, 1      FPOP = fpopw::Fpop
#   poisson  Poisson: rates 2, 6, 1, 4                             gfpop::gfpop(type = "poisson")
#   bern     Bernoulli: probabilities 0.1, 0.6, 0.3, 0.8
#   gamma    change in scale, known shape 2: scales 1, 4, 0.5, 2   gfpop::gfpop(type = "exp")
# Each signal has 4 segments of equal length; penalty k log(n) with k ~ Unif(0.2, 10), drawn once per signal and
# shared by every method. n = 10^4 .. 10^6 (half decades, 100 signals per n), 10^7 and 10^8 (20 signals each).
#
# Per signal:
#   timed, in a random order: papillon (papillon::papillon), DUST (dust.1D 0.2.3, scalar backend), FPOP
#            (Gaussian loss), gfpop (Poisson and Gamma losses, n <= GFPOP_MAX_N)
#   untimed: candidate counts. papillon(keep_candidates = TRUE) (same algorithm as the timed call) and
#            fpop:::fpop_analysis (old fpop package, Gaussian loss); DUST's come from its timed run (dust.1D()$nb)
#   timed, last: PELT (papillon::papillon(method = "pelt")), while within its budget (below)
# Checks: papillon = DUST, = FPOP, = PELT (same changepoints; for DUST and PELT also the same optimal cost F(n);
# the same cost with other changepoints is a tie), papillon = gfpop (same changepoints, or gfpop's cost strictly
# higher: gfpop is not always optimal, e.g. its Poisson loss on series starting with zeros), the count run
# returns the timed run's changepoints, FPOP keeps no more candidates than papillon at any t (functional pruning
# keeps a subset).
#
# Time cap: every method call (timed or not) runs in a forked child process with a cap of TIME_CAP seconds
# (default 3600). A call over the cap is killed and its result dropped for that signal (time NA, status
# "timeout"); the other methods' results for the signal are kept. A child that dies (e.g. out of memory under
# the run's ulimit) is recorded as status "error". PELT is quadratic here (4 segments: no pruning between
# changes), so on top of the cap it is not run at larger n once its median time at the current n exceeds
# pelt_budget seconds (or once it timed out).
#
# Timing setup: every package is compiled with plain -g -O2 (server/install_packages_O2.sh, papillon included).
# Each method is called once, untimed, before the study (namespace loading would otherwise be timed). In each
# child, gc() runs before the timed call: a garbage collection inside the timed call would otherwise also pay
# for copying the parent's heap pages (copy-on-write after fork).
#
# Run pinned to one core, with R_LIBS pointing to the packages, from this folder:
#   R_LIBS=$PWD/../Rlib taskset -c 3 Rscript losses_large_n.R
#   LOSSES=gauss         run these losses only (comma-separated); the seeds do not depend on it
#   OUT=<file.rds>       results file (default results/losses_large_n.rds)
#   SMOKE=1              quick check of the setup on a tiny grid, written to a temporary file
#   TIME_CAP=<seconds>   cap per method call (default 3600)
#   N_MIN, N_MAX         run part of the n grid only (same signals)
#   GFPOP_MAX_N          largest n at which gfpop runs (default 1e6; gfpop needs ~10 GB at n = 10^7)
#   METHODS=papillon     run these methods only (comma-separated: papillon, dust, fpop, gfpop, pelt), plus
#                        papillon, which every check compares with; the others' columns are NA. The count run
#                        always runs. Default file: results/losses_large_n_<methods>.rds
# server/run_losses_large_n.sh runs the four losses in parallel, then plot_losses_large_n.R.
# ------------------------------------------------------------------

library(parallel)
all_methods <- c("papillon", "dust", "fpop", "gfpop", "pelt")
methods <- all_methods
if (nzchar(Sys.getenv("METHODS"))) {
  methods <- trimws(strsplit(Sys.getenv("METHODS"), ",")[[1]])
  if (!all(methods %in% all_methods))
    stop("METHODS: unknown method in ", Sys.getenv("METHODS"), " (known: ", paste(all_methods, collapse = ", "), ")")
  methods <- all_methods[all_methods %in% c("papillon", methods)]
}
use <- function(m) m %in% methods
all_methods_run <- identical(methods, all_methods)

# fpop (the old package) gives FPOP's candidate counts in the count run, which always runs
for (pkg in c("papillon", if (use("fpop")) "fpopw", "fpop", if (use("dust")) "dust", if (use("gfpop")) "gfpop")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("package ", pkg, " is required (see README.md)")
}
if (use("dust") && packageVersion("dust") != "0.2.3") stop("dust 0.2.3 is required, found ", packageVersion("dust"))
# fpop_analysis of fpop 2019.08.26 writes before the start of one of its arrays and corrupts R's heap:
# server/install_fpop_patched.sh installs the fixed version 2019.08.26.1 (same counts)
if (packageVersion("fpop") < "2019.8.26.1") stop("the patched fpop is required: sh server/install_fpop_patched.sh")

gamma_shape <- 2
losses <- list(
  gauss   = list(label = "Gaussian, change in mean", loss = "gauss", scale = 2, dust_model = "gauss",
                 fpop = TRUE, gfpop_type = NULL,
                 simulate = function(n) rep(c(0, 3, -2, 1), each = ceiling(n / 4))[1:n] + rnorm(n)),
  poisson = list(label = "Poisson", loss = "poisson", scale = 1, dust_model = "poisson", fpop = FALSE,
                 gfpop_type = "poisson",
                 simulate = function(n) rpois(n, rep(c(2, 6, 1, 4), each = ceiling(n / 4))[1:n])),
  bern    = list(label = "Bernoulli", loss = "bernoulli", scale = 1, dust_model = "bern", fpop = FALSE,
                 gfpop_type = NULL,
                 simulate = function(n) rbinom(n, 1, rep(c(0.1, 0.6, 0.3, 0.8), each = ceiling(n / 4))[1:n])),
  gamma   = list(label = sprintf("Gamma, change in scale (shape %g)", gamma_shape), loss = "gamma",
                 scale = gamma_shape, dust_model = "exp", fpop = FALSE, gfpop_type = "exp",
                 simulate = function(n) rgamma(n, shape = gamma_shape,
                                               scale = rep(c(1, 4, 0.5, 2), each = ceiling(n / 4))[1:n]))
)
# DUST's and gfpop's losses are papillon's divided by `scale` (gauss: (y - mu)^2 / 2; gamma: the shape-2 loss
# is twice the exponential one): they get penalty / scale and their costs are multiplied by scale. Their costs
# leave out sum(y^2) for the Gaussian loss, which papillon's F(n) includes (see extra_cost below).
seed_offset <- c(gauss = 0, bern = 1e5, gamma = 2e5, poisson = 3e5)

all_losses <- names(losses)
if (nzchar(Sys.getenv("LOSSES"))) {
  only <- trimws(strsplit(Sys.getenv("LOSSES"), ",")[[1]])
  if (!all(only %in% all_losses)) stop("LOSSES: unknown loss in ", Sys.getenv("LOSSES"))
  losses <- losses[only]
}
out_rds <- Sys.getenv("OUT", file.path("results", paste0("losses_large_n",
                                                         if (!all_methods_run) paste0("_", paste(methods, collapse = "-")),
                                                         ".rds")))

# n grid; the seeds use each n's position in the grid
n_values   <- c(unique(round(10^seq(4, 6, length.out = 5))), 1e7, 1e8)
n_rep_by_n <- setNames(c(100, 100, 100, 100, 100, 20, 20), n_values)
if (Sys.getenv("SMOKE") == "1") {
  n_values <- c(1000, 3000); n_rep_by_n <- setNames(c(3, 3), n_values)
  if (!nzchar(Sys.getenv("OUT"))) out_rds <- file.path(tempdir(), "losses_large_n_smoke.rds")
}
time_cap    <- as.numeric(Sys.getenv("TIME_CAP", "3600"))
gfpop_max_n <- as.numeric(Sys.getenv("GFPOP_MAX_N", "1e6"))
pelt_budget <- 5
cat("losses:", paste(names(losses), collapse = ", "), "| methods:", paste(methods, collapse = ", "),
    "| n:", paste(n_values, collapse = ", "), "| gfpop up to n =", gfpop_max_n,
    "| cap per call:", time_cap, "s -> results in", out_rds, "\n")

# Elapsed seconds of `expr` (Sys.time() is finer than system.time()'s 1 ms)
elapsed <- function(expr) {
  t0 <- Sys.time()
  force(expr)
  as.numeric(difftime(Sys.time(), t0, units = "secs"))
}
same_cp <- function(cp1, cp2) identical(as.integer(sort(cp1)), as.integer(sort(cp2)))
extra_cost <- function(y, L) if (L$loss == "gauss") sum(y^2) else 0

# f() in a forked child, killed after time_cap seconds. Returns f()'s list plus status = "ok", or
# list(status = "timeout" | "error", msg).
capped <- function(f) {
  job <- mcparallel({ invisible(gc()); f() })
  deadline <- Sys.time() + time_cap
  repeat {
    left <- as.numeric(difftime(deadline, Sys.time(), units = "secs"))
    if (left <= 0) {
      tools::pskill(job$pid, tools::SIGKILL)
      suppressWarnings(mccollect(job, wait = TRUE))
      cat(sprintf("  call killed after the %g s cap\n", time_cap))
      return(list(status = "timeout", msg = sprintf("over the %g s cap", time_cap)))
    }
    r <- suppressWarnings(mccollect(job, wait = FALSE, timeout = min(left, 60)))
    if (!is.null(r)) break
  }
  v <- r[[1]]
  msg <- if (inherits(v, "try-error")) trimws(as.character(v)) else if (is.null(v)) "the child process died (killed, or out of memory)"
  if (!is.null(msg)) { cat("  call failed:", msg, "\n"); return(list(status = "error", msg = msg)) }
  c(v, status = "ok")
}

# ---- the methods; each returns what the checks and the figure need, not the whole output ----
run_papillon <- function(y, penalty, L) {
  t <- elapsed(res <- papillon::papillon(y, penalty, loss = L$loss, shape = gamma_shape))
  list(time = t, cp = res$changepoints, cost = res$cost)
}
run_dust <- function(y, penalty, L) {
  n <- length(y)
  t <- elapsed(res <- dust::dust.1D(y, penalty / L$scale, model = L$dust_model, backend = "scalar"))
  # costQ[n] = F(n) on DUST's scale, one penalty per change
  list(time = t, cp = res$changepoints[res$changepoints < n], cost = L$scale * res$costQ[n] + extra_cost(y, L),
       mean_nb = mean(res$nb), max_nb = max(res$nb), backend = if (is.null(res$backend)) NA else res$backend)
}
run_fpop <- function(y, penalty, L) {
  n <- length(y)
  t <- elapsed(res <- fpopw::Fpop(y, penalty))
  list(time = t, cp = res$t.est[res$t.est < n])
}
run_gfpop <- function(y, penalty, L) {
  n <- length(y)
  g <- gfpop::graph(penalty = penalty / L$scale, type = "std")
  t <- elapsed(res <- gfpop::gfpop(y, g, type = L$gfpop_type))
  cp <- res$changepoints[res$changepoints < n]   # the last entry is n itself
  # globalCost leaves out the penalties
  list(time = t, cp = cp, cost = L$scale * res$globalCost + length(cp) * penalty)
}
run_counts <- function(y, penalty, L) {   # untimed
  res <- papillon::papillon(y, penalty, loss = L$loss, shape = gamma_shape, keep_candidates = TRUE)
  out <- list(cp = res$changepoints, mean_papillon = mean(res$candidates), max_papillon = max(res$candidates))
  if (L$fpop) {
    fa <- fpop:::fpop_analysis(y, penalty)$nbCandidate
    fa[1] <- 1   # fpop leaves the first step unset; one candidate (tau = 0)
    out$mean_fpop <- mean(fa); out$max_fpop <- max(fa)
    out$fpop_above_papillon <- sum(fa > res$candidates)   # must be 0
  }
  out
}
run_pelt <- function(y, penalty, L, pap) {   # checked against papillon in the child: nothing big comes back
  t <- elapsed(res <- papillon::papillon(y, penalty, loss = L$loss, shape = gamma_shape, method = "pelt"))
  list(time = t, match = if (identical(pap$status, "ok")) same_cp(res$changepoints, pap$cp) &&
                   isTRUE(all.equal(res$cost, pap$cost)) else NA)
}

# ---- warm-up, untimed, in this process: the children inherit the loaded namespaces ----
for (loss in names(losses)) {
  L <- losses[[loss]]
  set.seed(1); y0 <- L$simulate(1000); p0 <- 2 * log(1000)
  invisible(run_papillon(y0, p0, L)); invisible(run_counts(y0, p0, L))
  if (use("dust")) invisible(run_dust(y0, p0, L))
  if (use("pelt")) invisible(run_pelt(y0, p0, L, list(status = "none")))
  if (use("fpop") && L$fpop) invisible(run_fpop(y0, p0, L))
  if (use("gfpop") && !is.null(L$gfpop_type)) invisible(run_gfpop(y0, p0, L))
}
# compiler flags of papillon's build (server/install_packages_O2.sh records them in logs/install_packages_O2.log)
makevars <- Sys.getenv("R_MAKEVARS_USER")
cflags <- if (nzchar(makevars) && file.exists(makevars))
  sub("^CFLAGS *= *", "", grep("^CFLAGS", readLines(makevars), value = TRUE)[1]) else "see the install log"
cat("papillon", as.character(packageVersion("papillon")), "| packages built with CFLAGS =", cflags, "\n")
session_info <- sessionInfo()
partial <- sub("\\.rds$", "_partial.rds", out_rds)   # after each (loss, n); removed at the end
dir.create(dirname(out_rds), showWarnings = FALSE, recursive = TRUE)

na_if_not_ok <- function(r, field) if (identical(r$status, "ok")) r[[field]] else NA
results <- data.frame()
for (loss in names(losses)) {
  L <- losses[[loss]]
  run_pelt_now <- TRUE
  n_run <- n_values[n_values >= as.numeric(Sys.getenv("N_MIN", "0")) & n_values <= as.numeric(Sys.getenv("N_MAX", "Inf"))]
  for (n in n_run) {
    for (rep_i in seq_len(n_rep_by_n[[as.character(n)]])) {
      set.seed(seed_offset[[loss]] + 1000 * which(n_values == n) + rep_i)
      y <- L$simulate(n)
      k <- runif(1, 0.2, 10)
      penalty <- k * log(n)

      main <- list(papillon = function() run_papillon(y, penalty, L))
      if (use("dust")) main$dust <- function() run_dust(y, penalty, L)
      if (use("fpop") && L$fpop) main$fpop <- function() run_fpop(y, penalty, L)
      if (use("gfpop") && !is.null(L$gfpop_type) && n <= gfpop_max_n) main$gfpop <- function() run_gfpop(y, penalty, L)
      out <- list()
      for (m in sample(names(main))) out[[m]] <- capped(main[[m]])
      none <- list(status = "none")
      pap <- out$papillon
      dst <- if (is.null(out$dust)) none else out$dust
      fp  <- if (is.null(out$fpop)) none else out$fpop
      gf  <- if (is.null(out$gfpop)) none else out$gfpop
      cnt <- capped(function() run_counts(y, penalty, L))
      pel <- if (use("pelt") && run_pelt_now) capped(function() run_pelt(y, penalty, L, pap)) else none

      ok_pd <- pap$status == "ok" && dst$status == "ok"
      ok_pg <- pap$status == "ok" && gf$status == "ok"
      row <- data.frame(
        loss = loss, n = n, rep = rep_i, k = k, penalty = penalty,
        ncp = if (pap$status == "ok") length(pap$cp) else NA,
        time_papillon = na_if_not_ok(pap, "time"), time_dust = na_if_not_ok(dst, "time"),
        time_fpop = na_if_not_ok(fp, "time"), time_gfpop = na_if_not_ok(gf, "time"), time_pelt = na_if_not_ok(pel, "time"),
        status_papillon = pap$status, status_dust = dst$status, status_fpop = fp$status, status_gfpop = gf$status,
        status_counts = cnt$status, status_pelt = pel$status,
        match_dust = if (ok_pd) same_cp(pap$cp, dst$cp) && isTRUE(all.equal(dst$cost, pap$cost)) else NA,
        match_dust_cost = if (ok_pd) isTRUE(all.equal(dst$cost, pap$cost)) else NA,   # same F(n): a tie at worst
        match_fpop = if (pap$status == "ok" && fp$status == "ok") same_cp(pap$cp, fp$cp) else NA,
        match_gfpop = if (ok_pg) same_cp(pap$cp, gf$cp) && isTRUE(all.equal(gf$cost, pap$cost)) else NA,
        gfpop_worse = if (ok_pg) gf$cost > pap$cost + 1e-8 * abs(pap$cost) else NA,   # gfpop not optimal
        match_pelt = na_if_not_ok(pel, "match"),
        match_counts = if (pap$status == "ok" && cnt$status == "ok") same_cp(pap$cp, cnt$cp) else NA,
        mean_papillon = na_if_not_ok(cnt, "mean_papillon"), max_papillon = na_if_not_ok(cnt, "max_papillon"),
        mean_dust = na_if_not_ok(dst, "mean_nb"), max_dust = na_if_not_ok(dst, "max_nb"),
        mean_fpop = if (L$fpop) na_if_not_ok(cnt, "mean_fpop") else NA,
        max_fpop = if (L$fpop) na_if_not_ok(cnt, "max_fpop") else NA,
        fpop_above_papillon = if (L$fpop) na_if_not_ok(cnt, "fpop_above_papillon") else NA,
        dust_backend = na_if_not_ok(dst, "backend")
      )
      results <- rbind(results, row)
      rm(out, pap, dst, fp, gf, cnt, pel, main)

      fmt_t <- function(x) if (is.na(x)) "     -" else sprintf("%6.2f", x)
      st <- unlist(row[, grep("^status_", names(row))])
      st <- st[!st %in% c("ok", "none")]   # dropped calls, e.g. " [pelt timeout]"
      cat(sprintf("%-7s n=%9d rep=%3d k=%5.2f | ncp=%5s | time pap=%s dust=%s fpop=%s gfpop=%s pelt=%s | match dust=%-5s fpop=%-5s gfpop=%-5s pelt=%-5s counts=%-5s | cand pap=%5.1f dust=%5.1f fpop=%5.1f%s\n",
                  loss, n, rep_i, k, row$ncp, fmt_t(row$time_papillon), fmt_t(row$time_dust), fmt_t(row$time_fpop),
                  fmt_t(row$time_gfpop), fmt_t(row$time_pelt),
                  if (isFALSE(row$match_dust) && isTRUE(row$match_dust_cost)) "tie" else row$match_dust,
                  row$match_fpop, if (isTRUE(row$gfpop_worse)) "worse" else row$match_gfpop, row$match_pelt,
                  row$match_counts, row$mean_papillon, row$mean_dust, row$mean_fpop,
                  paste(sprintf(" [%s %s]", sub("^status_", "", names(st)), st), collapse = "")))
    }
    if (use("pelt") && run_pelt_now) {
      r <- results[results$loss == loss & results$n == n, ]
      if (any(r$status_pelt %in% c("timeout", "error")) || isTRUE(median(r$time_pelt, na.rm = TRUE) > pelt_budget)) {
        run_pelt_now <- FALSE
        cat(sprintf("%s: PELT median %.1f s at n = %d (> %g s or a timeout): not run for larger n\n",
                    loss, median(r$time_pelt, na.rm = TRUE), n, pelt_budget))
      }
    }
    saveRDS(list(results = results, cflags = cflags, time_cap = time_cap), partial)
  }
}

# ---- checks ----
cat("\n")
for (loss in names(losses)) {
  r <- results[results$loss == loss, ]
  cat(sprintf("%s -- %d signals:\n", losses[[loss]]$label, nrow(r)))
  if (use("dust"))
    cat(sprintf("  papillon = DUST (changepoints and F(n)): %d; ties (same F(n), other changepoints): %d; different F(n): %d\n",
                sum(r$match_dust, na.rm = TRUE), sum(!r$match_dust & r$match_dust_cost, na.rm = TRUE),
                sum(!r$match_dust_cost, na.rm = TRUE)))
  if (use("fpop") && losses[[loss]]$fpop)
    cat(sprintf("  papillon = FPOP (changepoints): %d of %d\n", sum(r$match_fpop, na.rm = TRUE), sum(!is.na(r$match_fpop))))
  if (use("gfpop") && !is.null(losses[[loss]]$gfpop_type))
    cat(sprintf("  papillon = gfpop (changepoints and F(n)): %d of %d; gfpop strictly worse: %d (n <= %g)\n",
                sum(r$match_gfpop, na.rm = TRUE), sum(!is.na(r$match_gfpop)), sum(r$gfpop_worse, na.rm = TRUE), gfpop_max_n))
  if (losses[[loss]]$fpop)
    cat(sprintf("  FPOP above papillon's candidates at some t: %d\n", sum(r$fpop_above_papillon > 0, na.rm = TRUE)))
  if (use("pelt"))
    cat(sprintf("  papillon = PELT (changepoints and F(n)): %d of %d (n <= %s)\n", sum(r$match_pelt, na.rm = TRUE),
                sum(!is.na(r$match_pelt)), if (any(!is.na(r$match_pelt))) max(r$n[!is.na(r$match_pelt)]) else "-"))
  cat(sprintf("  count run = timed papillon: %d of %d\n", sum(r$match_counts, na.rm = TRUE), sum(!is.na(r$match_counts))))
}
status_cols <- grep("^status_", names(results), value = TRUE)
dropped <- results[apply(results[, status_cols], 1, function(s) any(!s %in% c("ok", "none"))), ]
cat("\nCalls dropped (over the time cap, or the child died):", nrow(dropped), "\n")
if (nrow(dropped)) print(dropped[, c("loss", "n", "rep", "k", status_cols)], row.names = FALSE)
bad <- (results$match_dust_cost %in% FALSE) | (results$match_fpop %in% FALSE) | (results$match_pelt %in% FALSE) |
  (results$match_counts %in% FALSE) | (results$fpop_above_papillon > 0 & !is.na(results$fpop_above_papillon)) |
  (results$match_gfpop %in% FALSE & !(results$gfpop_worse %in% TRUE))
cat("Signals failing a check:", sum(bad), "\n")
if (any(bad)) print(results[bad, ], row.names = FALSE)

time_cols <- c("time_papillon", "time_dust", "time_fpop", "time_gfpop", "time_pelt")
mean_na <- function(x) if (all(is.na(x))) NA else mean(x, na.rm = TRUE)
agg <- aggregate(results[, c(time_cols, "mean_papillon", "mean_dust", "mean_fpop")],
                 by = list(loss = results$loss, n = results$n), FUN = mean_na)
cat("\nMeans by loss and n (runtimes in s; candidates per step):\n")
print(agg[order(agg$loss, agg$n), ], row.names = FALSE, digits = 4)

saveRDS(list(results = results, agg = agg, cflags = cflags, time_cap = time_cap, methods = methods,
             papillon_version = as.character(packageVersion("papillon")), sessionInfo = session_info), out_rds)
unlink(partial)
if (identical(names(losses), all_losses) && all_methods_run && out_rds == file.path("results", "losses_large_n.rds"))
  source("plot_losses_large_n.R")
