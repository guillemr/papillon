# ------------------------------------------------------------------
# 2_check_peaks.R
#
# Step 2 of the ChIP-seq reproducibility pipeline: on how many profiles does a
# method return something other than pelt? Reads only the rds that 1_run_all.R
# wrote -- no solver is run, no data file is read, nothing is written, and
# every profile is covered whatever its size.
#
# TWO RESULTS ARE EQUAL WHEN THE CHANGEPOINTS REPORTED FOR EVERY COMPLEXITY
# ARE THE SAME: the segmentations themselves, position by position, for every
# peak count from 1 to K_PEAKS. Not the losses, not the penalties -- CROPS
# returns *a* lambda at which a model is optimal, not a canonical one, and
# only about 10 % of the lambda are reported by more than one method.
#
# CROCS returns several models per peak count, so "the changepoints of a
# complexity" is a set: a profile counts as equal only if the two methods
# report the same set at every peak count.
#
# papillon vs pelt is the control: two prunings of the same exact dynamic
# programme, so the count must be 0.
#
#   Rscript 2_check_peaks.R
# ------------------------------------------------------------------

self <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
base_dir <- if (length(self)) dirname(normalizePath(self)) else getwd()
res_dir  <- file.path(base_dir, "results")
K_PEAKS  <- 9

files <- basename(Sys.glob(file.path(res_dir, "papillon", "*.rds")))
if (!length(files)) stop("no result in ", res_dir, ": run 1_run_all.R first")

# the stored segmentations: peak count, and the changepoints as a key
seg_table <- function(r) {
  nm <- names(r$segmentations)
  if (!length(nm)) return(data.frame(peaks = integer(0), cp = character(0)))
  data.frame(peaks = as.integer(sub("^peaks(\\d+)_cp\\d+$", "\\1", nm)),
             cp = vapply(r$segmentations, function(s) paste(s$changepoints_vec, collapse = ","), ""),
             stringsAsFactors = FALSE)
}

equal <- function(x, y) {
  a <- seg_table(x); b <- seg_table(y)
  all(vapply(union(a$peaks, b$peaks), function(k)
    setequal(a$cp[a$peaks == k], b$cp[b$peaks == k]), TRUE))
}

d <- do.call(rbind, lapply(files, function(fi) {
  r <- lapply(c("papillon", "pelt", "gfpop"), function(m) {
    p <- file.path(res_dir, m, fi); if (file.exists(p)) readRDS(p)
  })
  names(r) <- c("papillon", "pelt", "gfpop")
  if (any(vapply(r, is.null, TRUE)) || !is.na(r$papillon$status$skipped)) return(NULL)
  data.frame(profile = sub("\\.rds$", "", fi),
             papillon = equal(r$pelt, r$papillon),
             gfpop = equal(r$pelt, r$gfpop), stringsAsFactors = FALSE)
}))

cat(sprintf("%d profiles, 1 to %d peaks\n", nrow(d), K_PEAKS))
cat("different = the changepoints of at least one complexity are not the same as pelt's\n\n")
for (m in c("papillon", "gfpop")) {
  cat(sprintf("%-9s vs pelt : %d / %d profiles differ%s\n", m, sum(!d[[m]]), nrow(d),
              if (m == "papillon" && any(!d$papillon)) "   <-- MUST BE 0" else ""))
}
if (any(!d$gfpop)) cat(sprintf("\ngfpop differs on: %s\n", paste(d$profile[!d$gfpop], collapse = ", ")))
