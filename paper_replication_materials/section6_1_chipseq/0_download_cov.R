# ------------------------------------------------------------------
# 0_download_cov.R
#
# Step 0 of the ChIP-seq reproducibility pipeline: download every coverage
# profile of the McGill benchmark (chip-seq-chunk-db, Hocking et al., 2017)
# and write the table of the files retrieved.
#
# Source: https://rcdata.nau.edu/genomic-ml/chip-seq-chunk-db/
# Index:  RData.count.signal.txt, one row per chunk, giving the server path
#         <dataset>/<chunk>/counts.RData and its size in kilobytes.
#
# WHAT IS DOWNLOADED. All 129 chunks the database holds, i.e. every H3K36me3
# (31 chunks over H3K36me3_AM_immune, _TDH_immune, _TDH_other) and H3K4me3
# (98 chunks over H3K4me3_PGP_immune, _TDH_immune, _TDH_other, _XJ_immune)
# profile set: about 229 MB, on the first run only. One counts.RData holds
# the run-length coverage of every sample of one chunk.
#
# WHAT A counts.RData HOLDS (verified on H3K4me3_XJ_immune/2, the smallest
# file, and undocumented upstream): one object, `counts`, a data.frame with
# one row per run of constant coverage,
#   cell.type   factor, the cell type of the sample (tcell, monocyte, ...)
#   sample.id   factor, e.g. McGill0004 -- 27 samples in that chunk
#   chromStart  int, start of the run
#   chromEnd    int, end of the run; the runs of a sample are contiguous,
#               chromStart[i + 1] == chromEnd[i], so they are half-open
#   coverage    int, the count on that run
# A profile is therefore one sample.id within one chunk file, and it maps to
# papillon's weighted input:
#   a = chromEnd - chromStart, b = a * coverage, mini = 0, maxi = max(coverage).
#
# Outputs, all in data/ (in this folder)
#   <dataset>_chunk<k>_counts.RData   the 129 payloads, under flat names
#   RData.count.signal.txt            the cached index
#   cov_files.tsv                     one row per file: local_file,
#                                     remote_file, dataset, mark, chunk,
#                                     kilobytes (index), kilobytes_local (disk)
#
# A rerun fetches only what is missing. Payloads are written under a .part
# name and renamed once the transfer returns, so an interrupted run never
# leaves a truncated file that a later run would skip. The table is rewritten
# at every run and always reflects what is on disk.
#
#   Rscript 0_download_cov.R      (from paper_replication_materials/section6_1_chipseq)
# ------------------------------------------------------------------

base_url   <- "https://rcdata.nau.edu/genomic-ml/chip-seq-chunk-db/"
index_file <- "RData.count.signal.txt"
marks      <- c("H3K36me3", "H3K4me3")   # marks to keep: today the whole database

# this script's own folder, so it runs from the repo root as well as from inside the folder
self <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
base_dir <- if (length(self)) dirname(normalizePath(self)) else getwd()
data_dir <- file.path(base_dir, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

# ---- the index, cached on first use ----------------------------------------
index_path <- file.path(data_dir, index_file)
if (!file.exists(index_path)) download.file(paste0(base_url, index_file), index_path, quiet = TRUE)
files <- read.table(index_path, header = TRUE, stringsAsFactors = FALSE)   # columns: file, kilobytes

files$dataset <- sub("/.*", "", files$file)
files$chunk   <- as.integer(sub("^[^/]+/([^/]+)/.*", "\\1", files$file))
files$mark    <- sub("_.*", "", files$dataset)
files <- files[files$mark %in% marks, ]
files <- files[order(files$dataset, files$chunk), ]                 # the index is lexicographic: chunk 10 before chunk 1
files$local <- sprintf("%s_chunk%d_counts.RData", files$dataset, files$chunk)
stopifnot(!anyDuplicated(files$local), !anyNA(files$chunk))

cat(sprintf("index: %d chunks, %.0f MB\n", nrow(files), sum(files$kilobytes) / 1024))
for (m in marks) cat(sprintf("  %-10s %3d chunks in %d data sets\n", m, sum(files$mark == m),
                             length(unique(files$dataset[files$mark == m]))))
cat(sprintf("into %s\n\n", data_dir))

# ---- download what is missing ----------------------------------------------
# TRUE once the payload sits at dest: the transfer goes to dest.part and is renamed on success.
fetch <- function(remote, dest) {
  tmp <- paste0(dest, ".part")
  ok <- tryCatch({
    code <- download.file(paste0(base_url, remote), tmp, quiet = TRUE, mode = "wb")
    if (!identical(as.integer(code), 0L)) stop("download.file returned status ", code)
    TRUE
  }, error = function(e) {
    cat(sprintf("     %s\n", conditionMessage(e)))
    FALSE
  })
  if (ok && file.exists(tmp)) return(file.rename(tmp, dest))
  unlink(tmp)
  FALSE
}

n <- nrow(files)
status <- character(n)
for (i in seq_len(n)) {
  dest <- file.path(data_dir, files$local[i])
  if (file.exists(dest)) {
    status[i] <- "already present"
  } else {
    ok <- fetch(files$file[i], dest)
    if (!ok) ok <- fetch(files$file[i], dest)   # one retry
    status[i] <- if (ok) "downloaded" else "FAILED"
  }
  cat(sprintf("%3d/%3d  %-46s %7.1f MB  %s\n", i, n, files$local[i], files$kilobytes[i] / 1024, status[i]))
}

# ---- the table of the files retrieved --------------------------------------
sizes <- file.size(file.path(data_dir, files$local))   # NA for a file that is not there
out <- data.frame(local_file      = files$local,
                  remote_file     = files$file,
                  dataset         = files$dataset,
                  mark            = files$mark,
                  chunk           = files$chunk,
                  kilobytes       = files$kilobytes,
                  kilobytes_local = as.integer(round(sizes / 1024)),
                  stringsAsFactors = FALSE)
table_path <- file.path(data_dir, "cov_files.tsv")
write.table(out, table_path, sep = "\t", quote = FALSE, row.names = FALSE)

# ---- summary ---------------------------------------------------------------
missing <- is.na(out$kilobytes_local)
# the index's unit is undocumented, so a difference is reported, never acted on
odd <- !missing & abs(out$kilobytes_local - out$kilobytes) > pmax(2, 0.01 * out$kilobytes)
cat(sprintf("\n%d / %d files on disk, %.0f MB\n", sum(!missing), n, sum(sizes, na.rm = TRUE) / 1024^2))
cat(sprintf("table: %s (%d rows)\n", table_path, nrow(out)))
if (any(odd)) {
  cat(sprintf("%d files whose size differs from the index (its kilobytes may not be bytes / 1024):\n", sum(odd)))
  print(out[odd, c("local_file", "kilobytes", "kilobytes_local")], row.names = FALSE)
}
if (any(missing)) {
  stop(sprintf("%d files could not be downloaded (see FAILED above); rerun to resume", sum(missing)))
}
