# R packages for kepler_aglais.R (anomaly, papillon), in paper_replication_materials/Rlib (a library private to the replication
# materials). Run from paper_replication_materials/section6_3_kepler:
#   Rscript server/install_packages.R
lib <- normalizePath(file.path("..", "Rlib"), mustWork = FALSE)
dir.create(lib, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
# The paper used anomaly 4.3.3 (CRAN); papillon from this repository
install.packages("anomaly", lib = lib, repos = "https://cloud.r-project.org")
install.packages(file.path("..", "..", "papillon_R_package"), lib = lib, repos = NULL, type = "source")
for (p in c("anomaly", "papillon")) cat(p, as.character(packageVersion(p, lib.loc = lib)), "\n")
cat("INSTALL DONE\n")
