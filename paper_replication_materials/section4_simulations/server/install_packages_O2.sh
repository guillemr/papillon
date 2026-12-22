#!/bin/sh
# Installs the packages of losses_large_n.R into ../Rlib (paper_replication_materials/Rlib), every compiled file
# built with plain -g -O2 (server/Makevars.O2), so that all the methods are compiled alike:
#   papillon                       ../../papillon_R_package (this repository)
#   Rcpp, fpopw 1.1, gfpop 1.1.2   CRAN sources
#   dust 0.2.3                     github.com/vrunge/dust, commit 5f72b5a
# The old fpop package (FPOP's candidate counts) is installed by server/install_fpop_patched.sh.
# Run from section4_simulations:   sh server/install_packages_O2.sh      (log: logs/install_packages_O2.log)
set -e
cd "$(dirname "$0")/.."
LIB="$(cd .. && pwd)/Rlib"
mkdir -p "$LIB" build logs
export R_MAKEVARS_USER="$PWD/server/Makevars.O2" R_LIBS="$LIB"
{
  Rscript -e 'install.packages(c("Rcpp", "fpopw", "gfpop"), lib = Sys.getenv("R_LIBS"),
                               repos = "https://cloud.r-project.org", type = "source")'
  [ -d build/dust ] || git clone https://github.com/vrunge/dust build/dust
  git -C build/dust fetch -q origin
  git -C build/dust checkout -q 5f72b5a
  R CMD INSTALL --library="$LIB" build/dust
  R CMD INSTALL --preclean --library="$LIB" ../../papillon_R_package
} > logs/install_packages_O2.log 2>&1
Rscript -e 'lib <- Sys.getenv("R_LIBS")
  for (p in c("papillon", "Rcpp", "fpopw", "gfpop", "dust")) cat(p, as.character(packageVersion(p, lib.loc = lib)), "\n")
  stopifnot(packageVersion("dust", lib.loc = lib) == "0.2.3", packageVersion("gfpop", lib.loc = lib) == "1.1.2",
            packageVersion("fpopw", lib.loc = lib) == "1.1")'
# the compile lines must show -g -O2 only (no -fstack-protector-strong, -D_FORTIFY_SOURCE, ...)
echo "compile lines with hardening flags (must be 0):"
grep -E "^(g\+\+|gcc|x86_64-linux-gnu-g)" logs/install_packages_O2.log | grep -c -E "stack-protector|FORTIFY|cf-protection" || true
