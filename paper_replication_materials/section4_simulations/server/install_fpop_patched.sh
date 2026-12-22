#!/bin/sh
# Installs the old fpop package (fpop_2019.08.26.tar.gz, for fpop:::fpop_analysis, FPOP's candidate
# counts) into ../Rlib (paper_replication_materials/Rlib), patched as version 2019.08.26.1, built with server/Makevars.O2.
#
# The patch fixes a heap overflow in colibri_op_c_analysis: the first candidate segment has origin
# -10 (stock[0]->reset(..., -10)), and Liste::compteCand writes index[origin] = step, i.e.
# index[-10], 40 bytes before the array, for as long as that candidate survives. In a long-lived R
# process this corrupts R's heap and crashes it later at an unrelated point ("recursive gc
# invocation"). The patch gives index ten more slots in front; the counts are unchanged.
#   sh server/install_fpop_patched.sh [lib]      (from section4_simulations; default lib: ../Rlib)
set -e
cd "$(dirname "$0")/.."
lib=${1:-$(cd .. && pwd)/Rlib}
mkdir -p build "$lib"
rm -rf build/fpop_patched && mkdir build/fpop_patched
tar -xzf server/fpop_2019.08.26.tar.gz -C build/fpop_patched
f=build/fpop_patched/fpop/src/colibri.cc
sed -i \
  -e 's|^\(\s*\)int \*index = new int\[nb\];|\1int *index_mem = new int[nb + 10]; int *index = index_mem + 10;  /* patched: the first candidate has origin -10 */|' \
  -e 's|^\(\s*\)for(int i =0; i < nb; i++) index\[i\] = -1;|\1for(int i = -10; i < nb; i++) index[i] = -1;|' \
  -e 's|^\(\s*\)delete\[\] index;|\1delete[] index_mem;|' "$f"
sed -i 's/^Version: 2019.08.26$/Version: 2019.08.26.1/' build/fpop_patched/fpop/DESCRIPTION
if [ "$(grep -c 'index_mem' "$f")" != 2 ] || ! grep -q 'i = -10; i < nb' "$f"; then
  echo "patch not applied"; exit 1
fi
R_MAKEVARS_USER="$PWD/server/Makevars.O2" R CMD INSTALL --library="$lib" build/fpop_patched/fpop
R_LIBS="$lib" Rscript -e 'cat("fpop", as.character(packageVersion("fpop")), "\n")'
