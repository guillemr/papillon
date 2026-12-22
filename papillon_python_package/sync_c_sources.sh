#!/bin/sh
# Copies the C sources shared with the R package (../papillon_R_package/src, the reference copy) into csrc/.
# Run from anywhere after changing the C code. `sh sync_c_sources.sh --check` only compares the copies, and
# exits with status 1 if the copies differ.
set -e
cd "$(dirname "$0")"
files="papillon_generic_c.c papillon_generic_c.h aglais_c.c aglais_c.h papillon_api.c papillon_api.h"
if [ "$1" = "--check" ]; then
  for f in $files; do cmp -s "../papillon_R_package/src/$f" "csrc/$f" || { echo "csrc/$f differs from the R package"; exit 1; }; done
  echo "csrc/ matches ../papillon_R_package/src"
  exit 0
fi
for f in $files; do cp "../papillon_R_package/src/$f" "csrc/$f"; done
echo "copied: $files"
