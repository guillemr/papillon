#!/bin/sh
# server/run_kepler.sh -- the Kepler application (Section 6.3) on a 32-core machine. Run from
# paper_replication_materials/section6_3_kepler inside screen or tmux, so that it survives the end of the ssh session:
#   screen -dmS papillon_kepler sh server/run_kepler.sh
# 1. Kepler scans: 7 stars x 4 interleaved chunks of periods, one per core (0-27), in parallel
# 2. kepler_aglais.R: merges the chunks, then the timing study (alone on the machine), tables, figures
# Everything is cached and checkpointed (results/): rerunning this script resumes where it stopped.
# Logs in logs/; logs/done is written at the end.
cd "$(dirname "$0")/.." || exit 1
export R_LIBS="$(cd .. && pwd)/Rlib"   # papillon and anomaly (server/install_packages.R)
mkdir -p logs
core=0
for star in Kepler-1132 Kepler-264 Kepler-356 Kepler-454 Kepler-24 Kepler-275 Kepler-235; do
  for chunk in 1 2 3 4; do
    taskset -c $core Rscript kepler_aglais.R scan $star $chunk 4 > logs/scan_${star}_$chunk.log 2>&1 &
    core=$((core + 1))
  done
done
wait
taskset -c 0 Rscript kepler_aglais.R > logs/kepler.log 2>&1
echo "done $(date)" > logs/done
