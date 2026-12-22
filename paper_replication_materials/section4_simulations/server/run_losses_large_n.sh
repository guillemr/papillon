#!/bin/sh
# losses_large_n.R as parallel processes, one per loss, each pinned to its own core, then
# plot_losses_large_n.R: results/losses_large_n.rds and fig/losses_large_n.pdf.
# Needs the packages of server/install_packages_O2.sh and server/install_fpop_patched.sh.
# Run inside screen, from paper_replication_materials/section4_simulations:
#   screen -dmS papillon_large_n sh server/run_losses_large_n.sh            # all four losses
#   screen -dmS papillon_large_n sh server/run_losses_large_n.sh bern       # re-run some losses; the
#                                                                            # plot reads the others' files
# Logs: logs/losses_large_n_<loss>.log, logs/losses_large_n_plot.log.
# Progress: results/losses_large_n_<loss>_partial.rds after each (loss, n).
# End: logs/losses_large_n.done holds the exit status of every run and of the plot (0 = success).
cd "$(dirname "$0")/.."
export R_LIBS="$(cd .. && pwd)/Rlib" R_MAKEVARS_USER="$PWD/server/Makevars.O2"   # the latter: recorded flags
# Memory cap per run (virtual memory, KB). A run needs ~10-15 GB at n = 10^8; the cap keeps a
# runaway method from taking the machine (each method runs in a child process, which dies alone).
mem_cap_kb=${MEM_CAP_KB:-41943040}   # 40 GB
losses=${*:-gauss poisson bern gamma}
mkdir -p logs results
rm -f logs/losses_large_n.done
# Rscript reads its script while it runs: the runs use this copy, so the repository's can be edited
cp losses_large_n.R logs/losses_large_n_run.R
pids=""
for loss in $losses; do
  case $loss in gauss) core=2 ;; poisson) core=6 ;; bern) core=10 ;; gamma) core=14 ;;
    *) echo "unknown loss $loss"; exit 1 ;; esac
  ( ulimit -v $mem_cap_kb
    LOSSES=$loss OUT=results/losses_large_n_$loss.rds exec taskset -c $core \
      Rscript logs/losses_large_n_run.R > logs/losses_large_n_$loss.log 2>&1 ) &
  pids="$pids $!"
done
status=""
set -- $losses
for pid in $pids; do
  wait "$pid"; status="$status $1=$?"; shift
done
Rscript plot_losses_large_n.R > logs/losses_large_n_plot.log 2>&1
echo "$status plot=$?" > logs/losses_large_n.done
