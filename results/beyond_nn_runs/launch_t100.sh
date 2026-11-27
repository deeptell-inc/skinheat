#!/bin/zsh
# Precision series for the slope at kappa=0.05: L in {12,16,20}, f/r/iso, SVD, common end time t=100 with
# no early stop (--tol 0), checkpointed (--resume).  Job queue, longest jobs first; rerunning this script
# continues unfinished jobs from their checkpoints.
#   launch_t100.sh [njobs=14]                               main series: chi in {256,192,128}, V in {0,2}, dt=0.05
#   DT=0.025 CHIS=192 VS=2.0 launch_t100.sh 3               time-step check
cd "$(dirname "$0")/../.."
export PY=${PY:-python} DT=${DT:-0.05}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
if pgrep -f "dt${DT}_t100" > /dev/null; then echo "dt=$DT t100 jobs already running"; exit 1; fi
jobs=results/beyond_nn_runs/jobs_t100_dt$DT.txt
for chi in ${=CHIS:-256 192 128}; do for V in ${=VS:-2.0 0.0}; do for L in 20 16 12; do for cfg in f r iso; do
  echo "$L $V $cfg $chi"
done; done; done; done > $jobs
nohup caffeinate -i xargs -P ${1:-14} -L 1 sh -c \
  '$PY scripts/run_beyond_nn_tebd.py run --L $0 --V $1 --cfg $2 --kappa 0.05 --chi $3 --dt $DT --tmax 100 --tol 0 --comp SVD --tag _chi$3_dt${DT}_t100 --resume >> results/beyond_nn_runs/L$0_V$1_$2_k0.05_chi$3_dt${DT}_t100.log 2>&1' \
  < $jobs > results/beyond_nn_runs/queue_t100_dt$DT.log 2>&1 &
echo "queued $(wc -l < $jobs) jobs (dt=$DT)"
