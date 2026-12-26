#!/bin/bash
#SBATCH --account=gactcore
#SBATCH --partition=short
#SBATCH --qos=qos1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=10:00:00
#SBATCH --job-name=gw1-research
#SBATCH --output=logs/%x-%j.log
set -euo pipefail
umask 077
ulimit -c 0
: "${db:?read-only GRCh38 database root}" "${w:?private versioned workspace}"
[[ "$(realpath "$w")" == "$w" && "$w/" != "$(realpath "$db")/"* && "$w" != / ]]
cd "$w"
export KMP_AFFINITY=disabled OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export R_LIBS_USER="$w/lib"
stage=${1:?stage}
case "$stage" in
  qc|recover|handoff)
    : "${sdk:?path to the qualified native SDK}" "${rlib:?path to compatible gbase library}"
    export R_LIBS_USER="$w/lib:$rlib"
    export LD_LIBRARY_PATH="$sdk/lib:${CONDA_PREFIX:?}/lib:${LD_LIBRARY_PATH:-}"
    ;;
esac
exec 9>writer.lock
flock -n 9 || exit 75
case "$stage" in
  init)
    [[ ! -e collection/GAlist_research.rds ]]
    python3 plan.py
    mkdir -p collection
    Rscript ingest.R 0
    ;;
  scan) Rscript scan.R ;;
  preview) Rscript preview.R ;;
  handoff) Rscript handoff.R ;;
  recover) Rscript recover.R && Rscript qc.R 2 ;;
  ingest|qc)
    [[ "$2" == 25 || "$2" == 100 ]]
    Rscript "$stage.R" "$2"
    ;;
  *) exit 2 ;;
esac
