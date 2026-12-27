#!/bin/bash
set -euo pipefail
umask 077
export PYTHONPATH="$w/adapter" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export LD_LIBRARY_PATH="$sdk/lib:$HOME/miniconda3/envs/gsuite/lib"
cd "$w"
echo "247435fdb17d9cb7ec93f96b21d6ce121e5c843d9b24c034976667302e68fe1e  manifests/packed-v1.json" | sha256sum -c -
mkdir "$q/runs/$SLURM_JOB_ID"
cd "$q/runs/$SLURM_JOB_ID"
sha256sum "$drivers"/* > inputs
/usr/bin/time -v "$python" -B "$drivers/$1.py" > results.jsonl
sha256sum inputs results.jsonl > verified
chmod 400 results.jsonl verified inputs
