#!/bin/bash
#SBATCH --account=gactcore
#SBATCH --partition=short
#SBATCH --qos=qos1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:40:00
#SBATCH --output=logs/%x-%j.log
set -eo pipefail
umask 077
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate rmops
set -u
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
[[ $PWD == /faststorage/project/gactcore/replication-v1.* && $1 =~ ^verify-[0-9]+$ ]]
(cd "$1"; sha256sum -c approved)
Rscript -e 'invisible(parse("orientation.R"))'
Rscript orientation.R "$1"
(cd "orientation-$SLURM_JOB_ID";sha256sum *.tsv > approved)
