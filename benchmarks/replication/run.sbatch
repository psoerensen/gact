#!/bin/bash
#SBATCH --account=gactcore
#SBATCH --partition=short
#SBATCH --qos=qos1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.log
set -eo pipefail
umask 077
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate rmops
set -u
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/faststorage/project/gactcore
export db=$base/hsa.grch38.0.0.1.release/hsa.GRCh38.0.0.1
t=/faststorage/project/genesuite/benchmark/gminer-t2.cfKjmpZL
export R_LIBS_USER="$base/gwas-research-v1/lib:$t/rlib"
export LD_LIBRARY_PATH="$t/sdk/lib:$CONDA_PREFIX/lib"
[[ $PWD == "$base"/replication-v1.* && ! -L $PWD ]]
case "$1" in
audit)
 python audit.py
 curl -fsSL --retry 5 --retry-all-errors -o meta.tsv https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-download-studies-v1.0.3.1.tsv
 curl -fsSL --retry 5 --retry-all-errors -o unpub.tsv https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-unpublished-studies-v1.0.3.1.tsv
 sha256sum meta.tsv unpub.tsv ;;
verify)
 export T2=/faststorage/project/genesuite/benchmark/cardio26.7QMoX4Dm
 export LD_LIBRARY_PATH="$T2/sdk/lib:$LD_LIBRARY_PATH"
 Rscript -e 'invisible(parse("verify.R"));invisible(parse("study.R"))'
 Rscript study.R inventory
 (cd "$T2"; sha256sum -c - <<'HASHES'
f7caba3e71efd1d99571d2f82404a31b8eb04bf6ad78052059cf93752023ccbb  frozen25/data.rds
50a1686539346a136820f4848d69f6b50ff92107a680d5baf28251d315b78304  correlate-14498611
3ccbea192e89ecc290ab64d13d4587a552f9cdc1b48957e99dfeb757811b6151  sdk/lib/libgcorr.so
HASHES
 )
 for chr in 1 22; do
   (cd "$T2/compact$chr/finite"; sha256sum -c complete)
 done
 Rscript verify.R
 (cd "verify-$SLURM_JOB_ID"; sha256sum *.tsv *.csv > approved)
 if [[ -e verify-$SLURM_JOB_ID/complete ]]; then
   sha256sum criteria.sha256 sources.tsv *.R run.sbatch audit.py \
     collection/recipes/*.json collection/reviewed/*/*.{json,tsv} collection/GAlist_replication.rds \
     collection/gstat/{GWAS*,matrix/*} verify-$SLURM_JOB_ID/approved > freeze-$SLURM_JOB_ID.sha256
 fi ;;
scan|init|import)
 Rscript -e 'invisible(parse("study.R"))'
 Rscript study.R "$@" ;;
*) exit 2 ;;
esac
