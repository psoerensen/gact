#!/bin/bash
set -euo pipefail
umask 077
out="$w/runs/$SLURM_JOB_ID"
mkdir "$out"
cd "$out"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export R_LIBS_USER="$g/lib:$sdk/../rlib" LD_LIBRARY_PATH="$sdk/lib:$renv/lib"
exec 9<"$g/writer.lock"
flock -s -w 30 9
z="$g/collection/gstat/matrix/z.f64.bin"
echo "348264483107e7adf10c7c285a7c913901ff1c14117fffa9b79e3c0b7ff97337  $z" | sha256sum -c -
head -c 2393761800 "$z" | sha256sum | grep '^9eebec86c40dbf72a7a05c7c7f62bb1e2873f8e6d428c395aa504753cdf8e5a0 '
"$renv/bin/Rscript" --vanilla "$drivers/validate.R" > reader.log
flock -u 9
sha256sum reader.log *.f64 > verified
