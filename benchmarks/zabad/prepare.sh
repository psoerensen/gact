#!/bin/bash
set -euo pipefail
umask 077
: "${w:?private workspace}" "${drivers:?pinned driver directory}" "${db:?read-only GRCh38 database}" "${g:?GWAS research workspace}"
cd "$w"
exec 9>prepare.lock
flock -n 9
for name in "$@"; do
  [[ "$name" =~ ^(EUR|AFR|CSA|AMR|EAS|MID|EUR_18m_variants)$ ]]
  sha256sum -c "manifests/$name.tar.gz.sha256"
done
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH="$w/adapter"
"${python:-python3}" -B "$drivers/prepare.py" "$@"
