#!/bin/bash
set -euo pipefail
umask 077
cd "${w:?}"
: "${drivers:?}" "${sdk:?}" "${controls:?}" "${python:?}" "${compiler:?}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export LD_LIBRARY_PATH="$sdk/lib:$(dirname "$compiler")/../lib"
out="$w/runs/$SLURM_JOB_ID"
mkdir "$out"
cd "$out"
echo "2ffb455056bbe3dfe2c4e2f482eeFA98371F9B8B83869DD7CBC9991357585AF5  $header/packed_ld.hpp" | sha256sum -c -
sha256sum "$drivers"/* "$controls/joint" "$controls/../score_likelihood.py" > inputs.sha256
"$compiler" -std=c++17 -O3 -I"$header" -I"$sdk/include" "$drivers/kernel.cpp" -L"$sdk/lib" -lgmat -lgbits -o kernel
"$compiler" -std=c++17 -O3 -I"$sdk/include" "$drivers/covariance.cpp" -L"$sdk/lib" -lgcorr -lgsolve -lgmat -o covariance
for c in 22 1; do
  (cd "$regions/$c"; sha256sum --quiet -c approved)
done
if [[ ${ADAPTIVE_ONLY:-0} == 1 ]]; then
  export R_LIBS_USER="${profile_sdk:?}/../rlib" LD_LIBRARY_PATH="$profile_sdk/lib:$renv/lib"
fi
/usr/bin/time -v "$python" -B "$drivers/compare.py" > evidence.jsonl
sha256sum evidence.jsonl kernel covariance inputs.sha256 > verified
chmod 400 evidence.jsonl verified inputs.sha256
