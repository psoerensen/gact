#!/bin/bash
set -eo pipefail

phase=$1
work=$(realpath "$2")
root=/faststorage/project/gactcore
batch="$root/panukb-grch38-ingest.uzYcGV"
format="$root/final-hg38-format-review.uAiGL1"
target="$root/hsa.0.0.2"
marker="$target/marker"

cd "$work"
setup_r() {
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate rmops
  export R_LIBS="$format/gzip-library:$format/library:$root/reference/nygc-grch38-validation.F6Ri7c/library"
  export R_DATATABLE_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
}

case "$phase" in
  prepare)
    setup_r
    sha256sum -c "$batch/protected-before.sha256"
    sha256sum "$target/GAlist_hsa.0.0.2.rds" "$target/gstat/GWAS_information.csv" > target-before.sha256
    Rscript --vanilla prepare.R "$work" "$batch" "$format" pending
    g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror worker.cpp -lz -o worker
    /usr/bin/time -f '%e\t%M' -o index.time ./worker index "$marker/markers.txt.gz" "$marker/cpra.txt.gz" markers.index
    Rscript --vanilla synthetic.R "$work/worker"
    ;;
  archive)
    setup_r
    mkdir -p archive
    Rscript --vanilla prepare.R "$work/archive" "$batch" "$format" archived
    ;;
  run|compare)
    tag=$(printf '%02d' "$SLURM_ARRAY_TASK_ID")
    task="$work/tasks/$tag"
    if [[ "$phase" == compare ]]; then task="$work/archive/tasks/$tag"; fi
    md5sum --check "$task/input.md5"
    IFS= read -r source_file < "$task/source"
    /usr/bin/time -f '%e\t%M' -o "$task/native.time" ./worker process markers.index "$task/recipe.tsv" "$source_file" "$task/study.part.gz" > "$task/qc.part.json"
    mv -- "$task/study.part.gz" "$task/study.txt.gz"
    mv -- "$task/qc.part.json" "$task/study.qc.json"
    sha256sum "$task/study.txt.gz" "$task/study.qc.json" > "$task/output.sha256"
    if [[ "$phase" == compare ]]; then
      IFS= read -r id < "$task/study-id"
      [[ "$id" =~ ^GWAS[0-9]+$ ]]
      python3 verify.py "$task" "$target/gstat/$id.txt.gz" "$target/gstat/$id.qc.json"
    else
      python3 verify.py "$task"
    fi
    touch "$task/verified"
    ;;
  summary)
    setup_r
    sha256sum -c "$batch/protected-before.sha256"
    sha256sum -c target-before.sha256
    Rscript --vanilla summarize.R "$work"
    ;;
  *) exit 2 ;;
esac
