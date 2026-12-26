#!/bin/bash
#SBATCH --account=gactcore
#SBATCH --partition=short
#SBATCH --qos=qos1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --output=logs/%x-%j.log
# Use only on the fresh replication workspace after verification.
set -euo pipefail
umask 077
[[ $(pwd -P) =~ ^/faststorage/project/gactcore/replication-v1[.][[:alnum:]]+$ ]]
[[ $1 =~ ^[0-9]+$ && $2 =~ ^[0-9]+$ ]]
[[ -f verify-$1/complete && ! -e sealed.sha256 ]]
sha256sum -c "freeze-$1.sha256"
sha256sum -c criteria.sha256
(cd "verify-$1";sha256sum -c approved)
(cd "orientation-$2";sha256sum -c approved)
python3 - "$1" "$2" <<'PY'
import csv
from pathlib import Path
import sys
def read(path):
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    d = {x["accession"]:x for x in rows}
    assert len(d)==len(rows)==9
    return d
sources = read("sources.tsv")
pairs = read("pairs.tsv")
qc = read("verify-"+sys.argv[1]+"/qc.tsv")
orient = read("orientation-"+sys.argv[2]+"/orientation.tsv")
assert sources.keys()==pairs.keys()==qc.keys()==orient.keys()
for a,r in qc.items():
    o = orient[a]
    assert r["input_md5"]==sources[a]["input_md5"] and o["finite"]==r["finite"]
    assert int(o["mismatches"])==0 and 0<int(o["usable1"])<=int(r["k1"])
    assert 0<int(o["usable22"])<=int(r["k22"])
    assert r["review"] in ("TRUE","FALSE")
    assert Path("collection/download",sources[a]["filename"]).is_file()
PY
sha256sum "freeze-$1.sha256" "orientation-$2/approved" "verify-$1/approved" \
  collection/download/*.gz orientation*.R orientation*.sbatch seal.sbatch \
  pairs.tsv protocol.md sources.tsv > "seal-$SLURM_JOB_ID.tmp"
# No directory traversal through marker links. Only local regular files.
find collection/gstat collection/recipes collection/reviewed collection/download \
  "verify-$1" "orientation-$2" -type f -exec chmod 400 {} +
chmod 400 collection/GAlist_replication.rds "freeze-$1.sha256" criteria.sha256 \
  pairs.tsv protocol.md sources.tsv "seal-$SLURM_JOB_ID.tmp"
mv -T "seal-$SLURM_JOB_ID.tmp" sealed.sha256
sha256sum sealed.sha256
