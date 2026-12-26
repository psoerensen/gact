#!/bin/bash
# Run in a private working directory, distinct from the installed data.
set -euo pipefail
umask 077
ulimit -c 0
: "${w:?private workspace}" "${drivers:?pinned driver directory}"
cd "$w"
mkdir -p archives raw manifests
case "${1:-}" in
  small|large) mode=$1 ;;
  *) exit 2 ;;
esac
exec 9>"$mode.lock"
flock -n 9
if [[ ! -s manifests/zenodo.json ]]; then
  curl -fsSL --retry 3 https://zenodo.org/api/records/14614207 -o "manifests/$mode.tmp"
  mv "manifests/$mode.tmp" manifests/zenodo.json
fi
python3 - "$drivers/sources.tsv" <<'PY'
import json,sys
r=json.load(open("manifests/zenodo.json"))
if r["metadata"]["license"]["id"]!="cc-by-4.0":
    raise ValueError("review licensing")
files={f'{x["key"]}\t{x["size"]}\t{x["checksum"][4:]}\t{x["links"]["self"]}' for x in r["files"]}
if len(files)!=7 or files!=set(open(sys.argv[1]).read().splitlines()):
    raise ValueError("source inventory changed")
PY
while read -r name size md5 url; do
  [[ "$name" =~ ^(EUR|AFR|CSA|AMR|EAS|MID|EUR_18m_variants)\.tar\.gz$ ]]
  if [[ "$name" == EUR_18m_variants.tar.gz ]]; then
    [[ "$mode" == large ]] || continue
  else
    [[ "$mode" == small ]] || continue
  fi
  file="archives/$name"
  if [[ ! -f $file ]]; then
    if [[ "$mode" == large ]]; then
      python3 "$drivers/range.py" "$url" "$file.part" "$size"
    else
      curl -fLsS --retry 4 --connect-timeout 30 -C - "$url" -o "$file.part"
    fi
    [[ $(stat -c %s "$file.part") == "$size" ]]
    echo "$md5  $file.part" | md5sum -c -
    mv "$file.part" "$file"
    chmod 400 "$file"
  fi
  echo "$md5  $file" | md5sum -c -
  if [[ ! -s manifests/$name.sha256 ]]; then
    tar -tzf "$file" > "manifests/$name.list"
    python3 - "$file" <<'PY'
import sys,tarfile,pathlib
with tarfile.open(sys.argv[1],"r|gz") as t:
    for f in t:
        p=pathlib.PurePosixPath(f.name)
        if p.is_absolute() or ".." in p.parts or not(f.isdir() or f.isfile()):
            raise ValueError(f.name)
PY
    mkdir -p "raw/${name%.tar.gz}"
    tar -xzf "$file" --no-same-owner --no-same-permissions -C "raw/${name%.tar.gz}"
    sha256sum "$file" > "manifests/$name.sha256.tmp"
    mv "manifests/$name.sha256.tmp" "manifests/$name.sha256"
  fi
done < "$drivers/sources.tsv"
