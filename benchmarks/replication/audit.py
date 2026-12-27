"""Read all prepared JSONs before external selection."""
import csv, hashlib, json, os, re
from collections import Counter
from pathlib import Path

p = Path(os.environ["db"]) / "recipes"
index = p / "recipes.tsv"
rows = list(csv.DictReader(index.open(), delimiter="\t"))
counts = Counter()
digest = hashlib.sha256(index.read_bytes())
seen = set()
with open("screen.tsv","w") as out:
    for row in rows:
        name = row["recipe_file"]
        assert Path(name).name == name and name not in seen
        seen.add(name)
        raw = (p/name).read_bytes()
        digest.update(raw)
        x = json.loads(raw)
        for k in ("accession","filename","trait","build","ancestry","source","md5","url"):
            assert x[k] == row[("input_" if k in ("url","md5") else "")+k], (name,k)
        assert re.fullmatch("[0-9a-f]{32}",x["md5"])
        counts[x["source"]] += 1
        if "pan" not in x["source"].lower():
            print(x["accession"],x["trait"])
        print(name,x["source"],x["trait"],sep="\t",file=out)
print(len(rows),counts,digest.hexdigest())
assert len(rows) == 16119
