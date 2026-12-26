"""Freeze nested EUR candidates from the prepared Pan-UKB recipes."""
import csv
import json
import os
from pathlib import Path

source = Path(os.environ["db"]) / "recipes"
out = Path("reports/legacy")
out.mkdir(parents=True, exist_ok=True)
seeds = ("30780 30760 30870 30690 30740 30750 30710 30700 30620 30000 "
         "30010 30020 30080 4080 4079 21001 50 I25 I48 I63 E11 F32 G43 N18 C18").split()
priority = [("icd10" if s[0].isalpha() else "biomarkers" if s.startswith(("306","307","308"))
             else "continuous") + "-" + s + "-both_sexes" +
            ("" if s[0].isalpha() else "-irnt") + ".tsv.bgz" for s in seeds]


priority += ["phecode-332-both_sexes.tsv.bgz"]
priority += ["icd10-" + code + "-both_sexes.tsv.bgz" for code in
             ("I20 I21 I50 I26 I35 I71 I80 G45 G47 F41 E03 E78 K76 K74 N17 "
              "J45 J44 M06 K50 K51 L40 M10 M17 M81 C34 C43 C67 C44 H40").split()]


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def rank(row):
    name = row["filename"]
    return (priority.index(name) if name in priority else len(priority),
            name.startswith("continuous-3077-"),
            not name.startswith(("biomarkers-", "continuous-30")),
            -float(row["neff_design"]), name)


with (source / "recipes.tsv").open() as stream:
    rows = list(csv.DictReader(stream, delimiter="\t"))
for ancestry in sorted(set(r["ancestry"] for r in rows)):
    write(Path("reports") / (ancestry + ".tsv"), [r for r in rows if r["ancestry"] == ancestry])
eligible = []
for r in rows:
    if r["source"] != "Pan-UK Biobank original EUR" or r["gender"] != "both":
        continue
    n = int(float(r["study_n_total"]))
    if n < 50000:
        continue
    if r["type"] == "binary":
        a, b = (int(float(r["study_n_" + k])) for k in ("case", "control"))
        if min(a, b) < 1000 or a + b != n:
            continue
        n = 4 * a * b / n
    elif r["type"] != "quantitative":
        continue
    eligible.append(dict(r, neff_design=round(n, 2), overlap="UKB_shared_possible",
                         joint="review", phenotype=r["filename"].split("-both_sexes")[0]))
ordered = []
seen = set()
for r in sorted(eligible, key=rank):
    if r["input_md5"] not in seen:
        ordered.append(r)
        seen.add(r["input_md5"])
assert [r["filename"] for r in ordered[:25]] == priority[:25]
assert len(ordered) >= 1000
for size in (25, 100, 500, 1000, "All"):
    write(Path("reports/GWAS%s.tsv" % size), ordered if size == "All" else ordered[:size])
selected = ordered[:100]
for r in selected:
    path = source / r["recipe_file"]
    data = json.loads(path.read_text())
    assert data["verified"] and data["ancestry"] == "EUR" and data["build"] == "GRCh37"
    for key in ("accession", "input_md5", "input_url", "trait", "filename", "type"):
        assert data[key] == r[key]
    (out / path.name).write_bytes(path.read_bytes())
write(out / "recipes.tsv", [{k: r[k] for k in rows[0]} for r in selected])
print(len(rows), len(ordered), "eligible by metadata")
