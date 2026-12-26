"""Summarise measured stage intervals, biological panels and conditional estimates."""
import csv
from datetime import datetime
from pathlib import Path
from statistics import median
import sys

reports = Path("reports")
n = int(sys.argv[1])
if n not in (25, 100):
    raise ValueError("Choose 25 or 100")


def read(name):
    with (reports / (name + ".tsv")).open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(name, rows):
    with (reports / (name + str(n) + ".tsv")).open("w", newline="") as stream:
        out = csv.DictWriter(stream, list(rows[0]), delimiter="\t")
        out.writeheader()
        out.writerows(rows)


catalog = read("catalogue" + str(n))
assert len(catalog) == n
events = {}
for path in sorted(reports.glob("events-*.txt"), key=lambda f: f.stat().st_mtime):
    for line in path.read_text().splitlines():
        date, label, name, size = line.split()
        t = datetime.strptime(date, "%Y-%m-%dT%H:%M:%S.%f")
        if label == "fetch":
            events[name] = dict(start=t, stamps=[])
        elif name in events and label == "verified":
            events[name].update(verified=t, size=size)
        elif name in events and "verified" in events[name]:
            events[name]["stamps"].append(t)
metrics = []
for r in catalog:
    e = events[r["filename"]]
    a, b = e["stamps"][:2]
    metrics.append(dict(accession=r["accession"], source_bytes=int(e["size"]),
                        fetch_verify_s=(e["verified"]-e["start"]).total_seconds(),
                        stage_s=(b-a).total_seconds()))
write("timing", metrics)
panels = {
    "single_ldl": ["biomarkers-30780"],
    "lipids": ["biomarkers-" + k for k in ("30780", "30760", "30870", "30690")],
    "cardiorenal": ["icd10-I25", "icd10-E11", "icd10-N18"],
    "blood_pressure": ["continuous-4080", "continuous-4079"],
}
if n == 100:
    panels["replication_candidate"] = ["phecode-332"]
    panels["inflammation"] = ["icd10-K50", "icd10-K51", "icd10-M06", "icd10-L40"]
members = []
for panel, traits in panels.items():
    for trait in traits:
        r, = [r for r in catalog if r["phenotype"] == trait]
        members.append(dict(panel=panel, matrix="collection/gstat/matrix",
                            study_id=r["study_id"], accession=r["accession"],
                            overlap=r["overlap"], review=r["review"]))
if n == 100:
    members.append(dict(panel="replication_candidate", matrix="recovered9-10",
                        study_id="GWAS10", accession="GCST009324",
                        overlap="verify_independence", review="TRUE"))
write("panels", members)
estimates = []
for k in (500, 1000, len(read("GWASAll"))):
    estimates.append(dict(studies=k, z_bytes=11968809*8*k,
                          source_bytes_at_mean=int(k*sum(r["source_bytes"] for r in metrics)/n),
                          worker_hours_at_mean=k*sum(r["stage_s"] + r["fetch_verify_s"]
                                                      for r in metrics)/n/3600))
write("estimates", estimates)
for field in ("source_bytes", "fetch_verify_s", "stage_s"):
    print(field, median(r[field] for r in metrics))
