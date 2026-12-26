"""Describe cohort reuse and calibration checks without fitting a model."""
import csv
from pathlib import Path
import sys

n = int(sys.argv[1])
if n not in (25, 100):
    raise ValueError("Choose 25 or 100")
root = Path("reports")
with (root / ("catalogue%d.tsv" % n)).open() as stream:
    studies = list(csv.DictReader(stream, delimiter="\t"))
if len(studies) != n or len({s["accession"] for s in studies}) != n:
    raise ValueError("Incomplete or ambiguous catalogue")

# ICD-10 blocks describe related outcomes. Membership does not imply identical cases.
blocks = {
    "I20-I25": "I20 I21 I25", "I60-I69": "I63", "I30-I52": "I35 I48 I50",
    "K50-K52": "K50 K51", "K70-K77": "K74 K76", "N17-N19": "N17 N18",
    "C43-C44": "C43 C44", "J40-J47": "J44 J45",
}
block = {code: name for name, codes in blocks.items() for code in codes.split()}
# Accession-level crosswalk for the canonical UKB anthropometry studies.
same_field = {"continuous-50": "GCST90474621", "continuous-21001": "GCST90474606"}
out = []
for r in studies:
    trait = r["phenotype"]
    key = trait.split("-", 1)[1]
    flags = []
    if r["review"] == "TRUE":
        flags.append("technical_review")
    if float(r["coverage"]) < .7:
        flags.append("coverage_below_70pct")
    if float(r["median_chisq"]) > .91:
        flags.append("median_chisq_above_0.91")
    if float(r["sd"]) > 2:
        flags.append("sd_above_2")
    if r["type"] == "binary" and int(r["study_n_case"]) < 2000:
        flags.append("fewer_than_2000_cases")
    out.append(dict(study_id=r["study_id"], accession=r["accession"],
                    phenotype=trait, cohort="UK_Biobank", ancestry=r["ancestry"],
                    case_definition=key if r["type"] == "binary" else "",
                    icd10_block=block.get(key, "") if trait.startswith("icd10-") else "",
                    shared_controls="possible" if r["type"] == "binary" else "NA",
                    same_field_release=same_field.get(trait, ""),
                    external_candidate="GCST009324" if trait == "phecode-332" else "",
                    screening_flags="|".join(flags), joint="require_sampling_covariance",
                    replication="unverified"))
with (root / ("review%d.tsv" % n)).open("w", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(out[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(out)
print("Follow-up screens:", sum(bool(row["screening_flags"]) for row in out))
