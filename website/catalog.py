"""Build public inventories from versioned metadata, excluding local installations."""

import csv
from html import escape
from io import StringIO
import json
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "website/data/sources"
STUDY_DOI = "10.5281/zenodo.10462496"
PANEL_DOI = "10.5281/zenodo.24292610"
ANNOTATION_DOI = "10.5281/zenodo.14238575"
MARKER_DOI = "10.5281/zenodo.10467174"


def read_table(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def studies():
    rows = []
    for item in read_table(SOURCES / "grch37-gwas.csv", ";"):
        parts = re.search(r"(?<![A-Z])(?:EUR|EAS|SAS)(?![A-Z])|European", item["source"])
        ancestry = parts[0].replace("European", "EUR") if parts else ""
        rows.append(dict(study=item["id"], trait=item["trait"], ancestry=ancestry,
                         samples=int(item["n"]), cases=int(item["ncase"]), controls=int(item["ncontrol"]),
                         effective_n=float(item["neff"].replace(",", ".")), sex=item["gender"], build="GRCh37",
                         status="Available", reference=item["reference"], provenance=STUDY_DOI))
    return rows


def references():
    rows = [dict(resource="NYGC 30× Phase 3 PLINK panel", build="GRCh38", ancestry=item["ancestry"],
                 samples=int(item["samples"]), markers=int(item["markers"]),
                 status="Available", provenance=PANEL_DOI)
            for item in read_table(SOURCES / "grch38-nygc.tsv", "\t")]
    grch37_panels = {"AFR": 14141774, "AMR": 14141885, "EAS": 14141523,
                    "EUR": 14141438, "SAS": 14141597}
    for ancestry, record in grch37_panels.items():
        rows.append(dict(resource="1000 Genomes Phase 3 PLINK panel", build="GRCh37", ancestry=ancestry,
                         samples=None, markers=None, status="Registered",
                         provenance=f"10.5281/zenodo.{record}"))
    for ancestry in ("EUR", "EAS", "SAS"):
        rows.append(dict(resource="1000 Genomes filtered LD scores", build="GRCh37", ancestry=ancestry,
                         samples=None, markers=None, status="Available", provenance=MARKER_DOI))
    for item in read_table(ROOT / "inst/extdata/panukb-ldscores.tsv", "\t"):
        rows.append(dict(resource="Pan-UK Biobank LD scores (M_5_50)", build="", ancestry=item["ancestry"],
                         samples=None, markers=int(item["marker_count"]), status="Registered",
                         provenance="Package Pan-UKB score receipt"))
    return rows


def annotations():
    manifest = json.loads((SOURCES / "grch37-annotation-members.json").read_text(encoding="utf-8"))
    counts_file = SOURCES / "annotation-counts.csv"
    counts = {row["file"]: row for row in read_table(counts_file)} if counts_file.is_file() else {}
    rows = []
    for item in manifest:
        name = item["file"]
        build = re.search(r"GRCh(?:37|38)", name)
        measured = counts.get(name, {})
        rows.append(dict(resource=name, build=build[0] if build else "",
                         features=int(measured["features"]) if measured.get("features") else None,
                         memberships=int(measured["memberships"]) if measured.get("memberships") else None,
                         bytes=item["bytes"], status="Available in archive", provenance=ANNOTATION_DOI))
    rows.extend([
        dict(resource="GTEx v7 significant cis-eQTL tables", build="GRCh37", features=None, memberships=None,
             bytes=None, status="Upstream resource", provenance="GTEx v7 release"),
        dict(resource="GTEx v8 significant cis-eQTL tables", build="GRCh38", features=None, memberships=None,
             bytes=None, status="Upstream resource", provenance="GTEx v8 release"),
    ])
    return rows


def catalogues():
    return {
        "studies": ("Published GWAS studies", studies()),
        "references": ("Reference panels and LD resources", references()),
        "annotations": ("Biological annotation resources", annotations()),
    }


LABELS = {
    "study": "Study ID", "effective_n": "Effective N", "samples": "Sample size",
    "reference": "Study reference", "bytes": "File bytes",
}


def render_catalogues(data):
    sections = []
    for slug, (title, rows) in data.items():
        payload = json.dumps(rows, ensure_ascii=False).replace("<", "\\u003c")
        fields = list(rows[0])
        labels = [LABELS.get(field, field.replace("_", " ").capitalize()) for field in fields]
        heads = "".join(f'<th scope="col"><button type="button" data-sort="{field}">{escape(label)}</button></th>'
                        for field, label in zip(fields, labels))
        sections.append(f'''<section class="catalogue" id="{slug}" aria-labelledby="{slug}-title">
<h2 id="{slug}-title">{escape(title)}</h2>
<p><a href="inventory-{slug}.csv" download>Download {escape(title.lower())} as CSV</a></p>
<div class="catalogue-controls" hidden>
  <label for="{slug}-query">Search {escape(title.lower())}</label>
  <input id="{slug}-query" type="search" autocomplete="off">
  <div class="pager"><button type="button" data-previous>Previous</button>
  <button type="button" data-next>Next</button></div>
  <p role="status"></p>
</div>
<div class="table-scroll" tabindex="0" role="region" aria-label="{escape(title)}" hidden>
  <table><thead><tr>{heads}</tr></thead><tbody></tbody></table>
</div>
<script type="application/json">{payload}</script>
</section>''')
    return "\n".join(sections) + '\n<script src="../website/inventory.js" defer></script>'


def csv_outputs(data):
    exports = {}
    for slug, (_, rows) in data.items():
        stream = StringIO(newline="")
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: "'" + value if isinstance(value, str) and value.startswith(("=", "+", "-", "@"))
                             else value for key, value in row.items()})
        exports[f"guide/inventory-{slug}.csv"] = stream.getvalue()
    return exports
