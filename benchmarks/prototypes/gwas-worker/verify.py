"""Verify staged gzip output, optionally against a stored study."""

import csv
import gzip
import json
import math
import sys
from itertools import zip_longest
from pathlib import Path


CANONICAL = ["marker", "pos", "ea", "nea", "b", "seb", "p", "rsids", "eaf"]
NUMERIC = {
    "chr", "position", "N_sample_size", "effect_size", "effect_se", "pvalue",
    "pos", "b", "seb", "p", "eaf",
}


def rows(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        yield from csv.reader(stream)


def verify(task, reference=None, reference_qc=None):
    output = task / "study.txt.gz"
    qc = json.loads((task / "study.qc.json").read_text())
    _, source_header, _ = (task / "recipe.tsv").read_text().splitlines()
    header = source_header.split("\t") + CANONICAL
    final = qc["n_final"]
    if not (0 < final <= qc["n_mapped"] <= qc["n_input"] and
            qc["n_input"] == final + qc["n_dropped"] and
            0 <= qc["n_flipped"] <= final and
            qc["n_dropped"] == sum(qc["dropped_by_reason"].values())):
        raise ValueError("QC counters do not reconcile")
    if reference is None:
        with gzip.open(output, "rb") as stream:
            if stream.readline().decode().rstrip("\r\n").split(",") != header:
                raise ValueError("Unexpected staged output header")
            count = sum(1 for _ in stream)
    else:
        if qc != json.loads(reference_qc.read_text()):
            raise ValueError("QC differs from the stored reference")
        expected, actual = rows(reference), rows(output)
        if next(expected) != header or next(actual) != header:
            raise ValueError("Headers differ")
        numeric = [field in NUMERIC for field in header]
        count = 0
        for count, (old, new) in enumerate(zip_longest(expected, actual), 1):
            if old is None or new is None or len(old) != len(header) or len(new) != len(header):
                raise ValueError(f"Row count or width differs at row {count}")
            if old == new:
                continue
            for i, (left, right) in enumerate(zip(old, new)):
                if left == right:
                    continue
                if numeric[i] and left and right and math.isclose(
                    float(left), float(right), rel_tol=1e-14
                ):
                    continue
                raise ValueError(f"{header[i]} differs at row {count}")
    if count != final:
        raise ValueError(f"Found {count} rows, QC reports {final}")
    print(f"Verified {count:,} rows across {len(header)} columns"
          + (" against stored R output and QC." if reference else " with reconciled QC."))


if __name__ == "__main__":
    verify(*(Path(arg) for arg in sys.argv[1:]))
