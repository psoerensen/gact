"""Summarize measured tables without promoting zero-resolution timings."""
import argparse
import csv
from pathlib import Path


def load(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("annotation_results", type=Path)
    parser.add_argument("layout_results", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    annotation = load(args.annotation_results / "comparison.csv")
    layout = load(args.layout_results / "layout-comparison.csv")
    for row in layout:
        row["useful_mib_per_second"] = str(float(row["useful_bytes"]) / 2**20 / float(row["seconds"]))
    with (args.output / "layout-throughput.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(layout[0]))
        writer.writeheader()
        writer.writerows(layout)
    for name in sorted({row["collection"] for row in annotation}):
        sizes = {row["layout"]: int(row["payload_bytes"]) for row in annotation
                 if row["collection"] == name and row["operation"] == "full-construction"}
        print(name, "sparse/adaptive/packed bytes",
              sizes["sparse"], sizes["adaptive"], sizes["packed"])
    print("Maximum operator absolute error",
          max(float(row["max_abs_error"]) for row in annotation if row["max_abs_error"] != "NA"))
    print("Process peak MiB", max(int(row["process_peak_bytes"]) for row in annotation) / 2**20)
    print("Zero-resolution product timings",
          sum(row["seconds"] == "0" for row in annotation if row["operation"].startswith("selected")))
    for row in layout:
        if row["strategy"] == "persistent" and row["precision"] in ("f64", "z64"):
            print("Layout", row["layout"], row["precision"], row["traits"],
                  "seconds", row["seconds"], "useful MiB/s", row["useful_mib_per_second"])


if __name__ == "__main__":
    main()
