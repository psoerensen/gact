"""Re-run the maintained gminer layout experiment unchanged on a bounded fixture."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    exe, root = args.executable.resolve(), args.output.resolve()
    root.mkdir(parents=True)
    measurements = []

    def run(label, *command):
        result = subprocess.run([exe, *map(str, command)], capture_output=True,
                                text=True, timeout=120)
        (root / f"{label}.log").write_text(result.stdout + result.stderr)
        if result.returncode:
            raise RuntimeError(f"{label} failed: {result.stderr}")
        return list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))[0]

    configs = [("column", "f64"), ("group", "f64"), ("tile", "f64"),
               ("tile", "z64"), ("tile", "f32"), ("tile", "f16"), ("tile", "i16")]
    for layout, precision in configs:
        label = f"{layout}-{precision}"
        directory = root / label
        generation = run(label + "-generate", "generate", directory, 8192, 32,
                         layout, precision, 8, 256)
        verification = run(label + "-verify", "verify", directory)
        size = sum(path.stat().st_size for path in directory.rglob("*") if path.is_file())
        for selected in (4, 24):
            for strategy in ("reopen", "persistent"):
                samples = [run(f"{label}-{selected}-{strategy}-{repeat}", "read",
                               directory, strategy, 128, selected, 32, 1, 1, 1, "scatter")
                           for repeat in range(3)]
                checksums = [float(row["checksum"]) for row in samples]
                assert max(checksums) == min(checksums)
                ordered = sorted(samples, key=lambda row: float(row["seconds"]))
                measurements.append(dict(layout=layout, precision=precision,
                    traits=selected, strategy=strategy, disk_bytes=size,
                    construction_seconds=generation["seconds"],
                    **{**verification, **ordered[1]}))
        if precision in ("f64", "z64"):
            assert float(verification["max_b_error"]) == 0
    fields = sorted(set().union(*(row.keys() for row in measurements)))
    with (root / "layout-comparison.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(measurements)
    (root / "identity.json").write_text(json.dumps(dict(
        executable=str(exe), sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
        fixture="Existing gminer integer-hash-v1, 8192 markers x 32 traits, masks and integer N",
        queries="32 scattered 128-row requests; 4 or 24 traits; 3 repetitions; one worker",
        reference="Existing experiments/infrastructure/bench.cpp and storage.hpp, compiled unchanged",
        memory="Native process peak RSS; includes source validation and index objects",
        timing="Native steady-clock seconds; warm OS cache; no cache flush"), indent=2))
    print(f"PASS inherited layout/precision experiment: {root}")


if __name__ == "__main__":
    main()
