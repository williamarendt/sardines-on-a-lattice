"""Recompute Paper I results under build/ and compare with the bundled data."""

import argparse
import csv
import json
import sys
import tempfile
from pathlib import Path

from sardines import catalogue, rule3240

ROOT = Path(__file__).resolve().parent
PAPER = ROOT / "papers" / "01"
sys.path.insert(0, str(PAPER))
from experiments import (  # noqa: E402
    backgrounds,
    core,
    erasures,
    growth,
    line_checks,
    local_checks,
    periods,
    structure,
    witnesses,
)


def write(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def build(work, full):
    catalogue.export(work / "catalogues")
    out = work / "papers" / "01" / "data"
    out.mkdir(parents=True, exist_ok=True)
    print("Verifying finite witnesses and front dynamics...", flush=True)
    write(out / "plane.json", rule3240.verify())
    write(out / "witnesses.json", witnesses.run())
    write(out / "local_checks.json", local_checks.verify())
    print("Checking periodic words and perfect codes...", flush=True)
    structure.verify_and_export(out)
    write(out / "erasures.json", erasures.run())
    line, wit = line_checks.verify()
    write(out / "rings.json", line)
    write(out / "period_witnesses.json", wit)
    if full:
        print("Enumerating strip and core graphs through width 20...", flush=True)
        strips = [structure.enumerate_strip(n) for n in range(5, 21)]
        write(out / "strip_cycles.json", strips)
        with (out / "strips.csv").open("w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(
                file,
                fieldnames=[
                    "width",
                    "states",
                    "maximum_transient",
                    "maximum_period",
                    "fixed_points",
                    "number_of_cycles",
                    "cyclic_states",
                    "longest_cycle_minimal_relative_period",
                    "longest_cycle_translation_columns",
                ],
                extrasaction="ignore",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(strips)
        write(out / "cores.json", core.run())
        print("Pruning period graphs for 2, 5 and 6...", flush=True)
        write(out / "period_exclusions.json", periods.exclude())
        print("Testing 41 perturbations and nine finite samples...", flush=True)
        write(out / "perturbations.json", backgrounds.survey())
        write(out / "random_tori.json", witnesses.random_tori())
        print("Growing a single hole through step 1024...", flush=True)
        write(out / "growth_check.json", growth.run(out / "growth.csv"))


def compare(work, full):
    files = {f.relative_to(work) for f in work.rglob("*") if f.is_file()}
    if full:
        expected = {
            f.relative_to(ROOT)
            for d in (ROOT / "catalogues", PAPER / "data")
            for f in d.glob("*")
            if f.suffix in (".json", ".csv")
        }
        if files != expected:
            raise RuntimeError(f"File list differs: {files ^ expected}")
    for rel in sorted(files):
        new = (work / rel).read_text(encoding="utf-8")
        old = (ROOT / rel).read_text(encoding="utf-8")
        same = (
            (json.loads(new) == json.loads(old))
            if rel.suffix == ".json"
            else (new == old)
        )
        if not same:
            raise RuntimeError(f"Mismatch in {rel}. Inspect {work}.")
    print(f"PASS. Matched {len(files)} files.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="Include the large window graphs and all long runs.",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run Python without -O. Certificate checks use assertions.")
    (ROOT / "build").mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="check-", dir=ROOT / "build"))
    print("Reconstruction folder", work, flush=True)
    build(work, args.full)
    compare(work, args.full)


if __name__ == "__main__":
    main()
