"""Run from any directory. Default recomputes every published table."""

from pathlib import Path
import argparse
import csv
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from experiments.strips import analyse, local_rows
from experiments.checks import local_lemmas, ring, walls, trace_counts


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--independent",
        action="store_true",
        help="also run a four-row filter with direct source transport",
    )
    p.add_argument("--out", type=Path, default=ROOT / "build" / "02")
    p.add_argument(
        "--generate", action="store_true", help="generate a fresh data directory without comparing"
    )
    args = p.parse_args()
    data = HERE / "data"
    dest = args.out.resolve()
    if not args.generate and data.resolve() == dest:
        raise SystemExit("Use a separate comparison directory")
    dest.mkdir(parents=True, exist_ok=True)

    def emit(name, info):
        path = dest / name
        if name.endswith(".json"):
            path.write_text(json.dumps(info, indent=2) + "\n", encoding="ascii")
        else:
            with path.open("w", encoding="ascii", newline="") as f:
                csv.writer(f, lineterminator="\n").writerows(info)
        if not args.generate:
            assert path.read_text() == (data / name).read_text(), name

    triples = local_rows(False)
    assert len(triples) == 446
    if args.independent:
        quads = local_rows(True)
        assert len(quads) == 1334
    reports = []
    edge_table = [("p", "from", "to")]
    counts = {}
    for p in range(1, 13):
        info, ed = analyse(p, triples)
        if args.independent:
            other, independent = analyse(p, quads)
            assert ed == independent and info["components"] == other["components"]
            assert other["all_vertices"] == info["all_vertices"]
            if p == 12:
                assert other["pruning"][0] == 550710
        c = trace_counts(ed, 120)
        counts[p] = c
        if p in (4, 8):
            v = info["components"][-1]["lengths"]
            assert [i for i in range(1, 121) if c[i]] == v["below"] + list(range(v["tail"], 121))
        reports.append(info)
        edge_table.extend((p, a, b) for a, b in ed)
        print("p =", p, "  exact graph:", info["vertices"], "vertices,", len(ed), "edges")
    emit("graphs.json", reports)
    emit("edges.csv", edge_table)
    emit(
        "counts.csv",
        [["n"] + [f"p{p}" for p in counts]]
        + [[n] + [counts[p][n] for p in counts] for n in range(3, 121)],
    )
    emit("local.json", local_lemmas())
    emit(
        "rings.csv",
        [["n", "fixed", "basin"] + [f"p{p}" for p in counts]]
        + [ring(n, counts) for n in range(3, 20)],
    )
    emit(
        "walls.csv",
        [["n", "rule", "wall", "states", "fixed", "maximum", "witness"]]
        + [r for n in range(2, 23) for r in walls(n)],
    )
    print("Generated." if args.generate else "All six files match the supplied data.")


if __name__ == "__main__":
    main()
