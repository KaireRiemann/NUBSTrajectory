"""Compare complete per-iteration times and independently computed errors."""

import csv
import math
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent / "results"
KEYS = ["s", "m", "mode", "samples", "stage", "repeats"]
PAIRS = [
    ("block", "direct"), ("minco", "direct"), ("separate", "direct"),
    ("block", "jets"), ("minco", "jets"), ("original", "jets"),
    ("direct", "joined_direct"), ("jets", "joined_jets"),
    ("joined_block", "joined_jets"), ("joined_minco", "joined_jets"),
    ("joined_minco", "joined_direct"),
]


def read(name):
    with (ROOT / name).open() as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with (ROOT / name).open("w") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def summarize(names):
    runs = [read(name) for name in names]
    if any(len(r) != 144 for r in runs):
        raise ValueError("Incomplete timing file")
    result = []
    for group in zip(*runs):
        row = {k: group[0][k] for k in KEYS}
        if any(x[k] != row[k] for x in group for k in KEYS):
            raise ValueError("Mismatched inputs")
        row["max_error"] = max(float(x["max_error"]) for x in group)
        for key in list(group[0])[len(KEYS) + 1:]:
            v = median(float(x[key]) for x in group)
            if not math.isfinite(v) or v <= 0:
                raise ValueError("Invalid timing")
            row[key] = v
        for a, b in PAIRS:
            row[a + "_over_" + b] = round(row[a] / row[b], 6)
        result.append(row)
    print(names[0])
    for a, b in PAIRS:
        rows = [r for r in result if r["stage"] == "full"]
        speeds = [r[a] / r[b] for r in rows]
        print(a, "/", b, "wins", sum(v > 1 for v in speeds),
              "of", len(rows), "median", round(median(speeds), 4))
    return result


def errors():
    runs = read("direct_accuracy.csv")
    if len(runs) != 8700:
        raise ValueError("Incomplete reference data")
    rows = []
    for ratio in ("1", "3", "10", "100", "1000"):
        for method in dict.fromkeys(x["method"] for x in runs):
            g = [x for x in runs if x["ratio"] == ratio and x["method"] == method]
            if len(g) != 174:
                raise ValueError("Mismatched samples")
            row = dict(ratio=ratio, method=method, cases=len(g),
                       fallback=sum(int(x["fallback"]) for x in g))
            for key in ("cost", "q", "t", "t_relative_inf"):
                row[key] = max(float(x[key]) for x in g)
            rows.append(row)
    write("direct_errors.csv", rows)


if __name__ == "__main__":
    write("direct_summary.csv", summarize([f"direct_{run}.csv" for run in (1, 2, 3)]))
    summarize(["direct_native.csv"])
    errors()
