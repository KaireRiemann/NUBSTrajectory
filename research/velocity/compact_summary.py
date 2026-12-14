"""Summarize repeated warm timings without discarding unfavorable runs."""
import csv
from pathlib import Path
from statistics import median

root = Path(__file__).resolve().parent / "results"


def read(name):
    with (root / name).open() as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with (root / name).open("w") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def timing(names, expected=216):
    runs = [read(n) for n in names]
    if any(len(run) != expected for run in runs):
        raise ValueError("incomplete timing output")
    rows = []
    for batch in zip(*runs):
        keys = ("s", "m", "mode", "samples", "stage", "repeats")
        row = {k: batch[0][k] for k in keys}
        if not all(all(r[k] == row[k] for k in keys) for r in batch):
            raise ValueError("mismatched inputs")
        for k in ("compact_us", "minco_us", "nubs_us"):
            row[k] = median(float(r[k]) for r in batch)
        for base in ("minco", "nubs"):
            row["vs_" + base] = round(row[base + "_us"] / row["compact_us"], 6)
        ratios = [float(r["vs_minco"]) for r in batch]
        row.update(min_speedup=min(ratios), max_speedup=max(ratios))
        rows.append(row)
    print(names[0])
    for stage in ("generate", "backward", "full", "grid"):
        selected = [r for r in rows if r["stage"] == stage]
        speed = [r["vs_minco"] for r in selected]
        print(stage, "wins", sum(v > 1 for v in speed), "/", len(speed),
              "min/median/max", *(round(v, 4) for v in (min(speed), median(speed), max(speed))),
              "all runs faster", sum(r["min_speedup"] > 1 for r in selected))
    return rows


def accuracy():
    old = read("accuracy.csv")
    new = read("compact_accuracy.csv")
    if len(new) != 1740:
        raise ValueError("incomplete accuracy run")
    rows = []
    for method in ("compact", "minco", "nubs"):
        for ratio in ("1", "3", "10", "100", "1000"):
            cases = [r for r in (new if method == "compact" else old)
                     if r["ratio"] == ratio and r["method"] == method]
            if len(cases) != 348:
                raise ValueError("incomplete reference comparison")
            row = dict(method=method, ratio=ratio, count=len(cases),
                       fallback=sum(int(r.get("fallback", 0)) for r in cases))
            for k in ("cost", "q", "t", "t_relative_inf", "coeff"):
                row[k] = max(float(r[k]) for r in cases)
            rows.append(row)
    write("compact_errors.csv", rows)


if __name__ == "__main__":
    write("compact_summary.csv", timing([f"compact_{i}.csv" for i in (1, 2, 3)]))
    timing(["compact_native.csv"])
    accuracy()
