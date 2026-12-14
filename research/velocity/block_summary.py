"""Aggregate per-case median timings from three alternating runs."""
import csv
from pathlib import Path
from statistics import median

root = Path(__file__).parent / "results"

def read(filename):
    with (root / filename).open() as f:
        return list(csv.DictReader(f))

def summarize(inputs):
    batches = [read(f) for f in inputs]
    if any(len(rows) != 270 for rows in batches):
        raise ValueError("Incomplete benchmark")
    results = []
    for group in zip(*batches):
        row = {k: group[0][k] for k in ("s", "m", "mode", "stage", "repeats")}
        if any(x[k] != row[k] for x in group for k in row):
            raise ValueError("Different input cases")
        for k in ("band_us", "block_us"):
            row[k] = median(float(x[k]) for x in group)
        ratios = [float(x["band_over_block"]) for x in group]
        row.update(band_over_block=round(row["band_us"] / row["block_us"], 6),
                   min_ratio=min(ratios), max_ratio=max(ratios))
        results.append(row)
    print(inputs[0])
    for stage in dict.fromkeys(r["stage"] for r in results):
        rows = [r for r in results if r["stage"] == stage]
        ratios = [median(r["band_over_block"] for r in rows if r["s"] == s) for s in "234"]
        print(stage, "median by order", *(round(v, 4) for v in ratios), "wins",
              sum(r["band_over_block"] > 1 for r in rows), "of", len(rows))
    return results

if __name__ == "__main__":
    rows = summarize([f"block_{i}.csv" for i in range(1, 4)])
    with (root / "block_summary.csv").open("w") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    summarize(["block_native.csv"])
