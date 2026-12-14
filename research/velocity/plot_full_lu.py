"""Rebuild five standalone SVGs and the aggregate table from the three raw runs."""
import argparse
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from xml.sax.saxutils import escape

OUT = Path(__file__).resolve().parent / "results" / "full_lu"
SIZES = (2, 4, 8, 16, 32, 64, 128, 256, 512, 1000, 2000, 3000, 4000, 5000)
SERIES = (("block", "NUBS · block Thomas", "#0072b2"),
          ("lu", "NUBS · full LU", "#d55e00"),
          ("minco", "MINCO", "#009e73"))
CHARTS = [
    ("uniform", "construct", "uniform_construction", "Uniform-Time Trajectory Construction",
     "Equal durations · the block solver reuses the unit-mesh factorization across calls."),
    ("nonuniform", "construct", "nonuniform_construction", "Nonuniform-Time Trajectory Construction",
     "Changing segment durations · longest / shortest ≈ 10 · each solver rebuilds its system."),
    ("uniform", "backward", "uniform_gradient", "Uniform-Time Gradient Propagation",
     "Equal durations, varied independently · interior waypoints and all M duration gradients."),
    ("nonuniform", "backward", "nonuniform_gradient", "Nonuniform-Time Gradient Propagation",
     "Longest / shortest ≈ 10 · interior waypoints and all M duration gradients."),
    ("uniform", "total", "uniform_total_gradient", "Uniform-Time Gradient Propagation · Shared Duration",
     "One time variable T with equal segments of length T / M · interior waypoints and the total-duration gradient.")
]


def aggregate(data_dir=OUT):
    groups = defaultdict(list)
    for run in range(1, 4):
        with (OUT / f"batch_{run}.csv").open() as source:
            for row in csv.DictReader(source):
                s, m = int(row["s"]), int(row["pieces"])
                if [int(row[c + "_rows"]) for c, *_ in SERIES] != [m - 1, m + 2*s - 1, 2*s*m]:
                    raise ValueError("Unexpected linear system dimensions")
                groups[row["mesh"], row["stage"], s, m].append((run, row))
    expected = {(mesh, stage, s, m) for mesh, stage, *_ in CHARTS for s in (3, 4) for m in SIZES}
    if set(groups) != expected:
        raise ValueError("Missing or unexpected benchmark configurations")
    data = {}
    for key, samples in groups.items():
        if sorted((r, int(x["batch"])) for r, x in samples) != [(i, j) for i in (1, 2, 3) for j in range(1, 10)]:
            raise ValueError(f"Missing or duplicate trials for {key}")
        mesh, stage, s, m = key
        rec = dict(mesh=mesh, stage=stage, s=s, pieces=m, batches=len(samples))
        for method, *_ in SERIES:
            values = [float(x[method + "_us"]) for _, x in samples]
            if not all(math.isfinite(v) and v > 0 for v in values):
                raise ValueError("Invalid timing")
            rec[method + "_us"] = statistics.median(values)
            q1, _, q3 = statistics.quantiles(values, n=4, method="inclusive")
            rec[method + "_q1_us"] = q1
            rec[method + "_q3_us"] = q3
        for name in ("lu", "minco"):
            rec[name + "_over_block"] = rec[name + "_us"] / rec["block_us"]
        for col in ("coeff_error", "q_error", "h_error", "total_error"):
            rec[col] = max(float(x[col]) for _, x in samples)
        data[key] = rec
    with (data_dir / "timings.csv").open("w", newline="") as dest:
        writer = csv.DictWriter(dest, fieldnames=next(iter(data.values())).keys(), lineterminator="\n")
        writer.writeheader()
        for r in data.values():
            writer.writerow({k: f"{v:.10g}" if isinstance(v, float) else v for k, v in r.items()})
    return data


def label(v):
    return f"{v/1000:g}k" if v >= 1000 else f"{v:g}"


def plot(data, mesh, stage, filename, title, note, image_dir=OUT):
    # Use the same vertical limits for both meshes and orders of each phase.
    values = [r[k + "_us"] for (_, phase, _, _), r in data.items()
              if (phase == "construct") == (stage == "construct") for k, *_ in SERIES]
    ticks = [f * 10.**e for e in range(-6, 8) for f in (1, 2, 5)]
    lo = max(v for v in ticks if v <= min(values) * .9)
    hi = min(v for v in ticks if v >= max(values) * 1.10)
    top, bottom, width = 150, 580, 540
    y = lambda v: bottom - math.log(v/lo) / math.log(hi/lo) * (bottom-top)
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="660" viewBox="0 0 1280 660" role="img" aria-labelledby="title desc">',
           f'<title id="title">{escape(title)}</title><desc id="desc">{escape(note)} Median time per call in microseconds, lower is faster. Logarithmic axes.</desc>',
           '<rect width="1280" height="660" fill="white"/>',
           '<g fill="#202c3b" font-family="Arial, Liberation Sans, sans-serif" text-anchor="middle">']
    add = svg.append

    def text(x, y, t, size=12, weight=400, extra=""):
        add(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" font-weight="{weight}" {extra}>{escape(t)}</text>')

    def line(x1, y1, x2, y2, color="#dde5ee", stroke=1):
        add(f'<path d="M{x1:.2f} {y1:.2f} L{x2:.2f} {y2:.2f}" stroke="{color}" stroke-width="{stroke}"/>')

    def marker(x, v, k, color, tooltip=""):
        add(f'<g fill="{color}" stroke="white" stroke-width="1.2">')
        if tooltip:
            add(f'<title>{escape(tooltip)}</title>')
        if k == "lu":
            add(f'<rect x="{x-4.6:.2f}" y="{v-4.6:.2f}" width="9.2" height="9.2" rx="0.9"/>')
        elif k == "minco":
            add(f'<path d="M{x:.2f} {v-5:.2f} l5 5 -5 5 -5 -5 Z"/>')
        else:
            add(f'<circle cx="{x:.2f}" cy="{v:.2f}" r="3.9"/>')
        add('</g>')

    text(640, 34, title, 23, 700)
    text(640, 59, note, 14)
    for (key, name, color), x in zip(SERIES, (372, 604, 800)):
        line(x, 87, x+32, 87, color, 2.7)
        marker(x+16, 87, key, color)
        text(x+42, 92, name, 14, extra='text-anchor="start"')
    for s, left, kind in ((3, 89, "minimum jerk"), (4, 701, "minimum snap")):
        x = lambda m: left + width * math.log(m/2) / math.log(2500)
        text(left+width/2, 127, f"s = {s}   {kind}", 17, 700)
        add(f'<rect x="{left}" y="{top}" width="{width}" height="{bottom-top}" fill="#f9fbfd"/>')
        for v in ticks:
            if lo <= v <= hi:
                line(left, y(v), left+width, y(v))
                if s == 3:
                    text(left-11, y(v)+4, label(v), extra='text-anchor="end"')
        for m in SIZES:
            if m not in (3000, 4000):
                line(x(m), top, x(m), bottom)
                text(x(m), bottom+23, label(m))
        line(left, top, left, bottom, "#576375", 1.5)
        line(left, bottom, left+width, bottom, "#576375", 1.5)
        for key, name, color in reversed(SERIES):
            series = [(m, data[mesh, stage, s, m][key+"_us"]) for m in SIZES]
            path = " ".join(f"{x(m):.2f},{y(t):.2f}" for m, t in series)
            add(f'<polyline points="{path}" stroke="{color}" fill="none" stroke-width="2.35" stroke-linejoin="round"/>')
            for m, t in series:
                marker(x(m), y(t), key, color, f"{name} · s = {s} · M = {m} · {t:.5g} µs")
        # Annotate the same measured point in every panel. Close curves
        # (especially s=3 construction) otherwise overlap on log axes.
        xx, yy = left+width-233, bottom-120
        add(f'<rect x="{xx}" y="{yy}" width="215" height="102" rx="6" fill="white" stroke="#d4dfe9"/>')
        text(xx+14, yy+21, "M = 1,000", 13, 700, 'text-anchor="start"')
        text(xx+200, yy+21, "µs / call", 12, 400, 'text-anchor="end"')
        line(xx+14, yy+30, xx+201, yy+30, "#e4eaf0")
        for i, (key, name, color) in enumerate(SERIES):
            t = data[mesh, stage, s, 1000][key+"_us"]
            baseline = yy+49+21*i
            marker(xx+18, baseline-4, key, color)
            text(xx+30, baseline, name, 12, 400, 'text-anchor="start"')
            text(xx+200, baseline, f"{t:.2f}", 13, 700, 'text-anchor="end"')
    text(0, 0, "Median time per call (µs, log scale)", 14, extra='transform="translate(23 365) rotate(-90)"')
    text(640, 639, "Piece count M (log scale)    ·    Lower is faster", 14)
    add('</g></svg>')
    doc = "\n".join(svg)
    ET.fromstring(doc)
    (image_dir / (filename + ".svg")).write_text(doc + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--docs-dir", type=Path, help="Write published tables and figures under this directory")
    parser.add_argument("--archive", action="store_true", help="Refresh the portable ZIP of plots and raw runs")
    args = parser.parse_args()
    data_dir = args.docs_dir / "data/full_lu" if args.docs_dir else OUT
    image_dir = args.docs_dir / "images/full_lu" if args.docs_dir else OUT
    for directory in (data_dir, image_dir):
        directory.mkdir(parents=True, exist_ok=True)
    results = aggregate(data_dir)
    for chart in CHARTS:
        plot(results, *chart, image_dir=image_dir)
    if not args.archive:
        raise SystemExit(0)
    # Keep the relative paths expected by this script after extraction.
    from zipfile import ZIP_DEFLATED, ZipFile
    with ZipFile(OUT / "figures_and_data.zip", "w", compression=ZIP_DEFLATED) as archive:
        archive.write(__file__, "plot_full_lu.py")
        for file in [*(image_dir / (c[2]+".svg") for c in CHARTS), data_dir / "timings.csv",
                     *(OUT / f"batch_{n}.csv" for n in range(1, 4))]:
            archive.write(file, "results/full_lu/" + file.name)
