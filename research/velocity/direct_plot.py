"""Heat maps of matched throughput ratios. Run after direct_summary.py."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

root = Path(__file__).parent / "results"
with (root / "direct_summary.csv").open() as f:
    data = {(r["mode"], int(r["s"]), int(r["samples"]), int(r["m"])): r
            for r in csv.DictReader(f) if r["stage"] == "full"}

plt.rcParams.update({"font.family": "Noto Sans CJK JP", "axes.unicode_minus": False})
modes = ["nonuniform_independent", "equal_independent", "uniform_total"]
order = [(mode, s) for mode in modes for s in (2, 3, 4)]
columns = [(k, m) for k in (8, 32) for m in (8, 32, 64, 256)]
panels = [("块 NUBS / 直接采样", "block", "direct"),
          ("块 NUBS / 段首导数", "block", "jets"),
          ("MINCO / 段首导数", "minco", "jets")]
fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.4))
fig.subplots_adjust(top=.73, bottom=.17, left=.109, right=.984, wspace=.105)
ink = "#152f42"
fig.text(.016, .922, "完整目标与梯度计算   |   相同梯形采样下的加速比", color=ink, size=18, weight="bold")
fig.text(.017, .85, "每格为基线耗时 ÷ 新路径耗时。绿色表示新路径更快，橙色表示更慢。均保留双端采样，未合并公共节点。", color="#425b6c", size=11)
colors = LinearSegmentedColormap.from_list("ratio", ["#ad461e", "#f8c396", "#f5f6f5", "#a2d9cc", "#067367"])
for i, (ax, (title, base, target)) in enumerate(zip(axes, panels)):
    arr = np.array([[float(data[mode,s,k,m][base])/float(data[mode,s,k,m][target])
                     for k, m in columns] for mode, s in order])
    ax.imshow(arr, cmap=colors, norm=TwoSlopeNorm(vmin=.5, vcenter=1, vmax=1.5), aspect="auto")
    ax.set_title(title, color=ink, fontsize=13, pad=12)
    ax.set_xticks(range(8), [str(m) for k,m in columns])
    if i == 0:
        ax.set_yticks(range(9), [f"{mode}   {s}次" for mode in ["非均匀独立", "等时长独立", "均匀总时长"] for s in [3,5,7]])
    else:
        ax.set_yticks([])
    for x, label in [(.25, "8 个区间"), (.75, "32 个区间")]:
        ax.text(x, -.165, label, transform=ax.transAxes, fontsize=10, color=ink, ha="center")
    for y in [2.5, 5.5]:
        ax.axhline(y, color="white", lw=2.8)
    ax.axvline(3.5, color="white", lw=2.8)
    for (r, c), v in np.ndenumerate(arr):
        ax.text(c,r,f"{v:.2f}",fontsize=9.3,ha="center",va="center",color="white" if v<.62 or v>1.4 else ink)
    ax.tick_params(length=0, colors=ink, pad=5)
    for s in ax.spines.values():
        s.set_visible(False)
fig.text(.017,.033,"列数字为轨迹段数。每段 8 或 32 个采样区间。GCC 13.3，-O3，单线程，三轮中位数。",fontsize=9,color="#425b6c")
fig.savefig(root / "direct_comparison.png", dpi=145)
