"""Draw the figures used in the Phase 1 PDFs into docs/build/.

Needs the tier S inputs and outputs (run 03_Serial_Baseline/run.sh first) and the
timing CSVs in 03_Serial_Baseline/results/.
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(ROOT, "03_Serial_Baseline")
BUILD = os.path.join(ROOT, "docs", "build")
os.makedirs(BUILD, exist_ok=True)
plt.rcParams.update({"font.size": 9, "font.family": "Arial"})


def grid(name, sub="data/S"):
    return np.loadtxt(os.path.join(BASE, sub, name), delimiter=",")


def partition_figure():
    fig, axes = plt.subplots(2, 2, figsize=(8, 8))
    ax = axes.ravel()
    plt.rcParams.update({"font.size": 10})
    # (a) the 5-point stencil
    a = ax[0]
    for (x, y, lab, col) in [(1, 1, "C(i,j)", "#E4572E"), (0, 1, "west", "#4C78A8"),
                             (2, 1, "east", "#4C78A8"), (1, 0, "south", "#4C78A8"),
                             (1, 2, "north", "#4C78A8")]:
        a.add_patch(Rectangle((x, y), 1, 1, facecolor=col, alpha=0.8, edgecolor="k"))
        a.text(x + 0.5, y + 0.5, lab, ha="center", va="center", color="white", fontsize=11)
    for x in range(3):
        for y in range(3):
            a.add_patch(Rectangle((x, y), 1, 1, fill=False, edgecolor="#999"))
    a.set_xlim(0, 3); a.set_ylim(0, 3); a.set_aspect("equal"); a.axis("off")
    a.set_title("(a) 5-point stencil: reads 5 old\nvalues, writes 1 new value")
    # (b) OpenMP row bands
    b = ax[1]
    cmap = plt.get_cmap("tab10")
    for t in range(8):
        b.add_patch(Rectangle((0, t * 60), 480, 60, facecolor=cmap(t), alpha=0.55, edgecolor="k"))
        b.text(240, t * 60 + 30, f"thread {t}: rows {t*60+1}-{t*60+60}", ha="center",
               va="center", fontsize=9.5)
    b.set_xlim(0, 480); b.set_ylim(0, 480); b.set_aspect("equal")
    b.set_title("(b) OpenMP: 8 row bands\n(tier M, 480 x 480, shared memory)")
    b.set_xticks([0, 240, 480]); b.set_yticks([0, 240, 480])
    # (c) MPI 2x2 blocks with a halo around rank 0
    c = ax[2]
    for r in range(4):
        x, y = (r % 2) * 240, (r // 2) * 240
        c.add_patch(Rectangle((x, y), 240, 240, facecolor=cmap(r), alpha=0.45, edgecolor="k"))
        c.text(x + 120, y + 120, f"rank {r}\n240 x 240", ha="center", va="center", fontsize=11)
    c.add_patch(Rectangle((0, 0), 252, 252, fill=False, edgecolor="#E4572E", lw=2, ls="--"))
    c.text(256, 256, "halo of rank 0\n(1 cell wide, drawn\nthicker to be visible)",
           fontsize=9, color="#E4572E", va="bottom")
    c.set_xlim(0, 480); c.set_ylim(0, 480); c.set_aspect("equal")
    c.set_title("(c) MPI: 2 x 2 blocks, each\nwith its own copy + halo")
    c.set_xticks([0, 240, 480]); c.set_yticks([0, 240, 480])
    # (d) CUDA tiles (corner of the grid)
    d = ax[3]
    for x in range(0, 64, 16):
        for y in range(0, 64, 16):
            d.add_patch(Rectangle((x, y), 16, 16, fill=False, edgecolor="k"))
    d.add_patch(Rectangle((16, 16), 16, 16, facecolor="#54A24B", alpha=0.6, edgecolor="k"))
    d.text(24, 24, "1 block =\n16 x 16\nthreads", ha="center", va="center", fontsize=9.5)
    d.set_xlim(0, 64); d.set_ylim(0, 64); d.set_aspect("equal")
    d.set_title("(d) CUDA: one thread per cell,\n16 x 16 tiles (corner shown)")
    for a in ax:
        a.title.set_fontsize(11.5)
    fig.tight_layout()
    fig.savefig(os.path.join(BUILD, "partition.png"), dpi=200)
    plt.close(fig)
    plt.rcParams.update({"font.size": 9})


def inputs_figure():
    em = grid("emission.csv")
    pop = grid("population.csv")
    dist = grid("districts.csv")
    final = grid("final_field.csv", "sample_output/S")
    fig, ax = plt.subplots(1, 4, figsize=(11, 3.0))
    ext = [0, 120, 0, 120]
    panels = [(np.log10(em + 1e-6), "viridis", "emission S, log10(ug/m3/s)"),
              (np.log10(pop + 1), "magma", "population per cell, log10"),
              (dist, "tab10", "9 districts (numbers 0-8)"),
              (final, "inferno", "PM2.5 after 48 h, ug/m3")]
    for a, (z, cm, title) in zip(ax, panels):
        im = a.imshow(z, origin="lower", extent=ext, cmap=cm)
        a.set_title(title)
        a.set_xlabel("km east")
        fig.colorbar(im, ax=a, fraction=0.046, pad=0.03)
    ax[0].set_ylabel("km north")
    fig.tight_layout()
    fig.savefig(os.path.join(BUILD, "inputs_S.png"), dpi=200)
    plt.close(fig)


def timing_figure():
    parts = ["load_s", "stencil_s", "stats_s", "write_s"]
    labels = ["load inputs", "stencil steps", "hourly stats", "write outputs"]
    fig, ax = plt.subplots(1, 3, figsize=(10, 2.8))
    for a, tier in zip(ax, ["S", "M", "L"]):
        with open(os.path.join(BASE, "results", f"timings_{tier}.csv")) as f:
            rows = list(csv.DictReader(f))
        best = min(rows, key=lambda r: float(r["total_s"]))
        vals = [float(best[p]) for p in parts]
        a.barh(labels, vals, color=["#4C78A8", "#E4572E", "#54A24B", "#B279A2"])
        a.set_title(f"tier {tier}: fastest run, total {float(best['total_s']):.3f} s")
        a.set_xlabel("seconds")
        a.invert_yaxis()
        if tier != "S":
            a.set_yticklabels([])
    fig.tight_layout()
    fig.savefig(os.path.join(BUILD, "timing.png"), dpi=200)
    plt.close(fig)


def hourly_figure():
    with open(os.path.join(BASE, "sample_output", "M", "hourly_stats.csv")) as f:
        rows = list(csv.DictReader(f))
    fig, ax = plt.subplots(1, 2, figsize=(10, 2.9))
    for d in ["0", "1", "2", "5", "all"]:
        sel = [r for r in rows if r["district"] == d]
        h = [int(r["hour"]) for r in sel]
        ax[0].plot(h, [float(r["mean"]) for r in sel], label=f"district {d}" if d != "all" else "whole area")
        ax[1].plot(h, [int(r["cells_above_150"]) for r in sel], label=d)
    ax[0].set_title("Tier M: hourly district mean PM2.5 (ug/m3)")
    ax[1].set_title("Tier M: cells above 150 ug/m3 (of 230,400)")
    for a in ax:
        a.set_xlabel("hours after 6 pm")
    handles, labels = ax[0].get_legend_handles_labels()
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.27)
    fig.legend(handles, labels, loc="lower center", ncol=5, fontsize=8.5, frameon=False)
    fig.savefig(os.path.join(BUILD, "hourly_M.png"), dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    partition_figure()
    inputs_figure()
    timing_figure()
    hourly_figure()
    print("figures written to docs/build/")
