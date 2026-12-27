# -*- coding: utf-8 -*-
"""
make_benchmark_figure.py
========================
DeltaFactor benchmark 结果 → 发表级图 (Fig2)。

Panel A: 插值任务 — 每个单基因扰动的 Pearson r 分布(模型 vs 实测均值Δ)
Panel B: 组合泛化 — 模型预测 r vs 朴素可加基准 r 的逐点散点
         (对角线上方 = 模型优于朴素可加)
Panel C: 组合任务中模型/朴素/零效应三种方法的 R² 箱线对比

输入: data/derived/deltafactor_runs/<run>/benchmark_metrics.csv
输出: figures/Fig2_deltafactor_benchmark.png/.pdf
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(sys.executable).parent.parent.parent))
from daimon_runtime import setup_plot

setup_plot()
plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8.5, "axes.titlesize": 9,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "pdf.fonttype": 42,
})

C_MODEL = "#0072B2"
C_NAIVE = "#E69F00"
C_ZERO = "#999999"

ap = argparse.ArgumentParser()
ap.add_argument("--metrics", required=True)
ap.add_argument("--out-prefix", required=True)
args = ap.parse_args()

res = pd.read_csv(args.metrics)
interp = res[res["task"] == "interpolation"]
combo = res[res["task"] == "combination"]

fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5))
fig.subplots_adjust(left=0.08, right=0.98, top=0.88, bottom=0.18, wspace=0.38)


def panel_label(ax, letter):
    ax.text(-0.18, 1.05, letter, transform=ax.transAxes,
            fontsize=11, fontweight="bold", va="top", ha="left")


# ---- Panel A: 插值 r 分布
ax = axes[0]
if len(interp):
    sns.histplot(interp["pearson_r"], bins=25, color=C_MODEL, ax=ax,
                 edgecolor="white", linewidth=0.4)
    med = interp["pearson_r"].median()
    ax.axvline(med, color="black", lw=0.9, ls="--")
    ax.text(med + 0.02, ax.get_ylim()[1] * 0.92, f"median = {med:.2f}",
            fontsize=7.5)
ax.set_xlabel("Pearson r (predicted vs observed Δ)")
ax.set_ylabel("Perturbations")
ax.set_title("Interpolation (seen perturbations)", loc="left")
ax.spines[["top", "right"]].set_visible(False)
panel_label(ax, "A")

# ---- Panel B: 模型 vs 朴素可加
ax = axes[1]
if len(combo):
    ax.scatter(combo["naive_pearson_r"], combo["model_pearson_r"],
               s=9, c=C_MODEL, alpha=0.6, linewidths=0)
    lo = min(combo["naive_pearson_r"].min(), combo["model_pearson_r"].min()) - 0.05
    hi = 1.0
    ax.plot([lo, hi], [lo, hi], color="grey", lw=0.7, ls="--")
    frac = (combo["model_pearson_r"] > combo["naive_pearson_r"]).mean()
    ax.text(0.03, 0.97, f"n = {len(combo)} combos\nabove diagonal: {frac:.0%}",
            transform=ax.transAxes, va="top", fontsize=7.5)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
ax.set_xlabel("Naive additive baseline r")
ax.set_ylabel("DeltaFactor r")
ax.set_title("Combination generalization", loc="left")
ax.spines[["top", "right"]].set_visible(False)
panel_label(ax, "B")

# ---- Panel C: R² 方法对比
ax = axes[2]
if len(combo):
    dfc = pd.DataFrame({
        "R²": pd.concat([combo["model_r2"], combo["naive_r2"], combo["zero_r2"]],
                        ignore_index=True),
        "method": (["DeltaFactor"] * len(combo) + ["Naive additive"] * len(combo)
                   + ["Zero effect"] * len(combo))})
    sns.boxplot(data=dfc, x="method", y="R²", ax=ax, width=0.55,
                palette=[C_MODEL, C_NAIVE, C_ZERO], fliersize=1.5,
                linewidth=0.7)
    ax.set_xlabel("")
    ax.set_ylabel("R² (per combination)")
    ax.set_xticklabels(["DeltaFactor", "Naive\nadditive", "Zero\neffect"])
ax.set_title("Combination R² comparison", loc="left")
ax.spines[["top", "right"]].set_visible(False)
panel_label(ax, "C")

png = args.out_prefix + ".png"
pdf = args.out_prefix + ".pdf"
fig.savefig(png, dpi=600, bbox_inches="tight")
fig.savefig(pdf, bbox_inches="tight")
plt.close(fig)
print("saved:", png)
print("saved:", pdf)
