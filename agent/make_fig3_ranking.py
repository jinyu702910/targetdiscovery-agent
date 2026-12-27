# -*- coding: utf-8 -*-
"""
make_fig3_ranking.py — Fig3: 候选靶点四维评分分解图(发表级)
================================================================
输入: agent/runs/<task_id>/target_cards.json (取最新 run)
输出: figures/Fig3_target_ranking.png/.pdf

设计: 水平堆叠条形图, 每个靶点的总分拆成 遗传/组学/扰动/成药性 四段,
颜色用 Okabe-Ito; 右侧标注 Go/No-Go 和证据缺口数。
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(sys.executable).parent.parent.parent))
from daimon_runtime import setup_plot

setup_plot()
plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8.5, "axes.titlesize": 9,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.linewidth": 0.6, "pdf.fonttype": 42,
})

ROOT = Path(__file__).resolve().parents[1]
AGENT_RUNS = ROOT / "agent" / "runs"
FIGDIR = ROOT / "omics_perturbation" / "figures"

# 取最新 run
runs = sorted(AGENT_RUNS.glob("task-*"),
              key=lambda p: p.stat().st_mtime)
cards = json.loads((runs[-1] / "target_cards.json").read_text(encoding="utf-8"))
df = pd.DataFrame([{
    "gene": c["gene_symbol"],
    "genetics": c["scores"]["genetics"] * 0.30,
    "omics": c["scores"]["omics"] * 0.30,
    "perturbation": c["scores"]["perturbation"] * 0.25,
    "druggability": c["scores"]["druggability"] * 0.15,
    "total": c["scores"]["total"],
    "decision": c["validation_plan"]["go_no_go"],
    "n_gaps": len(c["evidence_gaps"]),
} for c in cards]).sort_values("total")

DIMS = [("genetics", "Genetics (0.30)", "#0072B2"),
        ("omics", "Omics DE (0.30)", "#D55E00"),
        ("perturbation", "Perturbation (0.25)", "#009E73"),
        ("druggability", "Druggability (0.15)", "#E69F00")]

fig, ax = plt.subplots(figsize=(4.8, 2.8))
fig.subplots_adjust(left=0.13, right=0.80, top=0.97, bottom=0.14)

y = np.arange(len(df))
left = np.zeros(len(df))
for key, label, color in DIMS:
    ax.barh(y, df[key], left=left, height=0.62, color=color,
            label=label, edgecolor="white", linewidth=0.4)
    left += df[key].values

for yi, (_, r) in zip(y, df.iterrows()):
    ax.text(r["total"] + 0.012, yi,
            f"{r['total']:.2f}  {r['decision']}" +
            (f"  (gaps:{r['n_gaps']})" if r["n_gaps"] else ""),
            va="center", fontsize=6.6)

ax.set_yticks(y)
ax.set_yticklabels(df["gene"], fontstyle="italic")
ax.set_xlabel("Composite score (weighted sum, max 1.0)")
ax.set_xlim(0, 1.0)
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, loc="lower right", fontsize=6.6, handlelength=1.2)

png = FIGDIR / "Fig3_target_ranking.png"
pdf = FIGDIR / "Fig3_target_ranking.pdf"
fig.savefig(png, dpi=600, bbox_inches="tight")
fig.savefig(pdf, bbox_inches="tight")
plt.close(fig)
print("saved:", png)
print("saved:", pdf)
print("source run:", runs[-1].name)
