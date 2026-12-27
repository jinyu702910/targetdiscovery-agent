# -*- coding: utf-8 -*-
"""
make_publication_figures.py
===========================
发表级三联图: 溃疡性结肠炎(UC)疾病信号 + GSE190604 实测 CRISPRa 扰动效应。

Panel A: 直肠 T 细胞 diseased vs healthy 火山图 (edgeR QLF, GSE125527)
Panel B: 5 个 Tier A 靶点 CRISPRa 自身激活效应森林图 (log2FC + 95% CI)
Panel C: 疾病 log2FC 与 CRISPRa 效应的一致性散点 (71 个实测靶点)

输出: figures/Fig1_disease_perturbation.png (600 dpi) + .pdf (矢量)
风格: 期刊惯例 — 7.2 英寸宽(双栏), 7-9pt 字号, Okabe-Ito 色盲友好调色板,
      Arial/Helvetica 类无衬线字体, 细刻度, 面板字母标注。
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
import seaborn as sns
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(sys.executable).parent.parent.parent))
from daimon_runtime import setup_plot

setup_plot()
plt.rcParams.update({
    "font.size": 8,
    "axes.labelsize": 8.5,
    "axes.titlesize": 9,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "pdf.fonttype": 42,          # TrueType 嵌入, 期刊排版可编辑
    "ps.fonttype": 42,
})

# Okabe-Ito 色盲友好调色板
C_UP = "#D55E00"      # vermillion
C_DOWN = "#0072B2"    # blue
C_NS = "#BBBBBB"
C_TIERA = "#009E73"   # bluish green
C_OTHER = "#4D4D4D"

ROOT = Path(__file__).resolve().parents[1]
HANDOFF = ROOT / "handoff" / "team_start_v1"
PERT = ROOT / "data" / "derived" / "perturbation_effects"
FIGDIR = ROOT / "figures"
FIGDIR.mkdir(exist_ok=True)

TIER_A = ["IL2", "TAGAP", "CD27", "FOSB", "GATA3"]
FDR_TH, LFC_TH = 0.05, 0.5


def panel_label(ax, letter):
    ax.text(-0.16, 1.04, letter, transform=ax.transAxes,
            fontsize=11, fontweight="bold", va="top", ha="left")


# ---------------------------------------------------------------- 数据
de = pd.read_csv(HANDOFF / "disease_DE_by_celltype.csv")
de_rt = de[(de["tissue_assignment"] == "R") & (de["celltype"] == "T")].copy()
pert = pd.read_csv(PERT / "observed_target_effects.csv")

# ---------------------------------------------------------------- 画布
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6),
                         gridspec_kw={"width_ratios": [1.15, 1.0, 1.0]})
fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.17, wspace=0.42)

# ================= Panel A: 火山图 =================
ax = axes[0]
de_rt["neglog10fdr"] = -np.log10(de_rt["fdr_bh"].clip(lower=1e-300))
sig_up = (de_rt["fdr_bh"] <= FDR_TH) & (de_rt["log2fc"] >= LFC_TH)
sig_dn = (de_rt["fdr_bh"] <= FDR_TH) & (de_rt["log2fc"] <= -LFC_TH)
ns = ~(sig_up | sig_dn)

ax.scatter(de_rt.loc[ns, "log2fc"], de_rt.loc[ns, "neglog10fdr"],
           s=2.5, c=C_NS, alpha=0.5, linewidths=0, rasterized=True)
ax.scatter(de_rt.loc[sig_dn, "log2fc"], de_rt.loc[sig_dn, "neglog10fdr"],
           s=3.5, c=C_DOWN, alpha=0.75, linewidths=0, rasterized=True,
           label=f"Down ({int(sig_dn.sum())})")
ax.scatter(de_rt.loc[sig_up, "log2fc"], de_rt.loc[sig_up, "neglog10fdr"],
           s=3.5, c=C_UP, alpha=0.75, linewidths=0, rasterized=True,
           label=f"Up ({int(sig_up.sum())})")

LABEL_OFFSETS = {"IL2": (6, 4), "TAGAP": (6, -2), "CD27": (6, 4),
                 "FOSB": (-6, 6), "GATA3": (7, -8)}
for g in TIER_A:
    row = de_rt[de_rt["gene_symbol"] == g]
    if len(row):
        x, y = row["log2fc"].iloc[0], row["neglog10fdr"].iloc[0]
        ax.scatter([x], [y], s=22, facecolors="none", edgecolors="black",
                   linewidths=0.9, zorder=5)
        ax.annotate(g, (x, y), textcoords="offset points",
                    xytext=LABEL_OFFSETS[g],
                    fontsize=7.5, fontstyle="italic", fontweight="bold")

ax.axvline(LFC_TH, color="grey", lw=0.6, ls="--")
ax.axvline(-LFC_TH, color="grey", lw=0.6, ls="--")
ax.axhline(-np.log10(FDR_TH), color="grey", lw=0.6, ls="--")
ax.set_xlabel("log$_2$ fold change (UC / healthy)")
ax.set_ylabel("$-\\log_{10}$ FDR")
ax.set_title("Rectal T cells (edgeR QLF)", loc="left")
ax.legend(frameon=False, loc="upper left", handletextpad=0.1,
          borderaxespad=0, markerscale=2.2)
ax.spines[["top", "right"]].set_visible(False)
panel_label(ax, "A")

# ================= Panel B: 森林图 =================
ax = axes[1]
ta = pert[pert["tier_a"]].sort_values("log2fc_target_gene")
y = np.arange(len(ta))
ax.errorbar(ta["log2fc_target_gene"], y,
            xerr=[ta["log2fc_target_gene"] - ta["ci95_lo"],
                  ta["ci95_hi"] - ta["log2fc_target_gene"]],
            fmt="o", ms=4.5, color=C_TIERA, ecolor=C_TIERA,
            elinewidth=1.1, capsize=2.5, capthick=1.0, zorder=3)
for yi, (_, r) in zip(y, ta.iterrows()):
    ax.text(ta["ci95_hi"].max() + 0.35, yi,
            f"{r['log2fc_target_gene']:.2f} [{r['ci95_lo']:.2f}, {r['ci95_hi']:.2f}]"
            f"   n={int(r['n_cells'])}",
            va="center", fontsize=6.8, family="monospace")
ax.axvline(0, color="grey", lw=0.6, ls="--")
ax.set_yticks(y)
ax.set_yticklabels(ta["target_gene"], fontstyle="italic")
ax.set_xlim(-0.8, ta["ci95_hi"].max() + 6.2)
ax.set_xlabel("CRISPRa log$_2$FC (target gene, vs NO-TARGET)")
ax.set_title("Observed CRISPRa effect (GSE190604)", loc="left")
ax.spines[["top", "right"]].set_visible(False)
panel_label(ax, "B")

# ================= Panel C: 疾病 vs 扰动一致性 =================
ax = axes[2]
m = pert.merge(de_rt[["gene_symbol", "log2fc", "fdr_bh"]],
               left_on="target_gene", right_on="gene_symbol", how="inner",
               suffixes=("_pert", "_dis"))
m = m.dropna(subset=["log2fc", "log2fc_target_gene"])
m["is_a"] = m["target_gene"].isin(TIER_A)

ax.scatter(m.loc[~m["is_a"], "log2fc"], m.loc[~m["is_a"], "log2fc_target_gene"],
           s=8, c=C_OTHER, alpha=0.45, linewidths=0,
           label=f"Other targets (n={(~m['is_a']).sum()})")
ax.scatter(m.loc[m["is_a"], "log2fc"], m.loc[m["is_a"], "log2fc_target_gene"],
           s=26, c=C_TIERA, edgecolors="black", linewidths=0.5, zorder=5,
           label="Tier A")
LABEL_OFFSETS_C = {"IL2": (5, 3), "TAGAP": (-4, 8), "CD27": (5, 3),
                   "FOSB": (5, -8), "GATA3": (-10, 7)}
for _, r in m[m["is_a"]].iterrows():
    ax.annotate(r["target_gene"], (r["log2fc"], r["log2fc_target_gene"]),
                textcoords="offset points",
                xytext=LABEL_OFFSETS_C.get(r["target_gene"], (4, 4)),
                fontsize=7, fontstyle="italic")

r_pear = np.corrcoef(m["log2fc"], m["log2fc_target_gene"])[0, 1]
ax.text(0.03, 0.97, f"Pearson r = {r_pear:.2f}\nn = {len(m)} targets",
        transform=ax.transAxes, va="top", fontsize=7.5)
ax.axhline(0, color="grey", lw=0.5, ls=":")
ax.axvline(0, color="grey", lw=0.5, ls=":")
ax.set_xlabel("Disease log$_2$FC (rectal T, UC / healthy)")
ax.set_ylabel("CRISPRa log$_2$FC (own gene)")
ax.set_title("Disease–perturbation concordance", loc="left")
ax.legend(frameon=False, loc="lower right", handletextpad=0.1, borderaxespad=0)
ax.spines[["top", "right"]].set_visible(False)
panel_label(ax, "C")

# ---------------------------------------------------------------- 保存
png = FIGDIR / "Fig1_disease_perturbation.png"
pdf = FIGDIR / "Fig1_disease_perturbation.pdf"
fig.savefig(png, dpi=600, bbox_inches="tight")
fig.savefig(pdf, bbox_inches="tight")
plt.close(fig)
print("saved:", png)
print("saved:", pdf)

# 供报告引用的摘要数字
summary = {
    "rectalT_genes_tested": int(len(de_rt)),
    "rectalT_sig_up": int(sig_up.sum()),
    "rectalT_sig_down": int(sig_dn.sum()),
    "concordance_pearson_r": float(r_pear),
    "concordance_n": int(len(m)),
}
import json
with open(FIGDIR / "Fig1_summary_numbers.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)
print(summary)
