"""Module 07 - Publication-grade figures (English, 300 dpi) for the
regulators-to-programs-to-traits replication and the UC transplant.

Panels
------
FigN1  Nature Fig. 3a replication: gamma_MCH vs beta_{x->HBA1} regression.
FigN2  Genome-wide regulator-burden scan: (a) signed association vs gamma
       for MCH with HBA1 highlighted; (b) QQ plots across six traits.
FigN3  Nature Fig. 4c-e replication: program burden effect vs
       regulator-burden correlation for MCH/RDW/IRF.
FigN4  UC transplant: (a) disease-alignment ranking of 71 T cell CRISPRa
       targets; (b) regulator-disease scatter with the power caveat.
FigN5  Gene-to-program-to-trait causal graph for MCH (static view).
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(sys.executable).parent.parent.parent))
from daimon_runtime import setup_plot

import numpy as np
import pandas as pd

setup_plot()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGS = ROOT / "figures"
FIGS.mkdir(exist_ok=True)

C_POS = "#B2182B"   # promoting / red (paper convention)
C_NEG = "#2166AC"   # repressing / blue
C_GREY = "#BBBBBB"
C_ACC = "#6A3D9A"

PROGRAM_LABELS = {
    "P40": "Hemoglobin\nsynthesis", "P4": "Cell cycle\n(S phase)",
    "P25": "Cell cycle\n(G2/M)", "P16": "p53 / arrest",
    "P28": "Erythroid\nmembrane", "P9": "Histone",
    "P1": "Mito.\ntranslation", "P33": "Endosome",
    "P5": "Transcription\nregulation",
}


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(FIGS / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("saved", name)


# ------------------------------------------------------------------ FigN1
def fig_n1():
    df = pd.read_csv(RESULTS / "fig3a_hba1_mch.csv")
    s = json.loads((RESULTS / "fig3a_summary.json").read_text())
    gencode = pd.read_csv(ROOT / "extracted" / "data" / "gencode_v41_gname_gid_ALL_sorted_onlyID",
                          sep="\t", header=None, names=["ensg", "gene"])
    df["symbol"] = df["ensg"].map(dict(zip(gencode.ensg, gencode.gene)))
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    ax.scatter(df.beta, df.gamma, s=6, c=C_GREY, alpha=0.5, lw=0, zorder=1)
    top = df.reindex(df.gamma.abs().nlargest(10).index)
    ax.scatter(top.beta, top.gamma, s=22, c=C_POS, lw=0, zorder=3,
               label="Top 10 |$\\gamma$| genes")
    m, b = np.polyfit(df.beta, df.gamma, 1)
    xs = np.linspace(df.beta.min(), df.beta.max(), 100)
    ax.plot(xs, m * xs + b, color="black", lw=1.2, zorder=2)
    for _, r in top.nlargest(4, "gamma").iterrows():
        ax.annotate(r["symbol"], (r.beta, r.gamma), fontsize=6.5,
                    xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel(r"Perturb-seq effect on $HBA1$ ($\beta_{x\to HBA1}$, log FC)")
    ax.set_ylabel(r"LoF burden effect on MCH ($\gamma_x$)")
    ax.set_title("Gene effects on MCH are predicted by\nregulatory effects on $HBA1$",
                 fontsize=10)
    ax.text(0.03, 0.97,
            f"$n$ = {s['n_perturbed_genes']:,} perturbed genes\n"
            f"$\\beta$-coef = {s['beta_coef_shet_adjusted']:.3f} "
            f"(paper: 0.052)\n$P$ = {s['p_shet_adjusted']:.1e} "
            f"(paper: 3$\\times$10$^{{-7}}$)",
            transform=ax.transAxes, fontsize=8, va="top",
            bbox=dict(fc="white", ec="#999999", lw=0.5))
    ax.legend(fontsize=7, loc="lower right", frameon=False)
    save(fig, "FigN1_hba1_mch_replication")


# ------------------------------------------------------------------ FigN2
def fig_n2():
    gw = pd.read_csv(RESULTS / "genomewide_regulator_burden.csv")
    gamma = pd.read_csv(RESULTS / "gamma_table.csv")
    g = gamma[gamma.trait == "MCH"].set_index("ensg")["post_mean"]
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.2))

    ax = axes[0]
    signed = -np.log10(gw.MCH_p_shet.clip(lower=1e-300)) * np.sign(gw.MCH_r_shet)
    gmap = pd.Series(g.reindex(gw.target_gene).to_numpy(), index=gw.index)
    concord = np.sign(gmap.fillna(0)) == np.sign(signed)
    ax.scatter(gmap[concord], signed[concord], s=5, c="#F4C430", alpha=0.6, lw=0,
               label="Concordant")
    ax.scatter(gmap[~concord], signed[~concord], s=5, c=C_GREY, alpha=0.4, lw=0,
               label="Discordant")
    hba1 = gw.target_gene.map(lambda e: e == "ENSG00000206172")
    ax.scatter(gmap[hba1], signed[hba1], s=45, facecolor="none",
               edgecolor=C_POS, lw=1.5, zorder=5)
    ax.annotate("$HBA1$ (rank 2 / 8,248)", (gmap[hba1].iloc[0], signed[hba1].iloc[0]),
                fontsize=8, color=C_POS, xytext=(14, -14), textcoords="offset points")
    ax.axhline(0, color="black", lw=0.6)
    ax.set_xlabel(r"LoF burden effect of target gene on MCH ($\gamma_y$)")
    ax.set_ylabel(r"Signed $-\log_{10}P$ of regulator–burden correlation")
    ax.set_title("(a) Genome-wide scan for MCH", fontsize=10)
    ax.legend(fontsize=7, frameon=False, loc="lower left")

    ax = axes[1]
    traits = ["MCH", "RDW", "IRF", "LYM", "IGF1", "HDL"]
    colors = [C_POS, "#E69F00", "#009E73", C_GREY, "#56B4E9", "#999999"]
    for t, c in zip(traits, colors):
        p = gw[f"{t}_p_shet"].clip(lower=1e-300)
        signed_p = -np.log10(p) * np.sign(gw[f"{t}_r_shet"])
        expected = np.linspace(-3, 3, len(p))
        ax.scatter(np.sort(expected), np.sort(signed_p), s=4, color=c,
                   alpha=0.6, lw=0, label=t)
    lim = 3.2
    ax.plot([-lim, lim], [-lim, lim], ls="--", color="black", lw=0.8)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim * 2.2, lim * 2.2)
    ax.set_xlabel(r"Expected signed $-\log_{10}P$ (null)")
    ax.set_ylabel(r"Observed signed $-\log_{10}P$")
    ax.set_title("(b) Two-sided QQ plots per trait", fontsize=10)
    ax.legend(fontsize=7, frameon=False, loc="upper left")
    save(fig, "FigN2_genomewide_regulator_burden")


# ------------------------------------------------------------------ FigN3
def _spread_labels(ax, xs, ys, texts, fontsize=6):
    """Greedy non-overlapping annotation placement in display space."""
    fig = ax.figure
    fig.canvas.draw()
    placed = []  # (cx, cy, w, h) in display coords
    cands = [(4, 4), (4, -12), (-12, 4), (-12, -12), (12, 0), (-18, 0),
             (0, 9), (0, -15), (16, 9), (-24, -9), (10, -15), (-28, 9),
             (20, -4), (-32, -4)]
    for x, y, t in sorted(zip(xs, ys, texts), key=lambda v: -v[1]):
        dx, dy = ax.transData.transform((x, y))
        w = max(len(t) * fontsize * 0.85, 20)  # approx text width, display px
        h = fontsize * 1.8
        for ox, oy in cands:
            # annotate default ha='left': text starts at (dx+ox) and runs right
            cx, cy = dx + ox + w / 2, dy + oy
            ok = all(abs(cx - px) > (w + pw) / 2 + 4 or abs(cy - py) > (h + ph) / 2 + 3
                     for px, py, pw, ph in placed)
            if ok:
                placed.append((cx, cy, w, h))
                ax.annotate(t, (x, y), fontsize=fontsize,
                            xytext=(ox, oy), textcoords="offset points")
                break


def fig_n3():
    burden = pd.read_csv(RESULTS / "program_burden_effects.csv")
    reg = pd.read_csv(RESULTS / "program_regulator_correlations.csv")
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.6), sharey=True)
    for ax, trait in zip(axes, ["MCH", "RDW", "IRF"]):
        b = burden[burden.trait == trait].set_index("program")
        r = reg[reg.trait == trait].set_index("program")
        df = b.join(r[["r_pearson", "p_pearson", "bonferroni_sig"]],
                    rsuffix="_reg")
        sig = df.bonferroni_sig | df.bonferroni_sig_reg
        ax.scatter(df.mean_gamma_top100[~sig], df.r_pearson[~sig],
                   s=14, c=C_GREY, alpha=0.7, lw=0)
        ax.scatter(df.mean_gamma_top100[sig], df.r_pearson[sig],
                   s=26, c=C_POS, lw=0)
        lab = df[sig & df.index.isin(PROGRAM_LABELS)]
        _spread_labels(ax, lab.mean_gamma_top100, lab.r_pearson,
                       [PROGRAM_LABELS[p].replace("\n", " ") for p in lab.index])
        ax.axhline(0, color="black", lw=0.5); ax.axvline(0, color="black", lw=0.5)
        ax.set_title(f"{trait}", fontsize=11)
    fig.supxlabel(r"Program burden effect (mean $\gamma$ of top-100 genes)",
                  fontsize=10, y=0.02)
    axes[0].set_ylabel(r"Regulator–burden correlation ($r$)")
    handles = [Line2D([0], [0], marker="o", ls="", mfc=C_POS, mec=C_POS,
                      label="Bonferroni-significant"),
               Line2D([0], [0], marker="o", ls="", mfc=C_GREY, mec=C_GREY,
                      label="Not significant")]
    axes[2].legend(handles=handles, fontsize=7, frameon=False, loc="lower right")
    save(fig, "FigN3_program_level_replication")


# ------------------------------------------------------------------ FigN4
def fig_n4():
    al = pd.read_csv(RESULTS / "uc_target_alignment.csv")
    s = json.loads((RESULTS / "uc_regulator_disease.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))

    ax = axes[0]
    al_sorted = al.sort_values("disease_alignment")
    hl = {"CD27": C_POS, "TAGAP": "#E69F00", "IL2": "#009E73"}
    colors = [hl.get(t, C_GREY) for t in al_sorted.target]
    ax.barh(range(len(al_sorted)), al_sorted.disease_alignment, color=colors,
            height=0.75, lw=0)
    for i, (t, v) in enumerate(zip(al_sorted.target, al_sorted.disease_alignment)):
        if t in hl:
            ax.text(v + 0.002 * np.sign(v), i, t, va="center",
                    fontsize=8, color=hl[t], fontweight="bold")
    ax.set_yticks([]); ax.axvline(0, color="black", lw=0.6)
    ax.set_xlabel("Disease-alignment score\n(corr of CRISPRa footprint with UC T cell signature)")
    ax.set_title("(a) T cell CRISPRa targets ranked by UC alignment", fontsize=10)

    ax = axes[1]
    ax.scatter(al.delta_self, al.beta_uc_program, s=18, c=C_GREY, alpha=0.8, lw=0)
    for t, c in hl.items():
        row = al[al.target == t]
        if len(row):
            ax.scatter(row.delta_self, row.beta_uc_program, s=40, c=c, lw=0, zorder=5)
            ax.annotate(t, (row.delta_self.iloc[0], row.beta_uc_program.iloc[0]),
                        fontsize=8, color=c, xytext=(5, 5), textcoords="offset points")
    rr = s["regulator_disease_correlation"]
    ax.axhline(0, color="black", lw=0.5); ax.axvline(0, color="black", lw=0.5)
    ax.set_xlabel(r"UC T cell log2FC of the target itself ($\delta_x$)")
    ax.set_ylabel(r"CRISPRa effect on UC program ($\beta_{x\to P_{UC}}$)")
    ax.set_title("(b) Regulator–disease correlation (n = 71)", fontsize=10)
    ax.text(0.03, 0.03,
            f"r = {rr['pearson_r']:.2f}, P = {rr['pearson_p']:.2f}\n"
            "Underpowered at n = 71 targets;\nNature study used n = 9,498",
            transform=ax.transAxes, fontsize=7.5, va="bottom", style="italic",
            bbox=dict(fc="white", ec="#999999", lw=0.5))
    save(fig, "FigN4_uc_transplant")


# ------------------------------------------------------------------ FigN5
def fig_n5():
    graph = json.loads((RESULTS / "mch_graph.json").read_text())
    nodes = {n["id"]: n for n in graph["nodes"]}
    progs = [n for n in graph["nodes"] if n["type"] == "program"]
    genes = [n for n in graph["nodes"] if n["type"] == "gene"]
    fig, ax = plt.subplots(figsize=(11, 7.4))
    ax.axis("off")
    # layout: genes left (evenly spaced, ordered by main program),
    # programs center, trait right
    px = {p["id"]: 0.5 for p in progs}
    py = {p["id"]: (i + 0.5) / len(progs) for i, p in enumerate(progs)}
    gx, gy = {}, {}
    from collections import defaultdict
    gene2prog = defaultdict(list)
    for e in graph["edges"]:
        if e["target"] in px and e["source"] in [g["id"] for g in genes]:
            gene2prog[e["target"]].append(e["source"])
    # order genes by the y of their strongest-connected program to reduce
    # edge crossing, then space them evenly across the full axis
    all_genes = sorted({g for gs in gene2prog.values() for g in gs},
                       key=lambda gid: np.mean([py[p] for p, gs in gene2prog.items()
                                                if gid in gs]))
    for i, gid in enumerate(all_genes):
        gy[gid] = (i + 0.5) / len(all_genes)
        gx[gid] = 0.08
    tx, ty = 0.92, 0.5
    for e in graph["edges"]:
        if e["target"] == "MCH":
            w = e["weight"]
            c = C_POS if w > 0 else C_NEG
            ax.plot([px[e["source"]] + 0.03, tx - 0.04], [py[e["source"]], ty],
                    color=c, lw=abs(w) * 30 + 0.4, alpha=0.55, zorder=1)
        elif e["source"] in gx:
            c = C_POS if e["weight"] > 0 else C_NEG
            ax.plot([gx[e["source"]] + 0.035, px[e["target"]] - 0.03],
                    [gy[e["source"]], py[e["target"]]],
                    color=c, lw=0.5, alpha=0.35, zorder=1)
    for p in progs:
        lab = p["label"]
        ax.text(px[p["id"]], py[p["id"]], f"{lab}\n({p['id']})",
                ha="center", va="center", fontsize=7,
                bbox=dict(boxstyle="round,pad=0.35", fc="#E8F0E9", ec="#355C52"))
    for gid in gx:
        nd = nodes[gid]
        c = "#2A7A2A" if nd.get("correct") else "#999999"
        ax.text(gx[gid], gy[gid], gid, ha="center", va="center", fontsize=5.5,
                color="white",
                bbox=dict(boxstyle="round,pad=0.25", fc=c, ec="none"))
    ax.text(tx, ty, "MCH", ha="center", va="center", fontsize=13,
            fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.5", fc="#4A2F47", ec="none"))
    m = graph["model"]
    ax.set_title("Gene-to-program-to-trait graph for MCH — "
                 f"direction prediction {m['n_correct']}/{m['n_hits']} "
                 f"(P = {m['permutation_p']:.0e})", fontsize=10)
    handles = [Line2D([0], [0], color=C_POS, lw=2, label="Positive effect"),
               Line2D([0], [0], color=C_NEG, lw=2, label="Negative effect"),
               Line2D([0], [0], marker="o", ls="", mfc="#2A7A2A", mec="none",
                      label="Direction predicted correctly"),
               Line2D([0], [0], marker="o", ls="", mfc="#999999", mec="none",
                      label="Direction missed")]
    ax.legend(handles=handles, fontsize=7, frameon=False, loc="lower center",
              ncol=4, bbox_to_anchor=(0.5, -0.04))
    ax.set_xlim(0, 1); ax.set_ylim(-0.05, 1.05)
    save(fig, "FigN5_mch_causal_graph")


if __name__ == "__main__":
    fig_n1()
    fig_n2()
    fig_n3()
    fig_n4()
    fig_n5()
