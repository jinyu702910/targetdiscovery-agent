"""Module 05 - Unified gene-to-program-to-trait graph for MCH (Nature Fig. 5).

Purpose
-------
Assemble the causal graph that links regulators to programs to MCH:

1. **Program selection** -- union of programs significant after Bonferroni
   correction on either axis of Fig. 4 (program burden effect or
   regulator-burden correlation).
2. **Joint model** -- fit gamma_x ~ sum_P a_P * beta_{x->P} over the
   selected programs by multiple regression. The coefficient a_P is the
   inferred effect of program P on MCH mediated through its regulators.
3. **Direction prediction** -- for the top trait-associated genes
   (|gamma| > 0.1), predict the sign of gamma from the joint model and
   score accuracy against the observed signs. The paper predicts 43/59
   correctly (P = 5e-5, leave-one-out).
4. **Graph export** -- emit an interactive-ready JSON graph:
   gene --regulates--> program --affects--> trait, with signed edges.

Inputs  : results/program_burden_effects.csv,
          results/program_regulator_correlations.csv,
          results/gamma_table.csv,
          extracted/data/Perturbseq/cNMF_regulation/K562GW/*,
          extracted/data/Perturbseq/cNMF/K562GW/gene spectra
Outputs : results/mch_graph.json, results/mch_sign_prediction.csv
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "extracted" / "data"
RESULTS = ROOT / "results"

K = 60
TRAIT = "MCH"
GAMMA_HIT = 0.1  # |gamma| threshold for top trait-associated genes

# Program annotations from inspection of top loading genes, concordant
# with the paper's Supplementary Table 3.
PROGRAM_LABELS = {
    "P40": "Hemoglobin synthesis",
    "P4": "Cell cycle (S phase)",
    "P25": "Cell cycle (G2/M)",
    "P16": "p53 / cell-cycle arrest",
    "P28": "Erythroid membrane & heme",
    "P9": "Histone / chromatin",
    "P1": "Mitochondrial translation",
    "P33": "Endosome / actin",
    "P5": "Transcriptional regulation",
}


def annotate_program(p: str, spectra: pd.DataFrame) -> str:
    """Annotate a program by curated label, else its top loading genes."""
    if p in PROGRAM_LABELS:
        return PROGRAM_LABELS[p]
    top = spectra[p].nlargest(5)
    syms = [s for s in top.index.tolist() if isinstance(s, str)]
    return f"Program {p[1:]} (top: {', '.join(syms[:3])})"


def main() -> None:
    burden = pd.read_csv(RESULTS / "program_burden_effects.csv")
    reg = pd.read_csv(RESULTS / "program_regulator_correlations.csv")
    gamma = pd.read_csv(RESULTS / "gamma_table.csv")
    g = gamma[gamma.trait == TRAIT].set_index("ensg")["post_mean"]

    b = burden[burden.trait == TRAIT].set_index("program")
    r = reg[reg.trait == TRAIT].set_index("program")
    # data-driven selection: programs significant after Bonferroni on
    # either the burden-effect or the regulator-correlation axis
    sig = sorted(set(b[b.bonferroni_sig].index) | set(r[r.bonferroni_sig].index))
    print(f"selected programs for {TRAIT}: {sig}")

    # regulator effects on selected programs
    gencode = pd.read_csv(DATA / "gencode_v41_gname_gid_ALL_sorted_onlyID",
                          sep="\t", header=None, names=["ensg", "gene"])
    sym2ensg = dict(zip(gencode.gene, gencode.ensg))
    eff = {}
    for p in sig:
        i = int(p[1:])
        d = pd.read_csv(DATA / "Perturbseq" / "cNMF_regulation" / "K562GW"
                        / f"K60_program{i}_perturb_effects.txt",
                        sep="\t", usecols=["GENE", "lm_es"])
        d["ensg"] = d.GENE.map(sym2ensg)
        eff[p] = d.dropna().set_index("ensg")["lm_es"]
    E = pd.DataFrame(eff)

    common = E.index.intersection(g.index)
    G = g.loc[common]
    Ev = E.loc[common]

    # joint multiple regression (standardized)
    Xv = Ev.to_numpy()
    Xz = (Xv - Xv.mean(0)) / Xv.std(0)
    gz = ((G - G.mean()) / G.std()).to_numpy()
    Xd = np.column_stack([np.ones(len(gz)), Xz])
    coef, *_ = np.linalg.lstsq(Xd, gz, rcond=None)
    a = dict(zip(sig, coef[1:]))
    print("joint model coefficients (program -> MCH):",
          {p: round(v, 3) for p, v in a.items()})

    # direction prediction for top hits
    pred = Xz @ coef[1:]
    hits = G.abs() > GAMMA_HIT
    obs_sign = np.sign(G[hits])
    pred_sign = np.sign(pd.Series(pred, index=common)[hits])
    acc = (obs_sign == pred_sign).mean()
    n_hits = hits.sum()
    n_correct = int((obs_sign == pred_sign).sum())
    # permutation: shuffle gamma signs among hits
    rng = np.random.default_rng(7)
    null = [(np.sign(rng.permutation(G[hits].to_numpy())) == pred_sign.to_numpy()).mean()
            for _ in range(10_000)]
    p_perm = (np.sum(np.array(null) >= acc) + 1) / (len(null) + 1)
    print(f"direction prediction: {n_correct}/{n_hits} = {acc:.2%} "
          f"(permutation P = {p_perm:.2e}; paper: 43/59 = 73%, P = 5e-5)")

    pred_df = pd.DataFrame({
        "ensg": G[hits].index,
        "gene": G[hits].index.map(dict(zip(gencode.ensg, gencode.gene))),
        "gamma": G[hits].to_numpy(),
        "predicted": pd.Series(pred, index=common)[hits].to_numpy(),
        "correct": (obs_sign == pred_sign).to_numpy(),
    })
    pred_df.to_csv(RESULTS / "mch_sign_prediction.csv", index=False)

    # spectra for annotation
    sp = pd.read_csv(DATA / "Perturbseq" / "cNMF" / "K562GW"
                     / "cNMF_all.gene_spectra_score.k_60.dt_0_5.txt",
                     sep="\t", index_col=0).T
    sp.columns = [f"P{i}" for i in range(1, K + 1)]
    ensg2sym = dict(zip(gencode.ensg, gencode.gene))
    sp.index = sp.index.map(ensg2sym)

    # graph JSON
    nodes = [{"id": TRAIT, "type": "trait", "label": "Mean corpuscular haemoglobin"}]
    edges = []
    for p in sig:
        label = annotate_program(p, sp)
        nodes.append({"id": p, "type": "program", "label": label,
                      "mean_gamma_top100": float(b.loc[p, "mean_gamma_top100"]),
                      "regulator_r": float(r.loc[p, "r_pearson"])})
        edges.append({"source": p, "target": TRAIT,
                      "weight": float(a[p]),
                      "burden_sign": int(np.sign(b.loc[p, "mean_gamma_top100"]))})
    # top regulators per selected program (strongest |beta| among correct-sign genes)
    for p in sig:
        top_reg = Ev[p].reindex(G[hits].index).dropna().abs().nlargest(8).index
        for ensg in top_reg:
            gene = ensg2sym.get(ensg, ensg)
            nodes.append({"id": gene, "type": "gene",
                          "gamma": float(G[ensg]),
                          "correct": bool(np.sign(G[ensg]) == np.sign(pred[list(common).index(ensg)]))})
            edges.append({"source": gene, "target": p, "weight": float(Ev.loc[ensg, p])})
    # dedupe nodes
    seen, uniq = set(), []
    for nd in nodes:
        if nd["id"] not in seen:
            uniq.append(nd); seen.add(nd["id"])
    graph = {"trait": TRAIT, "nodes": uniq, "edges": edges,
             "model": {"n_hits": int(n_hits), "n_correct": n_correct,
                       "accuracy": float(acc), "permutation_p": float(p_perm)}}
    (RESULTS / "mch_graph.json").write_text(json.dumps(graph, indent=2))
    print(f"graph: {len(uniq)} nodes, {len(edges)} edges -> results/mch_graph.json")


if __name__ == "__main__":
    main()
