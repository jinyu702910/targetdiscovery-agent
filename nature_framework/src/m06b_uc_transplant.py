"""Module 06b - Transplanting regulators-to-programs-to-traits to UC:
T cell CRISPRa meets the UC disease signature.

Purpose
-------
Our novel extension of the Nature framework. The paper's central lesson
is that perturbation data must come from a *trait-relevant cell type*.
For UC we have exactly that: CRISPRa Perturb-seq in primary human T cells
(GSE190604, 73 targets) and the UC colon T cell disease signature
(Module 06a). We therefore compute, for the first time in this project:

1. **UC program regulator analysis** (analog of Fig. 4):
   P_UC = top UC-upregulated T cell genes (FDR < 0.05, top 100 by |log2FC|).
   beta_{x->P_UC} = mean CRISPRa effect of target x on program genes.
   regulator-disease correlation = corr_x(beta_{x->P_UC}, delta_x),
   where delta_x is the UC T cell log2FC of the target itself.

2. **Core gene analysis** (analog of Fig. 3a): for UC core genes
   (TNF, CXCL8, IL23A, IL17A), correlate beta_{x->core} with delta_x
   across all 73 perturbed targets.

3. **Disease alignment score** per target: correlation of the full
   transcriptomic CRISPRa footprint with the UC signature. Compare the
   resulting ranking with the agent's multi-evidence ranking
   (IL2 > CD27 > JAK2 > IL12B > TAGAP).

Sign convention: CRISPRa *activates* x (opposite of LoF knockdown).
A positive regulator-disease correlation means: targets that are
up-regulated in UC T cells tend, when activated, to further raise the
UC transcriptional program - consistent with a self-reinforcing
disease network.

Inputs  : omics_perturbation/.../observed_program_effects.csv.gz,
          results/uc_tcell_de.csv
Outputs : results/uc_regulator_disease.json,
          results/uc_target_alignment.csv
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
OMICS = ROOT.parent / "omics_perturbation"
RESULTS = ROOT / "results"

CORE_GENES = ["TNF", "CXCL8", "IL23A", "IL17A", "IL6"]
AGENT_TOP5 = ["IL2", "CD27", "JAK2", "IL12B", "TAGAP"]
N_PROGRAM = 100
N_PERM = 10_000

rng = np.random.default_rng(20260802)


def main() -> None:
    # ---- load CRISPRa beta matrix (73 targets x genes) ----
    pe = pd.read_csv(OMICS / "data" / "derived" / "perturbation_effects"
                     / "observed_program_effects.csv.gz")
    beta = pe.pivot_table(index="target_gene", columns="gene_symbol",
                          values="log2fc_vs_notarget")
    print(f"CRISPRa beta: {beta.shape[0]} targets x {beta.shape[1]} genes")

    de = pd.read_csv(RESULTS / "uc_tcell_de.csv").set_index("gene_symbol")
    common = beta.columns.intersection(de.index)
    B = beta[common]
    d = de.loc[common]
    print(f"common genes: {len(common)}")

    # ---- 1. UC program + regulator-disease correlation ----
    sig_up = d[(d.fdr_bh < 0.05) & (d.uc_log2fc > 0)]
    program = sig_up.uc_log2fc.abs().nlargest(N_PROGRAM).index
    beta_prog = B[program].mean(axis=1)  # beta_{x->P_UC} per target

    delta_x = d.uc_log2fc.reindex(beta_prog.index)
    ok = delta_x.notna()
    r_reg, p_reg = stats.pearsonr(beta_prog[ok], delta_x[ok])
    rho_reg, prho_reg = stats.spearmanr(beta_prog[ok], delta_x[ok])

    # permutation: is the correlation stronger than for random programs?
    gmean = B.mean(axis=1)  # mean effect on all genes (global activation bias)
    null = []
    prog_arr = B[program].to_numpy()
    all_arr = B.to_numpy()
    dx = delta_x[ok].to_numpy()
    bp = beta_prog[ok].to_numpy()
    for _ in range(N_PERM):
        cols = rng.choice(all_arr.shape[1], size=N_PROGRAM, replace=False)
        b_rand = all_arr[:, cols].mean(axis=1)[ok.to_numpy()]
        null.append(stats.pearsonr(b_rand, dx)[0])
    null = np.array(null)
    p_perm = (np.sum(np.abs(null) >= abs(r_reg)) + 1) / (N_PERM + 1)

    # ---- 2. core gene analyses ----
    core = {}
    for cg in CORE_GENES:
        if cg not in B.columns:
            continue
        b_cg = B[cg][ok]
        r, p = stats.pearsonr(b_cg, delta_x[ok])
        core[cg] = dict(r=float(r), p=float(p))

    # ---- 3. disease alignment per target ----
    dz = (d.uc_log2fc - d.uc_log2fc.mean()) / d.uc_log2fc.std()
    Bz = (B - B.mean(axis=1).to_numpy()[:, None])
    Bz = Bz.div(Bz.std(axis=1), axis=0)
    align = (Bz * dz.to_numpy()).mean(axis=1)
    align_df = pd.DataFrame({
        "target": align.index,
        "beta_uc_program": beta_prog,
        "delta_self": delta_x,
        "disease_alignment": align,
    }).sort_values("disease_alignment", ascending=False)
    align_df["alignment_rank"] = range(1, len(align_df) + 1)
    align_df.to_csv(RESULTS / "uc_target_alignment.csv", index=False)

    top5 = align_df.loc[align_df.target.isin(AGENT_TOP5)]
    summary = {
        "n_targets": int(len(align_df)),
        "n_program_genes": int(len(program)),
        "regulator_disease_correlation": {
            "pearson_r": float(r_reg), "pearson_p": float(p_reg),
            "spearman_rho": float(rho_reg), "spearman_p": float(prho_reg),
            "permutation_p_vs_random_programs": float(p_perm),
        },
        "core_gene_analyses": core,
        "agent_top5_alignment": top5[["target", "disease_alignment",
                                      "alignment_rank"]].to_dict("records"),
    }
    (RESULTS / "uc_regulator_disease.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
