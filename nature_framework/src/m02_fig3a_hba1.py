"""Module 02 - Gene effects on MCH are predicted by regulatory effects on HBA1
(Nature Fig. 3a replication).

Purpose
-------
The paper's proof-of-concept: if K562 Perturb-seq is relevant for
interpreting MCH, then genes that regulate HBA1 (the adult haemoglobin
subunit abundantly expressed in K562) should also be associated with MCH,
and the direction should be predictable: positive regulators of HBA1
(knockdown decreases HBA1, beta_{x->HBA1} > 0) should themselves repress
MCH (gamma_x > 0 means LoF represses the trait).

We therefore regress, across all perturbed genes x,

    gamma_x ~ beta_{x->HBA1} + s_het_x

with both gamma and beta standardized, and also compute the plain Pearson
correlation. Expected replication target: beta-coefficient ~= 0.052,
P ~= 3e-7 (Fig. 3a).

Inputs  : extracted/data/Perturbseq/geneLevel/K562GW/limma_logFC_sum.txt
          results/gamma_table.csv, results/shet_bins.csv
Outputs : results/fig3a_hba1_mch.csv
          results/fig3a_summary.json
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "extracted" / "data"
RESULTS = ROOT / "results"

TARGET = "HBA1"
TRAIT = "MCH"


def load_beta_column(matrix_path: Path, row_gene: str) -> pd.Series:
    """Extract beta_{x->row_gene}: one row of the limma logFC matrix.

    Rows are expressed genes (targets y), columns are perturbations (x).
    Streaming line scan keeps memory flat for the 1.6 GB file.
    """
    with open(matrix_path) as f:
        header = f.readline().rstrip("\n").split("\t")
        perturbations = header[1:]
        for line in f:
            if line.startswith(row_gene + "\t"):
                vals = np.fromstring(line[len(row_gene) + 1:], sep="\t")
                return pd.Series(vals, index=perturbations, name=row_gene)
    raise KeyError(f"{row_gene} not found in {matrix_path.name}")


def main() -> None:
    gamma = pd.read_csv(RESULTS / "gamma_table.csv")
    g = gamma[gamma.trait == TRAIT].set_index("ensg")["post_mean"]
    shet = pd.read_csv(RESULTS / "shet_bins.csv").set_index("ensg")
    gencode = pd.read_csv(DATA / "gencode_v41_gname_gid_ALL_sorted_onlyID",
                          sep="\t", header=None, names=["ensg", "gene"])
    sym2ensg = dict(zip(gencode.gene, gencode.ensg))

    target_ensg = sym2ensg[TARGET]  # matrix rows are ENSG ids
    beta = load_beta_column(DATA / "Perturbseq" / "geneLevel" / "K562GW" / "limma_logFC_sum.txt", target_ensg)
    beta.index.name = "perturbation"
    df = pd.DataFrame({"beta": beta})
    df["ensg"] = df.index.map(sym2ensg)
    df = df.dropna(subset=["ensg"]).set_index("ensg")
    df = df[df.index != sym2ensg.get(TARGET)]  # exclude self-regulation
    df = df.join(g.rename("gamma"), how="inner").join(shet[["shet"]], how="inner")

    # Pearson on standardized values (as in the R pipeline)
    r, p_pear = stats.pearsonr(df.beta, df.gamma)
    bz = (df.beta - df.beta.mean()) / df.beta.std()
    gz = (df.gamma - df.gamma.mean()) / df.gamma.std()
    X = np.column_stack([np.ones(len(df)), bz, df.shet])
    coef, *_ = np.linalg.lstsq(X, gz, rcond=None)
    resid = gz - X @ coef
    dof = len(df) - 3
    sigma2 = resid @ resid / dof
    se = np.sqrt(sigma2 * np.linalg.inv(X.T @ X)[1, 1])
    p_adj = 2 * stats.t.sf(abs(coef[1] / se), dof)

    df.to_csv(RESULTS / "fig3a_hba1_mch.csv")
    summary = dict(
        target=TARGET, trait=TRAIT, n_perturbed_genes=len(df),
        beta_coef_shet_adjusted=float(coef[1]), p_shet_adjusted=float(p_adj),
        r_pearson=float(r), p_pearson=float(p_pear),
        paper_reference=dict(beta_coef=0.052, p=3e-7),
    )
    (RESULTS / "fig3a_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
