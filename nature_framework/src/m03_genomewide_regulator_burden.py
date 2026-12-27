"""Module 03 - Genome-wide regulator-burden correlations (Nature Fig. 3c-d).

Purpose
-------
Generalize the HBA1 analysis to every expressed gene y in K562: for each
trait, correlate the Perturb-seq regulatory effects beta_{x->y} with the
LoF burden effects gamma_x across all perturbed genes x. This
"regulator-burden correlation" identifies which genes sit in
trait-relevant regulatory networks:

  * Fig. 3c -- for MCH, the correlation should be maximal at y = HBA1.
  * Fig. 3d -- two-sided QQ plots of signed -log10(P) should show large
    excesses for the erythroid traits (MCH, RDW, IRF) and essentially
    null distributions for off-lineage controls (LYM, HDL).

Computation is fully vectorized with the Frisch-Waugh trick: both the
standardized beta columns and gamma are residualized on s_het, and the
partial regression coefficient on beta is recovered from the residual
correlation.

Inputs  : extracted/data/Perturbseq/geneLevel/K562GW/limma_logFC_sum.txt
          results/gamma_table.csv, results/shet_bins.csv
Outputs : results/genomewide_regulator_burden.csv
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "extracted" / "data"
RESULTS = ROOT / "results"

TRAITS = ["MCH", "RDW", "IRF", "LYM", "IGF1", "HDL"]


def residualize_on_shet(M: np.ndarray, shet: np.ndarray) -> np.ndarray:
    """Remove the linear effect of s_het (with intercept) from each column."""
    X = np.column_stack([np.ones(len(shet)), shet])
    beta, *_ = np.linalg.lstsq(X, M, rcond=None)
    return M - X @ beta


def main() -> None:
    gamma_tbl = pd.read_csv(RESULTS / "gamma_table.csv")
    shet = pd.read_csv(RESULTS / "shet_bins.csv").set_index("ensg")
    gencode = pd.read_csv(DATA / "gencode_v41_gname_gid_ALL_sorted_onlyID",
                          sep="\t", header=None, names=["ensg", "gene"])
    sym2ensg = dict(zip(gencode.gene, gencode.ensg))

    print("loading limma logFC matrix ...", flush=True)
    mat = pd.read_csv(DATA / "Perturbseq" / "geneLevel" / "K562GW" / "limma_logFC_sum.txt",
                      sep="\t", index_col=0).astype(np.float32)
    print(f"  matrix: {mat.shape[0]} genes x {mat.shape[1]} perturbations", flush=True)

    # align perturbation columns to gamma table via ENSG
    col_ensg = pd.Series(mat.columns.map(sym2ensg), index=mat.columns)
    keep = col_ensg.notna()
    mat = mat.loc[:, keep.to_numpy()]
    col_ensg = col_ensg[keep]
    col_ensg = col_ensg[~col_ensg.duplicated()]
    mat = mat.loc[:, col_ensg.index]

    shet_v = shet.reindex(col_ensg.to_numpy())["shet"].to_numpy()
    ok = np.isfinite(shet_v)
    mat = mat.loc[:, ok]
    col_ensg = col_ensg[ok]
    shet_v = shet_v[ok]
    gene_names = mat.index.to_numpy()  # target genes y (matrix rows)
    B = mat.to_numpy().T.copy()  # (n_pert, n_genes)
    del mat
    print(f"  aligned: {B.shape[0]} perturbations with s_het", flush=True)

    Bz = (B - B.mean(0)) / B.std(0)
    Bz_res = residualize_on_shet(Bz, shet_v)

    rows = pd.DataFrame({"target_gene": gene_names})
    n = B.shape[0]
    for trait in TRAITS:
        g = gamma_tbl[gamma_tbl.trait == trait].set_index("ensg")["post_mean"]
        gv = g.reindex(col_ensg.to_numpy())
        mask = np.isfinite(gv.to_numpy())
        gvz = ((gv - gv.mean()) / gv.std()).to_numpy()
        gvz[~mask] = np.nan
        # drop genes with missing gamma: restrict to complete cases
        idx = np.isfinite(gvz)
        gz = gvz[idx]
        Bs = Bz[idx]
        Br = Bz_res[idx]
        sh = shet_v[idx]
        # pearson r for every column
        r = (Bs * gz[:, None]).mean(0)  # already standardized -> mean of products
        # shet-adjusted: residualize gamma too, then refit slope
        gz_res = residualize_on_shet(gz[:, None], sh)[:, 0]
        denom = np.sqrt((Br**2).mean(0) * (gz_res**2).mean())
        r_adj = (Br * gz_res[:, None]).mean(0) / denom
        beta_adj = r_adj * np.sqrt((gz_res**2).mean() / (Br**2).mean(0))
        dof = idx.sum() - 3
        t_stat = r_adj * np.sqrt(dof / np.clip(1 - r_adj**2, 1e-12, None))
        p_adj = 2 * stats.t.sf(np.abs(t_stat), dof)
        rows[f"{trait}_r"] = r
        rows[f"{trait}_r_shet"] = r_adj
        rows[f"{trait}_beta_shet"] = beta_adj
        rows[f"{trait}_p_shet"] = p_adj
        print(f"{trait}: done (n={idx.sum()})", flush=True)

    rows.to_csv(RESULTS / "genomewide_regulator_burden.csv", index=False)
    # sanity: HBA1 should rank near the top for MCH
    ensg2sym = dict(zip(gencode.ensg, gencode.gene))
    rows["target_symbol"] = rows["target_gene"].map(ensg2sym)
    r_mch = rows["MCH_r_shet"]
    top = rows.assign(absr=r_mch.abs()).nlargest(10, "absr")[["target_symbol", "MCH_r_shet"]]
    print(top.to_string(index=False))
    hba1_ensg = sym2ensg["HBA1"]
    hba1_rank = (r_mch.abs() >= r_mch[rows.target_gene == hba1_ensg].iloc[0]).sum()
    print(f"HBA1 |r_shet| rank for MCH: {hba1_rank} / {len(rows)}")


if __name__ == "__main__":
    main()
