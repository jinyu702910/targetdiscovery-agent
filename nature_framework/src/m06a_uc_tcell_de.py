"""Module 06a - UC disease signature: genome-wide DE in colon T cells (GSE125527).

Purpose
-------
The Nature framework needs a *directional, quantitative* gene-to-trait
effect (their gamma from LoF burden tests). For ulcerative colitis no
public gene-level LoF burden exists, so we compute the observational
analog from the disease tissue itself: the UC-vs-healthy differential
expression of every gene in colon-resident T cells, using donor-level
pseudobulk to avoid pseudoreplication.

Method
------
1. Sum UMI counts per gene per donor over T cells from rectal biopsies.
2. CPM-normalize; per gene compare 8 UC vs 8 healthy donors:
   log2FC = log2(mean CPM_UC / mean CPM_healthy) with pseudocount 0.5.
3. Welch t-test on donor-level log1p(CP10k); BH-FDR across genes.

Inputs  : omics_perturbation/data/raw/GSE125527/*
Outputs : nature_framework/results/uc_tcell_de.csv
"""

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

OMICS = Path(__file__).resolve().parents[2] / "omics_perturbation"
RAW = OMICS / "data" / "raw" / "GSE125527"
RESULTS = Path(__file__).resolve().parents[1] / "results"

TISSUE = "R"          # rectal (colon) biopsies
CELLTYPE = "T"        # T cells - the trait-relevant compartment for UC
PSEUDOCOUNT = 0.5


def main() -> None:
    md = pd.read_csv(RAW / "GSE125527_cell_metadata.csv.gz")
    md = md[(md.tissue_assignment == TISSUE) & (md.celltype == CELLTYPE)]
    print(f"cells kept: {len(md)} ({md.disease_assignment.value_counts().to_dict()})")

    with gzip.open(RAW / "GSE125527_cell_id_colnames.csv.gz", "rt") as f:
        barcodes = [l.strip() for l in f]
    with gzip.open(RAW / "GSE125527_gene_id_rownames.csv.gz", "rt") as f:
        genes = [l.strip() for l in f]
    bc2pos = {bc: i for i, bc in enumerate(barcodes)}
    md["col"] = md.cell_id.map(bc2pos)
    md = md.dropna(subset=["col"])
    md["col"] = md.col.astype(int)
    print(f"donors: UC={md[md.disease_assignment=='diseased'].patient_assignment.nunique()}, "
          f"healthy={md[md.disease_assignment=='healthy'].patient_assignment.nunique()}")

    # aggregate sparse triples into (gene, donor) sums
    keep_cols = set(md.col)
    col2donor = dict(zip(md.col, md.patient_assignment))
    donors = sorted(md.patient_assignment.unique())
    donor2pos = {d: i for i, d in enumerate(donors)}
    acc = np.zeros((len(genes), len(donors)), dtype=np.float64)
    with gzip.open(RAW / "GSE125527_UMI_cell_table_sparse.csv.gz", "rt") as f:
        next(f)  # header: row,col,value
        for line in f:
            r, c, v = line.rstrip().split(",")
            c = int(c) - 1  # 1-based -> 0-based
            if c in keep_cols:
                acc[int(r) - 1, donor2pos[col2donor[c]]] += float(v)
    print("pseudobulk matrix:", acc.shape, "total UMI:", int(acc.sum()))

    lib = acc.sum(0)
    cpm = acc / lib * 1e6
    donor_disease = md.drop_duplicates("patient_assignment").set_index(
        "patient_assignment").disease_assignment
    is_uc = donor_disease.loc[donors].eq("diseased").to_numpy()
    assert is_uc.sum() > 0 and (~is_uc).sum() > 0

    mean_uc = cpm[:, is_uc].mean(1)
    mean_hd = cpm[:, ~is_uc].mean(1)
    log2fc = np.log2((mean_uc + PSEUDOCOUNT) / (mean_hd + PSEUDOCOUNT))

    y = np.log1p(cpm / 100)  # log1p(CP10k) per donor
    t_stat, p_val = stats.ttest_ind(y[:, is_uc], y[:, ~is_uc], axis=1, equal_var=False)
    p_val = np.nan_to_num(p_val, nan=1.0)
    fdr = multipletests(p_val, method="fdr_bh")[1]

    out = pd.DataFrame({
        "gene_symbol": genes,
        "mean_cpm_uc": mean_uc, "mean_cpm_healthy": mean_hd,
        "uc_log2fc": log2fc, "welch_t": t_stat, "p_value": p_val, "fdr_bh": fdr,
    }).sort_values("uc_log2fc", ascending=False)
    out.to_csv(RESULTS / "uc_tcell_de.csv", index=False)
    n_up = ((out.fdr_bh < 0.05) & (out.uc_log2fc > 0)).sum()
    n_dn = ((out.fdr_bh < 0.05) & (out.uc_log2fc < 0)).sum()
    print(f"FDR<0.05: {n_up} up, {n_dn} down in UC colon T cells")
    print(out.head(10)[["gene_symbol", "uc_log2fc", "fdr_bh"]].to_string(index=False))


if __name__ == "__main__":
    main()
