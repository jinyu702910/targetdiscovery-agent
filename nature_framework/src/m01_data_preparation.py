"""Module 01 - Data preparation for the regulators-to-programs-to-traits framework.

Purpose
-------
Build the tidy gene-level input tables used by all downstream modules:

1. gamma: GeneBayes posterior mean LoF burden effect sizes (directional
   gene-to-trait effects) for the three focal erythroid traits
   (MCH, RDW, IRF) and a panel of control traits (lymphocyte count,
   eosinophil percentage, IGF-1, HDL cholesterol, BMI).
2. Gene identifier mapping (GENCODE v41 ENSG <-> symbol).
3. Selective constraint (s_het) decile bins used for matched permutation.

Inputs  : nature_framework/extracted/data/... (Zenodo 10.5281/zenodo.14751877)
Outputs : nature_framework/results/gamma_table.csv
          nature_framework/results/shet_bins.csv

Reference: Ota, Spence et al., Nature 650, 399-408 (2026).
"""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "extracted" / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

# Backman_2021 trait IDs (see data/Backman_Niele_corresp_all)
TRAITS = {
    "MCH": 86,   # Mean corpuscular haemoglobin        (focal, erythroid)
    "RDW": 88,   # Red cell distribution width         (focal, erythroid)
    "IRF": 106,  # Immature reticulocyte fraction      (focal, erythroid)
    "LYM": 93,   # Lymphocyte count                    (negative control)
    "IGF1": 133, # Insulin-like growth factor 1        (broad-signal control)
    "HDL": 132,  # HDL cholesterol                     (off-lineage control)
    "BMI": 31,   # Body mass index                     (off-lineage control)
}


def load_gamma(trait_id: int) -> pd.DataFrame:
    """Load GeneBayes posterior estimates for one trait.

    Infinite posterior means are clipped to the finite extremes exactly as
    in the original R pipeline (code/Figure3/1_gamma_beta_cor.R).
    """
    path = DATA / "LoF" / "GeneBayes_posterior" / f"Backman_2021_{trait_id}.per_gene_estimates.tsv"
    df = pd.read_csv(path, sep="\t", usecols=["ensg", "post_mean", "lower_95", "upper_95"])
    finite = np.isfinite(df["post_mean"])
    df.loc[df["post_mean"] == np.inf, "post_mean"] = df.loc[finite, "post_mean"].max()
    df.loc[df["post_mean"] == -np.inf, "post_mean"] = df.loc[finite, "post_mean"].min()
    return df


def main() -> None:
    # GENCODE v41 ENSG -> symbol mapping
    gencode = pd.read_csv(
        DATA / "gencode_v41_gname_gid_ALL_sorted_onlyID",
        sep="\t", header=None, names=["ensg", "gene"],
    ).drop_duplicates("ensg")

    frames = []
    for name, tid in TRAITS.items():
        g = load_gamma(tid)
        g["trait"] = name
        frames.append(g)
        print(f"{name:5s} Backman_2021_{tid:<4d} genes={len(g):5d} "
              f"gamma range [{g.post_mean.min():+.3f}, {g.post_mean.max():+.3f}]")

    gamma = pd.concat(frames, ignore_index=True).merge(gencode, on="ensg", how="left")
    gamma.to_csv(RESULTS / "gamma_table.csv", index=False)

    shet = pd.read_csv(DATA / "shet_10bins.txt", sep="\t")
    shet[["ensg", "shet", "shet_BIN"]].to_csv(RESULTS / "shet_bins.csv", index=False)

    print(f"\ngamma_table.csv : {gamma.shape[0]} rows x {gamma.shape[1]} cols "
          f"({gamma.trait.nunique()} traits)")
    print(f"shet_bins.csv   : {shet.shape[0]} genes in {shet.shet_BIN.nunique()} bins")


if __name__ == "__main__":
    main()
