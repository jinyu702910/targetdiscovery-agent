"""Module 04 - Program-level trait associations (Nature Fig. 4c-e replication).

Purpose
-------
For each of the 60 cNMF programs discovered in the K562 genome-wide
Perturb-seq experiment, compute two complementary statistics per trait:

1. **Program burden effect** -- the mean GeneBayes gamma of the top-100
   loading genes of the program. Significance is assessed against 10,000
   random gene sets matched for selective-constraint (s_het) deciles,
   following the original pipeline (code/Figure4/1_burden_program_regulators_test.R).

2. **Regulator-burden correlation** -- the Pearson correlation, across all
   perturbed genes x, between the perturbation effect on program activity
   (beta_{x->P}, from cNMF_regulation linear models) and the LoF burden
   effect gamma_x. A shet-adjusted linear model
   (gamma ~ beta + s_het, both standardized) is reported alongside.

A positive program burden effect means LoF of program genes represses the
trait; a positive regulator-burden correlation means up-regulation of the
program promotes the trait.

Inputs  : extracted/data/Perturbseq/cNMF/... spectra,
          extracted/data/Perturbseq/cNMF_regulation/K562GW/...,
          results/gamma_table.csv, results/shet_bins.csv
Outputs : results/program_burden_effects.csv
          results/program_regulator_correlations.csv
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "extracted" / "data"
RESULTS = ROOT / "results"

K = 60
TOP_N = 100
N_PERM = 10_000
TRAITS = ["MCH", "RDW", "IRF", "LYM", "IGF1", "HDL"]

rng = np.random.default_rng(20260802)


def load_spectra() -> pd.DataFrame:
    """cNMF gene spectra (programs x genes), transposed to genes x programs."""
    sp = pd.read_csv(
        DATA / "Perturbseq" / "cNMF" / "K562GW" / "cNMF_all.gene_spectra_score.k_60.dt_0_5.txt",
        sep="\t", index_col=0,
    )
    sp = sp.T
    sp.columns = [f"P{i}" for i in range(1, K + 1)]
    sp.index.name = "ensg"
    return sp


def load_program_effects() -> pd.DataFrame:
    """Perturbation effects on program activity: genes x programs (beta_{x->P})."""
    frames = []
    for i in range(1, K + 1):
        f = DATA / "Perturbseq" / "cNMF_regulation" / "K562GW" / f"K60_program{i}_perturb_effects.txt"
        d = pd.read_csv(f, sep="\t", usecols=["GENE", "lm_es"]).rename(columns={"lm_es": f"P{i}"})
        frames.append(d.set_index("GENE"))
    return pd.concat(frames, axis=1)


def shet_matched_permutation(gamma: pd.Series, bins: pd.Series, top_genes: list[str]) -> tuple[float, float]:
    """Two-sided permutation P for the mean gamma of top program genes.

    Random sets reuse the exact s_het-bin composition of the top genes,
    matching the original R implementation. Fully vectorized: one strided
    gather of shape (N_PERM, TOP_N) per program.
    """
    observed = gamma.loc[top_genes].mean()
    counts = bins.loc[top_genes].value_counts()
    gamma_vals = gamma.to_numpy()
    gene_pos = pd.Series(np.arange(len(gamma)), index=gamma.index)
    sampled_means = np.empty(N_PERM)
    # draw (N_PERM, count) random genes per bin, then average across bins
    accum = np.zeros(N_PERM)
    total = 0
    for b, c in counts.items():
        pool = gene_pos[bins[bins == b].index].to_numpy()
        idx = rng.integers(0, len(pool), size=(N_PERM, c))
        accum += gamma_vals[pool[idx]].sum(axis=1)
        total += c
    sampled_means = accum / total
    rank_low = 1 + int(np.sum(sampled_means < observed))
    p1 = rank_low / (N_PERM + 1) * 2
    p2 = (N_PERM + 2 - rank_low) / (N_PERM + 1) * 2
    return observed, min(p1, p2)


def main() -> None:
    gamma_tbl = pd.read_csv(RESULTS / "gamma_table.csv")
    shet = pd.read_csv(RESULTS / "shet_bins.csv").set_index("ensg")
    spectra = load_spectra()
    prog_eff = load_program_effects()

    gencode = pd.read_csv(DATA / "gencode_v41_gname_gid_ALL_sorted_onlyID",
                          sep="\t", header=None, names=["ensg", "gene"])
    sym2ensg = dict(zip(gencode.gene, gencode.ensg))

    burden_rows, reg_rows = [], []
    for trait in TRAITS:
        g = gamma_tbl[gamma_tbl.trait == trait].set_index("ensg")["post_mean"]

        # ---- program burden effects (top-100 loading genes) ----
        common = spectra.index.intersection(g.index).intersection(shet.index)
        gs, sp, sh = g.loc[common], spectra.loc[common], shet.loc[common, "shet_BIN"]
        for p in range(1, K + 1):
            top = sp[f"P{p}"].nlargest(TOP_N).index.tolist()
            mean_g, p_val = shet_matched_permutation(gs, sh, top)
            burden_rows.append(dict(trait=trait, program=f"P{p}",
                                    mean_gamma_top100=mean_g, perm_p=p_val))
        print(f"{trait}: program burden effects done")

        # ---- regulator-burden correlations ----
        pe = prog_eff.copy()
        pe["ensg"] = pe.index.map(sym2ensg)
        pe = pe.dropna(subset=["ensg"]).set_index("ensg")
        common = pe.index.intersection(g.index).intersection(shet.index)
        gv = g.loc[common]
        shv = shet.loc[common, "shet"].to_numpy()
        for p in range(1, K + 1):
            bv = pe.loc[common, f"P{p}"].to_numpy()
            ok = np.isfinite(bv) & np.isfinite(gv.to_numpy())
            r, pr = stats.pearsonr(bv[ok], gv.to_numpy()[ok])
            # shet-adjusted: residualize standardized gamma and beta on s_het
            bz = (bv[ok] - bv[ok].mean()) / bv[ok].std()
            gz = (gv.to_numpy()[ok] - gv.to_numpy()[ok].mean()) / gv.to_numpy()[ok].std()
            sz = shv[ok]
            X = np.column_stack([np.ones(ok.sum()), bz, sz])
            coef, *_ = np.linalg.lstsq(X, gz, rcond=None)
            resid = gz - X @ coef
            dof = ok.sum() - 3
            sigma2 = (resid @ resid) / dof
            XtX_inv = np.linalg.inv(X.T @ X)
            se = np.sqrt(sigma2 * XtX_inv[1, 1])
            t_stat = coef[1] / se
            p_adj = 2 * stats.t.sf(abs(t_stat), dof)
            reg_rows.append(dict(trait=trait, program=f"P{p}", n_genes=int(ok.sum()),
                                 r_pearson=r, p_pearson=pr,
                                 beta_shet=coef[1], p_shet=p_adj))
        print(f"{trait}: regulator-burden correlations done")

    burden = pd.DataFrame(burden_rows)
    burden["bonferroni_sig"] = burden.perm_p < 0.05 / K
    burden.to_csv(RESULTS / "program_burden_effects.csv", index=False)

    reg = pd.DataFrame(reg_rows)
    reg["signed_neglog10p"] = np.sign(reg.r_pearson) * -np.log10(reg.p_pearson.clip(lower=1e-300))
    reg["bonferroni_sig"] = reg.p_pearson < 0.05 / K
    reg.to_csv(RESULTS / "program_regulator_correlations.csv", index=False)

    for trait in TRAITS:
        b = burden[burden.trait == trait]
        r = reg[reg.trait == trait]
        print(f"{trait}: burden-sig={b.bonferroni_sig.sum():2d}/60  "
              f"regulator-sig={r.bonferroni_sig.sum():2d}/60")


if __name__ == "__main__":
    main()
