# -*- coding: utf-8 -*-
"""
observed_perturbation_effects.py
================================
GSE190604(原代人 T 细胞 CRISPRa Perturb-seq)实测扰动效应分析。

科学问题
--------
对每个 CRISPRa 靶基因 g,回答:
  "携带 g 的 guide 的 T 细胞,与携带 NO-TARGET 对照 guide 的 T 细胞相比,
   g 自身(以及全转录组)的表达改变了多少?方向、效应量、不确定性是什么?"

方法(自己实现,不依赖现成扰动分析包)
------------------------------------
1. 只使用 num_features == 1 的 single-guide 细胞(与 pilot QC 口径一致)。
2. 按 guide 的 target_gene 分组,NO-TARGET 为对照组。
3. 表达量标准化为 CPM(counts per million)后取 log1p:
     x_norm[i, g] = log1p( count[i, g] / library_size[i] * 1e4 )
   (乘以 1e4 是单细胞领域惯例,即 "CP10k"。)
4. 靶基因自身效应(activation efficacy):
     log2FC = log2( mean_CPM(target 组) / mean_CPM(NO-TARGET 组) )
   不确定性: 对细胞做 1000 次 bootstrap 重抽样,取 95% 置信区间;
   显著性: 对 per-cell log1p(CP10k) 做 Welch t 检验,73 个靶点内 BH-FDR 校正。
5. 全转录组 program 效应: 每个靶点 × 每个基因的 log2FC 表(供下游 cNMF/program 分析)。

输入(data/raw/GSE190604/):
  - GSE190604_matrix.mtx.gz   36755 基因 x 103805 细胞, CellRanger 稀疏矩阵
  - GSE190604_features.tsv.gz 基因注释 (ensembl, symbol, feature_type)
  - GSE190604_barcodes.tsv.gz 细胞条码
  - GSE190604_cellranger-guidecalls-aggregated-unfiltered.txt.gz  guide 分配

输出(data/derived/perturbation_effects/):
  - observed_target_effects.csv          每个靶点的方向/效应量/CI/FDR/QC
  - observed_program_effects.csv.gz      靶点 x 全基因 log2FC
  - evidence_records.perturbation.jsonl  统一证据合同记录
"""

import gzip
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io as sio
from scipy import stats
from statsmodels.stats.multitest import multipletests

# ---------------------------------------------------------------- 配置
PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = PROJECT_ROOT / "data" / "raw" / "GSE190604"
OUT_DIR = PROJECT_ROOT / "data" / "derived" / "perturbation_effects"
OUT_DIR.mkdir(parents=True, exist_ok=True)

TIER_A = ["IL2", "TAGAP", "CD27", "FOSB", "GATA3"]   # handoff v1 的 5 个 Tier A
MIN_CELLS_PER_TARGET = 100      # 组内细胞数下限(QC)
MIN_UMI_PER_CELL = 500          # 细胞测序深度下限(QC)
N_BOOTSTRAP = 1000
RANDOM_SEED = 20260801
PSEUDOCOUNT = 0.5               # 避免 log2(0) 的伪计数(单位: CPM)

TRACE = []  # 运行 Trace,最后落盘


def log_step(step: str, status: str, **kv):
    rec = {"ts": time.strftime("%Y-%m-%dT%H:%M:%S"), "step": step,
           "status": status, **kv}
    TRACE.append(rec)
    print(f"[{rec['ts']}] {step}: {status} {kv}", flush=True)


# ---------------------------------------------------------------- 1. guide 分配
def load_guide_calls():
    """读取 guide 分配表;只保留 single-guide 细胞。
    feature_call 形如 'CD27-1'(靶基因-guide序号)或 'NO-TARGET-3'。"""
    df = pd.read_csv(RAW_DIR / "GSE190604_cellranger-guidecalls-aggregated-unfiltered.txt.gz",
                     sep="\t")
    df = df[df["num_features"] == 1].copy()
    df["target_gene"] = df["feature_call"].str.replace(r"-\d+$", "", regex=True)
    log_step("load_guide_calls", "ok",
             single_guide_cells=len(df), n_guides=df["feature_call"].nunique(),
             n_targets=df.loc[df["target_gene"] != "NO-TARGET", "target_gene"].nunique())
    return df[["cell_barcode", "target_gene"]]


# ---------------------------------------------------------------- 2. 表达矩阵
def load_matrix():
    """读取 CellRanger mtx;返回 CSC 稀疏矩阵 + 基因 symbol 列表 + 条码列表。
    36755 x 103805, ~2.6 亿非零, int32 CSC 约占 2.1 GB 内存。"""
    t0 = time.time()
    with gzip.open(RAW_DIR / "GSE190604_matrix.mtx.gz", "rb") as f:
        mat = sio.mmread(f)                       # COO
    mat = mat.tocsc().astype(np.float64)          # 列(细胞)操作快
    with gzip.open(RAW_DIR / "GSE190604_features.tsv.gz", "rt") as f:
        feats = [line.rstrip("\n").split("\t") for line in f]
    genes = pd.DataFrame(feats, columns=["ensembl", "symbol", "feature_type"])
    with gzip.open(RAW_DIR / "GSE190604_barcodes.tsv.gz", "rt") as f:
        barcodes = [line.rstrip("\n") for line in f]
    assert mat.shape == (len(genes), len(barcodes)), (mat.shape, len(genes), len(barcodes))
    log_step("load_matrix", "ok", shape=mat.shape, nnz=mat.nnz,
             seconds=round(time.time() - t0, 1))
    return mat, genes, barcodes


# ---------------------------------------------------------------- 3. 组间效应
def group_gene_sums(mat_csc, col_idx):
    """对选中的细胞列求每个基因的总 counts。返回 (n_genes,) 向量。"""
    sub = mat_csc[:, col_idx]
    return np.asarray(sub.sum(axis=1)).ravel()


def welch_t_on_cells(mat_csr, gene_row, idx_a, idx_b, lib_a, lib_b):
    """对单个基因,比较两组细胞的 log1p(CP10k) 表达, Welch t 检验。"""
    xa = np.asarray(mat_csr[gene_row, idx_a].todense()).ravel()
    xb = np.asarray(mat_csr[gene_row, idx_b].todense()).ravel()
    ya = np.log1p(xa / lib_a * 1e4)
    yb = np.log1p(xb / lib_b * 1e4)
    t, p = stats.ttest_ind(ya, yb, equal_var=False)
    return float(t), float(p), float(ya.mean()), float(yb.mean())


def bootstrap_log2fc(counts_a, lib_a, counts_b, lib_b, rng):
    """对 pooled-CPM log2FC 做细胞级 bootstrap,返回 95% CI。
    估计量必须与点估计一致: pooled CPM = sum(counts)/sum(lib), 而不是 mean(counts/lib)。
    每次重抽样: 组内有放回抽取细胞 → 重算 pooled CPM → log2FC。"""
    na, nb = len(lib_a), len(lib_b)
    boots = np.empty(N_BOOTSTRAP)
    for b in range(N_BOOTSTRAP):
        ia = rng.integers(0, na, na)
        ib = rng.integers(0, nb, nb)
        mu_a = counts_a[ia].sum() / lib_a[ia].sum() * 1e6
        mu_b = counts_b[ib].sum() / lib_b[ib].sum() * 1e6
        boots[b] = np.log2((mu_a + PSEUDOCOUNT) / (mu_b + PSEUDOCOUNT))
    return float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


# ---------------------------------------------------------------- 主流程
def main():
    guides = load_guide_calls()
    mat, genes, barcodes = load_matrix()
    mat_csr = mat.tocsr()   # 行(基因)操作用
    rng = np.random.default_rng(RANDOM_SEED)

    # 条码 → 列号
    bc2col = {bc: j for j, bc in enumerate(barcodes)}
    guides = guides[guides["cell_barcode"].isin(bc2col)]
    guides["col"] = guides["cell_barcode"].map(bc2col)

    # 细胞测序深度 + QC
    lib_all = np.asarray(mat.sum(axis=0)).ravel()
    guides["lib"] = lib_all[guides["col"].values]
    guides = guides[guides["lib"] >= MIN_UMI_PER_CELL]
    log_step("cell_qc", "ok",
             cells_after_umi_filter=len(guides), min_umi=MIN_UMI_PER_CELL)

    # 分组
    groups = {g: d["col"].values for g, d in guides.groupby("target_gene")}
    ctrl_idx = groups.pop("NO-TARGET")
    lib_ctrl = lib_all[ctrl_idx]
    ctrl_sums = group_gene_sums(mat, ctrl_idx)          # 对照组逐基因总 counts
    ctrl_mean_cpm = ctrl_sums / lib_ctrl.sum() * 1e6

    # 只保留 5 个 Tier A 必须成功;其余靶点一并计算
    targets = sorted(groups.keys())
    records, program_rows = [], []
    gene_sym = genes["symbol"].values
    gene_row = {s: i for i, s in enumerate(gene_sym)}

    for tgene in targets:
        idx = groups[tgene]
        n_cells = len(idx)
        if n_cells < MIN_CELLS_PER_TARGET:
            log_step("target_skip", "too_few_cells", target=tgene, n=n_cells)
            continue
        lib_t = lib_all[idx]
        sums_t = group_gene_sums(mat, idx)
        mean_cpm_t = sums_t / lib_t.sum() * 1e6

        # ---- 全转录组 program log2FC(供下游)
        prog = np.log2((mean_cpm_t + PSEUDOCOUNT) / (ctrl_mean_cpm + PSEUDOCOUNT))
        program_rows.append(pd.DataFrame({
            "target_gene": tgene, "gene_symbol": gene_sym,
            "log2fc_vs_notarget": prog,
        }))

        # ---- 靶基因自身效应(CRISPRa 是否成功激活)
        if tgene in gene_row:
            r = gene_row[tgene]
            mu_t, mu_c = float(mean_cpm_t[r]), float(ctrl_mean_cpm[r])
            log2fc = float(np.log2((mu_t + PSEUDOCOUNT) / (mu_c + PSEUDOCOUNT)))
            cnt_t = np.asarray(mat_csr[r, idx].todense()).ravel()
            cnt_c = np.asarray(mat_csr[r, ctrl_idx].todense()).ravel()
            tstat, pval, mnorm_t, mnorm_c = welch_t_on_cells(
                mat_csr, r, idx, ctrl_idx, lib_t, lib_ctrl)
            ci_lo, ci_hi = bootstrap_log2fc(cnt_t, lib_t, cnt_c, lib_ctrl, rng)
            det_t = float((cnt_t > 0).mean())
            det_c = float((cnt_c > 0).mean())
        else:
            log2fc = tstat = pval = ci_lo = ci_hi = np.nan
            mu_t = mu_c = det_t = det_c = np.nan
            log_step("target_gene_missing", "warn", target=tgene)

        records.append({
            "target_gene": tgene,
            "tier_a": tgene in TIER_A,
            "n_cells": n_cells,
            "n_ctrl_cells": len(ctrl_idx),
            "target_mean_cpm": mu_t,
            "ctrl_mean_cpm": mu_c,
            "log2fc_target_gene": log2fc,
            "ci95_lo": ci_lo, "ci95_hi": ci_hi,
            "welch_t": tstat, "p_value": pval,
            "detection_rate_target": det_t,
            "detection_rate_ctrl": det_c,
        })
        log_step("target_effect", "ok", target=tgene, n=n_cells,
                 log2fc=round(log2fc, 3) if log2fc == log2fc else None)

    res = pd.DataFrame(records)
    # BH-FDR(仅对成功检验的行)
    ok = res["p_value"].notna()
    res.loc[ok, "fdr_bh"] = multipletests(res.loc[ok, "p_value"], method="fdr_bh")[1]
    res["direction"] = np.where(res["log2fc_target_gene"] > 0, "up", "down")
    res["qc_flags"] = np.where(res["n_cells"] < 300, "low_cell_count;", "")
    res = res.sort_values("log2fc_target_gene", ascending=False)

    out1 = OUT_DIR / "observed_target_effects.csv"
    res.to_csv(out1, index=False)
    prog_all = pd.concat(program_rows, ignore_index=True)
    out2 = OUT_DIR / "observed_program_effects.csv.gz"
    prog_all.to_csv(out2, index=False, compression="gzip")

    # ---- 统一证据合同记录
    ev_path = OUT_DIR / "evidence_records.perturbation.jsonl"
    with open(ev_path, "w", encoding="utf-8") as f:
        for _, r in res.iterrows():
            ev = {
                "evidence_class": "observed_perturbation",
                "claim": (f"CRISPRa activation of {r['target_gene']} in primary human T cells "
                          f"changes its own expression by log2FC={r['log2fc_target_gene']:.3f} "
                          f"(direction={r['direction']})"),
                "source_uri": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190604",
                "assay": "CRISPRa Perturb-seq",
                "context": {"species": "human", "cell_type": "primary T cell",
                            "comparison": f"{r['target_gene']}-guide vs NO-TARGET-guide"},
                "effect": {"log2fc": r["log2fc_target_gene"],
                           "ci95": [r["ci95_lo"], r["ci95_hi"]],
                           "fdr_bh": r.get("fdr_bh"),
                           "n_cells": int(r["n_cells"])},
                "quality_flags": (r["qc_flags"] +
                                  "CRISPRa_is_activation_not_inhibition;"
                                  "pooled_donors_not_separable").strip(";"),
                "tool_run_id": f"obspert-{int(time.time())}",
            }
            f.write(json.dumps(ev, ensure_ascii=False) + "\n")

    log_step("write_outputs", "ok",
             target_effects=str(out1), program_effects=str(out2),
             evidence=str(ev_path), n_targets=len(res))

    with open(OUT_DIR / "run_trace.json", "w", encoding="utf-8") as f:
        json.dump(TRACE, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
