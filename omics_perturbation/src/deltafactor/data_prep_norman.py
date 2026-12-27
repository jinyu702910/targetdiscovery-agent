# -*- coding: utf-8 -*-
"""
data_prep_norman.py
===================
GSE133344 (Norman et al. 2019, K562 CRISPRa Perturb-seq) → DeltaFactor 模型输入。

数据处理(与 pilot QC 口径完全一致):
1. 细胞过滤: good_coverage == True 且 number_of_cells == 1 (clean benchmark)。
2. 条件解析: guide_identity 形如 "ARID1A_NegCtrl0__ARID1A_NegCtrl0";
   两个 NegCtrl → control; 一个 → single_gene; 零个 → combination。
3. 文库大小 = 细胞总 UMI; 高变基因(HVG)按离差(方差/均值)选 top-N。
4. 输出未压缩 npz: 原始 counts (float32, cells x HVG)、lib_size、条件标签、基因表。

为什么存原始 counts 而不是归一化值:
归一化策略是模型实验的一部分(以后要换),原始数据只处理一次,可复现。
"""
import gzip
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io as sio

PROJECT_ROOT = Path(__file__).resolve().parents[2]
RAW = PROJECT_ROOT / "data" / "raw" / "GSE133344"
OUT = PROJECT_ROOT / "data" / "derived" / "deltafactor_input"
OUT.mkdir(parents=True, exist_ok=True)

N_HVG = 5000
MIN_GENE_MEAN = 0.01   # counts/细胞的均值下限, 过滤几乎不表达的基因
MIN_DETECTION = 0.005  # 至少在 0.5% 细胞中检出, 排除罕见"爆发基因"


def log(step, **kv):
    print(f"[{time.strftime('%H:%M:%S')}] {step}: {kv}", flush=True)


def load_identities():
    df = pd.read_csv(RAW / "GSE133344_filtered_cell_identities.csv.gz")
    df = df[(df["good_coverage"] == True) & (df["number_of_cells"] == 1)].copy()
    cond = df["guide_identity"].astype(str).str.split("__", n=1, expand=True)[0]
    parts = cond.str.split("_", expand=True)
    assert parts.shape[1] == 2, "condition labels should split into exactly 2 parts"
    df["target_a"], df["target_b"] = parts[0], parts[1]
    ctrl_a = df["target_a"].str.fullmatch(r"NegCtrl\d+")
    ctrl_b = df["target_b"].str.fullmatch(r"NegCtrl\d+")
    df["condition_type"] = np.select(
        [ctrl_a & ctrl_b, ctrl_a ^ ctrl_b, ~ctrl_a & ~ctrl_b],
        ["control", "single_gene", "combination"], default="malformed")
    df["target_gene"] = np.where(ctrl_a, df["target_b"],
                                 np.where(ctrl_b, df["target_a"], ""))
    # 组合标签按字母序固定, 与 pilot 一致
    ordered = np.sort(df[["target_a", "target_b"]].astype(str).to_numpy(), axis=1)
    df["combo_label"] = ordered[:, 0] + "+" + ordered[:, 1]
    df["biological_condition"] = np.select(
        [df["condition_type"].eq("control"),
         df["condition_type"].eq("single_gene"),
         df["condition_type"].eq("combination")],
        ["control", df["target_gene"], df["combo_label"]], default="malformed")
    log("identities", cells=len(df),
        types=df["condition_type"].value_counts().to_dict())
    return df


def main():
    t0 = time.time()
    ident = load_identities()

    with gzip.open(RAW / "GSE133344_filtered_genes.tsv.gz", "rt") as f:
        genes = pd.DataFrame([l.rstrip("\n").split("\t") for l in f],
                             columns=["ensembl", "symbol"])
    with gzip.open(RAW / "GSE133344_filtered_barcodes.tsv.gz", "rt") as f:
        barcodes = [l.rstrip("\n") for l in f]
    bc2col = {bc: j for j, bc in enumerate(barcodes)}
    ident = ident[ident["cell_barcode"].isin(bc2col)]
    ident["col"] = ident["cell_barcode"].map(bc2col)
    ident = ident.sort_values("col").reset_index(drop=True)
    log("match_barcodes", matched=len(ident))

    log("mmread_start", file="filtered_matrix.mtx.gz (1.1 GB)")
    with gzip.open(RAW / "GSE133344_filtered_matrix.mtx.gz", "rb") as f:
        mat = sio.mmread(f)                       # COO, 33694 x 111668
    mat.data = mat.data.astype(np.int32)          # 立刻降内存
    mat = mat.tocsc()
    log("mmread_done", shape=mat.shape, nnz=mat.nnz, seconds=round(time.time()-t0, 1))

    # ---- 只保留 QC 细胞列
    qc_cols = ident["col"].values
    X = mat[:, qc_cols].tocsr()                   # (genes x qc_cells), CSR 方便行操作
    del mat
    lib = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
    log("subset_qc_cells", shape=X.shape, median_lib=float(np.median(lib)))

    # ---- HVG: 离差 = 方差/均值 (基于原始 counts, 与 scanpy 的 Seurat 口径同族)
    # 注意: 必须先转 float32 再平方, 否则 int32 平方溢出会让高表达基因
    # 得到假的负方差, 排进离差榜尾部 (曾经踩过这个坑)。
    Xf = X.astype(np.float32)
    gmean = np.asarray(Xf.mean(axis=1)).ravel()
    gmean2 = np.asarray(Xf.multiply(Xf).mean(axis=1)).ravel()
    del Xf
    gvar = gmean2 - gmean ** 2

    # HVG 诊断 + 选择: 检出率过滤, 防止罕见"爆发基因"污染特征空间
    det = X.getnnz(axis=1) / X.shape[1]          # 每个基因的检出细胞比例
    keep = (gmean > MIN_GENE_MEAN) & (det >= MIN_DETECTION)
    dispersion = np.where(keep, gvar / np.maximum(gmean, 1e-9), -1.0)
    hvg_idx = np.argsort(-dispersion)[:N_HVG]
    hvg_idx = np.sort(hvg_idx)
    hvg_genes = genes.iloc[hvg_idx].reset_index(drop=True)
    log("hvg_select", n_hvg=len(hvg_idx),
        min_detection=MIN_DETECTION,
        det_range=[round(float(det[hvg_idx].min()), 4),
                   round(float(det[hvg_idx].max()), 4)],
        top5=hvg_genes["symbol"].head(5).tolist())

    # ---- 抽取稠密矩阵 (cells x HVG), float32
    Xd = np.asarray(X[hvg_idx, :].todense(), dtype=np.float32).T
    log("densify", shape=Xd.shape, gb=round(Xd.nbytes / 1e9, 2))

    def s(col):
        return np.asarray(col, dtype="U64")   # 定长 unicode, 避免 object 数组

    np.savez(OUT / "norman_model_input.npz",
             counts=Xd,
             lib_size=lib.astype(np.float32),
             condition_type=s(ident["condition_type"].values),
             biological_condition=s(ident["biological_condition"].values),
             target_a=s(ident["target_a"].values),
             target_b=s(ident["target_b"].values),
             gene_symbols=s(hvg_genes["symbol"].values),
             gene_ensembl=s(hvg_genes["ensembl"].values))
    with open(OUT / "prep_manifest.json", "w", encoding="utf-8") as f:
        json.dump({"n_cells": int(Xd.shape[0]), "n_hvg": int(Xd.shape[1]),
                   "n_hvg_param": N_HVG, "min_gene_mean": MIN_GENE_MEAN,
                   "qc": "good_coverage==True & number_of_cells==1",
                   "condition_counts": ident["condition_type"].value_counts().to_dict(),
                   "seconds": round(time.time() - t0, 1)},
                  f, indent=2, ensure_ascii=False)
    log("done", out=str(OUT / "norman_model_input.npz"),
        total_seconds=round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
