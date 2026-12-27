# -*- coding: utf-8 -*-
"""
perturbation.py — 扰动工具: 实测(GSE190604) + 预测(DeltaFactor)
================================================================
1. observed: 查 71 个已实测 CRISPRa 靶点的效应(本项目算出, measured 级)。
2. predicted: DeltaFactor 对 105 个 Norman benchmark 单扰动的效应向量。
   ⚠️ OOD 边界(诚实设计): DeltaFactor v1 的 z 向量按条件学习, 无基因特征输入,
   对 Norman 数据集之外的基因**无法预测**。遇到未覆盖基因时返回
   ok=False + quality_flag="out_of_distribution", 由 Critic 记录为证据缺口,
   而不是编造一个预测。这是任务书要求的"适用范围/OOD 检查"的具体落实。
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from ..schemas import (Evidence, EvidenceClass, PerturbationResult, ToolResult)
from .base import run_with_contract

TOOL_NAME = "perturbation"
TOOL_VERSION = "1.0.0"

ROOT = Path(__file__).resolve().parents[2] / "omics_perturbation"
OBS_CSV = ROOT / "data" / "derived" / "perturbation_effects" / "observed_target_effects.csv"
OBS_URI = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190604"
BENCH_JSON = ROOT / "data" / "derived" / "deltafactor_runs" / "full_v1" / "benchmark_summary.json"

_DF: pd.DataFrame | None = None
_BENCH: dict | None = None


def _obs() -> pd.DataFrame:
    global _DF
    if _DF is None:
        _DF = pd.read_csv(OBS_CSV)
    return _DF


def _bench() -> dict:
    global _BENCH
    if _BENCH is None:
        import json
        _BENCH = json.loads(BENCH_JSON.read_text(encoding="utf-8"))
    return _BENCH


def observed_perturbation(gene_symbol: str) -> ToolResult:
    """查 GSE190604 实测 CRISPRa 效应。"""
    def _fn():
        df = _obs()
        row = df[df["target_gene"] == gene_symbol]
        if row.empty:
            # 覆盖缺口是合法答案, 不是工具故障: ok=True, covered=False
            return {"outputs": {"covered": False, "gene_symbol": gene_symbol,
                                "note": "未被 GSE190604 实测覆盖(共 71 个靶点)"},
                    "quality_flags": ["no_observed_coverage"]}
        r = row.iloc[0]
        pr = PerturbationResult(
            gene_symbol=gene_symbol, kind="observed",
            assay="CRISPRa Perturb-seq",
            direction=r["direction"],
            log2fc=float(r["log2fc_target_gene"]),
            ci95=[float(r["ci95_lo"]), float(r["ci95_hi"])],
            fdr=float(r["fdr_bh"]) if pd.notna(r["fdr_bh"]) else None,
            context={"cell_type": "primary human T cell",
                     "comparison": f"{gene_symbol}-guide vs NO-TARGET",
                     "n_cells": int(r["n_cells"])},
            source_uri=OBS_URI,
            quality_flags=["pooled_donors_not_separable"])
        ev = Evidence(
            evidence_class=EvidenceClass.MEASURED,
            claim=(f"CRISPRa 激活 {gene_symbol} 使其自身表达变化 "
                   f"log2FC={r['log2fc_target_gene']:.2f} "
                   f"[95%CI {r['ci95_lo']:.2f},{r['ci95_hi']:.2f}] "
                   f"(FDR={r['fdr_bh']:.2g}, n={int(r['n_cells'])} 细胞)"),
            source_uri=OBS_URI, gene_symbol=gene_symbol,
            context=pr.context,
            effect={"log2fc": pr.log2fc, "ci95": pr.ci95, "fdr": pr.fdr},
            quality_flags=["CRISPRa_is_activation_not_inhibition",
                           "pooled_donors_not_separable"],
            confidence="high")
        return {"outputs": {"covered": True, "perturbation": pr.model_dump()},
                "evidences": [ev]}
    return run_with_contract(TOOL_NAME + ":observed", TOOL_VERSION,
                             {"gene": gene_symbol}, _fn, use_cache=False)


def predicted_perturbation(gene_symbol: str) -> ToolResult:
    """DeltaFactor 预测。OOD 基因 → covered=False(合法答案), 证据缺口留给 Critic。"""
    def _fn():
        import numpy as np
        import torch
        ckpt = ROOT / "data" / "derived" / "deltafactor_runs" / "full_v1" / "deltafactor_model.pt"
        m = torch.load(ckpt, map_location="cpu", weights_only=False)
        conditions = list(m["conditions"])
        if gene_symbol not in conditions:
            # OOD 是 v1 模型的明确边界, 如实返回覆盖缺口而不是编造预测
            return {"outputs": {"covered": False, "gene_symbol": gene_symbol,
                                "note": f"OUT_OF_DISTRIBUTION: DeltaFactor v1 仅覆盖 "
                                        f"Norman benchmark 的 {len(conditions)} 个单扰动, "
                                        "无基因特征输入, 不能外推"},
                    "quality_flags": ["out_of_distribution"]}
        bench = _bench()
        r_median = bench["combination"]["model_median_pearson_r"]
        Z = m["state_dict"]["Z"]
        W = m["state_dict"]["W"]
        z = Z[conditions.index(gene_symbol)]
        delta = (z @ W.T).numpy()
        genes = list(m["genes"])
        top_idx = np.argsort(-np.abs(delta))[:10]
        top = [{"gene": genes[i], "pred_delta": float(delta[i])} for i in top_idx]
        direction = "up" if delta[genes.index(gene_symbol)] > 0 else "down" \
            if gene_symbol in genes else "unclear"
        pr = PerturbationResult(
            gene_symbol=gene_symbol, kind="predicted",
            assay="DeltaFactor-r64",
            direction=direction,
            pearson_r_benchmark=float(r_median),
            context={"cell_type": "K562 (benchmark context)",
                     "note": "预测在 K562 背景训练, 外推到 T 细胞需谨慎"},
            source_uri="local://deltafactor_runs/full_v1/deltafactor_model.pt",
            quality_flags=["benchmark_context_K562_not_T_cell",
                           "prediction_not_observation"])
        ev = Evidence(
            evidence_class=EvidenceClass.MODEL_PREDICTION,
            claim=(f"DeltaFactor 预测激活 {gene_symbol} 的转录组效应"
                   f"(top 响应基因: {', '.join(t['gene'] for t in top[:5])};"
                   f"benchmark median r={r_median:.2f})"),
            source_uri=pr.source_uri, gene_symbol=gene_symbol,
            context=pr.context,
            effect={"top_genes": top, "benchmark_r": r_median},
            quality_flags=pr.quality_flags,
            confidence="medium")
        return {"outputs": {"covered": True, "perturbation": pr.model_dump(),
                            "top_affected_genes": top},
                "evidences": [ev]}
    return run_with_contract(TOOL_NAME + ":predicted", TOOL_VERSION,
                             {"gene": gene_symbol}, _fn, use_cache=False)
