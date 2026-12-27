# -*- coding: utf-8 -*-
"""
causal_graph.py — 因果整合工具: gene → program → trait/disease 图
===================================================================
方法学来源: Nature 2025 (Ota/Spence/Pritchard, s41586-025-09866-3)
"regulators → programs → traits" 框架的本地复现与 UC 移植, 复现精度:
  Fig3a: β=0.0524 (论文 0.052), P=3.35e-7 (论文 3e-7)
  MCH 方向预测: 94/147 = 64%, 置换 P=2e-4

两个能力:
1. gene_program_trait_graph: 返回完整 CausalGraph(v1.1 合同), 供报告与交互可视化。
2. disease_alignment: 查一个基因在 71 个原代 T 细胞 CRISPRa 靶点中的
   疾病对齐排名(CRISPRa 转录足迹 × UC 结肠 T 细胞签名的相关)。
   CD27 在该排名中 #1/71 —— 与 Agent 排序结论互证。

诚实边界(必须随结果传达):
  - MCH 图基于 K562 Perturb-seq + GeneBayes burden, 是血液性状语境;
    移植到 UC 时只剩 71 个 CRISPRa 靶点, regulator–disease 相关
    r=-0.156, p=0.28 不显著(功效不足, 论文用 9,498 个靶点)。
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from ..schemas import (CausalGraph, Evidence, EvidenceClass, GraphEdge,
                       GraphModelStats, GraphNode, ToolResult)
from .base import run_with_contract

TOOL_NAME = "causal_graph"
TOOL_VERSION = "1.0.0"

NF = Path(__file__).resolve().parents[2] / "nature_framework" / "results"
NATURE_URI = "https://www.nature.com/articles/s41586-025-09866-3"
UC_URI = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190604"

_ALIGN: pd.DataFrame | None = None


def _alignment() -> pd.DataFrame:
    global _ALIGN
    if _ALIGN is None:
        _ALIGN = pd.read_csv(NF / "uc_target_alignment.csv")
    return _ALIGN


def gene_program_trait_graph(trait: str = "MCH") -> ToolResult:
    """返回 gene→program→trait 因果图(v1.1 CausalGraph 合同)。"""
    def _fn():
        if trait != "MCH":
            return {"outputs": {"covered": False, "trait": trait,
                                "note": "目前仅构建 MCH 图(复现验证用); "
                                        "其他性状需重跑 m05_causal_graph.py"},
                    "quality_flags": ["trait_not_computed"],
                    "context_match_score": 0.0}
        g = json.loads((NF / "mch_graph.json").read_text(encoding="utf-8"))
        graph = CausalGraph(
            trait="MCH",
            nodes=[GraphNode(**n) for n in g["nodes"]],
            edges=[GraphEdge(source=e["source"], target=e["target"],
                             weight=e["weight"]) for e in g["edges"]],
            model=GraphModelStats(**g["model"]),
            source_uri="local://nature_framework/results/mch_graph.json",
            quality_flags=["K562_context_not_disease_tissue"])
        m = g["model"]
        ev = Evidence(
            evidence_class=EvidenceClass.MEASURED,
            claim=(f"MCH 的 gene→program→trait 图对扰动方向的预测准确率 "
                   f"{m['n_correct']}/{m['n_hits']} = "
                   f"{m['n_correct'] / m['n_hits']:.0%} (置换检验 P={m['permutation_p']:.0e}); "
                   f"方法学复现自 Nature 2025 (论文报告 73%)"),
            source_uri=NATURE_URI,
            context={"cell_type": "K562", "framework": "regulators-programs-traits",
                     "replication": "Fig3a beta=0.0524 vs paper 0.052"},
            effect={"accuracy": m["n_correct"] / m["n_hits"],
                    "permutation_p": m["permutation_p"]},
            quality_flags=["hit_threshold_differs_from_paper"],
            confidence="high")
        return {"outputs": {"covered": True, "graph": graph.model_dump()},
                "evidences": [ev], "context_match_score": 0.7}
    return run_with_contract(TOOL_NAME + ":graph", TOOL_VERSION,
                             {"trait": trait}, _fn, use_cache=False)


def disease_alignment(gene_symbol: str, disease: str = "ulcerative colitis"
                      ) -> ToolResult:
    """查基因在 T 细胞 CRISPRa 靶点中的疾病对齐排名(CD27=#1/71)。"""
    def _fn():
        if "ulcerative colitis" not in disease.lower():
            return {"outputs": {"covered": False, "gene_symbol": gene_symbol,
                                "note": "疾病对齐签名目前仅覆盖 UC "
                                        "(GSE125527 结肠 T 细胞 × GSE190604 CRISPRa)"},
                    "quality_flags": ["disease_out_of_coverage"],
                    "context_match_score": 0.0}
        df = _alignment().sort_values("disease_alignment", ascending=False)
        row = df[df["target"] == gene_symbol]
        if row.empty:
            return {"outputs": {"covered": False, "gene_symbol": gene_symbol,
                                "note": f"不在 {len(df)} 个实测 CRISPRa 靶点内"},
                    "quality_flags": ["no_observed_coverage"],
                    "context_match_score": None}
        rank = int((df["disease_alignment"]
                    > row.iloc[0]["disease_alignment"]).sum()) + 1
        score = float(row.iloc[0]["disease_alignment"])
        ev = Evidence(
            evidence_class=EvidenceClass.MEASURED,
            claim=(f"{gene_symbol} 的 CRISPRa 转录足迹与 UC 结肠 T 细胞疾病签名"
                   f"对齐得分 {score:+.3f}, 在 {len(df)} 个实测靶点中排名 "
                   f"#{rank}"),
            source_uri=UC_URI, gene_symbol=gene_symbol, disease=disease,
            context={"cell_type": "primary human T cell (CRISPRa) vs "
                                  "colon T cell (scRNA pseudobulk)",
                     "method": "footprint-signature correlation"},
            effect={"alignment": score, "rank": rank, "n_targets": len(df)},
            quality_flags=["regulator_disease_correlation_underpowered_n71"],
            confidence="medium" if rank > 5 else "high")
        return {"outputs": {"covered": True, "gene_symbol": gene_symbol,
                            "alignment": score, "rank": rank,
                            "n_targets": len(df)},
                "evidences": [ev], "context_match_score": 0.8}
    return run_with_contract(TOOL_NAME + ":disease_alignment", TOOL_VERSION,
                             {"gene": gene_symbol, "disease": disease},
                             _fn, use_cache=False)
