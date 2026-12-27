# -*- coding: utf-8 -*-
"""
omics.py — 疾病组学工具(本地实测结果, GSE125527 edgeR pseudobulk DE)
====================================================================
数据源: omics_perturbation/handoff/team_start_v1/disease_DE_by_celltype.csv
        (edgeR TMM QLF, 供体 pseudobulk, 52,109 条 基因×分层 检验记录)
合同边界: 只查已完成的正式分析, 不现场重算; 记录全部为 measured 级证据。
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from ..schemas import Evidence, EvidenceClass, ToolResult
from .base import run_with_contract

TOOL_NAME = "omics_disease_de"
TOOL_VERSION = "1.0.0"
DATA = (Path(__file__).resolve().parents[2] / "omics_perturbation" /
        "handoff" / "team_start_v1" / "disease_DE_by_celltype.csv")
SOURCE_URI = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125527"

_CACHE: dict[str, pd.DataFrame] = {}


def _load() -> pd.DataFrame:
    if "df" not in _CACHE:
        _CACHE["df"] = pd.read_csv(DATA)
    return _CACHE["df"]


SUPPORTED_DISEASES = {"ulcerative colitis", "uc"}


def gene_disease_de(gene_symbol: str, disease: str = "ulcerative colitis",
                    fdr_th: float = 0.05, lfc_th: float = 0.5) -> ToolResult:
    """查一个基因在疾病各组织/细胞类型分层中的差异表达。

    多疾病边界(v1.1): 本地实测 DE 只覆盖 UC(GSE125527)。其他疾病返回
    ok=True + covered=False + context_match_score=0.0 的合法覆盖缺口,
    触发 workflow 的 degrade_if(target_context_not_covered), 不编造数据。
    """
    if disease.lower().strip() not in SUPPORTED_DISEASES:
        return run_with_contract(
            TOOL_NAME, TOOL_VERSION, {"gene": gene_symbol, "disease": disease},
            lambda: {"outputs": {"covered": False, "gene_symbol": gene_symbol,
                                 "disease": disease,
                                 "note": "本地实测组学仅覆盖 ulcerative colitis "
                                         "(GSE125527); 接入新疾病需补 DE 管线"},
                     "quality_flags": ["disease_out_of_coverage"],
                     "context_match_score": 0.0},
            use_cache=True)

    def _fn():
        df = _load()
        sub = df[df["gene_symbol"] == gene_symbol]
        if sub.empty:
            # 未检验是合法答案(可能被 filterByExpr 过滤), 不是工具故障
            return {"outputs": {"gene_symbol": gene_symbol, "strata": [],
                                "significant_strata": [],
                                "n_tested_strata": 0, "n_significant": 0},
                    "quality_flags": ["gene_not_tested_in_any_stratum"],
                    "context_match_score": 1.0}
        rows = []
        significant = []
        for _, r in sub.iterrows():
            rec = {"tissue": r["tissue_assignment"], "celltype": r["celltype"],
                   "log2fc": float(r["log2fc"]), "fdr": float(r["fdr_bh"]),
                   "direction": r["direction"],
                   "diseased_donors": int(r["diseased_donors"]),
                   "healthy_donors": int(r["healthy_donors"])}
            rows.append(rec)
            if r["fdr_bh"] <= fdr_th and abs(r["log2fc"]) >= lfc_th:
                significant.append(rec)
        evidences = []
        for rec in significant:
            evidences.append(Evidence(
                evidence_class=EvidenceClass.MEASURED,
                claim=(f"{gene_symbol} 在 {disease} 患者 "
                       f"{rec['tissue']}:{rec['celltype']} 细胞中"
                       f"{'上调' if rec['log2fc'] > 0 else '下调'} "
                       f"(log2FC={rec['log2fc']:.2f}, FDR={rec['fdr']:.3g}, "
                       f"{rec['diseased_donors']} 病例 vs {rec['healthy_donors']} 健康供体)"),
                source_uri=SOURCE_URI,
                gene_symbol=gene_symbol, disease=disease,
                context={"tissue": rec["tissue"], "celltype": rec["celltype"],
                         "method": "edgeR_TMM_QLF_donor_pseudobulk"},
                effect={"log2fc": rec["log2fc"], "fdr": rec["fdr"]},
                quality_flags=["unadjusted_for_additional_covariates"],
                confidence="high"))
        return {"outputs": {"gene_symbol": gene_symbol, "strata": rows,
                            "significant_strata": significant,
                            "n_tested_strata": len(rows),
                            "n_significant": len(significant)},
                "evidences": evidences, "context_match_score": 1.0}
    return run_with_contract(TOOL_NAME, TOOL_VERSION,
                             {"gene": gene_symbol, "disease": disease},
                             _fn, use_cache=True)
