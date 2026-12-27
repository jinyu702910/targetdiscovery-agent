# -*- coding: utf-8 -*-
"""
ranking.py — 可解释靶点排序 + OOD 检查(陈政翰模块的 Agent 内实现)
==================================================================
设计原则: 排序公式必须完全透明, 每个分数都能拆给评审看。
四个维度(权重显式声明, 不是学习出来的黑箱):

  genetics      (w=0.30): Open Targets genetic_association 分数
  omics         (w=0.30): 本项目 UC edgeR 实测: 显著分层数比例 × 效应量归一
  perturbation  (w=0.25): 实测 CRISPRa=1.0 满分按效应归一; 模型预测=0.5 折算;
                          无覆盖=0 且记证据缺口
  druggability  (w=0.15): 有药物=0.6 + 可成药性条目归一(最高 0.4)

OOD / 缺数据规则: 任一维度不可得 → 该维度 0 分 + evidence_gap 记录,
绝不编造。总分旁边永远跟着缺口清单, 让分数"可质疑"。
"""
from __future__ import annotations

WEIGHTS = {"genetics": 0.30, "omics": 0.30,
           "perturbation": 0.25, "druggability": 0.15}
SCORE_RULE_VERSION = "interpretable_rank_v1.0"


def minmax(x: float, cap: float) -> float:
    return max(0.0, min(1.0, x / cap))


def rank_target(gene: str, ot_assoc: dict | None, omics: dict | None,
                pert_obs: dict | None, pert_pred: dict | None,
                ot_profile: dict | None) -> dict:
    gaps, flags = [], []
    scores = {}

    # --- genetics
    if ot_assoc:
        scores["genetics"] = round(minmax(ot_assoc.get("genetic_association", 0.0), 1.0), 4)
    else:
        scores["genetics"] = 0.0
        gaps.append("无 Open Targets 遗传关联数据")

    # --- omics
    if omics and omics.get("n_tested_strata"):
        frac = omics["n_significant"] / omics["n_tested_strata"]
        best = max((abs(s["log2fc"]) for s in omics["strata"]), default=0.0)
        scores["omics"] = round(0.6 * frac + 0.4 * minmax(best, 2.0), 4)
        if omics["n_significant"] == 0:
            flags.append("omics_tested_but_not_significant")
    else:
        scores["omics"] = 0.0
        gaps.append("无 UC 组学差异表达数据(未检验或基因未检出)")

    # --- perturbation
    if pert_obs:
        scores["perturbation"] = round(minmax(abs(pert_obs.get("log2fc") or 0), 4.0), 4)
    elif pert_pred:
        scores["perturbation"] = round(0.5 * 0.6, 4)  # 预测类统一折算 0.3
        flags.append("perturbation_prediction_only")
    else:
        scores["perturbation"] = 0.0
        gaps.append("无实测扰动且超出 DeltaFactor v1 覆盖范围(OOD)")

    # --- druggability
    if ot_profile is not None:
        d = 0.6 if ot_profile.get("n_drugs", 0) > 0 else 0.0
        t = minmax(len(ot_profile.get("tractability_true", [])), 8) * 0.4
        scores["druggability"] = round(d + t, 4)
        if ot_profile.get("safety_events"):
            flags.append(f"safety_events:{len(ot_profile['safety_events'])}")
    else:
        scores["druggability"] = 0.0
        gaps.append("无成药性/安全性数据")

    total = round(sum(WEIGHTS[k] * scores[k] for k in WEIGHTS), 4)
    return {"gene_symbol": gene, "scores": scores, "total_score": total,
            "weights": WEIGHTS, "score_rule_version": SCORE_RULE_VERSION,
            "evidence_gaps": gaps, "quality_flags": flags}


def go_no_go(r: dict, ot_profile: dict | None, omics: dict | None) -> str:
    """钱可模块的 Go/No-Go 逻辑(透明规则版)。"""
    strong_genetics = r["scores"]["genetics"] >= 0.3
    omics_sig = bool(omics and omics.get("n_significant", 0) > 0)
    has_pert = r["scores"]["perturbation"] > 0
    druggable = r["scores"]["druggability"] >= 0.4
    if strong_genetics and omics_sig and has_pert and druggable:
        return "go"
    if r["scores"]["genetics"] < 0.1 and not omics_sig:
        return "no-go"
    if len(r["evidence_gaps"]) >= 3:
        return "insufficient_evidence"
    return "conditional"
