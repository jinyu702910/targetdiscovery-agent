# -*- coding: utf-8 -*-
"""
cards.py — TargetCard 构建 + Go/No-Go + 体外/动物验证路线(钱可模块)
====================================================================
验证方案是规则模板 + 证据驱动参数化, 不是凭空生成:
- 体外: 依扰动方向和细胞语境选 CRISPRa/KO/阻断策略
- 体内: UC 标准模型(DSS/TNBS 诱导肠炎 + 过继转移模型)
- readouts: 与疾病机制对应的可测量终点
"""
from __future__ import annotations

from .schemas import DrugRoute, PerturbationResult, TargetCard, ValidationPlan
from .tools.ranking import go_no_go


def build_validation_plan(gene: str, decision: str, omics: dict | None,
                          pert: list[PerturbationResult],
                          disease: str) -> ValidationPlan:
    obs_dirs = {s["direction"] for s in (omics or {}).get("significant_strata", [])}
    disease_dir = "up" if "up" in obs_dirs else ("down" if obs_dirs else None)
    celltypes = sorted({s["celltype"] for s in (omics or {}).get("significant_strata", [])})
    ct_str = "/".join(celltypes) if celltypes else "T"

    if disease_dir == "up":
        in_vitro = [
            f"原代人 {ct_str} 细胞中 CRISPRi/KO 敲低 {gene}, 验证是否逆转疾病相关表型",
            f"{gene} 中和抗体或拮抗剂处理, 检测炎症因子谱 (IL-6/IL-1β/TNF) 变化",
        ]
    elif disease_dir == "down":
        in_vitro = [
            f"原代人 {ct_str} 细胞中 CRISPRa 激活 {gene}(与本项目 GSE190604 实测同源设计), "
            "验证是否恢复保护性表型",
            f"重组蛋白/激动剂补回 {gene} 功能, 检测屏障与抗炎 readouts",
        ]
    else:
        in_vitro = [f"先在原代 {ct_str} 细胞中分别做 {gene} 激活与敲低, 确定方向后再定策略"]

    in_vivo = [
        "DSS 诱导小鼠急性结肠炎模型: 基因条件性敲除/过表达或药物处理, "
        "评疾病活动指数(DAI)、结肠长度、组织学评分",
        "(备选) CD4+CD45RB^high T 细胞过继转移慢性肠炎模型, "
        "评估 T 细胞内在作用",
    ]
    readouts = ["体重/DAI 曲线", "结肠组织学评分", "促炎细胞因子谱",
                f"{ct_str} 细胞浸润与活化状态(流式/scRNA-seq)",
                "肠屏障通透性 (FITC-dextran)"]
    rationale = (f"{gene} 在 UC 显著分层中方向为 {disease_dir or '不明'}; "
                 f"决策={decision}。验证设计遵循'方向相反干预'原则: "
                 "疾病中上调→抑制策略; 下调→补回/激活策略。")
    return ValidationPlan(in_vitro=in_vitro, in_vivo=in_vivo,
                          key_readouts=readouts,
                          go_no_go=decision, rationale=rationale)


def build_target_card(gene: str, disease: str, disease_id: str | None,
                      rank_result: dict, omics: dict | None,
                      pert_results: list[PerturbationResult],
                      ot_profile: dict | None,
                      evidence_ids: list[str]) -> TargetCard:
    decision = go_no_go(rank_result, ot_profile, omics)

    drug_route = None
    if ot_profile is not None:
        drugs = ot_profile.get("drugs", [])
        drug_route = DrugRoute(
            has_known_drug=bool(drugs),
            drugs=[d["name"] for d in drugs[:5]],
            max_clinical_phase=(drugs[0].get("max_phase") if drugs else None),
            modality_hint=(drugs[0].get("type") if drugs else None),
            safety_notes=[f"{s['event']} ({s['source']})"
                          for s in ot_profile.get("safety_events", [])[:5]])

    sig = (omics or {}).get("significant_strata", [])
    if not sig:
        consensus = "none"
    elif all(s["direction"] == "up" for s in sig):
        consensus = "up"
    elif all(s["direction"] == "down" for s in sig):
        consensus = "down"
    else:
        consensus = "mixed"
    context = {
        "significant_contexts": [f"{s['tissue']}:{s['celltype']}:{s['direction']}"
                                 for s in sig],
        "direction_consensus": consensus,
    }
    risks = []
    if context["direction_consensus"] == "mixed":
        risks.append("不同组织/细胞类型中疾病方向不一致, 干预策略需按语境细化")
    if ot_profile and ot_profile.get("safety_events"):
        risks.append(f"Open Targets 记录 {len(ot_profile['safety_events'])} 条安全性事件, "
                     "需逐条评估与拟议适应症的相关性")
    if any(p.assay.upper().startswith("CRISPRA") for p in pert_results):
        risks.append("扰动证据来自 CRISPRa 激活实验, "
                     "不能直接解读为'抑制该基因有效'")

    plan = build_validation_plan(gene, decision, omics, pert_results, disease)
    return TargetCard(
        gene_symbol=gene, disease=disease, disease_id=disease_id,
        scores=rank_result["scores"] | {"total": rank_result["total_score"]},
        disease_context=context,
        perturbation=pert_results,
        drug_route=drug_route,
        validation_plan=plan,
        evidence_ids=evidence_ids,
        evidence_gaps=rank_result["evidence_gaps"],
        risks=risks,
        quality_flags=rank_result["quality_flags"] +
                      [rank_result["score_rule_version"]])
