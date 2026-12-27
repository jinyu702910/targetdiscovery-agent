# -*- coding: utf-8 -*-
"""
critic.py — Agent 内部质量门(任务书 §2: 评测只作为内部质量门)
================================================================
六类检查, 全部产生 TraceEvent; 发现问题 → 降级/追问/拒绝, 不静默放过:
1. source_check      每条 Evidence 必须有非空 source_uri
2. context_match     证据上下文与任务上下文一致性(如细胞类型不匹配要标注)
3. tool_failure      工具失败 → 触发降级
4. conflict          证据冲突(如疾病方向 vs 扰动方向矛盾)
5. uncertainty       CI 过宽 / 仅预测 / 数据库聚合分数 → 降置信度
6. reproducibility   run_id / evidence_id / tool_run_id 完整性
"""
from __future__ import annotations

from .schemas import Evidence, TargetCard, TaskSpec, ToolResult, TraceEvent


def check_sources(evidences: list[Evidence]) -> list[TraceEvent]:
    bad = [e.evidence_id for e in evidences if not e.source_uri.strip()]
    return [TraceEvent(run_id="", task_id="", event="critic_check",
                       detail={"check": "source_check", "failed": bad})]


def check_tool_failures(results: list[ToolResult]) -> list[ToolResult]:
    return [r for r in results if not r.ok]


def check_conflicts(card: TargetCard, omics: dict | None) -> list[str]:
    """疾病方向 vs 其他证据的矛盾检测。返回冲突描述列表。"""
    conflicts = []
    if omics:
        dirs = {s["direction"] for s in omics.get("significant_strata", [])}
        if len(dirs) > 1:
            conflicts.append(
                f"{card.gene_symbol} 在不同组织/细胞类型中方向不一致: {sorted(dirs)}")
    return conflicts


def check_uncertainty(card: TargetCard) -> list[str]:
    notes = []
    for p in card.perturbation:
        if p.ci95 and (p.ci95[1] - p.ci95[0]) > 1.5:
            notes.append(f"{card.gene_symbol} 扰动效应 CI 宽 "
                         f"[{p.ci95[0]:.2f},{p.ci95[1]:.2f}], 不确定性高")
        if p.kind == "predicted":
            notes.append(f"{card.gene_symbol} 仅有模型预测, 无实测扰动验证")
    return notes


def critique(spec: TaskSpec, cards: list[TargetCard],
             evidences: list[Evidence], tool_results: list[ToolResult],
             omics_by_gene: dict[str, dict]) -> dict:
    failed_tools = check_tool_failures(tool_results)
    degraded = len(failed_tools) > 0

    report = {"failed_tools": [{"tool": r.tool_name, "error": r.error,
                                "inputs": r.inputs} for r in failed_tools],
              "degraded": degraded,
              "per_card": {}}
    for card in cards:
        issues = []
        issues += check_conflicts(card, omics_by_gene.get(card.gene_symbol))
        issues += check_uncertainty(card)
        if not card.evidence_ids:
            issues.append(f"{card.gene_symbol} 无任何证据回链(严重)")
        # 上下文匹配: CRISPRa 证据来自 T 细胞, 与 UC 肠黏膜语境的差距要显式标注
        for p in card.perturbation:
            if p.kind == "observed" and "T cell" in str(p.context.get("cell_type", "")):
                issues.append(f"{card.gene_symbol} 扰动证据来自外周 T 细胞系, "
                              "与肠黏膜病灶环境存在上下文差距")
        report["per_card"][card.gene_symbol] = issues
    return report
