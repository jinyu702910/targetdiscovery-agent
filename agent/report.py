# -*- coding: utf-8 -*-
"""
report.py — 可追溯研究报告生成(纪家灏模块的 Agent 内实现)
============================================================
铁律(任务书 §3-4):
- 四类证据分区呈现: 实测 / 文献事实 / 模型预测 / 团队推断, 不混写;
- 每条关键结论带 evidence_id 回链;
- 证据缺口与风险必须显式成节, 不许藏在脚注里;
- 失败/降级/拒绝也要写进报告。
"""
from __future__ import annotations

import time
from pathlib import Path

from .schemas import Evidence, EvidenceClass, TargetCard, TaskSpec

CLASS_LABEL = {
    EvidenceClass.MEASURED: "🧪 实测 (本项目计算)",
    EvidenceClass.LITERATURE: "📚 文献/数据库事实",
    EvidenceClass.MODEL_PREDICTION: "🤖 模型预测",
    EvidenceClass.TEAM_INFERENCE: "🧠 团队推断",
}


def build_report(spec: TaskSpec, plan: dict, cards: list[TargetCard],
                 evidences: list[Evidence], critic_report: dict,
                 run_dir: Path) -> Path:
    L = []
    L.append(f"# DeeCamp 科研 Agent 靶点发现报告")
    L.append(f"\n- 任务: {spec.question}")
    L.append(f"- 疾病: {spec.disease} ({spec.disease_id})")
    L.append(f"- task_id: `{spec.task_id}`  合同版本: {spec.contract_version}")
    L.append(f"- 生成时间: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    status = "⚠️ 降级完成(部分工具失败)" if critic_report["degraded"] else "✅ 完整完成"
    L.append(f"- 状态: **{status}**\n")

    L.append("## 执行计划 (Planner 输出)")
    for s in plan["steps"]:
        L.append(f"1. `{s['tool']}` — {s['why']}")
    L.append("")

    if critic_report["failed_tools"]:
        L.append("## ⚠️ 工具失败与降级说明")
        for f in critic_report["failed_tools"]:
            L.append(f"- `{f['tool']}` 失败: {f['error']} "
                     f"(输入: {f['inputs']}) → 该维度记 0 分并列入证据缺口, "
                     "未编造替代数据")
        L.append("")

    L.append("## 候选靶点排序总览")
    L.append("| 排名 | 基因 | 总分 | 遗传 | 组学 | 扰动 | 成药性 | Go/No-Go | 证据缺口数 |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for i, c in enumerate(cards, 1):
        sc = c.scores
        L.append(f"| {i} | **{c.gene_symbol}** | {sc['total']:.3f} | "
                 f"{sc['genetics']:.2f} | {sc['omics']:.2f} | {sc['perturbation']:.2f} | "
                 f"{sc['druggability']:.2f} | {c.validation_plan.go_no_go} | "
                 f"{len(c.evidence_gaps)} |")
    L.append("")

    ev_by_id = {e.evidence_id: e for e in evidences}

    for i, c in enumerate(cards, 1):
        L.append(f"## {i}. {c.gene_symbol}")
        ctx = c.disease_context
        L.append(f"- 疾病语境: {', '.join(ctx['significant_contexts']) or '无显著分层'}"
                 f"(方向一致性: {ctx['direction_consensus']})")
        for p in c.perturbation:
            if p.kind == "observed":
                L.append(f"- 实测扰动: {p.assay} log2FC={p.log2fc:.2f} "
                         f"CI[{p.ci95[0]:.2f},{p.ci95[1]:.2f}] FDR={p.fdr:.2g} "
                         f"({p.context.get('cell_type','')})")
            else:
                L.append(f"- 预测扰动: {p.assay} (benchmark r={p.pearson_r_benchmark:.2f})")
        if c.drug_route:
            dr = c.drug_route
            L.append(f"- 药物路线: 已知药物 {len(dr.drugs)} 个"
                     f"({', '.join(dr.drugs) if dr.drugs else '无'})"
                     f"{'; 最高阶段 ' + str(dr.max_clinical_phase) if dr.max_clinical_phase else ''}")
            if dr.safety_notes:
                L.append(f"- 安全性提示: {'; '.join(dr.safety_notes[:3])}")
        vp = c.validation_plan
        L.append(f"- **Go/No-Go: {vp.go_no_go}** — {vp.rationale}")
        L.append(f"- 体外验证: {vp.in_vitro[0]}")
        L.append(f"- 体内验证: {vp.in_vivo[0]}")
        if c.evidence_gaps:
            L.append(f"- 🔍 **证据缺口**: {'; '.join(c.evidence_gaps)}")
        if c.risks:
            L.append(f"- ⚠️ **风险**: {'; '.join(c.risks)}")
        critic_issues = critic_report["per_card"].get(c.gene_symbol, [])
        if critic_issues:
            L.append(f"- 🧐 Critic 标注: {'; '.join(critic_issues)}")
        # 证据回链
        L.append("- 证据回链:")
        for eid in c.evidence_ids:
            e = ev_by_id.get(eid)
            if e:
                L.append(f"    - [{CLASS_LABEL[e.evidence_class]}] `{eid}`: "
                         f"{e.claim} (来源: {e.source_uri})")
        L.append("")

    L.append("## 证据分级汇总")
    for cls, label in CLASS_LABEL.items():
        n = sum(1 for e in evidences if e.evidence_class == cls)
        L.append(f"- {label}: {n} 条")
    L.append("")
    L.append("## 解释边界(必须随报告携带)")
    L.append("- CRISPRa 为激活实验, 其方向不能直接翻译为抑制策略有效;")
    L.append("- 组学差异表达为相关性证据, 未校正全部临床协变量;")
    L.append("- DeltaFactor 预测仅在 Norman K562 benchmark 上验证 "
             "(组合泛化 r=0.888), 外推到其他细胞类型需谨慎;")
    L.append("- Open Targets 评分为数据库聚合分, 构成随版本变化;")
    L.append("- 排序分数是透明工作规则, 不是成功概率。")

    path = run_dir / "report.md"
    path.write_text("\n".join(L), encoding="utf-8")
    return path
