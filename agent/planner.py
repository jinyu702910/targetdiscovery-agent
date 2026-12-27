# -*- coding: utf-8 -*-
"""
planner.py — 任务拆解(规则 Planner, 张炜民模块)
=================================================
为什么用规则而不是 LLM 拆任务:
1. 5 分钟 Demo 要连续跑三次都稳定 —— 确定性拆解零幻觉、可复现;
2. 疾病→靶点发现的工作流步骤是领域固定的, 不需要即兴发挥;
3. 接口预留: plan() 返回纯数据 Plan, 将来换 LLM Planner 只换这个函数。

疾病入口的 Plan(DAG 按依赖顺序执行):
  resolve_disease → disease_association(拿候选池)
    → 对每个候选并行: omics_de / observed_pert / predicted_pert /
                      target_profile / literature
    → rank → TargetCard(+Go/No-Go+验证路线) → Critic → Report
"""
from __future__ import annotations

from .schemas import TaskSpec


def plan(spec: TaskSpec, candidate_pool_size: int = 20) -> dict:
    """返回 Plan dict。refuse 时返回 {"refuse": reason}。"""
    if spec.entry_mode != "disease":
        return {"refuse": f"当前 Demo 仅实现 disease 入口; "
                          f"'{spec.entry_mode}' 入口在路线图中(GWAS/靶点尽调/指定数据)"}
    if not spec.disease and not spec.disease_id:
        return {"refuse": "缺少疾病名称或疾病 id, 请补充后重试(Agent 主动追问)"}

    steps = [
        {"id": "s1_resolve", "tool": "opentargets:resolve_disease",
         "why": "把疾病名规范化为 MONDO/EFO id, 保证后续查询上下文一致"},
        {"id": "s2_candidates", "tool": "opentargets:disease_association",
         "why": f"取 Open Targets 关联评分 top {candidate_pool_size} 作为候选池,"
                "保证候选有至少一条独立证据来源"},
        {"id": "s3_evidence", "tool": "parallel_evidence_gathering",
         "why": "对每个候选: 本地 UC 组学实测 / GSE190604 实测扰动 / "
                "DeltaFactor 预测(带 OOD 检查) / 成药性安全性 / 文献检索"},
        {"id": "s4_rank", "tool": "ranking:interpretable_rank_v1",
         "why": "四维透明加权评分, 缺数据维度记 0 分并显式列出证据缺口"},
        {"id": "s5_cards", "tool": "target_card_builder",
         "why": "生成 TargetCard: 上下文、扰动方向、药物路线、Go/No-Go、验证方案"},
        {"id": "s6_critic", "tool": "critic",
         "why": "质量门: 来源可回链 / 上下文匹配 / 证据冲突 / 不确定性标注"},
        {"id": "s7_report", "tool": "report_builder",
         "why": "生成区分实测/文献/预测/推断的可追溯报告"},
    ]
    return {"task_id": spec.task_id, "planner": "rule_v1",
            "candidate_pool_size": candidate_pool_size, "steps": steps}
