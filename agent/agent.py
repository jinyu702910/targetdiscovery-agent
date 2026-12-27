# -*- coding: utf-8 -*-
"""
agent.py — 主状态机: TaskSpec → Plan → RAG/Tool-use → Critic → Report
======================================================================
任务书主链的完整实现。每个状态转移、工具调用、降级、拒绝都写 Trace。
失败策略: 任一工具失败 → 记录 + 降级继续(该维度 0 分 + 证据缺口);
          疾病无法解析或入口不支持 → 拒绝并说明;
          证据不足 → 报告中显式标注, 不编造。
"""
from __future__ import annotations

import json
import time
import uuid
from pathlib import Path

from . import cards as cards_mod
from . import critic as critic_mod
from . import planner as planner_mod
from . import report as report_mod
from .schemas import (Evidence, PerturbationResult, TaskSpec, TaskStatus,
                      ToolResult, TraceEvent)
from .tools import causal_graph, literature, omics, opentargets, perturbation, ranking

RUNS_DIR = Path(__file__).resolve().parent / "runs"

_TIER_A_CACHE: list[str] | None = None


def _load_tier_a() -> list[str]:
    """从 handoff 候选表读 Tier A 基因(数据驱动, 不硬编码)。"""
    global _TIER_A_CACHE
    if _TIER_A_CACHE is None:
        import pandas as pd
        csv = (Path(__file__).resolve().parents[1] / "omics_perturbation" /
               "handoff" / "team_start_v1" / "candidate_targets_v1.csv")
        df = pd.read_csv(csv)
        _TIER_A_CACHE = df[df["priority_tier"].str.startswith("A")][
            "gene_symbol"].tolist()
    return _TIER_A_CACHE


class ResearchAgent:
    def __init__(self, candidate_pool_size: int = 12, use_cache: bool = True):
        self.run_id = f"agent-{uuid.uuid4().hex[:12]}"
        self.candidate_pool_size = candidate_pool_size
        self.use_cache = use_cache
        self.traces: list[TraceEvent] = []

    # ---------------- trace ----------------
    def _trace(self, event: str, task_id: str, **detail):
        self.traces.append(TraceEvent(run_id=self.run_id, task_id=task_id,
                                      event=event, detail=detail))
        print(f"  [{event}] {json.dumps(detail, ensure_ascii=False)[:180]}",
              flush=True)

    # ---------------- 主链 ----------------
    def run(self, spec: TaskSpec) -> dict:
        run_dir = RUNS_DIR / spec.task_id
        run_dir.mkdir(parents=True, exist_ok=True)
        print(f"\n=== ResearchAgent run {self.run_id} ===")
        print(f"task: {spec.question} | task_id={spec.task_id}")

        # ---- Plan
        spec.status = TaskStatus.PLANNING
        self._trace("state_transition", spec.task_id, to="planning")
        plan = planner_mod.plan(spec, self.candidate_pool_size)
        if "refuse" in plan:
            spec.status = TaskStatus.REFUSED
            self._trace("refusal", spec.task_id, reason=plan["refuse"])
            self._dump(run_dir, spec, [], [], [], None)
            return {"status": "refused", "reason": plan["refuse"],
                    "run_dir": str(run_dir)}
        self._trace("plan", spec.task_id, n_steps=len(plan["steps"]),
                    planner=plan["planner"])

        spec.status = TaskStatus.RUNNING
        self._trace("state_transition", spec.task_id, to="running")

        tool_results: list[ToolResult] = []
        evidences: list[Evidence] = []

        # ---- s1: 疾病解析
        if not spec.disease_id:
            r = opentargets.resolve_disease(spec.disease, self.use_cache)
            tool_results.append(r)
            self._trace("tool_call", spec.task_id, tool=r.tool_name, ok=r.ok,
                        tool_run_id=r.tool_run_id)
            if not r.ok:
                spec.status = TaskStatus.REFUSED
                self._trace("refusal", spec.task_id,
                            reason=f"疾病解析失败: {r.error}")
                self._dump(run_dir, spec, tool_results, [], [], None)
                return {"status": "refused",
                        "reason": f"无法解析疾病 '{spec.disease}': {r.error}",
                        "run_dir": str(run_dir)}
            spec.disease_id = r.outputs["disease_id"]
            spec.disease = r.outputs["disease_name"]

        # ---- s2: 候选池(拉取大样本关联表, 池内池外都能取到遗传分数)
        r = opentargets.disease_association(
            spec.disease_id, size=1000, use_cache=self.use_cache)
        tool_results.append(r)
        self._trace("tool_call", spec.task_id, tool=r.tool_name, ok=r.ok,
                    n=r.outputs.get("total_count"))
        if r.ok:
            assoc_by_gene = {a["gene_symbol"]: a
                             for a in r.outputs["associations"]}
            # 候选池只取评分最高的前 N 个(分数表保留全部 1000 行供查分)
            pool = [a["gene_symbol"] for a in r.outputs["associations"]]
            pool = pool[: self.candidate_pool_size]
        else:
            self._trace("degradation", spec.task_id,
                        reason="候选池获取失败, 回退到用户候选或空池")
            pool = []
            assoc_by_gene = {}
        # 并入本项目自己的高优先级候选(handoff Tier A), 保证全证据链被演示:
        # OT 提供外部独立证据, Tier A 提供组学+实测扰动证据, 两者互补。
        # 注意: Tier A 是 UC 专属资产, 多疾病运行时跳过(泛化 v1.1)。
        is_uc = "ulcerative colitis" in (spec.disease or "").lower()
        tier_a = _load_tier_a() if is_uc else []
        pool = tier_a + [g for g in pool if g not in tier_a]
        pool = pool[: max(self.candidate_pool_size, len(tier_a) + 5)]
        if spec.candidate_genes:  # 用户限定候选: 池内交集 + 池外显式并入(v1.2 修复 GS-09)
            in_pool = [g for g in spec.candidate_genes if g in pool]
            off_pool = [g for g in spec.candidate_genes if g not in pool]
            if off_pool:
                # 不再静默回退: 显式并入 + Trace 留痕;
                # 池外基因无 OT 关联表覆盖 → 遗传维度 0 分 + 证据缺口(ranking 内置)
                self._trace("degradation", spec.task_id,
                            reason=f"用户指定候选超出候选池(OT top-{self.candidate_pool_size} "
                                   "∪ Tier A), 已显式并入并标注, 不再静默丢弃",
                            off_pool_genes=off_pool)
            pool = in_pool + off_pool
        # 关联证据只保留池内基因(1000 行全留会淹没证据库)
        evidences += [e for e in r.evidences
                      if e.gene_symbol in pool] if r.ok else []
        if not pool:
            spec.status = TaskStatus.REFUSED
            self._trace("refusal", spec.task_id, reason="候选池为空")
            self._dump(run_dir, spec, tool_results, [], [], None)
            return {"status": "refused", "reason": "候选池为空, 无法继续",
                    "run_dir": str(run_dir)}

        # ---- s3: 逐候选收集证据(工具链, 失败降级; 网络工具并行)
        # 每个基因的证据收集相互独立, 用线程池并行(IO 密集);
        # 合并时严格按 pool 顺序, 保证结果与串行完全一致(确定性)。
        from concurrent.futures import ThreadPoolExecutor

        def _gather(g: str) -> dict:
            out = {"gene": g, "results": [], "omics": None,
                   "perts": [], "profile": None, "evidences": []}
            r_o = omics.gene_disease_de(g, disease=spec.disease or "")
            out["results"].append(("omics", r_o))
            if r_o.ok and r_o.outputs.get("covered", True):
                out["omics"] = r_o.outputs
                out["evidences"] += r_o.evidences
            r_p = perturbation.observed_perturbation(g)
            out["results"].append(("pert_obs", r_p))
            if r_p.ok and r_p.outputs.get("covered"):
                out["perts"].append(
                    PerturbationResult(**r_p.outputs["perturbation"]))
                out["evidences"] += r_p.evidences
            else:
                # 未覆盖 → 尝试预测; 预测 OOD 也是覆盖缺口(记证据缺口, 不算故障)
                r_m = perturbation.predicted_perturbation(g)
                out["results"].append(("pert_pred", r_m))
                if r_m.ok and r_m.outputs.get("covered"):
                    out["perts"].append(
                        PerturbationResult(**r_m.outputs["perturbation"]))
                    out["evidences"] += r_m.evidences
            r_t = opentargets.target_profile(g, self.use_cache)
            out["results"].append(("profile", r_t))
            if r_t.ok:
                out["profile"] = r_t.outputs
                out["evidences"] += r_t.evidences
            # 疾病对齐(CRISPRa 足迹 × 疾病签名; 目前 UC 专属, 其他疾病自动 OOD)
            r_a = causal_graph.disease_alignment(g, disease=spec.disease or "")
            out["results"].append(("alignment", r_a))
            if r_a.ok and r_a.outputs.get("covered"):
                out["evidences"] += r_a.evidences
            r_l = literature.search_literature(
                f"{g} AND {spec.disease}", gene_symbol=g,
                disease=spec.disease, page_size=3, use_cache=self.use_cache)
            out["results"].append(("literature", r_l))
            if r_l.ok:
                out["evidences"] += r_l.evidences
            out["ok_map"] = {k: (r.ok and r.outputs.get("covered", True))
                             for k, r in out["results"]}
            return out

        gathered = {}
        with ThreadPoolExecutor(max_workers=6) as ex:
            for out in ex.map(_gather, pool):
                gathered[out["gene"]] = out

        omics_by_gene, pert_by_gene, profile_by_gene = {}, {}, {}
        ev_by_gene: dict[str, list[str]] = {g: [] for g in pool}
        for g in pool:  # 按候选顺序确定性合并
            out = gathered[g]
            for _, r in out["results"]:
                tool_results.append(r)
            if out["omics"]:
                omics_by_gene[g] = out["omics"]
            pert_by_gene[g] = out["perts"]
            if out["profile"]:
                profile_by_gene[g] = out["profile"]
            for e in out["evidences"]:
                ev_by_gene[g].append(e.evidence_id)
            evidences += out["evidences"]
            self._trace("tool_call", spec.task_id, gene=g,
                        omics=out["ok_map"].get("omics"),
                        pert_obs=out["ok_map"].get("pert_obs"),
                        profile=out["ok_map"].get("profile"),
                        lit=out["ok_map"].get("literature"))

        # ---- s4: 排序
        ranked = []
        for g in pool:
            rr = ranking.rank_target(
                g, assoc_by_gene.get(g), omics_by_gene.get(g),
                pert_obs=pert_by_gene[g][0].model_dump() if any(
                    p.kind == "observed" for p in pert_by_gene[g]) else None,
                pert_pred=pert_by_gene[g][-1].model_dump() if any(
                    p.kind == "predicted" for p in pert_by_gene[g]) else None,
                ot_profile=profile_by_gene.get(g))
            ranked.append(rr)
        ranked.sort(key=lambda x: -x["total_score"])
        self._trace("state_transition", spec.task_id, to="ranked",
                    top3=[(r["gene_symbol"], r["total_score"]) for r in ranked[:3]])

        # ---- s5: TargetCard
        cards = []
        for i, rr in enumerate(ranked[: spec.max_targets], 1):
            g = rr["gene_symbol"]
            card = cards_mod.build_target_card(
                g, spec.disease, spec.disease_id, rr,
                omics_by_gene.get(g), pert_by_gene[g],
                profile_by_gene.get(g), ev_by_gene[g])
            card.rank = i
            cards.append(card)
        self._trace("state_transition", spec.task_id, to="cards_built",
                    n_cards=len(cards))

        # ---- s6: Critic
        spec.status = TaskStatus.CRITIQUING
        critic_report = critic_mod.critique(spec, cards, evidences,
                                            tool_results, omics_by_gene)
        self._trace("critic_check", spec.task_id,
                    degraded=critic_report["degraded"],
                    n_failed_tools=len(critic_report["failed_tools"]))
        if critic_report["degraded"]:
            spec.status = TaskStatus.DEGRADED
            self._trace("degradation", spec.task_id,
                        failed=[f["tool"] for f in critic_report["failed_tools"]][:8])

        # ---- s6.5: 因果整合图(gene→program→trait, Nature 复现方法学)
        r_g = causal_graph.gene_program_trait_graph("MCH")
        tool_results.append(r_g)
        if r_g.ok and r_g.outputs.get("covered"):
            (run_dir / "causal_graph.json").write_text(
                json.dumps(r_g.outputs["graph"], ensure_ascii=False, indent=2),
                encoding="utf-8")
            self._trace("tool_call", spec.task_id, tool=r_g.tool_name,
                        ok=True, accuracy=r_g.outputs["graph"]["model"].get("accuracy"))

        # ---- s7: Report
        report_path = report_mod.build_report(
            spec, plan, cards, evidences, critic_report, run_dir)
        spec.status = TaskStatus.DEGRADED if critic_report["degraded"] \
            else TaskStatus.DONE
        self._trace("report", spec.task_id, path=str(report_path),
                    status=spec.status.value)

        self._dump(run_dir, spec, tool_results, evidences, cards, critic_report)
        print(f"=== done: {spec.status.value} → {report_path} ===\n")
        return {"status": spec.status.value, "run_dir": str(run_dir),
                "report": str(report_path),
                "top_targets": [(c.gene_symbol, c.scores["total"],
                                 c.validation_plan.go_no_go) for c in cards[:5]]}

    # ---------------- 落盘 ----------------
    def _dump(self, run_dir: Path, spec: TaskSpec,
              tool_results: list[ToolResult], evidences: list[Evidence],
              cards: list, critic_report: dict | None):
        (run_dir / "task_spec.json").write_text(
            spec.model_dump_json(indent=2), encoding="utf-8")
        (run_dir / "trace.jsonl").write_text(
            "\n".join(t.model_dump_json() for t in self.traces), encoding="utf-8")
        (run_dir / "tool_results.jsonl").write_text(
            "\n".join(r.model_dump_json() for r in tool_results), encoding="utf-8")
        (run_dir / "evidences.jsonl").write_text(
            "\n".join(e.model_dump_json() for e in evidences), encoding="utf-8")
        if cards:
            (run_dir / "target_cards.json").write_text(
                json.dumps([c.model_dump() for c in cards],
                           ensure_ascii=False, indent=2), encoding="utf-8")
        if critic_report:
            (run_dir / "critic_report.json").write_text(
                json.dumps(critic_report, ensure_ascii=False, indent=2),
                encoding="utf-8")
