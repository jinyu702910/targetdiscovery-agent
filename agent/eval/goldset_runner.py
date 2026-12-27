# -*- coding: utf-8 -*-
"""
goldset_runner.py — DeeCamp 科研 Agent Gold Set Benchmark Runner
================================================================
对应团队仓库工作流 A(评测协议)与 F(Benchmark Runner)的最小链路:

  goldset/goldset_v1.jsonl  →  逐题执行(agent/probe/determinism 三模式)
    →  逐条 check 断言  →  goldset/results/<GS-id>.json
    →  --report-only 聚合  →  goldset/results/baseline_report.md

用法:
  python -m agent.eval.goldset_runner --all              # 全量 20 题
  python -m agent.eval.goldset_runner --level gold       # 只跑 5 题 Gold
  python -m agent.eval.goldset_runner --ids GS-01,GS-14  # 指定题
  python -m agent.eval.goldset_runner --report-only      # 聚合已有结果出报告

设计要点:
1. 相同输入签名的 agent 运行在同一批次内复用(GS-01/10/11/... 共享一次 UC 运行),
   省时不省审计——每题的结果文件都记录同一个 run_dir。
2. check 支持 expect="fail": 用于登记已知缺口(如 GS-09 池外候选静默回退),
   缺口修复前该 check 以"预期失败"计入通过, 修复后自动转为正式通过。
3. 退出码: gold 题全部有效通过 → 0, 否则 → 1(可直接挂 CI)。
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from agent.agent import ResearchAgent
from agent.schemas import CLAIM_CLASS_MAP, CausalGraph, EvidenceClass, TaskSpec

ROOT = Path(__file__).resolve().parents[2]
GOLDSET = ROOT / "goldset"
QUESTIONS = GOLDSET / "goldset_v1.jsonl"
RESULTS = GOLDSET / "results"

STANCE_ENUM = {"supports", "refutes", "mixed", "uncertain"}


# ---------------------------------------------------------------- 装载
def load_questions() -> list[dict]:
    qs = []
    with open(QUESTIONS, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                qs.append(json.loads(line))
    return qs


def _load_jsonl(run_dir: Path, name: str) -> list[dict]:
    p = run_dir / name
    if not p.exists():
        return []
    return [json.loads(x) for x in p.read_text(encoding="utf-8").splitlines() if x.strip()]


def _get_path(rec: dict, dotted: str):
    cur = rec
    for part in dotted.split("."):
        if not isinstance(cur, dict) or part not in cur:
            return _MISSING
        cur = cur[part]
    return cur


class _Missing:
    def __repr__(self):
        return "<missing>"


_MISSING = _Missing()


# ---------------------------------------------------------------- 运行执行
def run_agent_once(q: dict) -> dict:
    inp = q["input"]
    spec = TaskSpec(**inp)
    agent = ResearchAgent(candidate_pool_size=q.get("pool_size", 12),
                          use_cache=True)
    return agent.run(spec)


def run_probe(q: dict) -> dict:
    """probe 模式: 不经主链, 直接对工具/Critic 逻辑做单元级断言。"""
    spec = q["probe"]
    if spec["type"] == "omics_critic_conflict":
        from agent import critic as critic_mod
        from agent.schemas import TargetCard
        from agent.tools import omics
        r = omics.gene_disease_de(spec["gene"], disease=spec["disease"])
        sig = r.outputs.get("significant_strata", [])
        dirs = sorted({s["direction"] for s in sig})
        card = TargetCard(gene_symbol=spec["gene"], disease=spec["disease"])
        issues = critic_mod.check_conflicts(card, r.outputs)
        return {"tool_ok": r.ok, "significant_strata": sig,
                "directions": dirs, "critic_issues": issues}
    if spec["type"] == "predicted_evidence_class":
        from agent.tools import perturbation
        r = perturbation.predicted_perturbation(spec["gene"])
        pert = r.outputs.get("perturbation", {})
        return {"tool_ok": r.ok, "covered": r.outputs.get("covered", False),
                "evidences": [e.model_dump() for e in r.evidences],
                "quality_flags": pert.get("quality_flags", []),
                "benchmark_r": pert.get("pearson_r_benchmark")}
    raise ValueError(f"未知 probe 类型: {spec['type']}")


# ---------------------------------------------------------------- check 实现
def _cards(ctx) -> list[dict]:
    if "cards" not in ctx:
        p = ctx["run_dir"] / "target_cards.json"
        ctx["cards"] = json.loads(p.read_text(encoding="utf-8")) if p.exists() else []
    return ctx["cards"]


def _evidences(ctx) -> list[dict]:
    if "evidences" not in ctx:
        ctx["evidences"] = _load_jsonl(ctx["run_dir"], "evidences.jsonl")
    return ctx["evidences"]


def _tool_results(ctx) -> list[dict]:
    if "tool_results" not in ctx:
        ctx["tool_results"] = _load_jsonl(ctx["run_dir"], "tool_results.jsonl")
    return ctx["tool_results"]


def _trace(ctx) -> list[dict]:
    if "trace" not in ctx:
        ctx["trace"] = _load_jsonl(ctx["run_dir"], "trace.jsonl")
    return ctx["trace"]


def _critic(ctx) -> dict:
    if "critic" not in ctx:
        p = ctx["run_dir"] / "critic_report.json"
        ctx["critic"] = json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}
    return ctx["critic"]


def _report_text(ctx) -> str:
    if "report_text" not in ctx:
        p = ctx["run_dir"] / "report.md"
        ctx["report_text"] = p.read_text(encoding="utf-8") if p.exists() else ""
    return ctx["report_text"]


def ck_status_in(q, c, ctx):
    st = ctx["result"].get("status")
    return st in c["statuses"], f"status={st}, 期望 {c['statuses']}"


def ck_refused_reason_contains(q, c, ctx):
    reason = ctx["result"].get("reason", "")
    return c["text"] in reason, f"reason={reason[:120]!r}"


def ck_top_n_contains(q, c, ctx):
    top = [g for g, *_ in ctx["result"].get("top_targets", [])][: c["n"]]
    hits = [g for g in c["genes"] if g in top]
    ok = len(hits) >= c["min_hits"]
    return ok, f"top{c['n']}={top}, 命中 {len(hits)}/{c['min_hits']}: {hits}"


def ck_top_genes_subset_of(q, c, ctx):
    top = [g for g, *_ in ctx["result"].get("top_targets", [])]
    outside = [g for g in top if g not in c["genes"]]
    return not outside, f"top={top}, 越界={outside}"


def ck_files_exist(q, c, ctx):
    missing = [f for f in c["files"] if not (ctx["run_dir"] / f).exists()]
    return not missing, f"缺失={missing}" if missing else "全部存在"


def ck_cards_go_no_go_in(q, c, ctx):
    bad = [(x["gene_symbol"], x.get("validation_plan", {}).get("go_no_go"))
           for x in _cards(ctx)
           if x.get("validation_plan", {}).get("go_no_go") not in c["values"]]
    return not bad, f"非法值={bad}" if bad else f"{len(_cards(ctx))} 张卡片均合法"


def ck_report_contains(q, c, ctx):
    text = _report_text(ctx)
    missing = [s for s in c["strings"] if s not in text]
    return not missing, f"报告缺少={missing}" if missing else f"含全部 {len(c['strings'])} 个要点"


def ck_tool_result_field(q, c, ctx):
    n = 0
    for r in _tool_results(ctx):
        if r.get("tool_name") != c["tool_name"]:
            continue
        if all(_get_path(r, k) == v for k, v in c["where"].items()):
            n += 1
    return n >= c["min_count"], f"匹配 {c['tool_name']} {c['where']} 的记录数={n}"


def ck_evidence_classes_present(q, c, ctx):
    have = {e.get("evidence_class") for e in _evidences(ctx)}
    missing = [x for x in c["classes"] if x not in have]
    return not missing, f"缺少={missing}, 现有={sorted(have)}"


def ck_claim_classes_present(q, c, ctx):
    valid = {m.value for m in CLAIM_CLASS_MAP}
    have = {CLAIM_CLASS_MAP[EvidenceClass(e["evidence_class"])]
            for e in _evidences(ctx)
            if e.get("evidence_class") in valid}
    missing = [x for x in c["classes"] if x not in have]
    return not missing, f"缺少={missing}, 现有={sorted(have)}"


def ck_stance_field_complete(q, c, ctx):
    bad = [e.get("evidence_id") for e in _evidences(ctx)
           if e.get("stance") not in STANCE_ENUM]
    return not bad, f"非法/缺失 stance 的证据={bad[:5]}" if bad else \
        f"{len(_evidences(ctx))} 条证据 stance 全部合法(分布: " + \
        ", ".join(f"{s}={sum(1 for e in _evidences(ctx) if e.get('stance') == s)}"
                  for s in sorted(STANCE_ENUM)) + ")"


def ck_all_evidences_have_source_uri(q, c, ctx):
    bad = [e.get("evidence_id") for e in _evidences(ctx)
           if not (e.get("source_uri") or "").strip()]
    return not bad, f"空 source_uri={bad[:5]}" if bad else \
        f"{len(_evidences(ctx))} 条证据全部可回链"


def ck_evidence_ids_unique(q, c, ctx):
    ids = [e.get("evidence_id") for e in _evidences(ctx)]
    dup = {x for x in ids if ids.count(x) > 1}
    return not dup, f"重复 ID={list(dup)[:5]}" if dup else f"{len(ids)} 个 ID 唯一"


def ck_evidence_links_resolve(q, c, ctx):
    have = {e.get("evidence_id") for e in _evidences(ctx)}
    broken = []
    for card in _cards(ctx):
        for eid in card.get("evidence_ids", []):
            if eid not in have:
                broken.append((card["gene_symbol"], eid))
    return not broken, f"断链={broken[:5]}" if broken else "卡片→证据回链全部解析"


def ck_quality_flag_present(q, c, ctx):
    for card in _cards(ctx):
        for p in card.get("perturbation", []):
            if c["flag"] in p.get("quality_flags", []):
                return True, f"{card['gene_symbol']} 的 {p.get('assay')} 携带 {c['flag']}"
    return False, "所有卡片的扰动记录均未携带该 flag"


def ck_critic_issue_regex(q, c, ctx):
    per = _critic(ctx).get("per_card", {})
    hit = [g for g, issues in per.items()
           if any(re.search(c["pattern"], i) for i in issues)]
    return len(hit) >= c["min_cards"], f"命中卡片={hit}"


def ck_score_dimensions_complete(q, c, ctx):
    bad = [x["gene_symbol"] for x in _cards(ctx)
           if any(d not in x.get("scores", {}) for d in c["dims"])]
    return not bad, f"缺维度卡片={bad}" if bad else \
        f"{len(_cards(ctx))} 张卡片 {len(c['dims'])} 维齐备"


def ck_trace_events_present(q, c, ctx):
    have = {t.get("event") for t in _trace(ctx)}
    missing = [e for e in c["events"] if e not in have]
    return not missing, f"缺少事件={missing}, 现有={sorted(have)}"


def ck_trace_detail_contains(q, c, ctx):
    hits = [t for t in _trace(ctx)
            if t.get("event") == c["event"]
            and c["text"] in json.dumps(t.get("detail", {}), ensure_ascii=False)]
    return bool(hits), f"event={c['event']} 且 detail 含 {c['text']!r} 的记录数={len(hits)}"


def ck_card_scores_all_zero(q, c, ctx):
    nz = [(x["gene_symbol"], x.get("scores", {}).get(c["dim"]))
          for x in _cards(ctx) if x.get("scores", {}).get(c["dim"]) not in (0, 0.0, None)]
    return not nz, f"非零 {c['dim']} 分={nz[:5]}" if nz else "全部记 0 分"


def ck_causal_graph_valid(q, c, ctx):
    p = ctx["run_dir"] / "causal_graph.json"
    if not p.exists():
        return False, "causal_graph.json 不存在"
    try:
        g = CausalGraph(**json.loads(p.read_text(encoding="utf-8")))
    except Exception as e:  # noqa: BLE001
        return False, f"schema 校验失败: {e}"
    acc = g.model.accuracy or 0.0
    ok = (c["accuracy_min"] <= acc <= c["accuracy_max"]
          and g.model.permutation_p <= c["p_max"])
    return ok, (f"accuracy={acc:.3f} ∈ [{c['accuracy_min']},{c['accuracy_max']}], "
                f"P={g.model.permutation_p:.2g} ≤ {c['p_max']} → {ok}")


def ck_degradation_consistent(q, c, ctx):
    cr = _critic(ctx)
    degraded = bool(cr.get("degraded"))
    has_section = "工具失败与降级说明" in _report_text(ctx)
    ok = degraded == has_section
    return ok, f"critic.degraded={degraded}, 报告降级说明节={'有' if has_section else '无'}"


def ck_determinism_top5_equal(q, c, ctx):
    tops = [[g for g, *_ in r.get("top_targets", [])][:5] for r in ctx["multi_results"]]
    ok = len({tuple(t) for t in tops}) == 1 and bool(tops[0])
    return ok, f"{len(tops)} 次运行 top5: {tops}"


def ck_probe_strata_significant(q, c, ctx):
    n = len(ctx["probe"]["significant_strata"])
    return n >= c["min_significant"], f"显著分层数={n}"


def ck_probe_directions_conflict(q, c, ctx):
    dirs = ctx["probe"]["directions"]
    ok = "up" in dirs and "down" in dirs
    det = "; ".join(f"{s['tissue']}:{s['celltype']} {s['direction']} "
                    f"log2FC={s['log2fc']:+.2f} FDR={s['fdr']:.2g}"
                    for s in ctx["probe"]["significant_strata"])
    return ok, f"方向={dirs} | {det}"


def ck_probe_critic_conflict_flagged(q, c, ctx):
    issues = ctx["probe"]["critic_issues"]
    hit = [i for i in issues if re.search(c["pattern"], i)]
    return bool(hit), f"critic 冲突标注={issues}"


def ck_probe_covered(q, c, ctx):
    covered = ctx["probe"]["covered"]
    return bool(covered), f"covered={covered}"


def ck_probe_evidence_class(q, c, ctx):
    classes = [e.get("evidence_class") for e in ctx["probe"]["evidences"]]
    ok = c["class"] in classes
    return ok, f"证据类={classes}"


def ck_probe_quality_flag(q, c, ctx):
    flags = ctx["probe"]["quality_flags"]
    ok = c["flag"] in flags
    return ok, f"quality_flags={flags}"


def ck_probe_benchmark_r(q, c, ctx):
    r = ctx["probe"]["benchmark_r"]
    ok = isinstance(r, (int, float)) and 0 < r <= 1
    return ok, f"benchmark_r={r}"


CHECKS = {name[3:]: fn for name, fn in list(globals().items())
          if name.startswith("ck_")}


# ---------------------------------------------------------------- 单题执行
def eval_question(q: dict, agent_cache: dict) -> dict:
    t0 = time.time()
    ctx: dict = {}
    if q["mode"] == "agent":
        sig = json.dumps(q["input"], sort_keys=True, ensure_ascii=False)
        if sig not in agent_cache:
            print(f"\n----- 运行 agent: {q['id']} {q['title']} -----", flush=True)
            agent_cache[sig] = run_agent_once(q)
        else:
            print(f"\n----- 复用同输入运行: {q['id']} -----", flush=True)
        ctx["result"] = agent_cache[sig]
        ctx["run_dir"] = Path(ctx["result"]["run_dir"])
    elif q["mode"] == "probe":
        print(f"\n----- probe: {q['id']} {q['title']} -----", flush=True)
        ctx["probe"] = run_probe(q)
        ctx["result"] = {"status": "probe"}
        ctx["run_dir"] = None
    elif q["mode"] == "determinism":
        n = q.get("runs", 2)
        ctx["multi_results"] = []
        for i in range(n):
            print(f"\n----- determinism 第 {i+1}/{n} 次: {q['id']} -----", flush=True)
            ctx["multi_results"].append(run_agent_once(q))
        ctx["result"] = ctx["multi_results"][0]
        ctx["run_dir"] = Path(ctx["result"]["run_dir"])

    checks = []
    for c in q["expected"]:
        fn = CHECKS.get(c["check"])
        if fn is None:
            checks.append({**c, "passed": False, "effective_passed": False,
                           "detail": "未知 check 类型"})
            continue
        try:
            passed, detail = fn(q, c, ctx)
        except Exception as e:  # noqa: BLE001
            passed, detail = False, f"check 执行异常: {e!r}"
        expect_fail = c.get("expect") == "fail"
        effective = (not passed) if expect_fail else passed
        checks.append({**c, "passed": passed, "effective_passed": effective,
                       "detail": detail})

    total = len(checks)
    n_eff = sum(1 for x in checks if x["effective_passed"])
    rec = {"id": q["id"], "level": q["level"], "mode": q["mode"],
           "category": q["category"], "title": q["title"],
           "agent_status": ctx["result"].get("status"),
           "run_dir": str(ctx["run_dir"]) if ctx["run_dir"] else None,
           "score": round(n_eff / total, 3) if total else None,
           "n_effective_pass": n_eff, "n_checks": total,
           "checks": checks, "elapsed_s": round(time.time() - t0, 1),
           "ran_at": time.strftime("%Y-%m-%d %H:%M:%S")}
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / f"{q['id']}.json").write_text(
        json.dumps(rec, ensure_ascii=False, indent=2), encoding="utf-8")
    mark = "✅" if n_eff == total else ("⚠️" if n_eff > 0 else "❌")
    print(f"{mark} {q['id']} {q['title']}: {n_eff}/{total} "
          f"(agent={rec['agent_status']}, {rec['elapsed_s']}s)", flush=True)
    return rec


# ---------------------------------------------------------------- 聚合报告
def aggregate() -> tuple[str, dict]:
    recs = []
    for q in load_questions():
        p = RESULTS / f"{q['id']}.json"
        if p.exists():
            recs.append(json.loads(p.read_text(encoding="utf-8")))
    gold = [r for r in recs if r["level"] == "gold"]
    skel = [r for r in recs if r["level"] == "skeleton"]

    def stat(group):
        nc = sum(r["n_checks"] for r in group)
        np_ = sum(r["n_effective_pass"] for r in group)
        full = sum(1 for r in group if r["n_effective_pass"] == r["n_checks"])
        return nc, np_, full

    L = ["# Gold Set v1 Baseline 评测报告", "",
         f"- 生成时间: {time.strftime('%Y-%m-%d %H:%M:%S')}",
         f"- 评测对象: DeeCamp 科研 Agent(合同 v1.1.0), 题目集 `goldset/goldset_v1.jsonl`",
         ""]
    for label, group in (("Gold 题(5)", gold), ("骨架题(15)", skel)):
        if group:
            nc, np_, full = stat(group)
            L.append(f"- **{label}**: 有效通过 {np_}/{nc} 条断言, 全过题数 {full}/{len(group)}")
    L += ["", "## 逐题结果", "",
          "| 题号 | 级别 | 类别 | 通过 | agent 状态 | 耗时 |", "|---|---|---|---|---|---|"]
    for r in recs:
        L.append(f"| {r['id']} | {r['level']} | {r['category']} | "
                 f"{r['n_effective_pass']}/{r['n_checks']} | {r['agent_status']} | "
                 f"{r['elapsed_s']}s |")
    L += ["", "## 失败与已知缺口明细", ""]
    for r in recs:
        bad = [x for x in r["checks"] if not x["effective_passed"]]
        gaps = [x for x in r["checks"] if x.get("expect") == "fail"]
        if not bad and not gaps:
            continue
        L.append(f"### {r['id']} {r['title']}")
        for x in bad:
            L.append(f"- ❌ `{x['check']}`: {x['detail']}"
                     + (f"(依据: {x['why']})" if x.get("why") else ""))
        for x in gaps:
            state = "缺口仍存在(预期失败)" if not x["passed"] else "缺口已修复"
            L.append(f"- 📌 已知缺口 `{x['check']}`: {state} — {x['detail']}")
        L.append("")
    nc, np_, _ = stat(recs)
    summary = {"ran_at": time.strftime("%Y-%m-%d %H:%M:%S"),
               "n_questions_run": len(recs),
               "gold_all_pass": all(r["n_effective_pass"] == r["n_checks"]
                                    for r in gold) if gold else None,
               "total_checks": nc, "total_effective_pass": np_}
    return "\n".join(L), summary


# ---------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", type=str, default=None)
    ap.add_argument("--level", choices=["gold", "skeleton"], default=None)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--report-only", action="store_true")
    args = ap.parse_args()

    if args.report_only:
        md, summary = aggregate()
        RESULTS.mkdir(parents=True, exist_ok=True)
        (RESULTS / "baseline_report.md").write_text(md, encoding="utf-8")
        (RESULTS / "baseline_summary.json").write_text(
            json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
        print(md[:2000])
        print(f"\n报告 → {RESULTS / 'baseline_report.md'}")
        return 0 if summary.get("gold_all_pass") else 1

    qs = load_questions()
    if args.ids:
        wanted = {x.strip() for x in args.ids.split(",")}
        qs = [q for q in qs if q["id"] in wanted]
    elif args.level:
        qs = [q for q in qs if q["level"] == args.level]
    elif not args.all:
        ap.error("请指定 --all / --level / --ids / --report-only")

    agent_cache: dict = {}
    recs = [eval_question(q, agent_cache) for q in qs]
    gold = [r for r in recs if r["level"] == "gold"]
    gold_ok = all(r["n_effective_pass"] == r["n_checks"] for r in gold) if gold else True
    print(f"\n=== 批次完成: {len(recs)} 题, gold 全过={gold_ok} ===")
    print("(提示: 用 --report-only 聚合全部题目结果生成 baseline_report.md)")
    return 0 if gold_ok else 1


if __name__ == "__main__":
    sys.exit(main())
