# -*- coding: utf-8 -*-
"""
server.py — DeeCamp 科研 Agent 可视化 Demo 服务器
=====================================================
用法: python agent/web/server.py  →  浏览器打开 http://localhost:7100/

功能:
- 输入疾病名(默认 ulcerative colitis) → 点击运行
- 页面实时轮询 Trace, 逐步展示: 任务拆解 → 工具调用 → 证据流入 → 排序 → 报告
- 完成后展示: 排序堆叠图数据、TargetCard、四类证据、完整报告
- 降级/拒绝状态如实展示
"""
from __future__ import annotations

import json
import sys
import threading
import time
import uuid
from pathlib import Path

from flask import Flask, jsonify, request, send_file

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from agent.agent import ResearchAgent
from agent.schemas import TaskSpec

app = Flask(__name__)
WEB = Path(__file__).resolve().parent

JOBS: dict[str, dict] = {}


def _run_agent(job_id: str, disease: str):
    job = JOBS[job_id]
    try:
        spec = TaskSpec(
            question=f"{disease} 的候选药物靶点发现: 整合遗传关联、病人组学、"
                     "扰动数据与成药性, 给出排序与验证路线",
            disease=disease, entry_mode="disease", max_targets=8)
        agent = ResearchAgent(candidate_pool_size=12, use_cache=True)
        # 把 trace 实时同步给 job(打印之外)
        orig_trace = agent._trace

        def traced(event, task_id, **detail):
            orig_trace(event, task_id, **detail)
            job["traces"].append({
                "ts": time.strftime("%H:%M:%S"), "event": event,
                "detail": json.loads(json.dumps(detail, default=str))})

        agent._trace = traced
        res = agent.run(spec)
        job["result"] = res
        # 读产出
        run_dir = Path(res["run_dir"])
        if (run_dir / "target_cards.json").exists():
            job["cards"] = json.loads(
                (run_dir / "target_cards.json").read_text(encoding="utf-8"))
        if (run_dir / "evidences.jsonl").exists():
            job["evidences"] = [
                json.loads(l) for l in
                (run_dir / "evidences.jsonl").read_text(encoding="utf-8")
                .strip().split("\n") if l.strip()]
        if (run_dir / "report.md").exists():
            job["report_md"] = (run_dir / "report.md").read_text(encoding="utf-8")
        job["status"] = res["status"]
    except Exception as e:  # noqa: BLE001
        job["status"] = "failed"
        job["error"] = f"{type(e).__name__}: {e}"
    job["done"] = True


@app.get("/")
def index():
    return send_file(WEB / "index.html")


@app.get("/figures/<name>")
def figure(name: str):
    p = ROOT / "omics_perturbation" / "figures" / name
    if p.exists() and p.suffix in (".png", ".pdf"):
        return send_file(p)
    return "not found", 404


# ---------------------------------------------------------------- 因果图
@app.get("/api/causal_graph")
def api_causal_graph():
    p = ROOT / "nature_framework" / "results" / "mch_graph.json"
    if not p.exists():
        return jsonify({"error": "graph not computed"}), 404
    return jsonify(json.loads(p.read_text(encoding="utf-8")))


@app.get("/nfig/<name>")
def nature_figure(name: str):
    """Nature 复现的发表级图片(FigN1-N5)。"""
    p = ROOT / "nature_framework" / "figures" / name
    if p.exists() and p.suffix in (".png", ".pdf"):
        return send_file(p)
    return "not found", 404


@app.get("/api/nature_figures")
def api_nature_figures():
    d = ROOT / "nature_framework" / "figures"
    return jsonify(sorted(p.name for p in d.glob("*.png")))


# ---------------------------------------------------------------- 闭环实验
CL_DIR = ROOT / "agent" / "runs" / "closed_loop"


@app.get("/api/closed_loop")
def api_closed_loop_list():
    runs = []
    if CL_DIR.exists():
        for p in sorted(CL_DIR.glob("*.json"), key=lambda x: -x.stat().st_mtime):
            try:
                runs.append(json.loads(p.read_text(encoding="utf-8")))
            except Exception:  # noqa: BLE001
                pass
    return jsonify(runs)


@app.post("/api/closed_loop/run")
def api_closed_loop_run():
    from agent.closed_loop import (LLMProposer, PriorKnowledgeProposer,
                                   RandomProposer, run_closed_loop)
    body = request.json or {}
    proposers = {"random": RandomProposer, "crispra_prior": PriorKnowledgeProposer,
                 "llm": LLMProposer}
    cls = proposers.get(body.get("proposer", "crispra_prior"))
    if cls is None:
        return jsonify({"error": "unknown proposer"}), 400
    res = run_closed_loop(cls(), rounds=int(body.get("rounds", 5)),
                          batch=int(body.get("batch", 32)),
                          seed=int(body.get("seed", 7)))
    return jsonify(res)


@app.post("/api/run")
def api_run():
    disease = (request.json or {}).get("disease", "ulcerative colitis").strip()
    if not disease:
        return jsonify({"error": "疾病名不能为空"}), 400
    job_id = f"job-{uuid.uuid4().hex[:8]}"
    JOBS[job_id] = {"status": "running", "done": False, "traces": [],
                    "disease": disease}
    threading.Thread(target=_run_agent, args=(job_id, disease),
                     daemon=True).start()
    return jsonify({"job_id": job_id})


@app.get("/api/status/<job_id>")
def api_status(job_id: str):
    job = JOBS.get(job_id)
    if not job:
        return jsonify({"error": "unknown job"}), 404
    return jsonify({
        "status": job["status"], "done": job["done"],
        "traces": job["traces"],
        "top_targets": (job.get("result") or {}).get("top_targets"),
        "error": job.get("error"),
    })


@app.get("/api/result/<job_id>")
def api_result(job_id: str):
    job = JOBS.get(job_id)
    if not job or not job["done"]:
        return jsonify({"error": "not ready"}), 404
    return jsonify({"cards": job.get("cards", []),
                    "evidences": job.get("evidences", []),
                    "report_md": job.get("report_md", ""),
                    "status": job["status"]})


if __name__ == "__main__":
    print("DeeCamp 科研 Agent Demo → http://localhost:7100/")
    # 0.0.0.0: 允许 Kimi Work 预览代理/端口映射转发到本服务
    app.run(host="0.0.0.0", port=7100, debug=False, threaded=True)
