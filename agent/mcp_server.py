# -*- coding: utf-8 -*-
"""
mcp_server.py — 把 DeeCamp 科研 Agent 的工具链封装成 MCP server
================================================================
Model Context Protocol (stdio JSON-RPC 2.0) 最小完整实现,
不依赖第三方 mcp 包, 任何兼容客户端(Claude Code / Biomni add_mcp 等)
都能直接接入。

暴露 8 个工具(全部来自本项目已验收的实现):
  resolve_disease / disease_association / target_profile   (Open Targets)
  gene_disease_de                                          (本地实测组学)
  observed_perturbation / predicted_perturbation           (扰动)
  causal_program_graph / disease_alignment                 (因果整合)

每条返回都带 claim_class 四级标注与 context_match_score,
符合 v1.1 合同 —— 这是与普通"裸 API 封装"的本质区别。

启动:  python -m agent.mcp_server          (stdio 模式, 供 MCP 客户端挂载)
自测:  python -m agent.mcp_server --selftest
"""
from __future__ import annotations

import json
import sys

from .schemas import CONTRACT_VERSION
from .tools import causal_graph, omics, opentargets, perturbation

SERVER_NAME = "deepcamp-target-agent"
PROTOCOL_VERSION = "2024-11-05"


def _ser(result) -> dict:
    """ToolResult → MCP content 块。"""
    payload = result.model_dump()
    payload["claim_class_note"] = (
        "evidences[].evidence_class 映射: literature→FACT, measured→OBSERVED, "
        "model_prediction→PREDICTED, team_inference→INFERRED")
    return {"content": [{"type": "text",
                         "text": json.dumps(payload, ensure_ascii=False,
                                            indent=2, default=str)}],
            "isError": not result.ok}


TOOLS = [
    {"name": "resolve_disease",
     "description": "疾病名 → Open Targets MONDO/EFO id(多疾病入口)",
     "inputSchema": {"type": "object", "required": ["name"],
                     "properties": {"name": {"type": "string"}}},
     "fn": lambda a: opentargets.resolve_disease(a["name"])},
    {"name": "disease_association",
     "description": "疾病 id → 靶点关联评分(总分+遗传/临床/文献分项), 证据等级 FACT",
     "inputSchema": {"type": "object", "required": ["disease_id"],
                     "properties": {"disease_id": {"type": "string"},
                                    "size": {"type": "integer", "default": 100}}},
     "fn": lambda a: opentargets.disease_association(
         a["disease_id"], size=a.get("size", 100))},
    {"name": "target_profile",
     "description": "靶点 → 已知药物/临床阶段/安全性事件/可成药性, 证据等级 FACT",
     "inputSchema": {"type": "object", "required": ["gene_symbol"],
                     "properties": {"gene_symbol": {"type": "string"}}},
     "fn": lambda a: opentargets.target_profile(a["gene_symbol"])},
    {"name": "gene_disease_de",
     "description": "基因在疾病分层中的实测差异表达(目前覆盖 UC/GSE125527; "
                    "其他疾病返回 covered=false + context_match_score=0), "
                    "证据等级 OBSERVED",
     "inputSchema": {"type": "object", "required": ["gene_symbol"],
                     "properties": {"gene_symbol": {"type": "string"},
                                    "disease": {"type": "string",
                                                "default": "ulcerative colitis"}}},
     "fn": lambda a: omics.gene_disease_de(
         a["gene_symbol"], disease=a.get("disease", "ulcerative colitis"))},
    {"name": "observed_perturbation",
     "description": "71 个原代 T 细胞 CRISPRa 实测扰动效应(GSE190604), "
                    "证据等级 OBSERVED",
     "inputSchema": {"type": "object", "required": ["gene_symbol"],
                     "properties": {"gene_symbol": {"type": "string"}}},
     "fn": lambda a: perturbation.observed_perturbation(a["gene_symbol"])},
    {"name": "predicted_perturbation",
     "description": "DeltaFactor 组合扰动预测(组合泛化 r=0.888; OOD 基因如实"
                    "返回 covered=false, 不编造), 证据等级 PREDICTED",
     "inputSchema": {"type": "object", "required": ["gene_symbol"],
                     "properties": {"gene_symbol": {"type": "string"}}},
     "fn": lambda a: perturbation.predicted_perturbation(a["gene_symbol"])},
    {"name": "causal_program_graph",
     "description": "gene→program→trait 因果图(Nature 2025 框架复现: "
                    "Fig3a β=0.0524 vs 论文 0.052; 方向预测 94/147, P=2e-4)",
     "inputSchema": {"type": "object",
                     "properties": {"trait": {"type": "string", "default": "MCH"}}},
     "fn": lambda a: causal_graph.gene_program_trait_graph(
         a.get("trait", "MCH"))},
    {"name": "disease_alignment",
     "description": "CRISPRa 转录足迹 × UC 疾病签名对齐排名(CD27=#1/71), "
                    "证据等级 OBSERVED",
     "inputSchema": {"type": "object", "required": ["gene_symbol"],
                     "properties": {"gene_symbol": {"type": "string"},
                                    "disease": {"type": "string",
                                                "default": "ulcerative colitis"}}},
     "fn": lambda a: causal_graph.disease_alignment(
         a["gene_symbol"], disease=a.get("disease", "ulcerative colitis"))},
]
_FN = {t["name"]: t["fn"] for t in TOOLS}


def _handle(msg: dict) -> dict | None:
    mid, method = msg.get("id"), msg.get("method")
    if method == "initialize":
        return {"jsonrpc": "2.0", "id": mid, "result": {
            "protocolVersion": PROTOCOL_VERSION,
            "capabilities": {"tools": {}},
            "serverInfo": {"name": SERVER_NAME,
                           "version": CONTRACT_VERSION}}}
    if method == "notifications/initialized" or method == "ping":
        return ({"jsonrpc": "2.0", "id": mid, "result": {}}
                if method == "ping" else None)
    if method == "tools/list":
        return {"jsonrpc": "2.0", "id": mid, "result": {
            "tools": [{k: t[k] for k in ("name", "description", "inputSchema")}
                      for t in TOOLS]}}
    if method == "tools/call":
        p = msg.get("params", {})
        fn = _FN.get(p.get("name"))
        if fn is None:
            return {"jsonrpc": "2.0", "id": mid, "error": {
                "code": -32602, "message": f"unknown tool: {p.get('name')}"}}
        try:
            return {"jsonrpc": "2.0", "id": mid,
                    "result": _ser(fn(p.get("arguments", {})))}
        except Exception as e:  # noqa: BLE001 — MCP 层也不许裸抛
            return {"jsonrpc": "2.0", "id": mid, "error": {
                "code": -32603, "message": f"{type(e).__name__}: {e}"}}
    if mid is not None:
        return {"jsonrpc": "2.0", "id": mid, "error": {
            "code": -32601, "message": f"method not found: {method}"}}
    return None


def serve():
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            msg = json.loads(line)
        except json.JSONDecodeError:
            continue
        resp = _handle(msg)
        if resp is not None:
            sys.stdout.write(json.dumps(resp, ensure_ascii=False) + "\n")
            sys.stdout.flush()


def selftest():
    cases = [
        {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {}},
        {"jsonrpc": "2.0", "id": 2, "method": "tools/list", "params": {}},
        {"jsonrpc": "2.0", "id": 3, "method": "tools/call",
         "params": {"name": "disease_alignment",
                    "arguments": {"gene_symbol": "CD27"}}},
        {"jsonrpc": "2.0", "id": 4, "method": "tools/call",
         "params": {"name": "gene_disease_de",
                    "arguments": {"gene_symbol": "IL23R",
                                  "disease": "Crohn's disease"}}},
        {"jsonrpc": "2.0", "id": 5, "method": "tools/call",
         "params": {"name": "causal_program_graph", "arguments": {}}},
    ]
    for c in cases:
        resp = _handle(c)
        assert resp is not None and "result" in resp, f"FAIL: {c['method']}"
        if c["method"] == "tools/list":
            n = len(resp["result"]["tools"])
            print(f"tools/list: {n} tools")
            assert n == 8
        elif c["method"] == "tools/call":
            payload = json.loads(resp["result"]["content"][0]["text"])
            if c["params"]["name"] == "disease_alignment":
                assert payload["outputs"]["rank"] == 1
                print("disease_alignment(CD27): rank #1 ✓")
            elif c["params"]["name"] == "gene_disease_de":
                assert payload["outputs"]["covered"] is False
                assert payload["context_match_score"] == 0.0
                print("gene_disease_de(Crohn): OOD 降级 ✓")
            elif c["params"]["name"] == "causal_program_graph":
                m = payload["outputs"]["graph"]["model"]
                assert m["n_correct"] == 94
                print(f"causal_program_graph: {m['n_correct']}/{m['n_hits']} ✓")
        else:
            print(f"{c['method']}: ✓")
    print("MCP SELFTEST ALL PASS")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        serve()
