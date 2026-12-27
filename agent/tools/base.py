# -*- coding: utf-8 -*-
"""
base.py — 工具基类: 重试 / 超时 / 缓存 / 标准化返回

铁律(任务书 §7 "先定合同再开发"):
- 工具失败不许抛裸异常, 一律返回 ToolResult(ok=False, error=...),
  由 Agent 的 Critic/降级逻辑决定怎么办。
- 网络工具: timeout=30s, 指数退避重试 3 次。
- 所有结果按 (tool, version, inputs) 哈希缓存到本地 JSON, 断网/限流时可复现。
"""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path
from typing import Any, Callable

from ..schemas import ToolResult

CACHE_DIR = Path(__file__).resolve().parents[1] / "cache"
CACHE_DIR.mkdir(exist_ok=True)

MAX_RETRIES = 3
TIMEOUT_S = 30


def _cache_key(tool_name: str, version: str, inputs: dict) -> str:
    raw = json.dumps({"t": tool_name, "v": version, "i": inputs},
                     sort_keys=True, ensure_ascii=False)
    return hashlib.sha256(raw.encode()).hexdigest()[:24]


def _cache_path(key: str) -> Path:
    return CACHE_DIR / f"{key}.json"


def run_with_contract(tool_name: str, version: str, inputs: dict,
                      fn: Callable[[], dict[str, Any]],
                      use_cache: bool = True) -> ToolResult:
    """统一执行包装: fn() 返回 {"outputs": ..., "evidences": [...]}。"""
    key = _cache_key(tool_name, version, inputs)
    if use_cache:
        p = _cache_path(key)
        if p.exists():
            try:
                cached = json.loads(p.read_text(encoding="utf-8"))
                cached["cached"] = True
                return ToolResult(**cached)
            except Exception:
                pass  # 缓存损坏则当没命中

    t0 = time.time()
    last_err = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            payload = fn()
            res = ToolResult(
                tool_name=tool_name, tool_version=version, ok=True,
                inputs=inputs, outputs=payload.get("outputs", {}),
                evidences=payload.get("evidences", []),
                elapsed_ms=int((time.time() - t0) * 1000),
                quality_flags=payload.get("quality_flags", []),
                context_match_score=payload.get("context_match_score"),
            )
            try:  # 只缓存成功结果
                _cache_path(key).write_text(
                    res.model_dump_json(), encoding="utf-8")
            except Exception:
                pass
            return res
        except Exception as e:  # noqa: BLE001 — 合同要求失败不外抛
            last_err = f"{type(e).__name__}: {e}"
            time.sleep(min(2 ** attempt, 8))
    return ToolResult(
        tool_name=tool_name, tool_version=version, ok=False,
        inputs=inputs, error=f"重试 {MAX_RETRIES} 次后仍失败: {last_err}",
        elapsed_ms=int((time.time() - t0) * 1000),
        quality_flags=["tool_failure"],
    )
