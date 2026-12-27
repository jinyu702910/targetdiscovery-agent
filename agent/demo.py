# -*- coding: utf-8 -*-
"""
demo.py — DeeCamp 科研 Agent 5 分钟 Demo: 溃疡性结肠炎靶点发现
================================================================
任务书验收标准: 连续运行三次成功; 失败时能降级、解释或拒绝。

用法:
  python -m agent.demo            # 跑一次 UC demo
  python -m agent.demo --times 3  # 验收模式: 连跑三次
  python -m agent.demo --no-cache # 不用缓存(真实打满网络请求, 慢)
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from agent.agent import ResearchAgent
from agent.schemas import TaskSpec


def run_once(use_cache: bool = True) -> dict:
    spec = TaskSpec(
        question="溃疡性结肠炎(UC)的候选药物靶点发现: "
                 "整合遗传关联、病人组学、扰动数据与成药性, 给出排序与验证路线",
        disease="ulcerative colitis",
        entry_mode="disease",
        max_targets=8,
    )
    agent = ResearchAgent(candidate_pool_size=12, use_cache=use_cache)
    return agent.run(spec)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--times", type=int, default=1)
    ap.add_argument("--no-cache", action="store_true")
    args = ap.parse_args()

    results = []
    for i in range(args.times):
        print(f"\n########## Demo 第 {i+1}/{args.times} 次 ##########")
        t0 = time.time()
        res = run_once(use_cache=not args.no_cache)
        res["elapsed_s"] = round(time.time() - t0, 1)
        results.append(res)
        print(f"第 {i+1} 次: {res['status']} | 耗时 {res['elapsed_s']}s")
        if res.get("top_targets"):
            for g, s, d in res["top_targets"]:
                print(f"   {g:10s} score={s:.3f}  {d}")

    ok = sum(1 for r in results if r["status"] in ("done", "degraded"))
    print(f"\n=== 验收: {ok}/{args.times} 次成功 ===")
    return 0 if ok == args.times else 1


if __name__ == "__main__":
    sys.exit(main())
