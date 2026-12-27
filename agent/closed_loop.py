# -*- coding: utf-8 -*-
"""
closed_loop.py — 闭环实验设计(BioDiscoveryAgent 模式的本项目实现)
==================================================================
模式来源: Roohani et al., ICLR 2025 (arXiv:2405.17631)。
⚠️ 我们只借鉴"轮次制闭环"这一科学模式, 未使用其任何代码/prompt 原文:
每轮 Proposer 从未测基因中选一批 → Oracle 返回实测打分(模拟湿实验)
→ 命中计入 topmovers → 历史追加进下一轮上下文。

与论文的三处实质差异(我们的增强):
1. Oracle 用真实 IL-2 全基因组筛选(18,939 基因, 654 命中), 且
   PriorKnowledgeProposer 的"先验"来自本项目 GSE190604 CRISPRa 实测
   疾病对齐 —— 跨数据集外部证据, 不是真值泄漏。
2. 提案审查(evidence review): 每轮提案先过 review_proposal(),
   非法符号/已测基因/重复一律拒绝并重提, 全程留 Trace。
3. LLMProposer 走 OpenAI 兼容接口(env: LLM_API_KEY/LLM_BASE_URL),
   无密钥时自动降级为 PriorKnowledgeProposer, 链条永远可跑。
"""
from __future__ import annotations

import json
import os
import random
import time
import uuid
from pathlib import Path

import numpy as np
import pandas as pd

DATA_DIR = Path(__file__).resolve().parent / "data" / "closed_loop"
OUT_DIR = Path(__file__).resolve().parent / "runs" / "closed_loop"


# ---------------------------------------------------------------- Oracle
class Oracle:
    """模拟湿实验筛选: 给定基因, 返回该基因的真实测量打分。"""

    def __init__(self, dataset: str = "IL2"):
        gt = pd.read_csv(DATA_DIR / f"ground_truth_{dataset}.csv")
        self.scores = dict(zip(gt["Gene"], gt["Score"]))
        self.hits = set(np.load(DATA_DIR / f"topmovers_{dataset}.npy"))
        self.universe = set(self.scores)
        prompt = json.loads((DATA_DIR / f"{dataset}.json").read_text())
        self.task, self.measurement = prompt["Task"], prompt["Measurement"]

    def measure(self, genes: list[str]) -> dict[str, float]:
        return {g: self.scores[g] for g in genes if g in self.scores}


# ---------------------------------------------------------------- 提案审查
def review_proposal(proposed: list[str], universe: set[str],
                    tested: set[str]) -> tuple[list[str], list[str]]:
    """证据审查: 过滤非法/已测/重复提案, 返回 (接受, 拒绝原因)。"""
    seen, accepted, rejects = set(), [], []
    for g in proposed:
        g = g.strip().strip(".").upper()
        if not g:
            continue
        if g in seen:
            rejects.append(f"{g}: 重复提案")
        elif g in tested:
            rejects.append(f"{g}: 已测试过(违反闭环规则)")
        elif g not in universe:
            rejects.append(f"{g}: 非合法 HGNC 符号或不在筛选宇宙内")
        else:
            seen.add(g)
            accepted.append(g)
    return accepted, rejects


# ---------------------------------------------------------------- Proposer
class Proposer:
    name = "base"

    def propose(self, oracle: Oracle, history: list[dict], k: int,
                rng: random.Random) -> tuple[list[str], str]:
        raise NotImplementedError


class RandomProposer(Proposer):
    """下界基线。"""
    name = "random"

    def propose(self, oracle, history, k, rng):
        tested = {g for h in history for g in h["measured"]}
        pool = sorted(oracle.universe - tested)
        return rng.sample(pool, k), "uniform random baseline"


class PriorKnowledgeProposer(Proposer):
    """外部先验驱动: 用 GSE190604 CRISPRa 疾病对齐分数排序未测基因,
    先验用尽后随机补充。先验与 IL2 真值来自不同数据集, 无泄漏。"""
    name = "crispra_prior"

    def __init__(self):
        align = pd.read_csv(Path(__file__).resolve().parents[1] /
                            "nature_framework" / "results" /
                            "uc_target_alignment.csv")
        # 先验分: |alignment| 越大越可能强烈影响 T 细胞功能
        self.prior = dict(zip(align["target"],
                              align["disease_alignment"].abs()))

    def propose(self, oracle, history, k, rng):
        tested = {g for h in history for g in h["measured"]}
        pool = oracle.universe - tested
        ranked = sorted((g for g in pool if g in self.prior),
                        key=lambda g: -self.prior[g])
        picked = ranked[:k]
        if len(picked) < k:  # 先验耗尽 → 随机补满(如实地)
            picked += rng.sample(sorted(pool - set(picked)), k - len(picked))
        rationale = (f"top CRISPRa |alignment| priors for {len(ranked[:k])} "
                     f"genes, random fill for {k - len(ranked[:k])}")
        return picked, rationale


class LLMProposer(Proposer):
    """LLM 驱动(OpenAI 兼容接口)。无密钥 → 降级到 crispra_prior。"""
    name = "llm"

    PROMPT = """You are designing round {rd} of a closed-loop CRISPR screen.

Research task: {task}
Measured quantity: {measurement}
Genes already tested (do NOT repeat): {tested}
Results so far (gene: score):
{results}

Based on these results and your biological prior knowledge, propose {k} new
HGNC gene symbols to test next, that you expect to have extreme scores.
Answer with ONLY a numbered list like: 1. GENE1 2. GENE2 ..."""

    def __init__(self):
        self.api_key = os.environ.get("LLM_API_KEY")
        self.base_url = os.environ.get("LLM_BASE_URL",
                                       "https://api.openai.com/v1")
        self.model = os.environ.get("LLM_MODEL", "gpt-4o-mini")
        self._fallback = PriorKnowledgeProposer()

    @property
    def available(self) -> bool:
        return bool(self.api_key)

    def propose(self, oracle, history, k, rng):
        if not self.available:
            genes, why = self._fallback.propose(oracle, history, k, rng)
            return genes, f"LLM_API_KEY 未配置, 降级: {why}"
        import requests
        tested = sorted({g for h in history for g in h["measured"]})
        results = "\n".join(
            f"{g}: {s:+.3f}" for h in history[-2:]
            for g, s in h["measured"].items()) or "(none yet)"
        prompt = self.PROMPT.format(rd=len(history) + 1, task=oracle.task,
                                    measurement=oracle.measurement,
                                    tested=", ".join(tested[-200:]),
                                    results=results, k=k)
        r = requests.post(f"{self.base_url}/chat/completions",
                          headers={"Authorization": f"Bearer {self.api_key}"},
                          json={"model": self.model,
                                "messages": [{"role": "user", "content": prompt}],
                                "temperature": 0.4}, timeout=60)
        r.raise_for_status()
        text = r.json()["choices"][0]["message"]["content"]
        import re
        genes = re.findall(r"\d+[.)]\s*([A-Za-z0-9-]+)", text)
        return genes[:k], f"LLM({self.model}) proposal, raw {len(genes)} genes"


# ---------------------------------------------------------------- 闭环主循环
def run_closed_loop(proposer: Proposer, dataset: str = "IL2",
                    rounds: int = 5, batch: int = 32,
                    seed: int = 7) -> dict:
    oracle = Oracle(dataset)
    rng = random.Random(seed)
    run_id = f"cl-{uuid.uuid4().hex[:8]}"
    history, log = [], []
    tested: set[str] = set()

    for rd in range(1, rounds + 1):
        proposed, rationale = proposer.propose(oracle, history, batch, rng)
        accepted, rejects = review_proposal(proposed, oracle.universe, tested)
        # 审查后不足 k 个 → 随机补满并记录(诚实降级, 不静默)
        if len(accepted) < batch:
            fill = rng.sample(sorted(oracle.universe - tested - set(accepted)),
                              batch - len(accepted))
            accepted += fill
            rejects.append(f"审查后不足 {batch} 个, 随机补充 {len(fill)} 个")
        measured = oracle.measure(accepted)
        hits = sorted(g for g in measured if g in oracle.hits)
        history.append({"round": rd, "measured": measured})
        tested |= set(accepted)
        log.append({"round": rd, "rationale": rationale,
                    "n_proposed": len(proposed), "n_rejected": len(rejects),
                    "rejects": rejects, "n_hits": len(hits), "hits": hits,
                    "cum_hits": sum(h["n_hits"] for h in log) + len(hits)})
        print(f"  round {rd}: hits {len(hits)}/{batch} "
              f"(cum {log[-1]['cum_hits']})", flush=True)

    n_total = len(oracle.universe)
    random_expect = [round(batch * (i + 1) * len(oracle.hits) / n_total, 1)
                     for i in range(rounds)]
    result = {
        "run_id": run_id, "dataset": dataset, "proposer": proposer.name,
        "rounds": rounds, "batch": batch, "seed": seed,
        "task": oracle.task, "measurement": oracle.measurement,
        "n_universe": n_total, "n_hit_genes": len(oracle.hits),
        "per_round": log,
        "cum_hits": [h["cum_hits"] for h in log],
        "random_expectation_cum_hits": random_expect,
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / f"{run_id}_{proposer.name}.json"
    out.write_text(json.dumps(result, ensure_ascii=False, indent=2),
                   encoding="utf-8")
    print(f"saved → {out}")
    return result


if __name__ == "__main__":
    print("== random baseline ==")
    run_closed_loop(RandomProposer(), rounds=5, batch=32, seed=7)
    print("== CRISPRa prior ==")
    run_closed_loop(PriorKnowledgeProposer(), rounds=5, batch=32, seed=7)
    print("== LLM (auto-fallback if no key) ==")
    run_closed_loop(LLMProposer(), rounds=5, batch=32, seed=7)
