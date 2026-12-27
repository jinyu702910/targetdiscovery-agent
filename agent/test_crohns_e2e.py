# -*- coding: utf-8 -*-
"""多疾病泛化端到端验证: Crohn's disease 小规模实跑。"""
from agent.agent import ResearchAgent
from agent.schemas import TaskSpec

spec = TaskSpec(
    question="Crohn's disease 的候选药物靶点",
    disease="Crohn's disease",
    entry_mode="disease",
    max_targets=3,
)
agent = ResearchAgent(candidate_pool_size=4, use_cache=True)
out = agent.run(spec)
print("STATUS:", out["status"])
print("TOP:", out.get("top_targets"))
