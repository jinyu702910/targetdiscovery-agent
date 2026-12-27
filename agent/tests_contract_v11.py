# -*- coding: utf-8 -*-
"""合同 v1.1.0 + causal_graph 工具 + 多疾病泛化的单元级验收。"""
from agent.tools import causal_graph, omics
from agent.schemas import CausalGraph

# 1. causal graph
r = causal_graph.gene_program_trait_graph("MCH")
g = CausalGraph(**r.outputs["graph"])
print("graph ok:", r.ok, "| nodes", len(g.nodes), "| edges", len(g.edges),
      "| acc", g.model.n_correct, "/", g.model.n_hits,
      "| ctx", r.context_match_score)
assert r.ok and len(g.nodes) == 54 and len(g.edges) == 135

# 2. disease alignment: CD27 应为 #1
r2 = causal_graph.disease_alignment("CD27")
print("CD27 alignment: #", r2.outputs.get("rank"), "/", r2.outputs.get("n_targets"),
      "| claim_class:", r2.evidences[0].claim_class,
      "| stance:", r2.evidences[0].stance)
assert r2.outputs["rank"] == 1 and r2.evidences[0].claim_class == "OBSERVED"

# 3. omics OOD: Crohn's 应优雅降级
r3 = omics.gene_disease_de("IL23R", disease="Crohn's disease")
print("Crohn omics covered:", r3.outputs.get("covered"),
      "| ctx:", r3.context_match_score, "| flags:", r3.quality_flags)
assert r3.ok and r3.outputs["covered"] is False and r3.context_match_score == 0.0

# 4. omics UC 正常
r4 = omics.gene_disease_de("CD27", disease="ulcerative colitis")
print("UC CD27 strata:", r4.outputs["n_tested_strata"],
      "sig:", r4.outputs["n_significant"], "| ctx:", r4.context_match_score)
assert r4.outputs["n_tested_strata"] > 0 and r4.context_match_score == 1.0

print("ALL PASS")
