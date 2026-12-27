# -*- coding: utf-8 -*-
"""
opentargets.py — Open Targets Platform GraphQL 工具(真实接口, 免密钥)
====================================================================
三个能力(字段名已于 2026-08-01 对线上 v4 schema 实测确认):
1. resolve_disease: 疾病名 → MONDO/EFO id
2. disease_association: 疾病 → 靶点关联评分(总分 + genetic_association 等分项)
3. target_profile: 靶点 → 已知药物/临床阶段、安全性事件、遗传约束、可成药性
"""
from __future__ import annotations

import requests

from ..schemas import Evidence, EvidenceClass, ToolResult
from .base import TIMEOUT_S, run_with_contract

TOOL_NAME = "opentargets"
TOOL_VERSION = "1.0.0"
API = "https://api.platform.opentargets.org/api/v4/graphql"


def _gql(query: str, variables: dict | None = None) -> dict:
    r = requests.post(API, json={"query": query, "variables": variables or {}},
                      timeout=TIMEOUT_S)
    r.raise_for_status()
    payload = r.json()
    if "errors" in payload:
        raise RuntimeError(str(payload["errors"])[:300])
    return payload["data"]


def resolve_disease(name: str, use_cache: bool = True) -> ToolResult:
    def _fn():
        data = _gql('{ search(queryString: "%s", entityNames: ["disease"], '
                    'page:{index:0,size:5}) { hits { id name } } }' % name.replace('"', ''))
        hits = data["search"]["hits"]
        if not hits:
            raise RuntimeError(f"Open Targets 未找到疾病: {name}")
        return {"outputs": {"disease_id": hits[0]["id"],
                            "disease_name": hits[0]["name"],
                            "candidates": hits}}
    return run_with_contract(TOOL_NAME + ":resolve_disease", TOOL_VERSION,
                             {"name": name}, _fn, use_cache)


def disease_association(disease_id: str, size: int = 30,
                        use_cache: bool = True) -> ToolResult:
    def _fn():
        data = _gql('''query($id:String!,$sz:Int!){ disease(efoId:$id){ name
          associatedTargets(page:{index:0,size:$sz}){ count rows{
            target{ approvedSymbol } score datatypeScores{ id score } } } } }''',
            {"id": disease_id, "sz": size})
        d = data["disease"]
        if d is None:
            raise RuntimeError(f"Open Targets 无此疾病 id: {disease_id}")
        rows = []
        evidences = []
        for r in d["associatedTargets"]["rows"]:
            sym = r["target"]["approvedSymbol"]
            dt = {x["id"]: x["score"] for x in r["datatypeScores"]}
            rows.append({"gene_symbol": sym, "overall_score": r["score"],
                         "genetic_association": dt.get("genetic_association", 0.0),
                         "clinical": dt.get("clinical", 0.0),
                         "literature": dt.get("literature", 0.0),
                         "rna_expression": dt.get("rna_expression", 0.0)})
            evidences.append(Evidence(
                evidence_class=EvidenceClass.LITERATURE,
                claim=(f"Open Targets 关联评分: {sym} ↔ {d['name']} "
                       f"总分 {r['score']:.3f} (遗传 {dt.get('genetic_association', 0):.3f}, "
                       f"临床 {dt.get('clinical', 0):.3f})"),
                source_uri=f"https://platform.opentargets.org/disease/{disease_id}",
                gene_symbol=sym, disease=d["name"],
                effect={"overall_score": r["score"], **dt},
                quality_flags=["database_aggregated_score"],
                confidence="high"))
        return {"outputs": {"disease_name": d["name"], "associations": rows,
                            "total_count": d["associatedTargets"]["count"]},
                "evidences": evidences}
    return run_with_contract(TOOL_NAME + ":disease_association", TOOL_VERSION,
                             {"disease_id": disease_id, "size": size}, _fn, use_cache)


def target_profile(gene_symbol: str, use_cache: bool = True) -> ToolResult:
    def _fn():
        s = _gql('{ search(queryString: "%s", entityNames: ["target"], '
                 'page:{index:0,size:3}) { hits { id name } } }' % gene_symbol.replace('"', ''))
        hits = [h for h in s["search"]["hits"] if h["name"] == gene_symbol]
        if not hits:
            raise RuntimeError(f"Open Targets 未找到靶点: {gene_symbol}")
        ensembl = hits[0]["id"]
        data = _gql('''query($id:String!){ target(ensemblId:$id){ approvedSymbol
          drugAndClinicalCandidates{ count rows{ maxClinicalStage
            drug{ name drugType maximumClinicalStage } } }
          safetyLiabilities{ event datasource }
          geneticConstraint{ constraintType score }
          tractability{ modality label value } } }''', {"id": ensembl})
        t = data["target"]
        drugs = [{"name": r["drug"]["name"], "type": r["drug"]["drugType"],
                  "max_phase": r["drug"].get("maximumClinicalStage")}
                 for r in t["drugAndClinicalCandidates"]["rows"]]
        safety = [{"event": x["event"], "source": x["datasource"]}
                  for x in t["safetyLiabilities"]]
        tract = [x for x in t["tractability"] if x["value"]]
        lof = [c["score"] for c in t["geneticConstraint"]
               if c["constraintType"] == "lof"]
        profile = {"ensembl_id": ensembl, "drugs": drugs,
                   "n_drugs": t["drugAndClinicalCandidates"]["count"],
                   "safety_events": safety, "tractability_true": tract,
                   "lof_constraint_score": lof[0] if lof else None}
        ev = Evidence(
            evidence_class=EvidenceClass.LITERATURE,
            claim=(f"{gene_symbol}: Open Targets 记录在研/上市药物 "
                   f"{profile['n_drugs']} 个, 安全性事件 {len(safety)} 条, "
                   f"LoF 约束分数 {profile['lof_constraint_score']}"),
            source_uri=f"https://platform.opentargets.org/target/{ensembl}",
            gene_symbol=gene_symbol,
            effect={"n_drugs": profile["n_drugs"],
                    "n_safety_events": len(safety)},
            quality_flags=["database_aggregated_score"] +
                          (["no_known_drugs_in_opentargets"] if not drugs else []),
            confidence="high")
        return {"outputs": profile, "evidences": [ev]}
    return run_with_contract(TOOL_NAME + ":target_profile", TOOL_VERSION,
                             {"gene_symbol": gene_symbol}, _fn, use_cache)
