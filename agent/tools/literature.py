# -*- coding: utf-8 -*-
"""
literature.py — 文献检索工具 (Europe PMC REST API, 真实接口, 免密钥)
====================================================================
输入: 查询词(基因+疾病)  输出: 文献条目 + Evidence(evidence_class=literature)
合同边界: 只做检索与题录返回, 不做全文解读; 摘要解读属于下游 RAG/人工复核。
"""
from __future__ import annotations

import requests

from ..schemas import Evidence, EvidenceClass, ToolResult
from .base import TIMEOUT_S, run_with_contract

TOOL_NAME = "literature_europepmc"
TOOL_VERSION = "1.0.0"
API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


def search_literature(query: str, gene_symbol: str | None = None,
                      disease: str | None = None, page_size: int = 5,
                      use_cache: bool = True) -> ToolResult:
    inputs = {"query": query, "page_size": page_size}

    def _fn():
        r = requests.get(API, params={
            "query": query, "format": "json", "pageSize": page_size,
            "resultType": "core"}, timeout=TIMEOUT_S)
        r.raise_for_status()
        hits = r.json().get("resultList", {}).get("result", [])
        papers, evidences = [], []
        for h in hits:
            doi = h.get("doi", "")
            pmid = h.get("pmid", "")
            uri = f"https://doi.org/{doi}" if doi else \
                f"https://europepmc.org/article/MED/{pmid}"
            rec = {
                "title": h.get("title", ""),
                "journal": h.get("journalTitle", ""),
                "year": h.get("pubYear", ""),
                "doi": doi, "pmid": pmid,
                "cited_by": h.get("citedByCount", 0),
                "uri": uri,
                "abstract": (h.get("abstractText", "") or "")[:600],
            }
            papers.append(rec)
            evidences.append(Evidence(
                evidence_class=EvidenceClass.LITERATURE,
                claim=f"文献 '{rec['title']}' ({rec['journal']}, {rec['year']}) "
                      f"与查询 '{query}' 相关 (被引 {rec['cited_by']} 次)",
                source_uri=uri,
                gene_symbol=gene_symbol, disease=disease,
                context={"query": query},
                effect={"cited_by": rec["cited_by"]},
                quality_flags=["title_abstract_only", "no_fulltext_review"],
                confidence="medium",
            ))
        return {"outputs": {"papers": papers, "hit_count": len(papers)},
                "evidences": evidences}

    return run_with_contract(TOOL_NAME, TOOL_VERSION, inputs, _fn, use_cache)
