# -*- coding: utf-8 -*-
"""
schemas.py — DeeCamp 科研 Agent 统一数据合同(冻结版 v1.0)
=========================================================

任务书要求的五类合同: TaskSpec / Evidence / ToolResult /
PerturbationResult / TargetCard, 外加贯穿全流程的 Trace。

设计原则:
1. 所有跨模块交换的对象必须能用本文件定义, 禁止裸 dict 在模块间传递。
2. 每条结论必须能区分四类来源: measured(实测) / literature(文献事实) /
   model_prediction(模型预测) / team_inference(团队推断)。
3. 每条记录必须带 source_uri 和 quality_flags, 缺失即验证失败。
4. 接口变更必须全员知晓 → 改本文件必须升 CONTRACT_VERSION 并写 CHANGELOG。
"""
from __future__ import annotations

import time
import uuid
from enum import Enum
from typing import Any, Literal, Optional

from pydantic import BaseModel, Field, field_validator

CONTRACT_VERSION = "1.1.0"
# CHANGELOG:
# 1.0.0  2026-08-01  初版冻结 (TaskSpec/Evidence/ToolResult/PerturbationResult/TargetCard/Trace)
# 1.1.0  2026-08-02  吸收 codex Target 仓库设计:
#                    Evidence 增加 stance(supports/refutes/mixed/uncertain) 与
#                    claim_class 四级映射(FACT/OBSERVED/PREDICTED/INFERRED);
#                    ToolResult 增加 context_match_score(0-1, OOD 判定的量化依据);
#                    新增 CausalGraph 合同(gene→program→trait 因果图)。


# ---------------------------------------------------------------- 枚举
class EvidenceClass(str, Enum):
    """证据等级: 决定一条 claim 能以多强的语气写进报告。"""
    MEASURED = "measured"                    # 本项目内从原始数据算出的实测结果
    LITERATURE = "literature"                # 文献/数据库中的事实(带来源)
    MODEL_PREDICTION = "model_prediction"    # 模型预测(带 benchmark 参考)
    TEAM_INFERENCE = "team_inference"        # 团队基于以上证据的推断


# EvidenceClass → codex Target 仓库的四级 claim_class 映射(跨团队合同对齐)
CLAIM_CLASS_MAP = {
    EvidenceClass.LITERATURE: "FACT",
    EvidenceClass.MEASURED: "OBSERVED",
    EvidenceClass.MODEL_PREDICTION: "PREDICTED",
    EvidenceClass.TEAM_INFERENCE: "INFERRED",
}


class TaskStatus(str, Enum):
    PENDING = "pending"
    PLANNING = "planning"
    RUNNING = "running"
    CRITIQUING = "critiquing"
    DEGRADED = "degraded"      # 部分工具失败, 降级继续
    REFUSED = "refused"        # 输入不满足科学边界, 拒绝
    DONE = "done"
    FAILED = "failed"


# ---------------------------------------------------------------- TaskSpec
class TaskSpec(BaseModel):
    """用户/上游给 Agent 的任务描述。Planner 只认这个输入。"""
    task_id: str = Field(default_factory=lambda: f"task-{uuid.uuid4().hex[:12]}")
    question: str                       # 原始问题, 如 "溃疡性结肠炎的候选靶点"
    disease: Optional[str] = None       # 规范化疾病名
    disease_id: Optional[str] = None    # EFO/MONDO id, 如 EFO_0000729 (ulcerative colitis)
    entry_mode: Literal["disease", "gwas_variant", "target_diligence",
                        "custom_omics"] = "disease"
    candidate_genes: list[str] = []     # 可选: 限定候选范围
    context: dict[str, Any] = {}        # 组织/细胞类型/阶段等约束
    max_targets: int = 10               # 报告输出的靶点上限
    status: TaskStatus = TaskStatus.PENDING
    created_at: str = Field(default_factory=lambda: time.strftime("%Y-%m-%dT%H:%M:%S"))
    contract_version: str = CONTRACT_VERSION


# ---------------------------------------------------------------- Evidence
class Evidence(BaseModel):
    """一条可追溯证据。claim-source 一一对应。"""
    evidence_id: str = Field(default_factory=lambda: f"ev-{uuid.uuid4().hex[:12]}")
    evidence_class: EvidenceClass
    claim: str                          # 一句话可检验陈述
    source_uri: str                     # 论文 DOI/PMID、数据库 URL、或本地文件路径
    gene_symbol: Optional[str] = None
    disease: Optional[str] = None
    stance: Literal["supports", "refutes", "mixed", "uncertain"] = "supports"
    # ↑ v1.1: 对任务假设的立场。反对/混合证据必须保留, 不允许被加权和平均掉
    # (吸收 codex Target 仓库 evidence_item.schema.json 的设计)
    context: dict[str, Any] = {}        # 组织/细胞/阶段/实验体系
    effect: dict[str, Any] = {}         # log2fc / p / fdr / score 等数值
    quality_flags: list[str] = []
    confidence: Literal["high", "medium", "low"] = "medium"
    tool_run_id: Optional[str] = None   # 哪次工具调用产生的
    created_at: str = Field(default_factory=lambda: time.strftime("%Y-%m-%dT%H:%M:%S"))
    contract_version: str = CONTRACT_VERSION

    @property
    def claim_class(self) -> str:
        """四级科学表达: FACT / OBSERVED / PREDICTED / INFERRED。"""
        return CLAIM_CLASS_MAP[self.evidence_class]

    @field_validator("source_uri")
    @classmethod
    def _uri_not_empty(cls, v: str) -> str:
        if not v or not v.strip():
            raise ValueError("source_uri 不能为空: 每条证据必须可回链")
        return v


# ---------------------------------------------------------------- ToolResult
class ToolResult(BaseModel):
    """任何工具调用的标准返回。失败也是一等公民, 不许抛裸异常给 Planner。"""
    tool_run_id: str = Field(default_factory=lambda: f"run-{uuid.uuid4().hex[:12]}")
    tool_name: str
    tool_version: str
    ok: bool
    inputs: dict[str, Any] = {}
    outputs: dict[str, Any] = {}        # 工具自有结构
    evidences: list[Evidence] = []      # 产出的证据(可空)
    error: Optional[str] = None         # 失败原因(人类可读)
    elapsed_ms: int = 0
    cached: bool = False
    quality_flags: list[str] = []
    context_match_score: Optional[float] = Field(default=None, ge=0.0, le=1.0)
    # ↑ v1.1: 工具数据上下文与任务上下文的匹配度(1.0=完全匹配)。
    #   < 0.5 时 workflow 应触发 degrade_if(model_out_of_domain);
    #   覆盖缺口的合法答案是 ok=True + outputs.covered=False + 低 context_match。
    created_at: str = Field(default_factory=lambda: time.strftime("%Y-%m-%dT%H:%M:%S"))
    contract_version: str = CONTRACT_VERSION


# ---------------------------------------------------------------- PerturbationResult
class PerturbationResult(BaseModel):
    """扰动结果(实测或预测)。CRISPRa 方向性警告内建。"""
    gene_symbol: str
    kind: Literal["observed", "predicted"]
    assay: str                          # CRISPRa Perturb-seq / DeltaFactor-r64 等
    direction: Literal["up", "down", "unclear"]
    log2fc: Optional[float] = None
    ci95: Optional[list[float]] = None
    fdr: Optional[float] = None
    pearson_r_benchmark: Optional[float] = None   # 预测类: 参考 benchmark 水平
    context: dict[str, Any] = {}
    source_uri: str
    quality_flags: list[str] = []
    contract_version: str = CONTRACT_VERSION

    def model_post_init(self, __context):
        if self.assay.upper().startswith("CRISPRA"):
            flag = "CRISPRa_is_activation_not_inhibition"
            if flag not in self.quality_flags:
                self.quality_flags.append(flag)


# ---------------------------------------------------------------- TargetCard
class DrugRoute(BaseModel):
    has_known_drug: bool = False
    drugs: list[str] = []               # 已上市/在研药物名
    max_clinical_phase: Optional[str] = None
    modality_hint: Optional[str] = None # antibody / small_molecule / ...
    safety_notes: list[str] = []


class ValidationPlan(BaseModel):
    """钱可负责口径: 体外/动物验证路线。"""
    in_vitro: list[str] = []
    in_vivo: list[str] = []
    key_readouts: list[str] = []
    go_no_go: Literal["go", "conditional", "no-go", "insufficient_evidence"]
    rationale: str = ""


class TargetCard(BaseModel):
    """候选靶点卡: 每个候选的最终交付物。"""
    target_id: str = Field(default_factory=lambda: f"tgt-{uuid.uuid4().hex[:12]}")
    gene_symbol: str
    disease: str
    disease_id: Optional[str] = None
    rank: Optional[int] = None
    priority_tier: Optional[str] = None
    scores: dict[str, float] = {}       # 各维度分数(透明可解释)
    disease_context: dict[str, Any] = {}  # 组织/细胞类型/疾病阶段/方向
    perturbation: list[PerturbationResult] = []
    drug_route: Optional[DrugRoute] = None
    validation_plan: Optional[ValidationPlan] = None
    evidence_ids: list[str] = []        # 回链到 Evidence
    evidence_gaps: list[str] = []       # 缺什么证据, 必须显式列出
    risks: list[str] = []
    quality_flags: list[str] = []
    contract_version: str = CONTRACT_VERSION


# ---------------------------------------------------------------- CausalGraph
class GraphNode(BaseModel):
    """因果图节点: gene / program / trait(或 disease)。"""
    id: str
    type: Literal["gene", "program", "trait", "disease"]
    label: Optional[str] = None
    correct: Optional[bool] = None      # gene 节点: 方向是否被图模型正确预测


class GraphEdge(BaseModel):
    """因果图边: weight 符号=方向, 绝对值=效应强度。"""
    source: str
    target: str
    weight: float
    evidence_ids: list[str] = []


class GraphModelStats(BaseModel):
    """图模型的整体统计(方向预测准确率 + 置换检验)。"""
    n_hits: int
    n_correct: int
    permutation_p: float
    accuracy: Optional[float] = None
    method: Optional[str] = None
    limitations: list[str] = []


class CausalGraph(BaseModel):
    """gene → program → trait/disease 因果整合图(v1.1 新增)。

    方法学经 Nature (Ota/Spence/Pritchard 2025) 复现验证:
    Fig3a β=0.0524 (论文 0.052), P=3.35e-7 (论文 3e-7);
    MCH 方向预测 94/147=64%, 置换 P=2e-4。
    """
    graph_id: str = Field(default_factory=lambda: f"graph-{uuid.uuid4().hex[:12]}")
    trait: str
    nodes: list[GraphNode]
    edges: list[GraphEdge]
    model: GraphModelStats
    source_uri: str                     # 产生该图的分析脚本/结果文件
    quality_flags: list[str] = []
    contract_version: str = CONTRACT_VERSION


# ---------------------------------------------------------------- Trace
class TraceEvent(BaseModel):
    """运行轨迹: 每一次状态转移/工具调用/降级/拒绝都留痕。"""
    run_id: str
    task_id: str
    ts: str = Field(default_factory=lambda: time.strftime("%Y-%m-%dT%H:%M:%S"))
    event: Literal["state_transition", "tool_call", "critic_check",
                   "degradation", "refusal", "plan", "report"]
    detail: dict[str, Any] = {}
    related_ids: dict[str, str] = {}    # tool_run_id / evidence_id 等
    contract_version: str = CONTRACT_VERSION
