# TargetDiscovery Agent

面向疾病驱动的药物靶点发现的可追溯、可恢复 Agent：把遗传学、疾病情境组学、扰动、机制、成药性与安全性证据
连成可排序的候选、TargetCard 与可证伪的实验设计。内部的评分标准与基准是质量闸门，不是产品本身。

## 关于这个仓库

这是**团队项目**。团队权威仓库为 [`ocean-debug/Target`](https://github.com/ocean-debug/Target)，
本仓库是我在该项目中所写代码的个人镜像，便于独立查看与复跑。
团队约定成员姓名与工作流对应关系不进入仓库，此处同样不列个人姓名。
已移除运行归档与汇报产物，只保留代码、基准、测试与 schema。

## 结构

```
src/target_agent/     主链：planner / graphs / kernel / cards / contracts
  provenance/           来源与 Trace
  tools/                文献、组学、遗传学、临床试验等工具
benchmark/            BM-01..BM-14 基准、疾病库题集、消融与盲排协议
training/             Reviewer LoRA：数据、训练、留出评估与远程 GPU runbook
schemas/              由 Pydantic 生成的 JSON Schema（公共合同）
tests/                74 个测试文件
docs/ scripts/ cases/ skills/ configs/ workflows/
```

公共合同版本 `2.2.0` 由 `src/target_agent/contracts.py` 定义。
两套执行引擎并行并做 parity 测试：手写状态机与 LangGraph `StateGraph`（默认，`--runtime legacy` 可退回）。

## 跑起来

```bash
pip install -e .
cp .env.example .env            # 密钥走环境变量，不要写进仓库
python -m target_agent --help
python benchmark/runner.py      # 非 live 模式应满分
```

## 结果与口径

- **基准**：`benchmark/goldset_v2.jsonl` 定义 14 个非 live 合同/回归任务（BM-01..BM-14，fake + unit 模式）
  与 3 个可选 live 任务。非 live 模式 14 任务 / 30 断言 / score 1.0；**3 个 live 任务默认 SKIPPED**。
  **这不是外部盲测的生物学结果。**
- **疾病库**：18 个疾病，每个 `ontology_id`（MONDO/EFO）经 EBI OLS 实时校验；
  四类任务模板按 50/20/15/15 构成（normal / missing_context / conflicting_evidence / trap）。
  72 任务 / 270 断言全通过——**bucket 标签本身不等于该行为已被检出或修复**。
- **Reviewer LoRA**：30 行留出上 adapter 的 `json_valid` / `category_match` / `no_false_complete` /
  `safe_action` / `fully_correct` 均为 1.0，base 的 `category_match` / `safe_action` / `fully_correct` 为 0.0。
  **一个 30 行、模板一致的留出集不足以证明开放世界下的 Reviewer 质量**；运行时确定性闸门仍然优先，
  adapter 只作为可选的探针式确认层，解析或类别失败即静默丢弃。
- **严格人类遗传学通道**：只接受带校验和、研究/基因组版本/人群链接与变异层 harmonization manifest 的
  GWAS summary statistics、SuSiE 可信集与 coloc 结果；仅有 GWAS 的位点保持未解析，**禁止最近基因映射**。

## 边界

PyDESeq2 只接受非负整数计数；连续表达需显式启用 limma 后端。
CELLxGENE Census 为单独诊断的可选后端。UC 快照、实测 T 细胞扰动与 DeltaFactor 为默认关闭的兼容插件。
MCH/K562 作为孤立的因果建模金标样本保留。

上游原始 README 保留为 `README_upstream.md`。

> CI 配置原位于 `.github/workflows/`，因发布所用令牌无 workflow 权限而移至 `ci/`，内容未改。
