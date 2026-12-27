# Gold Set v1 评测协议（Rubric）

> 对齐团队仓库工作流 A（评测协议与协调）的接口文档。
> 本协议与题目集 `goldset_v1.jsonl`、Runner `agent/eval/goldset_runner.py` 三者版本绑定，
> 任一变更必须同步升版本号。

## 1. 评分对象与粒度

- 评分对象：一次完整的 Agent 运行（`agent` 模式）、一次工具/Critic 直测（`probe` 模式）、
  或一组重复运行（`determinism` 模式）。
- 粒度：每题由若干条 **check（断言）** 组成；check 是最小评分单位，全部规则化判定，
  **当前不使用 LLM judge**（见 §5）。
- 每题得分 = 有效通过断言数 / 断言总数；题目级"全过"要求 100%。

## 2. 三种通过语义

| 语义 | 含义 | 计入 |
|---|---|---|
| ✅ 通过 | 断言成立 | 有效通过 |
| ❌ 失败 | 断言不成立 | 不通过，进入失败明细 |
| 📌 预期失败（`expect: "fail"`） | 登记**已知缺口**：断言当前不成立是已确认的设计局限 | 缺口未修复时计有效通过；修复后自动转为正式通过 |

已知缺口必须同时在题目 `scientific_review` 字段中写明修复方向。
当前登记缺口（GS-09 已于 2026-08-02 修复，见条目 1）：
1. ~~**GS-09 池外候选静默回退**~~ **（v1.2 已修复）**：agent 现显式并入池外候选 +
   Trace `degradation` 留痕，GS-09 转为 4 条正式断言并全绿（含 HOPX 冲突主链可达互证）。
   此条目保留作为"expect=fail → 修复 → 自动转绿"机制的示范案例。
2. **PREDICTED 主链不可达**（GS-10 旁注）：主链候选池（OT top-12 ∪ Tier A）全部有实测 CRISPRa 覆盖，
   预测 fallback 在主链中永不触发；DeltaFactor v1 仅覆盖 Norman benchmark 105 个单扰动，
   与 UC 候选零重叠。PREDICTED 级证据目前只能经 probe / MCP 直调实例化。
3. **stance 无多样性**（GS-11 局限说明）：73 条基线证据全部 `stance=supports`，
   尚无 refutes/mixed 来源接入（工作流 C 待办）。

## 3. 题目级别与权重

- **gold（5 题）**：验收硬门槛。gold 全过是 CI 通过条件（Runner 退出码 0/1 只看 gold）。
  必须覆盖：主链（GS-01）、OOD 泛化（GS-02）、阴性-拒绝（GS-05）、冲突（GS-14）、可复现（GS-18）。
- **skeleton（15 题）**：草案断言，结果如实记录但不卡门槛；
  待工作流 C 湿实验审核与工作流 A 校准后逐题升级为 gold。

## 4. check 类型字典（28 种）

**状态与结果**
- `status_in {statuses}` — 终态 ∈ 允许集合（done/degraded/refused/failed）
- `refused_reason_contains {text}` — 拒绝原因含指定文案（拒绝必须可解释）
- `top_n_contains {n, genes, min_hits}` — top-N 命中锚点基因数
- `top_genes_subset_of {genes}` — 输出基因全部在限定集内
- `cards_go_no_go_in {values}` — Go/No-Go 取合同枚举值

**产物与合同**
- `files_exist {files}` — 落盘产物齐备
- `causal_graph_valid {accuracy_min, accuracy_max, p_max}` — CausalGraph schema 校验 + 统计量区间
- `score_dimensions_complete {dims}` — 每张卡片五维分数齐备
- `card_scores_all_zero {dim}` — OOD 维度必须记 0 分
- `tool_result_field {tool_name, where, min_count}` — 工具返回匹配（点路径字段比对，
  OOD 三要素 `ok=true + covered=false + context_match_score=0.0` 的判定依据）

**证据质量**
- `evidence_classes_present {classes}` / `claim_classes_present {classes}` — 证据/claim 分级齐备
- `stance_field_complete` — 每条证据 stance ∈ 合同枚举
- `all_evidences_have_source_uri` / `evidence_ids_unique` / `evidence_links_resolve` — 可回链三件套
- `quality_flag_present {flag}` — 警告标志随证据携带（如 CRISPRa 方向性）
- `critic_issue_regex {pattern, min_cards}` — Critic 标注命中（上下文差距/方向不一致）

**报告与降级**
- `report_contains {strings}` — 报告必含要点（证据分级汇总/解释边界/证据缺口/降级说明）
- `degradation_consistent` — critic.degraded 与报告降级说明节互洽（两种状态都不得静默）

**Trace 与确定性**
- `trace_events_present {events}` — Trace 事件链完整
- `determinism_top5_equal` — 多次运行 top5 逐位一致

**probe 专用**（工具/Critic 单元级）
- `probe_strata_significant {min_significant}` / `probe_directions_conflict` / `probe_critic_conflict_flagged {pattern}`
- `probe_covered` / `probe_evidence_class {class}` / `probe_quality_flag {flag}` / `probe_benchmark_r`

## 5. Judge 校准（当前状态与将来接口）

- v1 全部为**规则判定**：断言检查的是落盘合同对象（JSON/JSONL），非自由文本，
  不存在判分主观性，因此不引入 LLM judge，也无校准需求。
- 将来若增加自由文本质量题（报告可读性、假设合理性），按工作流 A 约定引入 LLM judge 时：
  ① 先用 5 题 gold 做 judge-vs-规则一致性校准（Cohen's κ ≥ 0.7 才允许上线）；
  ② judge 版本、prompt、温度必须写进结果文件；
  ③ 规则 check 仍然保留，judge 分只作为附加维度，不替代合同断言。

## 6. 运行与 CI

```bash
python -m agent.eval.goldset_runner --level gold    # 验收门槛（退出码 0/1）
python -m agent.eval.goldset_runner --all           # 全量 20 题
python -m agent.eval.goldset_runner --report-only   # 聚合 baseline_report.md
```

- 每题结果落盘 `goldset/results/<GS-id>.json`，含逐条 check 的 passed/detail，可独立审计。
- 相同输入签名同批次内复用一次运行，省时且保证题间一致性。
- 活体题（GS-03/07/08）依赖 Open Targets / Europe PMC 在线服务；离线环境下允许标记
  `quality_flags: ["offline_skipped"]` 跳过，不计失败（v1.1 待实现，目前需联网）。
