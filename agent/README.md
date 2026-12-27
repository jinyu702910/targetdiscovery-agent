# DeeCamp 科研 Agent — 主工程

> 任务书全部五项交付的实现。输入疾病问题, 自动拆解任务、检索证据、
> 调用组学与扰动工具、形成候选靶点判断, 输出可追溯研究报告。

## 五项交付对照

| 任务书要求 | 实现 | 位置 |
|---|---|---|
| 可运行 Agent 状态链 | TaskSpec → Plan → Tool-use → Critic → Report, 全程 Trace | `agent.py` |
| 真实工具 ×3 | 文献(Europe PMC 在线 API) + 数据库(Open Targets 在线 GraphQL) + 组学(本地 edgeR 实测) + 扰动(GSE190604 实测 + DeltaFactor 预测) | `tools/` |
| 统一数据合同 | TaskSpec / Evidence / ToolResult / PerturbationResult / TargetCard / Trace (pydantic, 冻结 v1.0.0) | `schemas.py` |
| 可追溯报告 | 四类证据分区(实测/文献/预测/推断) + 证据回链 + 缺口与风险成节 | `report.py` |
| 5 分钟 Demo | UC 案例, 3/3 次连续成功(5.7s/0.9s/1.4s, 缓存后秒级) | `demo.py` |

## 快速开始

```bash
cd G:\deepcamp
python -m agent.demo --times 3     # 验收模式: 连跑三次 UC demo
python -m agent.demo --no-cache    # 不使用缓存(全部真实网络请求, ~90s)
```

每次运行产出 `agent/runs/<task_id>/`:

- `report.md` — 最终研究报告(人读)
- `target_cards.json` — 候选靶点卡(机器读)
- `evidences.jsonl` / `tool_results.jsonl` / `trace.jsonl` — 证据、工具调用、运行轨迹
- `critic_report.json` — 质量门结果
- `task_spec.json` — 输入合同

排序图: `python agent/make_fig3_ranking.py` → `omics_perturbation/figures/Fig3_target_ranking.png/.pdf`

## 架构

```
TaskSpec ──► Planner(规则 DAG, 7 步)
                │
                ▼
        ┌── 证据收集(6 线程并行, 每工具: 重试3次/超时30s/缓存)
        │   Europe PMC 文献 │ Open Targets 关联/药物/安全性
        │   本地 UC edgeR 组学 │ GSE190604 实测扰动 │ DeltaFactor 预测(带 OOD 门)
        ▼
        Ranking(四维透明加权: 遗传0.30/组学0.30/扰动0.25/成药性0.15)
                │
                ▼
        TargetCard(上下文/扰动方向/药物路线/Go-NoGo/验证方案/缺口/风险)
                │
                ▼
        Critic(来源/冲突/不确定性/上下文匹配/失败降级)
                │
                ▼
        Report(markdown, 四类证据分区 + 回链 + 解释边界)
```

## 关键设计决策

1. **规则 Planner 而非 LLM**: Demo 要求连续三次稳定, 确定性拆解零幻觉;
   接口保留, 将来可换 LLM Planner。
2. **失败是一等公民**: 工具失败返回 `ToolResult(ok=False)`, 不抛异常;
   覆盖缺口("数据集没有此基因")与工具故障严格区分——前者是合法答案记证据缺口,
   后者才触发降级。
3. **OOD 诚实**: DeltaFactor v1 无基因特征输入, 对未覆盖基因直接报
   `out_of_distribution` 并列入证据缺口, 绝不编造预测。
4. **降级继续**: 单个维度失败 → 该维度 0 分 + 缺口清单, 报告照常产出并标注降级。
5. **拒绝场景**: 入口不支持 / 疾病无法解析 / 候选池为空 → 明确拒绝并解释。

## UC Demo 最新结果(2026-08-02)

IL2 0.648 > CD27 0.449 > JAK2 0.414 > IL12B 0.400 > TAGAP 0.394
(全部 conditional; 缺口与风险逐卡列出, 见最新 runs/*/report.md)

## 边界(与任务书一致)

不做: 独立评测平台、湿实验、从零训练通用细胞大模型、覆盖全部疾病与组学类型。
Critic 只作内部质量门。GWAS/变异入口、靶点尽调入口在路线图中
(Planner 已预留 entry_mode, 当前明确拒绝并解释)。

## 可视化 Demo(浏览器展示)

```bash
cd G:\deepcamp
npm run dev          # 等价于 python agent/web/server.py
# 浏览器打开 http://localhost:7100/
```

页面功能: 输入疾病名 → 点"运行 Agent" → 实时滚动显示 6 个阶段(任务拆解→
工具调用→排序→TargetCard→Critic→报告)与全部 Trace 日志 → 完成后展示
四维评分分解表、可展开的靶点档案卡、证据库(四类分级)与完整报告;
底部内嵌 Fig1/Fig2/Fig3 发表级图。降级/拒绝状态如实展示。
已验证: index/运行/状态/结果/图片路由全部 200, 单次运行(缓存后)约 6 秒。
