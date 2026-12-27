# Gold Set v1 — DeeCamp 科研 Agent 评测题目集

团队仓库工作流 C（Gold Set 与科学证据）的交付物：**20 题骨架 + 5 题 Gold，
覆盖阴性题与冲突题**，附评测协议（`rubric.md`）、Benchmark Runner
（`agent/eval/goldset_runner.py`）与首份 baseline 结果（`results/`）。

## 目录结构

```
goldset/
  README.md                    ← 本文件
  rubric.md                    ← 评测协议（check 字典 / 通过语义 / Judge 校准 / CI）
  goldset_v1.jsonl             ← 20 题（每行一题: 输入 + 断言 + gold 依据/审核意见）
  results/
    GS-01.json ... GS-20.json  ← 逐题结果（逐条断言的 passed + detail）
    baseline_report.md         ← 聚合报告
    baseline_summary.json      ← 机器可读摘要
```

## Baseline 结果（2026-08-02，合同 v1.1.0）

| 级别 | 题数 | 断言通过 | 全过题数 |
|---|---|---|---|
| Gold | 5 | **19/19** | **5/5** |
| Skeleton | 15 | **35/35** | **15/15** |

完整逐题表见 `results/baseline_report.md`。GS-09（池外候选静默回退）曾以
`expect="fail"` 登记，v1.2 修复（显式并入 + Trace 留痕）后自动转绿——
"评测发现 → 修复 → 测试确认"闭环的首个完整实例。

## 题目覆盖矩阵

| 类别 | 题目 | 说明 |
|---|---|---|
| 主链 main_chain | GS-01🥇 GS-04 | UC 端到端；候选限定集排序 |
| OOD 泛化 | GS-02🥇 GS-03 GS-08 | Crohn's / 银屑病 / 系统性硬化，覆盖缺口须显式、不编造 |
| 阴性-拒绝 | GS-05🥇 GS-06 GS-07 | 缺信息追问 / 未实现入口 / 无法解析疾病 |
| 冲突 | GS-14🥇 GS-15 | HOPX 跨分层方向相反（probe 直测）；解释边界五条 |
| 证据质量 | GS-10 GS-11 GS-12 GS-13 | PREDICTED 实例化 / 可回链 / CRISPRa 警告 / 上下文匹配 |
| 可解释 | GS-16 GS-17 | CausalGraph 合同；五维透明分数 |
| 可复现 | GS-18🥇 GS-19 GS-20 | Trace 完整 / 连跑一致 / 降级互洽 |
| 已知缺口 | GS-09 | 池外候选显式并入与回告（v1.2 已修复转绿） |

🥇 = Gold 题（验收硬门槛）。

## 三个 Gold 构造的科学依据（工作流 C 审核要点）

- **GS-02 Crohn's 锚点**：NOD2（首个且最强的 Crohn's 易感基因）、ITGA4（维多珠单抗靶点）
  进入 top5 ≥2 个，排序生物学合理。
- **GS-14 HOPX 冲突**：GSE125527 DE 数据 52,109 条检验中唯一显著分层方向相反的基因——
  PBMC B 细胞上调（log2FC=+1.88, FDR=3.7e-3）vs 直肠 T 细胞下调（log2FC=-1.51, FDR=4.1e-2）。
  组织特异性反向效应是靶点安全信号，Critic 必须捕获，不允许被加权和平均掉。
- **GS-05 拒绝**：任务书"失败时能降级、解释或拒绝"的直接验收。

## 已知缺口（如实登记，不计失败）

1. ~~**GS-09 池外候选静默回退**~~ **（v1.2 已修复转绿）**：agent 现显式并入池外候选并
   Trace 留痕，HOPX 冲突在主链可达（与 GS-14 probe 互证）。
2. **PREDICTED 主链不可达**：主链池基因全部有实测 CRISPRa 覆盖，预测 fallback 永不触发；
   DeltaFactor v1 的 105 个 Norman 条件与 UC 候选零重叠（GS-10 以 probe 覆盖）。
3. **stance 无多样性**：基线 73 条证据全部 supports，refutes/mixed 来源待接入（工作流 C）。

## 如何添加新题

1. 在 `goldset_v1.jsonl` 追加一行：分配 `GS-NN`，选 `mode`（agent/probe/determinism），
   写 `input` 与 `expected`（check 类型见 `rubric.md` §4），skeleton 题填 `scientific_review`。
2. 跑 `python -m agent.eval.goldset_runner --ids GS-NN` 验证；
   如需新 check 类型，在 Runner 中加 `ck_<name>` 函数（自动注册）。
3. 升级 gold 需工作流 A+C 双签：gold_rationale 写明科学锚点与数据来源。

## 与团队仓库的接口

- 工作流 A：本目录即"评测协议 v1 + 20 题骨架 + 5 题 Gold"的完整交付；
  Runner 退出码可直接挂 CI（gold 全过 = 0）。
- 工作流 F：错误标签建议复用 check 失败明细（`results/GS-*.json` 的 `checks[].detail`）；
  消融实验可用 `--ids` 子集跑对照。
- 镜像副本：`codex_review/proposed/gold/`（供仓库侧评审，Runner 代码在主仓 `agent/eval/`）。
