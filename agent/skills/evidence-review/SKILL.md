---
name: evidence-review
description: 证据审查与科学表达规范。当需要审查科研 Agent 输出、给结论定证据等级、处理证据冲突、判定 OOD 降级/拒绝时使用。实现 FACT/OBSERVED/PREDICTED/INFERRED 四级表达与 stance 冲突保留。
---

# 证据审查规范

## 四级科学表达(强制)
| claim_class | 含义 | 允许措辞 |
|---|---|---|
| FACT | 文献/数据库直接支持 | "X 与 Y 相关(来源: …)" |
| OBSERVED | 本项目从原始数据重算 | "我们重算得到 …(n=…, FDR=…)" |
| PREDICTED | 模型产生未实验验证 | "模型预测 …(benchmark r=…), 尚待验证" |
| INFERRED | 多证据综合推断 | "综合以上证据, 我们推断 …" |

禁止: 相关写成因果;预测写成实测;无来源标识符;隐藏阴性结果。

## stance 冲突保留
每条 Evidence 带 `stance: supports/refutes/mixed/uncertain`。
方向矛盾的证据(如同一基因在不同组织方向相反)**必须并列呈现**,
stance=mixed,禁止用加权和平均掉。

## OOD 与降级判定
- 工具返回 `context_match_score ∈ [0,1]`:< 0.5 → 触发 workflow 的
  `degrade_if(model_out_of_domain)`,该维度记 0 分 + evidence_gap;
- 覆盖缺口是合法答案(`ok=true, covered=false`),不是故障;
- 连续工具失败且无降级路径 → 整体拒绝(REFUSED)并说明。

## 审查清单(critic 六检)
1. source_check: 每条证据 source_uri 非空;
2. context_match: 细胞/组织/阶段与任务上下文一致性显式标注;
3. tool_failure: 失败工具 → 降级,trace 留痕;
4. conflict: 方向冲突 → stance=mixed;
5. uncertainty: CI 过宽/仅预测 → 降 confidence;
6. reproducibility: run_id/evidence_id/tool_run_id 完整可回链。
