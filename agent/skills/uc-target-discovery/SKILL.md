---
name: uc-target-discovery
description: 溃疡性结肠炎(UC)候选靶点端到端发现流程。当任务涉及 UC 或炎症性肠病的靶点发现、证据整合、靶点排序时使用。涵盖 Open Targets 关联、结肠 T 细胞实测 DE、CRISPRa 实测扰动、DeltaFactor 预测、疾病对齐与可解释排序的完整链条。
---

# UC 靶点发现标准流程

## 输入
TaskSpec(v1.1 合同): 疾病名、组织(结肠)、细胞类型(T 细胞)、疾病阶段。

## 步骤(严格按序)
1. **疾病解析**: `opentargets.resolve_disease("ulcerative colitis")` → EFO_0000729。
2. **候选池**: `disease_association(size=1000)` 取遗传关联顶层 + handoff Tier A 合并。
3. **逐候选四路证据**(并行):
   - `gene_disease_de(gene, disease="ulcerative colitis")` — GSE125527 结肠 T 细胞 edgeR 伪 bulk,OBSERVED;
   - `observed_perturbation(gene)` — GSE190604 原代 T 细胞 CRISPRa(71 靶点),OBSERVED;
   - 未覆盖 → `predicted_perturbation(gene)` — DeltaFactor(K562 背景,组合泛化 r=0.888),PREDICTED,OOD 如实返回;
   - `disease_alignment(gene)` — CRISPRa 足迹×UC 签名对齐(CD27=#1/71),OBSERVED;
   - `target_profile(gene)` + Europe PMC 文献,FACT。
4. **排序**: `ranking.rank_target` 四维透明加权(genetics .30 / omics .30 / perturbation .25 / druggability .15);缺数据维度记 0 分 + evidence_gap,不编造。
5. **审查**: critic 六检(来源/上下文/工具失败/冲突/不确定性/可复现);冲突证据 stance=mixed 保留,不平均。
6. **产出**: TargetCard(Go/No-Go + 验证路线 + 证据缺口)+ 可追溯报告。

## 验收基准(3/3 通过)
排序期望: IL2 0.648 > CD27 0.449 > JAK2 0.414 > IL12B 0.400 > TAGAP 0.394。

## 科学边界
- CRISPRa 是激活不是抑制,方向解释必须换算;
- 外周 T 细胞 CRISPRa 与肠黏膜病灶有上下文差距,报告中显式标注;
- regulator–disease 相关在 n=71 下功效不足(r=-0.156, p=0.28),不可声称显著。
