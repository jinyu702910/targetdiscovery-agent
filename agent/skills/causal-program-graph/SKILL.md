---
name: causal-program-graph
description: gene→program→trait 因果整合图(Nature 2025 框架复现)。当任务涉及性状/疾病的调控机制分层、基因程序(gene program)分析、因果方向预测、或需要把扰动效应与人群遗传学(burden)连接时使用。
---

# 因果程序图构建

## 方法学来源与复现精度
Nature 2025 (Ota/Spence/Pritchard, s41586-025-09866-3),
数据 Zenodo 10.5281/zenodo.14751877。本地复现(`nature_framework/src/m01-m07`):
- Fig3a: γ_MCH ~ β_x→HBA1,**β=0.0524 (论文 0.052), P=3.35e-7 (论文 3e-7), n=9,398**;
- HBA1 的 |r_shet| 全基因组排名 **#2/8,248**;
- MCH program 层级: burden 显著 6/60(血红蛋白+5 细胞周期,与论文吻合),LYM 阴性对照 0 显著;
- 方向预测 94/147=64%(论文 73%,差异源于 hit 阈值口径,报告中如实说明)。

## 核心公式
- burden 效应: γ_y(gene) = GeneBayes LoF posterior mean;
- regulator–burden 相关: corr_shet(β_x→y, γ_y) 按选择系数十分位分层加权;
- program burden effect: mean γ over top-100 program genes;
- 图方向预测: 联合回归 γ_y ~ Σ_P β_x→P × effect(P→y),置换 10,000 次。

## 使用
- `causal_program_graph(trait="MCH")` → v1.1 CausalGraph 合同(54 节点/135 边);
- `disease_alignment(gene)` → UC 移植版(71 CRISPRa 靶点 × 结肠 T 细胞签名);
- 交互可视化: `nature_framework/results/mch_graph.json`(网站用)。

## 科学边界
- 图基于 K562 + 血液性状,移植疾病组织时上下文匹配度仅 0.7;
- UC 移植 n=71 功效不足,整体相关不显著(p=0.28),只能用单点排名
  (CD27 #1) 作假设生成,不可作统计结论。
