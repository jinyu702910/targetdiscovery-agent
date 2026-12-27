---
name: perturbation-mining
description: 扰动数据挖掘与功能预测。当任务涉及 CRISPR 扰动效应查询、组合扰动预测、扰动筛选闭环设计、或基因功能预测时使用。涵盖 GSE190604 实测、DeltaFactor 预测(含 OOD 诚实边界)、以及 BioDiscoveryAgent 式闭环 benchmark。
---

# 扰动数据挖掘与功能预测

## 数据资产
- **实测**: GSE190604 原代人 T 细胞 CRISPRa Perturb-seq,71 个靶点,
  自身激活 log2FC + 全转录组足迹(`omics_perturbation/data/derived/`)。
- **预测**: DeltaFactor(H100 训练,秩 64 因子模型),组合扰动泛化
  median r=0.888,超过朴素可加基线 0.885;checkpoint 在
  `data/derived/deltafactor_runs/full_v1/deltafactor_model.pt`。

## 功能预测用法
1. 实测覆盖内 → 用 `observed_perturbation`,这是 OBSERVED 级证据;
2. 覆盖外 → `predicted_perturbation`;**OOD 边界**: DeltaFactor v1 无基因
   特征输入,只能预测 Norman benchmark 的 105 个单扰动条件,其余返回
   `covered=false + out_of_distribution` —— 这是设计好的诚实行为,
   禁止绕过它编造预测;
3. 功能注释: 扰动足迹与疾病签名/程序载荷的相关给出"该基因影响哪个
   生物程序"的机制假设(PREDICTED 级)。

## 闭环实验设计(IL2 benchmark)
`python -m agent.closed_loop` 复现 BioDiscoveryAgent 模式:
- Oracle = IL-2 全基因组筛选真值(18,939 基因,654 命中);
- CRISPRa 先验 Proposer 5 轮累计 **17 hits**,随机基线 3 hits
  (期望 5.5)——外部实测先验使命中率 ~5.7×随机;
- LLM Proposer 配置 `LLM_API_KEY`/`LLM_BASE_URL` 后自动启用,
  无密钥自动降级到 CRISPRa 先验;
- 每轮提案过 `review_proposal`(非法符号/已测/重复一律拒绝)。

## 科学边界
- K562 训练的预测外推到 T 细胞须标注 `benchmark_context_K562_not_T_cell`;
- CRISPRa 方向 = 激活,与敲除/抑制结论不可混用。
