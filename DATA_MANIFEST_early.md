# 数据资产清单与获取方式（DATA MANIFEST）

本交接包不含大体积原始数据。按下表自行获取，配合包内脚本可完整复现。

| 资产 | 来源 | 体量 | 包内 | 获取方式 |
|---|---|---|---|---|
| GeneBayes LoF burden γ（60+ 性状） | Zenodo `10.5281/zenodo.14751877` | ~2GB | ❌ | 下载 zip 后用中央目录索引法定点抽取（见实验报告模块 01；索引样式见 `nature_framework/zip_index.json`） |
| K562 全基因组 Perturb-seq β 矩阵 | 同上（`limma_logFC_sum.txt`） | 1.6GB | ❌ | 同上 |
| cNMF 60 program 载荷 + program 效应 | 同上 | ~10MB | ❌ | 同上 |
| UC 结肠 T 细胞 DE 表（52,109 条） | GSE125527 自算 | 15MB | ✅ `omics_perturbation/handoff/team_start_v1/disease_DE_by_celltype.csv` | 复算：GEO 下载原始矩阵 → 包内 edgeR 流程（sessionInfo 附） |
| CRISPRa 71 靶点实测效应 | GSE190604 自算 | 0.5MB | ✅ `omics_perturbation/data/derived/perturbation_effects/observed_target_effects.csv` | 复算：`omics_perturbation/src/observed_perturbation_effects.py` |
| DeltaFactor checkpoint + benchmark | 本地 H100 训练 | 3.0MB | ✅ `omics_perturbation/data/derived/deltafactor_runs/full_v1/` | 重训：`src/deltafactor/train.py`（需 Norman 数据集） |
| IL-2 闭环真值（18,939 基因） | snap-stanford/BioDiscoveryAgent（MIT） | 2MB | ✅ `agent/data/closed_loop/`（附 ATTRIBUTION） | GitHub 仓库 datasets/ |
| MCH 因果图 + 全部结果表 | 本项目计算 | 22MB | ✅ `nature_framework/results/` | 重算：`nature_framework/src/m01–m05` |
| 全部发表级图片（PNG+PDF） | 本项目 | 11MB | ✅ `nature_framework/figures/` + `omics_perturbation/figures/` | 重算：`m07_publication_figures.py` 等 |

## 注意

- 不要把 >100MB 的文件提交进 GitHub（β 矩阵、原始单细胞矩阵、模型大 checkpoint），
  用本清单各自拉取或对象存储分享；
- 所有"自算"资产的处理脚本都在包内，来源公开可复核；
- 网络工具结果有本地哈希缓存机制（`agent/cache/`），首次运行需联网。
