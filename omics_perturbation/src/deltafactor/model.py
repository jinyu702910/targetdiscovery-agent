# -*- coding: utf-8 -*-
"""
model.py — DeltaFactor: 低秩可加扰动效应模型(自研 baseline)
=============================================================

科学假设(来自 Perturb-seq 文献的两条经验规律, 我们把它做成最小可检验模型):
1. 低秩性: 任意扰动对转录组的影响, 都能由少数 r 个"效应程序"线性组合而成。
   即存在 W ∈ R^{H×r}(程序载荷矩阵)使每个扰动 p 的效应 ≈ W·z_p。
   z_p ∈ R^r 是扰动 p 的程序得分(embedding)。
2. 可加性: 双基因组合扰动 a+b 的效应 ≈ 单基因效应之和,
   即 z_{a+b} = z_a + z_b。Norman et al. 2019 观察到许多组合近似可加,
   我们用"只用单扰动训练、预测组合扰动"来严格检验这条假设。

模型(就是这两行公式, 没有黑箱):
    μ      = 对照细胞(NegCtrl)的平均 log 表达        (直接从数据估计, 不学习)
    Δ̂_i    = W · z_{p(i)}                            (对细胞 i 的扰动 p(i))

训练目标: 在单基因扰动细胞上最小化
    L = mean( ||Δ̂_i - (x_i - μ)||² ) + λ·(||W||²_F + ||Z||²_F)

为什么这个模型是合理的起点(而不是直接上大模型):
- 参数少 (P·r + H·r), 在小数据上不容易过拟合;
- 完全可解释: W 的每一列是一个基因程序, z_p 告诉你扰动激活了哪些程序;
- 组合预测 z_a+z_b 是零额外参数的强假设检验;
- 它是任何更大模型(GEARS/scGPT 类)必须通过的第一道门槛:
  如果大模型连这个低秩可加 baseline 都打不过, 就没有用它的理由。
"""
from __future__ import annotations

import torch
import torch.nn as nn


class DeltaFactor(nn.Module):
    """低秩可加扰动效应模型。

    参数
    ----
    n_conditions : int   单基因扰动条件数(每个条件一个 z 向量)
    n_genes      : int   H, 表达向量维度(HVG 数)
    rank         : int   r, 低秩维度(效应程序数)
    """

    def __init__(self, n_conditions: int, n_genes: int, rank: int = 64):
        super().__init__()
        self.rank = rank
        # z 初始化小一点, 让训练从"接近无效应"出发, 逐步学出效应
        self.Z = nn.Parameter(torch.randn(n_conditions, rank) * 0.01)
        self.W = nn.Parameter(torch.randn(n_genes, rank) * 0.01)

    def effect(self, cond_idx: torch.Tensor) -> torch.Tensor:
        """返回给定条件的预测效应向量 Δ̂ = W·z, 形状 (batch, n_genes)。"""
        return self.Z[cond_idx] @ self.W.T

    def combo_effect(self, idx_a: torch.Tensor, idx_b: torch.Tensor) -> torch.Tensor:
        """组合扰动预测: Δ̂_{a+b} = W·(z_a + z_b)。零额外参数。"""
        return (self.Z[idx_a] + self.Z[idx_b]) @ self.W.T

    def forward(self, cond_idx: torch.Tensor) -> torch.Tensor:
        return self.effect(cond_idx)


def mse_loss(pred: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
    return torch.mean((pred - target) ** 2)


def pearson_r(a: torch.Tensor, b: torch.Tensor) -> float:
    """两个向量的 Pearson 相关(对常数向量返回 0 并靠调用方记录)。"""
    a = a - a.mean()
    b = b - b.mean()
    denom = a.norm() * b.norm()
    if denom < 1e-12:
        return 0.0
    return float((a @ b) / denom)
