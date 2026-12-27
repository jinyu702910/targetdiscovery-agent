# -*- coding: utf-8 -*-
"""
train.py — DeltaFactor 训练与 benchmark
========================================

数据划分(防止泄漏的关键设计):
- 只用 single_gene 条件的细胞训练; combination 细胞永远不进入训练。
- 单基因条件内部按细胞 80/10/10 划分 train/val/test:
  * val 用于 early stopping; test 只用于最终报数。
  * 注意: 同一条件的 train/test 细胞共享 z_p, 所以 test 衡量的是
    "对已知扰动, 模型效应向量是否拟合了可泛化的群体均值"(插值任务)。
- 组合泛化任务: 对每个 combo a+b(a、b 都在训练集出现过),
  预测 W(z_a+z_b), 与 combo 细胞的真实平均 Δ 比较。

基准线(baselines, 必须跑赢才有意义):
1. 零效应基准: 预测 Δ=0(即"扰动没影响")。
2. 朴素可加基准: combo 预测 = 训练集中单 a 的实测均值Δ + 单 b 的实测均值Δ。
   这是不经任何学习的强基准, 也是 Norman et al. 的原始观察。

指标(对每个条件单独计算, 再汇总):
- Pearson r(预测Δ向量 vs 实测均值Δ向量, 跨基因)
- R² = 1 - MSE/Var(实测Δ)
- Top-20 基因重叠率: 实测 |Δ| 最大的 20 个基因与预测 |Δ| 最大的 20 个的 Jaccard。

用法:
  python train.py --input ../data/derived/deltafactor_input/norman_model_input.npz \
                  --out  ../data/derived/deltafactor_runs/run1
  冒烟测试: 加 --smoke(1000 基因, 每条件最多 200 细胞, 5 epochs)
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import torch

from model import DeltaFactor, mse_loss, pearson_r


def log(step, **kv):
    print(f"[{time.strftime('%H:%M:%S')}] {step}: {kv}", flush=True)


# ------------------------------------------------------------ 数据
def load_data(path: str, smoke: bool):
    d = np.load(path)
    counts = d["counts"].astype(np.float32)
    lib = d["lib_size"].astype(np.float32)
    if smoke:
        counts = counts[:, :1000]
        genes = d["gene_symbols"][:1000]
    else:
        genes = d["gene_symbols"]
    # 归一化: log1p(CP10k) —— 每个细胞 counts 除以自身测序深度, 乘 1e4, 取 log1p
    X = np.log1p(counts / lib[:, None] * 1e4).astype(np.float32)
    meta = {k: d[k] for k in ("condition_type", "biological_condition",
                              "target_a", "target_b")}
    return X, genes, meta


def build_index(meta, max_cells_per_cond: int | None, seed: int):
    """按条件分组细胞索引; single_gene 条件做 80/10/10 细胞级划分。"""
    rng = np.random.default_rng(seed)
    ctype = meta["condition_type"]
    bcond = meta["biological_condition"]

    singles = sorted(set(bcond[ctype == "single_gene"]))
    cond2idx = {c: i for i, c in enumerate(singles)}

    splits = {"train": [], "val": [], "test": []}
    cell_cond = np.full(len(ctype), -1, dtype=np.int64)   # 细胞→条件编号
    for c in singles:
        cells = np.where(bcond == c)[0]
        if max_cells_per_cond and len(cells) > max_cells_per_cond:
            cells = rng.choice(cells, max_cells_per_cond, replace=False)
        rng.shuffle(cells)
        n = len(cells)
        n_tr, n_va = int(0.8 * n), int(0.1 * n)
        for part, sl in (("train", cells[:n_tr]),
                         ("val", cells[n_tr:n_tr + n_va]),
                         ("test", cells[n_tr + n_va:])):
            splits[part].append(sl)
        cell_cond[cells] = cond2idx[c]
    splits = {k: np.concatenate(v) for k, v in splits.items()}

    combos = sorted(set(bcond[ctype == "combination"]))
    combo_cells = {c: np.where(bcond == c)[0] for c in combos}
    ctrl_cells = np.where(ctype == "control")[0]
    return cond2idx, cell_cond, splits, combo_cells, ctrl_cells


# ------------------------------------------------------------ 训练
def train(model, X, mu, cell_cond, splits, device, args):
    Xtr = torch.from_numpy(X[splits["train"]]).to(device)
    Ctr = torch.from_numpy(cell_cond[splits["train"]]).to(device)
    Xva = torch.from_numpy(X[splits["val"]]).to(device)
    Cva = torch.from_numpy(cell_cond[splits["val"]]).to(device)
    Dtr = Xtr - mu
    Dva = Xva - mu

    opt = torch.optim.Adam(model.parameters(), lr=args.lr)
    best_val, best_state, bad = float("inf"), None, 0
    n = len(Xtr)
    for ep in range(1, args.epochs + 1):
        model.train()
        perm = torch.randperm(n, device=device)
        tot = 0.0
        for s in range(0, n, args.batch_size):
            b = perm[s:s + args.batch_size]
            pred = model(Ctr[b])
            loss = mse_loss(pred, Dtr[b]) + args.l2 * (
                model.W.pow(2).mean() + model.Z.pow(2).mean())
            opt.zero_grad()
            loss.backward()
            opt.step()
            tot += float(loss) * len(b)
        model.eval()
        with torch.no_grad():
            val = float(mse_loss(model(Cva), Dva))
        log("epoch", ep=ep, train_mse=round(tot / n, 5), val_mse=round(val, 5))
        if val < best_val - 1e-5:
            best_val, bad = val, 0
            best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= args.patience:
                log("early_stop", epoch=ep, best_val=round(best_val, 5))
                break
    model.load_state_dict(best_state)
    return model


# ------------------------------------------------------------ 评估
@torch.no_grad()
def eval_singles(model, X, mu, cell_cond, splits, cond2idx, genes, device):
    """插值任务: 已知扰动的 test 细胞均值Δ vs 模型效应 W·z_p。"""
    model.eval()
    rows = []
    for c, ci in cond2idx.items():
        cells = splits["test"][cell_cond[splits["test"]] == ci]
        if len(cells) < 5:
            continue
        obs = torch.from_numpy(X[cells].mean(axis=0)).to(device) - mu
        pred = model.effect(torch.tensor([ci], device=device))[0]
        r = pearson_r(pred, obs)
        mse = float(((pred - obs) ** 2).mean())
        var = float(obs.var(unbiased=False))
        r2 = 1.0 - mse / var if var > 1e-12 else float("nan")
        top_obs = set(torch.topk(obs.abs(), 20).indices.tolist())
        top_pred = set(torch.topk(pred.abs(), 20).indices.tolist())
        jac = len(top_obs & top_pred) / max(len(top_obs | top_pred), 1)
        rows.append({"condition": c, "task": "interpolation",
                     "n_test_cells": int(len(cells)), "pearson_r": r,
                     "r2": r2, "top20_jaccard": jac})
    return rows


@torch.no_grad()
def eval_combos(model, X, mu, cell_cond, splits, cond2idx, combo_cells,
                meta, device):
    """组合泛化: W(z_a+z_b) vs combo 实测均值Δ; 对照零效应与朴素可加基准。"""
    model.eval()
    # 朴素可加基准需要"训练集实测单扰动均值Δ"
    single_mean = {}
    for c, ci in cond2idx.items():
        cells = splits["train"][cell_cond[splits["train"]] == ci]
        if len(cells):
            single_mean[c] = torch.from_numpy(
                X[cells].mean(axis=0)).to(device) - mu

    rows = []
    for combo, cells_all in combo_cells.items():
        a, b = combo.split("+")
        if a not in cond2idx or b not in cond2idx:
            continue
        if a not in single_mean or b not in single_mean:
            continue
        obs = torch.from_numpy(X[cells_all].mean(axis=0)).to(device) - mu
        pred_model = model.combo_effect(
            torch.tensor([cond2idx[a]], device=device),
            torch.tensor([cond2idx[b]], device=device))[0]
        pred_naive = single_mean[a] + single_mean[b]
        var = float(obs.var(unbiased=False))

        def pack(pred):
            mse = float(((pred - obs) ** 2).mean())
            top_obs = set(torch.topk(obs.abs(), 20).indices.tolist())
            top_pred = set(torch.topk(pred.abs(), 20).indices.tolist())
            return {"pearson_r": pearson_r(pred, obs),
                    "r2": (1.0 - mse / var) if var > 1e-12 else float("nan"),
                    "top20_jaccard": len(top_obs & top_pred) / max(len(top_obs | top_pred), 1)}

        m_m, m_n = pack(pred_model), pack(pred_naive)
        zero_mse = float((obs ** 2).mean())
        rows.append({
            "condition": combo, "task": "combination",
            "n_cells": int(len(cells_all)),
            **{f"model_{k}": v for k, v in m_m.items()},
            **{f"naive_{k}": v for k, v in m_n.items()},
            "zero_r2": (1.0 - zero_mse / var) if var > 1e-12 else float("nan"),
        })
    return rows


# ------------------------------------------------------------ 主流程
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--rank", type=int, default=64)
    ap.add_argument("--lr", type=float, default=1e-2)
    ap.add_argument("--l2", type=float, default=1e-4)
    ap.add_argument("--epochs", type=int, default=50)
    ap.add_argument("--patience", type=int, default=5)
    ap.add_argument("--batch-size", type=int, default=4096)
    ap.add_argument("--seed", type=int, default=20260801)
    ap.add_argument("--smoke", action="store_true",
                    help="冒烟测试: 1000 基因, 每条件 200 细胞, 5 epochs")
    args = ap.parse_args()
    if args.smoke:
        args.epochs, args.rank = 5, 16
        args.max_cells = 200
    else:
        args.max_cells = None

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(args.seed)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    log("setup", device=device, rank=args.rank, smoke=args.smoke)

    X, genes, meta = load_data(args.input, args.smoke)
    cond2idx, cell_cond, splits, combo_cells, ctrl_cells = build_index(
        meta, args.max_cells, args.seed)
    log("data", cells=X.shape[0], genes=X.shape[1],
        n_single_conds=len(cond2idx), n_combos=len(combo_cells),
        train=len(splits["train"]), val=len(splits["val"]),
        test=len(splits["test"]), ctrl=len(ctrl_cells))

    # μ = 对照细胞平均 log 表达(常数向量)
    mu = torch.from_numpy(X[ctrl_cells].mean(axis=0)).to(device)

    model = DeltaFactor(len(cond2idx), X.shape[1], rank=args.rank).to(device)
    t0 = time.time()
    model = train(model, X, mu, cell_cond, splits, device, args)
    log("train_done", seconds=round(time.time() - t0, 1))

    rows = eval_singles(model, X, mu, cell_cond, splits, cond2idx, genes, device)
    rows += eval_combos(model, X, mu, cell_cond, splits, cond2idx,
                        combo_cells, meta, device)

    import pandas as pd
    res = pd.DataFrame(rows)
    res.to_csv(out / "benchmark_metrics.csv", index=False)

    interp = res[res["task"] == "interpolation"]
    combo = res[res["task"] == "combination"]
    summary = {
        "device": device, "rank": args.rank, "smoke": args.smoke,
        "n_single_conditions": int(len(cond2idx)),
        "n_combos_evaluated": int(len(combo)),
        "interpolation": {
            "median_pearson_r": float(interp["pearson_r"].median()),
            "median_r2": float(interp["r2"].median()),
            "median_top20_jaccard": float(interp["top20_jaccard"].median()),
        } if len(interp) else {},
        "combination": {
            "model_median_pearson_r": float(combo["model_pearson_r"].median()),
            "naive_median_pearson_r": float(combo["naive_pearson_r"].median()),
            "model_median_r2": float(combo["model_r2"].median()),
            "naive_median_r2": float(combo["naive_r2"].median()),
            "zero_median_r2": float(combo["zero_r2"].median()),
            "model_beats_naive_frac": float(
                (combo["model_pearson_r"] > combo["naive_pearson_r"]).mean()),
        } if len(combo) else {},
        "train_seconds": round(time.time() - t0, 1),
        "args": vars(args),
    }
    with open(out / "benchmark_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    torch.save({"state_dict": model.state_dict(),
                "conditions": list(cond2idx.keys()),
                "genes": np.asarray(genes),
                "mu": mu.detach().cpu().numpy(),
                "rank": args.rank}, out / "deltafactor_model.pt")
    log("saved", metrics=str(out / "benchmark_metrics.csv"),
        summary=json.dumps(summary.get("combination", {}), ensure_ascii=False))


if __name__ == "__main__":
    main()
