# -*- coding: utf-8 -*-
"""Глобальная чувствительность: индексы Соболя (схема Салтелли) и элементарные эффекты Морриса.

Соболь. Две независимые матрицы A, B (n × k) из последовательности Соболя размерности 2k и k матриц AB_i
(A со столбцом i из B) — n·(k + 2) оценок. Оценки (Saltelli et al., CPC 181 (2010) 259, табл. 2):
    S1_i = mean(f(B)·(f(AB_i) − f(A))) / V,     ST_i = mean((f(A) − f(AB_i))²) / (2V)  (Jansen),
V — дисперсия f по A ∪ B. Доверительные полуширины — бутстрап по строкам (95 %).
Строка с отсутствующим значением хотя бы в одной из k + 2 матриц исключается целиком (число строк — n_used).

Моррис (Morris, Technometrics 33 (1991) 161; μ* — Campolongo et al. 2007): r траекторий по сетке p уровней,
шаг Δ = p / (2(p − 1)) в единичном кубе; элементарный эффект EE_i = Δy / Δ (на всю ширину диапазона
переменной); μ* = mean|EE| — важность, σ — нелинейность и взаимодействия. (k + 1)·r оценок.
"""
from __future__ import annotations

from typing import Any, Dict, List, Sequence

import numpy as np

from .sampling import unit_sample


# ---- Соболь --------------------------------------------------------------------------------------------
def saltelli_design(vocs, n: int, seed: int = 0) -> Dict[str, Any]:
    """План Салтелли: X (n·(k+2), k) в границах VOCS; блоки — A, B, AB_1…AB_k по n строк."""
    k = vocs.n_var
    U = unit_sample(n, 2 * k, "sobol", seed)
    A, B = U[:, :k], U[:, k:]
    blocks = [A, B]
    for i in range(k):
        AB = A.copy()
        AB[:, i] = B[:, i]
        blocks.append(AB)
    Uall = np.vstack(blocks)
    return dict(n=len(A), k=k, U=Uall, X=vocs.from_unit(Uall), seed=seed)


def _s1_st(YA, YB, YAB):
    V = np.var(np.r_[YA, YB])
    if not V > 0:
        k = YAB.shape[0]
        return np.full(k, np.nan), np.full(k, np.nan), float(V)
    S1 = np.mean(YB[None, :] * (YAB - YA[None, :]), axis=1) / V
    ST = 0.5 * np.mean((YA[None, :] - YAB) ** 2, axis=1) / V
    return S1, ST, float(V)


def sobol_indices(Y: Sequence[float], n: int, k: int, n_boot: int = 300, seed: int = 0) -> Dict[str, Any]:
    """Индексы по выходу Y (длина n·(k+2), порядок блоков как у saltelli_design)."""
    Y = np.asarray(Y, float)
    if Y.size != n * (k + 2):
        raise ValueError(f"sobol_indices: {Y.size} значений, ожидалось n·(k+2) = {n * (k + 2)}")
    YA, YB, YAB = Y[:n], Y[n:2 * n], Y[2 * n:].reshape(k, n)
    ok = np.isfinite(YA) & np.isfinite(YB) & np.all(np.isfinite(YAB), axis=0)
    YA, YB, YAB = YA[ok], YB[ok], YAB[:, ok]
    m = int(ok.sum())
    S1, ST, V = _s1_st(YA, YB, YAB)
    out = dict(S1=S1.tolist(), ST=ST.tolist(), var=V, mean=float(np.mean(np.r_[YA, YB])) if m else float("nan"),
               n_used=m, n=n)
    if m >= 4 and n_boot > 0 and V > 0:
        rng = np.random.default_rng(seed)
        b1, bt = [], []
        for _ in range(n_boot):
            r = rng.integers(0, m, m)
            s1, st, _ = _s1_st(YA[r], YB[r], YAB[:, r])
            b1.append(s1)
            bt.append(st)
        out["S1_conf"] = (1.96 * np.nanstd(np.array(b1), axis=0)).tolist()
        out["ST_conf"] = (1.96 * np.nanstd(np.array(bt), axis=0)).tolist()
    else:
        out["S1_conf"] = [float("nan")] * k
        out["ST_conf"] = [float("nan")] * k
    return out


def sobol_analysis(vocs, records: Sequence[Dict[str, Any]], outputs: Sequence[str], n: int,
                   n_boot: int = 300, seed: int = 0) -> Dict[str, Dict[str, Any]]:
    """Индексы по записям оценщика (порядок — как план saltelli_design) для каждого выхода из outputs."""
    k = vocs.n_var
    res = {}
    for o in outputs:
        Y = [(float(r.get(o)) if (not r.get("_error") and isinstance(r.get(o), (int, float))) else np.nan)
             for r in records]
        res[o] = dict(names=vocs.names, **sobol_indices(Y, n, k, n_boot, seed))
    return res


# ---- Моррис --------------------------------------------------------------------------------------------
def morris_design(vocs, r: int = 10, levels: int = 4, seed: int = 0) -> Dict[str, Any]:
    """r траекторий по k + 1 точке; steps[t] = [(переменная, знак шага)] в порядке траектории."""
    if levels < 2 or levels % 2:
        raise ValueError("morris_design: число уровней должно быть чётным ≥ 2")
    k = vocs.n_var
    rng = np.random.default_rng(seed)
    delta = levels / (2.0 * (levels - 1))
    pts, steps = [], []
    for _ in range(r):
        sign = rng.choice([-1.0, 1.0], k)
        cur = rng.integers(0, levels // 2, k) / (levels - 1.0)
        cur = np.where(sign < 0, cur + delta, cur)
        traj = [cur.copy()]
        st = []
        for i in rng.permutation(k):
            cur = cur.copy()
            cur[i] += sign[i] * delta
            traj.append(cur)
            st.append((int(i), float(sign[i])))
        pts.extend(traj)
        steps.append(st)
    U = np.clip(np.array(pts), 0.0, 1.0)
    return dict(U=U, X=vocs.from_unit(U), steps=steps, delta=delta, r=r, k=k, levels=levels, seed=seed)


def morris_indices(Y: Sequence[float], design: Dict[str, Any]) -> Dict[str, Any]:
    Y = np.asarray(Y, float)
    k, r, delta = design["k"], design["r"], design["delta"]
    EE: List[List[float]] = [[] for _ in range(k)]
    for t, st in enumerate(design["steps"]):
        y = Y[t * (k + 1):(t + 1) * (k + 1)]
        for j, (i, s) in enumerate(st):
            d = (y[j + 1] - y[j]) / (s * delta)
            if np.isfinite(d):
                EE[i].append(float(d))
    mu = [float(np.mean(e)) if e else float("nan") for e in EE]
    mu_star = [float(np.mean(np.abs(e))) if e else float("nan") for e in EE]
    sigma = [float(np.std(e, ddof=1)) if len(e) > 1 else float("nan") for e in EE]
    return dict(mu=mu, mu_star=mu_star, sigma=sigma, n_ee=[len(e) for e in EE])
