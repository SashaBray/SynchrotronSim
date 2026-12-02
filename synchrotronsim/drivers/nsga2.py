# -*- coding: utf-8 -*-
"""NSGA-II (Deb, Pratap, Agarwal, Meyarivan, IEEE TEC 6 (2002) 182) — многокритериальный генетический алгоритм,
каким оптимизируют нелинейную оптику колец 4-го поколения (MOGA: APS-U, SLS 2.0, PETRA IV).

Отбор — по доминированию с учётом ограничений (Deb 2000): допустимая точка доминирует недопустимую, из двух
недопустимых лучше меньшее суммарное нарушение, из двух допустимых — по Парето. Внутри фронта — по расстоянию
скученности. Скрещивание SBX (η_c), мутация полиномиальная (η_m); всё в единичном кубе переменных VOCS.

Детерминирован при заданном зерне: с журналом оценщика прерванный прогон повторяется с теми же точками и берёт
готовые оценки из журнала — продолжение с места обрыва.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional

import numpy as np

from .sampling import unit_sample


# ---- доминирование, фронты, скученность ------------------------------------------------------------------
def domination_matrix(F: np.ndarray, CV: np.ndarray) -> np.ndarray:
    """D[i, j] = i доминирует j (минимизация F; CV — суммарное нарушение, 0 — допустима)."""
    F = np.asarray(F, float)
    CV = np.asarray(CV, float)
    le = np.all(F[:, None, :] <= F[None, :, :], axis=2)
    lt = np.any(F[:, None, :] < F[None, :, :], axis=2)
    pareto = le & lt
    feas = CV <= 0.0
    fi, fj = feas[:, None], feas[None, :]
    D = np.where(fi & fj, pareto,
                 np.where(fi & ~fj, True,
                          np.where(~fi & fj, False, CV[:, None] < CV[None, :])))
    np.fill_diagonal(D, False)
    return D


def nondominated_fronts(F, CV=None) -> List[np.ndarray]:
    F = np.asarray(F, float)
    CV = np.zeros(len(F)) if CV is None else np.asarray(CV, float)
    if len(F) == 0:
        return []
    D = domination_matrix(F, CV)
    count = D.sum(axis=0)                                  # сколько точек доминируют j
    fronts = []
    left = np.ones(len(F), bool)
    cur = np.where(count == 0)[0]
    while cur.size:
        fronts.append(cur)
        left[cur] = False
        count = count - D[cur].sum(axis=0)
        cur = np.where(left & (count == 0))[0]
    if left.any():                                         # не должно случаться (отношение ациклично)
        fronts.append(np.where(left)[0])
    return fronts


def crowding_distance(F: np.ndarray) -> np.ndarray:
    F = np.asarray(F, float)
    n, m = F.shape
    d = np.zeros(n)
    if n <= 2:
        return np.full(n, np.inf)
    for k in range(m):
        f = F[:, k].copy()
        fin = np.isfinite(f)
        if not fin.any():
            continue
        f[~fin] = np.max(f[fin]) + 1.0
        o = np.argsort(f, kind="stable")
        rng = f[o[-1]] - f[o[0]]
        d[o[0]] = d[o[-1]] = np.inf
        if rng <= 0:
            continue
        d[o[1:-1]] += (f[o[2:]] - f[o[:-2]]) / rng
    return d


def hypervolume_2d(F: np.ndarray, ref) -> float:
    """Гиперобъём (площадь) фронта двух целей при минимизации относительно опорной точки ref."""
    F = np.asarray(F, float).reshape(-1, 2)
    ref = np.asarray(ref, float)
    F = F[np.all(np.isfinite(F), axis=1) & np.all(F < ref, axis=1)]
    if not len(F):
        return 0.0
    fr = nondominated_fronts(F)[0]
    P = F[fr][np.argsort(F[fr][:, 0])]
    hv, prev = 0.0, ref[1]
    for f1, f2 in P:
        hv += (ref[0] - f1) * (prev - f2)
        prev = f2
    return float(hv)


# ---- операторы ------------------------------------------------------------------------------------------
def sbx(p1, p2, rng, eta=15.0, pc=0.9):
    """Скрещивание SBX с границами [0, 1] (Deb, Agrawal 1995; вариант с ограничениями из NSGA-II)."""
    c1, c2 = p1.copy(), p2.copy()
    if rng.random() > pc:
        return c1, c2
    for i in range(len(p1)):
        if rng.random() > 0.5 or abs(p1[i] - p2[i]) < 1e-14:
            continue
        y1, y2 = min(p1[i], p2[i]), max(p1[i], p2[i])
        r = rng.random()
        out = []
        for beta in (1.0 + 2.0 * y1 / (y2 - y1), 1.0 + 2.0 * (1.0 - y2) / (y2 - y1)):
            alpha = 2.0 - beta ** -(eta + 1.0)
            bq = (r * alpha) ** (1.0 / (eta + 1.0)) if r <= 1.0 / alpha else \
                (1.0 / (2.0 - r * alpha)) ** (1.0 / (eta + 1.0))
            out.append(bq)
        ch1 = min(max(0.5 * ((y1 + y2) - out[0] * (y2 - y1)), 0.0), 1.0)
        ch2 = min(max(0.5 * ((y1 + y2) + out[1] * (y2 - y1)), 0.0), 1.0)
        if rng.random() < 0.5:
            ch1, ch2 = ch2, ch1
        c1[i], c2[i] = ch1, ch2
    return c1, c2


def polynomial_mutation(x, rng, eta=20.0, pm=None):
    """Полиномиальная мутация с границами [0, 1] (Deb 2001)."""
    x = x.copy()
    pm = 1.0 / len(x) if pm is None else pm
    for i in range(len(x)):
        if rng.random() >= pm:
            continue
        y = x[i]
        r = rng.random()
        mp = 1.0 / (eta + 1.0)
        if r < 0.5:
            val = 2.0 * r + (1.0 - 2.0 * r) * (1.0 - y) ** (eta + 1.0)
            dq = val ** mp - 1.0
        else:
            val = 2.0 * (1.0 - r) + 2.0 * (r - 0.5) * y ** (eta + 1.0)
            dq = 1.0 - val ** mp
        x[i] = min(max(y + dq, 0.0), 1.0)
    return x


# ---- алгоритм -------------------------------------------------------------------------------------------
@dataclass
class NSGA2Result:
    vocs: Any
    records: List[Dict[str, Any]]                          # все оценки по порядку
    population: List[int]                                  # индексы records итогового поколения
    generations: List[Dict[str, Any]] = field(default_factory=list)
    hv_ref: Optional[List[float]] = None
    first_gen: Dict[int, int] = field(default_factory=dict)  # _id записи → поколение, где она впервые появилась

    def front(self, feasible_only: bool = True, unique: bool = True) -> List[Dict[str, Any]]:
        """Первый фронт ВСЕХ оценок (не только итогового поколения), по первой цели. unique — по одной точке на
        вектор целей (у ступенчатых метрик — ДА по сетке амплитуд — равные векторы не доминируют друг друга, и
        фронт иначе заполняют повторы): представитель — самая ранняя оценка."""
        rows = self.records
        F = self.vocs.objective_matrix(rows)
        CV = self.vocs.violation(rows)
        ok = np.all(np.isfinite(F), axis=1)
        if feasible_only:
            ok &= CV <= 0
        idx = np.where(ok)[0]
        if not idx.size:
            return []
        fr = idx[nondominated_fronts(F[idx], CV[idx])[0]]
        seen, uniq = set(), []
        for i in sorted(set(fr.tolist()), key=lambda i: (F[i, 0], rows[i].get("_id", i))):
            key = tuple(np.round(F[i], 12)) if unique else ("id", rows[i].get("_id", i))
            if key in seen:
                continue
            seen.add(key)
            uniq.append(i)
        return [rows[i] for i in uniq]


class NSGA2:
    def __init__(self, vocs, evaluator, pop: int = 24, seed: int = 0, eta_c: float = 15.0, eta_m: float = 20.0,
                 p_c: float = 0.9, p_m: Optional[float] = None, initial=None, init_method: str = "lhs",
                 on_generation: Optional[Callable[[int, NSGA2Result], None]] = None):
        if not vocs.objectives:
            raise ValueError("NSGA2: в VOCS нет целей")
        self.vocs, self.ev = vocs, evaluator
        self.pop = int(pop) + (int(pop) % 2)                 # чётное — пары родителей
        self.rng = np.random.default_rng(seed)
        self.seed = seed
        self.eta_c, self.eta_m, self.p_c, self.p_m = eta_c, eta_m, p_c, p_m
        self.initial = None if initial is None else np.atleast_2d(np.asarray(initial, float))
        self.init_method = init_method
        self.on_generation = on_generation
        self._arch: List[int] = []
        self._seen = 0

    def _eval(self, U):
        X = self.vocs.from_unit(U)
        return self.ev.evaluate_many(self.vocs.inputs(X))

    def _select(self, F, CV, n_keep):
        fronts = nondominated_fronts(F, CV)
        keep, rank, crowd = [], np.zeros(len(F), int), np.zeros(len(F))
        for r, fr in enumerate(fronts):
            cd = crowding_distance(F[fr])
            rank[fr] = r
            crowd[fr] = cd
            if len(keep) + len(fr) <= n_keep:
                keep.extend(fr.tolist())
            else:
                o = np.argsort(-cd, kind="stable")
                keep.extend(fr[o[:n_keep - len(keep)]].tolist())
                break
        return np.array(keep, int), rank, crowd

    def _tournament(self, rank, crowd, k):
        a, b = self.rng.integers(0, len(rank), 2)
        if rank[a] != rank[b]:
            return a if rank[a] < rank[b] else b
        if crowd[a] != crowd[b]:
            return a if crowd[a] > crowd[b] else b
        return a if self.rng.random() < 0.5 else b

    def run(self, generations: int) -> NSGA2Result:
        v = self.vocs
        self._arch, self._seen = [], 0                       # архив гиперобъёма — на записи ЭТОГО прогона
        U0 = []
        if self.initial is not None:
            U0 = list(np.clip(v.to_unit(self.initial), 0.0, 1.0))
        n_fill = max(0, self.pop - len(U0))
        U = np.array(U0 + list(unit_sample(n_fill, v.n_var, self.init_method, self.seed)), float)[:self.pop]
        recs = self._eval(U)
        all_recs: List[Dict[str, Any]] = list(recs)
        idx = list(range(len(recs)))                         # индексы all_recs текущего поколения
        F0 = v.objective_matrix(recs)
        ref = None
        if F0.shape[1] == 2:
            fin = F0[np.all(np.isfinite(F0), axis=1)]
            if len(fin):
                lo, hi = fin.min(axis=0), fin.max(axis=0)
                ref = (hi + 0.1 * np.maximum(hi - lo, 1e-12)).tolist()
        res = NSGA2Result(vocs=v, records=all_recs, population=idx, hv_ref=ref)
        self._mark(res, recs, 0)
        self._log(0, res, U)
        P_U = U
        for g in range(1, int(generations) + 1):
            P = [all_recs[i] for i in idx]
            F, CV = v.objective_matrix(P), v.violation(P)
            _, rank, crowd = self._select(F, CV, len(P))
            kids = []
            while len(kids) < self.pop:
                a = self._tournament(rank, crowd, 2)
                b = self._tournament(rank, crowd, 2)
                c1, c2 = sbx(P_U[a], P_U[b], self.rng, self.eta_c, self.p_c)
                kids.append(polynomial_mutation(c1, self.rng, self.eta_m, self.p_m))
                kids.append(polynomial_mutation(c2, self.rng, self.eta_m, self.p_m))
            K_U = np.array(kids[:self.pop])
            krecs = self._eval(K_U)
            self._mark(res, krecs, g)
            base = len(all_recs)
            all_recs.extend(krecs)
            R_idx = idx + list(range(base, base + len(krecs)))
            R_U = np.vstack([P_U, K_U])
            R = [all_recs[i] for i in R_idx]
            keep, _, _ = self._select(v.objective_matrix(R), v.violation(R), self.pop)
            idx = [R_idx[k] for k in keep]
            P_U = R_U[keep]
            res.population = idx
            self._log(g, res, P_U)
        return res

    @staticmethod
    def _mark(res, recs, g):
        for r in recs:
            k = r.get("_id")
            if k is not None and k not in res.first_gen:
                res.first_gen[int(k)] = g

    def _log(self, g, res, P_U):
        v = self.vocs
        P = [res.records[i] for i in res.population]
        F, CV = v.objective_matrix(P), v.violation(P)
        feas = CV <= 0
        row = dict(gen=g, n_eval=len(res.records), n_feasible=int(feas.sum()),
                   n_error=int(sum(bool(r.get("_error")) for r in P)))
        if feas.any():
            Ff = F[feas]
            row["front_size"] = int(len(nondominated_fronts(Ff)[0]))
            for j, n in enumerate(v.objective_names):
                best = float(np.min(Ff[:, j]))
                row[f"best_{n}"] = -best if v.objectives[n] == "MAXIMIZE" else best
        if res.hv_ref is not None:                          # гиперобъём архива: допустимые недоминируемые всех оценок
            cand = np.array(sorted(set(self._arch) | set(range(self._seen, len(res.records)))), int)
            self._seen = len(res.records)
            rr = [res.records[i] for i in cand]
            Fa = v.objective_matrix(rr)
            ok = (v.violation(rr) <= 0) & np.all(np.isfinite(Fa), axis=1)
            self._arch = cand[ok][nondominated_fronts(Fa[ok])[0]].tolist() if ok.any() else []
            row["hv"] = hypervolume_2d(Fa[ok], res.hv_ref) if ok.any() else 0.0
        res.generations.append(row)
        if self.on_generation is not None:
            self.on_generation(g, res)
