# -*- coding: utf-8 -*-
"""Байесовская оптимизация (одна цель VOCS) на гауссовых процессах — обычная и безопасная.

Обычная: GP цели и GP каждого ограничения (g ≤ 0); приобретение — ожидаемое улучшение с вероятностью
допустимости (constrained EI, Gardner et al., ICML 2014) или нижняя граница μ − β·σ среди кандидатов с
P(допустима) ≥ 0,5 (acq="ucb").

Безопасная (safe=True, в духе SafeOpt — Sui et al., ICML 2015; Berkenkamp et al. 2016 — и её применения к
настройке ускорителей, Kirschner et al., PRAB 25, 062802 (2022)): оценивать можно только точки, где
ПЕССИМИСТИЧНАЯ граница каждого ограничения выполнена, μ_g + β_s·σ_g ≤ 0 (безопасное множество S).
Старт — из заведомо безопасных точек (initial, обычно — текущая настройка машины). Шаги чередуются:
«оптимизация» — min μ_f − β·σ_f по S; «расширение» (каждый expand_every-й) — точка S с наибольшей
неопределённостью ограничений, она раздвигает границу S. Ошибка оценки (машина «потеряла пучок») считается
нарушением. Нарушения при безопасном режиме считаются (n_unsafe) — это мера того, насколько GP ошибся.

Пачка (batch > 1, для параллельного оценщика) — «верящий кригинг»: следующий кандидат выбирается после
добавления предыдущего с предсказанным значением, гиперпараметры GP при этом не переподгоняются.
Всё — в единичном кубе переменных VOCS; кандидаты — последовательность Соболя плюс гауссовы облака вокруг
лучших (и, в безопасном режиме, вокруг всех безопасных) точек.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional

import numpy as np

from .sampling import unit_sample
from .surrogate import GPModel


def expected_improvement(mu, sd, best):
    from scipy.stats import norm
    z = (best - mu) / sd
    return (best - mu) * norm.cdf(z) + sd * norm.pdf(z)


@dataclass
class BOResult:
    vocs: Any
    records: List[Dict[str, Any]]
    trace: List[Dict[str, Any]] = field(default_factory=list)
    n_unsafe: int = 0

    def best(self) -> Optional[Dict[str, Any]]:
        F = self.vocs.objective_matrix(self.records)[:, 0]
        ok = (self.vocs.violation(self.records) <= 0) & np.isfinite(F)
        if not ok.any():
            return None
        i = np.where(ok)[0][np.argmin(F[ok])]
        return self.records[i]


class BayesOpt:
    def __init__(self, vocs, evaluator, n_init: int = 8, acq: str = "ei", beta: float = 2.0, batch: int = 1,
                 seed: int = 0, safe: bool = False, safe_beta: float = 2.0, expand_every: int = 3,
                 initial=None, n_candidates: int = 4096, local_sigma=(0.1, 0.03), max_step: Optional[float] = None,
                 on_step: Optional[Callable[[int, BOResult], None]] = None):
        if len(vocs.objectives) != 1:
            raise ValueError("BayesOpt: нужна ровно одна цель в VOCS")
        if safe and not vocs.constraints:
            raise ValueError("BayesOpt(safe=True): нужны ограничения безопасности в VOCS")
        if safe and initial is None:
            raise ValueError("BayesOpt(safe=True): нужны стартовые безопасные точки initial")
        self.vocs, self.ev = vocs, evaluator
        self.n_init, self.acq, self.beta, self.batch = int(n_init), acq.lower(), float(beta), max(1, int(batch))
        self.seed, self.safe, self.safe_beta, self.expand_every = seed, bool(safe), float(safe_beta), int(expand_every)
        self.initial = None if initial is None else np.atleast_2d(np.asarray(initial, float))
        self.n_candidates, self.local_sigma = int(n_candidates), tuple(local_sigma)
        # безопасный режим: шаг от уже безопасных точек (единичный куб) — доверительная область; GP с несколькими
        # точками ещё не знает масштаба ограничения, без неё первые шаги могут перелететь границу
        self.max_step = (0.15 if safe else None) if max_step is None else (max_step if max_step > 0 else None)
        self.on_step = on_step
        self.rng = np.random.default_rng(seed)
        self._it = 0

    # ---- данные для GP -----------------------------------------------------------------------------------
    def _data(self, recs):
        v = self.vocs
        U = v.to_unit(v.variable_matrix(recs))
        f = v.objective_matrix(recs)[:, 0]
        G = v.constraint_matrix(recs) if v.constraints else np.zeros((len(recs), 0))
        err = np.array([bool(r.get("_error")) for r in recs], bool)

        def fill(y, bad, violated=False):                  # нет значения → худшее наблюдённое + запас
            y = y.copy()
            fin = np.isfinite(y) & ~bad
            if fin.any():
                lo, hi = np.min(y[fin]), np.max(y[fin])
                gap = 0.2 * max(hi - lo, 1e-9)
                # ограничение: точка без значения (ошибка оценки) — НАРУШЕНИЕ, g > 0, даже когда все наблюдённые g < 0
                y[~fin] = max(hi + gap, gap) if violated else hi + gap
            else:
                y[:] = 1.0
            return y
        f = fill(f, err)
        G = np.column_stack([fill(G[:, j], err, True) for j in range(G.shape[1])]) if G.shape[1] else G
        return U, f, G

    def _models(self, U, f, G):
        mf = GPModel(self.vocs.n_var, seed=self.seed).fit(U, f)
        mg = [GPModel(self.vocs.n_var, seed=self.seed).fit(U, G[:, j]) for j in range(G.shape[1])]
        return mf, mg

    def _candidates(self, U, f, safe_mask):
        k = self.vocs.n_var
        C = [unit_sample(self.n_candidates, k, "sobol", int(self.rng.integers(1 << 30)))]
        order = np.argsort(f)
        centers = U[order[:5]]
        if self.safe:
            centers = np.vstack([centers, U[safe_mask]])
        for s in self.local_sigma:
            for c in centers:
                C.append(np.clip(c + s * self.rng.standard_normal((64, k)), 0.0, 1.0))
        C = np.vstack(C)
        if self.safe and self.max_step is not None and safe_mask.any():
            d = np.min(np.linalg.norm(C[:, None, :] - U[safe_mask][None, :, :], axis=2), axis=1)
            C = C[d <= self.max_step]
        return C

    def _choose(self, mf, mg, U, f, G, safe_mask):
        C = self._candidates(U, f, safe_mask)
        mu, sd = mf.predict(C)
        pof = np.ones(len(C))
        ub = np.full((len(C), len(mg)), -np.inf)
        for j, m in enumerate(mg):
            mg_mu, mg_sd = m.predict(C)
            from scipy.stats import norm
            pof *= norm.cdf(-mg_mu / mg_sd)
            ub[:, j] = mg_mu + self.safe_beta * mg_sd
        feas_obs = np.all(G <= 0, axis=1) if G.shape[1] else np.ones(len(f), bool)
        if self.safe:
            S = np.all(ub <= 0, axis=1) if len(mg) else np.ones(len(C), bool)
            if not S.any():                                # безопасных кандидатов нет — самая безопасная
                return C[np.argmin(np.max(ub, axis=1))], "safe-none"
            Cs = C[S]
            if self.expand_every > 0 and self._it % self.expand_every == self.expand_every - 1 and len(mg):
                spread = np.sum([m.predict(Cs)[1] for m in mg], axis=0)
                return Cs[np.argmax(spread)], "expand"
            lcb = mu[S] - self.beta * sd[S]
            return Cs[np.argmin(lcb)], "safe-opt"
        if self.acq == "ucb":
            ok = pof >= 0.5
            if not ok.any():
                return C[np.argmax(pof)], "pof"
            lcb = mu - self.beta * sd
            lcb[~ok] = np.inf
            return C[np.argmin(lcb)], "ucb"
        if feas_obs.any():
            best = float(np.min(f[feas_obs]))
            a = expected_improvement(mu, sd, best) * pof
            return C[np.argmax(a)], "ei"
        return C[np.argmax(pof)], "pof"

    # ---- цикл --------------------------------------------------------------------------------------------
    def safe_cloud(self, n: int, radius: float = 0.05) -> np.ndarray:
        """Стартовое облако около первой безопасной точки: n точек на расстоянии radius (единичный куб) —
        дают GP масштаб ограничений до первого шага (вызывать до run, результат — в initial)."""
        c = np.clip(self.vocs.to_unit(self.initial[:1]), 0.0, 1.0)[0]
        d = self.rng.standard_normal((n, self.vocs.n_var))
        d /= np.linalg.norm(d, axis=1, keepdims=True)
        return self.vocs.from_unit(np.clip(c + radius * d, 0.0, 1.0))

    def run(self, n_iter: int) -> BOResult:
        v = self.vocs
        U0 = [] if self.initial is None else list(np.clip(v.to_unit(self.initial), 0.0, 1.0))
        n_more = 0 if self.safe else max(0, self.n_init - len(U0))
        U0 = np.array(U0 + list(unit_sample(n_more, v.n_var, "lhs", self.seed)), float).reshape(-1, v.n_var)
        recs = list(self.ev.evaluate_many(v.inputs(v.from_unit(U0))))
        res = BOResult(vocs=v, records=recs)
        if self.safe:
            bad = ~v.feasible(recs)
            if bad.all():
                raise RuntimeError("BayesOpt(safe=True): ни одна стартовая точка не безопасна")
            res.n_unsafe = int(bad.sum())
        self._trace(res, 0, ["init"] * len(recs))
        it = 0
        while it < n_iter:
            U, f, G = self._data(res.records)
            safe_mask = v.feasible(res.records)
            mf, mg = self._models(U, f, G)
            picks, why = [], []
            Ua, fa, Ga = U, f, G
            mfa, mga = mf, mg
            for b in range(min(self.batch, n_iter - it)):
                self._it = it + b
                u, w = self._choose(mfa, mga, Ua, fa, Ga, np.r_[safe_mask, np.ones(len(picks), bool)])
                picks.append(u)
                why.append(w)
                if b + 1 < self.batch:                     # верящий кригинг: точка с предсказанием
                    Ua = np.vstack([Ua, u])
                    fa = np.r_[fa, mfa.predict(u[None])[0]]
                    Ga = np.vstack([Ga, [m.predict(u[None])[0][0] for m in mga]]) if mga else Ga
                    mfa = mf.fixed().fit(Ua, fa)
                    mga = [m.fixed().fit(Ua, Ga[:, j]) for j, m in enumerate(mg)]
            new = self.ev.evaluate_many(v.inputs(v.from_unit(np.array(picks))))
            res.records.extend(new)
            if self.safe:
                res.n_unsafe += int((~v.feasible(new)).sum())
            it += len(new)
            self._trace(res, it, why)
        return res

    def _trace(self, res, it, why):
        b = res.best()
        n = self.vocs.objective_names[0]
        row = dict(iter=it, n_eval=len(res.records), best=None if b is None else b.get(n), n_unsafe=res.n_unsafe,
                   step=",".join(sorted(set(why))))
        res.trace.append(row)
        if self.on_step is not None:
            self.on_step(it, res)
