# -*- coding: utf-8 -*-
"""Подгонка решётки (matching): подобрать ручки под цели — частоты, хроматизм, функции Твисса в точках, орбиту,
интегралы излучения… — итерациями Гаусса — Ньютона по матрицам отклика `synchrotronsim.response`.

    from synchrotronsim import match
    res = match.match(ring, knobs=["element.QF.k1", "element.QD.k1"],
                      targets={"optics.nux": 7.25, "optics.nuy": 6.18})
    res.converged, res.deltas, res.values, res.residual
    lat.apply_match(res)                  # найденные силы — в решётку конструктора (synchrotronsim.lattice)

Ручки и наблюдаемые — адреса модуля отклика (или свои Knob/Observable): семейство на одном питании —
`element.<тип>.k1` (одна ручка на все элементы типа), отдельные элементы — `element.<тип>[*].k1`, мультиполи любого
порядка — `.b<n>/.a<n>`, токи корректора — `.I_<обмотка>`. Цель — число или массив по строкам наблюдаемой
(`optics.beta_x@#12`); weights — вес блока (по умолчанию 1/max(|цель|, 1): невязки относительные); limits —
{имя ручки: (мин, макс) приращения от старта}.

Найденное применяется к кольцу ТРАНЗИТНО (живыми командами; `ring.apply_perturb()` вернёт исходное) — подгонка
не трогает БД. Перенести в решётку: `Lattice.apply_match(res)` (семейства по типу устройства) или записать в БД
своим путём. Нелинейность учитывается итерациями (каждая — новая матрица отклика около текущего состояния);
шаг ограничивается `damping` (доля шага Ньютона) и пределами.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np


@dataclass
class MatchResult:
    """Итог подгонки. deltas — суммарные приращения ручек (по именам); values — наблюдаемые после подгонки (по
    адресам); residual — взвешенная норма невязки; history — [(итерация, невязка, |шаг|)]; stalled — невязка
    перестала убывать (шумовой пол наблюдаемых: хроматизм ~1e-7, ADTS — грубее), дальше итерации бесполезны."""
    converged: bool
    deltas: Dict[str, float]
    values: Dict[str, np.ndarray]
    residual: float
    iterations: int
    history: List[Tuple[int, float, float]] = field(default_factory=list)
    knobs: List[str] = field(default_factory=list)
    units: Dict[str, str] = field(default_factory=dict)
    stalled: bool = False

    def summary(self) -> str:
        state = "сошлась" if self.converged else ("остановлена на шумовом полу наблюдаемых" if self.stalled
                                                  else "НЕ сошлась")
        head = f"подгонка {state} за {self.iterations} итер., невязка {self.residual:.3e}"
        kn = "; ".join(f"{k}: Δ = {v:+.6g} {self.units.get(k, '')}".rstrip() for k, v in self.deltas.items())
        val = "; ".join(f"{k} = {np.array2string(np.asarray(v), precision=8)}" for k, v in self.values.items())
        return f"{head}\n  ручки: {kn}\n  цели:  {val}"


def values(ring, observables: Sequence[Union[str, Any]], dims: Optional[int] = None) -> Dict[str, np.ndarray]:
    """Наблюдаемые в текущем состоянии кольца (как строки блоков отклика: комплексные — Re, затем Im)."""
    from .response import expand_observables, Ctx, _flatten
    ctx = Ctx(ring, 0.0, int(dims or (6 if ring.rf else 4)))
    return {o.name: _flatten([o.fn(ctx)]) for o in expand_observables(ring, observables)}


def match(ring, knobs: Sequence[Union[str, Any]], targets: Dict[str, Any], weights: Optional[Dict[str, float]] = None,
          max_iter: int = 20, tol: float = 1e-10, rcond: float = 1e-8, damping: float = 1.0,
          limits: Optional[Dict[str, Tuple[float, float]]] = None, step=None, method: str = "central",
          progress=None) -> MatchResult:
    """Подогнать ручки knobs под цели targets (см. шапку). tol — порог взвешенной невязки (норма); rcond — отсечка
    SVD; step — шаги разностей ручек (как в response). Кольцо после вызова — с найденными приращениями (транзитно)."""
    from .response import response, expand_knobs
    obs = list(targets)
    if not obs or not knobs:
        raise ValueError("подгонка: нужны ручки и хотя бы одна цель")
    tgt = {k: np.atleast_1d(np.asarray(v, float)) for k, v in targets.items()}
    w = {k: float((weights or {}).get(k, 1.0 / max(float(np.max(np.abs(tgt[k]))), 1.0))) for k in obs}
    deltas: Dict[str, float] = {}
    names: List[str] = []
    units: Dict[str, str] = {}
    hist: List[Tuple[int, float, float]] = []
    res_norm, vals, it = np.inf, {}, 0
    halved = 0                                                      # половинок шага на прошлой итерации
    for it in range(1, max_iter + 1):
        R = response(ring, knobs, obs, method=method, step=step, around="current")
        names = list(R.cols)
        units = dict(zip(R.cols, R.col_units))
        for n in names:
            deltas.setdefault(n, 0.0)
        r, rows_w, vals = [], [], {}
        for k in obs:
            sl = R.blocks[k]
            base = np.asarray(R.base[sl], float)
            if base.shape != tgt[k].shape and tgt[k].size != 1:
                raise ValueError(f"цель {k}: {tgt[k].size} значений, а у наблюдаемой {base.size} строк")
            vals[k] = base
            r.append((np.broadcast_to(tgt[k], base.shape) - base) * w[k])
            rows_w.append(np.full(base.size, w[k]))
        r = np.concatenate(r)
        res_norm = float(np.linalg.norm(r))
        if progress:
            progress(it, res_norm)
        if res_norm <= tol:
            hist.append((it, res_norm, 0.0))
            return MatchResult(True, deltas, vals, res_norm, it, hist, names, units)
        if len(hist) >= 2 and res_norm > 0.5 * hist[-2][1] and not halved:   # полные шаги, а не убыла вдвое — шум
            hist.append((it, res_norm, 0.0))
            return MatchResult(False, deltas, vals, res_norm, it, hist, names, units, stalled=True)
        A = R.matrix * np.concatenate(rows_w)[:, None]
        du = damping * (np.linalg.pinv(A, rcond=rcond) @ r)
        if limits:                                                  # пределы приращений от старта
            for i, n in enumerate(names):
                if n in limits:
                    lo, hi = limits[n]
                    du[i] = float(np.clip(deltas[n] + du[i], lo, hi)) - deltas[n]
        if not np.any(du):
            hist.append((it, res_norm, 0.0))
            break
        # шаг с поиском по линии: невязка не убыла (перешагнули нелинейность) или машина неустойчива — откат и половина
        halved, finite_seen, accepted = 0, False, False
        for _ in range(12):
            K = {k.name: k for k in expand_knobs(ring, knobs, step)}     # ручки около ТЕКУЩЕГО состояния
            for i, n in enumerate(names):
                if du[i]:
                    K[n].apply(ring, float(du[i]))
            try:
                v = values(ring, obs)
                new = float(np.linalg.norm(np.concatenate(
                    [(np.broadcast_to(tgt[k], v[k].shape) - v[k]) * w[k] for k in obs])))
            except (RuntimeError, ValueError, FloatingPointError):
                new = np.inf
            finite_seen = finite_seen or np.isfinite(new)
            if np.isfinite(new) and new < res_norm:
                accepted = True
                break
            K = {k.name: k for k in expand_knobs(ring, knobs, step)}
            for i, n in enumerate(names):
                if du[i]:
                    K[n].apply(ring, -float(du[i]))
            du = du / 2.0
            halved += 1
        if not accepted:
            if not finite_seen:
                raise RuntimeError("подгонка: любой шаг к цели делает машину неустойчивой — смягчите цели или пределы")
            hist.append((it, res_norm, 0.0))                        # ни один шаг не уменьшает невязку — пол/минимум
            return MatchResult(False, deltas, vals, res_norm, it, hist, names, units, stalled=True)
        for i, n in enumerate(names):
            deltas[n] += float(du[i])
        hist.append((it, res_norm, float(np.linalg.norm(du))))
    vals = values(ring, obs)                                        # последняя проверка после шага
    r = np.concatenate([(np.broadcast_to(tgt[k], vals[k].shape) - vals[k]) * w[k] for k in obs])
    res_norm = float(np.linalg.norm(r))
    hist.append((it + 1, res_norm, 0.0))
    return MatchResult(res_norm <= tol, deltas, vals, res_norm, it, hist, names, units)
