# -*- coding: utf-8 -*-
"""Модель источника питания (привода) — кирпичик для актёров ВНЕ симулятора (docs/SIMULATOR_ARCHITECTURE.md, п. 3).

Симулятор считает пучок при тех значениях параметров, что ему дали (доска: уставка + возмущения по оборотам), и
скорость изменения не ограничивает. Как источник доводит поле до команды — часть модели внешних систем: её задаёт
тот, кто меняет параметры (оператор, программа, контур обратной связи). SupplyModel — готовая простая модель для
такого актёра; пользоваться ею не обязательно (любая своя модель, отдающая доске число или сигнал f(t), годится).

    from synchrotronsim import lattice as lt
    ps = lt.SupplyModel(slew=0.05, lag_tau=0.1)          # 0,05 ед/с, запаздывание 0,1 с (параметры — числа или
    ps.start(board.setpoint(q), t=board.t)               # массивы на n каналов); покой на текущем значении
    board.request(q, ps.command(2.45, t=board.t))        # команда → сигнал поля f(t) до следующей команды
    ...
    board.request(q, ps.command(2.50, t=board.t))        # новая команда: состояние доведено до t по прежней

МОДЕЛЬ. Команда → клип в [lo, hi] → квант res (ЦАП) = c (постоянна до следующей команды); опорное значение
источника r идёт к c со скоростью slew (единицы параметра в секунду), пока не дойдёт (за t₁ = |c − r₀|/slew, дальше
стоит на c; slew = ∞ — сразу c); поле y догоняет r с запаздыванием 1-го порядка τ = lag_tau (τ·y′ = r − y):
    τ ≤ t₁:  y = r(τ) + (y₀ − r₀)·e^(−τ/τ_lag) − ρ·τ_lag·(1 − e^(−τ/τ_lag)),  r(τ) = r₀ + ρ·τ,  ρ = ±slew;
    τ > t₁:  y = c + (y(t₁) − c)·e^(−(τ − t₁)/τ_lag);    τ_lag = 0 → y = r.
Это точное решение (не шаги интегратора): значение в любой момент не зависит ни от шага, ни от того, как время
нарезано на серии. Единицы: slew, lo, hi, res — АБСОЛЮТНЫЕ, в единицах параметра (источник нарастает в А/с, то есть
поле — в Т/м/с, а k1 = G/Bρ — в 1/м²/с независимо от силы линзы)."""
from __future__ import annotations

import math
from typing import List, Optional, Union

import numpy as np


def _arr(v, n, who):
    a = np.asarray(v, float)
    if a.ndim == 0:
        return np.full(n, float(a))
    a = a.reshape(-1)
    if len(a) != n:
        raise ValueError(f"SupplyModel: {who} — число или массив на {n} каналов, а не длины {len(a)}")
    return a.copy()


class SupplyResponse:
    """Сигнал поля одного канала после команды: f(t) для t ≥ t0 (раньше t0 — значение в t0). Безсостоятельный:
    годится как уставка доски (board.request(адрес, отклик)); state(t) → (опорное r, поле y)."""
    __slots__ = ("t0", "r0", "y0", "c", "slew", "tau")

    def __init__(self, t0, r0, y0, c, slew, tau):
        self.t0, self.r0, self.y0, self.c = float(t0), float(r0), float(y0), float(c)
        self.slew, self.tau = float(slew), float(tau)

    def state(self, t):
        """(r, y) в моменты t (массив или число)."""
        tt = np.maximum(np.asarray(t, float) - self.t0, 0.0)
        r0, y0, c, tau = self.r0, self.y0, self.c, self.tau
        d = c - r0
        if d == 0.0 or math.isinf(self.slew):              # опорное уже на команде (или прыгает на неё сразу)
            t1, rho = 0.0, 0.0
            r = np.full_like(tt, c)
        else:
            rho = math.copysign(self.slew, d)
            t1 = abs(d) / self.slew
            r = np.where(tt < t1, r0 + rho * tt, c)
        if tau == 0.0:
            return r, r.copy()
        tl = np.minimum(tt, t1)
        e = np.exp(-tl / tau)
        y_lin = (r0 + rho * tl) + (y0 - r0) * e - rho * tau * (1.0 - e)
        if t1 > 0.0:
            e1 = math.exp(-t1 / tau)
            y1 = c + (y0 - r0) * e1 - rho * tau * (1.0 - e1)
        else:
            y1 = y0
        y = np.where(tt < t1, y_lin, c + (y1 - c) * np.exp(-(tt - t1) / tau))
        return r, y

    def __call__(self, t):
        return self.state(t)[1]

    def __repr__(self):
        return (f"SupplyResponse(с t0={self.t0:.6g} с: {self.y0:.6g} → {self.c:.6g}, slew={self.slew:g}, "
                f"lag_tau={self.tau:g})")


class SupplyModel:
    """Источник питания / привод n каналов (модель — шапка модуля). Параметры — числа (общие) или массивы на n
    каналов; start(значения, t) — покой; command(значения, t) → отклик (SupplyResponse) или список откликов;
    state(t) → (r, y) по текущей команде."""

    def __init__(self, slew=math.inf, lag_tau=0.0, lo=-math.inf, hi=math.inf, res=0.0):
        self._spec = dict(slew=slew, lag_tau=lag_tau, lo=lo, hi=hi, res=res)
        for k, v in self._spec.items():
            a = np.asarray(v, float)
            if np.any(np.isnan(a)):
                raise ValueError(f"SupplyModel: {k} = NaN")
        self._n = None
        self._resp: List[SupplyResponse] = []
        self._t = None

    # ---- параметры каналов
    def _params(self, n):
        sl, tau = _arr(self._spec["slew"], n, "slew"), _arr(self._spec["lag_tau"], n, "lag_tau")
        lo, hi, res = _arr(self._spec["lo"], n, "lo"), _arr(self._spec["hi"], n, "hi"), _arr(self._spec["res"], n, "res")
        if np.any(~(sl > 0)) or np.any(tau < 0) or np.any(np.isinf(tau)) or np.any(res < 0) or np.any(np.isinf(res)) \
                or np.any(~(lo < hi)):
            raise ValueError("SupplyModel: slew > 0 (∞ — мгновенно), lag_tau и res — конечные ≥ 0, lo < hi")
        return sl, tau, lo, hi, res

    def quantize(self, value) -> np.ndarray:
        """Команда → то, что выставит источник: клип в [lo, hi], квант res (ЦАП), снова в [lo, hi]."""
        v = np.asarray(value, float).reshape(-1)
        _, _, lo, hi, res = self._params(len(v))
        c = np.clip(v, lo, hi)
        q = res > 0
        if np.any(q):
            r = np.where(q, res, 1.0)
            c = np.where(q, np.round(c / r) * r, c)
            c = np.clip(c, lo, hi)
        return c

    # ---- состояние
    def start(self, value, t: float = 0.0) -> "SupplyModel":
        """Покой на значении value (число или массив на n каналов) в момент t: опорное = поле = команда = value."""
        v = np.asarray(value, float).reshape(-1)
        if v.size < 1 or not np.all(np.isfinite(v)):
            raise ValueError("SupplyModel.start: значения — конечные числа")
        sl, tau, _, _, _ = self._params(len(v))
        self._n, self._t = len(v), float(t)
        self._resp = [SupplyResponse(t, x, x, x, s, ta) for x, s, ta in zip(v, sl, tau)]
        return self

    def state(self, t: float):
        """(r, y) — опорное и поле каналов в момент t по текущей команде (массивы (n,))."""
        if self._n is None:
            raise ValueError("SupplyModel: сначала start(значение, t)")
        r = np.array([float(s.state(t)[0]) for s in self._resp])
        y = np.array([float(s.state(t)[1]) for s in self._resp])
        return r, y

    def command(self, value, t: float) -> Union[SupplyResponse, List[SupplyResponse]]:
        """Новая команда в момент t (не раньше прошлой): состояние доводится до t по прежней команде, команда —
        клип и квант. Возврат — отклик канала (число на входе) или список откликов (массив)."""
        if self._n is None:
            raise ValueError("SupplyModel: сначала start(значение, t)")
        t = float(t)
        if t < self._t:
            raise ValueError(f"SupplyModel.command: момент {t} с раньше прошлой команды ({self._t} с)")
        scalar = np.ndim(value) == 0
        v = np.asarray(value, float).reshape(-1)
        if scalar and self._n > 1:
            v = np.full(self._n, float(v[0]))
        if len(v) != self._n or not np.all(np.isfinite(v)):
            raise ValueError(f"SupplyModel.command: {self._n} конечных значений, а не {np.shape(value)}")
        c = self.quantize(v)
        sl, tau, _, _, _ = self._params(self._n)
        new = []
        for s, ci, sli, ti in zip(self._resp, c, sl, tau):
            r, y = s.state(t)
            new.append(SupplyResponse(t, float(r), float(y), ci, sli, ti))
        self._resp, self._t = new, t
        return new[0] if scalar and self._n == 1 else list(new)

    @property
    def responses(self) -> List[SupplyResponse]:
        """Отклики каналов по текущей команде."""
        return list(self._resp)

    def __repr__(self):
        st = "не запущен" if self._n is None else f"{self._n} каналов, команда с t = {self._t:.6g} с"
        return f"SupplyModel({', '.join(f'{k}={v}' for k, v in self._spec.items())}; {st})"
