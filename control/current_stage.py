# -*- coding: utf-8 -*-
"""Ступень Arbiter «требуемое поле → ток → реализованное поле» с насыщением (инструмент 11; точка расширения
`Arbiter.stages`, control/arbiter.py).

Контуры пишут в слоты физические вклады (Δk семейства). Пультовая ставит ТОКИ: требуемое поле переводится в ток
калибровкой пультовой, а магнит отвечает по своей кривой возбуждения с насыщением (saturation_solve: граф
магнитной цепи с утечкой). Разница «реализованное − требуемое» — то, что контур видит как ошибку привода.

    curve = ExcitationCurve.from_model("QP_L", "QP_L_1A_L498", i_max=160)
    stage = CurrentStage({"quad.und_QF8B.dk": Channel(curve, k0=4.6006, brho=20.0138, calibration="linear")})
    sch.arbiter.stages.append(stage)          # stage.currents — токи по актуаторам (их публикует шлюз)

Калибровка пультовой:
  model  — обратная кривая (как design_currents): реализованное = требуемое (до точности таблицы);
  linear — прямая через начало по проектной точке: I = G·I_d/G_d (так ставят ток по «паспортному» коэффициенту
           А на Тл/м). На проектной точке точно; вблизи неё эффективный коэффициент передачи контура равен
           отношению дифференциальной крутизны к секущей dG/dI·I_d/G_d (у насыщенного магнита < 1).

Кривая — таблица прямого расчёта на сетке токов с монотонной интерполяцией PCHIP (прямой расчёт по графу —
десятки миллисекунд на точку, в такте нельзя); точность таблицы сверяется в опыте с прямым расчётом. ГОТЧА:
кривая графовой модели кусочно-линейна (крутизна меняется ступенями — изломы от таблицы B–H стали), поэтому
крутизну у проектной точки таблица передаёт верно лишь при шаге мельче расстояния между изломами: у
QP_L_1A_L498 — от 241 узла на 0…150 А (при 61 узле PCHIP сглаживает излом и даёт передачу 0,54 вместо 0,63).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict

import numpy as np


class ExcitationCurve:
    """Кривая возбуждения g(I) (физкоэффициент, напр. G [Тл/м]) — таблица по |I| (нечётное продолжение)."""

    def __init__(self, currents, values, name=""):
        from scipy.interpolate import PchipInterpolator
        I = np.asarray(currents, float); g = np.asarray(values, float)
        o = np.argsort(I)
        self.I, self.g = I[o], g[o]
        if self.I[0] != 0.0:
            self.I = np.concatenate([[0.0], self.I]); self.g = np.concatenate([[0.0], self.g])
        if np.any(np.diff(self.g) <= 0):
            raise ValueError(f"кривая {name}: не монотонна — обратная задача неоднозначна")
        self.name = name
        self._f = PchipInterpolator(self.I, self.g, extrapolate=False)
        self._df = self._f.derivative()

    @classmethod
    def from_model(cls, element: str, device: str, i_max: float, n: int = 241, winding: str = "I",
                   coefficient: str = "G"):
        """Таблица по saturation_solve.forward на n равных шагах тока 0…i_max."""
        import saturation_solve as ss
        I = np.linspace(0.0, float(i_max), int(n))
        g = [0.0] + [ss.forward(element, {winding: float(i)}, device=device)[coefficient][0] for i in I[1:]]
        return cls(I, g, name=device)

    def __call__(self, I):
        I = np.asarray(I, float)
        a = np.abs(I)
        if np.any(a > self.I[-1]):
            raise ValueError(f"кривая {self.name}: ток {float(np.max(a)):.1f} А вне таблицы (≤ {self.I[-1]:.1f} А)")
        return np.sign(I) * self._f(a)

    def slope(self, I):
        return self._df(np.abs(np.asarray(I, float)))

    def inverse(self, g):
        """Ток под поле g — корень той же интерполяции (f(inverse(g)) = g до 1e-13): отдельная обратная таблица
        между узлами не обратна прямой и дала бы смещение поля ~1e-3 даже в проектной точке."""
        from scipy.optimize import brentq
        g = np.asarray(g, float)
        a = np.abs(g)
        if np.any(a > self.g[-1]):
            raise ValueError(f"кривая {self.name}: поле {float(np.max(a)):.3f} выше насыщения таблицы ({self.g[-1]:.3f})")

        def one(v):
            if v == 0.0:
                return 0.0
            k = int(np.searchsorted(self.g, v))                        # узел, где кривая переходит v
            lo, hi = self.I[max(k - 1, 0)], self.I[min(k, len(self.I) - 1)]
            return brentq(lambda i: float(self._f(i)) - v, lo, hi, xtol=1e-14, rtol=1e-15)
        out = np.array([one(float(v)) for v in np.ravel(a)]).reshape(a.shape)
        return np.sign(g) * out


@dataclass
class Channel:
    """Актуатор Δk семейства с кривой возбуждения: k = k0 + Δk, g = k·Bρ (знак k0 — полярность питания)."""
    curve: ExcitationCurve
    k0: float
    brho: float
    calibration: str = "linear"                 # model | linear
    i_design: float = field(default=0.0, init=False)
    g_design: float = field(default=0.0, init=False)

    def __post_init__(self):
        if self.calibration not in ("model", "linear"):
            raise ValueError("calibration: model или linear")
        self.g_design = abs(self.k0) * self.brho
        self.i_design = float(self.curve.inverse(self.g_design))

    def current(self, dk: float) -> float:
        """Ток, который пультовая ставит под требуемое Δk (знак — по k0)."""
        g_req = abs(self.k0 + dk) * self.brho
        if self.calibration == "model":
            return float(self.curve.inverse(g_req))
        return g_req * self.i_design / self.g_design

    def realized(self, I: float) -> float:
        """Реализованное Δk при токе I."""
        return math.copysign(float(self.curve(I)), self.k0) / self.brho - self.k0

    def gain(self) -> float:
        """Коэффициент передачи малого Δk у проектной точки: d(реализованное)/d(требуемое)."""
        if self.calibration == "model":
            return 1.0
        return float(self.curve.slope(self.i_design)) * self.i_design / self.g_design


class CurrentStage:
    """Ступень Arbiter: для актуаторов из channels требуемое Δk → ток → реализованное Δk. Прочие — без изменений.
    currents — последние токи (А) по актуаторам; requested/realized — требуемые и реализованные значения."""

    def __init__(self, channels: Dict[str, Channel]):
        self.channels = dict(channels)
        self.currents: Dict[str, float] = {}
        self.requested: Dict[str, float] = {}
        self.realized: Dict[str, float] = {}

    def __call__(self, state, req):
        out = np.array(req, float, copy=True)
        for aid, ch in self.channels.items():
            i = state.schema.index(aid)
            dk = float(out[i])
            I = ch.current(dk)
            r = ch.realized(I)
            self.currents[aid], self.requested[aid], self.realized[aid] = I, dk, r
            out[i] = r
        return out
