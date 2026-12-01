# -*- coding: utf-8 -*-
"""Живые ручки кольца (docs/LIBRARY_ARCHITECTURE.md, §4.4): адрес разрешается в ручку ОДИН раз, дальше значения
ставятся векторно, на месте, без пересборки — транзитными командами ядра (следующий `apply_perturb` их сбросит).

    k = ring.knob("element.und_QF1A[*].k1")    # ручка по каждому элементу семейства (вектор)
    k = ring.knob("element.und_QF1A.k1")       # те же элементы — значения общие (скаляр ставится всем)
    k.get()             # текущие значения (абсолютные; relative — от значений при создании)
    k.set(v)            # поставить (скаляр — всем элементам)
    k.add(dv)           # прибавить
    k.reset()           # вернуть значения на момент создания
    ring.knob("rf.freq"), ring.knob("undulator.und_01.gap"), ring.knob("act.quad.und_QF1A.dk")

Каналы элемента — те же, что у ядра и `synchrotronsim.response`: k1 (Δk1 в обеих плоскостях — команда DK), k1v,
ks (скью), k2, k3 — аддитивные (ядро прибавляет, ручка считает приращение от текущего значения из описания ядра);
hkick, vkick, dx, dy, dz, dyaw, dpitch, droll, fse, bscale — «задающие» (текущее — из `CppRing.set_values`).
ВЧ: rf.freq (Гц), rf.volt (МВ), rf.phase (°). Ондулятор: gap (мм, модель undulator_sr: поле полюсов ∝ K(зазор)/K(5 мм)),
field (масштаб поля полюсов). Адреса контуров `act.quad.<сем>.dk`, `act.sext.<сем>.dk2`, `act.oct.<сем>.dk3` —
приращение силы семейства (relative), `act.corr.NNN.hkick|vkick` — кик корректора NNN (порядок kind=kicker).
"""
from __future__ import annotations

from typing import List, Optional, Sequence

import numpy as np

# канал элемента → (вид, команда ядра, столбец описания ядра или None)
ADD_CHANNELS = {"k1": ("DK", "k1"), "k1v": ("DKV", "k1v"), "ks": ("DSK", "ks"), "k2": ("DK2", "k2"),
                "k3": ("DK3", "k3")}
SET_CHANNELS = {"hkick": ("KICK", 0.0), "vkick": ("VKICK", 0.0), "dx": ("DX", 0.0), "dy": ("DY", 0.0),
                "dz": ("DZ", 0.0), "dyaw": ("DYAW", 0.0), "dpitch": ("DPITCH", 0.0), "droll": ("DROLL", 0.0),
                "fse": ("FSE", 0.0), "bscale": ("BSCALE", 1.0)}
UNITS = {"k1": "1/м²", "k1v": "1/м²", "ks": "1/м²", "k2": "1/м³", "k3": "1/м⁴", "hkick": "рад", "vkick": "рад",
         "dx": "м", "dy": "м", "dz": "м", "dyaw": "рад", "dpitch": "рад", "droll": "рад", "fse": "", "bscale": "",
         "freq": "Гц", "volt": "МВ", "phase": "°", "gap": "мм", "field": ""}
_ACT = {"quad": ("k1", "dk"), "sext": ("k2", "dk2"), "oct": ("k3", "dk3")}


class _Base:
    """Общее: имя, единицы, база (значения при создании), relative."""
    name: str
    unit: str
    relative: bool

    def _abs(self) -> np.ndarray:
        raise NotImplementedError

    def _put(self, target: np.ndarray) -> None:
        raise NotImplementedError

    def __len__(self):
        return len(self._base)

    def get(self) -> np.ndarray:
        """Текущие значения: абсолютные или (relative) отклонения от значений при создании."""
        a = self._abs()
        return a - self._base if self.relative else a

    def set(self, values) -> "_Base":
        """Поставить значения (скаляр — всем); relative — отклонения от значений при создании."""
        v = np.broadcast_to(np.asarray(values, float), self._base.shape).astype(float)
        self._put(self._base + v if self.relative else v)
        return self

    def add(self, delta) -> "_Base":
        """Прибавить к текущим значениям (скаляр — всем)."""
        d = np.broadcast_to(np.asarray(delta, float), self._base.shape)
        self._put(self._abs() + d)
        return self

    def reset(self) -> "_Base":
        """Вернуть значения на момент создания ручки."""
        self._put(self._base.copy())
        return self

    def __repr__(self):
        return f"{type(self).__name__}({self.name!r}, {len(self)} знач., {self.unit or 'отн.'})"


class ElementKnob(_Base):
    """Канал attr у элементов members (индексы ring.mags): аддитивный (k1…k3) или «задающий» (кики, поза, fse,
    bscale). names — подписи значений."""

    def __init__(self, ring, attr: str, members: Sequence[int], name: str = "", names=None, relative=False):
        if attr not in ADD_CHANNELS and attr not in SET_CHANNELS:
            raise ValueError(f"канал {attr!r}: допустимы {', '.join(list(ADD_CHANNELS) + list(SET_CHANNELS))}")
        self.ring, self.attr = ring, attr
        self.members = np.asarray([int(j) for j in members], int)
        if not len(self.members):
            raise ValueError("ручка без элементов")
        self.name = name or f"element.{attr}"
        self.names = list(names) if names is not None else [f"#{j}" for j in self.members]
        self.unit = UNITS[attr]
        self.relative = bool(relative)
        self._base = self._abs()

    def _abs(self) -> np.ndarray:
        if self.attr in ADD_CHANNELS:
            col = ADD_CHANNELS[self.attr][1]
            return np.asarray(self.ring.describe()[col], float)[self.members].copy()
        cmd, default = SET_CHANNELS[self.attr]
        sv = self.ring.set_values()
        return np.array([sv.get((cmd, int(j)), default) for j in self.members], float)

    def _put(self, target: np.ndarray) -> None:
        t = np.asarray(target, float)
        if self.attr in ADD_CHANNELS:
            cmd = ADD_CHANNELS[self.attr][0]
            d = t - self._abs()
            cmds = [(cmd, int(j), float(x)) for j, x in zip(self.members, d) if x != 0.0]
        else:
            cmd = SET_CHANNELS[self.attr][0]
            cmds = [(cmd, int(j), float(x)) for j, x in zip(self.members, t)]
        if cmds:
            self.ring.push_perturb(cmds)


class RfKnob(_Base):
    """ВЧ: freq (Гц; без заданной частоты — h·c/C), volt (МВ), phase (°). Кольцо должно быть с ВЧ."""

    _KEY = {"freq": "freq_hz", "volt": "volt_mv", "phase": "phase_deg"}

    def __init__(self, ring, attr: str, relative=False):
        if attr not in self._KEY:
            raise ValueError("ручка ВЧ — rf.freq | rf.volt | rf.phase")
        if not ring.rf:
            raise ValueError("кольцо без ВЧ")
        self.ring, self.attr = ring, attr
        self.name, self.unit, self.relative, self.names = f"rf.{attr}", UNITS[attr], bool(relative), [f"rf.{attr}"]
        self._base = self._abs()

    def _abs(self) -> np.ndarray:
        if self.attr == "freq":
            return np.array([float(self.ring.rf_frequency())])
        return np.array([float(self.ring.rf.get(self._KEY[self.attr]) or 0.0)])

    def _put(self, target: np.ndarray) -> None:
        self.ring.set_rf(**{self._KEY[self.attr]: float(np.ravel(target)[0])})


class UndulatorKnob(_Base):
    """Ондулятор (прогон полюсов): gap — зазор, мм (поле полюсов ∝ K(зазор)/K(5 мм), модель undulator_sr);
    field — масштаб поля полюсов (BSCALE; 1 — как собрано)."""

    def __init__(self, ring, gid: str, poles: Sequence[int], attr: str, relative=False):
        if attr not in ("gap", "field"):
            raise ValueError("ручка ондулятора — gap | field")
        self.ring, self.gid, self.attr = ring, gid, attr
        self.poles = [int(p) for p in poles]
        self.name, self.unit, self.relative = f"undulator.{gid}.{attr}", UNITS[attr], bool(relative)
        self.names = [self.name]
        if attr == "gap":
            from .response import _gap_scale_fn
            self._fn = _gap_scale_fn()
        self._base = self._abs()

    def _scale(self) -> float:
        return float(self.ring.set_values().get(("BSCALE", self.poles[0]), 1.0))

    def _abs(self) -> np.ndarray:
        f = self._scale()
        if self.attr == "field":
            return np.array([f])
        from .response import _gap_from_scale
        return np.array([_gap_from_scale(f, self._fn)])

    def _put(self, target: np.ndarray) -> None:
        v = float(np.ravel(target)[0])
        f = v if self.attr == "field" else float(self._fn(v))
        self.ring.push_perturb([("BSCALE", j, f) for j in self.poles])


def knob(ring, spec: str, relative: Optional[bool] = None, idx=None):
    """Ручка по адресу (см. шапку модуля). relative=None — по адресу: act.* — отклонения, прочее — абсолютные."""
    from .response import Index, _split_addr
    idx = idx or Index(ring)
    s = str(spec).strip()
    if s.startswith("act."):                              # адреса контуров control
        parts = s.split(".")
        if len(parts) == 4 and parts[1] in _ACT and parts[3] == _ACT[parts[1]][1]:
            attr = _ACT[parts[1]][0]
            js, _ = idx.select(f"fam:{parts[2]}")
            return ElementKnob(ring, attr, js, name=s, names=idx.labels(js),
                               relative=True if relative is None else relative)
        if len(parts) == 4 and parts[1] == "corr" and parts[3] in ("hkick", "vkick"):
            corr = [i for i, k in enumerate(ring.kinds) if k == "kicker"]
            j = corr[int(parts[2])]
            return ElementKnob(ring, parts[3], [j], name=s, names=[idx.name(j)], relative=bool(relative))
        raise ValueError(f"ручка {s!r}: из act.* поддержаны act.quad.<сем>.dk, act.sext.<сем>.dk2, "
                         f"act.oct.<сем>.dk3, act.corr.NNN.hkick|vkick")
    area, obj, attr = _split_addr(s)
    rel = bool(relative)
    if area == "element":
        js, _expand = idx.select(obj)                     # [*] и группа — одна векторная ручка по элементам
        return ElementKnob(ring, attr, js, name=s, names=idx.labels(js), relative=rel)
    if area == "rf":
        return RfKnob(ring, obj or attr, relative=rel)
    if area == "undulator":
        und = dict(idx.undulators())
        if obj not in und:
            raise ValueError(f"{s}: нет ондулятора {obj}")
        return UndulatorKnob(ring, obj, und[obj], attr, relative=rel)
    raise ValueError(f"ручка {s!r}: области element, rf, undulator, act")
