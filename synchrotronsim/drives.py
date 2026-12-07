# -*- coding: utf-8 -*-
"""Приводы установки: как быстро и в каких пределах уставка доходит до поля (docs/SIMULATOR_ARCHITECTURE.md, этап А).

    from synchrotronsim import lattice as lt
    drives = lt.Drives({"quad": {"slew": 0.05, "lag_tau": 0.1},            # все квадруполи: 0,05 1/м² в секунду
                        "SP05.QF1A": {"slew": 0.01, "lo": 0.0, "hi": 6.0},  # одна линза — свой привод
                        "kicker": {"slew": 1.0, "lag_tau": 2e-4},           # корректоры: hkick и vkick, рад/с
                        "cavity": {"volt": {"slew": 1.0}, "phase": {"slew": 100.0}},    # свой привод на параметр
                        "device": {"field": {"slew": 0.02}},                # вставки DeviceType: множитель поля, 1/с
                        "U07I": {"field": {"slew": 0.005, "lag_tau": 0.5}}})   # один экземпляр вставки — свой
    drives = lt.Drives.default()                     # правдоподобные (ДОПУЩЕНИЯ: control/state.DRIVE_PROFILE_DEFAULTS)
    table = drives.resolve(fac.build())              # {"SP05.QF1A.k1": {slew, lag_tau, lo, hi, res, selector}, …}
    bank = lt.DriveBank.of(table, ["SP05.QF1A.k1"])  # векторный интегратор (этап В: расписание по оборотам)
    state = bank.rest([2.40])                        # привод в покое на текущем значении
    values, state = bank.advance(state, [2.45], steps=27000, dt=T0)   # поле на каждом обороте серии

ПАРАМЕТРЫ И ЕДИНИЦЫ. Управляемые параметры по виду элемента (DRIVEN): quad — k1 (1/м²), sext — k2 (1/м³), oct — k3
(1/м⁴), kicker — hkick, vkick (рад), cavity — volt (МВ), phase (°), undulator — gap (мм), device — field
(множитель поля изгибов вставки DeviceType, безразмерный; у вставок без изгибов ручки нет). Адрес параметра —
«<адрес элемента>.<параметр>» (SP05.QF1A.k1, SP05.SH1A.hkick), у резонатора — «rf.<имя>.<параметр>» (rf.RF1.volt),
у ондулятора — «undulator.<имя>.gap», у вставки — «<экземпляр>.field» (U07I.field — как ручка доски). Поля привода:
slew — предельная скорость, ЕДИНИЦЫ ПАРАМЕТРА В СЕКУНДУ (k1 — 1/м²/с, hkick — рад/с, volt — МВ/с, gap — мм/с,
field — 1/с: 0,02 — 2 % номинала в секунду); lag_tau — постоянная времени запаздывания 1-го порядка, с (полоса
источника питания + вихревые токи); lo, hi — область допустимых значений (ход), в единицах параметра; res — квант
уставки (ЦАП), в единицах параметра. Не задано: slew = ∞, lag_tau = 0, lo = −∞, hi = +∞, res = 0.

АБСОЛЮТНЫЕ, А НЕ ОТНОСИТЕЛЬНЫЕ: источник питания нарастает в амперах в секунду, то есть поле (градиент) — в Т/м в
секунду, и при той же энергии k1 = G/(Bρ) — в 1/м² в секунду, независимо от того, сильная линза или слабая. Привод в
долях номинала сделал бы слабую линзу на том же источнике медленнее сильной. Поэтому slew, lo, hi, res — в единицах
параметра (абсолютные).

УРОВНИ (как у Errors; более конкретный перекрывает общий ЦЕЛИКОМ): адрес элемента (SP05.QF1A; резонатор/ондулятор/
вставка — имя экземпляра, RF1, U05, U07I) → тип (QF1A; тип резонатора/ондулятора/вставки RF350, CPMU18, CPMU18_INS) →
шаблон fnmatch по адресу и типу (Q*, SP05.*, U0*I; длиннейший) → вид (quad, sext, oct, kicker, dq, cavity, undulator,
device) → «*» (все управляемые параметры —
единицы у видов разные, задавайте лучше по видам). Запись — поля привода (на все параметры элемента) или
{параметр: поля} (свой привод на параметр; вместе с общими полями — параметр перекрывает общие целиком). Параметр
без привода меняется мгновенно. Зазор ондулятора и множитель поля вставки ядро меняет ступенькой в начале серии
(значение привода на первом обороте серии): медленный ход — серией из нескольких запусков.

МОДЕЛЬ ПРИВОДА (DriveBank, шаг dt — обычно оборот T0): уставка → клип в [lo, hi] → квант res (ЦАП) = команда c
(постоянна на шаге); опорное значение источника r идёт к c со скоростью slew, пока не дойдёт (за время
t₁ = |c − r|/slew, дальше стоит ровно на c); поле y догоняет r с запаздыванием 1-го порядка τ = lag_tau. На шаге —
ТОЧНОЕ решение τ·y′ = r − y для такого r (линейный участок, затем постоянный):
    y(t₁) = r(t₁) + (y₀ − r₀)·e^(−t₁/τ) − ρ·τ·(1 − e^(−t₁/τ)),  ρ = ±slew;   y(dt) = c + (y(t₁) − c)·e^(−(dt − t₁)/τ);
τ = 0 → y = r. Поэтому ответ не зависит от шага dt (с точностью округления), детерминирован, векторен по
параметрам и не зависит от того, как разрезан интервал на серии (то же состояние → то же продолжение). Отличие от control/state.Limits.apply (slew → лаг → клип → квант
одним состоянием на такте ОС): там лаг смешивает ВЫХОД с ограниченным шагом, и при dt ≪ τ скорость выходит
slew·dt/τ — зависит от шага (на обороте 3,7 мкс при τ = 0,1 с — в 27 000 раз медленнее slew), а квант выхода на
каждом шаге замораживает поле, когда шаг лага меньше полкванта. Здесь квант — у уставки (ЦАП), поле после
лага непрерывно, а скорость от dt не зависит."""
from __future__ import annotations

import fnmatch
import io
import json
import math
import os
from typing import Dict, List, Optional, Sequence

import numpy as np

DRIVES_FORMAT = "synchrotronsim.drives/1"
DRIVE_FIELDS = ("slew", "lag_tau", "lo", "hi", "res")
# управляемые параметры по виду элемента (силы, кики, ВЧ; зазор ондулятора и множитель поля вставки — ступенькой
# на серию)
DRIVEN = {"quad": ("k1",), "dq": ("k1",), "sext": ("k2",), "oct": ("k3",), "kicker": ("hkick", "vkick"),
          "cavity": ("volt", "phase"), "undulator": ("gap",), "device": ("field",)}
PARAMS = tuple(sorted({p for ps in DRIVEN.values() for p in ps}))
UNITS = {"k1": "1/м²", "k2": "1/м³", "k3": "1/м⁴", "hkick": "рад", "vkick": "рад", "volt": "МВ", "phase": "°",
         "gap": "мм", "field": ""}
_DEFAULTS = dict(slew=math.inf, lag_tau=0.0, lo=-math.inf, hi=math.inf, res=0.0)
_KIND_OF_PROFILE = {"corr": "kicker"}          # control/state: тип актуатора → вид элемента


def _fields(spec: dict, who: str) -> dict:
    """Поля привода → проверенный словарь (только заданные)."""
    out = {}
    for k, v in spec.items():
        if k not in DRIVE_FIELDS:
            raise ValueError(f"привод {who}: неизвестное поле {k!r}; есть {list(DRIVE_FIELDS)} (или параметр "
                             f"{list(PARAMS)} со своими полями)")
        if v is None:
            continue
        if isinstance(v, bool):
            raise ValueError(f"привод {who}: {k} — число, а не {v!r}")
        x = float(v)
        if math.isnan(x):
            raise ValueError(f"привод {who}: {k} = NaN")
        if k == "slew" and not x > 0:
            raise ValueError(f"привод {who}: slew > 0 (единицы параметра в секунду; ∞ — мгновенно), а не {x}")
        if k in ("lag_tau", "res") and (x < 0 or math.isinf(x)):
            raise ValueError(f"привод {who}: {k} — конечное ≥ 0, а не {x}")
        out[k] = x
    lo, hi = out.get("lo", -math.inf), out.get("hi", math.inf)
    if not lo < hi:
        raise ValueError(f"привод {who}: нужно lo < hi, а не [{lo}, {hi}]")
    return out


def _json_num(x: float):
    return x if math.isfinite(x) else ("inf" if x > 0 else "-inf")


class Drives:
    """Приводы установки по уровням (см. шапку модуля): {селектор: {slew, lag_tau, lo, hi, res} | {параметр: {…}}}.
    Неизменяемый объект; resolve(решётка) — приводы каждого управляемого параметра; save/load — JSON;
    default() — правдоподобные (ДОПУЩЕНИЯ)."""

    def __init__(self, drives: dict, note: str = ""):
        spec = {}
        for sel, d in dict(drives).items():
            sel = str(sel).strip()
            if not sel:
                raise ValueError("приводы: пустой селектор")
            d = dict(d or {})
            flat = {k: v for k, v in d.items() if not isinstance(v, dict)}
            per = {k: v for k, v in d.items() if isinstance(v, dict)}
            bad = sorted(set(per) - set(PARAMS))
            if bad:
                raise ValueError(f"привод {sel}: параметры {bad} не управляются; есть {list(PARAMS)}")
            spec[sel] = {"*": _fields(flat, sel) if flat else None,
                         "params": {p: _fields(v, f"{sel}.{p}") for p, v in per.items()}}
        object.__setattr__(self, "_spec", spec)
        object.__setattr__(self, "note", str(note))

    def __setattr__(self, k, v):
        raise AttributeError("Drives неизменяемы — создайте новые (Drives({...}))")

    @property
    def drives(self) -> dict:
        """Записи как заданы (копия): {селектор: поля | {параметр: поля}}."""
        out = {}
        for sel, s in self._spec.items():
            d = dict(s["*"] or {})
            d.update({p: dict(v) for p, v in s["params"].items()})
            out[sel] = d
        return out

    def _key(self):
        return ("Drives", repr(sorted((k, repr(v)) for k, v in self.drives.items())))

    def __eq__(self, other):
        return isinstance(other, Drives) and self._key() == other._key()

    def __hash__(self):
        return hash(self._key())

    def __repr__(self):
        return f"Drives({len(self._spec)} селекторов: {', '.join(self._spec) or '—'})"

    # ---- правдоподобные
    @classmethod
    def default(cls) -> "Drives":
        """Правдоподобные приводы — ДОПУЩЕНИЯ (паспортов источников питания пока нет), из control/state
        DRIVE_PROFILE_DEFAULTS (corr → kicker): корректоры slew 1 рад/с, τ 0,2 мс; квадруполи 0,05 1/м²/с, τ 0,1 с;
        секступоли 0,5 1/м³/с, τ 50 мс; октуполи 2 1/м⁴/с, τ 20 мс. Прочие параметры (DQ, ВЧ, зазоры) — без
        привода (мгновенно)."""
        from control.state import DRIVE_PROFILE_DEFAULTS
        d = {_KIND_OF_PROFILE.get(t, t): dict(v) for t, v in DRIVE_PROFILE_DEFAULTS.items()}
        return cls(d, note="ДОПУЩЕНИЯ: control/state.DRIVE_PROFILE_DEFAULTS — до паспортов источников питания")

    # ---- файл
    def to_dict(self) -> dict:
        conv = lambda f: {k: _json_num(v) for k, v in f.items()}
        out = {}
        for sel, s in self._spec.items():
            d = conv(s["*"] or {})
            d.update({p: conv(v) for p, v in s["params"].items()})
            out[sel] = d
        return {"format": DRIVES_FORMAT, "note": self.note, "drives": out}

    @classmethod
    def from_dict(cls, d: dict) -> "Drives":
        if not str(d.get("format", "")).startswith("synchrotronsim.drives/"):
            raise ValueError("не приводы SynchrotronSim (format synchrotronsim.drives/…)")
        num = lambda v: float(v) if isinstance(v, str) else v
        dr = {sel: {k: ({kk: num(vv) for kk, vv in v.items()} if isinstance(v, dict) else num(v))
                    for k, v in spec.items()} for sel, spec in d["drives"].items()}
        return cls(dr, d.get("note", ""))

    def save(self, path: str) -> str:
        """JSON (format synchrotronsim.drives/1; ∞ — строкой "inf"). Возврат пути."""
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with io.open(path, "w", encoding="utf-8") as f:
            json.dump(self.to_dict(), f, ensure_ascii=False, indent=1)
        return path

    @classmethod
    def load(cls, path: str) -> "Drives":
        with io.open(os.fspath(path), encoding="utf-8") as f:
            return cls.from_dict(json.load(f))

    # ---- разрешение на решётке
    def _pick(self, param: str, addr: str, dev: str, kind: str, names: Sequence[str] = ()):
        """(селектор, поля) для параметра элемента по уровням или (None, None)."""
        T = self._spec

        def cover(sel):
            s = T[sel]
            if param in s["params"]:
                return s["params"][param]
            return s["*"]

        for sel in (addr, dev):
            if sel in T and cover(sel) is not None:
                return sel, cover(sel)
        pats = [p for p in T if p != "*" and any(ch in p for ch in "*?[") and cover(p) is not None
                and any(fnmatch.fnmatchcase(n, p) for n in (addr, dev, *names) if n)]
        if pats:
            p = sorted(pats, key=len)[-1]
            return p, cover(p)
        for sel in (kind, "*"):
            if sel in T and cover(sel) is not None:
                return sel, cover(sel)
        return None, None

    def resolve(self, lattice) -> Dict[str, dict]:
        """Приводы каждого управляемого параметра собранной решётки установки (Facility.build()): {адрес параметра:
        {slew, lag_tau, lo, hi, res, selector}} — только параметры, которым нашёлся привод (остальные мгновенны).
        Магниты — по Lattice.addresses (вид dq — изгиб с градиентом; полюса ондуляторов — не магниты-ручки),
        резонаторы — по описи lattice.cavities (rf.<имя>.volt|phase), ондуляторы — lattice.undulators
        (undulator.<имя>.gap), вставки DeviceType с изгибами — lattice.devices (<экземпляр>.field). Адрес-селектор, которого нет, — ValueError; селектор, не задевший ничего, —
        предупреждение."""
        A = lattice.addresses()
        und_names = {u["name"] for u in getattr(lattice, "undulators", []) or []}
        items = []                                         # (префикс адреса параметра, адрес, тип, вид, имена)
        for k, e in enumerate(lattice.elements):
            if e.group and e.group in und_names:
                continue
            kind = "dq" if (e.kind == "dipole" and e.k1) else e.kind
            if kind in DRIVEN and kind not in ("cavity", "undulator"):
                items.append((A[k], A[k], e.dev, kind, ()))
        for c in getattr(lattice, "cavities", []) or []:
            items.append((f"rf.{c['name']}", c["name"], str(c.get("type") or ""), "cavity", ()))
        for u in getattr(lattice, "undulators", []) or []:
            items.append((f"undulator.{u['name']}", u["name"], str(u.get("type") or ""), "undulator", ()))
        bent = {getattr(e, "_device", None) for e in lattice.elements if e.kind == "dipole"} - {None}
        for d in getattr(lattice, "devices", []) or []:
            if d["name"] in bent:                          # ручка поля — только у вставок с изгибами (как у доски)
                items.append((d["name"], d["name"], str(d.get("type") or ""), "device", ()))
        known = {a for _, a, _, _, _ in items} | set(A)
        for sel in self._spec:
            if "." in sel and not any(ch in sel for ch in "*?[") and sel not in known:
                raise ValueError(f"приводы: адреса {sel!r} в решётке {lattice.name} нет (пример: SP05.QF1A)")
        out, used = {}, set()
        for pre, addr, dev, kind, names in items:
            for p in DRIVEN[kind]:
                sel, f = self._pick(p, addr, dev, kind, names)
                if sel is None:
                    continue
                used.add(sel)
                d = dict(_DEFAULTS)
                d.update(f)
                d["selector"] = sel
                out[f"{pre}.{p}"] = d
        left = [s for s in self._spec if s not in used]
        if left:
            import warnings
            warnings.warn(f"приводы: селекторы {left} не задели ни одного управляемого параметра решётки "
                          f"{lattice.name}", stacklevel=2)
        return out


# ================================================================================================ интегратор
class DriveState:
    """Состояние приводов набора параметров: ref — опорное значение источника (после ограничения скорости), out —
    поле (после запаздывания). Массивы (P,); copy() — для ветвления."""
    __slots__ = ("ref", "out")

    def __init__(self, ref, out):
        self.ref = np.array(ref, float).reshape(-1)
        self.out = np.array(out, float).reshape(-1)
        if self.ref.shape != self.out.shape:
            raise ValueError("DriveState: ref и out — одной длины")

    def copy(self) -> "DriveState":
        return DriveState(self.ref, self.out)

    def __repr__(self):
        return f"DriveState({len(self.ref)} параметров)"


class DriveBank:
    """Векторный интегратор приводов P параметров (модель — шапка модуля). Строится из resolve: DriveBank.of(table,
    names) или явно DriveBank(names, slew, lag_tau, lo, hi, res). advance(state, command, steps, dt) → (поле на
    каждом шаге (steps, P), новое состояние): строка k — поле на шаге k (k = 0 — значение в начале, до сдвига);
    command — уставка (P,) на весь интервал или (steps, P) по шагам."""

    def __init__(self, names: Sequence[str], slew=None, lag_tau=None, lo=None, hi=None, res=None):
        self.names = [str(n) for n in names]
        P = len(self.names)
        arr = lambda v, d: np.full(P, d, float) if v is None else np.broadcast_to(np.asarray(v, float), (P,)).copy()
        self.slew, self.lag_tau = arr(slew, math.inf), arr(lag_tau, 0.0)
        self.lo, self.hi, self.res = arr(lo, -math.inf), arr(hi, math.inf), arr(res, 0.0)
        if np.any(~(self.slew > 0)) or np.any(self.lag_tau < 0) or np.any(self.res < 0) or np.any(~(self.lo < self.hi)):
            raise ValueError("DriveBank: slew > 0, lag_tau ≥ 0, res ≥ 0, lo < hi")

    @classmethod
    def of(cls, table: Dict[str, dict], names: Optional[Sequence[str]] = None) -> "DriveBank":
        """Из Drives.resolve(…): names — адреса параметров (None — все из table); параметр без привода в table —
        мгновенный (slew ∞, без лага и пределов)."""
        names = list(table) if names is None else list(names)
        g = lambda k: [table.get(n, _DEFAULTS)[k] for n in names]
        return cls(names, g("slew"), g("lag_tau"), g("lo"), g("hi"), g("res"))

    def __len__(self):
        return len(self.names)

    def command(self, setpoint) -> np.ndarray:
        """Уставка → команда источника: клип в [lo, hi], квант res (ЦАП), снова в [lo, hi]."""
        c = np.clip(np.asarray(setpoint, float), self.lo, self.hi)
        q = self.res > 0
        if np.any(q):
            r = np.where(q, self.res, 1.0)
            c = np.where(q, np.round(c / r) * r, c)
            c = np.clip(c, self.lo, self.hi)
        return c

    def rest(self, values) -> DriveState:
        """Приводы в покое: поле = опорное = values (текущее значение параметров)."""
        v = np.broadcast_to(np.asarray(values, float), (len(self),))
        return DriveState(v, v)

    def advance(self, state: DriveState, command, steps: int, dt: float):
        """Привод за steps шагов по dt секунд (на обороте dt = T0). Возврат (values (steps, P), новое состояние):
        values[k] — поле на шаге k (values[0] = state.out), состояние — после steps шагов (поле на следующем)."""
        steps, dt = int(steps), float(dt)
        P = len(self)
        if steps < 0 or not dt > 0:
            raise ValueError("DriveBank.advance: steps ≥ 0, dt > 0")
        cmd = np.asarray(command, float)
        per_step = cmd.ndim == 2
        if per_step and cmd.shape != (steps, P) or not per_step and cmd.shape not in ((P,), ()):
            raise ValueError(f"DriveBank.advance: уставка — ({P},) или ({steps}, {P}), а не {cmd.shape}")
        C = self.command(cmd if per_step else np.broadcast_to(cmd, (P,)))
        lag = self.lag_tau > 0
        tau = np.where(lag, self.lag_tau, 1.0)
        fin = np.isfinite(self.slew)
        sl = np.where(fin, self.slew, 1.0)
        r, y = state.ref.copy(), state.out.copy()
        vals = np.empty((steps, P))
        for k in range(steps):
            vals[k] = y
            c = C[k] if per_step else C
            d = c - r
            need = np.where(fin, np.abs(d) / sl, 0.0)      # время, за которое опорное дойдёт до команды
            arrived = need <= dt
            t1 = np.where(arrived, need, dt)               # участок движения опорного (дальше — стоит на c)
            rho = np.where(fin & (t1 > 0), np.sign(d) * sl, 0.0)
            r1 = np.where(arrived, c, r + rho * dt)
            e1 = np.exp(-t1 / tau)
            y_mid = (r + rho * t1) + (y - r) * e1 + rho * tau * np.expm1(-t1 / tau)   # τ·y′ = r − y, r линейно
            y_lag = np.where(arrived & (t1 < dt), c + (y_mid - c) * np.exp(-(dt - t1) / tau), y_mid)
            y = np.where(lag, y_lag, r1)
            r = r1
        return vals, DriveState(r, y)
