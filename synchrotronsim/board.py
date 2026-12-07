# -*- coding: utf-8 -*-
"""Доска (Board) — состояние машины и пучка СЕЙЧАС (docs/SIMULATOR_ARCHITECTURE.md, п. 2–3, 6–7; этап В).

    from synchrotronsim import lattice as lt
    from synchrotronsim import waveforms as wf
    board = lt.Board(facility)                                  # время 0, все параметры — проектные
    board.request("SP05.QF1A.k1", 2.40)                         # величина — с первого оборота следующей серии
    board.request("SP05.QF1A.k1", rate=0.01, to=2.45)           # производная: к 2,45 со скоростью 0,01 1/м²/с
    board.request("SP05.QF1A.k1", delta=1e-3)                   # прибавить к уставке (контур обратной связи)
    board.request(["SP01.CH.hkick", "SP02.CH.hkick"], delta=[1e-6, -2e-6])   # пакетом по списку адресов
    board.disturb("SP05.QF1A.dpitch", wf.tone(1e-6, 30.0), name="vibration")  # колебание (до release)
    board.disturb("SP05.QF1A.k1", wf.band_noise(1e-5, 1, 1000, 1e-4, 60.0, seed=7), name="ps")   # шум
    board.release("SP05.QF1A.k1", "ps")                         # снять возмущение
    board.compute("bpm", "averages", "losses", "beam", "tbt:SP05.BPM.1")  # что считать в серии
    beam, board = sim.run(board, beam, turns=1000)              # симулятор: серия → результаты на доску
    board.bpm["x"], board.averages["sx"], board.losses["lost"], board.beam_end["std"]
    board.value("SP05.QF1A.k1"), board.setpoint("SP05.QF1A.k1"), board.rate("SP05.QF1A.k1")
    board.screen_map("SCR_U05")                                 # тепловая карта экрана по запросу
    other = board.copy()                                        # ветвление — явная копия

ВРЕМЯ: turn — номер оборота (с начала опыта), t = turn·T0, T0 = C/(β0·c) — период оборота опорной частицы
установки (C — периметр собранной решётки). chunk — сколько серий посчитано.

ПАРАМЕТРЫ (адреса). Элемент — «<адрес элемента>.<параметр>» (адреса Lattice.addresses собранной решётки установки:
SP05.QF1A, SP05.BPM.3, QF1A[12]):
  quad      k1 (1/м²)                    dq      k1, fse        dipole  fse (отн. ошибка поля изгиба ΔB/B)
  sext      k2 (1/м³)                    oct     k3 (1/м⁴)      kicker  hkick, vkick (рад, угол сверх проекта
                                                                        решётки складывается с ним)
  у всех элементов (и датчиков) — положение dx, dy, dz (м), dyaw, dpitch, droll (рад) в номинальной рамке
  элемента, ОТ НОМИНАЛА: неточности установки (Errors) — сверху, в ядре (значение доски их не включает).
ВЧ: rf.volt (МВ), rf.phase (°) — общий ВЧ кольца; rf.<имя резонатора>.volt|phase — свои параметры резонатора
(первая уставка делает резонатор-долю «своим»: общий rf.* его больше не двигает). Ондулятор: undulator.<имя>.gap (мм).
Устройство DeviceType с изгибами: <экземпляр>.field — множитель поля всех его изгибов (1 — как собрано), тем же
способом, что зазор ондулятора (BSCALE): поле и углы граней ×field — грани неподвижны в пространстве, траектория
пересекает их под углом ∝ полю, поэтому собственная вертикальная фокусировка ондулятора ∝ field² (как в природе).
Магниты не двигаются, ось за устройством та же (суммарный угол устройства — ноль); внутри полюса опорная дуга идёт
за полем. Ондулятор-вставка: field = GapLaw.scale(зазор) — тот же расчёт, что у UndulatorType (бит в бит). fse —
другое: ошибка поля ОДНОГО изгиба при неподвижной опорной дуге (малые ошибки, основные диполи: FSE elegant).
Проектное значение (design) — из решётки (k1, k2, k3, hkick, vkick), манифеста ондуляторов (зазор; не задан —
опорный зазор типа), нули у положений и fse; у ВЧ — из кольца модели (синхронная фаза зависит от модели расчёта:
доска узнаёт их при первой серии симулятора, до неё design ВЧ — None).

КАК МЕНЯЮТСЯ (одно правило для любого параметра: k1, field, dpitch, gap, rf.volt…):
  УСТАВКА — одна на параметр, request(адрес | список адресов, …), ровно одно из:
      value=V    — величина: число или сигнал (waveforms.Wave, функция f(t) по массиву модельного времени, отклик
                   SupplyModel); заменяет уставку целиком;
      delta=d    — прибавить к уставке (у рампы и сигнала — сдвиг на d);
      rate=r     — производная, ед/с: рампа от текущего значения уставки; с to=V — к V со скоростью |r| и стоп на V,
                   без to — открытая (r со знаком); rate=0 — стоп: держать текущее значение;
  ВОЗМУЩЕНИЯ — именованные слоты disturb(адрес | список, сигнал, name): число или сигнал (колебание — waveforms.tone,
      шум — waveforms.band_noise/psd_noise/ar1_noise, любая f(t)); складываются; живут, пока не сняты (release);
  значение на обороте k серии = уставка(t_k) + Σ возмущений(t_k), t_k = (turn + k)·T0 — модельное время (поэтому
      разрезка на серии ответ не меняет). Скорость изменений симулятор НЕ ограничивает: как источник доводит поле —
      модель внешних систем (актёр; готовая — SupplyModel), её отклик — сигнал уставки.
Все параметры меняются ВНУТРИ серии, оборот за оборотом (расписание ядра): k1, k2, k3, hkick, vkick, rf.*, положения
dx…droll, fse, зазоры ондуляторов, множители поля вставок <экземпляр>.field.

РЕЗУЛЬТАТЫ — только последней серии и только выбранные (compute ∪ нужды подключённых ящиков): bpm (показания
датчиков: центр пучка за серию в СОБСТВЕННОЙ рамке датчика — строка ядра у сдвинутого датчика уже в его рамке; sum —
сколько частиц в среднем за оборот прошло датчик, «сумма сигнала»), averages (средние x, y, σx, σy, cov_xy на выходе
каждого элемента и в плоскости старта, по живым частицам и оборотам серии), losses (alive — частиц на строке в
среднем за оборот, lost — потери серии по элементам), beam (сводка пучка в начале и в конце серии), tbt:<адреса>
(центры по оборотам выбранных строк), disturb (значения возмущений на последнем обороте серии: {адрес: {имя:
значение}}). Экран — screen_map(имя) по запросу (по состоянию установки на доске). Истории доска не хранит:
следующая серия перезаписывает результаты — память не растёт."""
from __future__ import annotations

import fnmatch
import math
from typing import Dict, Iterable, List, Optional

import numpy as np

C_LIGHT = 299792458.0
POSE = ("dx", "dy", "dz", "dyaw", "dpitch", "droll")
# параметры элемента по виду ядра (у прочих видов — только положение)
ELEMENT_PARAMS = {"quad": ("k1",) + POSE, "dq": ("k1", "fse") + POSE, "dipole": ("fse",) + POSE,
                  "sext": ("k2",) + POSE, "oct": ("k3",) + POSE, "kicker": ("hkick", "vkick") + POSE}
# канал ядра и способ: add — приращение к значению на начало серии по оборотам (DK…), kick — угол сверх проекта по
# оборотам (KICK/VKICK), step — ступенькой на серию транзитной командой (DX…, FSE: значение = неточность + доска)
CHANNEL = {"k1": ("DK", "add"), "k2": ("DK2", "add"), "k3": ("DK3", "add"), "hkick": ("KICK", "kick"),
           "vkick": ("VKICK", "kick"), "fse": ("FSE", "step"), "dx": ("DX", "step"), "dy": ("DY", "step"),
           "dz": ("DZ", "step"), "dyaw": ("DYAW", "step"), "dpitch": ("DPITCH", "step"), "droll": ("DROLL", "step")}
UNITS = {"k1": "1/м²", "k2": "1/м³", "k3": "1/м⁴", "hkick": "рад", "vkick": "рад", "fse": "", "dx": "м", "dy": "м",
         "dz": "м", "dyaw": "рад", "dpitch": "рад", "droll": "рад", "volt": "МВ", "phase": "°", "gap": "мм",
         "field": ""}
COMPUTE = ("bpm", "averages", "losses", "beam")              # + "tbt:<адрес>[,<адрес>…]"


# ================================================================================================ справочник
class Param:
    """Параметр доски: адрес, имя (k1, dx, volt, gap…), способ (add | kick | step | rf | cav | gap), команда ядра,
    цель (номер элемента ядра j, имя резонатора или ондулятора), проектное значение (None — ВЧ до первой серии),
    единицы, вид элемента."""
    __slots__ = ("addr", "name", "mode", "cmd", "target", "design", "unit", "kind")

    def __init__(self, addr, name, mode, cmd, target, design, unit, kind):
        self.addr, self.name, self.mode, self.cmd, self.target = addr, name, mode, cmd, target
        self.design, self.unit, self.kind = design, unit, kind

    def __repr__(self):
        return f"Param({self.addr!r}, {self.mode}, {self.cmd} {self.target}, design={self.design}, {self.unit})"


class Catalog:
    """Справочник установки для доски и симулятора (кэш у установки, Facility._cache): элементы ядра (адрес, вид),
    датчики, проектные значения, ондуляторы (имя → und_NN ядра, проектный зазор),
    резонаторы, период оборота T0. Разрешение адреса параметра — param(адрес) (кэш)."""

    def __init__(self, fac):
        from . import energy as en
        lat = fac.build()
        M = fac.machine()
        E = M.elements
        n = len(E)
        amap = lat.instance_addresses()
        A = lat.addresses()
        kidx = {a: k for k, a in enumerate(A)}
        unds = list(getattr(lat, "undulators", []) or [])
        und_set = {u["name"] for u in unds}
        self.n_mag = n
        self.addr_of: List[str] = []                       # j → адрес (первый экземпляр); строка n — "plane"
        self.kind_of: List[str] = []
        self.j_of: Dict[str, int] = {}
        self.elem_of: Dict[str, object] = {}
        self.dev_bends: Dict[str, List[int]] = {}           # экземпляр DeviceType → изгибы (ручка <экз>.field)
        self.dev_field = {str(d["name"]): float(d.get("field", 1.0))   # начальный множитель (проект ручки)
                          for d in getattr(lat, "devices", []) or []}
        first_pole: Dict[str, int] = {}
        for j in range(n):
            iids = [str(i) for i in M.instances.instance_id[E.members(j)]]
            addrs = [amap[i] for i in iids if i in amap]
            self.addr_of.append(addrs[0] if addrs else f"#{j}")
            self.kind_of.append(str(E.kind[j]))
            els = [lat.elements[kidx[a]] for a in addrs if a in kidx]
            g = els[0].group if els else ""
            if g and g in und_set:                         # полюса ондулятора — ручка зазора устройства
                first_pole.setdefault(g, j)
                continue
            for a, e in zip(addrs, els):
                self.j_of[a] = j
                self.elem_of[a] = e
            inst = getattr(els[0], "_device", None) if els else None
            if inst is not None and self.kind_of[j] in ("dipole", "dq"):
                self.dev_bends.setdefault(inst, []).append(j)
        self.addr_of.append("plane")
        self.monitors = [j for j, k in enumerate(self.kind_of) if k == "monitor"]
        order = sorted(first_pole, key=first_pole.get)     # und_NN ядра — порядок прогонов полюсов вдоль кольца
        self.und_gid = {nm: f"und_{k + 1:02d}" for k, nm in enumerate(order)}
        types = fac.undulators.types if fac.undulators is not None else {}
        self.und_gap = {}
        for u in unds:
            g = u.get("gap")
            if g is None:
                g = getattr(types.get(u.get("type")), "gap_ref", None)
            self.und_gap[u["name"]] = None if g is None else float(g)
        real = fac.rf_mode["kind"] == "sine"                # у идеальных резонаторов настраивать нечего
        self.cavities = [str(c["name"]) for c in (getattr(lat, "cavities", []) or [])] if real else []
        self.has_rf = bool(lat.rf) and real
        self.C = float(lat.length)
        self.beta0 = float(en.beta(lat.energy_mev, lat.particle))
        self.T0 = self.C / (self.beta0 * C_LIGHT)
        self.name = fac.name
        self._params: Dict[str, Param] = {}

    def param(self, addr: str) -> Param:
        p = self._params.get(addr)
        if p is None:
            p = self._params[addr] = self._resolve(str(addr).strip())
        return p

    def _resolve(self, s: str) -> Param:
        if s.startswith("rf."):
            rest = s[3:]
            if rest in ("volt", "phase"):
                if not self.has_rf:
                    raise ValueError(f"доска: {s} — у установки {self.name} нет общего ВЧ (резонаторов-долей)")
                return Param(s, rest, "rf", "RF_" + rest.upper(), None, None, UNITS[rest], "rf")
            name, _, p = rest.rpartition(".")
            if p in ("volt", "phase") and name in self.cavities:
                return Param(s, p, "cav", "CAV_" + p.upper(), name, None, UNITS[p], "cavity")
            raise ValueError(f"доска: {s!r} — ВЧ: rf.volt, rf.phase или rf.<резонатор>.volt|phase (резонаторы: "
                             f"{', '.join(self.cavities) or 'нет'})")
        if s.startswith("undulator."):
            name, _, p = s[len("undulator."):].rpartition(".")
            if p == "gap" and name in self.und_gid:
                return Param(s, "gap", "gap", "BSCALE", name, self.und_gap[name], UNITS["gap"], "undulator")
            raise ValueError(f"доска: {s!r} — ондулятор: undulator.<имя>.gap (ондуляторы: "
                             f"{', '.join(self.und_gid) or 'нет'})")
        obj, _, p = s.rpartition(".")
        if p == "field" and obj in self.dev_bends:          # множитель поля изгибов устройства (BSCALE)
            return Param(s, "field", "dfield", "BSCALE", tuple(self.dev_bends[obj]), self.dev_field.get(obj, 1.0),
                         UNITS["field"], "device")
        j = self.j_of.get(obj)
        if j is None:
            raise ValueError(f"доска: {s!r} — нет элемента {obj!r} (адрес параметра — «<адрес элемента>.<параметр>»: "
                             f"SP05.QF1A.k1, SP05.BPM.3.dx; ВЧ — rf.volt, rf.<резонатор>.phase; ондулятор — "
                             f"undulator.U05.gap)")
        kind = self.kind_of[j]
        allowed = ELEMENT_PARAMS.get(kind, POSE)
        if p not in allowed:
            raise ValueError(f"доска: {s!r} — у элемента {obj} (вид {kind}) параметры {', '.join(allowed)}")
        e = self.elem_of[obj]
        design = {"k1": e.k1, "k2": e.k2, "k3": e.k3, "hkick": e.hkick, "vkick": e.vkick}.get(p, 0.0)
        cmd, mode = CHANNEL[p]
        return Param(s, p, mode, cmd, j, float(design), UNITS[p], kind)

    def parameters(self, pattern: Optional[str] = None) -> List[str]:
        """Все адреса параметров (pattern — шаблон fnmatch: "SP05.*", "*.k1", "rf.*")."""
        out = []
        for a, j in self.j_of.items():
            out += [f"{a}.{p}" for p in ELEMENT_PARAMS.get(self.kind_of[j], POSE)]
        if self.has_rf:
            out += ["rf.volt", "rf.phase"]
        out += [f"rf.{c}.{p}" for c in self.cavities for p in ("volt", "phase")]
        out += [f"undulator.{u}.gap" for u in self.und_gid]
        out += [f"{d}.field" for d in self.dev_bends]
        return out if pattern is None else [a for a in out if fnmatch.fnmatchcase(a, pattern)]

    def row(self, addr: str) -> int:
        """Строка ядра по адресу элемента (выход элемента j); "plane" — плоскость старта (строка n_mag)."""
        if addr == "plane":
            return self.n_mag
        j = self.j_of.get(addr)
        if j is None:
            raise ValueError(f"доска: строки {addr!r} нет (адрес элемента SP05.BPM.3 или plane)")
        return j


def catalog(facility) -> Catalog:
    """Справочник установки (кэш у неё: установка неизменна)."""
    facility.build()                                       # кэш установки — после сборки (сборка его обновляет)
    c = facility._cache.get("_board_catalog")
    if c is None:
        c = facility._cache["_board_catalog"] = Catalog(facility)
    return c


# ================================================================================================ доска
def _finite(v, who):
    x = float(v)
    if not math.isfinite(x):
        raise ValueError(f"доска: {who} — конечное число, а не {v!r}")
    return x


def _is_signal(v) -> bool:
    return callable(v)


def _signal_values(f, T, who):
    """Сигнал на моментах T (массив (turns,)): Wave — векторно (Wave.values), функция — f(T) (массив той же длины
    или число)."""
    from .waveforms import Wave
    arr = f.values(T) if isinstance(f, Wave) else np.asarray(f(T.copy()), float)
    if arr.ndim == 0:
        arr = np.full(len(T), float(arr))
    if arr.shape != T.shape:
        raise ValueError(f"доска: {who} — сигнал вернул форму {arr.shape}, нужно {T.shape} (значения по оборотам)")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"доска: {who} — сигнал дал не конечные значения")
    return arr


class Board:
    """Доска — см. шапку модуля. Board(facility); copy() — ветвление."""

    def __init__(self, facility):
        from .facility import Facility
        if not isinstance(facility, Facility):
            raise TypeError(f"Board(facility): установка lt.Facility, а не {type(facility).__name__}")
        self._fac = facility
        self._cat = catalog(facility)
        self.turn = 0
        self.chunk = 0
        # уставка: ("num", v) | ("ramp", начало, скорость со знаком, цель | None, t начала) | ("sig", f, сдвиг)
        self._set: Dict[str, tuple] = {}
        self._dist: Dict[str, Dict[str, object]] = {}      # адрес → {имя: число | сигнал}
        self._act: Dict[str, float] = {}                   # адрес → фактическое на последнем обороте серии
        self._rf_design: Dict[str, float] = {}             # проект ВЧ — от кольца модели (первая серия)
        self._compute: set = set()
        self._attached: Dict[str, frozenset] = {}          # нужды подключённых ящиков
        self.every = 1
        self.last: dict = {}                               # результаты последней серии
        self.context: dict = {}                            # модель, пучок, бэкенд последней серии (паспорт ящика)

    # ---- установка и время
    @property
    def facility(self):
        return self._fac

    @property
    def lattice(self):
        """Собранная решётка установки (Facility.build)."""
        return self._fac.build()

    @property
    def T0(self) -> float:
        """Период оборота опорной частицы, с: C/(β0·c)."""
        return self._cat.T0

    @property
    def t(self) -> float:
        """Модельное время, с: turn·T0."""
        return self.turn * self._cat.T0

    def copy(self) -> "Board":
        """Независимая копия (ветвление): та же установка, свои уставки, возмущения, время и результаты (сигналы —
        общие объекты: они безсостоятельны)."""
        import copy as _cp
        b = object.__new__(Board)
        b.__dict__.update(self.__dict__)
        b._set = dict(self._set)
        b._dist = {a: dict(d) for a, d in self._dist.items()}
        b._act, b._rf_design = dict(self._act), dict(self._rf_design)
        b._compute, b._attached = set(self._compute), dict(self._attached)
        b.last = _cp.deepcopy(self.last)
        b.context = _cp.deepcopy(self.context)
        return b

    def __repr__(self):
        ramps = sum(1 for v in self._set.values() if v[0] == "ramp")
        return (f"Board({self._cat.name!r}: оборот {self.turn}, t = {self.t:.6g} с, серий {self.chunk}; уставок "
                f"{len(self._set)} (рамп {ramps}), возмущений {sum(len(d) for d in self._dist.values())}; считать: "
                f"{', '.join(sorted(self.needs)) or '—'})")

    # ---- параметры
    def param(self, addr: str) -> Param:
        """Описание параметра по адресу (ValueError — нет такого)."""
        return self._cat.param(addr)

    def parameters(self, pattern: Optional[str] = None) -> List[str]:
        """Адреса всех параметров установки (pattern — шаблон: "SP05.*", "*.k1", "undulator.*")."""
        return self._cat.parameters(pattern)

    def design(self, addr: str) -> Optional[float]:
        """Проектное значение (ВЧ — после первой серии симулятора; до неё None)."""
        p = self._cat.param(addr)
        return p.design if p.design is not None else self._rf_design.get(p.addr)

    def _sp_values(self, a: str, T):
        """Уставка параметра a на моментах T (число — если постоянна, иначе массив); None — проекта ВЧ ещё нет и
        уставки нет."""
        sp = self._set.get(a)
        if sp is None:
            return self.design(a)
        if sp[0] == "num":
            return sp[1]
        if sp[0] == "ramp":
            v0, r, to, tb = sp[1:]
            v = v0 + r * (np.asarray(T, float) - tb)
            if to is not None:
                v = np.minimum(v, to) if r > 0 else np.maximum(v, to)
            return v
        f, off = sp[1], sp[2]
        T = np.atleast_1d(np.asarray(T, float))
        v = _signal_values(f, T, f"уставка {a}")
        return v + off if off else v

    def setpoint(self, addr: str) -> Optional[float]:
        """Уставка СЕЙЧАС (в момент board.t): число. None — проект ВЧ ещё не известен и уставки нет."""
        p = self._cat.param(addr)
        v = self._sp_values(p.addr, np.array([self.t]))
        return None if v is None else float(np.ravel(v)[0])

    def rate(self, addr: str) -> Optional[float]:
        """Производная уставки сейчас, ед/с: у рампы — её скорость (0 — дошла до цели), у числа — 0, у сигнала —
        None (сигнал задаёт себя сам)."""
        p = self._cat.param(addr)
        sp = self._set.get(p.addr)
        if sp is None or sp[0] == "num":
            return 0.0
        if sp[0] == "sig":
            return None
        v0, r, to, tb = sp[1:]
        if to is not None and (v0 + r * (self.t - tb) - to) * r >= 0.0:
            return 0.0
        return r

    def value(self, addr: str) -> Optional[float]:
        """Фактическое значение на последнем обороте последней серии (то, что видел пучок); до первой серии —
        проектное."""
        p = self._cat.param(addr)
        return self._act.get(p.addr, self.design(p.addr))

    def disturbances(self, addr: str) -> Dict[str, object]:
        """Возмущения параметра: {имя: число | сигнал} (копия)."""
        p = self._cat.param(addr)
        return dict(self._dist.get(p.addr, {}))

    def _addrs(self, addr):
        """Адрес или список адресов → (список адресов параметров, был ли список)."""
        if isinstance(addr, str):
            return [self._cat.param(addr).addr], False
        out = [self._cat.param(a).addr for a in addr]
        if not out:
            raise ValueError("доска: пустой список адресов")
        return out, True

    @staticmethod
    def _spread(x, n, many, who):
        """Значение на каждый адрес: одно (число, сигнал) — всем; последовательность — по адресам."""
        if not many or x is None or np.ndim(x) == 0 or _is_signal(x):
            return [x] * n
        xs = list(x)
        if len(xs) != n:
            raise ValueError(f"доска: {who} — одно значение или {n} (по адресам), а не {len(xs)}")
        return xs

    def request(self, addr, value=None, delta=None, rate=None, to=None) -> "Board":
        """Уставка параметра (адрес или список адресов) — ровно одно из value (число | сигнал), delta (прибавить),
        rate (производная, ед/с; to — цель, тогда скорость |rate| к ней; rate=0 — стоп на текущем). Значения для
        списка — одно на всех или по адресам. Действует с первого оборота следующей серии и до новой уставки."""
        given = [k for k, v in (("value", value), ("delta", delta), ("rate", rate)) if v is not None]
        if len(given) != 1:
            raise ValueError("Board.request: задайте ровно одно — value (величина или сигнал), delta (приращение) или "
                             "rate (производная, to — цель)")
        if to is not None and rate is None:
            raise ValueError("Board.request: to (цель) — только вместе с rate")
        addrs, many = self._addrs(addr)
        n = len(addrs)
        V = self._spread(value, n, many, "value")
        D = self._spread(delta, n, many, "delta")
        R = self._spread(rate, n, many, "rate")
        G = self._spread(to, n, many, "to")
        new = {}
        for a, v, d, r, g in zip(addrs, V, D, R, G):
            if v is not None:
                new[a] = ("sig", v, 0.0) if _is_signal(v) else ("num", _finite(v, f"{a} value"))
                continue
            if d is not None:
                d = _finite(d, f"{a} delta")
                sp = self._set.get(a)
                if sp is None:
                    base = self._now(a)
                    new[a] = ("num", base + d)
                elif sp[0] == "num":
                    new[a] = ("num", sp[1] + d)
                elif sp[0] == "ramp":
                    v0, rr, tg, tb = sp[1:]
                    new[a] = ("ramp", v0 + d, rr, None if tg is None else tg + d, tb)
                else:
                    new[a] = ("sig", sp[1], sp[2] + d)
                continue
            r = _finite(r, f"{a} rate")
            now = self._now(a)
            if g is not None:
                g = _finite(g, f"{a} to")
                if r == 0.0 or g == now:
                    new[a] = ("num", now if r == 0.0 else g)
                else:
                    new[a] = ("ramp", now, math.copysign(abs(r), g - now), g, self.t)
            else:
                new[a] = ("num", now) if r == 0.0 else ("ramp", now, r, None, self.t)
        self._set.update(new)
        return self

    def _now(self, a: str) -> float:
        v = self.setpoint(a)
        if v is None:
            raise ValueError(f"доска: {a} — проектное значение ВЧ ещё не известно (симулятор узнаёт его из кольца "
                             f"модели при первой серии); задайте value")
        return v

    def disturb(self, addr, signal, name: str = "disturbance") -> "Board":
        """Возмущение name параметра (адрес или список): число или сигнал (Wave, f(t)); для списка — одно на всех
        или по адресам. Складывается с уставкой и другими возмущениями с первого оборота следующей серии и
        действует, пока не снято (release)."""
        addrs, many = self._addrs(addr)
        S = self._spread(signal, len(addrs), many, "сигнал")
        for a, sg in zip(addrs, S):
            if sg is None:
                raise ValueError(f"Board.disturb: {a} — число или сигнал, а не None (снять — release)")
            val = sg if _is_signal(sg) else _finite(sg, f"{a} возмущение")
            self._dist.setdefault(a, {})[str(name)] = val
        return self

    def release(self, addr, name: Optional[str] = None) -> "Board":
        """Снять возмущение name (None — все) у параметра (адрес или список). Уставку не трогает."""
        addrs, _ = self._addrs(addr)
        for a in addrs:
            d = self._dist.get(a)
            if d is None:
                continue
            if name is None:
                d.clear()
            else:
                d.pop(str(name), None)
            if not d:
                self._dist.pop(a, None)
        return self

    # ---- что считать
    def compute(self, *items: str, every: Optional[int] = None, replace: bool = False) -> "Board":
        """Что считать в сериях (кроме нужд подключённых ящиков): "bpm", "averages", "losses", "beam",
        "tbt:<адрес>[,<адрес>…]" (строки — адреса элементов или plane). every — копить каждый every-й оборот
        ((turn + k) mod every = 0). replace=True — заменить набор."""
        bad = [x for x in items if not (x in COMPUTE or (isinstance(x, str) and x.startswith("tbt:")))]
        if bad:
            raise ValueError(f"Board.compute: {bad} — допустимы {', '.join(COMPUTE)}, tbt:<адрес>[,<адрес>…]")
        for x in items:
            if x.startswith("tbt:"):
                for a in x[4:].split(","):
                    self._cat.row(a.strip())
        if replace:
            self._compute = set(items)
        else:
            self._compute |= set(items)
        if every is not None:
            if int(every) < 1:
                raise ValueError("Board.compute: every ≥ 1")
            self.every = int(every)
        return self

    @property
    def needs(self) -> set:
        """Что считать в следующей серии: compute ∪ нужды подключённых ящиков."""
        out = set(self._compute)
        for s in self._attached.values():
            out |= set(s)
        return out

    def _attach(self, token: str, items: Iterable[str]) -> None:
        items = frozenset(items)
        for x in items:
            if not (x in COMPUTE or x.startswith("tbt:")):
                raise ValueError(f"доска: нужда {x!r} неизвестна")
            if x.startswith("tbt:"):
                for a in x[4:].split(","):
                    self._cat.row(a.strip())
        self._attached[str(token)] = items

    # ---- результаты последней серии
    @property
    def bpm(self) -> Optional[dict]:
        """Показания датчиков: {address, x, y (м, в рамке датчика), sum (частиц за оборот)} или None."""
        return self.last.get("bpm")

    @property
    def averages(self) -> Optional[dict]:
        """Средние по строкам: {address, s, x, y, sx, sy, cxy} или None."""
        return self.last.get("averages")

    @property
    def losses(self) -> Optional[dict]:
        """Потери: {address, s, alive (частиц на строке за оборот), lost (потери серии по элементам ядра + плоскость),
        n_lost} или None."""
        return self.last.get("losses")

    @property
    def beam_start(self) -> Optional[dict]:
        """Сводка пучка в начале серии: {n, n_alive, mean (6), std (6)} или None."""
        return self.last.get("beam_start")

    @property
    def beam_end(self) -> Optional[dict]:
        """Сводка пучка в конце серии."""
        return self.last.get("beam_end")

    @property
    def tbt(self) -> Optional[dict]:
        """Центры по оборотам: {address, x, y (оборот, строка), n} или None."""
        return self.last.get("tbt")

    # ---- экраны
    def screen_map(self, name: str, quantity: str = "power", mesh: int = 61, point=(0.0, 0.0)) -> dict:
        """Тепловая карта фотонного экрана установки по запросу (по состоянию на доске: зазоры ондуляторов — их
        фактические значения): quantity "power" (Вт/мм², быстрый режим) | "flux" (поток на E₁); mesh — сетка;
        point — точка спектра (мм). Возврат dict control.screens.compute_screen: heatmap, extent (мм), peak, total…
        Экрана нет / не посчитать — ValueError."""
        from types import SimpleNamespace
        from control.screens import compute_screen
        scr = self._fac.screens
        names = [s.name for s in scr] if scr is not None else []
        if name not in names:
            raise ValueError(f"доска: экрана {name!r} у установки нет (есть: {', '.join(names[:8]) or 'нет'}"
                             f"{'…' if len(names) > 8 else ''})")
        und = {gid: SimpleNamespace(gap_mm=float(self.value(f"undulator.{nm}.gap")))
               for nm, gid in self._cat.und_gid.items()}
        st = SimpleNamespace(observables={}, undulators=und)
        fr = compute_screen(name, {"res": int(mesh), "point": tuple(point), "quantity": quantity}, st,
                            self._fac.machine())
        if not isinstance(fr, dict) or fr.get("error") or fr.get("heatmap") is None:
            raise ValueError(f"экран {name}: {fr.get('error') if isinstance(fr, dict) else 'нет кадра'}")
        return fr

    # ---- план серии (симулятор) и запись результатов
    def _bind_rf(self, values: Dict[str, float]) -> None:
        """Проект ВЧ от кольца модели (первая серия): только то, чего ещё нет."""
        for a, v in values.items():
            self._rf_design.setdefault(a, float(v))

    def _plan(self, turns: int, extra=()):
        """План серии: значения параметров по оборотам. Возврат (plan, значения возмущений на последнем обороте):
        plan — {адрес: (значение на первом обороте, массив (turns,) | None — постоянно)}. Доску не меняет (запись —
        _commit после успешной серии)."""
        cat = self._cat
        turns = int(turns)
        keys = sorted(set(self._set) | set(self._dist) | set(self._act) | set(extra))
        T = (self.turn + np.arange(turns)) * cat.T0
        plan, dist_last = {}, {}
        for a in keys:
            v = self._sp_values(a, T)
            if v is None:
                raise ValueError(f"доска: {a} — проектное значение ВЧ ещё не известно (симулятор узнаёт его из кольца "
                                 f"модели: резонаторы установки, Model с ВЧ)")
            for nm, sg in self._dist.get(a, {}).items():
                w = _signal_values(sg, T, f"возмущение {a} [{nm}]") if _is_signal(sg) else sg
                v = v + w
                dist_last.setdefault(a, {})[nm] = float(np.ravel(w)[-1]) if np.ndim(w) else float(w)
            if np.ndim(v) == 0:
                plan[a] = (float(v), None)
            else:
                arr = np.ascontiguousarray(v, float)
                if not np.all(np.isfinite(arr)):
                    raise ValueError(f"доска: {a} — не конечные значения по оборотам")
                plan[a] = (float(arr[0]), None) if np.all(arr == arr[0]) else (float(arr[0]), arr)
        return plan, dist_last

    def _commit(self, plan, dist_last, turns: int, results: dict, context: dict) -> None:
        """После успешной серии: фактические значения (последний оборот), время, результаты; рампы, дошедшие до
        цели, становятся числом."""
        for a, (v0, arr) in plan.items():
            self._act[a] = float(arr[-1]) if arr is not None else v0
        self.turn += int(turns)
        for a, sp in list(self._set.items()):
            if sp[0] == "ramp" and sp[3] is not None and (sp[1] + sp[2] * (self.t - sp[4]) - sp[3]) * sp[2] >= 0.0:
                self._set[a] = ("num", sp[3])
        for a in [a for a, v in self._act.items()
                  if a not in self._set and a not in self._dist and v == self.design(a)]:
            self._act.pop(a)                                 # фактическое = проект, уставки нет — как нетронутый
        results = dict(results)
        results["disturb"] = dist_last
        self.last = results
        self.context = context
        self.chunk += 1
