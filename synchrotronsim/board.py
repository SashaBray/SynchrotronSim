# -*- coding: utf-8 -*-
"""Доска (Board) — состояние машины и пучка СЕЙЧАС (docs/SIMULATOR_ARCHITECTURE.md, п. 2–3, 6–7; этап В).

    from synchrotronsim import lattice as lt
    board = lt.Board(facility)                                  # время 0, все параметры — проектные
    board.request("SP05.QF1A.k1", 2.40, source="operator")      # уставка → привод доведёт оборот за оборотом
    board.request("SP05.QF1A.k1", delta=1e-3, source="orbit_fb")   # второй источник — свой слот, складываются
    board.disturb("SP05.QF1A.dx", 5e-6, source="vibration")     # возмущение — мимо привода, сразу
    board.disturb_waveform("SP05.SH1A.hkick", values, source="mains50")   # форма на следующую серию
    board.compute("bpm", "averages", "losses", "beam", "tbt:SP05.BPM.1")  # что считать в серии
    beam, board = sim.run(board, beam, turns=1000)              # симулятор: серия → результаты на доску
    board.bpm["x"], board.averages["sx"], board.losses["lost"], board.beam_end["std"]
    board.value("SP05.QF1A.k1"), board.setpoint("SP05.QF1A.k1"), board.sources("SP05.QF1A.k1")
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

КАК МЕНЯЮТСЯ (п. 3 архитектуры):
  уставки по источникам — request(адрес, value | delta, source): слот источника хранит его ВКЛАД относительно
      проекта (value=V — «один этот источник дал бы V», вклад V − design; delta=d — прибавить d к вкладу);
      уставка = design + Σ вкладов источников; она идёт через ПРИВОД установки (Facility.drives, DriveBank:
      скорость, запаздывание, пределы, квант ЦАП — состояние приводов хранит доска); параметр без привода —
      мгновенно (с первого оборота следующей серии);
  возмущения по источникам — disturb(адрес, value, source): постоянная добавка мимо привода (действует, пока не
      снята: release); disturb_waveform(адрес, values, source) — форма на СЛЕДУЮЩУЮ серию: массив по оборотам серии
      (короче серии — дальше держится последнее значение) или функция f(t) → массив (t — модельное время оборотов
      серии, с; так объект шума не зависит от длины серии); после серии форма снимается;
  фактическое значение на обороте = отклик привода(уставка) + Σ возмущений + Σ форм.
Каналы ядра по оборотам (поле меняется ВНУТРИ серии): k1, k2, k3, hkick, vkick, rf.*. СТУПЕНЬКОЙ НА СЕРИЮ
(значение на первом обороте серии — на всю серию; короткие серии — точнее): положения dx…droll, fse изгибов, зазоры
ондуляторов, множители поля вставок <экземпляр>.field — у ядра для них нет расписания (вторая очередь архитектуры,
п. 4); привод (скорость, запаздывание) у зазора и field идёт своим ходом, ядро берёт его значение в начале серии.

РЕЗУЛЬТАТЫ — только последней серии и только выбранные (compute ∪ нужды подключённых ящиков): bpm (показания
датчиков: центр пучка за серию в СОБСТВЕННОЙ рамке датчика — строка ядра у сдвинутого датчика уже в его рамке; sum —
сколько частиц в среднем за оборот прошло датчик, «сумма сигнала»), averages (средние x, y, σx, σy, cov_xy на выходе
каждого элемента и в плоскости старта, по живым частицам и оборотам серии), losses (alive — частиц на строке в
среднем за оборот, lost — потери серии по элементам), beam (сводка пучка в начале и в конце серии), tbt:<адреса>
(центры по оборотам выбранных строк). Экран — screen_map(имя) по запросу (по состоянию установки на доске).
Истории доска не хранит: следующая серия перезаписывает результаты, формы снимаются — память не растёт."""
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
SOURCE_KINDS = ("request", "disturb", "waveform")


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
    датчики, проектные значения, приводы (Drives.resolve), ондуляторы (имя → und_NN ядра, проектный зазор),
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
        self.drives = fac.drives.resolve(lat) if fac.drives is not None else {}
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
        self._req: Dict[str, Dict[str, tuple]] = {}        # адрес → {источник: ("abs"|"rel", число)}
        self._dist: Dict[str, Dict[str, float]] = {}       # адрес → {источник: добавка}
        self._wave: Dict[str, Dict[str, object]] = {}      # адрес → {источник: массив | f(t)} — на следующую серию
        self._drv: Dict[str, tuple] = {}                   # адрес → (опорное r, поле y) привода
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
        """Независимая копия (ветвление): та же установка, свои слоты, приводы, время и результаты."""
        import copy as _cp
        b = object.__new__(Board)
        b.__dict__.update(self.__dict__)
        b._req = {a: dict(s) for a, s in self._req.items()}
        b._dist = {a: dict(s) for a, s in self._dist.items()}
        b._wave = {a: {k: (np.array(v) if not callable(v) else v) for k, v in s.items()} for a, s in self._wave.items()}
        b._drv, b._act, b._rf_design = dict(self._drv), dict(self._act), dict(self._rf_design)
        b._compute, b._attached = set(self._compute), dict(self._attached)
        b.last = _cp.deepcopy(self.last)
        b.context = _cp.deepcopy(self.context)
        return b

    def __repr__(self):
        return (f"Board({self._cat.name!r}: оборот {self.turn}, t = {self.t:.6g} с, серий {self.chunk}; уставок "
                f"{len(self._req)}, возмущений {len(self._dist)}, приводов в движении "
                f"{sum(1 for a, (r, y) in self._drv.items() if r != y)}; считать: {', '.join(sorted(self.needs)) or '—'})")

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

    def setpoint(self, addr: str) -> Optional[float]:
        """Уставка = design + Σ вкладов источников (вход привода). None — проект ВЧ ещё не известен."""
        p = self._cat.param(addr)
        return self._setpoint(p.addr, self.design(p.addr))

    def _setpoint(self, a: str, D: Optional[float]) -> Optional[float]:
        """design + Σ вкладов; при абсолютных источниках — от первого из них (один источник value=V даёт ровно V,
        без округления V − design + design)."""
        slots = self._req.get(a, {})
        ab = [v for m, v in slots.values() if m == "abs"]
        rel = sum(v for m, v in slots.values() if m == "rel")
        if not ab:
            return None if D is None else (D + rel if rel else D)
        if len(ab) > 1 and D is None:                       # без проекта — только при одном абсолютном источнике
            return None
        rest = sum(v - D for v in ab[1:]) + rel
        return ab[0] + rest if rest else ab[0]

    def value(self, addr: str) -> Optional[float]:
        """Фактическое значение на последнем обороте последней серии (то, что видел пучок); до первой серии —
        проектное."""
        p = self._cat.param(addr)
        return self._act.get(p.addr, self.design(p.addr))

    def sources(self, addr: str) -> Dict[str, Dict[str, float]]:
        """Вклады источников: {"request": {источник: вклад относительно проекта}, "disturb": {источник: добавка},
        "waveform": {источник: значение формы на последнем обороте последней серии}}."""
        p = self._cat.param(addr)
        D = self.design(p.addr)
        req = {}
        for s, (m, v) in self._req.get(p.addr, {}).items():
            req[s] = (v - D if D is not None else float("nan")) if m == "abs" else v
        return {"request": req, "disturb": dict(self._dist.get(p.addr, {})),
                "waveform": dict((self.last.get("waveforms") or {}).get(p.addr, {}))}

    def drive(self, addr: str) -> Optional[dict]:
        """Привод параметра: {slew, lag_tau, lo, hi, res, selector, ref, out} (ref — опорное источника, out — поле
        после запаздывания) или None — параметр без привода (мгновенный)."""
        p = self._cat.param(addr)
        d = self._cat.drives.get(p.addr)
        if d is None:
            return None
        D = self.design(p.addr)
        r, y = self._drv.get(p.addr, (D, D))
        return dict(d, ref=r, out=y)

    def request(self, addr: str, value=None, delta=None, source: str = "operator") -> "Board":
        """Уставка источника source: value — абсолютная («один этот источник дал бы value»), delta — прибавить к
        вкладу источника. Слоты разных источников складываются (через привод)."""
        p = self._cat.param(addr)
        if (value is None) == (delta is None):
            raise ValueError("Board.request: задайте value (абсолютная уставка источника) или delta (приращение)")
        src = str(source)
        slots = self._req.setdefault(p.addr, {})
        if value is not None:
            slots[src] = ("abs", _finite(value, f"{p.addr} value"))
        else:
            m, v = slots.get(src, ("rel", 0.0))
            slots[src] = (m, v + _finite(delta, f"{p.addr} delta"))
        return self

    def disturb(self, addr: str, value, source: str = "disturbance") -> "Board":
        """Постоянное возмущение источника source — мимо привода, с первого оборота следующей серии (до release)."""
        p = self._cat.param(addr)
        self._dist.setdefault(p.addr, {})[str(source)] = _finite(value, f"{p.addr} возмущение")
        return self

    def disturb_waveform(self, addr: str, values, source: str = "waveform") -> "Board":
        """Форма возмущения на СЛЕДУЮЩУЮ серию: массив по оборотам (короче серии — держится последнее значение;
        длиннее — ValueError при счёте) или функция f(t) → массив той же длины, что t (t — модельное время оборотов
        серии, с). После серии снимается."""
        p = self._cat.param(addr)
        if callable(values):
            w = values
        else:
            w = np.array(values, float).ravel()
            if w.size < 1 or not np.all(np.isfinite(w)):
                raise ValueError(f"доска: форма {p.addr} — ≥ 1 конечное значение по оборотам")
        self._wave.setdefault(p.addr, {})[str(source)] = w
        return self

    def release(self, addr: str, source: Optional[str] = None) -> "Board":
        """Снять слоты источника source (None — всех) у параметра: уставку, возмущение, форму. Привод доведёт поле
        до уставки оставшихся источников (проекта)."""
        p = self._cat.param(addr)
        for d in (self._req, self._dist, self._wave):
            s = d.get(p.addr)
            if s is None:
                continue
            if source is None:
                s.clear()
            else:
                s.pop(str(source), None)
            if not s:
                d.pop(p.addr, None)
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
        """План серии: фактические значения параметров по оборотам. Возврат (plan, приводы после серии, последние
        значения форм): plan — {адрес: (значение на первом обороте, массив (turns,) | None — постоянно)}. Доску не
        меняет (запись — _commit после успешной серии)."""
        from .drives import DriveBank, DriveState
        cat = self._cat
        keys = sorted(set(self._req) | set(self._dist) | set(self._wave) | set(self._drv) | set(self._act)
                      | set(extra))
        base, drv_new, wave_last = {}, {}, {}
        S_of, D_of = {}, {}
        for a in keys:
            D = self.design(a)
            S = self._setpoint(a, D)
            if S is None:
                raise ValueError(f"доска: {a} — проектное значение ВЧ ещё не известно (симулятор узнаёт его из кольца "
                                 f"модели: Model(rf='sine') и резонаторы установки)")
            S_of[a], D_of[a] = S, D
        driven = [a for a in keys if a in cat.drives]
        moving = []
        if driven:
            cmd = DriveBank.of(cat.drives, driven).command(np.array([S_of[a] for a in driven]))
            for a, c in zip(driven, cmd):
                r, y = self._drv.get(a, (D_of[a], D_of[a]))
                if r == y == float(c):
                    base[a] = y
                    drv_new[a] = (r, y)
                else:
                    moving.append(a)
        if moving:
            bank = DriveBank.of(cat.drives, moving)
            st = DriveState([self._drv.get(a, (D_of[a], D_of[a]))[0] for a in moving],
                            [self._drv.get(a, (D_of[a], D_of[a]))[1] for a in moving])
            vals, ns = bank.advance(st, np.array([S_of[a] for a in moving]), int(turns), cat.T0)
            for i, a in enumerate(moving):
                base[a] = vals[:, i].copy()
                drv_new[a] = (float(ns.ref[i]), float(ns.out[i]))
        for a in keys:
            if a not in base:                                # без привода — мгновенно
                base[a] = S_of[a]
        t = None
        plan = {}
        for a in keys:
            v = base[a]
            d = sum(self._dist.get(a, {}).values())
            if d:
                v = v + d
            for src, w in self._wave.get(a, {}).items():
                if t is None:
                    t = (self.turn + np.arange(int(turns))) * cat.T0
                arr = self._wave_values(a, src, w, int(turns), t)
                v = v + arr
                wave_last.setdefault(a, {})[src] = float(arr[-1])
            if np.ndim(v) == 0:
                plan[a] = (float(v), None)
            else:
                arr = np.ascontiguousarray(v, float)
                plan[a] = (float(arr[0]), None) if np.all(arr == arr[0]) else (float(arr[0]), arr)
        return plan, drv_new, wave_last

    @staticmethod
    def _wave_values(a, src, w, turns, t):
        if callable(w):
            arr = np.asarray(w(t.copy()), float)
            if arr.ndim == 0:
                arr = np.full(turns, float(arr))
            if arr.shape != (turns,):
                raise ValueError(f"доска: форма {a} [{src}] — функция вернула форму {arr.shape}, нужно ({turns},)")
        else:
            arr = np.asarray(w, float)
            if arr.size > turns:
                raise ValueError(f"доска: форма {a} [{src}] — {arr.size} значений на серию {turns} оборотов")
            if arr.size < turns:
                arr = np.concatenate([arr, np.full(turns - arr.size, arr[-1])])
        if not np.all(np.isfinite(arr)):
            raise ValueError(f"доска: форма {a} [{src}] — не конечные значения")
        return arr

    def _commit(self, plan, drv_new, wave_last, turns: int, results: dict, context: dict) -> None:
        """После успешной серии: фактические значения (последний оборот), приводы, время, результаты; формы сняты."""
        for a, (v0, arr) in plan.items():
            self._act[a] = float(arr[-1]) if arr is not None else v0
        self._drv.update(drv_new)
        for a in [a for a, (r, y) in self._drv.items() if a not in self._req and r == y == self.design(a)]:
            self._drv.pop(a)                                 # привод в покое на проекте — как нетронутый
        for a in [a for a, v in self._act.items()
                  if a not in self._req and a not in self._dist and a not in self._drv and v == self.design(a)]:
            self._act.pop(a)                                 # фактическое = проект и слотов нет — как нетронутый
        self._wave = {}
        results = dict(results)
        results["waveforms"] = wave_last
        self.last = results
        self.context = context
        self.turn += int(turns)
        self.chunk += 1
